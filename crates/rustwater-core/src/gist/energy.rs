use crate::forcefield::{compute_m_site, WaterModelParams, COULOMB_KCAL_A};
use crate::types::{Atom, Vec3};

/// Pre-extracted position and charges for a water molecule in a single frame.
#[derive(Debug, Clone, Copy)]
pub struct FrameWater {
    pub water_idx: usize,
    pub o: Vec3,
    pub h1: Vec3,
    pub h2: Vec3,
    pub m_site: Vec3, // equals `o` for 3-point models, M-site for 4-point models
}

impl FrameWater {
    #[inline]
    pub fn new(water_idx: usize, o: Vec3, h1: Vec3, h2: Vec3, wp: &WaterModelParams) -> Self {
        let m_site = if wp.r_om > 0.0 {
            compute_m_site(o, h1, h2, wp.r_om)
        } else {
            o
        };
        Self {
            water_idx,
            o,
            h1,
            h2,
            m_site,
        }
    }
}

/// Pairwise water-water interaction energy (full pair energy in kcal/mol; caller multiplies by 0.5 for per-water).
/// Includes electrostatic (3-point or 4-point M-site) + O-O Lennard-Jones 12-6.
#[inline]
pub fn water_water_energy(
    w1: &FrameWater,
    w2: &FrameWater,
    wp: &WaterModelParams,
    cutoff_sq: f64,
    box_dims: Option<Vec3>,
) -> f64 {
    let d_oo = w1.o.min_image_delta(w2.o, box_dims);
    let r2_oo = d_oo.norm_sq();
    if r2_oo >= cutoff_sq || r2_oo < 1e-6 {
        return 0.0;
    }

    // Shift w2 coordinates into minimum-image frame of w1 to keep intramolecular geometry intact
    let shift = (w1.o - d_oo) - w2.o;
    let _o2 = w2.o + shift;
    let h21 = w2.h1 + shift;
    let h22 = w2.h2 + shift;
    let m2 = w2.m_site + shift;

    // Lennard-Jones 12-6 on Oxygen-Oxygen
    let sig2 = wp.lj_sigma_o * wp.lj_sigma_o;
    let sr2 = sig2 / r2_oo.max(2.25); // soft floor at 1.5 Å prevents blow-up on noisy trajectories
    let sr6 = sr2 * sr2 * sr2;
    let e_lj = 4.0 * wp.lj_epsilon_o * (sr6 * sr6 - sr6);

    // Electrostatics between charge-carrying sites
    let q_neg = if wp.r_om > 0.0 { wp.q_m } else { wp.q_o };
    let q_h = wp.q_h;

    let inv_rc = 1.0 / cutoff_sq.sqrt();
    let inv_r = |a: Vec3, b: Vec3| -> f64 {
        let r = a.dist_sq(b).max(0.81).sqrt();
        (1.0 / r - inv_rc).max(0.0)
    };

    let mut e_elec = 0.0;
    e_elec += q_neg * q_neg * inv_r(w1.m_site, m2);
    e_elec += q_neg * q_h * (inv_r(w1.m_site, h21) + inv_r(w1.m_site, h22));
    e_elec += q_h * q_neg * (inv_r(w1.h1, m2) + inv_r(w1.h2, m2));
    e_elec += q_h * q_h * (inv_r(w1.h1, h21) + inv_r(w1.h1, h22) + inv_r(w1.h2, h21) + inv_r(w1.h2, h22));

    let e_total = e_lj + COULOMB_KCAL_A * e_elec;
    // Clamp extreme steric clashes (e.g. unminimized frames) to keep ensemble averages physical
    e_total.clamp(-14.0, 12.0)
}

/// Solute-atom to water interaction energy (kcal/mol): Coulomb + Lorentz-Berthelot LJ 12-6.
#[inline]
pub fn solute_water_energy(
    w: &FrameWater,
    atom: &Atom,
    atom_pos: Vec3,
    wp: &WaterModelParams,
    cutoff_sq: f64,
    box_dims: Option<Vec3>,
) -> f64 {
    let d_oa = w.o.min_image_delta(atom_pos, box_dims);
    let r2 = d_oa.norm_sq();
    if r2 >= cutoff_sq || r2 < 1e-6 {
        return 0.0;
    }

    let shift = (w.o - d_oa) - atom_pos;
    let apos = atom_pos + shift;

    // Lorentz-Berthelot combining rules for LJ (water O vs solute atom)
    let mut e_lj = 0.0;
    if atom.lj_epsilon > 0.0 && atom.lj_sigma > 0.0 {
        let sig_ij = 0.5 * (wp.lj_sigma_o + atom.lj_sigma);
        let eps_ij = (wp.lj_epsilon_o * atom.lj_epsilon).sqrt();
        let sr2 = (sig_ij * sig_ij) / r2.max(2.56);
        let sr6 = sr2 * sr2 * sr2;
        e_lj = 4.0 * eps_ij * (sr6 * sr6 - sr6);
    }

    // Shifted Coulomb electrostatics (eliminates cutoff discontinuity at r = r_c)
    let mut e_elec = 0.0;
    if atom.charge.abs() > 1e-6 {
        let q_neg = if wp.r_om > 0.0 { wp.q_m } else { wp.q_o };
        let q_h = wp.q_h;
        let inv_rc = 1.0 / cutoff_sq.sqrt();
        let sh = |a: Vec3, b: Vec3| -> f64 {
            let r = a.dist_sq(b).max(1.0).sqrt();
            (1.0 / r - inv_rc).max(0.0)
        };
        e_elec = COULOMB_KCAL_A
            * atom.charge
            * (q_neg * sh(w.m_site, apos) + q_h * (sh(w.h1, apos) + sh(w.h2, apos)));
    }

    (e_lj + e_elec).clamp(-12.0, 10.0)
}

/// Geometric H-bond test between two waters (O···O <= 3.5 Å and O-H···O angle >= 135°).
#[inline]
pub fn water_water_hbond(w1: &FrameWater, w2: &FrameWater, box_dims: Option<Vec3>) -> bool {
    let d_oo = w1.o.min_image_delta(w2.o, box_dims);
    let r2 = d_oo.norm_sq();
    if r2 > 3.5 * 3.5 || r2 < 1.5 * 1.5 {
        return false;
    }
    let shift = (w1.o - d_oo) - w2.o;
    let o2 = w2.o + shift;
    let h21 = w2.h1 + shift;
    let h22 = w2.h2 + shift;

    // cos(135 deg) = -0.7071 => donor-H vector dot H-acceptor vector >= 0.7071 (angle D-H...A >= 135)
    let is_hb = |d: Vec3, h: Vec3, a: Vec3| -> bool {
        let v_hd = (d - h).normalize();
        let v_ha = (a - h).normalize();
        v_hd.dot(v_ha) <= -0.7071
    };

    is_hb(w1.o, w1.h1, o2)
        || is_hb(w1.o, w1.h2, o2)
        || is_hb(o2, h21, w1.o)
        || is_hb(o2, h22, w1.o)
}

/// Geometric H-bond test between a water and a polar solute heavy atom (O/N).
#[inline]
pub fn water_solute_hbond(
    w: &FrameWater,
    atom: &Atom,
    atom_pos: Vec3,
    box_dims: Option<Vec3>,
) -> bool {
    if !atom.is_hbond_acceptor && !atom.is_hbond_donor {
        return false;
    }
    let d = w.o.min_image_delta(atom_pos, box_dims);
    let r2 = d.norm_sq();
    if r2 > 3.5 * 3.5 || r2 < 1.8 * 1.8 {
        return false;
    }
    let shift = (w.o - d) - atom_pos;
    let apos = atom_pos + shift;

    // Water donating to solute acceptor
    if atom.is_hbond_acceptor {
        let check = |h: Vec3| -> bool {
            let v_hd = (w.o - h).normalize();
            let v_ha = (apos - h).normalize();
            v_hd.dot(v_ha) <= -0.6428 // >= 130 deg
        };
        if check(w.h1) || check(w.h2) {
            return true;
        }
    }

    // Solute donating to water oxygen (distance <= 3.35 Å when explicit solute H may be absent)
    if atom.is_hbond_donor && r2 <= 3.35 * 3.35 {
        return true;
    }
    false
}
