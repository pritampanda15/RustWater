use crate::types::{Atom, Vec3, WaterModel};

/// Coulomb conversion constant k_e = e^2 / (4 * pi * eps_0) in kcal * Å / (mol * e^2).
pub const COULOMB_KCAL_A: f64 = 332.063713;

/// Ideal gas constant R in kcal / (mol * K).
pub const GAS_CONSTANT_KCAL: f64 = 0.00198720425864083;

/// Physical parameters of a water model.
#[derive(Debug, Clone, Copy)]
pub struct WaterModelParams {
    pub model: WaterModel,
    pub q_o: f64,
    pub q_h: f64,
    pub q_m: f64,
    /// Distance of 4-point M-site along the H-O-H bisector from O (Å); 0 for 3-point models.
    pub r_om: f64,
    pub lj_sigma_o: f64,   // Angstroms
    pub lj_epsilon_o: f64, // kcal/mol
    /// Reference bulk water-water interaction energy per water (half-counted, kcal/mol at 300 K).
    pub bulk_e_ww: f64,
    /// Bulk number density at 300 K (molecules / Å^3).
    pub bulk_density: f64,
}

impl WaterModel {
    pub fn params(self) -> WaterModelParams {
        match self {
            WaterModel::Tip3p => WaterModelParams {
                model: self,
                q_o: -0.834,
                q_h: 0.417,
                q_m: 0.0,
                r_om: 0.0,
                lj_sigma_o: 3.15061,
                lj_epsilon_o: 0.1521,
                bulk_e_ww: -9.533,
                bulk_density: 0.0334,
            },
            WaterModel::Tip3 => WaterModelParams {
                model: self,
                q_o: -0.834,
                q_h: 0.417,
                q_m: 0.0,
                r_om: 0.0,
                lj_sigma_o: 3.15066,
                lj_epsilon_o: 0.1521,
                bulk_e_ww: -9.840,
                bulk_density: 0.0334,
            },
            WaterModel::Tip4pEw => WaterModelParams {
                model: self,
                q_o: 0.0,
                q_h: 0.52422,
                q_m: -1.04844,
                r_om: 0.125,
                lj_sigma_o: 3.16435,
                lj_epsilon_o: 0.16275,
                bulk_e_ww: -11.036,
                bulk_density: 0.0333,
            },
            WaterModel::Tip4p2005 => WaterModelParams {
                model: self,
                q_o: 0.0,
                q_h: 0.5564,
                q_m: -1.1128,
                r_om: 0.1546,
                lj_sigma_o: 3.1589,
                lj_epsilon_o: 0.1852,
                bulk_e_ww: -11.490,
                bulk_density: 0.0334,
            },
            WaterModel::Opc => WaterModelParams {
                model: self,
                q_o: 0.0,
                q_h: 0.6791,
                q_m: -1.3582,
                r_om: 0.1594,
                lj_sigma_o: 3.16655,
                lj_epsilon_o: 0.21280,
                bulk_e_ww: -12.260,
                bulk_density: 0.0333,
            },
            WaterModel::Spce => WaterModelParams {
                model: self,
                q_o: -0.8476,
                q_h: 0.4238,
                q_m: 0.0,
                r_om: 0.0,
                lj_sigma_o: 3.16557,
                lj_epsilon_o: 0.15535,
                bulk_e_ww: -11.123,
                bulk_density: 0.0333,
            },
            WaterModel::Spc => WaterModelParams {
                model: self,
                q_o: -0.820,
                q_h: 0.410,
                q_m: 0.0,
                r_om: 0.0,
                lj_sigma_o: 3.16557,
                lj_epsilon_o: 0.15535,
                bulk_e_ww: -9.900,
                bulk_density: 0.0328,
            },
        }
    }
}

/// Compute 4-point M-site position from O, H1, H2 coordinates.
#[inline]
pub fn compute_m_site(o: Vec3, h1: Vec3, h2: Vec3, r_om: f64) -> Vec3 {
    let bisector = ((h1 - o) + (h2 - o)).normalize();
    o + bisector * r_om
}

/// Recognize standard water residue names across PDB, CHARMM, AMBER, GROMACS.
pub fn is_water_residue(res_name: &str) -> bool {
    matches!(
        res_name.trim().to_uppercase().as_str(),
        "HOH" | "WAT" | "SOL" | "TIP3" | "TIP3P" | "TIP4" | "TIP4P" | "OPC" | "SPC" | "SPCE" | "T3P"
    )
}

/// Assign reasonable default AMBER ff14SB / PARM99-style partial charges and LJ parameters
/// when loading a plain PDB/GRO file without an explicit PRMTOP/PSF force-field topology.
/// If `solute_has_hydrogens` is false, implicit-H united-atom charges are used so residues remain
/// electrostatically balanced (e.g., Lys NZ is positive, backbone is neutral).
pub fn assign_default_atom_params(atom: &mut Atom, water_model: WaterModel, solute_has_hydrogens: bool) {
    let elem = atom.element.trim().to_uppercase();
    let name = atom.name.trim().to_uppercase();
    let res = atom.res_name.trim().to_uppercase();

    if atom.is_water {
        let wp = water_model.params();
        if elem == "O" || name.starts_with('O') {
            atom.charge = if wp.r_om > 0.0 { 0.0 } else { wp.q_o };
            atom.lj_sigma = wp.lj_sigma_o;
            atom.lj_epsilon = wp.lj_epsilon_o;
            atom.is_hbond_acceptor = true;
            atom.is_hbond_donor = true;
        } else if elem == "H" || name.starts_with('H') {
            atom.charge = wp.q_h;
            atom.lj_sigma = 0.0;
            atom.lj_epsilon = 0.0;
        } else {
            // Extra point / M-site
            atom.charge = wp.q_m;
            atom.lj_sigma = 0.0;
            atom.lj_epsilon = 0.0;
        }
        return;
    }

    // Default backbone / sidechain flags
    atom.is_backbone = matches!(name.as_str(), "N" | "CA" | "C" | "O" | "H" | "HN" | "OXT");

    // Default Lennard-Jones parameters (AMBER ff14SB approximate sigma in Å, epsilon in kcal/mol)
    let (sigma, eps) = match elem.as_str() {
        "C" => (3.39967, 0.0860),
        "N" => (3.25000, 0.1700),
        "O" => (2.95992, 0.2100),
        "S" => (3.56359, 0.2500),
        "P" => (3.74177, 0.2000),
        "H" => (2.47135, 0.0157),
        "F" => (3.11815, 0.0610),
        "CL" => (3.47094, 0.2650),
        "MG" | "ZN" | "CA" => (1.96, 0.0125),
        _ => (3.30, 0.10),
    };
    if atom.lj_sigma <= 0.0 {
        atom.lj_sigma = sigma;
        atom.lj_epsilon = eps;
    }

    // H-bond donor/acceptor classification
    atom.is_hbond_acceptor = matches!(elem.as_str(), "O" | "N" | "F");
    atom.is_hbond_donor = matches!(elem.as_str(), "N" | "O")
        && !matches!(name.as_str(), "O" | "OD1" | "OD2" | "OE1" | "OE2" | "OXT");

    // Only assign default partial charges if not already parsed from PRMTOP/PSF
    if atom.charge.abs() < 1e-9 {
        atom.charge = if solute_has_hydrogens {
            default_protein_charge_all_atom(&res, &name, &elem)
        } else {
            default_protein_charge_united_atom(&res, &name, &elem)
        };
    }
}

fn default_protein_charge_all_atom(res: &str, name: &str, elem: &str) -> f64 {
    match name {
        "N" => return -0.4157,
        "H" | "HN" => return 0.2719,
        "CA" => return 0.0337,
        "C" => return 0.5973,
        "O" => return -0.5679,
        "OXT" => return -0.8055,
        _ => {}
    }

    match (res, name) {
        ("ASP", "CG") | ("GLU", "CD") => 0.7994,
        ("ASP", "OD1") | ("ASP", "OD2") | ("GLU", "OE1") | ("GLU", "OE2") => -0.8014,
        ("LYS", "NZ") => -0.3854,
        ("LYS", "HZ1") | ("LYS", "HZ2") | ("LYS", "HZ3") => 0.3400,
        ("LYS", "CE") => 0.2500,
        ("ARG", "CZ") => 0.8076,
        ("ARG", "NH1") | ("ARG", "NH2") => -0.8627,
        ("ARG", "NE") => -0.5295,
        ("ASN", "CG") | ("GLN", "CD") => 0.7130,
        ("ASN", "OD1") | ("GLN", "OE1") => -0.5931,
        ("ASN", "ND2") | ("GLN", "NE2") => -0.9191,
        ("SER", "OG") | ("THR", "OG1") => -0.6546,
        ("SER", "HG") | ("THR", "HG1") => 0.4275,
        ("TYR", "OH") => -0.5579,
        ("TYR", "HH") => 0.3992,
        ("HIS" | "HID" | "HIE" | "HIP", "ND1") | ("HIS" | "HID" | "HIE" | "HIP", "NE2") => -0.5432,
        ("TRP", "NE1") => -0.3418,
        ("CYS", "SG") => -0.3119,
        ("MET", "SD") => -0.2737,
        _ => match elem {
            "O" => -0.50,
            "N" => -0.35,
            "S" => -0.20,
            "H" => 0.12,
            "C" => 0.02,
            _ => 0.0,
        },
    }
}

/// Charge-balanced heavy-atom (united-atom) partial charges when solute PDB lacks explicit hydrogens.
fn default_protein_charge_united_atom(res: &str, name: &str, elem: &str) -> f64 {
    match name {
        // Backbone dipole: NH (+0.05) - CA (+0.05) - C (+0.45) = O (-0.55) -> net 0.00!
        "N" => return -0.10,
        "CA" => return 0.10,
        "C" => return 0.50,
        "O" => return -0.50,
        "OXT" => return -0.75,
        _ => {}
    }

    match (res, name) {
        // Anionic carboxylates (net -1.0)
        ("ASP", "CG") | ("GLU", "CD") => 0.60,
        ("ASP", "OD1") | ("ASP", "OD2") | ("GLU", "OE1") | ("GLU", "OE2") => -0.80,
        // Cationic Lys/Arg (net +1.0)
        ("LYS", "CE") => 0.25,
        ("LYS", "NZ") => 0.75,
        ("ARG", "CZ") => 0.30,
        ("ARG", "NH1") | ("ARG", "NH2") => 0.35,
        ("ARG", "NE") => 0.0,
        // Neutral polar amides & hydroxyls (local dipole, net 0.0)
        ("ASN", "CG") | ("GLN", "CD") => 0.55,
        ("ASN", "OD1") | ("GLN", "OE1") => -0.55,
        ("ASN", "ND2") | ("GLN", "NE2") => 0.0,
        ("SER", "CB") | ("THR", "CB") => 0.25,
        ("SER", "OG") | ("THR", "OG1") => -0.25,
        ("TYR", "CZ") => 0.20,
        ("TYR", "OH") => -0.20,
        ("HIS" | "HID" | "HIE" | "HIP", "ND1") => -0.35,
        ("HIS" | "HID" | "HIE" | "HIP", "NE2") => 0.35,
        ("MET", "SD") => -0.05,
        _ => match elem {
            "O" => -0.45,
            "N" => -0.15,
            "S" => -0.05,
            "C" => 0.0, // Nonpolar hydrophobic carbons -> neutral!
            _ => 0.0,
        },
    }
}

/// Infer chemical element symbol from PDB atom name if element column is blank.
pub fn infer_element(atom_name: &str, res_name: &str) -> String {
    let trimmed = atom_name.trim().to_uppercase();
    if is_water_residue(res_name) {
        if trimmed.starts_with('O') {
            return "O".to_string();
        }
        if trimmed.starts_with('H') || trimmed.starts_with("1H") || trimmed.starts_with("2H") {
            return "H".to_string();
        }
        return "EP".to_string();
    }
    let clean: String = trimmed.chars().filter(|c| c.is_ascii_alphabetic()).collect();
    if clean.starts_with("CL") {
        "CL".to_string()
    } else if clean.starts_with("BR") {
        "BR".to_string()
    } else if clean.starts_with("MG") {
        "MG".to_string()
    } else if clean.starts_with("ZN") {
        "ZN".to_string()
    } else if clean.starts_with("NA") {
        "NA".to_string()
    } else if clean.starts_with("FE") {
        "FE".to_string()
    } else if let Some(first) = clean.chars().next() {
        first.to_string()
    } else {
        "C".to_string()
    }
}

/// Van der Waals radius in Angstroms for ligand/probe displacement calculations.
pub fn vdw_radius(element: &str) -> f64 {
    match element.trim().to_uppercase().as_str() {
        "H" => 1.20,
        "C" => 1.70,
        "N" => 1.55,
        "O" => 1.52,
        "F" => 1.47,
        "P" => 1.80,
        "S" => 1.80,
        "CL" => 1.75,
        "BR" => 1.85,
        "I" => 1.98,
        _ => 1.70,
    }
}
