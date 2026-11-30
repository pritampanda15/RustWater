use serde::{Deserialize, Serialize};
use std::ops::{Add, Div, Mul, Neg, Sub};

/// 3D Cartesian vector in Angstroms (f64 for numerical stability in energy/entropy).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    #[inline]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }

    #[inline]
    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    #[inline]
    pub fn cross(self, other: Self) -> Self {
        Self {
            x: self.y * other.z - self.z * other.y,
            y: self.z * other.x - self.x * other.z,
            z: self.x * other.y - self.y * other.x,
        }
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    #[inline]
    pub fn norm(self) -> f64 {
        self.norm_sq().sqrt()
    }

    #[inline]
    pub fn normalize(self) -> Self {
        let n = self.norm();
        if n > 1e-12 {
            self / n
        } else {
            Self::new(1.0, 0.0, 0.0)
        }
    }

    #[inline]
    pub fn dist(self, other: Self) -> f64 {
        (self - other).norm()
    }

    #[inline]
    pub fn dist_sq(self, other: Self) -> f64 {
        (self - other).norm_sq()
    }

    /// Orthorhombic periodic boundary minimum-image displacement vector (self - other).
    #[inline]
    pub fn min_image_delta(self, other: Self, box_dims: Option<Vec3>) -> Self {
        let mut d = self - other;
        if let Some(b) = box_dims {
            if b.x > 0.0 {
                d.x -= (d.x / b.x).round() * b.x;
            }
            if b.y > 0.0 {
                d.y -= (d.y / b.y).round() * b.y;
            }
            if b.z > 0.0 {
                d.z -= (d.z / b.z).round() * b.z;
            }
        }
        d
    }

    #[inline]
    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
}

impl Add for Vec3 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub for Vec3 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl Div<f64> for Vec3 {
    type Output = Self;
    #[inline]
    fn div(self, rhs: f64) -> Self {
        Self::new(self.x / rhs, self.y / rhs, self.z / rhs)
    }
}

impl Neg for Vec3 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

/// Unit quaternion representing a rigid-body orientation in SO(3).
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct Quat {
    pub w: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Quat {
    #[inline]
    pub const fn identity() -> Self {
        Self {
            w: 1.0,
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }

    #[inline]
    pub fn normalize(self) -> Self {
        let n = (self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z).sqrt();
        if n > 1e-12 {
            Self {
                w: self.w / n,
                x: self.x / n,
                y: self.y / n,
                z: self.z / n,
            }
        } else {
            Self::identity()
        }
    }

    #[inline]
    pub fn dot(self, other: Self) -> f64 {
        self.w * other.w + self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// Construct a unit quaternion from a water molecule's O, H1, H2 coordinates.
    /// Body frame:
    /// - x_axis: dipole bisector (O -> midpoint of H1, H2)
    /// - y_axis: H1 - H2 direction orthogonalized against x_axis
    /// - z_axis: x_axis x y_axis (normal to H-O-H plane)
    pub fn from_water_oh1h2(o: Vec3, h1: Vec3, h2: Vec3) -> Self {
        let u1 = (h1 - o).normalize();
        let u2 = (h2 - o).normalize();
        let x_axis = (u1 + u2).normalize();
        let raw_y = u1 - u2;
        let y_ortho = raw_y - x_axis * raw_y.dot(x_axis);
        let y_axis = if y_ortho.norm_sq() > 1e-10 {
            y_ortho.normalize()
        } else {
            // Degenerate linear water fallback
            let fallback = if x_axis.x.abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            x_axis.cross(fallback).normalize()
        };
        let z_axis = x_axis.cross(y_axis).normalize();

        // Rotation matrix R = [x_axis | y_axis | z_axis]
        let m00 = x_axis.x;
        let m01 = y_axis.x;
        let m02 = z_axis.x;
        let m10 = x_axis.y;
        let m11 = y_axis.y;
        let m12 = z_axis.y;
        let m20 = x_axis.z;
        let m21 = y_axis.z;
        let m22 = z_axis.z;

        let trace = m00 + m11 + m22;
        let q = if trace > 0.0 {
            let s = (trace + 1.0).sqrt() * 2.0;
            Self {
                w: 0.25 * s,
                x: (m21 - m12) / s,
                y: (m02 - m20) / s,
                z: (m10 - m01) / s,
            }
        } else if m00 > m11 && m00 > m22 {
            let s = (1.0 + m00 - m11 - m22).sqrt() * 2.0;
            Self {
                w: (m21 - m12) / s,
                x: 0.25 * s,
                y: (m01 + m10) / s,
                z: (m02 + m20) / s,
            }
        } else if m11 > m22 {
            let s = (1.0 + m11 - m00 - m22).sqrt() * 2.0;
            Self {
                w: (m02 - m20) / s,
                x: (m01 + m10) / s,
                y: 0.25 * s,
                z: (m12 + m21) / s,
            }
        } else {
            let s = (1.0 + m22 - m00 - m11).sqrt() * 2.0;
            Self {
                w: (m10 - m01) / s,
                x: (m02 + m20) / s,
                y: (m12 + m21) / s,
                z: 0.25 * s,
            }
        };
        q.normalize()
    }

    /// Geodesic angular distance in radians on SO(3)/C2 for indistinguishable water hydrogens.
    /// C2 rotation about body x-axis maps q = (w, x, y, z) -> q * (0,1,0,0) = (-x, w, z, -y).
    #[inline]
    pub fn water_geodesic_angle(self, other: Self) -> f64 {
        let d1 = self.dot(other).abs();
        let other_c2 = Self {
            w: -other.x,
            x: other.w,
            y: other.z,
            z: -other.y,
        };
        let d2 = self.dot(other_c2).abs();
        let max_dot = d1.max(d2).min(1.0);
        2.0 * max_dot.acos()
    }
}

/// Supported explicit water force-field models.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum WaterModel {
    #[default]
    Tip3p,
    /// CHARMM / NAMD modified TIP3P (`TIP3`, OH2/H1/H2)
    Tip3,
    Tip4pEw,
    Tip4p2005,
    Opc,
    Spce,
    Spc,
}

impl WaterModel {
    pub fn parse_str(s: &str) -> Option<Self> {
        match s.to_lowercase().replace(['-', '_', '/'], "").as_str() {
            "tip3p" | "t3p" => Some(Self::Tip3p),
            "tip3" | "mtip3p" | "ctip3p" | "charmmtip3" | "charmmtip3p" => Some(Self::Tip3),
            "tip4pew" | "tip4p" => Some(Self::Tip4pEw),
            "tip4p2005" => Some(Self::Tip4p2005),
            "opc" => Some(Self::Opc),
            "spce" => Some(Self::Spce),
            "spc" => Some(Self::Spc),
            _ => None,
        }
    }

    pub fn display_name(self) -> &'static str {
        match self {
            Self::Tip3p => "TIP3P",
            Self::Tip3 => "TIP3 (CHARMM)",
            Self::Tip4pEw => "TIP4P-Ew",
            Self::Tip4p2005 => "TIP4P/2005",
            Self::Opc => "OPC",
            Self::Spce => "SPC/E",
            Self::Spc => "SPC",
        }
    }
}

/// Atom record with topology and non-bonded force-field parameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Atom {
    pub index: usize,
    pub serial: usize,
    pub name: String,
    pub res_name: String,
    pub chain_id: String,
    pub res_seq: i32,
    pub element: String,
    pub position: Vec3,
    pub charge: f64,     // elementary charge (e)
    pub lj_sigma: f64,   // Angstroms
    pub lj_epsilon: f64, // kcal/mol
    pub is_water: bool,
    pub is_solute: bool,
    pub is_backbone: bool,
    pub is_hbond_donor: bool,
    pub is_hbond_acceptor: bool,
}

/// Indices of a single water molecule in the topology.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct WaterMolecule {
    pub o_idx: usize,
    pub h1_idx: usize,
    pub h2_idx: usize,
    pub ep_idx: Option<usize>, // Optional 4-point M-site / extra point
    pub res_seq: i32,
}

/// Parsed biomolecular system topology.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Topology {
    pub name: String,
    pub atoms: Vec<Atom>,
    pub waters: Vec<WaterMolecule>,
    pub solute_indices: Vec<usize>,
    pub box_dims: Option<Vec3>,
}

/// A single trajectory frame with atom coordinates in Angstroms.
#[derive(Debug, Clone)]
pub struct Frame {
    pub index: usize,
    pub time_ps: f64,
    pub coords: Vec<Vec3>,
    pub box_dims: Option<Vec3>,
}

/// Configuration for a GIST + HSA thermodynamic calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct GistConfig {
    /// Center of the 3D GIST grid box (Angstroms). If None, auto-computed from binding pocket or solute center.
    pub center: Option<[f64; 3]>,
    /// Grid box lengths in Angstroms (x, y, z).
    pub box_size: [f64; 3],
    /// Voxel spacing in Angstroms (typically 0.5 Å).
    pub grid_spacing: f64,
    /// Temperature in Kelvin (default 300.0 K).
    pub temperature_k: f64,
    /// Water force-field model.
    pub water_model: WaterModel,
    /// Non-bonded interaction cutoff in Angstroms (default 9.0 Å).
    pub cutoff: f64,
    /// k for k-NN entropy estimation in R^3 x SO(3) (default 1, standard GIST).
    pub knn_k: usize,
    /// Optional bulk water reference energy (kcal/mol per water, half-counted). Overrides model default if set.
    pub bulk_energy_override: Option<f64>,
    /// Optional bulk water density (molecules/Å^3). Overrides model default if set.
    pub bulk_density_override: Option<f64>,
    /// Start frame index (0-based inclusive).
    pub start_frame: usize,
    /// Optional max number of frames to process.
    pub max_frames: Option<usize>,
    /// Frame stride (default 1).
    pub stride: usize,
    /// Minimum g(O) peak threshold for Hydration Site Analysis (HSA) clustering (default 2.0).
    pub hsa_density_threshold: f64,
    /// Radius of each clustered hydration site sphere in Angstroms (default 1.0 Å).
    pub hsa_site_radius: f64,
    /// Minimum separation between hydration site centers in Angstroms (default 2.4 Å).
    pub hsa_exclusion_radius: f64,
    /// Minimum occupancy to retain a hydration site (default 0.20).
    pub hsa_min_occupancy: f64,
    /// Automatically RMSD-align each trajectory frame onto the binding-site backbone (Horn/Kabsch)
    /// and unwrap periodic jumps on the fly (default true — handles raw unaligned MD trajectories).
    pub auto_align: bool,
    /// Optional residue names to exclude from solute energy calculation (e.g. ["LIG"] for apo-like energetics).
    #[serde(default)]
    pub exclude_residues: Vec<String>,
}

impl Default for GistConfig {
    fn default() -> Self {
        Self {
            center: None,
            box_size: [16.0, 16.0, 16.0],
            grid_spacing: 0.5,
            temperature_k: 300.0,
            water_model: WaterModel::Tip3p,
            cutoff: 9.0,
            knn_k: 1,
            bulk_energy_override: None,
            bulk_density_override: None,
            start_frame: 0,
            max_frames: None,
            stride: 1,
            hsa_density_threshold: 2.0,
            hsa_site_radius: 1.0,
            hsa_exclusion_radius: 2.4,
            hsa_min_occupancy: 0.20,
            auto_align: true,
            exclude_residues: Vec::new(),
        }
    }
}

/// Thermodynamic classification of a hydration site for lead optimization.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SiteClassification {
    /// ΔG >= +1.5 kcal/mol: High-energy / low-entropy water — high-leverage displacement target!
    Unhappy,
    /// 0.0 <= ΔG < +1.5 kcal/mol: Mildly unfavorable — displaceable with complementary group.
    Marginal,
    /// -1.0 <= ΔG < 0.0 kcal/mol: Bulk-like / neutral hydration site.
    Neutral,
    /// ΔG < -1.0 kcal/mol: Thermodynamically favorable structural/bridging water — keep or bridge!
    Happy,
}

impl SiteClassification {
    pub fn from_delta_g(dg: f64) -> Self {
        if dg >= 1.5 {
            Self::Unhappy
        } else if dg >= 0.0 {
            Self::Marginal
        } else if dg >= -1.0 {
            Self::Neutral
        } else {
            Self::Happy
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Unhappy => "Unhappy (Displace!)",
            Self::Marginal => "Marginal (Displaceable)",
            Self::Neutral => "Bulk-like",
            Self::Happy => "Happy (Keep / Bridge)",
        }
    }
}

/// Neighboring binding-site residue contact info.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResidueContact {
    pub chain_id: String,
    pub res_name: String,
    pub res_seq: i32,
    pub atom_name: String,
    pub distance: f64,
    pub is_polar: bool,
}

/// Clustered WaterMap / HSA Hydration Site.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HydrationSite {
    pub id: usize,
    pub label: String,
    pub center: [f64; 3],
    pub radius: f64,
    /// Fractional occupancy across trajectory frames (0.0 .. ~1.0).
    pub occupancy: f64,
    /// Peak g(O) relative water density at site center.
    pub peak_g_o: f64,
    /// Total water observations within the site sphere across all frames.
    pub n_waters: usize,
    /// Solute-water enthalpy contribution E_sw (kcal/mol per water).
    pub e_sw: f64,
    /// Water-water enthalpy relative to bulk ΔE_ww = E_ww - E_bulk (kcal/mol per water).
    pub de_ww: f64,
    /// Total excess enthalpy ΔH = E_sw + ΔE_ww (kcal/mol per water).
    pub delta_h: f64,
    /// Translational entropy penalty -TΔS_trans (kcal/mol, positive = unfavorable).
    pub neg_tds_trans: f64,
    /// Orientational entropy penalty -TΔS_orient (kcal/mol, positive = unfavorable).
    pub neg_tds_orient: f64,
    /// Coupled 6D R^3 x SO(3) entropy penalty -TΔS_six (kcal/mol).
    pub neg_tds_six: f64,
    /// Total entropy penalty -TΔS_total used in ΔG (kcal/mol).
    pub neg_tds_total: f64,
    /// Excess free energy ΔG = ΔH - TΔS (kcal/mol). Positive = unhappy/displace!
    pub delta_g: f64,
    /// Block-averaged standard error of ΔG across trajectory quarters (± kcal/mol).
    #[serde(default)]
    pub delta_g_err: f64,
    /// Block-averaged standard error of ΔH across trajectory quarters (± kcal/mol).
    #[serde(default)]
    pub delta_h_err: f64,
    /// Average H-bonds formed with protein solute.
    pub hbonds_protein: f64,
    /// Average H-bonds formed with neighboring waters.
    pub hbonds_water: f64,
    /// Enclosure fraction (0 = fully solvent-exposed, 1 = deeply buried in pocket).
    pub enclosure: f64,
    /// Thermodynamic site class.
    pub classification: SiteClassification,
    /// Medicinal chemistry guidance string.
    pub recommendation: String,
    /// Closest binding-site residues within 5.0 Å.
    pub nearby_residues: Vec<ResidueContact>,
}

/// Compact 3D volumetric grid representation (row-major: (ix * ny + iy) * nz + iz).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GridMetadata {
    pub origin: [f64; 3],
    pub dims: [usize; 3],
    pub spacing: f64,
}

/// Per-voxel GIST thermodynamic fields (flattened length = nx * ny * nz).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GistGridData {
    pub meta: GridMetadata,
    /// Relative oxygen number density g(O) = rho(r) / rho_bulk (dimensionless).
    pub g_o: Vec<f32>,
    /// Solute-water energy density E_sw (kcal/mol/Å^3).
    pub e_sw_dens: Vec<f32>,
    /// Excess water-water energy density ΔE_ww (kcal/mol/Å^3).
    pub de_ww_dens: Vec<f32>,
    /// Excess enthalpy density ΔH (kcal/mol/Å^3).
    pub delta_h_dens: Vec<f32>,
    /// Translational entropy penalty density -TΔS_trans (kcal/mol/Å^3).
    pub neg_tds_trans_dens: Vec<f32>,
    /// Orientational entropy penalty density -TΔS_orient (kcal/mol/Å^3).
    pub neg_tds_orient_dens: Vec<f32>,
    /// Total free-energy density ΔG (kcal/mol/Å^3).
    pub delta_g_dens: Vec<f32>,
    /// Per-water ΔG (kcal/mol) for occupied voxels (0.0 if empty).
    pub delta_g_norm: Vec<f32>,
}

/// Compact solute representation sent to the 3D UI for rendering.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SoluteRenderAtom {
    pub index: usize,
    pub name: String,
    pub res_name: String,
    pub chain_id: String,
    pub res_seq: i32,
    pub element: String,
    pub pos: [f32; 3],
    pub is_backbone: bool,
    pub is_pocket: bool,
    pub is_polar: bool,
}

/// Sample or user-uploaded ligand for displacement scoring.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LigandStructure {
    pub name: String,
    pub description: String,
    pub atoms: Vec<LigandAtom>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LigandAtom {
    pub name: String,
    pub element: String,
    pub pos: [f64; 3],
    pub radius: f64,
}

/// Result of scoring a ligand or probe against the hydration map.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DisplacementScore {
    pub ligand_name: String,
    /// Total predicted displacement free-energy gain ΔΔG_disp = -sum(f_i * ΔG_i) (kcal/mol; negative = favorable!).
    pub ddg_displacement: f64,
    /// Total enthalpic component of displaced waters.
    pub ddh_component: f64,
    /// Total entropic component of displaced waters.
    pub neg_tdds_component: f64,
    pub displaced_sites: Vec<DisplacedSiteHit>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DisplacedSiteHit {
    pub site_id: usize,
    pub label: String,
    pub classification: SiteClassification,
    pub overlap_fraction: f64,
    pub site_delta_g: f64,
    /// Contribution to ΔΔG_disp = -overlap * site_delta_g (negative improves affinity!).
    pub ddg_contribution: f64,
    pub closest_ligand_atom: String,
    pub min_distance: f64,
}

/// Summary statistics for the whole GIST + HSA run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RunSummary {
    pub system_name: String,
    pub frames_analyzed: usize,
    pub total_waters: usize,
    pub water_model: String,
    pub temperature_k: f64,
    pub bulk_energy_kcal: f64,
    pub bulk_density_a3: f64,
    pub elapsed_ms: u64,
    pub frames_per_sec: f64,
    pub n_sites_total: usize,
    pub n_unhappy: usize,
    pub n_marginal: usize,
    pub n_neutral: usize,
    pub n_happy: usize,
    pub total_displaceable_dg: f64,
    pub total_grid_dg: f64,
    #[serde(default)]
    pub auto_aligned: bool,
    #[serde(default)]
    pub mean_pocket_rmsd_a: f64,
}

/// Complete serializable RustWater analysis payload.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnalysisResult {
    pub summary: RunSummary,
    pub config: GistConfig,
    pub grid: GistGridData,
    pub sites: Vec<HydrationSite>,
    pub solute_atoms: Vec<SoluteRenderAtom>,
    pub sample_ligands: Vec<LigandStructure>,
}
