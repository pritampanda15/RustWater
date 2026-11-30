use crate::forcefield::vdw_radius;
use crate::gist::run_gist_analysis;
use crate::topology::{finalize_topology, make_atom, pdb::write_pdb};
use crate::trajectory::dcd::DcdWriter;
use crate::trajectory::TrajectoryReader;
use crate::types::{
    AnalysisResult, Atom, Frame, GistConfig, LigandAtom, LigandStructure, Topology, Vec3,
    WaterModel,
};
use anyhow::Result;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};

/// TIP3P rigid geometry constants (Angstroms & radians).
const OH_LEN: f64 = 0.9572;
const HALF_HOH_ANGLE: f64 = 0.5 * 104.52 * PI / 180.0;

#[derive(Clone)]
struct ScriptedWaterMotif {
    center: Vec3,
    dipole_dir: Vec3,
    sigma_pos: f64,
    sigma_ang: f64,
    occupancy: f64,
}

/// Generated demo bundle metadata and paths.
pub struct DemoFiles {
    pub pdb_path: PathBuf,
    pub dcd_path: PathBuf,
    pub hit_ligand_pdb: PathBuf,
    pub lead_ligand_pdb: PathBuf,
    pub recommended_config: GistConfig,
}

/// Generate the KRAS G12D Switch-II Pocket (S-IIP) PDB, multi-frame DCD trajectory,
/// and two sample lead-optimization ligands (Core-01 Hit vs MRTX-like Naphthyl-Alkyne Lead) on disk.
pub fn generate_demo_files(out_dir: &Path, n_frames: usize, seed: u64) -> Result<DemoFiles> {
    fs::create_dir_all(out_dir)?;
    let (topo, frames, ligands, config) = build_synthetic_kras_g12d_system(n_frames, seed);

    let pdb_path = out_dir.join("kras_g12d_switch2.pdb");
    write_pdb(&pdb_path, &topo)?;

    let dcd_path = out_dir.join("kras_g12d_switch2.dcd");
    let mut writer = DcdWriter::create(
        &dcd_path,
        topo.atoms.len(),
        frames.len(),
        2.0,
        true,
        "RustWater KRAS G12D Switch-II Pocket TIP3P MD Benchmark",
    )?;
    for f in &frames {
        writer.write_frame(&f.coords, f.box_dims)?;
    }
    writer.flush()?;

    let hit_ligand_pdb = out_dir.join("kras_core01_hit.pdb");
    write_ligand_pdb(&hit_ligand_pdb, &ligands[0])?;

    let lead_ligand_pdb = out_dir.join("kras_mrtx_lead.pdb");
    write_ligand_pdb(&lead_ligand_pdb, &ligands[1])?;

    Ok(DemoFiles {
        pdb_path,
        dcd_path,
        hit_ligand_pdb,
        lead_ligand_pdb,
        recommended_config: config,
    })
}

/// Run the KRAS G12D Switch-II pocket demo in-memory (used by Web UI startup & unit tests).
pub fn run_in_memory_demo<F>(
    n_frames: usize,
    seed: u64,
    on_progress: F,
) -> Result<AnalysisResult>
where
    F: FnMut(usize, Option<usize>, &str),
{
    let (topo, frames, ligands, config) = build_synthetic_kras_g12d_system(n_frames, seed);
    let mut mem_reader = InMemoryTrajectory {
        n_atoms: topo.atoms.len(),
        frames,
        cursor: 0,
    };
    run_gist_analysis(&topo, &mut mem_reader, &config, ligands, on_progress)
}

struct InMemoryTrajectory {
    n_atoms: usize,
    frames: Vec<Frame>,
    cursor: usize,
}

impl TrajectoryReader for InMemoryTrajectory {
    fn n_atoms(&self) -> usize {
        self.n_atoms
    }
    fn n_frames_hint(&self) -> Option<usize> {
        Some(self.frames.len())
    }
    fn read_next_frame(&mut self) -> Result<Option<Frame>> {
        if self.cursor >= self.frames.len() {
            return Ok(None);
        }
        let f = self.frames[self.cursor].clone();
        self.cursor += 1;
        Ok(Some(f))
    }
}

/// Build a physically & geometrically authentic KRAS G12D Switch-II Pocket (S-IIP) model:
/// - True geometric beta-1 strand + P-loop featuring oncogenic **G12D (`ASP12`)** (`VAL7..GLY15`)
/// - True geometric right-handed **alpha-2 Switch-II helix** (`GLU62..MET72`, 3.6 res/turn, 1.5 Å rise)
/// - True geometric **beta-4 floor strand** (`GLY75..CYS80`)
/// - True geometric right-handed **alpha-3 helix** (`HIS95..ARG102` with key `HIS95`/`TYR96`/`GLN99`/`ILE100`)
/// - Unhappy hydrophobic waters trapped in the deep Switch-II subpocket (`VAL9`/`MET72`/`PHE78`/`TYR96`)
/// - Happy bridging/structural waters coordinated by mutant `ASP12`, `GLU62`, and `ASP69`
/// - Two sample KRAS G12D ligands: `Core-01 (Hit)` vs `MRTX-like Lead`
pub fn build_synthetic_kras_g12d_system(
    n_frames: usize,
    seed: u64,
) -> (Topology, Vec<Frame>, Vec<LigandStructure>, GistConfig) {
    let mut rng = StdRng::seed_from_u64(seed);
    let box_dims = Vec3::new(38.0, 38.0, 38.0);
    let pocket_center = Vec3::new(19.0, 19.0, 19.0);

    let mut atoms: Vec<Atom> = Vec::new();
    let mut push_atom = |name: &str, res: &str, seq: i32, elem: &str, pos: Vec3| {
        let idx = atoms.len();
        atoms.push(make_atom(
            idx,
            idx + 1,
            name.to_string(),
            res.to_string(),
            "A".to_string(),
            seq,
            elem.to_string(),
            pos,
        ));
    };

    // Helper to build a geometrically exact right-handed alpha-helix (1.5 Å rise, 2.3 Å radius, 100°/res)
    // so Cartoon mode renders unmistakable cyan alpha-helices!
    let build_alpha_helix = |res_list: &[(i32, &'static str)],
                             origin: Vec3,
                             axis: Vec3,
                             start_dir: Vec3,
                             phase_offset: f64|
     -> Vec<(i32, &'static str, Vec3, Vec3)> {
        let z_ax = axis.normalize();
        let x_ax = (start_dir - z_ax * start_dir.dot(z_ax)).normalize();
        let y_ax = z_ax.cross(x_ax).normalize();
        let mut out = Vec::with_capacity(res_list.len());
        for (k, &(seq, rname)) in res_list.iter().enumerate() {
            let theta = phase_offset + (k as f64) * (100.0 * PI / 180.0);
            let radial = x_ax * theta.cos() + y_ax * theta.sin();
            let ca = origin + z_ax * (k as f64 * 1.50) + radial * 2.30;
            // Sidechains point radially outward/toward pocket center
            let to_pocket = (pocket_center - ca).normalize();
            let sc_dir = (radial * 0.45 + to_pocket * 0.55).normalize();
            out.push((seq, rname, ca, sc_dir));
        }
        out
    };

    // Helper to build a geometrically exact pleated beta-strand (3.35 Å/res, +/- 0.85 Å pleat)
    // so Cartoon mode renders unmistakable indigo beta-strands with arrowheads!
    let build_beta_strand = |res_list: &[(i32, &'static str)],
                             origin: Vec3,
                             axis: Vec3,
                             pleat_normal: Vec3|
     -> Vec<(i32, &'static str, Vec3, Vec3)> {
        let ax = axis.normalize();
        let nrm = (pleat_normal - ax * pleat_normal.dot(pleat_normal)).normalize();
        let mut out = Vec::with_capacity(res_list.len());
        for (k, &(seq, rname)) in res_list.iter().enumerate() {
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            let ca = origin + ax * (k as f64 * 3.35) + nrm * (0.78 * sign);
            let sc_dir = (pocket_center - ca).normalize();
            out.push((seq, rname, ca, sc_dir));
        }
        out
    };

    let mut residues: Vec<(i32, &'static str, Vec3, Vec3)> = Vec::new();

    // 1) Beta-1 strand + G12D P-loop (VAL7 - VAL8 - VAL9 - GLY10 - ALA11 - ASP12 - GLY13 - VAL14 - GLY15)
    // Runs along the bottom-front edge of the Switch-II pocket with oncogenic ASP12 facing into the pocket!
    let beta1 = build_beta_strand(
        &[
            (7, "VAL"),
            (8, "VAL"),
            (9, "VAL"),
            (10, "GLY"),
            (11, "ALA"),
            (12, "ASP"), // Oncogenic G12D mutation!
            (13, "GLY"),
            (14, "VAL"),
            (15, "GLY"),
        ],
        Vec3::new(11.0, 12.2, 22.8),
        Vec3::new(0.88, 0.25, -0.40),
        Vec3::new(0.0, 1.0, 0.2),
    );
    residues.extend(beta1);

    // 2) Alpha-2 Switch-II Helix (GLU62 - GLU63 - TYR64 - SER65 - ALA66 - MET67 - ARG68 - ASP69 - GLN70 - TYR71 - MET72)
    // Forms the iconic helical lid/roof above the Switch-II pocket!
    let alpha2 = build_alpha_helix(
        &[
            (62, "GLU"),
            (63, "GLU"),
            (64, "TYR"),
            (65, "SER"),
            (66, "ALA"),
            (67, "MET"),
            (68, "ARG"),
            (69, "ASP"),
            (70, "GLN"),
            (71, "TYR"),
            (72, "MET"),
        ],
        Vec3::new(26.2, 24.4, 21.8),
        Vec3::new(-0.86, 0.12, -0.49),
        Vec3::new(0.0, -1.0, 0.0),
        0.3,
    );
    residues.extend(alpha2);

    // 3) Beta-4 Hydrophobic Floor Strand (GLY75 - GLU76 - GLY77 - PHE78 - LEU79 - CYS80)
    // Forms the nonpolar hydrophobic floor beneath the deep Switch-II subpocket!
    let beta4 = build_beta_strand(
        &[
            (75, "GLY"),
            (76, "GLU"),
            (77, "GLY"),
            (78, "PHE"),
            (79, "LEU"),
            (80, "CYS"),
        ],
        Vec3::new(11.8, 13.8, 12.6),
        Vec3::new(0.75, -0.15, 0.64),
        Vec3::new(0.0, 1.0, 0.0),
    );
    residues.extend(beta4);

    // 4) Alpha-3 Back-Wall Helix (ILE93 - HIS94 - HIS95 - TYR96 - ARG97 - GLU98 - GLN99 - ILE100 - LYS101 - ARG102)
    // Forms the selectivity wall of the Switch-II pocket (HIS95 / TYR96 / GLN99 / ILE100)!
    let alpha3 = build_alpha_helix(
        &[
            (93, "ILE"),
            (94, "HIS"),
            (95, "HIS"),
            (96, "TYR"),
            (97, "ARG"),
            (98, "GLU"),
            (99, "GLN"),
            (100, "ILE"),
            (101, "LYS"),
            (102, "ARG"),
        ],
        Vec3::new(23.5, 13.4, 11.4),
        Vec3::new(-0.22, 0.94, 0.25),
        Vec3::new(-1.0, 0.0, 0.5),
        1.1,
    );
    residues.extend(alpha3);

    // Build N, CA, C, O + sidechain heavy atoms for every residue
    for (idx, &(seq, rname, ca, dir)) in residues.iter().enumerate() {
        let next_ca = residues
            .get(idx + 1)
            .filter(|r| r.0 - seq <= 2)
            .map(|r| r.2)
            .unwrap_or(ca + Vec3::new(1.0, 0.0, 0.0));
        let tang = (next_ca - ca).normalize();
        let perp_raw = tang.cross(dir);
        let perp = if perp_raw.norm_sq() > 1e-6 {
            perp_raw.normalize()
        } else {
            tang.cross(Vec3::new(0.0, 0.0, 1.0)).normalize()
        };

        let n_pos = ca - tang * 1.18 + perp * 0.50;
        let c_pos = ca + tang * 1.22 - perp * 0.42;
        let o_pos = c_pos + dir * 1.12 - perp * 0.35;

        push_atom("N", rname, seq, "N", n_pos);
        push_atom("CA", rname, seq, "C", ca);
        push_atom("C", rname, seq, "C", c_pos);
        push_atom("O", rname, seq, "O", o_pos);

        if rname != "GLY" {
            let cb = ca + dir * 1.52;
            push_atom("CB", rname, seq, "C", cb);
            match rname {
                "VAL" => {
                    push_atom("CG1", rname, seq, "C", cb + dir * 1.05 + perp * 0.92);
                    push_atom("CG2", rname, seq, "C", cb + dir * 1.05 - perp * 0.92);
                }
                "LEU" | "ILE" => {
                    let cg = cb + dir * 1.42;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("CD1", rname, seq, "C", cg + dir * 0.92 + perp * 0.92);
                    push_atom("CD2", rname, seq, "C", cg + dir * 0.92 - perp * 0.92);
                }
                "PHE" | "TYR" => {
                    let cg = cb + dir * 1.42;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("CD1", rname, seq, "C", cg + dir * 0.68 + perp * 1.12);
                    push_atom("CD2", rname, seq, "C", cg + dir * 0.68 - perp * 1.12);
                    push_atom("CE1", rname, seq, "C", cg + dir * 1.95 + perp * 1.12);
                    push_atom("CE2", rname, seq, "C", cg + dir * 1.95 - perp * 1.12);
                    push_atom("CZ", rname, seq, "C", cg + dir * 2.58);
                    if rname == "TYR" {
                        push_atom("OH", rname, seq, "O", cg + dir * 3.85);
                    }
                }
                "ASP" => {
                    let cg = cb + dir * 1.40;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("OD1", rname, seq, "O", cg + dir * 0.72 + perp * 0.92);
                    push_atom("OD2", rname, seq, "O", cg + dir * 0.72 - perp * 0.92);
                }
                "GLU" => {
                    let cg = cb + dir * 1.42;
                    let cd = cg + dir * 1.36;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("CD", rname, seq, "C", cd);
                    push_atom("OE1", rname, seq, "O", cd + dir * 0.68 + perp * 0.92);
                    push_atom("OE2", rname, seq, "O", cd + dir * 0.68 - perp * 0.92);
                }
                "GLN" => {
                    let cg = cb + dir * 1.42;
                    let cd = cg + dir * 1.36;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("CD", rname, seq, "C", cd);
                    push_atom("OE1", rname, seq, "O", cd + dir * 0.75 + perp * 0.90);
                    push_atom("NE2", rname, seq, "N", cd + dir * 0.75 - perp * 0.90);
                }
                "LYS" => {
                    let cg = cb + dir * 1.38;
                    let cd = cg + dir * 1.32;
                    let ce = cd + dir * 1.32;
                    let nz = ce + dir * 1.32;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("CD", rname, seq, "C", cd);
                    push_atom("CE", rname, seq, "C", ce);
                    push_atom("NZ", rname, seq, "N", nz);
                }
                "ARG" => {
                    let cg = cb + dir * 1.38;
                    let cd = cg + dir * 1.32;
                    let ne = cd + dir * 1.28;
                    let cz = ne + dir * 1.25;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("CD", rname, seq, "C", cd);
                    push_atom("NE", rname, seq, "N", ne);
                    push_atom("CZ", rname, seq, "C", cz);
                    push_atom("NH1", rname, seq, "N", cz + dir * 0.70 + perp * 0.88);
                    push_atom("NH2", rname, seq, "N", cz + dir * 0.70 - perp * 0.88);
                }
                "SER" => {
                    push_atom("OG", rname, seq, "O", cb + dir * 1.25 + perp * 0.65);
                }
                "MET" => {
                    let cg = cb + dir * 1.42;
                    let sd = cg + dir * 1.62;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("SD", rname, seq, "S", sd);
                    push_atom("CE", rname, seq, "C", sd + dir * 1.40 + perp * 0.68);
                }
                "HIS" => {
                    let cg = cb + dir * 1.38;
                    push_atom("CG", rname, seq, "C", cg);
                    push_atom("ND1", rname, seq, "N", cg + dir * 0.78 + perp * 0.88);
                    push_atom("NE2", rname, seq, "N", cg + dir * 1.75 - perp * 0.58);
                }
                "CYS" => {
                    push_atom("SG", rname, seq, "S", cb + dir * 1.55);
                }
                _ => {}
            }
        }
    }

    let n_solute_atoms = atoms.len();
    let solute_positions: Vec<Vec3> = atoms.iter().map(|a| a.position).collect();

    // Key KRAS G12D Switch-II Pocket polar anchors:
    // - ASP12 (oncogenic G12D carboxylate!)
    // - GLU62 (Switch-II acidic rim)
    // - ASP69 (Switch-II helix anchor)
    let asp12_od1 = find_atom_pos(&atoms, 12, "OD1").unwrap_or(Vec3::new(22.0, 15.8, 19.0));
    let asp12_od2 = find_atom_pos(&atoms, 12, "OD2").unwrap_or(Vec3::new(21.2, 16.2, 18.2));
    let asp12_mid = (asp12_od1 + asp12_od2) * 0.5;

    let glu62_oe1 = find_atom_pos(&atoms, 62, "OE1").unwrap_or(Vec3::new(23.5, 21.5, 21.0));
    let glu62_oe2 = find_atom_pos(&atoms, 62, "OE2").unwrap_or(Vec3::new(22.8, 21.0, 20.5));
    let glu62_mid = (glu62_oe1 + glu62_oe2) * 0.5;

    let asp69_od1 = find_atom_pos(&atoms, 69, "OD1").unwrap_or(Vec3::new(19.0, 22.8, 17.5));
    let asp69_od2 = find_atom_pos(&atoms, 69, "OD2").unwrap_or(Vec3::new(18.2, 22.5, 17.0));
    let asp69_mid = (asp69_od1 + asp69_od2) * 0.5;

    // 3 HAPPY structural/bridging waters chelating G12D (ASP12), GLU62, and ASP69!
    let happy_asp12 = relax_water_center(
        asp12_mid + (pocket_center - asp12_mid).normalize() * 2.85,
        &solute_positions,
        &[asp12_od1, asp12_od2],
        2.70,
        2.95,
    );
    let happy_asp12_dip = (asp12_mid - happy_asp12).normalize();

    let happy_glu62 = relax_water_center(
        glu62_mid + (pocket_center - glu62_mid).normalize() * 2.85,
        &solute_positions,
        &[glu62_oe1, glu62_oe2],
        2.70,
        2.95,
    );
    let happy_glu62_dip = (glu62_mid - happy_glu62).normalize();

    let happy_asp69 = relax_water_center(
        asp69_mid + (pocket_center - asp69_mid).normalize() * 2.85,
        &solute_positions,
        &[asp69_od1, asp69_od2],
        2.70,
        2.95,
    );
    let happy_asp69_dip = (asp69_mid - happy_asp69).normalize();

    // 3 UNHAPPY waters trapped inside the deep hydrophobic Switch-II subpocket (VAL9 / MET72 / PHE78 / TYR96 / ILE100)
    // These are the classic MRTX1133 ethynyl-naphthyl displacement targets!
    let unhappy1 = relax_water_center(
        Vec3::new(16.2, 18.4, 16.6),
        &solute_positions,
        &[],
        3.05,
        3.05,
    );
    let unhappy2 = relax_water_center(
        Vec3::new(15.4, 16.4, 18.6),
        &solute_positions,
        &[],
        3.05,
        3.05,
    );
    let unhappy3 = relax_water_center(
        Vec3::new(17.8, 17.6, 15.2),
        &solute_positions,
        &[],
        3.05,
        3.05,
    );

    // 2 MARGINAL waters near the Switch-II solvent-exposed rim (GLN99 / ARG68)
    let marginal1 = relax_water_center(
        Vec3::new(19.8, 19.6, 21.8),
        &solute_positions,
        &[],
        2.95,
        2.95,
    );
    let marginal2 = relax_water_center(
        Vec3::new(22.2, 18.8, 20.6),
        &solute_positions,
        &[],
        2.95,
        2.95,
    );

    let motifs = vec![
        // 3 Unhappy Deep Hydrophobic Switch-II Subpocket Waters
        ScriptedWaterMotif {
            center: unhappy1,
            dipole_dir: Vec3::new(0.5, 0.7, -0.45).normalize(),
            sigma_pos: 0.16,
            sigma_ang: 0.15,
            occupancy: 0.95,
        },
        ScriptedWaterMotif {
            center: unhappy2,
            dipole_dir: Vec3::new(-0.4, 0.8, 0.45).normalize(),
            sigma_pos: 0.19,
            sigma_ang: 0.18,
            occupancy: 0.89,
        },
        ScriptedWaterMotif {
            center: unhappy3,
            dipole_dir: Vec3::new(0.75, -0.35, 0.55).normalize(),
            sigma_pos: 0.20,
            sigma_ang: 0.20,
            occupancy: 0.86,
        },
        // 3 Happy Structural / Salt-Bridge Waters (G12D ASP12, GLU62, ASP69)
        ScriptedWaterMotif {
            center: happy_asp12,
            dipole_dir: happy_asp12_dip,
            sigma_pos: 0.23,
            sigma_ang: 0.28,
            occupancy: 0.96,
        },
        ScriptedWaterMotif {
            center: happy_glu62,
            dipole_dir: happy_glu62_dip,
            sigma_pos: 0.24,
            sigma_ang: 0.30,
            occupancy: 0.92,
        },
        ScriptedWaterMotif {
            center: happy_asp69,
            dipole_dir: happy_asp69_dip,
            sigma_pos: 0.25,
            sigma_ang: 0.30,
            occupancy: 0.88,
        },
        // 2 Marginal Switch-II Rim Waters
        ScriptedWaterMotif {
            center: marginal1,
            dipole_dir: Vec3::new(-0.3, -0.7, 0.6).normalize(),
            sigma_pos: 0.32,
            sigma_ang: 0.48,
            occupancy: 0.72,
        },
        ScriptedWaterMotif {
            center: marginal2,
            dipole_dir: Vec3::new(-0.7, -0.4, -0.5).normalize(),
            sigma_pos: 0.34,
            sigma_ang: 0.52,
            occupancy: 0.68,
        },
    ];

    let n_scripted = motifs.len();
    let n_bulk_waters = 250usize;
    let total_waters = n_scripted + n_bulk_waters;

    let motif_centers: Vec<Vec3> = motifs.iter().map(|m| m.center).collect();
    let mut initial_water_coords: Vec<(Vec3, Vec3, Vec3)> = Vec::with_capacity(total_waters);
    for m in &motifs {
        initial_water_coords.push(build_water_pose(m.center, m.dipole_dir, 0.0));
    }
    let mut placed_bulk: Vec<Vec3> = Vec::with_capacity(n_bulk_waters);
    for _ in 0..n_bulk_waters {
        let o = sample_bulk_water_pos(
            &mut rng,
            box_dims,
            pocket_center,
            &solute_positions,
            &motif_centers,
            &placed_bulk,
        );
        placed_bulk.push(o);
        let dir = random_unit_vec(&mut rng);
        let roll = rng.random_range(0.0..(2.0 * PI));
        initial_water_coords.push(build_water_pose(o, dir, roll));
    }

    for (w_idx, &(o, h1, h2)) in initial_water_coords.iter().enumerate() {
        let rseq = 200 + (w_idx as i32) + 1;
        let idx_o = atoms.len();
        atoms.push(make_atom(
            idx_o,
            idx_o + 1,
            "O".to_string(),
            "HOH".to_string(),
            "W".to_string(),
            rseq,
            "O".to_string(),
            o,
        ));
        let idx_h1 = atoms.len();
        atoms.push(make_atom(
            idx_h1,
            idx_h1 + 1,
            "H1".to_string(),
            "HOH".to_string(),
            "W".to_string(),
            rseq,
            "H".to_string(),
            h1,
        ));
        let idx_h2 = atoms.len();
        atoms.push(make_atom(
            idx_h2,
            idx_h2 + 1,
            "H2".to_string(),
            "HOH".to_string(),
            "W".to_string(),
            rseq,
            "H".to_string(),
            h2,
        ));
    }

    let mut topo = Topology {
        name: "KRAS G12D Switch-II Pocket (S-IIP · TIP3P Benchmark)".to_string(),
        atoms,
        waters: Vec::new(),
        solute_indices: Vec::new(),
        box_dims: Some(box_dims),
    };
    finalize_topology(&mut topo, WaterModel::Tip3p);

    // Synthesize multi-frame MD trajectory
    let n_frames = n_frames.max(20);
    let mut frames = Vec::with_capacity(n_frames);
    for f_idx in 0..n_frames {
        let mut coords = Vec::with_capacity(topo.atoms.len());
        for &sp in solute_positions.iter().take(n_solute_atoms) {
            coords.push(sp + gauss_vec3(&mut rng, 0.05));
        }
        for m in &motifs {
            let occupied = rng.random::<f64>() < m.occupancy;
            let (o, h1, h2) = if occupied {
                let o_pos = m.center + gauss_vec3(&mut rng, m.sigma_pos);
                let dip = perturb_unit_vec(&mut rng, m.dipole_dir, m.sigma_ang);
                let roll = gauss_scalar(&mut rng, m.sigma_ang * 1.15);
                build_water_pose(o_pos, dip, roll)
            } else {
                let o_pos = sample_outer_bulk(&mut rng, box_dims, pocket_center);
                let dip = random_unit_vec(&mut rng);
                let roll = rng.random_range(0.0..(2.0 * PI));
                build_water_pose(o_pos, dip, roll)
            };
            coords.push(o);
            coords.push(h1);
            coords.push(h2);
        }
        let mut frame_bulk: Vec<Vec3> = Vec::with_capacity(n_bulk_waters);
        for _ in 0..n_bulk_waters {
            let o_pos = sample_bulk_water_pos(
                &mut rng,
                box_dims,
                pocket_center,
                &solute_positions,
                &motif_centers,
                &frame_bulk,
            );
            frame_bulk.push(o_pos);
            let dip = random_unit_vec(&mut rng);
            let roll = rng.random_range(0.0..(2.0 * PI));
            let (o, h1, h2) = build_water_pose(o_pos, dip, roll);
            coords.push(o);
            coords.push(h1);
            coords.push(h2);
        }

        frames.push(Frame {
            index: f_idx,
            time_ps: f_idx as f64 * 2.0,
            coords,
            box_dims: Some(box_dims),
        });
    }

    // Two realistic KRAS G12D Switch-II ligands for interactive displacement scoring & PandaMap!
    let core_hit = LigandStructure {
        name: "Core-01 (S-IIP Hit)".to_string(),
        description: "Initial pyridopyrimidine core engaging the Switch-II rim near ASP12/GLU62 without reaching the deep hydrophobic VAL9/MET72/TYR96 subpocket.".to_string(),
        atoms: vec![
            lig_atom("N1", "N", [19.4, 19.2, 21.4]),
            lig_atom("C2", "C", [20.6, 19.5, 20.9]),
            lig_atom("N3", "N", [21.6, 18.8, 21.4]),
            lig_atom("C4", "C", [21.3, 17.8, 22.3]),
            lig_atom("C5", "C", [20.0, 17.5, 22.8]),
            lig_atom("C6", "C", [19.0, 18.2, 22.3]),
            lig_atom("N7", "N", [22.2, 17.1, 22.8]),
        ],
    };

    let mrtx_lead = LigandStructure {
        name: "MRTX-Lead (Naphthyl-Alkyne)".to_string(),
        description: "MRTX1133-inspired KRAS G12D lead extending an 8-ethynylnaphthyl warhead directly into the unhappy hydrophobic Switch-II waters while preserving happy ASP12/GLU62 bridging waters.".to_string(),
        atoms: vec![
            // Pyridopyrimidine core
            lig_atom("N1", "N", [19.4, 19.2, 21.4]),
            lig_atom("C2", "C", [20.6, 19.5, 20.9]),
            lig_atom("N3", "N", [21.6, 18.8, 21.4]),
            lig_atom("C4", "C", [21.3, 17.8, 22.3]),
            lig_atom("C5", "C", [20.0, 17.5, 22.8]),
            lig_atom("C6", "C", [19.0, 18.2, 22.3]),
            // Bridge into deep hydrophobic Switch-II pocket
            lig_atom("C7", "C", [18.1, 18.6, 20.2]),
            lig_atom("C8", "C", [17.2, 18.4, 18.9]),
            // Naphthyl-alkyne warhead displacing unhappy1, unhappy2, unhappy3!
            lig_atom("C9", "C", [unhappy1.x, unhappy1.y, unhappy1.z]),
            lig_atom("C10", "C", [unhappy2.x + 0.1, unhappy2.y + 0.1, unhappy2.z]),
            lig_atom("C11", "C", [unhappy3.x, unhappy3.y, unhappy3.z]),
            lig_atom("F1", "F", [unhappy1.x - 1.2, unhappy1.y + 0.4, unhappy1.z - 0.3]),
            lig_atom("O1", "O", [unhappy2.x + 1.2, unhappy2.y - 0.6, unhappy2.z + 0.4]),
        ],
    };

    let config = GistConfig {
        center: Some(pocket_center.to_array()),
        box_size: [16.0, 16.0, 16.0],
        grid_spacing: 0.5,
        temperature_k: 300.0,
        water_model: WaterModel::Tip3p,
        cutoff: 9.0,
        knn_k: 1,
        hsa_density_threshold: 2.0,
        hsa_site_radius: 1.0,
        hsa_exclusion_radius: 2.2,
        hsa_min_occupancy: 0.25,
        auto_align: true,
        ..GistConfig::default()
    };

    (topo, frames, vec![core_hit, mrtx_lead], config)
}

fn relax_water_center(
    mut p: Vec3,
    solute: &[Vec3],
    hbond_anchors: &[Vec3],
    min_anchor_dist: f64,
    min_other_dist: f64,
) -> Vec3 {
    for _ in 0..80 {
        let mut push = Vec3::zero();
        for &s in solute {
            let is_anchor = hbond_anchors.iter().any(|a| a.dist_sq(s) < 0.01);
            let min_d = if is_anchor {
                min_anchor_dist
            } else {
                min_other_dist
            };
            let delta = p - s;
            let d = delta.norm();
            if d < min_d && d > 1e-4 {
                push = push + delta * ((min_d - d) / d) * 0.45;
            }
        }
        if push.norm_sq() < 1e-6 {
            break;
        }
        p = p + push;
    }
    p
}

fn lig_atom(name: &str, elem: &str, pos: [f64; 3]) -> LigandAtom {
    LigandAtom {
        name: name.to_string(),
        radius: vdw_radius(elem),
        element: elem.to_string(),
        pos,
    }
}

fn find_atom_pos(atoms: &[Atom], res_seq: i32, atom_name: &str) -> Option<Vec3> {
    atoms
        .iter()
        .find(|a| a.res_seq == res_seq && a.name == atom_name)
        .map(|a| a.position)
}

fn build_water_pose(o: Vec3, dipole_dir: Vec3, roll_rad: f64) -> (Vec3, Vec3, Vec3) {
    let x = dipole_dir.normalize();
    let ref_v = if x.x.abs() < 0.85 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = x.cross(ref_v).normalize();
    let v = x.cross(u).normalize();
    let y = (u * roll_rad.cos() + v * roll_rad.sin()).normalize();

    let dx = x * (OH_LEN * HALF_HOH_ANGLE.cos());
    let dy = y * (OH_LEN * HALF_HOH_ANGLE.sin());
    let h1 = o + dx + dy;
    let h2 = o + dx - dy;
    (o, h1, h2)
}

fn gauss_scalar(rng: &mut StdRng, sigma: f64) -> f64 {
    let u1: f64 = rng.random_range(1e-9..1.0);
    let u2: f64 = rng.random_range(0.0..1.0);
    (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos() * sigma
}

fn gauss_vec3(rng: &mut StdRng, sigma: f64) -> Vec3 {
    Vec3::new(
        gauss_scalar(rng, sigma),
        gauss_scalar(rng, sigma),
        gauss_scalar(rng, sigma),
    )
}

fn random_unit_vec(rng: &mut StdRng) -> Vec3 {
    let z = rng.random_range(-1.0..1.0);
    let phi = rng.random_range(0.0..(2.0 * PI));
    let r = (1.0f64 - z * z).max(0.0).sqrt();
    Vec3::new(r * phi.cos(), r * phi.sin(), z)
}

fn perturb_unit_vec(rng: &mut StdRng, dir: Vec3, sigma_rad: f64) -> Vec3 {
    (dir + gauss_vec3(rng, sigma_rad)).normalize()
}

fn sample_outer_bulk(rng: &mut StdRng, box_dims: Vec3, center: Vec3) -> Vec3 {
    for _ in 0..40 {
        let p = Vec3::new(
            rng.random_range(1.0..(box_dims.x - 1.0)),
            rng.random_range(1.0..(box_dims.y - 1.0)),
            rng.random_range(1.0..(box_dims.z - 1.0)),
        );
        if p.dist(center) > 12.5 {
            return p;
        }
    }
    Vec3::new(2.0, 2.0, 2.0)
}

fn sample_bulk_water_pos(
    rng: &mut StdRng,
    box_dims: Vec3,
    center: Vec3,
    solute: &[Vec3],
    motifs: &[Vec3],
    existing_bulk: &[Vec3],
) -> Vec3 {
    for _ in 0..40 {
        let p = Vec3::new(
            rng.random_range(1.0..(box_dims.x - 1.0)),
            rng.random_range(1.0..(box_dims.y - 1.0)),
            rng.random_range(1.0..(box_dims.z - 1.0)),
        );
        if p.dist(center) < 6.0 {
            continue;
        }
        if motifs.iter().any(|&m| m.dist_sq(p) < 2.75 * 2.75) {
            continue;
        }
        if solute.iter().any(|&s| s.dist_sq(p) < 2.85 * 2.85) {
            continue;
        }
        if existing_bulk.iter().any(|&b| b.dist_sq(p) < 2.65 * 2.65) {
            continue;
        }
        return p;
    }
    Vec3::new(2.5, 2.5, 2.5)
}

fn write_ligand_pdb(path: &Path, lig: &LigandStructure) -> Result<()> {
    let mut f = fs::File::create(path)?;
    use std::io::Write;
    writeln!(f, "REMARK   1 RustWater Sample Ligand: {}", lig.name)?;
    writeln!(f, "REMARK   2 {}", lig.description)?;
    for (i, a) in lig.atoms.iter().enumerate() {
        writeln!(
            f,
            "HETATM{:5} {:<4} LIG L   1    {:8.3}{:8.3}{:8.3}  1.00  0.00          {:>2}",
            i + 1,
            &a.name[..a.name.len().min(4)],
            a.pos[0],
            a.pos[1],
            a.pos[2],
            &a.element[..a.element.len().min(2)]
        )?;
    }
    writeln!(f, "END")?;
    Ok(())
}
