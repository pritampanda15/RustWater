pub mod gro;
pub mod pdb;
pub mod prmtop;
pub mod psf;
pub mod top;

use crate::forcefield::{assign_default_atom_params, is_water_residue};
use crate::types::{Atom, Topology, Vec3, WaterModel, WaterMolecule};
use anyhow::{bail, Context, Result};
use std::path::Path;

/// Load a topology from `.pdb`, `.gro`, `.prmtop`, or `.psf` (auto-detected by extension).
pub fn load_topology(path: &Path, water_model: WaterModel) -> Result<Topology> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_lowercase();

    let mut topo = match ext.as_str() {
        "pdb" | "ent" => pdb::parse_pdb(path)?,
        "gro" => gro::parse_gro(path)?,
        "prmtop" | "parm7" | "top" => prmtop::parse_prmtop(path)?,
        "psf" => psf::parse_psf(path)?,
        other => bail!("Unsupported topology format '.{other}'. Expected .pdb, .gro, .prmtop, or .psf"),
    };

    finalize_topology(&mut topo, water_model);
    Ok(topo)
}

/// Apply optional force-field parameters (charges & LJ) from a `.prmtop`, `.psf`, or GROMACS `.top`/`.itp` onto an existing coordinate topology.
pub fn apply_parameters_from(topo: &mut Topology, param_path: &Path, water_model: WaterModel) -> Result<()> {
    let ext = param_path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_lowercase();

    if ext == "top" || ext == "itp" {
        top::apply_gromacs_top_charges(topo, param_path)?;
        finalize_topology(topo, water_model);
        return Ok(());
    }

    let param_topo = match ext.as_str() {
        "prmtop" | "parm7" => prmtop::parse_prmtop(param_path)?,
        "psf" => psf::parse_psf(param_path)?,
        other => bail!("Unsupported parameter topology '.{other}'. Expected .prmtop, .psf, .top, or .itp"),
    };

    if param_topo.atoms.len() != topo.atoms.len() {
        bail!(
            "Atom count mismatch: coordinate topology has {} atoms, parameter file has {} atoms",
            topo.atoms.len(),
            param_topo.atoms.len()
        );
    }

    for (dst, src) in topo.atoms.iter_mut().zip(param_topo.atoms.iter()) {
        dst.charge = src.charge;
        if src.lj_sigma > 0.0 {
            dst.lj_sigma = src.lj_sigma;
            dst.lj_epsilon = src.lj_epsilon;
        }
    }
    finalize_topology(topo, water_model);
    Ok(())
}

/// Group water molecules, assign default force-field parameters where missing, and index solute atoms.
pub fn finalize_topology(topo: &mut Topology, water_model: WaterModel) {
    topo.waters.clear();
    topo.solute_indices.clear();

    let solute_has_hydrogens = topo
        .atoms
        .iter()
        .any(|a| !is_water_residue(&a.res_name) && !is_ion_residue(&a.res_name) && a.element.eq_ignore_ascii_case("H"));

    for atom in &mut topo.atoms {
        atom.is_water = is_water_residue(&atom.res_name);
        atom.is_solute = !atom.is_water && !is_ion_residue(&atom.res_name);
        assign_default_atom_params(atom, water_model, solute_has_hydrogens);
    }

    // Group waters by contiguous residue (res_seq + chain_id)
    let mut i = 0;
    let n = topo.atoms.len();
    while i < n {
        if topo.atoms[i].is_water {
            let res_seq = topo.atoms[i].res_seq;
            let chain = topo.atoms[i].chain_id.clone();
            let start = i;
            while i < n
                && topo.atoms[i].is_water
                && topo.atoms[i].res_seq == res_seq
                && topo.atoms[i].chain_id == chain
            {
                i += 1;
            }
            let slice = &topo.atoms[start..i];
            let mut o_idx = None;
            let mut h_indices = Vec::with_capacity(2);
            let mut ep_idx = None;

            for a in slice {
                let elem = a.element.to_uppercase();
                let name = a.name.to_uppercase();
                if elem == "O" || name.starts_with('O') {
                    o_idx = Some(a.index);
                } else if elem == "H" || name.starts_with('H') || name.starts_with("1H") || name.starts_with("2H") {
                    h_indices.push(a.index);
                } else {
                    ep_idx = Some(a.index);
                }
            }

            if let (Some(o), Some(&h1), Some(&h2)) = (o_idx, h_indices.first(), h_indices.get(1)) {
                topo.waters.push(WaterMolecule {
                    o_idx: o,
                    h1_idx: h1,
                    h2_idx: h2,
                    ep_idx,
                    res_seq,
                });
            }
        } else {
            if topo.atoms[i].is_solute {
                topo.solute_indices.push(topo.atoms[i].index);
            }
            i += 1;
        }
    }
}

pub fn is_ion_residue(res_name: &str) -> bool {
    matches!(
        res_name.trim().to_uppercase().as_str(),
        "NA" | "NA+" | "SOD" | "CL" | "CL-" | "CLA" | "K" | "K+" | "POT" | "MG" | "CA" | "CAL"
    )
}

pub fn is_lipid_residue(res_name: &str) -> bool {
    matches!(
        res_name.trim().to_uppercase().as_str(),
        "POPC" | "POPE" | "POPS" | "POPG" | "DPPC" | "DOPC" | "DMPC" | "DSPC" | "CHL1" | "CHOL"
            | "SSM" | "PSM" | "DLPC" | "SOPC" | "SDPC" | "MEMB"
    )
}

pub fn is_standard_protein_residue(res_name: &str) -> bool {
    matches!(
        res_name.trim().to_uppercase().as_str(),
        "ALA" | "ARG" | "ASN" | "ASP" | "CYS" | "GLN" | "GLU" | "GLY" | "HIS" | "HSD" | "HSE"
            | "HSP" | "HID" | "HIE" | "HIP" | "ILE" | "LEU" | "LYS" | "MET" | "PHE" | "PRO"
            | "SER" | "THR" | "TRP" | "TYR" | "VAL" | "CYX" | "ASH" | "GLH" | "LYN"
    )
}

/// Helper to build a default Atom record before parameter assignment.
pub fn make_atom(
    index: usize,
    serial: usize,
    name: String,
    res_name: String,
    chain_id: String,
    res_seq: i32,
    element: String,
    position: Vec3,
) -> Atom {
    Atom {
        index,
        serial,
        name,
        res_name,
        chain_id,
        res_seq,
        element,
        position,
        charge: 0.0,
        lj_sigma: 0.0,
        lj_epsilon: 0.0,
        is_water: false,
        is_solute: false,
        is_backbone: false,
        is_hbond_donor: false,
        is_hbond_acceptor: false,
    }
}

/// Extract ligand atoms from a small-molecule PDB or SDF/MOL file for displacement scoring.
pub fn load_ligand_atoms(path: &Path) -> Result<crate::types::LigandStructure> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_lowercase();
    let content = std::fs::read_to_string(path)
        .with_context(|| format!("Failed to read ligand file {}", path.display()))?;
    let name = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("Ligand")
        .to_string();

    let mut atoms = Vec::new();
    if ext == "sdf" || ext == "mol" {
        let lines: Vec<&str> = content.lines().collect();
        if lines.len() >= 4 {
            let counts = lines[3];
            let natoms: usize = counts.get(0..3).unwrap_or("0").trim().parse().unwrap_or(0);
            for (idx, line) in lines.iter().skip(4).take(natoms).enumerate() {
                if line.len() >= 34 {
                    let x: f64 = line[0..10].trim().parse().unwrap_or(0.0);
                    let y: f64 = line[10..20].trim().parse().unwrap_or(0.0);
                    let z: f64 = line[20..30].trim().parse().unwrap_or(0.0);
                    let elem = line[31..34.min(line.len())].trim().to_uppercase();
                    if elem != "H" {
                        atoms.push(crate::types::LigandAtom {
                            name: format!("{elem}{}", idx + 1),
                            radius: crate::forcefield::vdw_radius(&elem),
                            element: elem,
                            pos: [x, y, z],
                        });
                    }
                }
            }
        }
    } else {
        // PDB HETATM / ATOM records
        for line in content.lines() {
            if (line.starts_with("HETATM") || line.starts_with("ATOM  ")) && line.len() >= 54 {
                let res_name = line.get(17..20).unwrap_or("").trim();
                if is_water_residue(res_name) {
                    continue;
                }
                let atom_name = line.get(12..16).unwrap_or("C").trim().to_string();
                let x: f64 = line[30..38].trim().parse().unwrap_or(0.0);
                let y: f64 = line[38..46].trim().parse().unwrap_or(0.0);
                let z: f64 = line[46..54].trim().parse().unwrap_or(0.0);
                let elem = line
                    .get(76..78)
                    .map(|s| s.trim().to_uppercase())
                    .filter(|s| !s.is_empty())
                    .unwrap_or_else(|| crate::forcefield::infer_element(&atom_name, res_name));
                if elem != "H" {
                    atoms.push(crate::types::LigandAtom {
                        name: atom_name,
                        radius: crate::forcefield::vdw_radius(&elem),
                        element: elem,
                        pos: [x, y, z],
                    });
                }
            }
        }
    }

    if atoms.is_empty() {
        bail!("No heavy ligand atoms found in {}", path.display());
    }

    Ok(crate::types::LigandStructure {
        name,
        description: format!("Loaded from {}", path.display()),
        atoms,
    })
}
