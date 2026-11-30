use crate::types::Topology;
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::fs;
use std::path::Path;

/// Atom charge record parsed from a GROMACS `.top` or `.itp` `[ atoms ]` section.
#[derive(Debug, Clone)]
pub struct TopAtomCharge {
    pub res_name: String,
    pub atom_name: String,
    pub charge: f64,
}

/// Apply exact partial charges from a GROMACS `.top` or `.itp` file onto an existing Topology.
/// Supports `#include "..."` directives (relative to the `.top` directory), `[ moleculetype ]`,
/// `[ atoms ]`, and `[ molecules ]` expansion. If a standalone single-molecule `.itp` (like a ligand
/// `LIG.itp`) is passed, its charges are matched by `(res_name, atom_name)` onto all matching atoms!
pub fn apply_gromacs_top_charges(topo: &mut Topology, path: &Path) -> Result<usize> {
    let mut moltypes: HashMap<String, Vec<TopAtomCharge>> = HashMap::new();
    let mut molecules_order: Vec<(String, usize)> = Vec::new();
    let mut visited = std::collections::HashSet::new();

    parse_top_recursive(path, &mut moltypes, &mut molecules_order, &mut visited)?;

    // Build flat charge stream if [ molecules ] matches total atom count
    let mut flat_charges: Vec<f64> = Vec::new();
    if !molecules_order.is_empty() {
        for (mname, count) in &molecules_order {
            if let Some(atoms) = moltypes.get(mname) {
                for _ in 0..*count {
                    for a in atoms {
                        flat_charges.push(a.charge);
                    }
                }
            }
        }
    }

    if flat_charges.len() == topo.atoms.len() {
        for (dst, &q) in topo.atoms.iter_mut().zip(flat_charges.iter()) {
            dst.charge = q;
        }
        return Ok(flat_charges.len());
    }

    // Fallback: match by (RES_NAME, ATOM_NAME) — works seamlessly for standalone ligand `.itp` files!
    let mut by_key: HashMap<(String, String), f64> = HashMap::new();
    for atoms in moltypes.values() {
        for a in atoms {
            by_key.insert((a.res_name.to_uppercase(), a.atom_name.to_uppercase()), a.charge);
        }
    }

    if by_key.is_empty() {
        bail!("No [ atoms ] charge entries found in {}", path.display());
    }

    let mut matched = 0usize;
    for atom in &mut topo.atoms {
        let key = (atom.res_name.to_uppercase(), atom.name.to_uppercase());
        if let Some(&q) = by_key.get(&key) {
            atom.charge = q;
            matched += 1;
        }
    }
    Ok(matched)
}

fn parse_top_recursive(
    path: &Path,
    moltypes: &mut HashMap<String, Vec<TopAtomCharge>>,
    molecules: &mut Vec<(String, usize)>,
    visited: &mut std::collections::HashSet<String>,
) -> Result<()> {
    let canon = path.to_string_lossy().to_string();
    if !visited.insert(canon) {
        return Ok(());
    }
    let content = fs::read_to_string(path)
        .with_context(|| format!("Failed to read GROMACS topology {}", path.display()))?;
    let base_dir = path.parent().unwrap_or_else(|| Path::new("."));

    let mut section = String::new();
    let mut current_mol = String::new();

    for raw_line in content.lines() {
        // Strip comments starting with ';'
        let line = raw_line.split(';').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix("#include") {
            let inc = rest.trim().trim_matches('"').trim_matches('\'');
            let inc_path = base_dir.join(inc);
            if inc_path.exists() {
                let _ = parse_top_recursive(&inc_path, moltypes, molecules, visited);
            }
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        if line.starts_with('[') && line.ends_with(']') {
            section = line[1..line.len() - 1].trim().to_lowercase();
            continue;
        }

        let parts: Vec<&str> = line.split_whitespace().collect();
        match section.as_str() {
            "moleculetype" => {
                if let Some(&name) = parts.first() {
                    current_mol = name.to_string();
                    moltypes.entry(current_mol.clone()).or_default();
                }
            }
            "atoms" => {
                // Format: nr type resnr residue atom cgnr charge [mass]
                if parts.len() >= 7 && !current_mol.is_empty() {
                    if let Ok(q) = parts[6].parse::<f64>() {
                        moltypes.entry(current_mol.clone()).or_default().push(TopAtomCharge {
                            res_name: parts[3].to_string(),
                            atom_name: parts[4].to_string(),
                            charge: q,
                        });
                    }
                }
            }
            "molecules" => {
                if parts.len() >= 2 {
                    if let Ok(cnt) = parts[1].parse::<usize>() {
                        molecules.push((parts[0].to_string(), cnt));
                    }
                }
            }
            _ => {}
        }
    }
    Ok(())
}
