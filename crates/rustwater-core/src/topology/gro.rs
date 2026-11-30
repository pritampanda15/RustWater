use crate::forcefield::infer_element;
use crate::topology::make_atom;
use crate::types::{Topology, Vec3};
use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Parse a GROMACS `.gro` coordinate topology file (converts nm -> Angstroms).
pub fn parse_gro(path: &Path) -> Result<Topology> {
    let file = File::open(path).with_context(|| format!("Failed to open GRO {}", path.display()))?;
    let mut lines = BufReader::new(file).lines();

    let title = lines
        .next()
        .transpose()?
        .unwrap_or_else(|| "gro_system".to_string())
        .trim()
        .to_string();
    let natoms_line = lines
        .next()
        .transpose()?
        .ok_or_else(|| anyhow::anyhow!("GRO file truncated at atom count"))?;
    let natoms: usize = natoms_line
        .trim()
        .parse()
        .context("Invalid atom count in GRO file")?;

    let mut atoms = Vec::with_capacity(natoms);
    for idx in 0..natoms {
        let line = lines
            .next()
            .transpose()?
            .ok_or_else(|| anyhow::anyhow!("GRO file ended early at atom {idx}"))?;
        if line.len() < 44 {
            bail!("Malformed GRO atom line at index {idx}: '{line}'");
        }
        let res_seq: i32 = line[0..5].trim().parse().unwrap_or(1);
        let res_name = line[5..10].trim().to_string();
        let atom_name = line[10..15].trim().to_string();
        let serial: usize = line[15..20].trim().parse().unwrap_or(idx + 1);
        // GROMACS coordinates are in nm -> * 10.0 to Angstroms
        let x: f64 = line[20..28].trim().parse::<f64>().unwrap_or(0.0) * 10.0;
        let y: f64 = line[28..36].trim().parse::<f64>().unwrap_or(0.0) * 10.0;
        let z: f64 = line[36..44].trim().parse::<f64>().unwrap_or(0.0) * 10.0;
        let elem = infer_element(&atom_name, &res_name);

        atoms.push(make_atom(
            idx,
            serial,
            atom_name,
            res_name,
            "A".to_string(),
            res_seq,
            elem,
            Vec3::new(x, y, z),
        ));
    }

    let box_dims = if let Some(Ok(box_line)) = lines.next() {
        let parts: Vec<f64> = box_line
            .split_whitespace()
            .filter_map(|s| s.parse::<f64>().ok())
            .collect();
        if parts.len() >= 3 && parts[0] > 0.0 && parts[1] > 0.0 && parts[2] > 0.0 {
            Some(Vec3::new(parts[0] * 10.0, parts[1] * 10.0, parts[2] * 10.0))
        } else {
            None
        }
    } else {
        None
    };

    Ok(Topology {
        name: if title.is_empty() {
            "gro_system".to_string()
        } else {
            title
        },
        atoms,
        waters: Vec::new(),
        solute_indices: Vec::new(),
        box_dims,
    })
}
