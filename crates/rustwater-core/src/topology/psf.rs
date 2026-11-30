use crate::forcefield::infer_element;
use crate::topology::make_atom;
use crate::types::{Topology, Vec3};
use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Parse a CHARMM / NAMD `.psf` topology file (extracts atom names, residues, segment/chain, and partial charges).
pub fn parse_psf(path: &Path) -> Result<Topology> {
    let file = File::open(path).with_context(|| format!("Failed to open PSF {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut lines = reader.lines();

    let mut natoms: Option<usize> = None;
    for line_res in &mut lines {
        let line = line_res?;
        if line.contains("!NATOM") {
            let count_str = line.split_whitespace().next().unwrap_or("0");
            natoms = Some(count_str.parse().context("Invalid !NATOM count in PSF")?);
            break;
        }
    }

    let natoms = match natoms {
        Some(n) => n,
        None => bail!("PSF file missing !NATOM section"),
    };

    let mut atoms = Vec::with_capacity(natoms);
    for idx in 0..natoms {
        let line = lines
            .next()
            .transpose()?
            .ok_or_else(|| anyhow::anyhow!("PSF truncated at atom {idx}"))?;
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 7 {
            bail!("Malformed PSF atom line at index {idx}: '{line}'");
        }
        let serial: usize = parts[0].parse().unwrap_or(idx + 1);
        let seg = parts[1];
        let chain_id = seg.chars().next().unwrap_or('A').to_string();
        let res_seq: i32 = parts[2].parse().unwrap_or(1);
        let res_name = parts[3].to_string();
        let atom_name = parts[4].to_string();
        let charge: f64 = parts[6].parse().unwrap_or(0.0);
        let elem = infer_element(&atom_name, &res_name);

        let mut atom = make_atom(
            idx,
            serial,
            atom_name,
            res_name,
            chain_id,
            res_seq,
            elem,
            Vec3::zero(),
        );
        atom.charge = charge;
        atoms.push(atom);
    }

    let name = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("psf_system")
        .to_string();

    Ok(Topology {
        name,
        atoms,
        waters: Vec::new(),
        solute_indices: Vec::new(),
        box_dims: None,
    })
}
