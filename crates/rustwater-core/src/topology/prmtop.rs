use crate::forcefield::infer_element;
use crate::topology::make_atom;
use crate::types::{Topology, Vec3};
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// AMBER charge scaling factor (PRMTOP stores q * 18.2223).
const AMBER_CHARGE_SCALE: f64 = 18.2223;

/// Parse an AMBER `.prmtop` topology file extracting atom names, residues, partial charges,
/// and exact Lennard-Jones sigma/epsilon parameters from A/B coefficient tables.
pub fn parse_prmtop(path: &Path) -> Result<Topology> {
    let file = File::open(path).with_context(|| format!("Failed to open PRMTOP {}", path.display()))?;
    let reader = BufReader::new(file);

    let mut sections: HashMap<String, Vec<String>> = HashMap::new();
    let mut current_flag: Option<String> = None;

    for line_res in reader.lines() {
        let line = line_res?;
        if let Some(rest) = line.strip_prefix("%FLAG") {
            current_flag = Some(rest.trim().to_string());
        } else if line.starts_with("%FORMAT") || line.starts_with("%VERSION") || line.starts_with("%COMMENT") {
            continue;
        } else if let Some(ref flag) = current_flag {
            sections.entry(flag.clone()).or_default().push(line);
        }
    }

    let pointers: Vec<usize> = parse_ints(sections.get("POINTERS"));
    if pointers.len() < 12 {
        bail!("Invalid PRMTOP: missing POINTERS section");
    }
    let natom = pointers[0];
    let ntypes = pointers[1];

    let atom_names = parse_fixed_strings(sections.get("ATOM_NAME"), 4, natom);
    let charges: Vec<f64> = parse_floats(sections.get("CHARGE"))
        .into_iter()
        .map(|q| q / AMBER_CHARGE_SCALE)
        .collect();
    let atom_type_idx: Vec<usize> = parse_ints(sections.get("ATOM_TYPE_INDEX"));
    let nonbonded_idx: Vec<isize> = parse_isizes(sections.get("NONBONDED_PARM_INDEX"));
    let lj_acoef: Vec<f64> = parse_floats(sections.get("LENNARD_JONES_ACOEF"));
    let lj_bcoef: Vec<f64> = parse_floats(sections.get("LENNARD_JONES_BCOEF"));
    let res_labels = parse_fixed_strings(sections.get("RESIDUE_LABEL"), 4, pointers[11]);
    let res_pointers: Vec<usize> = parse_ints(sections.get("RESIDUE_POINTER"));

    // Build per-atom residue assignment
    let mut atom_res_name = vec!["UNK".to_string(); natom];
    let mut atom_res_seq = vec![1i32; natom];
    for (r_idx, &start_1based) in res_pointers.iter().enumerate() {
        let start = start_1based.saturating_sub(1);
        let end = res_pointers
            .get(r_idx + 1)
            .map(|&v| v.saturating_sub(1))
            .unwrap_or(natom)
            .min(natom);
        let rlabel = res_labels
            .get(r_idx)
            .cloned()
            .unwrap_or_else(|| "UNK".to_string());
        for a in start..end {
            atom_res_name[a] = rlabel.clone();
            atom_res_seq[a] = (r_idx + 1) as i32;
        }
    }

    let mut atoms = Vec::with_capacity(natom);
    for i in 0..natom {
        let aname = atom_names
            .get(i)
            .cloned()
            .unwrap_or_else(|| format!("A{i}"));
        let rname = atom_res_name[i].clone();
        let elem = infer_element(&aname, &rname);
        let mut atom = make_atom(
            i,
            i + 1,
            aname,
            rname,
            "A".to_string(),
            atom_res_seq[i],
            elem,
            Vec3::zero(),
        );
        atom.charge = *charges.get(i).unwrap_or(&0.0);

        // Extract self-LJ sigma & epsilon from A_ii, B_ii: A = 4*eps*sig^12, B = 4*eps*sig^6
        if let Some(&ti) = atom_type_idx.get(i) {
            if ti >= 1 && ti <= ntypes {
                let nb_pos = ntypes * (ti - 1) + (ti - 1);
                if let Some(&ico) = nonbonded_idx.get(nb_pos) {
                    if ico > 0 {
                        let idx = (ico - 1) as usize;
                        let a_val = *lj_acoef.get(idx).unwrap_or(&0.0);
                        let b_val = *lj_bcoef.get(idx).unwrap_or(&0.0);
                        if a_val > 1e-12 && b_val > 1e-12 {
                            atom.lj_sigma = (a_val / b_val).powf(1.0 / 6.0);
                            atom.lj_epsilon = (b_val * b_val) / (4.0 * a_val);
                        }
                    }
                }
            }
        }
        atoms.push(atom);
    }

    let title = sections
        .get("TITLE")
        .and_then(|v| v.first())
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| {
            path.file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("amber_system")
                .to_string()
        });

    Ok(Topology {
        name: title,
        atoms,
        waters: Vec::new(),
        solute_indices: Vec::new(),
        box_dims: None,
    })
}

fn parse_ints(lines: Option<&Vec<String>>) -> Vec<usize> {
    lines
        .map(|ls| {
            ls.iter()
                .flat_map(|l| l.split_whitespace())
                .filter_map(|t| t.parse::<usize>().ok())
                .collect()
        })
        .unwrap_or_default()
}

fn parse_isizes(lines: Option<&Vec<String>>) -> Vec<isize> {
    lines
        .map(|ls| {
            ls.iter()
                .flat_map(|l| l.split_whitespace())
                .filter_map(|t| t.parse::<isize>().ok())
                .collect()
        })
        .unwrap_or_default()
}

fn parse_floats(lines: Option<&Vec<String>>) -> Vec<f64> {
    lines
        .map(|ls| {
            ls.iter()
                .flat_map(|l| l.split_whitespace())
                .filter_map(|t| t.parse::<f64>().ok())
                .collect()
        })
        .unwrap_or_default()
}

fn parse_fixed_strings(lines: Option<&Vec<String>>, width: usize, expected: usize) -> Vec<String> {
    let mut out = Vec::with_capacity(expected);
    if let Some(ls) = lines {
        for l in ls {
            let bytes = l.as_bytes();
            let mut pos = 0;
            while pos < bytes.len() && out.len() < expected {
                let end = (pos + width).min(bytes.len());
                let s = String::from_utf8_lossy(&bytes[pos..end]).trim().to_string();
                if !s.is_empty() {
                    out.push(s);
                }
                pos += width;
            }
        }
    }
    out
}
