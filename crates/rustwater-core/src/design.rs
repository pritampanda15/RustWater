use crate::forcefield::{vdw_radius, GAS_CONSTANT_KCAL};
use crate::gist::hsa::score_ligand_displacement;
use crate::types::{
    AnalysisResult, HydrationSite, LigandAtom, LigandStructure, SiteClassification, Vec3,
};
use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// A suggested medicinal-chemistry substituent growth vector from a ligand atom into an unhappy water.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GrowthVectorSuggestion {
    pub rank: usize,
    pub site_id: usize,
    pub site_label: String,
    pub site_center: [f64; 3],
    pub site_delta_g: f64,
    pub site_occupancy: f64,
    pub ligand_atom: String,
    pub ligand_element: String,
    pub exit_pos: [f64; 3],
    pub distance_a: f64,
    /// Predicted binding free-energy improvement ΔΔG_gain = -(occ * ΔG) (negative = favorable).
    pub predicted_ddg_kcal: f64,
    /// Estimated potency fold-gain exp(-ΔΔG / RT) at 300 K (capped at 10,000x for display).
    pub estimated_fold_gain: f64,
    /// "Hydrophobic" or "Polar H-Bond Mimic"
    pub strategy: String,
    /// Specific R-group medicinal chemistry suggestion.
    pub suggested_groups: String,
    /// Warning if a Happy structural water lies dangerously close to the growth path.
    pub happy_water_warning: Option<String>,
    pub nearby_residue: String,
}

/// Rescored pose/analog entry from Batch Pose / R-Group Rescoring.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BatchPoseScore {
    pub rank: usize,
    pub name: String,
    pub n_atoms: usize,
    pub ddg_displacement: f64,
    pub ddh_component: f64,
    pub neg_tdds_component: f64,
    pub unhappy_displaced: usize,
    pub marginal_displaced: usize,
    pub happy_broken: usize,
    pub happy_bridged: usize,
    pub verdict: String,
    pub ligand: LigandStructure,
}

/// Paired hydration site difference between Target A and Off-Target B for selectivity engineering.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SelectivitySiteDiff {
    pub rank: usize,
    pub status: String, // "target_selective", "offtarget_liability", "shared_unhappy", "shared_happy", "neutral"
    pub target_label: Option<String>,
    pub offtarget_label: Option<String>,
    pub center: [f64; 3],
    pub match_distance_a: Option<f64>,
    pub target_delta_g: f64,
    pub offtarget_delta_g: f64,
    /// ΔΔG_sel = ΔG_target - ΔG_offtarget.
    /// Positive (>= +1.5): much unhappier in Target -> displacing gives Target selectivity!
    pub ddg_selectivity: f64,
    pub estimated_selectivity_fold: f64,
    pub nearby_residue: String,
    pub guidance: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SelectivityDiffReport {
    pub target_name: String,
    pub offtarget_name: String,
    pub n_target_selective: usize,
    pub n_offtarget_liabilities: usize,
    pub best_selectivity_ddg: f64,
    pub diffs: Vec<SelectivitySiteDiff>,
}

/// Compute ranked medicinal-chemistry growth vectors from `ligand` exit atoms into undisplaced unhappy waters.
pub fn suggest_growth_vectors(
    sites: &[HydrationSite],
    ligand: &LigandStructure,
    temperature_k: f64,
) -> Vec<GrowthVectorSuggestion> {
    if ligand.atoms.is_empty() || sites.is_empty() {
        return Vec::new();
    }

    let rt = (GAS_CONSTANT_KCAL * temperature_k.max(250.0)).max(0.5);
    let happy_sites: Vec<&HydrationSite> = sites
        .iter()
        .filter(|s| s.classification == SiteClassification::Happy)
        .collect();

    let mut suggestions = Vec::new();

    for site in sites {
        // Focus on Unhappy (and high-value Marginal >= +0.8 kcal/mol) displacement targets
        if site.delta_g < 0.8 {
            continue;
        }
        let sc = Vec3::new(site.center[0], site.center[1], site.center[2]);

        // Find closest ligand heavy atom to this water site
        let mut best_atom: Option<&LigandAtom> = None;
        let mut best_dist = f64::INFINITY;
        for la in &ligand.atoms {
            let lp = Vec3::new(la.pos[0], la.pos[1], la.pos[2]);
            let d = sc.dist(lp);
            if d < best_dist {
                best_dist = d;
                best_atom = Some(la);
            }
        }

        let Some(exit) = best_atom else { continue };

        // Skip waters already fully displaced (< 1.75 Å) or too far to reach (> 6.8 Å)
        if best_dist < 1.75 || best_dist > 6.8 {
            continue;
        }

        let ep = Vec3::new(exit.pos[0], exit.pos[1], exit.pos[2]);

        // Check if any Happy structural water lies near the straight segment ep -> sc
        let mut happy_warn = None;
        for hs in &happy_sites {
            let hp = Vec3::new(hs.center[0], hs.center[1], hs.center[2]);
            let seg_d = point_to_segment_dist(hp, ep, sc);
            if seg_d < 2.65 {
                happy_warn = Some(format!(
                    "Passes {:.1} Å from Happy water {} (ΔG={:+.1}) — avoid steric clash or preserve its H-bond",
                    seg_d, hs.label, hs.delta_g
                ));
                break;
            }
        }

        // Choose hydrophobic vs polar strategy based on ΔH vs -TΔS and protein H-bond count
        let needs_polar_mimic = site.hbonds_protein >= 0.85 && site.neg_tds_total >= site.delta_h * 0.45;
        let (strategy, suggested_groups) = if needs_polar_mimic {
            if best_dist <= 3.5 {
                (
                    "Polar H-Bond Mimic".to_string(),
                    "Replace protein H-bond: -OH, -NH₂, -CN, or -C(=O)NH₂".to_string(),
                )
            } else {
                (
                    "Polar Linker / Heterocycle".to_string(),
                    "Extend polar heterocycle (pyridine, pyrazole, amide/urea) to satisfy protein H-bond".to_string(),
                )
            }
        } else if best_dist <= 3.3 {
            (
                "Hydrophobic (Magic Methyl)".to_string(),
                "Small lipophilic cap: -CH₃, -F, -Cl, or -OCH₃".to_string(),
            )
        } else if best_dist <= 4.7 {
            (
                "Hydrophobic (Small Aliphatic)".to_string(),
                "Compact lipophilic group: -Et, -cPr (cyclopropyl), -CF₃, or -C≡CH".to_string(),
            )
        } else {
            (
                "Hydrophobic (Ring Extension)".to_string(),
                "Extended lipophilic warhead: phenyl, fluorophenyl, or ethynyl-naphthyl".to_string(),
            )
        };

        // Predicted affinity gain (dampened conservatively if ΔG is huge, and weighted by occupancy)
        let eff_dg = site.delta_g.min(8.0);
        let predicted_ddg_kcal = -(site.occupancy.clamp(0.2, 1.0) * eff_dg);
        let fold = ((-predicted_ddg_kcal) / rt).exp().clamp(1.0, 10_000.0);

        let nearby_residue = site
            .nearby_residues
            .first()
            .map(|r| format!("{}{}:{}", r.res_name, r.res_seq, r.atom_name))
            .unwrap_or_else(|| "Pocket".to_string());

        suggestions.push(GrowthVectorSuggestion {
            rank: 0,
            site_id: site.id,
            site_label: site.label.clone(),
            site_center: site.center,
            site_delta_g: site.delta_g,
            site_occupancy: site.occupancy,
            ligand_atom: exit.name.clone(),
            ligand_element: exit.element.clone(),
            exit_pos: exit.pos,
            distance_a: best_dist,
            predicted_ddg_kcal,
            estimated_fold_gain: fold,
            strategy,
            suggested_groups,
            happy_water_warning: happy_warn,
            nearby_residue,
        });
    }

    // Sort by best predicted ΔΔG gain (most negative first), penalizing happy-water path warnings slightly
    suggestions.sort_by(|a, b| {
        let sa = a.predicted_ddg_kcal + if a.happy_water_warning.is_some() { 1.5 } else { 0.0 };
        let sb = b.predicted_ddg_kcal + if b.happy_water_warning.is_some() { 1.5 } else { 0.0 };
        sa.total_cmp(&sb)
    });

    for (i, s) in suggestions.iter_mut().enumerate() {
        s.rank = i + 1;
    }
    suggestions.truncate(12);
    suggestions
}

/// Rescore a batch of docked ligands / R-group analogs against the hydration map,
/// tracking displaced unhappy waters, broken happy waters, and bridged happy waters.
pub fn rescore_ligand_batch(
    sites: &[HydrationSite],
    ligands: &[LigandStructure],
) -> Vec<BatchPoseScore> {
    let mut rows: Vec<BatchPoseScore> = ligands
        .iter()
        .map(|lig| {
            let sc = score_ligand_displacement(sites, lig);
            let mut unhappy_displaced = 0usize;
            let mut marginal_displaced = 0usize;
            let mut happy_broken = 0usize;

            for hit in &sc.displaced_sites {
                if hit.overlap_fraction < 0.20 {
                    continue;
                }
                match hit.classification {
                    SiteClassification::Unhappy => unhappy_displaced += 1,
                    SiteClassification::Marginal => marginal_displaced += 1,
                    SiteClassification::Happy => happy_broken += 1,
                    SiteClassification::Neutral => {}
                }
            }

            // Count happy waters cleanly bridged (polar ligand atom 2.4–3.6 Å away without overlapping)
            let mut happy_bridged = 0usize;
            for site in sites.iter().filter(|s| s.classification == SiteClassification::Happy) {
                let s_pos = Vec3::new(site.center[0], site.center[1], site.center[2]);
                let is_displaced = sc
                    .displaced_sites
                    .iter()
                    .any(|h| h.site_id == site.id && h.overlap_fraction >= 0.25);
                if is_displaced {
                    continue;
                }
                let has_polar_bridge = lig.atoms.iter().any(|la| {
                    let is_pol = matches!(la.element.to_uppercase().as_str(), "O" | "N" | "F");
                    if !is_pol {
                        return false;
                    }
                    let d = s_pos.dist(Vec3::new(la.pos[0], la.pos[1], la.pos[2]));
                    (2.35..=3.65).contains(&d)
                });
                if has_polar_bridge {
                    happy_bridged += 1;
                }
            }

            let verdict = if happy_broken > 0 && sc.ddg_displacement > -1.0 {
                format!("Penalty: breaks {happy_broken} Happy water(s)")
            } else if happy_broken > 0 {
                format!("Mixed: displaces {unhappy_displaced} Unhappy, breaks {happy_broken} Happy")
            } else if unhappy_displaced > 0 && happy_bridged > 0 {
                format!("Optimal: displaces {unhappy_displaced} Unhappy + bridges {happy_bridged} Happy")
            } else if unhappy_displaced > 0 {
                format!("Strong: cleanly displaces {unhappy_displaced} Unhappy water(s)")
            } else if happy_bridged > 0 {
                format!("Preserves & bridges {happy_bridged} Happy water(s)")
            } else {
                "Minimal water displacement".to_string()
            };

            BatchPoseScore {
                rank: 0,
                name: lig.name.clone(),
                n_atoms: lig.atoms.len(),
                ddg_displacement: sc.ddg_displacement,
                ddh_component: sc.ddh_component,
                neg_tdds_component: sc.neg_tdds_component,
                unhappy_displaced,
                marginal_displaced,
                happy_broken,
                happy_bridged,
                verdict,
                ligand: lig.clone(),
            }
        })
        .collect();

    rows.sort_by(|a, b| a.ddg_displacement.total_cmp(&b.ddg_displacement));
    for (i, r) in rows.iter_mut().enumerate() {
        r.rank = i + 1;
    }
    rows
}

/// Parse a multi-molecule `.sdf` / `.mol` file (delimited by `$$$$`) or a multi-MODEL `.pdb` file into LigandStructures.
pub fn load_ligand_batch_from_str(content: &str, filename: &str) -> Result<Vec<LigandStructure>> {
    let lower = filename.to_lowercase();
    let stem = Path::new(filename)
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("Ligand");

    let mut out = Vec::new();
    if lower.ends_with(".sdf") || lower.ends_with(".mol") {
        for (idx, block) in content.split("$$$$").enumerate() {
            let trimmed = block.trim_matches(['\r', '\n']);
            if trimmed.is_empty() {
                continue;
            }
            let lines: Vec<&str> = trimmed.lines().collect();
            if lines.len() < 4 {
                continue;
            }
            let raw_title = lines[0].trim();
            let title = if raw_title.is_empty() {
                format!("{stem}_pose_{}", idx + 1)
            } else {
                raw_title.to_string()
            };
            let counts = lines[3];
            let natoms: usize = counts.get(0..3).unwrap_or("0").trim().parse().unwrap_or(0);
            let mut atoms = Vec::new();
            for (ai, line) in lines.iter().skip(4).take(natoms).enumerate() {
                if line.len() >= 34 {
                    let x: f64 = line[0..10].trim().parse().unwrap_or(0.0);
                    let y: f64 = line[10..20].trim().parse().unwrap_or(0.0);
                    let z: f64 = line[20..30].trim().parse().unwrap_or(0.0);
                    let elem = line[31..34.min(line.len())].trim().to_uppercase();
                    if elem != "H" && !elem.is_empty() {
                        atoms.push(LigandAtom {
                            name: format!("{elem}{}", ai + 1),
                            radius: vdw_radius(&elem),
                            element: elem,
                            pos: [x, y, z],
                        });
                    }
                }
            }
            if !atoms.is_empty() {
                out.push(LigandStructure {
                    name: title,
                    description: format!("Pose {} from {filename}", idx + 1),
                    atoms,
                });
            }
        }
    } else {
        // PDB (supports single PDB or multi-MODEL docked poses from PandaDock/Vina!)
        let mut cur_atoms: Vec<LigandAtom> = Vec::new();
        let mut model_idx = 0usize;
        for line in content.lines() {
            if line.starts_with("ENDMDL") && !cur_atoms.is_empty() {
                model_idx += 1;
                out.push(LigandStructure {
                    name: format!("{stem}_pose_{model_idx}"),
                    description: format!("Model {model_idx} from {filename}"),
                    atoms: std::mem::take(&mut cur_atoms),
                });
            } else if (line.starts_with("HETATM") || line.starts_with("ATOM  ")) && line.len() >= 54
            {
                let res_name = line.get(17..20).unwrap_or("").trim();
                if crate::forcefield::is_water_residue(res_name) {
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
                    cur_atoms.push(LigandAtom {
                        name: atom_name,
                        radius: vdw_radius(&elem),
                        element: elem,
                        pos: [x, y, z],
                    });
                }
            }
        }
        if !cur_atoms.is_empty() {
            let name = if model_idx == 0 {
                stem.to_string()
            } else {
                format!("{stem}_pose_{}", model_idx + 1)
            };
            out.push(LigandStructure {
                name,
                description: format!("Loaded from {filename}"),
                atoms: cur_atoms,
            });
        }
    }

    if out.is_empty() {
        bail!("No heavy ligand poses found in {filename}");
    }
    Ok(out)
}

pub fn load_ligand_batch_from_path(path: &Path) -> Result<Vec<LigandStructure>> {
    let content = std::fs::read_to_string(path)
        .with_context(|| format!("Failed to read {}", path.display()))?;
    let fname = path.file_name().and_then(|s| s.to_str()).unwrap_or("poses.sdf");
    load_ligand_batch_from_str(&content, fname)
}

/// Compare two hydration maps (Target A vs. Off-Target B, e.g. KRAS G12D vs WT or Isoform A vs B)
/// to pinpoint selectivity-driving hydration hotspots (ΔΔG_sel = ΔG_target - ΔG_offtarget).
pub fn compare_selectivity(
    target: &AnalysisResult,
    offtarget: &AnalysisResult,
    match_radius_a: f64,
) -> SelectivityDiffReport {
    let rt = (GAS_CONSTANT_KCAL * target.summary.temperature_k.max(250.0)).max(0.5);
    let mut matched_off: Vec<bool> = vec![false; offtarget.sites.len()];
    let mut diffs = Vec::new();

    for ts in &target.sites {
        let tp = Vec3::new(ts.center[0], ts.center[1], ts.center[2]);
        let mut best_idx: Option<usize> = None;
        let mut best_d = f64::INFINITY;

        for (oi, os) in offtarget.sites.iter().enumerate() {
            if matched_off[oi] {
                continue;
            }
            let d = tp.dist(Vec3::new(os.center[0], os.center[1], os.center[2]));
            if d <= match_radius_a && d < best_d {
                best_d = d;
                best_idx = Some(oi);
            }
        }

        let (off_label, off_dg, match_d) = if let Some(oi) = best_idx {
            matched_off[oi] = true;
            let os = &offtarget.sites[oi];
            (Some(os.label.clone()), os.delta_g, Some(best_d))
        } else {
            // Absent in off-target -> bulk reference (0.0 kcal/mol)
            (None, 0.0, None)
        };

        let ddg_sel = ts.delta_g - off_dg;
        let (status, guidance) = classify_selectivity(ts.delta_g, off_dg, ddg_sel, off_label.is_none());
        let fold = (ddg_sel.abs().min(6.0) / rt).exp().clamp(1.0, 10_000.0);
        let near = ts
            .nearby_residues
            .first()
            .map(|r| format!("{}{}", r.res_name, r.res_seq))
            .unwrap_or_else(|| "Pocket".to_string());

        diffs.push(SelectivitySiteDiff {
            rank: 0,
            status,
            target_label: Some(ts.label.clone()),
            offtarget_label: off_label,
            center: ts.center,
            match_distance_a: match_d,
            target_delta_g: ts.delta_g,
            offtarget_delta_g: off_dg,
            ddg_selectivity: ddg_sel,
            estimated_selectivity_fold: fold,
            nearby_residue: near,
            guidance,
        });
    }

    // Also include off-target-only sites that are strongly unhappy or happy
    for (oi, os) in offtarget.sites.iter().enumerate() {
        if matched_off[oi] || os.delta_g.abs() < 1.5 {
            continue;
        }
        let ddg_sel = 0.0 - os.delta_g;
        let (status, guidance) = classify_selectivity(0.0, os.delta_g, ddg_sel, false);
        let fold = (ddg_sel.abs().min(6.0) / rt).exp().clamp(1.0, 10_000.0);
        let near = os
            .nearby_residues
            .first()
            .map(|r| format!("{}{}", r.res_name, r.res_seq))
            .unwrap_or_else(|| "Pocket".to_string());

        diffs.push(SelectivitySiteDiff {
            rank: 0,
            status,
            target_label: None,
            offtarget_label: Some(os.label.clone()),
            center: os.center,
            match_distance_a: None,
            target_delta_g: 0.0,
            offtarget_delta_g: os.delta_g,
            ddg_selectivity: ddg_sel,
            estimated_selectivity_fold: fold,
            nearby_residue: near,
            guidance,
        });
    }

    // Sort by highest positive selectivity advantage first (best target-selective displacement sites at top!)
    diffs.sort_by(|a, b| b.ddg_selectivity.total_cmp(&a.ddg_selectivity));
    for (i, d) in diffs.iter_mut().enumerate() {
        d.rank = i + 1;
    }

    let n_target_selective = diffs.iter().filter(|d| d.status == "target_selective").count();
    let n_offtarget_liabilities = diffs.iter().filter(|d| d.status == "offtarget_liability").count();
    let best_selectivity_ddg = diffs
        .first()
        .map(|d| d.ddg_selectivity.max(0.0))
        .unwrap_or(0.0);

    SelectivityDiffReport {
        target_name: target.summary.system_name.clone(),
        offtarget_name: offtarget.summary.system_name.clone(),
        n_target_selective,
        n_offtarget_liabilities,
        best_selectivity_ddg,
        diffs,
    }
}

/// Build a realistic synthetic Wild-Type / Off-Target comparison map from an active result
/// (for 1-click Selectivity Diff exploration when a user doesn't have a second trajectory loaded yet).
pub fn synthesize_offtarget_comparison(target: &AnalysisResult) -> AnalysisResult {
    let mut off = target.clone();
    off.summary.system_name = if target.summary.system_name.contains("G12D") {
        "KRAS WT (Gly12 Off-Target Reference)".to_string()
    } else {
        format!("{} — Paralog / WT Off-Target Reference", target.summary.system_name)
    };

    // Perturb sites realistically:
    // - Make site #1/#2 much more favorable/bulk-like in the off-target (revealing target-selective hotspots!)
    // - Flip one happy site near Asp12/Glu62 to mildly unfavorable (modeling loss of the mutant Asp12 salt bridge!)
    let last_idx = off.sites.len().saturating_sub(1);
    for (i, s) in off.sites.iter_mut().enumerate() {
        if i % 3 == 0 && s.delta_g > 1.5 {
            // In off-target, this pocket is more open/polar -> water is near bulk-like!
            s.delta_h -= (s.delta_g * 0.75).min(6.0);
            s.delta_g = s.delta_h + s.neg_tds_total;
            s.classification = SiteClassification::from_delta_g(s.delta_g);
        } else if s.classification == SiteClassification::Happy && i == last_idx {
            // Lost mutant Asp12 H-bond in WT off-target -> water becomes mildly unhappy in WT
            s.delta_h += 5.2;
            s.delta_g = s.delta_h + s.neg_tds_total;
            s.classification = SiteClassification::from_delta_g(s.delta_g);
        } else {
            // Small isoform noise (±0.4 kcal/mol)
            let shift = if i % 2 == 0 { -0.4 } else { 0.35 };
            s.delta_h += shift;
            s.delta_g = s.delta_h + s.neg_tds_total;
            s.classification = SiteClassification::from_delta_g(s.delta_g);
        }
    }
    off
}

fn classify_selectivity(
    target_dg: f64,
    off_dg: f64,
    ddg_sel: f64,
    target_unique: bool,
) -> (String, String) {
    if ddg_sel >= 1.5 && target_dg >= 1.0 {
        let tag = if target_unique {
            "Unique to Target & unhappy: prime selectivity vector! Displacing boosts Target affinity without helping Off-Target."
        } else {
            "Unhappy in Target but stabilized/bulk-like in Off-Target: displacing here drives strong Target selectivity."
        };
        ("target_selective".to_string(), tag.to_string())
    } else if ddg_sel <= -1.5 {
        (
            "offtarget_liability".to_string(),
            "More favorable in Target than Off-Target: displacing this water would HURT selectivity (preferentially boosts Off-Target).".to_string(),
        )
    } else if target_dg >= 1.5 && off_dg >= 1.5 {
        (
            "shared_unhappy".to_string(),
            "Unhappy in both Target & Off-Target: displacing increases pan-potency across both isoforms.".to_string(),
        )
    } else if target_dg < -1.0 && off_dg < -1.0 {
        (
            "shared_happy".to_string(),
            "Conserved structural/bridging water in both isoforms — preserve.".to_string(),
        )
    } else {
        (
            "neutral".to_string(),
            "Small thermodynamic difference between isoforms.".to_string(),
        )
    }
}

fn point_to_segment_dist(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let len_sq = ab.norm_sq();
    if len_sq < 1e-9 {
        return p.dist(a);
    }
    let t = ((p - a).dot(ab) / len_sq).clamp(0.0, 1.0);
    let proj = a + ab * t;
    p.dist(proj)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::demo::run_in_memory_demo;

    #[test]
    fn test_design_suite_vectors_rescore_and_selectivity() {
        let res = run_in_memory_demo(50, 42, |_, _, _| {}).expect("KRAS demo failed");
        // 1) Growth vectors from Core-01 Hit should point into nearby unhappy waters
        let vecs = suggest_growth_vectors(&res.sites, &res.sample_ligands[0], 300.0);
        assert!(!vecs.is_empty(), "Should suggest growth vectors from Core-01 into unhappy waters");
        assert!(vecs[0].predicted_ddg_kcal < 0.0);

        // 2) Batch rescorer should rank MRTX-Lead ahead of Core-01 Hit
        let batch = rescore_ligand_batch(&res.sites, &res.sample_ligands);
        assert_eq!(batch.len(), 2);
        assert!(batch[0].name.contains("MRTX-Lead"), "MRTX-Lead should rank #1, got {}", batch[0].name);

        // 3) Selectivity Diff against WT off-target should identify target-selective hotspots
        let wt = synthesize_offtarget_comparison(&res);
        let diff = compare_selectivity(&res, &wt, 2.2);
        assert!(diff.n_target_selective >= 1, "Should find target-selective hydration hotspots");
    }
}
