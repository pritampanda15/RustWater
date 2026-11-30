use crate::types::{AnalysisResult, HydrationSite, SiteClassification};
use anyhow::{Context, Result};
use std::fs::File;
use std::io::Write;
use std::path::Path;

/// Write hydration sites as a PDB file (occupancy in OCC column, ΔG in B-factor column).
pub fn write_sites_pdb(path: &Path, sites: &[HydrationSite]) -> Result<()> {
    let mut f = File::create(path)
        .with_context(|| format!("Failed to create sites PDB {}", path.display()))?;
    writeln!(f, "REMARK   1 RustWater Clustered Hydration Sites (HSA)")?;
    writeln!(f, "REMARK   2 Occupancy = fractional site occupancy; B-factor = DeltaG (kcal/mol)")?;
    for site in sites {
        writeln!(
            f,
            "HETATM{:5}  O   HOH W{:4}    {:8.3}{:8.3}{:8.3}{:6.2}{:6.2}           O",
            site.id % 100000,
            site.id % 10000,
            site.center[0],
            site.center[1],
            site.center[2],
            site.occupancy.clamp(0.0, 1.0),
            site.delta_g.clamp(-99.0, 99.0)
        )?;
    }
    writeln!(f, "END")?;
    Ok(())
}

/// Write hydration sites as a clean CSV table for downstream data analysis or pandas/R notebooks.
pub fn write_sites_csv(path: &Path, sites: &[HydrationSite]) -> Result<()> {
    let mut f = File::create(path)
        .with_context(|| format!("Failed to create sites CSV {}", path.display()))?;
    writeln!(
        f,
        "id,label,classification,x,y,z,occupancy,peak_gO,dG_kcal,dG_err_kcal,dH_kcal,dH_err_kcal,E_sw_kcal,dE_ww_kcal,negTdS_total_kcal,negTdS_trans_kcal,negTdS_orient_kcal,negTdS_six_kcal,hbonds_protein,hbonds_water,enclosure,nearest_residue"
    )?;
    for s in sites {
        let nearest = s
            .nearby_residues
            .first()
            .map(|r| format!("{}{}:{}", r.res_name, r.res_seq, r.atom_name))
            .unwrap_or_default();
        writeln!(
            f,
            "{},{},{:?},{:.3},{:.3},{:.3},{:.3},{:.2},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.2},{:.2},{:.2},{}",
            s.id,
            s.label,
            s.classification,
            s.center[0],
            s.center[1],
            s.center[2],
            s.occupancy,
            s.peak_g_o,
            s.delta_g,
            s.delta_g_err,
            s.delta_h,
            s.delta_h_err,
            s.e_sw,
            s.de_ww,
            s.neg_tds_total,
            s.neg_tds_trans,
            s.neg_tds_orient,
            s.neg_tds_six,
            s.hbonds_protein,
            s.hbonds_water,
            s.enclosure,
            nearest
        )?;
    }
    Ok(())
}

/// Generate a publication-ready PyMOL visualization script (`.pml`).
pub fn write_pymol_script(
    path: &Path,
    result: &AnalysisResult,
    receptor_pdb: Option<&str>,
) -> Result<()> {
    let mut f = File::create(path)
        .with_context(|| format!("Failed to create PyMOL script {}", path.display()))?;
    writeln!(f, "# RustWater PyMOL Visualization Script")?;
    writeln!(f, "# System: {}", result.summary.system_name)?;
    writeln!(f, "bg_color white")?;
    writeln!(f, "set sphere_quality, 3")?;
    writeln!(f, "set mesh_width, 0.8")?;
    if let Some(rec) = receptor_pdb {
        writeln!(f, "load {rec}, receptor")?;
        writeln!(f, "hide everything, receptor")?;
        writeln!(
            f,
            "select receptor_protein, receptor and not resn HOH+WAT+SOL+TIP3+TIP3P+TIP4+OPC+SPC+SPCE+POT+CLA+SOD+NA+CL+POPC+POPE+POPS+SSM+CHL1"
        )?;
        writeln!(f, "show cartoon, receptor_protein")?;
        writeln!(f, "color slate, receptor_protein")?;
        writeln!(f, "set cartoon_transparency, 0.15, receptor_protein")?;
    }
    writeln!(f, "load hydration_sites.pdb, rustwater_sites")?;
    writeln!(f, "show spheres, rustwater_sites")?;
    writeln!(f, "set sphere_scale, 0.55, rustwater_sites")?;
    writeln!(f, "spectrum b, forest_white_firebrick, rustwater_sites, minimum=-3.0, maximum=3.5")?;

    // Highlight unhappy and happy groups explicitly
    let unhappy_ids: Vec<String> = result
        .sites
        .iter()
        .filter(|s| s.classification == SiteClassification::Unhappy)
        .map(|s| s.id.to_string())
        .collect();
    if !unhappy_ids.is_empty() {
        writeln!(
            f,
            "select unhappy_displace, rustwater_sites and resi {}",
            unhappy_ids.join("+")
        )?;
        writeln!(f, "color tv_red, unhappy_displace")?;
    }

    let happy_ids: Vec<String> = result
        .sites
        .iter()
        .filter(|s| s.classification == SiteClassification::Happy)
        .map(|s| s.id.to_string())
        .collect();
    if !happy_ids.is_empty() {
        writeln!(
            f,
            "select happy_keep, rustwater_sites and resi {}",
            happy_ids.join("+")
        )?;
        writeln!(f, "color tv_green, happy_keep")?;
    }

    writeln!(f, "load gist_gO.dx, gist_gO")?;
    writeln!(f, "isomesh gO_iso, gist_gO, 3.0")?;
    writeln!(f, "color cyan, gO_iso")?;
    writeln!(f, "load gist_dG.dx, gist_dG")?;
    writeln!(f, "isomesh dG_unhappy_iso, gist_dG, 0.12")?;
    writeln!(f, "color salmon, dG_unhappy_iso")?;
    writeln!(f, "set label_size, 14")?;
    writeln!(f, "set label_color, black")?;
    writeln!(f, "label rustwater_sites, \"W%s (%+.1f)\" % (resi, b)")?;
    writeln!(f, "deselect")?;
    writeln!(f, "zoom rustwater_sites, 5")?;
    Ok(())
}

/// Generate a UCSF ChimeraX visualization script (`.cxc`).
pub fn write_chimerax_script(
    path: &Path,
    result: &AnalysisResult,
    receptor_pdb: Option<&str>,
) -> Result<()> {
    let mut f = File::create(path)
        .with_context(|| format!("Failed to create ChimeraX script {}", path.display()))?;
    writeln!(f, "# RustWater ChimeraX Visualization Script")?;
    writeln!(f, "# System: {}", result.summary.system_name)?;
    writeln!(f, "set bgColor #0f172a")?;

    let mut next_model = 1usize;
    if let Some(rec) = receptor_pdb {
        let rec_id = next_model;
        next_model += 1;
        writeln!(f, "open {rec}")?;
        writeln!(f, "hide #{rec_id} atoms")?;
        writeln!(f, "cartoon #{rec_id} & protein")?;
        writeln!(f, "color #{rec_id} & protein #38bdf8")?;
        writeln!(f, "transparency #{rec_id} 15 cartoons")?;
    }

    let site_id = next_model;
    let go_id = next_model + 1;
    let dg_id = next_model + 2;

    writeln!(f, "open hydration_sites.pdb")?;
    writeln!(f, "show #{site_id} atoms")?;
    writeln!(f, "style #{site_id} sphere")?;
    writeln!(f, "size #{site_id} atomRadius 0.85")?;
    writeln!(
        f,
        "color byattribute bfactor #{site_id} palette #10b981:#f8fafc:#ef4444 range -3.0,3.5"
    )?;
    writeln!(
        f,
        "label #{site_id} atoms text \"W{{0.residue.number}}\" height 0.65 color #f8fafc bgColor #0f172a"
    )?;
    writeln!(f, "open gist_gO.dx")?;
    writeln!(f, "volume #{go_id} level 3.0 style mesh color #22d3ee")?;
    writeln!(f, "open gist_dG.dx")?;
    writeln!(f, "volume #{dg_id} level 0.12 style surface color #f97316 transparency 55")?;
    writeln!(f, "view #{site_id}")?;
    Ok(())
}
