pub mod opendx;
pub mod panda;
pub mod scripts;

use crate::types::AnalysisResult;
use anyhow::Result;
use std::fs;
use std::path::{Path, PathBuf};

/// Export a complete bundle of RustWater artifacts into `out_dir`:
/// - `rustwater_result.json` (full analysis bundle)
/// - `hydration_sites.pdb` (WaterMap-style PDB with occ & ΔG in B-factor)
/// - `hydration_sites.csv` (tabular summary)
/// - OpenDX `.dx` volumetric maps (`gO.dx`, `dH.dx`, `negTdS.dx`, `dG.dx`, `Esw.dx`)
/// - `visualize_pymol.pml` (PyMOL script)
/// - `visualize_chimerax.cxc` (ChimeraX script)
/// - `pandadock_hydration.json` & `pandamap_sites.json` (PandaDock / PandaMap integration)
pub fn export_all(
    result: &AnalysisResult,
    out_dir: &Path,
    receptor_pdb_name: Option<&str>,
) -> Result<Vec<PathBuf>> {
    fs::create_dir_all(out_dir)?;
    let mut created = Vec::new();

    // 1) Full JSON result
    let json_path = out_dir.join("rustwater_result.json");
    fs::write(&json_path, serde_json::to_string_pretty(result)?)?;
    created.push(json_path);

    // 2) OpenDX grids
    let dx_go = out_dir.join("gist_gO.dx");
    opendx::write_opendx(&dx_go, &result.grid.meta, &result.grid.g_o, "g(O) relative water density")?;
    created.push(dx_go);

    let dx_dg = out_dir.join("gist_dG.dx");
    opendx::write_opendx(&dx_dg, &result.grid.meta, &result.grid.delta_g_dens, "DeltaG density (kcal/mol/A^3)")?;
    created.push(dx_dg);

    let dx_dh = out_dir.join("gist_dH.dx");
    opendx::write_opendx(&dx_dh, &result.grid.meta, &result.grid.delta_h_dens, "DeltaH density (kcal/mol/A^3)")?;
    created.push(dx_dh);

    let dx_esw = out_dir.join("gist_Esw.dx");
    opendx::write_opendx(&dx_esw, &result.grid.meta, &result.grid.e_sw_dens, "E_sw density (kcal/mol/A^3)")?;
    created.push(dx_esw);

    let neg_tds_sum: Vec<f32> = result
        .grid
        .neg_tds_trans_dens
        .iter()
        .zip(result.grid.neg_tds_orient_dens.iter())
        .map(|(t, o)| t + o)
        .collect();
    let dx_tds = out_dir.join("gist_negTdS.dx");
    opendx::write_opendx(&dx_tds, &result.grid.meta, &neg_tds_sum, "-T*DeltaS density (kcal/mol/A^3)")?;
    created.push(dx_tds);

    // 3) Hydration sites PDB & CSV
    let sites_pdb = out_dir.join("hydration_sites.pdb");
    scripts::write_sites_pdb(&sites_pdb, &result.sites)?;
    created.push(sites_pdb);

    let sites_csv = out_dir.join("hydration_sites.csv");
    scripts::write_sites_csv(&sites_csv, &result.sites)?;
    created.push(sites_csv);

    // 4) PyMOL & ChimeraX scripts
    let pml_path = out_dir.join("visualize_pymol.pml");
    scripts::write_pymol_script(&pml_path, result, receptor_pdb_name)?;
    created.push(pml_path);

    let cxc_path = out_dir.join("visualize_chimerax.cxc");
    scripts::write_chimerax_script(&cxc_path, result, receptor_pdb_name)?;
    created.push(cxc_path);

    // 5) PandaDock & PandaMap integration JSONs
    let pd_path = out_dir.join("pandadock_hydration.json");
    panda::write_pandadock_json(&pd_path, result)?;
    created.push(pd_path);

    let pm_path = out_dir.join("pandamap_sites.json");
    panda::write_pandamap_json(&pm_path, result)?;
    created.push(pm_path);

    Ok(created)
}
