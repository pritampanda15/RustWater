use crate::types::{AnalysisResult, SiteClassification};
use anyhow::{Context, Result};
use serde::Serialize;
use std::fs;
use std::path::Path;

#[derive(Serialize)]
struct PandaDockHydrationBundle<'a> {
    format: &'static str,
    version: &'static str,
    generator: &'static str,
    system_name: &'a str,
    water_model: &'a str,
    temperature_k: f64,
    grid_origin: [f64; 3],
    grid_dims: [usize; 3],
    grid_spacing: f64,
    displacement_pharmacophores: Vec<PandaDockPharmacophore>,
    structural_waters_to_retain: Vec<PandaDockPharmacophore>,
}

#[derive(Serialize)]
struct PandaDockPharmacophore {
    id: String,
    center: [f64; 3],
    radius: f64,
    occupancy: f64,
    delta_g_kcal: f64,
    delta_h_kcal: f64,
    neg_tds_kcal: f64,
    /// Recommended PandaDock scoring weight (negative rewards displacement, positive penalizes displacing happy water).
    docking_displacement_bonus: f64,
    role: &'static str,
    nearby_residues: Vec<String>,
}

/// Export hydration-site pharmacophores and displacement bonuses formatted for PandaDock integration.
pub fn write_pandadock_json(path: &Path, result: &AnalysisResult) -> Result<()> {
    let mut displace = Vec::new();
    let mut retain = Vec::new();

    for s in &result.sites {
        let nearby: Vec<String> = s
            .nearby_residues
            .iter()
            .map(|r| format!("{}:{}{}", r.chain_id, r.res_name, r.res_seq))
            .collect();
        let entry = PandaDockPharmacophore {
            id: s.label.clone(),
            center: s.center,
            radius: s.radius,
            occupancy: s.occupancy,
            delta_g_kcal: s.delta_g,
            delta_h_kcal: s.delta_h,
            neg_tds_kcal: s.neg_tds_total,
            docking_displacement_bonus: -(s.delta_g * s.occupancy),
            role: match s.classification {
                SiteClassification::Unhappy => "DISPLACE_HIGH_PRIORITY",
                SiteClassification::Marginal => "DISPLACE_OPTIONAL",
                SiteClassification::Neutral => "NEUTRAL",
                SiteClassification::Happy => "RETAIN_OR_BRIDGE",
            },
            nearby_residues: nearby,
        };
        match s.classification {
            SiteClassification::Unhappy | SiteClassification::Marginal => displace.push(entry),
            SiteClassification::Happy => retain.push(entry),
            SiteClassification::Neutral => {}
        }
    }

    let bundle = PandaDockHydrationBundle {
        format: "pandadock-hydration-pharmacophore",
        version: "1.0",
        generator: "RustWater 0.1.0",
        system_name: &result.summary.system_name,
        water_model: &result.summary.water_model,
        temperature_k: result.summary.temperature_k,
        grid_origin: result.grid.meta.origin,
        grid_dims: result.grid.meta.dims,
        grid_spacing: result.grid.meta.spacing,
        displacement_pharmacophores: displace,
        structural_waters_to_retain: retain,
    };

    let json = serde_json::to_string_pretty(&bundle)?;
    fs::write(path, json).with_context(|| format!("Failed to write {}", path.display()))?;
    Ok(())
}

/// Export hydration-site interaction nodes formatted for PandaMap 2D/3D interaction diagrams.
pub fn write_pandamap_json(path: &Path, result: &AnalysisResult) -> Result<()> {
    let nodes: Vec<serde_json::Value> = result
        .sites
        .iter()
        .map(|s| {
            serde_json::json!({
                "site_id": s.label,
                "position": s.center,
                "classification": s.classification,
                "delta_g": s.delta_g,
                "delta_h": s.delta_h,
                "neg_tds": s.neg_tds_total,
                "occupancy": s.occupancy,
                "hbonds_protein": s.hbonds_protein,
                "hbonds_water": s.hbonds_water,
                "enclosure": s.enclosure,
                "recommendation": s.recommendation,
                "residue_contacts": s.nearby_residues,
            })
        })
        .collect();

    let payload = serde_json::json!({
        "format": "pandamap-hydration-layer",
        "version": "1.0",
        "system": result.summary.system_name,
        "summary": result.summary,
        "hydration_nodes": nodes,
    });

    fs::write(path, serde_json::to_string_pretty(&payload)?)
        .with_context(|| format!("Failed to write {}", path.display()))?;
    Ok(())
}
