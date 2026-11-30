use crate::gist::entropy::WaterSample;
use crate::gist::grid::VoxelGrid;
use crate::types::{
    DisplacedSiteHit, DisplacementScore, GistConfig, GistGridData, HydrationSite, LigandStructure,
    ResidueContact, SiteClassification, Topology, Vec3,
};
use std::collections::HashMap;

/// Per-voxel accumulated statistics from streaming frames + entropy pass.
#[derive(Debug, Clone, Default)]
pub struct VoxelAccum {
    pub count: usize,
    pub sum_e_sw: f64,
    pub sum_e_ww: f64,
    pub sum_hb_prot: f64,
    pub sum_hb_wat: f64,
    pub neg_tds_trans: f64,
    pub neg_tds_orient: f64,
    pub neg_tds_six: f64,
}

/// Cluster high-density binding-site hydration sites (WaterMap / SSTMap HSA protocol).
pub fn cluster_hydration_sites(
    grid: &VoxelGrid,
    grid_data: &GistGridData,
    accums: &[VoxelAccum],
    voxel_samples: &[Vec<WaterSample>],
    topo: &Topology,
    config: &GistConfig,
    n_frames: usize,
    bulk_e_ww: f64,
) -> Vec<HydrationSite> {
    if n_frames == 0 {
        return Vec::new();
    }

    let [nx, ny, nz] = grid.dims;
    let n_vox = grid.n_voxels();

    // 1) Compute smoothed g(O) (3x3x3 Gaussian-like kernel) to find stable density peaks
    let mut smoothed_go = vec![0.0f64; n_vox];
    for ix in 0..nx {
        for iy in 0..ny {
            for iz in 0..nz {
                let idx = grid.flat_index(ix, iy, iz);
                let center_g = grid_data.g_o[idx] as f64;
                if center_g < 0.2 {
                    continue;
                }
                let mut w_sum = 0.0;
                let mut val_sum = 0.0;
                for dx in -1isize..=1 {
                    let jx = ix as isize + dx;
                    if jx < 0 || jx >= nx as isize {
                        continue;
                    }
                    for dy in -1isize..=1 {
                        let jy = iy as isize + dy;
                        if jy < 0 || jy >= ny as isize {
                            continue;
                        }
                        for dz in -1isize..=1 {
                            let jz = iz as isize + dz;
                            if jz < 0 || jz >= nz as isize {
                                continue;
                            }
                            let d2 = (dx * dx + dy * dy + dz * dz) as f64;
                            let w = (-0.5 * d2).exp();
                            let nb = grid.flat_index(jx as usize, jy as usize, jz as usize);
                            val_sum += w * (grid_data.g_o[nb] as f64);
                            w_sum += w;
                        }
                    }
                }
                smoothed_go[idx] = if w_sum > 0.0 { val_sum / w_sum } else { center_g };
            }
        }
    }

    // 2) Collect candidate peak voxels above density threshold, sorted descending by smoothed density
    let mut candidates: Vec<(usize, f64)> = (0..n_vox)
        .filter_map(|idx| {
            let g_raw = grid_data.g_o[idx] as f64;
            let g_sm = smoothed_go[idx];
            if g_raw >= config.hsa_density_threshold || g_sm >= config.hsa_density_threshold * 0.85 {
                Some((idx, g_sm * 0.7 + g_raw * 0.3))
            } else {
                None
            }
        })
        .collect();

    candidates.sort_by(|a, b| b.1.total_cmp(&a.1));

    // 3) Greedy WaterMap / HSA sphere placement with exclusion radius
    let excl_sq = config.hsa_exclusion_radius * config.hsa_exclusion_radius;
    let site_r = config.hsa_site_radius;
    let site_r_sq = site_r * site_r;
    let vox_span = (site_r / grid.spacing).ceil() as isize + 1;

    let mut placed_centers: Vec<Vec3> = Vec::new();
    let mut sites: Vec<HydrationSite> = Vec::new();

    for (cand_idx, _score) in candidates {
        let (cx, cy, cz) = grid.unflatten(cand_idx);
        let init_pos = grid.voxel_center(cx, cy, cz);

        if placed_centers.iter().any(|p| p.dist_sq(init_pos) < excl_sq) {
            continue;
        }

        // Density-weighted centroid refinement within site_r
        let mut weighted_pos = Vec3::zero();
        let mut weight_total = 0.0;
        for dx in -vox_span..=vox_span {
            let jx = cx as isize + dx;
            if jx < 0 || jx >= nx as isize {
                continue;
            }
            for dy in -vox_span..=vox_span {
                let jy = cy as isize + dy;
                if jy < 0 || jy >= ny as isize {
                    continue;
                }
                for dz in -vox_span..=vox_span {
                    let jz = cz as isize + dz;
                    if jz < 0 || jz >= nz as isize {
                        continue;
                    }
                    let nb_idx = grid.flat_index(jx as usize, jy as usize, jz as usize);
                    let cnt = accums[nb_idx].count;
                    if cnt == 0 {
                        continue;
                    }
                    let vp = grid.voxel_center(jx as usize, jy as usize, jz as usize);
                    if vp.dist_sq(init_pos) <= site_r_sq {
                        let w = cnt as f64;
                        weighted_pos = weighted_pos + vp * w;
                        weight_total += w;
                    }
                }
            }
        }

        if weight_total <= 0.0 {
            continue;
        }
        let refined_center = weighted_pos / weight_total;

        // Re-check exclusion after centroid refinement
        if placed_centers
            .iter()
            .any(|p| p.dist_sq(refined_center) < excl_sq * 0.85)
        {
            continue;
        }

        // Integrate thermodynamic quantities over all voxels inside sphere of radius `site_r`
        let mut n_waters = 0usize;
        let mut sum_e_sw = 0.0;
        let mut sum_e_ww = 0.0;
        let mut sum_hb_prot = 0.0;
        let mut sum_hb_wat = 0.0;
        let mut sum_tds_trans = 0.0;
        let mut sum_tds_orient = 0.0;
        let mut sum_tds_six = 0.0;
        let mut peak_g = 0.0f64;

        // 4-block trajectory convergence accumulators for ΔH and occupancy error bars
        let mut blk_sum_dh = [0.0f64; 4];
        let mut blk_cnt = [0usize; 4];

        let rcx = ((refined_center.x - grid.origin.x) * grid.inv_spacing) as isize;
        let rcy = ((refined_center.y - grid.origin.y) * grid.inv_spacing) as isize;
        let rcz = ((refined_center.z - grid.origin.z) * grid.inv_spacing) as isize;

        for dx in -vox_span..=vox_span {
            let jx = rcx + dx;
            if jx < 0 || jx >= nx as isize {
                continue;
            }
            for dy in -vox_span..=vox_span {
                let jy = rcy + dy;
                if jy < 0 || jy >= ny as isize {
                    continue;
                }
                for dz in -vox_span..=vox_span {
                    let jz = rcz + dz;
                    if jz < 0 || jz >= nz as isize {
                        continue;
                    }
                    let nb_idx = grid.flat_index(jx as usize, jy as usize, jz as usize);
                    let vp = grid.voxel_center(jx as usize, jy as usize, jz as usize);
                    if vp.dist_sq(refined_center) <= site_r_sq {
                        let a = &accums[nb_idx];
                        let g = grid_data.g_o[nb_idx] as f64;
                        if g > peak_g {
                            peak_g = g;
                        }
                        if a.count > 0 {
                            let w = a.count as f64;
                            n_waters += a.count;
                            sum_e_sw += a.sum_e_sw;
                            sum_e_ww += a.sum_e_ww;
                            sum_hb_prot += a.sum_hb_prot;
                            sum_hb_wat += a.sum_hb_wat;
                            sum_tds_trans += a.neg_tds_trans * w;
                            sum_tds_orient += a.neg_tds_orient * w;
                            sum_tds_six += a.neg_tds_six * w;

                            for samp in &voxel_samples[nb_idx] {
                                let b = ((samp.frame as usize * 4) / n_frames.max(1)).min(3);
                                blk_sum_dh[b] += samp.dh_inst as f64;
                                blk_cnt[b] += 1;
                            }
                        }
                    }
                }
            }
        }

        let occupancy = (n_waters as f64) / (n_frames as f64);
        if occupancy < config.hsa_min_occupancy || n_waters < 3 {
            continue;
        }

        // Check protein proximity so we focus on binding-site / first-shell waters (within 6.0 Å of solute)
        let (nearby_residues, enclosure) = analyze_site_environment(refined_center, topo);
        if nearby_residues.is_empty() {
            continue;
        }

        let inv_n = 1.0 / (n_waters as f64);
        let e_sw = sum_e_sw * inv_n;
        let e_ww = sum_e_ww * inv_n;
        let de_ww = e_ww - bulk_e_ww;
        let delta_h = e_sw + de_ww;

        let neg_tds_trans = sum_tds_trans * inv_n;
        let neg_tds_orient = sum_tds_orient * inv_n;
        let neg_tds_six = sum_tds_six * inv_n;
        // Standard GIST first-order entropy penalty (positive = unfavorable)
        let neg_tds_total = (neg_tds_trans + neg_tds_orient).max(0.0);
        let delta_g = delta_h + neg_tds_total;

        // 4-block standard error for ΔH and combined ΔG convergence uncertainty
        let blk_dh_means: Vec<f64> = (0..4)
            .filter(|&b| blk_cnt[b] > 0)
            .map(|b| blk_sum_dh[b] / (blk_cnt[b] as f64))
            .collect();
        let delta_h_err = standard_error(&blk_dh_means);
        // Include finite-sample k-NN entropy statistical uncertainty ~ RT / sqrt(N_waters)
        let rt = crate::forcefield::GAS_CONSTANT_KCAL * config.temperature_k;
        let ent_err = rt / (n_waters as f64).sqrt();
        let delta_g_err = (delta_h_err * delta_h_err + ent_err * ent_err).sqrt();

        let hbonds_protein = sum_hb_prot * inv_n;
        let hbonds_water = sum_hb_wat * inv_n;
        let classification = SiteClassification::from_delta_g(delta_g);
        let recommendation = build_recommendation(
            classification,
            delta_h,
            neg_tds_total,
            hbonds_protein,
            enclosure,
            &nearby_residues,
        );

        placed_centers.push(refined_center);
        sites.push(HydrationSite {
            id: 0, // assigned after sorting
            label: String::new(),
            center: refined_center.to_array(),
            radius: site_r,
            occupancy: occupancy.min(1.0),
            peak_g_o: peak_g,
            n_waters,
            e_sw,
            de_ww,
            delta_h,
            neg_tds_trans,
            neg_tds_orient,
            neg_tds_six,
            neg_tds_total,
            delta_g,
            delta_g_err,
            delta_h_err,
            hbonds_protein,
            hbonds_water,
            enclosure,
            classification,
            recommendation,
            nearby_residues,
        });

        if sites.len() >= 48 {
            break;
        }
    }

    // Sort descending by ΔG so the highest-leverage unhappy displacement targets are W1, W2, ...
    sites.sort_by(|a, b| b.delta_g.total_cmp(&a.delta_g));
    for (idx, s) in sites.iter_mut().enumerate() {
        s.id = idx + 1;
        s.label = format!("W{}", idx + 1);
    }
    sites
}

fn standard_error(vals: &[f64]) -> f64 {
    let n = vals.len();
    if n < 2 {
        return 0.0;
    }
    let mean = vals.iter().sum::<f64>() / (n as f64);
    let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / ((n - 1) as f64);
    (var / (n as f64)).sqrt()
}

fn analyze_site_environment(center: Vec3, topo: &Topology) -> (Vec<ResidueContact>, f64) {
    // Map (chain, res_seq) -> closest contact
    let mut closest_by_res: HashMap<(String, i32), ResidueContact> = HashMap::new();
    let mut heavy_within_6 = 0usize;

    for &idx in &topo.solute_indices {
        let a = &topo.atoms[idx];
        if a.element == "H" {
            continue;
        }
        let d = center.dist(a.position);
        if d <= 6.0 {
            heavy_within_6 += 1;
        }
        if d <= 5.2 {
            let key = (a.chain_id.clone(), a.res_seq);
            let is_polar = a.is_hbond_acceptor || a.is_hbond_donor;
            let replace = match closest_by_res.get(&key) {
                Some(prev) => d < prev.distance,
                None => true,
            };
            if replace {
                closest_by_res.insert(
                    key,
                    ResidueContact {
                        chain_id: a.chain_id.clone(),
                        res_name: a.res_name.clone(),
                        res_seq: a.res_seq,
                        atom_name: a.name.clone(),
                        distance: d,
                        is_polar,
                    },
                );
            }
        }
    }

    let mut contacts: Vec<ResidueContact> = closest_by_res.into_values().collect();
    contacts.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    contacts.truncate(6);

    // Enclosure fraction: ~24 heavy solute atoms within 6 Å corresponds to deeply buried (~1.0)
    let enclosure = (heavy_within_6 as f64 / 22.0).clamp(0.0, 1.0);
    (contacts, enclosure)
}

fn build_recommendation(
    class: SiteClassification,
    dh: f64,
    neg_tds: f64,
    hb_prot: f64,
    enclosure: f64,
    contacts: &[ResidueContact],
) -> String {
    let top_res = contacts
        .first()
        .map(|c| format!("{}{}", c.res_name, c.res_seq))
        .unwrap_or_else(|| "pocket".to_string());

    match class {
        SiteClassification::Unhappy => {
            if dh > 1.0 && neg_tds > 1.0 {
                format!(
                    "Prime displacement target near {top_res}: both enthalpically frustrated (ΔH={dh:+.1}) and entropically trapped (-TΔS={neg_tds:+.1}). Extend a lipophilic or shape-complementary substituent here."
                )
            } else if dh > neg_tds {
                format!(
                    "Enthalpically frustrated water near {top_res} (poor H-bond network, enclosure {:.0}%). Displacing with a hydrophobic group yields high potency gain.",
                    enclosure * 100.0
                )
            } else {
                format!(
                    "Entropically immobilized water near {top_res} (-TΔS={neg_tds:+.1} kcal/mol). Displace to release water into bulk solvent."
                )
            }
        }
        SiteClassification::Marginal => {
            if hb_prot >= 0.6 {
                format!(
                    "Moderately strained water making H-bond(s) to {top_res}. Only displace if the ligand replaces its H-bond interaction."
                )
            } else {
                format!(
                    "Displaceable site near {top_res}. Growing a small substituent here should give modest affinity gain."
                )
            }
        }
        SiteClassification::Neutral => {
            format!(
                "Bulk-like hydration site near {top_res}. Low thermodynamic penalty or gain upon displacement."
            )
        }
        SiteClassification::Happy => {
            format!(
                "Structural/bridging water stabilized by {top_res} (avg {:.1} protein H-bonds, ΔH={dh:+.1}). Keep this water or design a polar bioisostere that mimics its H-bond geometry.",
                hb_prot
            )
        }
    }
}

/// Score a ligand (or interactive 3D medicinal-chemistry probe) against clustered hydration sites.
/// Uses WaterMap-style continuous overlap function: displacing an unhappy site (ΔG > 0) gives negative ΔΔG (gain).
pub fn score_ligand_displacement(
    sites: &[HydrationSite],
    ligand: &LigandStructure,
) -> DisplacementScore {
    let mut displaced_sites = Vec::new();
    let mut total_ddg = 0.0;
    let mut total_ddh = 0.0;
    let mut total_neg_tdds = 0.0;

    for site in sites {
        let sc = Vec3::new(site.center[0], site.center[1], site.center[2]);
        let mut best_overlap = 0.0f64;
        let mut best_dist = f64::INFINITY;
        let mut best_atom = String::new();

        for la in &ligand.atoms {
            let lp = Vec3::new(la.pos[0], la.pos[1], la.pos[2]);
            let d = sc.dist(lp);
            let r_cut = la.radius + site.radius * 0.85; // ~2.55 Å for carbon
            if d < best_dist {
                best_dist = d;
                best_atom = la.name.clone();
            }
            if d < r_cut {
                // Smooth linear-cubic overlap from 1.0 (d <= la.radius*0.85) down to 0.0 at r_cut
                let inner = la.radius * 0.85;
                let frac = if d <= inner {
                    1.0
                } else {
                    1.0 - (d - inner) / (r_cut - inner)
                };
                if frac > best_overlap {
                    best_overlap = frac;
                }
            }
        }

        if best_overlap > 0.05 {
            // Releasing a water with excess free energy ΔG gives ΔΔG_disp = -overlap * occupancy * ΔG
            let eff_weight = best_overlap * site.occupancy.clamp(0.25, 1.0);
            let ddg = -eff_weight * site.delta_g;
            let ddh = -eff_weight * site.delta_h;
            let neg_tdds = -eff_weight * site.neg_tds_total;

            total_ddg += ddg;
            total_ddh += ddh;
            total_neg_tdds += neg_tdds;

            displaced_sites.push(DisplacedSiteHit {
                site_id: site.id,
                label: site.label.clone(),
                classification: site.classification,
                overlap_fraction: best_overlap,
                site_delta_g: site.delta_g,
                ddg_contribution: ddg,
                closest_ligand_atom: best_atom,
                min_distance: best_dist,
            });
        }
    }

    displaced_sites.sort_by(|a, b| a.ddg_contribution.total_cmp(&b.ddg_contribution));

    DisplacementScore {
        ligand_name: ligand.name.clone(),
        ddg_displacement: total_ddg,
        ddh_component: total_ddh,
        neg_tdds_component: total_neg_tdds,
        displaced_sites,
    }
}
