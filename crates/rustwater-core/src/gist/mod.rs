pub mod align;
pub mod energy;
pub mod entropy;
pub mod grid;
pub mod hsa;

use crate::gist::align::PocketAligner;
use crate::gist::energy::{
    solute_water_energy, water_solute_hbond, water_water_energy, water_water_hbond, FrameWater,
};
use crate::gist::entropy::{compute_voxel_entropies, WaterSample};
use crate::gist::grid::{SpatialHash, VoxelGrid};
use crate::gist::hsa::{cluster_hydration_sites, VoxelAccum};
use crate::trajectory::TrajectoryReader;
use crate::types::{
    AnalysisResult, GistConfig, GistGridData, LigandStructure, Quat, RunSummary,
    SiteClassification, SoluteRenderAtom, Topology, Vec3,
};
use anyhow::{bail, Result};
use rayon::prelude::*;
use std::time::Instant;

/// Stream through a trajectory and compute full 3D GIST thermodynamics (energy + R^3 x SO(3) k-NN entropy)
/// and WaterMap/HSA clustered hydration sites.
pub fn run_gist_analysis<F>(
    topo: &Topology,
    reader: &mut dyn TrajectoryReader,
    config: &GistConfig,
    sample_ligands: Vec<LigandStructure>,
    mut on_progress: F,
) -> Result<AnalysisResult>
where
    F: FnMut(usize, Option<usize>, &str),
{
    let t_start = Instant::now();

    if topo.waters.is_empty() {
        bail!("Topology contains 0 explicit water molecules (expected HOH/WAT/SOL/TIP3 residues)");
    }

    // Determine grid center (user-specified or solute geometric centroid)
    let center = match config.center {
        Some(c) => Vec3::new(c[0], c[1], c[2]),
        None => compute_solute_center(topo),
    };

    let grid = VoxelGrid::from_center_and_box(center, config.box_size, config.grid_spacing);
    let n_vox = grid.n_voxels();
    let wp = config.water_model.params();
    let bulk_e_ww = config.bulk_energy_override.unwrap_or(wp.bulk_e_ww);
    let bulk_density = config.bulk_density_override.unwrap_or(wp.bulk_density);
    let cutoff = config.cutoff;
    let cutoff_sq = cutoff * cutoff;

    let mut accums = vec![VoxelAccum::default(); n_vox];
    let mut voxel_samples: Vec<Vec<WaterSample>> = vec![Vec::new(); n_vox];

    let frames_hint = reader.n_frames_hint();
    let stride = config.stride.max(1);
    let mut raw_idx = 0usize;
    let mut frames_analyzed = 0usize;

    on_progress(0, frames_hint, "Streaming trajectory frames...");

    let exclude_set: std::collections::HashSet<String> = config
        .exclude_residues
        .iter()
        .map(|s| s.trim().to_uppercase())
        .filter(|s| !s.is_empty())
        .collect();
    let active_solute_indices: Vec<usize> = if exclude_set.is_empty() {
        topo.solute_indices.clone()
    } else {
        topo.solute_indices
            .iter()
            .copied()
            .filter(|&idx| !exclude_set.contains(&topo.atoms[idx].res_name.to_uppercase()))
            .collect()
    };

    let aligner = if config.auto_align {
        PocketAligner::from_topology(topo, center)
    } else {
        None
    };
    let mut sum_rmsd = 0.0f64;

    let roi_half_x = 0.5 * grid.dims[0] as f64 * grid.spacing + cutoff + 1.5;
    let roi_half_y = 0.5 * grid.dims[1] as f64 * grid.spacing + cutoff + 1.5;
    let roi_half_z = 0.5 * grid.dims[2] as f64 * grid.spacing + cutoff + 1.5;
    // Spherical bounding radius for rotation-invariant ROI pre-filtering in mobile frame
    let roi_radius = (roi_half_x * roi_half_x + roi_half_y * roi_half_y + roi_half_z * roi_half_z).sqrt();

    loop {
        if let Some(max_f) = config.max_frames {
            if frames_analyzed >= max_f {
                break;
            }
        }
        let should_process = raw_idx >= config.start_frame && (raw_idx - config.start_frame) % stride == 0;
        if !should_process {
            if !reader.skip_next_frame()? {
                break;
            }
            raw_idx += 1;
            continue;
        }
        let Some(frame) = reader.read_next_frame()? else {
            break;
        };
        raw_idx += 1;

        if frame.coords.len() < topo.atoms.len() {
            bail!(
                "Trajectory frame {} has {} atoms, fewer than topology ({})",
                frame.index,
                frame.coords.len(),
                topo.atoms.len()
            );
        }

        let box_dims = frame.box_dims.or(topo.box_dims);

        // Optional on-the-fly Horn/Kabsch binding-site backbone superposition + PBC unwrapping
        let xform = aligner.as_ref().map(|al| al.align_frame(&frame.coords, box_dims));
        if let Some(ref xf) = xform {
            sum_rmsd += xf.rmsd;
        }

        let mob_roi_center = match xform {
            Some(ref xf) => xf.inverse_point(center),
            None => center,
        };

        // Fast O(N) ROI pre-filter in the mobile frame (skips ~99% of bulk waters & lipids in large boxes!)
        let in_mob_roi = |p: Vec3| -> bool {
            let d = p.min_image_delta(mob_roi_center, box_dims);
            d.x.abs() <= roi_radius && d.y.abs() <= roi_radius && d.z.abs() <= roi_radius
        };

        let mut roi_waters: Vec<FrameWater> = Vec::with_capacity(2048);
        let mut grid_waters: Vec<(usize, usize)> = Vec::with_capacity(512); // (local_roi_w_idx, voxel_idx)

        for (w_idx, wm) in topo.waters.iter().enumerate() {
            let o = frame.coords[wm.o_idx];
            if !in_mob_roi(o) {
                continue;
            }
            let h1 = frame.coords[wm.h1_idx];
            let h2 = frame.coords[wm.h2_idx];

            let (o_aligned, h1_aligned, h2_aligned) = if let Some(ref xf) = xform {
                xf.apply_water(o, h1, h2, box_dims)
            } else {
                let o_w = center + o.min_image_delta(center, box_dims);
                let oh1 = h1.min_image_delta(o, box_dims);
                let oh2 = h2.min_image_delta(o, box_dims);
                (o_w, o_w + oh1, o_w + oh2)
            };

            // Tighter AABB check in aligned reference frame
            let d_ref = o_aligned - center;
            if d_ref.x.abs() > roi_half_x || d_ref.y.abs() > roi_half_y || d_ref.z.abs() > roi_half_z {
                continue;
            }

            let local_idx = roi_waters.len();
            roi_waters.push(FrameWater::new(w_idx, o_aligned, h1_aligned, h2_aligned, &wp));
            if let Some(v_idx) = grid.point_to_voxel(o_aligned) {
                grid_waters.push((local_idx, v_idx));
            }
        }

        if grid_waters.is_empty() {
            frames_analyzed += 1;
            continue;
        }

        let mut roi_solute_indices: Vec<usize> = Vec::with_capacity(2048);
        let mut roi_solute_pts: Vec<Vec3> = Vec::with_capacity(2048);
        for &atom_idx in &active_solute_indices {
            let p = frame.coords[atom_idx];
            if !in_mob_roi(p) {
                continue;
            }
            let p_aligned = if let Some(ref xf) = xform {
                xf.apply_point(p, box_dims)
            } else {
                center + p.min_image_delta(center, box_dims)
            };
            let d_ref = p_aligned - center;
            if d_ref.x.abs() <= roi_half_x && d_ref.y.abs() <= roi_half_y && d_ref.z.abs() <= roi_half_z {
                roi_solute_indices.push(atom_idx);
                roi_solute_pts.push(p_aligned);
            }
        }

        // Build spatial hashes ONLY over local ROI atoms & waters
        let water_o_pts: Vec<Vec3> = roi_waters.iter().map(|fw| fw.o).collect();
        let water_hash = SpatialHash::build(&water_o_pts, cutoff);
        let solute_hash = SpatialHash::build(&roi_solute_pts, cutoff);

        // Parallel energy & H-bond evaluation for all waters inside the GIST box
        let frame_num = frames_analyzed as u32;
        let per_water_results: Vec<(usize, WaterSample, f64, f64, f64, f64)> = grid_waters
            .par_iter()
            .map(|&(local_w_idx, v_idx)| {
                let fw = &roi_waters[local_w_idx];

                // Water-water interaction energy (half-counted) & H-bonds
                let mut e_ww_sum = 0.0;
                let mut hb_wat = 0.0;
                water_hash.for_each_neighbor(fw.o, |nb_local| {
                    if nb_local == local_w_idx {
                        return;
                    }
                    let other = &roi_waters[nb_local];
                    e_ww_sum += 0.5 * water_water_energy(fw, other, &wp, cutoff_sq, None);
                    if water_water_hbond(fw, other, None) {
                        hb_wat += 1.0;
                    }
                });

                // Solute-water interaction energy & H-bonds
                let mut e_sw_sum = 0.0;
                let mut hb_prot = 0.0;
                solute_hash.for_each_neighbor(fw.o, |local_s| {
                    let atom_idx = roi_solute_indices[local_s];
                    let atom = &topo.atoms[atom_idx];
                    let apos = roi_solute_pts[local_s];
                    e_sw_sum += solute_water_energy(fw, atom, apos, &wp, cutoff_sq, None);
                    if water_solute_hbond(fw, atom, apos, None) {
                        hb_prot += 1.0;
                    }
                });

                let orient = Quat::from_water_oh1h2(fw.o, fw.h1, fw.h2);
                let dh_inst = (e_sw_sum + (e_ww_sum - bulk_e_ww)) as f32;
                let sample = WaterSample {
                    frame: frame_num,
                    pos: fw.o,
                    orient,
                    dh_inst,
                };
                (v_idx, sample, e_sw_sum, e_ww_sum, hb_prot, hb_wat)
            })
            .collect();

        for (v_idx, sample, e_sw, e_ww, hb_p, hb_w) in per_water_results {
            let a = &mut accums[v_idx];
            a.count += 1;
            a.sum_e_sw += e_sw;
            a.sum_e_ww += e_ww;
            a.sum_hb_prot += hb_p;
            a.sum_hb_wat += hb_w;
            voxel_samples[v_idx].push(sample);
        }

        frames_analyzed += 1;
        if frames_analyzed % 10 == 0 {
            on_progress(frames_analyzed, frames_hint, "Evaluating GIST energies...");
        }
    }

    if frames_analyzed == 0 {
        bail!("No trajectory frames were analyzed (check start_frame / stride / file)");
    }

    on_progress(
        frames_analyzed,
        Some(frames_analyzed),
        "Computing k-NN R^3 x SO(3) entropies...",
    );

    // Parallel k-NN translational + orientational + 6D entropy estimation
    let entropies = compute_voxel_entropies(
        &grid,
        &voxel_samples,
        frames_analyzed,
        bulk_density,
        config.temperature_k,
        config.knn_k,
    );

    for (a, ent) in accums.iter_mut().zip(entropies.iter()) {
        a.neg_tds_trans = ent.neg_tds_trans;
        a.neg_tds_orient = ent.neg_tds_orient;
        a.neg_tds_six = ent.neg_tds_six;
    }

    // Build flattened volumetric fields
    let mut g_o = vec![0.0f32; n_vox];
    let mut e_sw_dens = vec![0.0f32; n_vox];
    let mut de_ww_dens = vec![0.0f32; n_vox];
    let mut delta_h_dens = vec![0.0f32; n_vox];
    let mut neg_tds_trans_dens = vec![0.0f32; n_vox];
    let mut neg_tds_orient_dens = vec![0.0f32; n_vox];
    let mut delta_g_dens = vec![0.0f32; n_vox];
    let mut delta_g_norm = vec![0.0f32; n_vox];

    let norm_vol = (frames_analyzed as f64) * grid.voxel_volume;
    let bulk_n_per_voxel = bulk_density * norm_vol;
    let mut total_grid_dg = 0.0;

    for (i, a) in accums.iter().enumerate() {
        if a.count == 0 {
            continue;
        }
        let n_f = a.count as f64;
        let rho = n_f / norm_vol; // waters / Å^3
        g_o[i] = (n_f / bulk_n_per_voxel) as f32;

        let e_sw_w = a.sum_e_sw / n_f;
        let de_ww_w = (a.sum_e_ww / n_f) - bulk_e_ww;
        let dh_w = e_sw_w + de_ww_w;
        let neg_tds_w = (a.neg_tds_trans + a.neg_tds_orient).max(0.0);
        let dg_w = dh_w + neg_tds_w;

        e_sw_dens[i] = (rho * e_sw_w) as f32;
        de_ww_dens[i] = (rho * de_ww_w) as f32;
        delta_h_dens[i] = (rho * dh_w) as f32;
        neg_tds_trans_dens[i] = (rho * a.neg_tds_trans) as f32;
        neg_tds_orient_dens[i] = (rho * a.neg_tds_orient) as f32;
        delta_g_dens[i] = (rho * dg_w) as f32;
        delta_g_norm[i] = dg_w as f32;

        total_grid_dg += (rho * dg_w) * grid.voxel_volume;
    }

    let grid_data = GistGridData {
        meta: grid.metadata(),
        g_o,
        e_sw_dens,
        de_ww_dens,
        delta_h_dens,
        neg_tds_trans_dens,
        neg_tds_orient_dens,
        delta_g_dens,
        delta_g_norm,
    };

    on_progress(
        frames_analyzed,
        Some(frames_analyzed),
        "Clustering HSA hydration sites...",
    );

    let sites = cluster_hydration_sites(
        &grid,
        &grid_data,
        &accums,
        &voxel_samples,
        topo,
        config,
        frames_analyzed,
        bulk_e_ww,
    );

    // Prepare compact solute atoms for 3D UI visualization
    let solute_atoms = build_solute_render_atoms(topo, center, config.box_size);

    let n_unhappy = sites
        .iter()
        .filter(|s| s.classification == SiteClassification::Unhappy)
        .count();
    let n_marginal = sites
        .iter()
        .filter(|s| s.classification == SiteClassification::Marginal)
        .count();
    let n_neutral = sites
        .iter()
        .filter(|s| s.classification == SiteClassification::Neutral)
        .count();
    let n_happy = sites
        .iter()
        .filter(|s| s.classification == SiteClassification::Happy)
        .count();
    let total_displaceable_dg: f64 = sites
        .iter()
        .filter(|s| s.delta_g > 0.0)
        .map(|s| s.delta_g * s.occupancy)
        .sum();

    let elapsed_ms = t_start.elapsed().as_millis() as u64;
    let frames_per_sec = if elapsed_ms > 0 {
        (frames_analyzed as f64) / (elapsed_ms as f64 / 1000.0)
    } else {
        frames_analyzed as f64 * 1000.0
    };

    let summary = RunSummary {
        system_name: topo.name.clone(),
        frames_analyzed,
        total_waters: topo.waters.len(),
        water_model: config.water_model.display_name().to_string(),
        temperature_k: config.temperature_k,
        bulk_energy_kcal: bulk_e_ww,
        bulk_density_a3: bulk_density,
        elapsed_ms,
        frames_per_sec,
        n_sites_total: sites.len(),
        n_unhappy,
        n_marginal,
        n_neutral,
        n_happy,
        total_displaceable_dg,
        total_grid_dg,
        auto_aligned: aligner.is_some(),
        mean_pocket_rmsd_a: if aligner.is_some() && frames_analyzed > 0 {
            sum_rmsd / (frames_analyzed as f64)
        } else {
            0.0
        },
    };

    let mut final_config = config.clone();
    final_config.center = Some(center.to_array());

    // Auto-extract any bound small-molecule ligand (e.g. LIG) if none were passed explicitly
    let final_ligands = if sample_ligands.is_empty() {
        extract_embedded_ligands(topo)
    } else {
        sample_ligands
    };

    Ok(AnalysisResult {
        summary,
        config: final_config,
        grid: grid_data,
        sites,
        solute_atoms,
        sample_ligands: final_ligands,
    })
}

fn compute_solute_center(topo: &Topology) -> Vec3 {
    use crate::topology::{is_lipid_residue, is_standard_protein_residue};
    if topo.solute_indices.is_empty() {
        return Vec3::zero();
    }

    // 1) If a bound small-molecule ligand (non-protein, non-lipid, 5..180 atoms) is present, auto-center on it!
    let mut lig_sum = Vec3::zero();
    let mut lig_count = 0usize;
    for &idx in &topo.solute_indices {
        let a = &topo.atoms[idx];
        if !is_standard_protein_residue(&a.res_name) && !is_lipid_residue(&a.res_name) {
            lig_sum = lig_sum + a.position;
            lig_count += 1;
        }
    }
    if (5..=250).contains(&lig_count) {
        return lig_sum / (lig_count as f64);
    }

    // 2) Otherwise center on protein CA atoms (avoids skewing by huge lipid bilayers)
    let mut ca_sum = Vec3::zero();
    let mut ca_count = 0usize;
    for &idx in &topo.solute_indices {
        let a = &topo.atoms[idx];
        if a.name == "CA" && is_standard_protein_residue(&a.res_name) {
            ca_sum = ca_sum + a.position;
            ca_count += 1;
        }
    }
    if ca_count > 0 {
        return ca_sum / (ca_count as f64);
    }

    // 3) Fallback: all non-lipid solute atoms
    let mut sum = Vec3::zero();
    let mut cnt = 0usize;
    for &idx in &topo.solute_indices {
        let a = &topo.atoms[idx];
        if !is_lipid_residue(&a.res_name) {
            sum = sum + a.position;
            cnt += 1;
        }
    }
    if cnt > 0 {
        sum / (cnt as f64)
    } else {
        Vec3::zero()
    }
}

fn extract_embedded_ligands(topo: &Topology) -> Vec<LigandStructure> {
    use crate::forcefield::vdw_radius;
    use crate::topology::{is_lipid_residue, is_standard_protein_residue};
    use crate::types::LigandAtom;
    use std::collections::BTreeMap;

    let mut by_res: BTreeMap<String, Vec<LigandAtom>> = BTreeMap::new();
    for &idx in &topo.solute_indices {
        let a = &topo.atoms[idx];
        if a.element == "H" || is_standard_protein_residue(&a.res_name) || is_lipid_residue(&a.res_name) {
            continue;
        }
        by_res.entry(a.res_name.clone()).or_default().push(LigandAtom {
            name: a.name.clone(),
            radius: vdw_radius(&a.element),
            element: a.element.clone(),
            pos: a.position.to_array(),
        });
    }

    by_res
        .into_iter()
        .filter(|(_, atoms)| (3..=120).contains(&atoms.len()))
        .take(2)
        .map(|(rname, atoms)| LigandStructure {
            name: format!("Bound {rname}"),
            description: format!("Auto-extracted bound residue {rname} ({} heavy atoms)", atoms.len()),
            atoms,
        })
        .collect()
}

fn build_solute_render_atoms(
    topo: &Topology,
    center: Vec3,
    box_size: [f64; 3],
) -> Vec<SoluteRenderAtom> {
    use crate::topology::{is_lipid_residue, is_standard_protein_residue};

    let half_diag = 0.5
        * (box_size[0] * box_size[0] + box_size[1] * box_size[1] + box_size[2] * box_size[2])
            .sqrt();
    let pocket_cut = half_diag + 4.0;
    let backbone_cut = half_diag + 22.0;

    topo.solute_indices
        .iter()
        .filter_map(|&idx| {
            let a = &topo.atoms[idx];
            if a.element == "H" {
                return None;
            }
            let d = a.position.dist(center);
            let is_lipid = is_lipid_residue(&a.res_name);
            let is_pocket = d <= pocket_cut && !is_lipid;
            let keep_backbone = (a.name == "CA" || a.name == "O")
                && is_standard_protein_residue(&a.res_name)
                && d <= backbone_cut;

            if !keep_backbone && !is_pocket {
                return None;
            }
            Some(SoluteRenderAtom {
                index: a.index,
                name: a.name.clone(),
                res_name: a.res_name.clone(),
                chain_id: a.chain_id.clone(),
                res_seq: a.res_seq,
                element: a.element.clone(),
                pos: [a.position.x as f32, a.position.y as f32, a.position.z as f32],
                is_backbone: a.is_backbone,
                is_pocket,
                is_polar: a.is_hbond_acceptor || a.is_hbond_donor,
            })
        })
        .collect()
}
