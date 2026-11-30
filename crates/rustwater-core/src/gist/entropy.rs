use crate::forcefield::GAS_CONSTANT_KCAL;
use crate::gist::grid::VoxelGrid;
use crate::types::{Quat, Vec3};
use rayon::prelude::*;
use std::f64::consts::PI;

/// Lightweight recorded water pose inside a GIST voxel for k-NN R^3 x SO(3) entropy & block-error estimation.
#[derive(Debug, Clone, Copy)]
pub struct WaterSample {
    pub frame: u32,
    pub pos: Vec3,
    pub orient: Quat,
    /// Instantaneous excess enthalpy (e_sw + e_ww - bulk_e_ww) for 4-block convergence error bars.
    pub dh_inst: f32,
}

/// Per-voxel entropy outputs (per-water kcal/mol penalties -TΔS; positive = unfavorable/ordered).
#[derive(Debug, Clone, Copy, Default)]
pub struct VoxelEntropy {
    pub neg_tds_trans: f64,
    pub neg_tds_orient: f64,
    pub neg_tds_six: f64,
}

/// High-accuracy digamma function ψ(x) = d/dx ln Γ(x) for positive x.
#[inline]
pub fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 7.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result += x.ln() - 0.5 * inv - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 / 252.0));
    result
}

/// Exact normalized Haar probability measure of a geodesic ball of radius `dw` on SO(3)/C2.
/// P(angle <= dw) = 2 * (dw - sin(dw)) / pi, clamped to (0, 1].
#[inline]
pub fn so3_c2_ball_prob(dw: f64) -> f64 {
    let clamped = dw.clamp(1e-7, PI);
    let p = 2.0 * (clamped - clamped.sin()) / PI;
    p.clamp(1e-18, 1.0)
}

/// Compute translational (-TΔS_trans), orientational (-TΔS_orient), and 6D coupled (-TΔS_six)
/// entropy penalties per voxel using Kozachenko-Leonenko k-NN in R^3 x SO(3)/C2.
///
/// Parallelized over all occupied voxels via Rayon.
pub fn compute_voxel_entropies(
    grid: &VoxelGrid,
    voxel_samples: &[Vec<WaterSample>],
    n_frames: usize,
    bulk_density: f64,
    temperature_k: f64,
    knn_k: usize,
) -> Vec<VoxelEntropy> {
    let n_vox = grid.n_voxels();
    if n_frames == 0 || n_vox == 0 {
        return vec![VoxelEntropy::default(); n_vox];
    }

    let k = knn_k.max(1);
    let rt = GAS_CONSTANT_KCAL * temperature_k;
    let psi_k = digamma(k as f64);
    let n_frames_f = n_frames as f64;
    let [nx, ny, nz] = grid.dims;

    (0..n_vox)
        .into_par_iter()
        .map(|v_idx| {
            let samples = &voxel_samples[v_idx];
            let nv = samples.len();
            if nv < 2 {
                return VoxelEntropy::default();
            }

            let (ix, iy, iz) = grid.unflatten(v_idx);

            // Gather candidate pool from this voxel and its immediate 3x3x3 neighborhood
            // (and expand to 5x5x5 if sparse) for exact translational & 6D k-NN without voxel boundary artifacts.
            let mut pool: Vec<WaterSample> = Vec::with_capacity(nv * 4);
            let collect_shell = |pool: &mut Vec<WaterSample>, radius: isize| {
                pool.clear();
                for dx in -radius..=radius {
                    let nx_i = ix as isize + dx;
                    if nx_i < 0 || nx_i >= nx as isize {
                        continue;
                    }
                    for dy in -radius..=radius {
                        let ny_i = iy as isize + dy;
                        if ny_i < 0 || ny_i >= ny as isize {
                            continue;
                        }
                        for dz in -radius..=radius {
                            let nz_i = iz as isize + dz;
                            if nz_i < 0 || nz_i >= nz as isize {
                                continue;
                            }
                            let nb_idx =
                                grid.flat_index(nx_i as usize, ny_i as usize, nz_i as usize);
                            pool.extend_from_slice(&voxel_samples[nb_idx]);
                        }
                    }
                }
            };

            collect_shell(&mut pool, 1);
            if pool.len() < k + 4 {
                collect_shell(&mut pool, 2);
            }

            // Cap pool size deterministically if a voxel has huge sample count (keeps runtime fast)
            let sample_step = if nv > 300 { nv / 300 } else { 1 };
            let eff_k_orient = k.min(nv - 1);
            let psi_k_orient = digamma(eff_k_orient as f64);
            let psi_nv = digamma(nv as f64);

            let mut sum_ln_trans = 0.0;
            let mut sum_ln_orient = 0.0;
            let mut sum_ln_six = 0.0;
            let mut count_trans = 0usize;
            let mut count_orient = 0usize;
            let mut count_six = 0usize;

            let mut dist_buf: Vec<f64> = Vec::with_capacity(pool.len());
            let mut six_buf: Vec<f64> = Vec::with_capacity(pool.len());
            let mut orient_buf: Vec<f64> = Vec::with_capacity(nv);

            for (i_idx, si) in samples.iter().enumerate().step_by(sample_step) {
                // 1) Translational (R^3) and Coupled 6D (R^3 x SO(3)/C2) k-NN across neighborhood pool
                dist_buf.clear();
                six_buf.clear();
                for sj in &pool {
                    // Exclude self (same frame & identical coordinate)
                    if sj.frame == si.frame && si.pos.dist_sq(sj.pos) < 1e-10 {
                        continue;
                    }
                    let dr2 = si.pos.dist_sq(sj.pos);
                    let dr = dr2.sqrt();
                    dist_buf.push(dr);

                    let dw = si.orient.water_geodesic_angle(sj.orient);
                    let d6 = (dr2 + dw * dw).sqrt();
                    six_buf.push(d6);
                }

                if dist_buf.len() >= k {
                    let kth_r = select_kth(&mut dist_buf, k - 1).max(1e-4);
                    let vol_3 = (4.0 / 3.0) * PI * kth_r * kth_r * kth_r;
                    let arg = n_frames_f * bulk_density * vol_3;
                    if arg > 1e-18 {
                        sum_ln_trans += arg.ln();
                        count_trans += 1;
                    }
                }

                if six_buf.len() >= k {
                    let kth_6 = select_kth(&mut six_buf, k - 1).max(1e-4);
                    // 6D ball measure in R^3 x SO(3)/C2: (pi * rho_0 / 24) * d6^6
                    let mu_6 = (PI / 24.0) * bulk_density * kth_6.powi(6);
                    let arg6 = n_frames_f * mu_6;
                    if arg6 > 1e-18 {
                        sum_ln_six += arg6.ln();
                        count_six += 1;
                    }
                }

                // 2) Orientational k-NN within the voxel on SO(3)/C2
                orient_buf.clear();
                for (j_idx, sj) in samples.iter().enumerate() {
                    if j_idx == i_idx {
                        continue;
                    }
                    orient_buf.push(si.orient.water_geodesic_angle(sj.orient));
                }
                if orient_buf.len() >= eff_k_orient {
                    let kth_dw = select_kth(&mut orient_buf, eff_k_orient - 1);
                    let p_ball = so3_c2_ball_prob(kth_dw);
                    sum_ln_orient += p_ball.ln();
                    count_orient += 1;
                }
            }

            // ΔS = R * (mean(ln(...)) - ψ(k)), so -TΔS = -RT * (mean(ln(...)) - ψ(k))
            // Positive -TΔS = unfavorable entropic restriction!
            let neg_tds_trans = if count_trans > 0 {
                let ds_r = (sum_ln_trans / count_trans as f64) - psi_k;
                (-rt * ds_r).clamp(-2.5, 6.0)
            } else {
                0.0
            };

            let neg_tds_orient = if count_orient > 0 {
                // Exact bias-free SO(3)/C2 estimator: E[ln P_k + ψ(N_v) - ψ(k)] = 0 for uniform bulk
                let ds_r = (sum_ln_orient / count_orient as f64) + psi_nv - psi_k_orient;
                (-rt * ds_r).clamp(-1.0, 5.0)
            } else {
                0.0
            };

            let neg_tds_six = if count_six > 0 {
                let ds_r = (sum_ln_six / count_six as f64) - psi_k;
                (-rt * ds_r).clamp(-2.5, 9.0)
            } else {
                neg_tds_trans + neg_tds_orient
            };

            VoxelEntropy {
                neg_tds_trans,
                neg_tds_orient,
                neg_tds_six,
            }
        })
        .collect()
}

/// Fast O(N) average-case k-th smallest selection using `select_nth_unstable_by`.
#[inline]
fn select_kth(vals: &mut [f64], k_zero_based: usize) -> f64 {
    let idx = k_zero_based.min(vals.len().saturating_sub(1));
    let (_, val, _) = vals.select_nth_unstable_by(idx, |a, b| a.total_cmp(b));
    *val
}
