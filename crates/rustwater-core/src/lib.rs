pub mod demo;
pub mod design;
pub mod export;
pub mod forcefield;
pub mod gist;
pub mod topology;
pub mod trajectory;
pub mod types;

pub use design::{
    compare_selectivity, load_ligand_batch_from_path, load_ligand_batch_from_str,
    rescore_ligand_batch, suggest_growth_vectors, synthesize_offtarget_comparison, BatchPoseScore,
    GrowthVectorSuggestion, SelectivityDiffReport, SelectivitySiteDiff,
};

pub use gist::hsa::score_ligand_displacement;
pub use gist::run_gist_analysis;
pub use topology::{apply_parameters_from, load_ligand_atoms, load_topology};
pub use trajectory::open_trajectory;
pub use types::*;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gist::entropy::{digamma, so3_c2_ball_prob};
    use std::f64::consts::PI;

    #[test]
    fn test_water_c2_quaternion_symmetry() {
        // Swapping H1 and H2 must give geodesic distance ~ 0 on SO(3)/C2
        let o = Vec3::new(0.0, 0.0, 0.0);
        let h1 = Vec3::new(0.757, 0.586, 0.0);
        let h2 = Vec3::new(-0.757, 0.586, 0.0);

        let q1 = Quat::from_water_oh1h2(o, h1, h2);
        let q2 = Quat::from_water_oh1h2(o, h2, h1);
        let ang = q1.water_geodesic_angle(q2);
        assert!(ang < 1e-6, "C2 swap should yield 0 geodesic angle, got {ang}");

        // 90-degree rotation around z should yield ~pi/2
        let h1_rot = Vec3::new(-0.586, 0.757, 0.0);
        let h2_rot = Vec3::new(-0.586, -0.757, 0.0);
        let q3 = Quat::from_water_oh1h2(o, h1_rot, h2_rot);
        let ang90 = q1.water_geodesic_angle(q3);
        assert!((ang90 - PI / 2.0).abs() < 1e-4, "Expected pi/2, got {ang90}");
    }

    #[test]
    fn test_digamma_and_so3_measure() {
        // ψ(1) = -gamma ≈ -0.5772156649
        assert!((digamma(1.0) - (-0.5772156649)).abs() < 1e-6);
        assert!((digamma(2.0) - (1.0 - 0.5772156649)).abs() < 1e-6);
        // P(pi/2) = 2*(pi/2 - 1)/pi = 1 - 2/pi ≈ 0.36338
        assert!((so3_c2_ball_prob(PI / 2.0) - (1.0 - 2.0 / PI)).abs() < 1e-6);
    }

    #[test]
    fn test_synthetic_kinase_gist_separates_happy_and_unhappy() {
        let result = demo::run_in_memory_demo(60, 42, |_, _, _| {}).expect("Demo GIST run failed");
        for s in &result.sites {
            println!(
                "{:3} {:?} occ={:.2} dG={:+.2} dH={:+.2} (Esw={:+.2}, dEww={:+.2}) -TdS={:+.2} (tr={:+.2}, or={:+.2}) hbp={:.1} hbw={:.1} near={}",
                s.label,
                s.classification,
                s.occupancy,
                s.delta_g,
                s.delta_h,
                s.e_sw,
                s.de_ww,
                s.neg_tds_total,
                s.neg_tds_trans,
                s.neg_tds_orient,
                s.hbonds_protein,
                s.hbonds_water,
                s.nearby_residues.first().map(|r| format!("{}{}", r.res_name, r.res_seq)).unwrap_or_default()
            );
        }
        assert!(result.summary.n_sites_total >= 4, "Should cluster multiple binding-site waters");
        assert!(
            result.summary.n_unhappy >= 1,
            "Should identify at least one high-energy unhappy back-pocket water (sites: {:#?})",
            result
                .sites
                .iter()
                .map(|s| (&s.label, s.delta_g, s.delta_h, s.neg_tds_total))
                .collect::<Vec<_>>()
        );
        assert!(
            result.summary.n_happy >= 1,
            "Should identify at least one happy bridging water"
        );

        // Optimized lead should outperform initial hinge fragment on displacement score!
        let score_hit = score_ligand_displacement(&result.sites, &result.sample_ligands[0]);
        let score_lead = score_ligand_displacement(&result.sites, &result.sample_ligands[1]);
        assert!(
            score_lead.ddg_displacement < score_hit.ddg_displacement,
            "Lead-02 ({:.2}) should have more favorable displacement ΔΔG than Hit-01 ({:.2})",
            score_lead.ddg_displacement,
            score_hit.ddg_displacement
        );
    }

    #[test]
    fn test_dcd_roundtrip_and_export() {
        let tmp = std::env::temp_dir().join("rustwater_unit_test_dcd");
        let _ = std::fs::remove_dir_all(&tmp);
        let files = demo::generate_demo_files(&tmp, 24, 7).expect("Failed to generate demo files");
        let topo = load_topology(&files.pdb_path, WaterModel::Tip3p).expect("PDB parse failed");
        let mut reader = open_trajectory(&files.dcd_path).expect("DCD open failed");
        assert_eq!(reader.n_atoms(), topo.atoms.len());
        let res = run_gist_analysis(&topo, reader.as_mut(), &files.recommended_config, vec![], |_, _, _| {})
            .expect("Streaming DCD GIST failed");
        assert_eq!(res.summary.frames_analyzed, 24);

        let out_dir = tmp.join("exports");
        let created = export::export_all(&res, &out_dir, Some("kinase_pocket.pdb")).expect("Export failed");
        assert!(created.len() >= 10);
        let _ = std::fs::remove_dir_all(&tmp);
    }
}
