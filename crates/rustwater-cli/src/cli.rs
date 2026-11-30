use colored::*;
use rustwater_core::{AnalysisResult, DisplacementScore, SiteClassification};

pub fn print_banner() {
    println!(
        "{}",
        "╔══════════════════════════════════════════════════════════════════════════════╗"
            .bright_cyan()
    );
    println!(
        "{}",
        "║   RustWater v0.1.0 — Binding-Site Hydration Thermodynamics Engine (GIST)    ║"
            .bright_cyan()
            .bold()
    );
    println!(
        "{}",
        "║   Streaming R³×SO(3) IFST · Happy/Unhappy Site Clustering · PandaDock Ready ║"
            .cyan()
    );
    println!(
        "{}",
        "║   License: Academic & Non-Commercial Use Only                               ║"
            .dimmed()
    );
    println!(
        "{}",
        "╚══════════════════════════════════════════════════════════════════════════════╝"
            .bright_cyan()
    );
}

pub fn print_analysis_report(result: &AnalysisResult) {
    let s = &result.summary;
    println!();
    println!("{} {}", "System:".bold(), s.system_name.bright_white());
    let align_str = if s.auto_aligned {
        format!(" | Kabsch RMSD: {:.2} Å", s.mean_pocket_rmsd_a)
    } else {
        String::new()
    };
    println!(
        "{} {} frames | {} waters | Model: {} | T = {:.1} K | Speed: {:.1} frames/s ({} ms){}",
        "Engine:".bold(),
        s.frames_analyzed.to_string().bright_cyan(),
        s.total_waters,
        s.water_model.yellow(),
        s.temperature_k,
        s.frames_per_sec,
        s.elapsed_ms,
        align_str.bright_cyan()
    );
    println!(
        "{} {} total  ({} {}, {} {}, {} {}, {} {})  |  Total displaceable ΔG = {:+.2} kcal/mol",
        "Sites: ".bold(),
        s.n_sites_total,
        s.n_unhappy.to_string().bright_red().bold(),
        "Unhappy".red(),
        s.n_marginal.to_string().yellow(),
        "Marginal".yellow(),
        s.n_neutral.to_string().white(),
        "Neutral".dimmed(),
        s.n_happy.to_string().bright_green().bold(),
        "Happy".green(),
        s.total_displaceable_dg
    );
    println!();

    // Header
    println!(
        "{:<5} {:<22} {:>6} {:>7} {:>6} {:>7} {:>7} {:>7} {:>7} {:>5} {:>5}  {}",
        "Site".bold().underline(),
        "Classification".bold().underline(),
        "Occ".bold().underline(),
        "ΔG".bold().underline(),
        "±Err".bold().underline(),
        "ΔH".bold().underline(),
        "-TΔS".bold().underline(),
        "-TΔStr".bold().underline(),
        "-TΔSor".bold().underline(),
        "HBp".bold().underline(),
        "HBw".bold().underline(),
        "Nearest Residue".bold().underline()
    );

    for site in &result.sites {
        let class_str = match site.classification {
            SiteClassification::Unhappy => "UNHAPPY (Displace!)".bright_red().bold(),
            SiteClassification::Marginal => "Marginal".yellow(),
            SiteClassification::Neutral => "Bulk-like".dimmed(),
            SiteClassification::Happy => "HAPPY (Keep/Bridge)".bright_green().bold(),
        };
        let dg_str = format!("{:+7.2}", site.delta_g);
        let dg_colored = if site.delta_g >= 1.5 {
            dg_str.bright_red().bold()
        } else if site.delta_g >= 0.0 {
            dg_str.yellow()
        } else if site.delta_g < -1.0 {
            dg_str.bright_green().bold()
        } else {
            dg_str.normal()
        };
        let near = site
            .nearby_residues
            .first()
            .map(|r| format!("{}{}:{} ({:.1}Å)", r.res_name, r.res_seq, r.atom_name, r.distance))
            .unwrap_or_else(|| "-".to_string());

        println!(
            "{:<5} {:<22} {:>6.2} {} {:>6.2} {:>+7.2} {:>+7.2} {:>+7.2} {:>+7.2} {:>5.1} {:>5.1}  {}",
            site.label.bright_white().bold(),
            class_str,
            site.occupancy,
            dg_colored,
            site.delta_g_err,
            site.delta_h,
            site.neg_tds_total,
            site.neg_tds_trans,
            site.neg_tds_orient,
            site.hbonds_protein,
            site.hbonds_water,
            near.dimmed()
        );
    }

    if let Some(top_unhappy) = result
        .sites
        .iter()
        .find(|x| x.classification == SiteClassification::Unhappy)
    {
        println!();
        println!(
            "{} {} (ΔG = {:+.2} kcal/mol): {}",
            "Top Lead-Opt Tip →".bright_yellow().bold(),
            top_unhappy.label.bright_red().bold(),
            top_unhappy.delta_g,
            top_unhappy.recommendation
        );
    }
    println!();
}

pub fn print_displacement_score(score: &DisplacementScore) {
    let ddg_fmt = format!("{:+.2} kcal/mol", score.ddg_displacement);
    let ddg_col = if score.ddg_displacement < -1.0 {
        ddg_fmt.bright_green().bold()
    } else if score.ddg_displacement > 0.5 {
        ddg_fmt.bright_red().bold()
    } else {
        ddg_fmt.yellow()
    };

    println!(
        "  {} {}  →  ΔΔG_disp = {}  (ΔΔH = {:+.2}, -TΔΔS = {:+.2}, {} sites displaced)",
        "Ligand:".bold(),
        score.ligand_name.bright_white(),
        ddg_col,
        score.ddh_component,
        score.neg_tdds_component,
        score.displaced_sites.len()
    );
    for hit in &score.displaced_sites {
        println!(
            "     • {:<4} ({:<8?}) overlap={:>4.0}%  site ΔG={:+.2}  →  ΔΔG={:+.2} kcal/mol  (closest: {} @ {:.2}Å)",
            hit.label,
            hit.classification,
            hit.overlap_fraction * 100.0,
            hit.site_delta_g,
            hit.ddg_contribution,
            hit.closest_ligand_atom,
            hit.min_distance
        );
    }
}
