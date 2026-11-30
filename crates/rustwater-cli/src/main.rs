mod cli;
mod server;

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use colored::*;
use indicatif::{ProgressBar, ProgressStyle};
use rustwater_core::{
    apply_parameters_from, demo, export, load_ligand_atoms, load_topology, open_trajectory,
    run_gist_analysis, score_ligand_displacement, AnalysisResult, GistConfig, WaterModel,
};
use std::fs;
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "rustwater",
    version,
    about = "RustWater — Binding-Site Hydration Thermodynamics Engine (Open-Source WaterMap / GIST)",
    long_about = "High-performance Rust engine for streaming .dcd/.xtc trajectories into 3D voxelized Inhomogeneous Fluid Solvation Theory (energy + k-NN R³×SO(3) entropy) and happy/unhappy hydration site clustering.\nLicense: Academic & Non-Commercial Use Only."
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Stream a .dcd or .xtc trajectory and run full 3D GIST + HSA hydration site analysis
    Analyze {
        /// Topology file (.pdb, .gro, .prmtop, or .psf)
        #[arg(short, long)]
        topology: PathBuf,
        /// Trajectory file (.dcd or .xtc)
        #[arg(short = 'x', long)]
        traj: PathBuf,
        /// Optional force-field parameter file (.prmtop, .psf, .top, or .itp) to override charges & LJ
        #[arg(short, long)]
        params: Option<PathBuf>,
        /// Grid center "x,y,z" in Angstroms (auto-computed from solute if omitted)
        #[arg(long)]
        center: Option<String>,
        /// Grid box dimensions "lx,ly,lz" in Angstroms
        #[arg(long, default_value = "16,16,16")]
        box_size: String,
        /// Voxel spacing in Angstroms
        #[arg(long, default_value_t = 0.5)]
        spacing: f64,
        /// Water force-field model (tip3p, tip3, tip4pew, tip4p2005, opc, spce, spc)
        #[arg(long, default_value = "tip3p")]
        water_model: String,
        /// Temperature in Kelvin
        #[arg(long, default_value_t = 300.0)]
        temperature: f64,
        /// Non-bonded cutoff in Angstroms
        #[arg(long, default_value_t = 9.0)]
        cutoff: f64,
        /// k for k-NN R³×SO(3) entropy estimation
        #[arg(long, default_value_t = 1)]
        knn_k: usize,
        /// Start frame index (0-based)
        #[arg(long, default_value_t = 0)]
        start: usize,
        /// Frame stride
        #[arg(long, default_value_t = 1)]
        stride: usize,
        /// Optional maximum frames to process
        #[arg(long)]
        max_frames: Option<usize>,
        /// Minimum g(O) peak threshold for HSA clustering
        #[arg(long, default_value_t = 2.0)]
        hsa_threshold: f64,
        /// Disable automatic on-the-fly Kabsch binding-site RMSD alignment (enabled by default)
        #[arg(long, default_value_t = false)]
        no_align: bool,
        /// Optional comma-separated residue names to exclude from solute energies (e.g. "LIG,POPC")
        #[arg(long)]
        exclude_res: Option<String>,
        /// Output directory for JSON, OpenDX, PyMOL, ChimeraX, and PandaDock/PandaMap files
        #[arg(short, long, default_value = "rustwater_out")]
        out_dir: PathBuf,
    },

    /// Generate a KRAS G12D Switch-II pocket PDB + DCD benchmark, run GIST, score sample ligands, and export all artifacts
    Demo {
        /// Output directory for generated PDB/DCD and analysis exports
        #[arg(short, long, default_value = "rustwater_demo")]
        out_dir: PathBuf,
        /// Number of MD frames to synthesize
        #[arg(long, default_value_t = 100)]
        frames: usize,
        /// Random seed
        #[arg(long, default_value_t = 42)]
        seed: u64,
    },

    /// Inspect a saved rustwater_result.json bundle in the terminal
    Inspect {
        /// Path to rustwater_result.json
        result: PathBuf,
    },

    /// Score a docked ligand (.pdb or .sdf) for hydration-site displacement ΔΔG_disp (WaterMap / PandaDock scoring)
    Score {
        /// Path to rustwater_result.json
        result: PathBuf,
        /// Path to docked ligand (.pdb or .sdf/.mol)
        #[arg(short, long)]
        ligand: PathBuf,
    },

    /// Suggest medicinal-chemistry substituent growth vectors from a bound ligand into nearby unhappy waters
    Vectors {
        /// Path to rustwater_result.json
        result: PathBuf,
        /// Path to bound ligand (.pdb or .sdf/.mol)
        #[arg(short, long)]
        ligand: PathBuf,
    },

    /// Batch-rescore a multi-pose .sdf or multi-MODEL .pdb docking file (e.g. from PandaDock) against the hydration map
    Rescore {
        /// Path to rustwater_result.json
        result: PathBuf,
        /// One or more multi-pose .sdf or .pdb ligand files
        #[arg(short, long, required = true)]
        poses: Vec<PathBuf>,
    },

    /// Compare Target vs Off-Target hydration maps (Selectivity Diff Mode) to pinpoint isoform/mutant selectivity hotspots
    Diff {
        /// Target rustwater_result.json
        target: PathBuf,
        /// Off-Target rustwater_result.json
        offtarget: PathBuf,
        /// Site matching radius in Angstroms
        #[arg(long, default_value_t = 2.2)]
        radius: f64,
    },

    /// Export OpenDX (.dx), PyMOL (.pml), ChimeraX (.cxc), Sites PDB/CSV, and PandaDock/PandaMap JSONs from a result JSON
    Export {
        /// Path to rustwater_result.json
        result: PathBuf,
        /// Output directory
        #[arg(short, long, default_value = "rustwater_export")]
        out_dir: PathBuf,
        /// Optional receptor PDB filename referenced in PyMOL/ChimeraX scripts
        #[arg(long)]
        receptor: Option<String>,
    },

    /// Run a multi-threaded RustWater GIST performance benchmark
    Bench {
        /// Number of frames to benchmark
        #[arg(long, default_value_t = 150)]
        frames: usize,
    },

    /// Launch the interactive 3D WebGL Hydration Workbench in your browser
    Serve {
        /// Host address to bind
        #[arg(long, default_value = "127.0.0.1")]
        host: String,
        /// Port to listen on
        #[arg(short, long, default_value_t = 7878)]
        port: u16,
        /// Optional precomputed rustwater_result.json to load on startup
        #[arg(short, long)]
        load: Option<PathBuf>,
        /// Automatically open the browser
        #[arg(long)]
        open: bool,
    },
}

#[tokio::main]
async fn main() -> Result<()> {
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| tracing_subscriber::EnvFilter::new("info")),
        )
        .without_time()
        .init();

    let cli = Cli::parse();

    match cli.command {
        Commands::Analyze {
            topology,
            traj,
            params,
            center,
            box_size,
            spacing,
            water_model,
            temperature,
            cutoff,
            knn_k,
            start,
            stride,
            max_frames,
            hsa_threshold,
            no_align,
            exclude_res,
            out_dir,
        } => {
            cli::print_banner();
            let wm = WaterModel::parse_str(&water_model)
                .ok_or_else(|| anyhow::anyhow!("Unknown water model '{water_model}'"))?;
            let center_arr = match center {
                Some(ref s) => Some(parse_vec3_csv(s)?),
                None => None,
            };
            let box_arr = parse_vec3_csv(&box_size)?;
            let exclude_residues: Vec<String> = exclude_res
                .unwrap_or_default()
                .split(',')
                .map(|s| s.trim().to_uppercase())
                .filter(|s| !s.is_empty())
                .collect();

            let config = GistConfig {
                center: center_arr,
                box_size: box_arr,
                grid_spacing: spacing,
                temperature_k: temperature,
                water_model: wm,
                cutoff,
                knn_k,
                start_frame: start,
                max_frames,
                stride,
                hsa_density_threshold: hsa_threshold,
                auto_align: !no_align,
                exclude_residues,
                ..GistConfig::default()
            };

            println!("{} {}", "Loading topology:".bold(), topology.display());
            let mut topo = load_topology(&topology, wm)?;
            if let Some(pp) = params {
                println!("{} {}", "Applying FF params:".bold(), pp.display());
                apply_parameters_from(&mut topo, &pp, wm)?;
            }
            println!(
                "  Found {} atoms ({} solute, {} explicit waters)",
                topo.atoms.len(),
                topo.solute_indices.len(),
                topo.waters.len()
            );

            let mut reader = open_trajectory(&traj)?;
            let pb = make_progress_bar(reader.n_frames_hint().unwrap_or(100));
            let result = run_gist_analysis(&topo, reader.as_mut(), &config, vec![], |done, total, msg| {
                if let Some(t) = total {
                    pb.set_length(t as u64);
                }
                pb.set_position(done as u64);
                pb.set_message(msg.to_string());
            })?;
            pb.finish_and_clear();

            cli::print_analysis_report(&result);

            let rec_name = topology.file_name().and_then(|s| s.to_str());
            let created = export::export_all(&result, &out_dir, rec_name)?;
            println!(
                "{} Exported {} files into {}",
                "✓".bright_green().bold(),
                created.len(),
                out_dir.display().to_string().bright_cyan()
            );
        }

        Commands::Demo {
            out_dir,
            frames,
            seed,
        } => {
            cli::print_banner();
            println!(
                "{} Synthesizing KRAS G12D Switch-II pocket ({frames} TIP3P frames)...",
                "→".bright_cyan()
            );
            let files = demo::generate_demo_files(&out_dir, frames, seed)?;
            println!(
                "  Created {} and {}",
                files.pdb_path.display(),
                files.dcd_path.display()
            );

            let topo = load_topology(&files.pdb_path, WaterModel::Tip3p)?;
            let mut reader = open_trajectory(&files.dcd_path)?;
            let hit_lig = load_ligand_atoms(&files.hit_ligand_pdb)?;
            let lead_lig = load_ligand_atoms(&files.lead_ligand_pdb)?;

            let pb = make_progress_bar(frames);
            let result = run_gist_analysis(
                &topo,
                reader.as_mut(),
                &files.recommended_config,
                vec![hit_lig.clone(), lead_lig.clone()],
                |done, total, msg| {
                    if let Some(t) = total {
                        pb.set_length(t as u64);
                    }
                    pb.set_position(done as u64);
                    pb.set_message(msg.to_string());
                },
            )?;
            pb.finish_and_clear();

            cli::print_analysis_report(&result);

            println!("{}", "Sample Lead-Optimization Displacement Scoring:".bold().underline());
            cli::print_displacement_score(&score_ligand_displacement(&result.sites, &hit_lig));
            cli::print_displacement_score(&score_ligand_displacement(&result.sites, &lead_lig));
            println!();

            let created = export::export_all(&result, &out_dir, Some("kras_g12d_switch2.pdb"))?;
            println!(
                "{} Exported {} files (OpenDX, PyMOL, ChimeraX, PandaDock, PandaMap, JSON) to {}",
                "✓".bright_green().bold(),
                created.len(),
                out_dir.display().to_string().bright_cyan()
            );
            println!(
                "  Tip: Launch the interactive 3D UI with: {}",
                format!("rustwater serve --load {}/rustwater_result.json --open", out_dir.display())
                    .bright_yellow()
            );
        }

        Commands::Inspect { result } => {
            cli::print_banner();
            let raw = fs::read_to_string(&result)
                .with_context(|| format!("Failed to read {}", result.display()))?;
            let parsed: AnalysisResult = serde_json::from_str(&raw)?;
            cli::print_analysis_report(&parsed);
        }

        Commands::Score { result, ligand } => {
            cli::print_banner();
            let raw = fs::read_to_string(&result)?;
            let parsed: AnalysisResult = serde_json::from_str(&raw)?;
            let lig = load_ligand_atoms(&ligand)?;
            let score = score_ligand_displacement(&parsed.sites, &lig);
            println!();
            cli::print_displacement_score(&score);
            println!();
        }

        Commands::Vectors { result, ligand } => {
            cli::print_banner();
            let raw = fs::read_to_string(&result)?;
            let parsed: AnalysisResult = serde_json::from_str(&raw)?;
            let lig = load_ligand_atoms(&ligand)?;
            let vecs = rustwater_core::suggest_growth_vectors(
                &parsed.sites,
                &lig,
                parsed.summary.temperature_k,
            );
            println!("\n{} ({} vectors found)\n", "Auto Growth-Vector Suggestions:".bold(), vecs.len());
            for v in &vecs {
                println!(
                    "  #{:<2} {:<4} → {:<4} ({:.2} Å)  ΔΔG≈{:+.2} kcal/mol (~{:.0}×)  [{}]  {}",
                    v.rank,
                    v.ligand_atom.bright_white().bold(),
                    v.site_label.bright_red().bold(),
                    v.distance_a,
                    v.predicted_ddg_kcal,
                    v.estimated_fold_gain,
                    v.strategy.cyan(),
                    v.suggested_groups
                );
                if let Some(ref w) = v.happy_water_warning {
                    println!("       {} {}", "⚠".yellow(), w.yellow());
                }
            }
            println!();
        }

        Commands::Rescore { result, poses } => {
            cli::print_banner();
            let raw = fs::read_to_string(&result)?;
            let parsed: AnalysisResult = serde_json::from_str(&raw)?;
            let mut all = Vec::new();
            for p in &poses {
                all.extend(rustwater_core::load_ligand_batch_from_path(p)?);
            }
            let ranked = rustwater_core::rescore_ligand_batch(&parsed.sites, &all);
            println!("\n{} ({} poses ranked)\n", "Batch Hydration Rescoring:".bold(), ranked.len());
            println!(
                "{:<5} {:<28} {:>9} {:>8} {:>8} {:>8}  {}",
                "Rank".bold().underline(),
                "Pose".bold().underline(),
                "ΔΔG_disp".bold().underline(),
                "Unhappy".bold().underline(),
                "HappyBrk".bold().underline(),
                "Bridged".bold().underline(),
                "Verdict".bold().underline()
            );
            for r in &ranked {
                println!(
                    "#{:<4} {:<28} {:>+9.2} {:>8} {:>8} {:>8}  {}",
                    r.rank,
                    &r.name[..r.name.len().min(28)],
                    r.ddg_displacement,
                    r.unhappy_displaced,
                    r.happy_broken,
                    r.happy_bridged,
                    r.verdict
                );
            }
            println!();
        }

        Commands::Diff {
            target,
            offtarget,
            radius,
        } => {
            cli::print_banner();
            let t_res: AnalysisResult = serde_json::from_str(&fs::read_to_string(&target)?)?;
            let o_res: AnalysisResult = serde_json::from_str(&fs::read_to_string(&offtarget)?)?;
            let rep = rustwater_core::compare_selectivity(&t_res, &o_res, radius);
            println!(
                "\n{} {} vs {}\n  Target-Selective Hotspots: {}  |  Off-Target Liabilities: {}  |  Best ΔΔG_sel: {:+.2} kcal/mol\n",
                "Selectivity Diff:".bold(),
                rep.target_name.bright_cyan(),
                rep.offtarget_name.yellow(),
                rep.n_target_selective.to_string().bright_magenta().bold(),
                rep.n_offtarget_liabilities,
                rep.best_selectivity_ddg
            );
            for d in rep.diffs.iter().take(12) {
                println!(
                    "  #{:<2} {:<18} T:{:<4} ({:+.2}) vs O:{:<4} ({:+.2})  →  ΔΔG_sel={:+.2} (~{:.0}×)  [{}]",
                    d.rank,
                    d.status,
                    d.target_label.as_deref().unwrap_or("-"),
                    d.target_delta_g,
                    d.offtarget_label.as_deref().unwrap_or("-"),
                    d.offtarget_delta_g,
                    d.ddg_selectivity,
                    d.estimated_selectivity_fold,
                    d.nearby_residue
                );
            }
            println!();
        }

        Commands::Export {
            result,
            out_dir,
            receptor,
        } => {
            let raw = fs::read_to_string(&result)?;
            let parsed: AnalysisResult = serde_json::from_str(&raw)?;
            let created = export::export_all(&parsed, &out_dir, receptor.as_deref())?;
            println!(
                "{} Exported {} files to {}",
                "✓".bright_green().bold(),
                created.len(),
                out_dir.display()
            );
        }

        Commands::Bench { frames } => {
            cli::print_banner();
            println!(
                "{} Benchmarking full 3D GIST (E_sw + E_ww + k-NN R³×SO(3) entropy + HSA) over {frames} frames...",
                "→".bright_cyan()
            );
            let res = demo::run_in_memory_demo(frames, 123, |_, _, _| {})?;
            let n_vox = res.grid.g_o.len();
            println!(
                "  {} {} frames × {} voxels ({} waters) completed in {} ms → {:.1} frames/sec ({:.0}k voxels/sec)",
                "✓".bright_green().bold(),
                res.summary.frames_analyzed,
                n_vox,
                res.summary.total_waters,
                res.summary.elapsed_ms,
                res.summary.frames_per_sec,
                (n_vox as f64) / (res.summary.elapsed_ms.max(1) as f64)
            );
        }

        Commands::Serve {
            host,
            port,
            load,
            open,
        } => {
            cli::print_banner();
            let initial = if let Some(p) = load {
                let raw = fs::read_to_string(&p)
                    .with_context(|| format!("Failed to read {}", p.display()))?;
                Some(serde_json::from_str::<AnalysisResult>(&raw)?)
            } else {
                None
            };
            server::run_server(&host, port, initial, open).await?;
        }
    }

    Ok(())
}

fn parse_vec3_csv(s: &str) -> Result<[f64; 3]> {
    let parts: Vec<f64> = s
        .split(',')
        .map(|p| p.trim().parse::<f64>())
        .collect::<std::result::Result<Vec<_>, _>>()
        .with_context(|| format!("Expected 'x,y,z' floats, got '{s}'"))?;
    if parts.len() != 3 {
        bail!("Expected 3 comma-separated floats, got '{s}'");
    }
    Ok([parts[0], parts[1], parts[2]])
}

fn make_progress_bar(total: usize) -> ProgressBar {
    let pb = ProgressBar::new(total as u64);
    pb.set_style(
        ProgressStyle::with_template(
            "{spinner:.cyan} [{elapsed_precise}] [{bar:36.cyan/blue}] {pos}/{len} ({eta}) {msg}",
        )
        .unwrap()
        .progress_chars("█▓░"),
    );
    pb
}
