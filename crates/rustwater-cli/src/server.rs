use anyhow::Result;
use axum::extract::{DefaultBodyLimit, Multipart, Path as AxumPath, State};
use axum::http::{header, StatusCode, Uri};
use axum::response::{IntoResponse, Response};
use axum::routing::{get, post};
use axum::{Json, Router};
use rust_embed::Embed;
use rustwater_core::{
    apply_parameters_from, demo, export, load_topology, open_trajectory, run_gist_analysis,
    score_ligand_displacement, AnalysisResult, DisplacementScore, GistConfig, LigandAtom,
    LigandStructure, WaterModel,
};
use serde::{Deserialize, Serialize};
use std::net::SocketAddr;
use std::path::PathBuf;
use std::sync::{Arc, RwLock};
use tower_http::cors::{Any, CorsLayer};

#[derive(Embed)]
#[folder = "../../web/dist"]
struct EmbeddedAssets;

#[derive(Clone)]
struct AppState {
    active_result: Arc<RwLock<Option<AnalysisResult>>>,
    job_status: Arc<RwLock<JobStatus>>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct JobStatus {
    running: bool,
    frames_done: usize,
    frames_total: Option<usize>,
    stage: String,
    error: Option<String>,
}

impl Default for JobStatus {
    fn default() -> Self {
        Self {
            running: false,
            frames_done: 0,
            frames_total: None,
            stage: "Idle".to_string(),
            error: None,
        }
    }
}

#[derive(Debug, Deserialize)]
struct DemoRequest {
    n_frames: Option<usize>,
    seed: Option<u64>,
}

#[derive(Debug, Deserialize)]
struct LocalAnalyzeRequest {
    topology_path: String,
    trajectory_path: String,
    params_path: Option<String>,
    config: Option<GistConfig>,
}

#[derive(Debug, Deserialize)]
struct ScoreRequest {
    ligand_name: String,
    description: Option<String>,
    atoms: Vec<LigandAtom>,
}

#[derive(Debug, Deserialize)]
struct InteractionRequest {
    /// "water" or "ligand"
    target: String,
    site_id: Option<usize>,
    ligand_index: Option<usize>,
    ligand: Option<LigandStructure>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct TypedInteraction {
    interaction_type: String,
    category: String,
    residue_name: String,
    residue_number: i32,
    chain: String,
    protein_atom: String,
    target_atom: String,
    distance: f64,
    protein_pos: Option<[f32; 3]>,
    target_pos: Option<[f32; 3]>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct InteractionProfile {
    engine: String,
    target_kind: String,
    target_label: String,
    target_center: [f64; 3],
    n_interactions: usize,
    by_type: std::collections::BTreeMap<String, usize>,
    interactions: Vec<TypedInteraction>,
}

pub async fn run_server(
    host: &str,
    port: u16,
    initial_result: Option<AnalysisResult>,
    open_browser: bool,
) -> Result<()> {
    let initial = match initial_result {
        Some(r) => Some(r),
        None => {
            // Precompute the KRAS G12D Switch-II pocket demo on startup so the 3D workbench opens instantly populated!
            tracing::info!("Precomputing KRAS G12D Switch-II pocket hydration benchmark...");
            demo::run_in_memory_demo(90, 42, |_, _, _| {}).ok()
        }
    };

    let state = AppState {
        active_result: Arc::new(RwLock::new(initial)),
        job_status: Arc::new(RwLock::new(JobStatus::default())),
    };

    let cors = CorsLayer::new()
        .allow_origin(Any)
        .allow_methods(Any)
        .allow_headers(Any);

    let app = Router::new()
        .route("/api/health", get(api_health))
        .route("/api/status", get(api_status))
        .route("/api/result", get(api_get_result))
        .route("/api/demo", post(api_run_demo))
        .route("/api/analyze/local", post(api_analyze_local))
        .route(
            "/api/analyze/upload",
            post(api_analyze_upload).layer(DefaultBodyLimit::disable()),
        )
        .route(
            "/api/load",
            post(api_load_result).layer(DefaultBodyLimit::disable()),
        )
        .route("/api/score", post(api_score_ligand))
        .route("/api/interactions", post(api_interactions))
        .route("/api/design/vectors", post(api_design_vectors))
        .route("/api/design/rescore", post(api_design_rescore))
        .route(
            "/api/design/rescore/upload",
            post(api_design_rescore_upload).layer(DefaultBodyLimit::disable()),
        )
        .route(
            "/api/design/selectivity",
            post(api_design_selectivity).layer(DefaultBodyLimit::disable()),
        )
        .route(
            "/api/design/selectivity/demo",
            post(api_design_selectivity_demo),
        )
        .route(
            "/api/ligand/upload",
            post(api_upload_ligand).layer(DefaultBodyLimit::disable()),
        )
        .route("/api/export/{kind}", get(api_export_file))
        .fallback(static_handler)
        .layer(DefaultBodyLimit::disable())
        .layer(cors)
        .with_state(state);

    let addr: SocketAddr = format!("{host}:{port}").parse()?;
    let url = format!("http://{host}:{port}");
    println!("  → RustWater Interactive 3D Workbench listening at {url}");
    println!("  → Press Ctrl+C to stop.");

    if open_browser {
        let _ = open::that(&url);
    }

    let listener = tokio::net::TcpListener::bind(addr).await?;
    axum::serve(listener, app).await?;
    Ok(())
}

async fn api_health() -> impl IntoResponse {
    Json(serde_json::json!({
        "status": "ok",
        "service": "rustwater",
        "version": env!("CARGO_PKG_VERSION"),
        "license": "Academic & Non-Commercial Use Only"
    }))
}

async fn api_status(State(state): State<AppState>) -> impl IntoResponse {
    let st = state.job_status.read().unwrap().clone();
    Json(st)
}

async fn api_get_result(State(state): State<AppState>) -> Response {
    let guard = state.active_result.read().unwrap();
    if let Some(ref res) = *guard {
        Json(res).into_response()
    } else {
        (
            StatusCode::NOT_FOUND,
            Json(serde_json::json!({"error": "No analysis loaded yet. Trigger /api/demo or run an analysis."})),
        )
            .into_response()
    }
}

async fn api_run_demo(
    State(state): State<AppState>,
    Json(req): Json<DemoRequest>,
) -> Response {
    let n_frames = req.n_frames.unwrap_or(100).clamp(20, 600);
    let seed = req.seed.unwrap_or(42);
    let status_lock = state.job_status.clone();

    {
        let mut st = status_lock.write().unwrap();
        st.running = true;
        st.frames_done = 0;
        st.frames_total = Some(n_frames);
        st.stage = "Generating synthetic kinase MD benchmark...".to_string();
        st.error = None;
    }

    let status_cb = status_lock.clone();
    let res = tokio::task::spawn_blocking(move || {
        demo::run_in_memory_demo(n_frames, seed, move |done, total, stage| {
            if let Ok(mut st) = status_cb.write() {
                st.frames_done = done;
                st.frames_total = total;
                st.stage = stage.to_string();
            }
        })
    })
    .await;

    match res {
        Ok(Ok(analysis)) => {
            *state.active_result.write().unwrap() = Some(analysis.clone());
            let mut st = status_lock.write().unwrap();
            st.running = false;
            st.stage = "Completed".to_string();
            Json(analysis).into_response()
        }
        Ok(Err(e)) => {
            let mut st = status_lock.write().unwrap();
            st.running = false;
            st.error = Some(e.to_string());
            (
                StatusCode::INTERNAL_SERVER_ERROR,
                Json(serde_json::json!({"error": e.to_string()})),
            )
                .into_response()
        }
        Err(e) => (
            StatusCode::INTERNAL_SERVER_ERROR,
            Json(serde_json::json!({"error": e.to_string()})),
        )
            .into_response(),
    }
}

async fn api_analyze_local(
    State(state): State<AppState>,
    Json(req): Json<LocalAnalyzeRequest>,
) -> Response {
    let config = req.config.unwrap_or_default();
    let topo_path = PathBuf::from(&req.topology_path);
    let traj_path = PathBuf::from(&req.trajectory_path);
    let params_path = req.params_path.map(PathBuf::from);
    let status_lock = state.job_status.clone();

    {
        let mut st = status_lock.write().unwrap();
        st.running = true;
        st.frames_done = 0;
        st.frames_total = None;
        st.stage = "Loading topology & opening trajectory stream...".to_string();
        st.error = None;
    }

    let status_cb = status_lock.clone();
    let res = tokio::task::spawn_blocking(move || -> Result<AnalysisResult> {
        let mut topo = load_topology(&topo_path, config.water_model)?;
        if let Some(pp) = params_path {
            apply_parameters_from(&mut topo, &pp, config.water_model)?;
        }
        let mut reader = open_trajectory(&traj_path)?;
        run_gist_analysis(&topo, reader.as_mut(), &config, vec![], move |done, total, stage| {
            if let Ok(mut st) = status_cb.write() {
                st.frames_done = done;
                st.frames_total = total;
                st.stage = stage.to_string();
            }
        })
    })
    .await;

    match res {
        Ok(Ok(analysis)) => {
            *state.active_result.write().unwrap() = Some(analysis.clone());
            let mut st = status_lock.write().unwrap();
            st.running = false;
            st.stage = "Completed".to_string();
            Json(analysis).into_response()
        }
        Ok(Err(e)) => {
            let mut st = status_lock.write().unwrap();
            st.running = false;
            st.error = Some(e.to_string());
            (
                StatusCode::BAD_REQUEST,
                Json(serde_json::json!({"error": e.to_string()})),
            )
                .into_response()
        }
        Err(e) => (
            StatusCode::INTERNAL_SERVER_ERROR,
            Json(serde_json::json!({"error": e.to_string()})),
        )
            .into_response(),
    }
}

async fn api_analyze_upload(
    State(state): State<AppState>,
    mut multipart: Multipart,
) -> Response {
    let tmp_dir = std::env::temp_dir().join(format!("rustwater_upload_{}", uuid::Uuid::new_v4()));
    if let Err(e) = std::fs::create_dir_all(&tmp_dir) {
        return (
            StatusCode::INTERNAL_SERVER_ERROR,
            Json(serde_json::json!({"error": e.to_string()})),
        )
            .into_response();
    }

    let mut topo_path: Option<PathBuf> = None;
    let mut traj_path: Option<PathBuf> = None;
    let mut params_path: Option<PathBuf> = None;
    let mut config = GistConfig::default();

    loop {
        let mut field = match multipart.next_field().await {
            Ok(Some(f)) => f,
            Ok(None) => break,
            Err(e) => {
                tracing::error!("Multipart next_field error: {e:?}");
                let _ = std::fs::remove_dir_all(&tmp_dir);
                return (
                    StatusCode::BAD_REQUEST,
                    Json(serde_json::json!({
                        "error": format!("Upload error while reading multipart stream: {} (tip: for multi-GB local trajectories, use the 'Local Paths' tab for instant zero-copy disk streaming)", e.body_text())
                    })),
                )
                    .into_response();
            }
        };

        let name = field.name().unwrap_or("").to_string();
        let file_name = field.file_name().unwrap_or("file.dat").to_string();
        let safe_name: String = file_name
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '.' || c == '_' || c == '-' {
                    c
                } else {
                    '_'
                }
            })
            .collect();
        let safe_name = if safe_name.is_empty() {
            format!("{name}.dat")
        } else {
            safe_name
        };

        if name == "config" {
            match field.text().await {
                Ok(txt) => {
                    if let Ok(parsed) = serde_json::from_str::<GistConfig>(&txt) {
                        config = parsed;
                    }
                }
                Err(e) => {
                    tracing::warn!("Failed reading config field: {e:?}");
                }
            }
            continue;
        }

        if name == "water_model" {
            if let Ok(txt) = field.text().await {
                if let Some(wm) = WaterModel::parse_str(&txt) {
                    config.water_model = wm;
                }
            }
            continue;
        }

        // Stream file chunks directly to disk in a per-field subdir so original filename is preserved
        let field_dir = tmp_dir.join(if name.is_empty() { "file" } else { &name });
        if let Err(e) = std::fs::create_dir_all(&field_dir) {
            let _ = std::fs::remove_dir_all(&tmp_dir);
            return (
                StatusCode::INTERNAL_SERVER_ERROR,
                Json(serde_json::json!({"error": format!("Failed to create upload dir: {e}")})),
            )
                .into_response();
        }
        let dest = field_dir.join(&safe_name);
        let mut out_file = match tokio::fs::File::create(&dest).await {
            Ok(f) => tokio::io::BufWriter::with_capacity(256 * 1024, f),
            Err(e) => {
                let _ = std::fs::remove_dir_all(&tmp_dir);
                return (
                    StatusCode::INTERNAL_SERVER_ERROR,
                    Json(serde_json::json!({"error": format!("Failed to create temp file: {e}")})),
                )
                    .into_response();
            }
        };

        use tokio::io::AsyncWriteExt;
        loop {
            match field.chunk().await {
                Ok(Some(chunk)) => {
                    if let Err(e) = out_file.write_all(&chunk).await {
                        let _ = std::fs::remove_dir_all(&tmp_dir);
                        return (
                            StatusCode::INTERNAL_SERVER_ERROR,
                            Json(serde_json::json!({"error": format!("Disk write error: {e}")})),
                        )
                            .into_response();
                    }
                }
                Ok(None) => break,
                Err(e) => {
                    tracing::error!("Multipart chunk error on field '{name}': {e:?}");
                    let _ = std::fs::remove_dir_all(&tmp_dir);
                    return (
                        StatusCode::BAD_REQUEST,
                        Json(serde_json::json!({
                            "error": format!("Upload error on '{name}': {} (tip: for very large trajectories, use the 'Local Paths' tab for zero-copy streaming)", e.body_text())
                        })),
                    )
                        .into_response();
                }
            }
        }
        if let Err(e) = out_file.flush().await {
            let _ = std::fs::remove_dir_all(&tmp_dir);
            return (
                StatusCode::INTERNAL_SERVER_ERROR,
                Json(serde_json::json!({"error": format!("Disk flush error: {e}")})),
            )
                .into_response();
        }

        match name.as_str() {
            "topology" => topo_path = Some(dest),
            "trajectory" => traj_path = Some(dest),
            "params" => params_path = Some(dest),
            _ => {}
        }
    }

    let (Some(topo_p), Some(traj_p)) = (topo_path, traj_path) else {
        let _ = std::fs::remove_dir_all(&tmp_dir);
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "Both 'topology' (.pdb/.gro/.prmtop/.psf) and 'trajectory' (.dcd/.xtc) files are required"})),
        )
            .into_response();
    };

    let status_lock = state.job_status.clone();
    {
        let mut st = status_lock.write().unwrap();
        st.running = true;
        st.frames_done = 0;
        st.stage = "Running GIST on uploaded trajectory...".to_string();
        st.error = None;
    }

    let status_cb = status_lock.clone();
    let cleanup_dir = tmp_dir.clone();
    let res = tokio::task::spawn_blocking(move || -> Result<AnalysisResult> {
        let mut topo = load_topology(&topo_p, config.water_model)?;
        if let Some(pp) = params_path {
            apply_parameters_from(&mut topo, &pp, config.water_model)?;
        }
        let mut reader = open_trajectory(&traj_p)?;
        let out = run_gist_analysis(&topo, reader.as_mut(), &config, vec![], move |done, total, stage| {
            if let Ok(mut st) = status_cb.write() {
                st.frames_done = done;
                st.frames_total = total;
                st.stage = stage.to_string();
            }
        });
        let _ = std::fs::remove_dir_all(&cleanup_dir);
        out
    })
    .await;

    match res {
        Ok(Ok(analysis)) => {
            *state.active_result.write().unwrap() = Some(analysis.clone());
            let mut st = status_lock.write().unwrap();
            st.running = false;
            st.stage = "Completed".to_string();
            Json(analysis).into_response()
        }
        Ok(Err(e)) => {
            let mut st = status_lock.write().unwrap();
            st.running = false;
            st.error = Some(e.to_string());
            (
                StatusCode::BAD_REQUEST,
                Json(serde_json::json!({"error": e.to_string()})),
            )
                .into_response()
        }
        Err(e) => (
            StatusCode::INTERNAL_SERVER_ERROR,
            Json(serde_json::json!({"error": e.to_string()})),
        )
            .into_response(),
    }
}

async fn api_load_result(
    State(state): State<AppState>,
    Json(result): Json<AnalysisResult>,
) -> impl IntoResponse {
    *state.active_result.write().unwrap() = Some(result.clone());
    Json(result)
}

async fn api_score_ligand(
    State(state): State<AppState>,
    Json(req): Json<ScoreRequest>,
) -> Response {
    let guard = state.active_result.read().unwrap();
    let Some(ref res) = *guard else {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No active hydration analysis loaded"})),
        )
            .into_response();
    };
    let lig = LigandStructure {
        name: req.ligand_name,
        description: req.description.unwrap_or_default(),
        atoms: req.atoms,
    };
    let score: DisplacementScore = score_ligand_displacement(&res.sites, &lig);
    Json(score).into_response()
}

/// Upload an external docked ligand (.pdb / .sdf / .mol) and append it to the active result's showcase ligands.
async fn api_upload_ligand(
    State(state): State<AppState>,
    mut multipart: Multipart,
) -> Response {
    let tmp_dir = std::env::temp_dir().join(format!("rustwater_lig_{}", uuid::Uuid::new_v4()));
    if let Err(e) = std::fs::create_dir_all(&tmp_dir) {
        return (
            StatusCode::INTERNAL_SERVER_ERROR,
            Json(serde_json::json!({"error": e.to_string()})),
        )
            .into_response();
    }

    let mut lig_path: Option<PathBuf> = None;
    while let Ok(Some(mut field)) = multipart.next_field().await {
        let fname = field.file_name().unwrap_or("ligand.pdb").to_string();
        let safe: String = fname
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '.' || c == '_' || c == '-' {
                    c
                } else {
                    '_'
                }
            })
            .collect();
        let dest = tmp_dir.join(if safe.is_empty() { "ligand.pdb" } else { &safe });
        let mut out = match tokio::fs::File::create(&dest).await {
            Ok(f) => f,
            Err(e) => {
                let _ = std::fs::remove_dir_all(&tmp_dir);
                return (
                    StatusCode::INTERNAL_SERVER_ERROR,
                    Json(serde_json::json!({"error": e.to_string()})),
                )
                    .into_response();
            }
        };
        use tokio::io::AsyncWriteExt;
        while let Ok(Some(chunk)) = field.chunk().await {
            let _ = out.write_all(&chunk).await;
        }
        let _ = out.flush().await;
        lig_path = Some(dest);
    }

    let Some(p) = lig_path else {
        let _ = std::fs::remove_dir_all(&tmp_dir);
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No ligand file (.pdb/.sdf/.mol) provided"})),
        )
            .into_response();
    };

    let parsed = rustwater_core::load_ligand_atoms(&p);
    let _ = std::fs::remove_dir_all(&tmp_dir);

    match parsed {
        Ok(lig) => {
            let mut guard = state.active_result.write().unwrap();
            if let Some(ref mut res) = *guard {
                res.sample_ligands.push(lig.clone());
                let idx = res.sample_ligands.len() - 1;
                Json(serde_json::json!({
                    "ligand": lig,
                    "index": idx,
                    "sample_ligands": res.sample_ligands,
                }))
                .into_response()
            } else {
                (
                    StatusCode::BAD_REQUEST,
                    Json(serde_json::json!({"error": "No active hydration analysis loaded"})),
                )
                    .into_response()
            }
        }
        Err(e) => (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": e.to_string()})),
        )
            .into_response(),
    }
}

/// Detect typed molecular interactions for a clicked hydration water or ligand using installed PandaMap
/// (with an automatic fast native Rust fallback if PandaMap is unavailable).
async fn api_interactions(
    State(state): State<AppState>,
    Json(req): Json<InteractionRequest>,
) -> Response {
    let res_opt = state.active_result.read().unwrap().clone();
    let Some(result) = res_opt else {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No active analysis loaded"})),
        )
            .into_response();
    };

    let profile = tokio::task::spawn_blocking(move || compute_interaction_profile(&result, req))
        .await
        .map_err(|e| anyhow::anyhow!(e))
        .and_then(|r| r);

    match profile {
        Ok(p) => Json(p).into_response(),
        Err(e) => (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": e.to_string()})),
        )
            .into_response(),
    }
}

fn compute_interaction_profile(
    result: &AnalysisResult,
    req: InteractionRequest,
) -> Result<InteractionProfile> {
    let is_water = req.target == "water";

    // Resolve target atoms, label, and center
    let (target_label, target_center, target_atoms, exclude_site_id, exclude_res_name): (
        String,
        [f64; 3],
        Vec<LigandAtom>,
        Option<usize>,
        Option<String>,
    ) = if is_water {
        let sid = req
            .site_id
            .ok_or_else(|| anyhow::anyhow!("site_id required for water target"))?;
        let site = result
            .sites
            .iter()
            .find(|s| s.id == sid)
            .ok_or_else(|| anyhow::anyhow!("Hydration site {sid} not found"))?;
        (
            site.label.clone(),
            site.center,
            vec![LigandAtom {
                name: "O".to_string(),
                element: "O".to_string(),
                pos: site.center,
                radius: 1.52,
            }],
            Some(sid),
            None,
        )
    } else {
        let lig = if let Some(l) = req.ligand {
            l
        } else {
            let idx = req.ligand_index.unwrap_or(0);
            result
                .sample_ligands
                .get(idx)
                .cloned()
                .ok_or_else(|| anyhow::anyhow!("Ligand index {idx} not found"))?
        };
        let n = lig.atoms.len().max(1) as f64;
        let mut cx = 0.0;
        let mut cy = 0.0;
        let mut cz = 0.0;
        for a in &lig.atoms {
            cx += a.pos[0];
            cy += a.pos[1];
            cz += a.pos[2];
        }
        // If this ligand was auto-extracted from the topology (e.g. "Bound LIG"), exclude those atoms from receptor
        let ex_res = lig
            .name
            .strip_prefix("Bound ")
            .map(|s| s.trim().to_uppercase());
        (
            lig.name.clone(),
            [cx / n, cy / n, cz / n],
            lig.atoms,
            None,
            ex_res,
        )
    };

    // Attempt PandaMap Python bridge first
    let mut engine = "RustWater Native".to_string();
    let mut interactions: Vec<TypedInteraction> = Vec::new();

    if let Ok((pm_version, pm_list)) = run_pandamap_bridge(
        result,
        &target_atoms,
        is_water,
        exclude_site_id,
        exclude_res_name.as_deref(),
    ) {
        engine = format!("PandaMap {pm_version}");
        interactions = pm_list;
    }

    // Native enrichment / fallback:
    // - If PandaMap returned nothing (or isn't installed), compute full typed interactions natively.
    // - For hydration waters, always supplement with neighboring water-bridges (other W_j within 3.5 Å)
    //   and hydrophobic pocket enclosure contacts (nonpolar C/S within 4.2 Å) so the water viewpoint is rich!
    if interactions.is_empty() {
        interactions = detect_native_interactions(
            result,
            &target_atoms,
            is_water,
            exclude_site_id,
            exclude_res_name.as_deref(),
        );
    } else if is_water {
        let tc = target_center;
        // Add water-water bridges to neighboring hydration sites
        for other in &result.sites {
            if Some(other.id) == exclude_site_id {
                continue;
            }
            let d = dist3(tc, other.center);
            if d <= 3.6 {
                interactions.push(TypedInteraction {
                    interaction_type: "water_bridges".to_string(),
                    category: "Water Bridge".to_string(),
                    residue_name: other.label.clone(),
                    residue_number: other.id as i32,
                    chain: "W".to_string(),
                    protein_atom: "O".to_string(),
                    target_atom: "O".to_string(),
                    distance: d,
                    protein_pos: Some([
                        other.center[0] as f32,
                        other.center[1] as f32,
                        other.center[2] as f32,
                    ]),
                    target_pos: Some([tc[0] as f32, tc[1] as f32, tc[2] as f32]),
                });
            }
        }
        // Add hydrophobic carbon enclosure contacts if PandaMap only detected polar H-bonds on the water
        let has_hydrophobic = interactions.iter().any(|x| x.interaction_type == "hydrophobic");
        if !has_hydrophobic {
            let mut seen_res = std::collections::HashSet::new();
            for a in &result.solute_atoms {
                if a.element != "C" && a.element != "S" {
                    continue;
                }
                let ap = [a.pos[0] as f64, a.pos[1] as f64, a.pos[2] as f64];
                let d = dist3(tc, ap);
                if d <= 4.1 && seen_res.insert((a.chain_id.clone(), a.res_seq)) {
                    interactions.push(TypedInteraction {
                        interaction_type: "hydrophobic".to_string(),
                        category: "Hydrophobic Enclosure".to_string(),
                        residue_name: a.res_name.clone(),
                        residue_number: a.res_seq,
                        chain: a.chain_id.clone(),
                        protein_atom: a.name.clone(),
                        target_atom: "O".to_string(),
                        distance: d,
                        protein_pos: Some(a.pos),
                        target_pos: Some([tc[0] as f32, tc[1] as f32, tc[2] as f32]),
                    });
                }
            }
        }
    }

    // Deduplicate & sort by distance, capping at 28 clearest interactions
    interactions.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    let mut dedup: Vec<TypedInteraction> = Vec::with_capacity(interactions.len());
    let mut seen = std::collections::HashSet::new();
    for item in interactions {
        let key = (
            item.interaction_type.clone(),
            item.chain.clone(),
            item.residue_number,
            item.protein_atom.clone(),
        );
        if seen.insert(key) {
            dedup.push(item);
        }
        if dedup.len() >= 28 {
            break;
        }
    }

    let mut by_type = std::collections::BTreeMap::new();
    for item in &dedup {
        *by_type.entry(item.category.clone()).or_insert(0usize) += 1;
    }

    Ok(InteractionProfile {
        engine,
        target_kind: if is_water {
            "water".to_string()
        } else {
            "ligand".to_string()
        },
        target_label,
        target_center,
        n_interactions: dedup.len(),
        by_type,
        interactions: dedup,
    })
}

fn run_pandamap_bridge(
    result: &AnalysisResult,
    target_atoms: &[LigandAtom],
    is_water: bool,
    exclude_site_id: Option<usize>,
    exclude_res_name: Option<&str>,
) -> Result<(String, Vec<TypedInteraction>)> {
    use std::io::Write;
    use std::process::Command;

    let tmp_pdb = std::env::temp_dir().join(format!("rw_pm_{}.pdb", uuid::Uuid::new_v4()));
    let res_tag = if is_water { "WTR" } else { "LIG" };

    // Compute target centroid to include nearby receptor atoms (within 12 Å)
    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut cz = 0.0;
    for a in target_atoms {
        cx += a.pos[0];
        cy += a.pos[1];
        cz += a.pos[2];
    }
    let n = target_atoms.len().max(1) as f64;
    let tc = [cx / n, cy / n, cz / n];

    {
        let mut f = std::fs::File::create(&tmp_pdb)?;
        let mut serial = 1usize;

        for a in &result.solute_atoms {
            if let Some(ex) = exclude_res_name {
                if a.res_name.eq_ignore_ascii_case(ex) {
                    continue;
                }
            }
            let ap = [a.pos[0] as f64, a.pos[1] as f64, a.pos[2] as f64];
            if dist3(ap, tc) > 13.0 {
                continue;
            }
            let aname = if a.name.len() < 4 {
                format!(" {:<3}", a.name)
            } else {
                format!("{:<4}", &a.name[..4])
            };
            let chain = a.chain_id.chars().next().unwrap_or('A');
            writeln!(
                f,
                "ATOM  {:5} {aname} {:>3} {chain}{:4}    {:8.3}{:8.3}{:8.3}  1.00  0.00          {:>2}",
                serial % 100000,
                &a.res_name[..a.res_name.len().min(3)],
                a.res_seq % 10000,
                a.pos[0],
                a.pos[1],
                a.pos[2],
                &a.element[..a.element.len().min(2)]
            )?;
            serial += 1;
        }

        // Include target atoms as HETATM with res_tag ("WTR" or "LIG")
        for a in target_atoms {
            let aname = if a.name.len() < 4 {
                format!(" {:<3}", a.name)
            } else {
                format!("{:<4}", &a.name[..4])
            };
            writeln!(
                f,
                "HETATM{:5} {aname} {res_tag} L   1    {:8.3}{:8.3}{:8.3}  1.00  0.00          {:>2}",
                serial % 100000,
                a.pos[0],
                a.pos[1],
                a.pos[2],
                &a.element[..a.element.len().min(2)]
            )?;
            serial += 1;
        }

        // Include surrounding hydration sites as HOH for water-bridge detection
        for s in &result.sites {
            if Some(s.id) == exclude_site_id {
                continue;
            }
            if dist3(s.center, tc) > 12.0 {
                continue;
            }
            writeln!(
                f,
                "HETATM{:5}  O   HOH W{:4}    {:8.3}{:8.3}{:8.3}{:6.2}{:6.2}           O",
                serial % 100000,
                s.id % 10000,
                s.center[0],
                s.center[1],
                s.center[2],
                s.occupancy.clamp(0.0, 1.0),
                s.delta_g.clamp(-99.0, 99.0)
            )?;
            serial += 1;
        }
        writeln!(f, "END")?;
    }

    let py_script = r#"
import sys, json
import pandamap
pdb_path, res_tag = sys.argv[1], sys.argv[2]
m = pandamap.HybridProtLigMapper(pdb_path, ligand_resname=res_tag)
m.detect_interactions()
d = m.interactions_as_dict()
print(json.dumps({
    "version": d.get("pandamap_version", getattr(pandamap, "__version__", "4.x")),
    "interactions": d.get("interactions", [])
}))
"#;

    let output = Command::new("python3")
        .arg("-c")
        .arg(py_script)
        .arg(&tmp_pdb)
        .arg(res_tag)
        .output();
    let _ = std::fs::remove_file(&tmp_pdb);

    let out = output?;
    if !out.status.success() {
        anyhow::bail!(
            "PandaMap failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }

    let parsed: serde_json::Value = serde_json::from_slice(&out.stdout)?;
    let version = parsed
        .get("version")
        .and_then(|v| v.as_str())
        .unwrap_or("4.x")
        .to_string();

    let mut list = Vec::new();
    if let Some(arr) = parsed.get("interactions").and_then(|v| v.as_array()) {
        for item in arr {
            let itype = item
                .get("type")
                .and_then(|v| v.as_str())
                .unwrap_or("contact")
                .to_string();
            let res = item.get("residue");
            let rname = res
                .and_then(|r| r.get("name"))
                .and_then(|v| v.as_str())
                .unwrap_or("UNK")
                .to_string();
            let rnum = res
                .and_then(|r| r.get("number"))
                .and_then(|v| v.as_i64())
                .unwrap_or(0) as i32;
            let chain = res
                .and_then(|r| r.get("chain"))
                .and_then(|v| v.as_str())
                .unwrap_or("A")
                .to_string();
            let patom = item
                .get("protein_atom")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string();
            let latom = item
                .get("ligand_atom")
                .and_then(|v| v.as_str())
                .unwrap_or("O")
                .to_string();
            let distance = item
                .get("distance")
                .and_then(|v| v.as_f64())
                .unwrap_or(0.0);

            // Resolve 3D coordinates for highlighted 3D contact lines
            let ppos = result
                .solute_atoms
                .iter()
                .find(|a| a.res_seq == rnum && a.name == patom && (a.chain_id == chain || chain.is_empty()))
                .map(|a| a.pos);
            let tpos = target_atoms
                .iter()
                .find(|a| a.name == latom)
                .or_else(|| target_atoms.first())
                .map(|a| [a.pos[0] as f32, a.pos[1] as f32, a.pos[2] as f32]);

            list.push(TypedInteraction {
                category: humanize_interaction_type(&itype),
                interaction_type: itype,
                residue_name: rname,
                residue_number: rnum,
                chain,
                protein_atom: patom,
                target_atom: latom,
                distance,
                protein_pos: ppos,
                target_pos: tpos,
            });
        }
    }

    Ok((version, list))
}

fn detect_native_interactions(
    result: &AnalysisResult,
    target_atoms: &[LigandAtom],
    is_water: bool,
    exclude_site_id: Option<usize>,
    exclude_res_name: Option<&str>,
) -> Vec<TypedInteraction> {
    let mut out = Vec::new();
    for ta in target_atoms {
        let t_elem = ta.element.to_uppercase();
        let t_polar = matches!(t_elem.as_str(), "O" | "N");
        let t_halogen = matches!(t_elem.as_str(), "F" | "CL" | "BR" | "I");

        for pa in &result.solute_atoms {
            if let Some(ex) = exclude_res_name {
                if pa.res_name.eq_ignore_ascii_case(ex) {
                    continue;
                }
            }
            let pp = [pa.pos[0] as f64, pa.pos[1] as f64, pa.pos[2] as f64];
            let d = dist3(ta.pos, pp);
            if d > 4.4 {
                continue;
            }
            let p_elem = pa.element.to_uppercase();
            let itype = if t_polar && pa.is_polar && d <= 3.5 {
                let is_ionic = matches!(pa.res_name.as_str(), "ASP" | "GLU" | "LYS" | "ARG")
                    && matches!(pa.name.as_str(), "OD1" | "OD2" | "OE1" | "OE2" | "NZ" | "NH1" | "NH2")
                    && !is_water;
                if is_ionic {
                    "ionic"
                } else {
                    "hydrogen_bonds"
                }
            } else if t_halogen && pa.is_polar && d <= 3.7 {
                "halogen_bonds"
            } else if (t_elem == "C" || is_water) && (p_elem == "C" || p_elem == "S") && d <= 4.1 {
                "hydrophobic"
            } else {
                continue;
            };

            out.push(TypedInteraction {
                category: humanize_interaction_type(itype),
                interaction_type: itype.to_string(),
                residue_name: pa.res_name.clone(),
                residue_number: pa.res_seq,
                chain: pa.chain_id.clone(),
                protein_atom: pa.name.clone(),
                target_atom: ta.name.clone(),
                distance: d,
                protein_pos: Some(pa.pos),
                target_pos: Some([ta.pos[0] as f32, ta.pos[1] as f32, ta.pos[2] as f32]),
            });
        }

        // Water bridges with hydration sites
        for s in &result.sites {
            if Some(s.id) == exclude_site_id {
                continue;
            }
            let d = dist3(ta.pos, s.center);
            if d <= 3.5 {
                out.push(TypedInteraction {
                    interaction_type: "water_bridges".to_string(),
                    category: "Water Bridge".to_string(),
                    residue_name: s.label.clone(),
                    residue_number: s.id as i32,
                    chain: "W".to_string(),
                    protein_atom: "O".to_string(),
                    target_atom: ta.name.clone(),
                    distance: d,
                    protein_pos: Some([
                        s.center[0] as f32,
                        s.center[1] as f32,
                        s.center[2] as f32,
                    ]),
                    target_pos: Some([ta.pos[0] as f32, ta.pos[1] as f32, ta.pos[2] as f32]),
                });
            }
        }
    }
    out
}

fn humanize_interaction_type(raw: &str) -> String {
    match raw {
        "hydrogen_bonds" => "Hydrogen Bond".to_string(),
        "hydrophobic" => "Hydrophobic".to_string(),
        "ionic" | "salt_bridges" => "Ionic / Salt Bridge".to_string(),
        "pi_pi_stacking" => "Pi-Pi Stacking".to_string(),
        "cation_pi" | "pi_cation" => "Cation-Pi".to_string(),
        "alkyl_pi" => "Alkyl-Pi".to_string(),
        "amide_pi" => "Amide-Pi".to_string(),
        "donor_pi" => "Donor-Pi".to_string(),
        "halogen_bonds" => "Halogen Bond".to_string(),
        "water_bridges" => "Water Bridge".to_string(),
        "repulsion" => "Steric / Repulsion".to_string(),
        "covalent" => "Close Contact".to_string(),
        other => other.replace('_', " "),
    }
}

#[derive(Debug, Deserialize)]
struct VectorsRequest {
    ligand_index: Option<usize>,
    ligand: Option<LigandStructure>,
}

#[derive(Debug, Deserialize)]
struct RescoreRequest {
    ligands: Option<Vec<LigandStructure>>,
}

#[derive(Debug, Deserialize)]
struct SelectivityRequest {
    offtarget: AnalysisResult,
    match_radius_a: Option<f64>,
}

/// Auto Growth-Vector Suggester: exit vectors from ligand heavy atoms into undisplaced unhappy waters.
async fn api_design_vectors(
    State(state): State<AppState>,
    Json(req): Json<VectorsRequest>,
) -> Response {
    let guard = state.active_result.read().unwrap();
    let Some(ref res) = *guard else {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No active hydration analysis loaded"})),
        )
            .into_response();
    };
    let lig = if let Some(l) = req.ligand {
        l
    } else {
        let idx = req.ligand_index.unwrap_or(0);
        match res.sample_ligands.get(idx) {
            Some(l) => l.clone(),
            None => {
                return (
                    StatusCode::BAD_REQUEST,
                    Json(serde_json::json!({"error": "No ligand loaded to compute growth vectors from. Upload or select a ligand first."})),
                )
                    .into_response();
            }
        }
    };
    let vectors = rustwater_core::suggest_growth_vectors(&res.sites, &lig, res.summary.temperature_k);
    Json(serde_json::json!({
        "ligand_name": lig.name,
        "vectors": vectors,
    }))
    .into_response()
}

/// Batch rescore a list of LigandStructures (or the currently loaded sample ligands if omitted).
async fn api_design_rescore(
    State(state): State<AppState>,
    Json(req): Json<RescoreRequest>,
) -> Response {
    let guard = state.active_result.read().unwrap();
    let Some(ref res) = *guard else {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No active hydration analysis loaded"})),
        )
            .into_response();
    };
    let ligands = req.ligands.unwrap_or_else(|| res.sample_ligands.clone());
    let scores = rustwater_core::rescore_ligand_batch(&res.sites, &ligands);
    Json(serde_json::json!({ "poses": scores })).into_response()
}

/// Upload multi-molecule .sdf or multiple .pdb docked pose files (e.g., from PandaDock) and batch-rescore them!
async fn api_design_rescore_upload(
    State(state): State<AppState>,
    mut multipart: Multipart,
) -> Response {
    let mut all_ligands: Vec<LigandStructure> = Vec::new();
    while let Ok(Some(mut field)) = multipart.next_field().await {
        let fname = field.file_name().unwrap_or("poses.sdf").to_string();
        let mut buf: Vec<u8> = Vec::new();
        while let Ok(Some(chunk)) = field.chunk().await {
            buf.extend_from_slice(&chunk);
        }
        let content = String::from_utf8_lossy(&buf);
        if let Ok(parsed) = rustwater_core::load_ligand_batch_from_str(&content, &fname) {
            all_ligands.extend(parsed);
        }
    }

    if all_ligands.is_empty() {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No valid .sdf or .pdb ligand poses found in upload"})),
        )
            .into_response();
    }

    let guard = state.active_result.read().unwrap();
    let Some(ref res) = *guard else {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No active hydration analysis loaded"})),
        )
            .into_response();
    };

    let scores = rustwater_core::rescore_ligand_batch(&res.sites, &all_ligands);
    Json(serde_json::json!({ "poses": scores })).into_response()
}

/// Selectivity Diff Mode: compare active Target map against an uploaded Off-Target AnalysisResult JSON.
async fn api_design_selectivity(
    State(state): State<AppState>,
    Json(req): Json<SelectivityRequest>,
) -> Response {
    let guard = state.active_result.read().unwrap();
    let Some(ref target) = *guard else {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No active Target hydration map loaded"})),
        )
            .into_response();
    };
    let radius = req.match_radius_a.unwrap_or(2.2);
    let report = rustwater_core::compare_selectivity(target, &req.offtarget, radius);
    Json(report).into_response()
}

/// 1-click Selectivity Diff against a synthetic Wild-Type / Paralog off-target reference map.
async fn api_design_selectivity_demo(State(state): State<AppState>) -> Response {
    let guard = state.active_result.read().unwrap();
    let Some(ref target) = *guard else {
        return (
            StatusCode::BAD_REQUEST,
            Json(serde_json::json!({"error": "No active Target hydration map loaded"})),
        )
            .into_response();
    };
    let offtarget = rustwater_core::synthesize_offtarget_comparison(target);
    let report = rustwater_core::compare_selectivity(target, &offtarget, 2.2);
    Json(report).into_response()
}

#[inline]
fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

async fn api_export_file(
    State(state): State<AppState>,
    AxumPath(kind): AxumPath<String>,
) -> Response {
    let res = {
        let guard = state.active_result.read().unwrap();
        guard.clone()
    };
    let Some(result) = res else {
        return (StatusCode::NOT_FOUND, "No active analysis loaded").into_response();
    };

    let tmp_dir = std::env::temp_dir().join(format!("rustwater_exp_{}", uuid::Uuid::new_v4()));
    let _ = std::fs::create_dir_all(&tmp_dir);

    let (filename, mime, write_res): (&str, &str, Result<PathBuf>) = match kind.as_str() {
        "json" => {
            let p = tmp_dir.join("rustwater_result.json");
            let r = serde_json::to_string_pretty(&result)
                .map_err(anyhow::Error::from)
                .and_then(|s| std::fs::write(&p, s).map(|_| p).map_err(anyhow::Error::from));
            ("rustwater_result.json", "application/json", r)
        }
        "sites_pdb" => {
            let p = tmp_dir.join("hydration_sites.pdb");
            let r = export::scripts::write_sites_pdb(&p, &result.sites).map(|_| p);
            ("hydration_sites.pdb", "chemical/x-pdb", r)
        }
        "sites_csv" => {
            let p = tmp_dir.join("hydration_sites.csv");
            let r = export::scripts::write_sites_csv(&p, &result.sites).map(|_| p);
            ("hydration_sites.csv", "text/csv", r)
        }
        "pymol" => {
            let p = tmp_dir.join("visualize_pymol.pml");
            let r = export::scripts::write_pymol_script(&p, &result, Some("receptor.pdb")).map(|_| p);
            ("visualize_pymol.pml", "text/plain", r)
        }
        "chimerax" => {
            let p = tmp_dir.join("visualize_chimerax.cxc");
            let r = export::scripts::write_chimerax_script(&p, &result, Some("receptor.pdb")).map(|_| p);
            ("visualize_chimerax.cxc", "text/plain", r)
        }
        "pandadock" => {
            let p = tmp_dir.join("pandadock_hydration.json");
            let r = export::panda::write_pandadock_json(&p, &result).map(|_| p);
            ("pandadock_hydration.json", "application/json", r)
        }
        "pandamap" => {
            let p = tmp_dir.join("pandamap_sites.json");
            let r = export::panda::write_pandamap_json(&p, &result).map(|_| p);
            ("pandamap_sites.json", "application/json", r)
        }
        "dx_go" => {
            let p = tmp_dir.join("gist_gO.dx");
            let r = export::opendx::write_opendx(&p, &result.grid.meta, &result.grid.g_o, "g(O)").map(|_| p);
            ("gist_gO.dx", "text/plain", r)
        }
        "dx_dg" => {
            let p = tmp_dir.join("gist_dG.dx");
            let r = export::opendx::write_opendx(&p, &result.grid.meta, &result.grid.delta_g_dens, "DeltaG").map(|_| p);
            ("gist_dG.dx", "text/plain", r)
        }
        "dx_dh" => {
            let p = tmp_dir.join("gist_dH.dx");
            let r = export::opendx::write_opendx(&p, &result.grid.meta, &result.grid.delta_h_dens, "DeltaH").map(|_| p);
            ("gist_dH.dx", "text/plain", r)
        }
        _ => {
            let _ = std::fs::remove_dir_all(&tmp_dir);
            return (StatusCode::BAD_REQUEST, "Unknown export kind").into_response();
        }
    };

    let bytes = match write_res.and_then(|p| std::fs::read(p).map_err(anyhow::Error::from)) {
        Ok(b) => b,
        Err(e) => {
            let _ = std::fs::remove_dir_all(&tmp_dir);
            return (StatusCode::INTERNAL_SERVER_ERROR, e.to_string()).into_response();
        }
    };
    let _ = std::fs::remove_dir_all(&tmp_dir);

    (
        [
            (header::CONTENT_TYPE, mime.to_string()),
            (
                header::CONTENT_DISPOSITION,
                format!("attachment; filename=\"{filename}\""),
            ),
        ],
        bytes,
    )
        .into_response()
}

async fn static_handler(uri: Uri) -> impl IntoResponse {
    let path = uri.path().trim_start_matches('/');
    let path = if path.is_empty() { "index.html" } else { path };

    if let Some(content) = EmbeddedAssets::get(path) {
        let mime = mime_guess::from_path(path).first_or_octet_stream();
        return ([(header::CONTENT_TYPE, mime.as_ref())], content.data).into_response();
    }

    // SPA fallback to index.html
    if let Some(index) = EmbeddedAssets::get("index.html") {
        return ([(header::CONTENT_TYPE, "text/html; charset=utf-8")], index.data).into_response();
    }

    (StatusCode::NOT_FOUND, "Frontend assets not embedded").into_response()
}
