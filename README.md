# RustWater

**High-Performance Binding-Site Hydration Thermodynamics Engine (Open-Source WaterMap / GIST)**

> **Live Website & Interactive 3D Demo:** [pritampanda15.github.io/RustWater](https://pritampanda15.github.io/RustWater/) ([Launch 3D Workbench](https://pritampanda15.github.io/RustWater/app/))  
> **License:** Academic and Non-Commercial Use Only — see [LICENSE](LICENSE).

RustWater streams raw `.dcd` (CHARMM/NAMD/OpenMM) and `.xtc` (GROMACS XDR compressed) molecular dynamics trajectories directly in parallel Rust, performing **automatic on-the-fly Horn/Kabsch binding-site alignment**, computing 3D voxelized **Inhomogeneous Fluid Solvation Theory (GIST / IFST)** energies and $k$-NN translational & orientational entropies in $\mathbb{R}^3 \times SO(3)/C_2$ with 4-block convergence error bars, clustering **Happy (keep/bridge)** vs. **Unhappy (displace!)** hydration sites, and serving an embedded **interactive 3D WebGL workbench** from a single binary.

Built to pair naturally with **[PandaDock](https://github.com/pritampanda15/PandaDock)** and **[PandaMap](https://github.com/pritampanda15/PandaMap)**.

---

## Key Features

- **Native Streaming MD I/O & Force-Field Parsers**:
  - Pure-Rust streaming `.dcd` and GROMACS `.xtc` (XDR 3dfcoord) readers with O(1) stride frame-skipping and ROI AABB pre-filtering (verified on 686,591-atom / 1.6 GB membrane-protein trajectories at ~71 frames/s).
  - Topology & charge parsers: `.pdb`, `.gro`, AMBER `.prmtop`, CHARMM/NAMD `.psf`, and GROMACS `.top`/`.itp` (recursive `#include` support).
  - Water models: **TIP3P**, **TIP3 (CHARMM/NAMD)**, **TIP4P-Ew**, **TIP4P/2005**, **OPC**, **SPC/E**, and **SPC** (with 4-point M-site reconstruction).
- **Automatic On-the-Fly Binding-Site Alignment**:
  - Pure-Rust Horn/Kabsch rigid-body superposition + PBC unwrapping on binding-site `CA` atoms (enabled by default; `--no-align` to opt out), so raw unaligned `.xtc`/`.dcd` trajectories work immediately without `gmx trjconv`.
- **Full GIST / IFST Physics Engine** (`rayon` parallel):
  - Solute–water ($E_{\text{sw}}$) and half-counted water–water ($\Delta E_{\text{ww}} = E_{\text{ww}} - E_{\text{bulk}}$) shifted-Coulomb + Lorentz–Berthelot LJ12-6 enthalpy decomposition, with optional `--exclude-res` filtering.
  - Exact Kozachenko–Leonenko $k$-NN translational entropy in $\mathbb{R}^3$, $C_{2v}$-symmetric orientational entropy on $SO(3)/C_2$, and coupled 6D $\mathbb{R}^3 \times SO(3)/C_2$ entropy.
  - WaterMap-style **Hydration Site Analysis (HSA)** clustering with 4-block convergence error bars ($\Delta G \pm \sigma$, $\Delta H \pm \sigma$), H-bond network counts, burial/enclosure metrics, and medicinal-chemistry recommendations.
- **Interactive 3D WebGL Workbench (Single Embedded Binary)**:
  - **Protein Cartoon** ($\alpha$-helices, $\beta$-strands with arrowheads, coils) / Tube / Pocket Sticks + blinking red-glowing unhappy waters & emerald happy waters.
  - Real-time client-side **Marching Tetrahedra volumetric GIST isosurfaces** (`g(O)`, `ΔG`, `ΔH`, `-TΔS`).
  - **Auto-Ligand Showcase** (auto-detects bound ligands + `.pdb`/`.sdf` upload), **3D Substituent Probe** with R-group presets (`-CH₃`, `-CF₃`, `Ph`, `Naph`) & snap-to-water, and in-app **Hydration Thermodynamics Guide**.
  - **PandaMap Interaction Viewpoints** (`pip install -U pandamap>=4.6.0` with native Rust fallback): clicking any hydration water or ligand zooms into its microenvironment and opens a live 2D radial interaction diagram synchronized with 3D typed contact beams.
  - **Design Studio**:
    1. **Auto Growth-Vector Suggester**: 3D golden growth arrows from ligand exit atoms into unhappy waters with hydrophobic vs. polar R-group suggestions and happy-water path warnings.
    2. **Batch Pose / R-Group Rescorer**: upload multi-molecule `.sdf` or `.pdb` docking libraries to rank poses by $\Delta\Delta G_{\text{disp}}$, unhappy displacement, happy bridges, and broken happy waters.
    3. **Selectivity Diff Mode**: compare Target vs. Off-Target hydration maps ($\Delta\Delta G_{\text{sel}}$) with 3D magenta selectivity halos.
- **Ecosystem Exports**:
  - OpenDX `.dx` volumetric maps (`gist_gO.dx`, `gist_dG.dx`, `gist_dH.dx`, `gist_Esw.dx`, `gist_negTdS.dx`)
  - Verified **UCSF ChimeraX** (`.cxc`) & **PyMOL** (`.pml`) visualization scripts
  - **PandaDock** (`pandadock_hydration.json`) & **PandaMap** (`pandamap_sites.json`) bundles, plus `hydration_sites.pdb` and `hydration_sites.csv`.

---

## Quick Start

### Build from Source

The prebuilt web UI bundle is included in `web/dist`, so you only need Rust (`cargo`):

```bash
git clone https://github.com/pritampanda15/RustWater.git
cd RustWater
cargo build --release
```

*(If modifying the frontend in `web/`, rebuild it first with `cd web && npm install && npm run build`.)*

### Launch the Interactive 3D Web Workbench

```bash
./target/release/rustwater serve --open
```

Opens at `http://127.0.0.1:7878` preloaded with the **KRAS G12D Switch-II Pocket** benchmark (`Core-01` vs. `MRTX-Lead`), or pass `--load rustwater_result.json`.

### CLI Usage

```bash
# Run the built-in KRAS G12D Switch-II pocket benchmark
./target/release/rustwater demo --out-dir ./kras_demo --frames 100

# Analyze any raw MD trajectory (.dcd or .xtc — auto-aligns binding pocket on the fly)
./target/release/rustwater analyze \
  --topology step5_input.gro \
  --traj step7_1.xtc \
  --params topol.top \
  --water-model tip3 \
  --box-size 16,16,16 \
  --spacing 0.5 \
  --out-dir ./gist_results

# Suggest medicinal-chemistry substituent growth vectors from a bound ligand
./target/release/rustwater vectors ./kras_demo/rustwater_result.json --ligand ./kras_demo/kras_core01_hit.pdb

# Batch-rescore a multi-pose PandaDock/Vina .sdf or .pdb library
./target/release/rustwater rescore ./kras_demo/rustwater_result.json --poses docked_poses.sdf

# Compare Target vs. Off-Target hydration maps (Selectivity Diff Mode)
./target/release/rustwater diff target_g12d.json offtarget_wt.json

# Score a single docked ligand pose
./target/release/rustwater score ./kras_demo/rustwater_result.json --ligand ./kras_demo/kras_mrtx_lead.pdb

# Benchmark multi-threaded Rayon throughput
./target/release/rustwater bench --frames 200
```

---

## Optional: PandaMap Integration

Install [PandaMap](https://github.com/pritampanda15/PandaMap) to enable full PLIP/PandaMap typed interaction diagrams when clicking any hydration water or ligand in the 3D workbench:

```bash
pip install -U pandamap>=4.6.0
```

---

## License

RustWater is licensed under the **RustWater Academic and Non-Commercial Use License** ([LICENSE](LICENSE)). Free for academic, educational, and non-commercial scientific research. Commercial use requires a separate commercial license agreement.
