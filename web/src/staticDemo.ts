import type {
  AnalysisResult,
  BatchPoseScore,
  DisplacementScore,
  DisplacedSiteHit,
  GrowthVectorSuggestion,
  HydrationSite,
  InteractionProfile,
  JobStatus,
  LigandAtom,
  LigandStructure,
  SelectivityDiffReport,
  TypedInteraction,
} from './types';

export const IS_STATIC_DEMO = import.meta.env.VITE_STATIC_DEMO === 'true';

interface DemoBundle {
  result: AnalysisResult;
  vectors: Record<string, { ligand_name: string; vectors: GrowthVectorSuggestion[] }>;
  rescore: { poses: BatchPoseScore[] };
  selectivity: SelectivityDiffReport;
  interactions: Record<string, InteractionProfile>;
  exports: Record<string, string>;
}

let bundlePromise: Promise<DemoBundle> | null = null;
let activeResultOverride: AnalysisResult | null = null;

async function getBundle(): Promise<DemoBundle> {
  if (!bundlePromise) {
    const url = `${import.meta.env.BASE_URL}demo-bundle.json`;
    bundlePromise = fetch(url).then((r) => {
      if (!r.ok) {
        throw new Error(`Failed to load static demo bundle (${r.status})`);
      }
      return r.json();
    });
  }
  return bundlePromise;
}

function getActiveSync(bundle: DemoBundle): AnalysisResult {
  return activeResultOverride ?? bundle.result;
}

export async function staticJobStatus(): Promise<JobStatus> {
  return {
    running: false,
    frames_done: 120,
    frames_total: 120,
    stage: 'Live Browser Demo (KRAS G12D)',
    error: null,
  };
}

export async function staticActiveResult(): Promise<AnalysisResult> {
  const bundle = await getBundle();
  return getActiveSync(bundle);
}

export async function staticRunDemo(): Promise<AnalysisResult> {
  const bundle = await getBundle();
  activeResultOverride = null;
  return bundle.result;
}

export async function staticLoadResultJson(result: AnalysisResult): Promise<AnalysisResult> {
  activeResultOverride = result;
  return result;
}

export async function staticScoreDisplacement(
  ligandName: string,
  atoms: LigandAtom[]
): Promise<DisplacementScore> {
  const bundle = await getBundle();
  const res = getActiveSync(bundle);
  return computeDisplacementLocal(res.sites, ligandName, atoms);
}

function computeDisplacementLocal(
  sites: HydrationSite[],
  ligandName: string,
  atoms: LigandAtom[]
): DisplacementScore {
  let ddg = 0;
  let ddh = 0;
  let negTdds = 0;
  const displaced: DisplacedSiteHit[] = [];

  for (const site of sites) {
    let bestOverlap = 0;
    let minDist = Infinity;
    let closestAtom = '';
    const rSite = Math.max(site.radius || 1.0, 1.0);

    for (const a of atoms) {
      const dx = a.pos[0] - site.center[0];
      const dy = a.pos[1] - site.center[1];
      const dz = a.pos[2] - site.center[2];
      const d = Math.hypot(dx, dy, dz);
      const rSum = (a.radius || 1.7) + rSite;
      if (d < minDist) {
        minDist = d;
        closestAtom = a.name;
      }
      if (d < rSum) {
        const core = rSum * 0.55;
        const frac = d <= core ? 1.0 : Math.max(0, (rSum - d) / (rSum - core));
        if (frac > bestOverlap) bestOverlap = frac;
      }
    }

    if (bestOverlap > 0.05) {
      const contribG = -site.delta_g * bestOverlap;
      const contribH = -site.delta_h * bestOverlap;
      const contribS = -site.neg_tds_total * bestOverlap;
      ddg += contribG;
      ddh += contribH;
      negTdds += contribS;
      displaced.push({
        site_id: site.id,
        label: site.label,
        classification: site.classification,
        overlap_fraction: Number(bestOverlap.toFixed(3)),
        site_delta_g: site.delta_g,
        ddg_contribution: Number(contribG.toFixed(3)),
        closest_ligand_atom: closestAtom,
        min_distance: Number(minDist.toFixed(3)),
      });
    }
  }

  displaced.sort((a, b) => a.ddg_contribution - b.ddg_contribution);
  return {
    ligand_name: ligandName,
    ddg_displacement: Number(ddg.toFixed(3)),
    ddh_component: Number(ddh.toFixed(3)),
    neg_tdds_component: Number(negTdds.toFixed(3)),
    displaced_sites: displaced,
  };
}

export async function staticFetchInteractions(payload: {
  target: 'water' | 'ligand';
  site_id?: number;
  ligand_index?: number;
  ligand?: LigandStructure;
}): Promise<InteractionProfile> {
  const bundle = await getBundle();
  if (!activeResultOverride) {
    if (payload.target === 'water' && payload.site_id !== undefined) {
      const hit = bundle.interactions[`water:${payload.site_id}`];
      if (hit) return hit;
    }
    if (payload.target === 'ligand' && payload.ligand_index !== undefined) {
      const hit = bundle.interactions[`ligand:${payload.ligand_index}`];
      if (hit) return hit;
    }
  }

  // Fallback geometric interaction profiler for custom uploaded results/ligands
  const res = getActiveSync(bundle);
  let targetLabel = 'Target';
  let targetCenter: [number, number, number] = [0, 0, 0];
  let queryPts: { name: string; pos: [number, number, number]; polar: boolean }[] = [];

  if (payload.target === 'water') {
    const site = res.sites.find((s) => s.id === payload.site_id) ?? res.sites[0];
    targetLabel = site ? `${site.label} (ΔG ${site.delta_g.toFixed(1)} kcal/mol)` : 'Water';
    targetCenter = site ? site.center : [0, 0, 0];
    queryPts = [{ name: 'OW', pos: targetCenter, polar: true }];
  } else {
    const lig =
      payload.ligand ??
      res.sample_ligands[payload.ligand_index ?? 0] ?? {
        name: 'Ligand',
        description: '',
        atoms: [],
      };
    targetLabel = lig.name;
    if (lig.atoms.length > 0) {
      const cx = lig.atoms.reduce((s, a) => s + a.pos[0], 0) / lig.atoms.length;
      const cy = lig.atoms.reduce((s, a) => s + a.pos[1], 0) / lig.atoms.length;
      const cz = lig.atoms.reduce((s, a) => s + a.pos[2], 0) / lig.atoms.length;
      targetCenter = [cx, cy, cz];
    }
    queryPts = lig.atoms.map((a) => ({
      name: a.name,
      pos: a.pos,
      polar: ['N', 'O', 'F', 'S'].includes(a.element.toUpperCase()),
    }));
  }

  const interactions: TypedInteraction[] = [];
  const byType: Record<string, number> = {};
  for (const pt of queryPts) {
    for (const sa of res.solute_atoms) {
      const d = Math.hypot(
        pt.pos[0] - sa.pos[0],
        pt.pos[1] - sa.pos[1],
        pt.pos[2] - sa.pos[2]
      );
      if (d <= 4.0) {
        const itype = pt.polar && sa.is_polar && d <= 3.5 ? 'hydrogen_bonds' : 'hydrophobic';
        byType[itype] = (byType[itype] ?? 0) + 1;
        interactions.push({
          interaction_type: itype,
          category: itype === 'hydrogen_bonds' ? 'Polar' : 'Non-polar',
          residue_name: sa.res_name,
          residue_number: sa.res_seq,
          chain: sa.chain_id,
          protein_atom: sa.name,
          target_atom: pt.name,
          distance: Number(d.toFixed(2)),
          protein_pos: sa.pos,
          target_pos: pt.pos,
        });
      }
    }
  }
  interactions.sort((a, b) => a.distance - b.distance);
  return {
    engine: 'RustWater Browser Profiler',
    target_kind: payload.target,
    target_label: targetLabel,
    target_center: targetCenter,
    n_interactions: interactions.slice(0, 24).length,
    by_type: byType,
    interactions: interactions.slice(0, 24),
  };
}

export async function staticFetchGrowthVectors(
  ligandIndex: number
): Promise<{ ligand_name: string; vectors: GrowthVectorSuggestion[] }> {
  const bundle = await getBundle();
  if (!activeResultOverride && bundle.vectors[String(ligandIndex)]) {
    return bundle.vectors[String(ligandIndex)];
  }
  const res = getActiveSync(bundle);
  const lig = res.sample_ligands[ligandIndex] ?? res.sample_ligands[0];
  if (!lig) return { ligand_name: 'None', vectors: [] };
  const vectors: GrowthVectorSuggestion[] = [];
  const unhappy = res.sites.filter((s) => s.delta_g >= 1.0);
  for (const s of unhappy) {
    let bestAtom = lig.atoms[0];
    let bestD = Infinity;
    for (const a of lig.atoms) {
      const d = Math.hypot(
        a.pos[0] - s.center[0],
        a.pos[1] - s.center[1],
        a.pos[2] - s.center[2]
      );
      if (d < bestD) {
        bestD = d;
        bestAtom = a;
      }
    }
    if (bestAtom && bestD >= 1.6 && bestD <= 6.5) {
      const predDdg = -s.delta_g * Math.min(1, s.occupancy + 0.15);
      const fold = Math.min(9999, Math.exp(-predDdg / 0.592));
      vectors.push({
        rank: 0,
        site_id: s.id,
        site_label: s.label,
        site_center: s.center,
        site_delta_g: s.delta_g,
        site_occupancy: s.occupancy,
        ligand_atom: bestAtom.name,
        ligand_element: bestAtom.element,
        exit_pos: bestAtom.pos,
        distance_a: Number(bestD.toFixed(2)),
        predicted_ddg_kcal: Number(predDdg.toFixed(2)),
        estimated_fold_gain: Number(fold.toFixed(1)),
        strategy: s.delta_h > 0 ? 'Hydrophobic / lipophilic displacement' : 'Rigid polar / H-bond replacement',
        suggested_groups: bestD < 2.8 ? '-Me, -F, -Cl, -CF3' : '-Et, -iPr, -cPr, -Ph, -OCHF2',
        happy_water_warning: null,
        nearby_residue: s.nearby_residues[0]
          ? `${s.nearby_residues[0].res_name}${s.nearby_residues[0].res_seq}`
          : 'Pocket',
      });
    }
  }
  vectors.sort((a, b) => a.predicted_ddg_kcal - b.predicted_ddg_kcal);
  vectors.forEach((v, i) => (v.rank = i + 1));
  return { ligand_name: lig.name, vectors };
}

function scoreBatchLocal(sites: HydrationSite[], ligands: LigandStructure[]): BatchPoseScore[] {
  const poses: BatchPoseScore[] = ligands.map((lig) => {
    const sc = computeDisplacementLocal(sites, lig.name, lig.atoms);
    const unhappy = sc.displaced_sites.filter((d) => d.classification === 'unhappy').length;
    const marginal = sc.displaced_sites.filter((d) => d.classification === 'marginal').length;
    const happyBroken = sc.displaced_sites.filter((d) => d.classification === 'happy').length;
    let verdict = 'Neutral hydration impact';
    if (sc.ddg_displacement <= -2.5 && happyBroken === 0) {
      verdict = 'Strong potency gain (clean unhappy displacement)';
    } else if (sc.ddg_displacement <= -1.0) {
      verdict = 'Favorable water displacement';
    } else if (happyBroken > 0) {
      verdict = 'Caution: breaks conserved happy water(s)';
    }
    return {
      rank: 0,
      name: lig.name,
      n_atoms: lig.atoms.length,
      ddg_displacement: sc.ddg_displacement,
      ddh_component: sc.ddh_component,
      neg_tdds_component: sc.neg_tdds_component,
      unhappy_displaced: unhappy,
      marginal_displaced: marginal,
      happy_broken: happyBroken,
      happy_bridged: 0,
      verdict,
      ligand: lig,
    };
  });
  poses.sort((a, b) => a.ddg_displacement - b.ddg_displacement);
  poses.forEach((p, i) => (p.rank = i + 1));
  return poses;
}

export async function staticRescoreLoadedLigands(
  ligands?: LigandStructure[]
): Promise<{ poses: BatchPoseScore[] }> {
  const bundle = await getBundle();
  if (!activeResultOverride && !ligands) {
    return bundle.rescore;
  }
  const res = getActiveSync(bundle);
  return { poses: scoreBatchLocal(res.sites, ligands ?? res.sample_ligands) };
}

function vdwRadius(el: string): number {
  const m: Record<string, number> = {
    H: 1.2,
    C: 1.7,
    N: 1.55,
    O: 1.52,
    F: 1.47,
    P: 1.8,
    S: 1.8,
    CL: 1.75,
    BR: 1.85,
    I: 1.98,
  };
  return m[el.toUpperCase()] ?? 1.7;
}

function parseLigandText(filename: string, text: string): LigandStructure[] {
  const lower = filename.toLowerCase();
  const base = filename.replace(/\.(sdf|mol|pdb)$/i, '');
  if (lower.endsWith('.sdf') || lower.endsWith('.mol')) {
    const blocks = text.split('$$$$').map((b) => b.trim()).filter(Boolean);
    return blocks
      .map((blk, idx) => {
        const lines = blk.split(/\r?\n/);
        const name = (lines[0] || `${base}_${idx + 1}`).trim() || `${base}_${idx + 1}`;
        const countsLine = lines[3] || '';
        const nAtoms = parseInt(countsLine.slice(0, 3).trim(), 10) || 0;
        const atoms: LigandAtom[] = [];
        for (let i = 0; i < nAtoms && 4 + i < lines.length; i++) {
          const ln = lines[4 + i];
          const x = parseFloat(ln.slice(0, 10));
          const y = parseFloat(ln.slice(10, 20));
          const z = parseFloat(ln.slice(20, 30));
          const el = ln.slice(31, 34).trim() || 'C';
          if (Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z) && el.toUpperCase() !== 'H') {
            atoms.push({ name: `${el}${i + 1}`, element: el, pos: [x, y, z], radius: vdwRadius(el) });
          }
        }
        return { name, description: `Uploaded SDF (${atoms.length} heavy atoms)`, atoms };
      })
      .filter((l) => l.atoms.length > 0);
  }
  // PDB fallback
  const atoms: LigandAtom[] = [];
  for (const ln of text.split(/\r?\n/)) {
    if (ln.startsWith('ATOM  ') || ln.startsWith('HETATM')) {
      const name = ln.slice(12, 16).trim();
      const x = parseFloat(ln.slice(30, 38));
      const y = parseFloat(ln.slice(38, 46));
      const z = parseFloat(ln.slice(46, 54));
      const el = (ln.slice(76, 78).trim() || name.replace(/[^A-Za-z]/g, '').slice(0, 1) || 'C').toUpperCase();
      if (Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z) && el !== 'H') {
        atoms.push({ name: name || `${el}${atoms.length + 1}`, element: el, pos: [x, y, z], radius: vdwRadius(el) });
      }
    }
  }
  return atoms.length > 0 ? [{ name: base, description: `Uploaded PDB (${atoms.length} heavy atoms)`, atoms }] : [];
}

export async function staticUploadLigandFile(file: File): Promise<{
  ligand: LigandStructure;
  index: number;
  sample_ligands: LigandStructure[];
}> {
  const bundle = await getBundle();
  const res = getActiveSync(bundle);
  const text = await file.text();
  const parsed = parseLigandText(file.name, text);
  if (parsed.length === 0) {
    throw new Error('Could not parse heavy atoms from ligand file (.pdb or .sdf)');
  }
  const ligand = parsed[0];
  res.sample_ligands = [...res.sample_ligands, ligand];
  return {
    ligand,
    index: res.sample_ligands.length - 1,
    sample_ligands: res.sample_ligands,
  };
}

export async function staticRescoreUploadedPoses(files: FileList): Promise<{ poses: BatchPoseScore[] }> {
  const bundle = await getBundle();
  const res = getActiveSync(bundle);
  const allLigands: LigandStructure[] = [];
  for (let i = 0; i < files.length; i++) {
    const f = files[i];
    const parsed = parseLigandText(f.name, await f.text());
    allLigands.push(...parsed);
  }
  if (allLigands.length === 0) {
    throw new Error('No valid ligand poses found in uploaded file(s).');
  }
  return { poses: scoreBatchLocal(res.sites, allLigands) };
}

export async function staticRunSelectivityDemo(): Promise<SelectivityDiffReport> {
  const bundle = await getBundle();
  return bundle.selectivity;
}

export async function staticTriggerExportDownload(kind: string): Promise<void> {
  const bundle = await getBundle();
  const res = getActiveSync(bundle);
  const filenames: Record<string, string> = {
    pymol: 'visualize_pymol.pml',
    chimerax: 'visualize_chimerax.cxc',
    sites_pdb: 'hydration_sites.pdb',
    sites_csv: 'hydration_sites.csv',
    pandadock: 'pandadock_hydration.json',
    pandamap: 'pandamap_hydration.json',
    json: 'rustwater_result.json',
  };

  let content: string | null = null;
  if (kind === 'json') {
    content = JSON.stringify(res, null, 2);
  } else if (bundle.exports[kind]) {
    content = bundle.exports[kind];
  } else {
    alert(
      `OpenDX volumetric grids (${kind}) are generated on demand by the local RustWater server.\nRun: rustwater serve`
    );
    return;
  }

  const blob = new Blob([content], { type: 'text/plain;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filenames[kind] ?? `rustwater_${kind}.txt`;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}
