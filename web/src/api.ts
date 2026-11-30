import type {
  AnalysisResult,
  BatchPoseScore,
  DisplacementScore,
  GistConfig,
  GrowthVectorSuggestion,
  InteractionProfile,
  JobStatus,
  LigandAtom,
  LigandStructure,
  SelectivityDiffReport,
} from './types';
import {
  IS_STATIC_DEMO,
  staticActiveResult,
  staticFetchGrowthVectors,
  staticFetchInteractions,
  staticJobStatus,
  staticLoadResultJson,
  staticRescoreLoadedLigands,
  staticRescoreUploadedPoses,
  staticRunDemo,
  staticRunSelectivityDemo,
  staticScoreDisplacement,
  staticTriggerExportDownload,
  staticUploadLigandFile,
} from './staticDemo';

export { IS_STATIC_DEMO };

export async function fetchJobStatus(): Promise<JobStatus> {
  if (IS_STATIC_DEMO) return staticJobStatus();
  const res = await fetch('/api/status');
  if (!res.ok) {
    throw new Error('Status check failed');
  }
  return res.json();
}

export async function fetchActiveResult(): Promise<AnalysisResult> {
  if (IS_STATIC_DEMO) return staticActiveResult();
  const res = await fetch('/api/result');
  if (!res.ok) {
    throw new Error(`No active analysis loaded (${res.status})`);
  }
  return res.json();
}

export async function runDemo(nFrames = 100, seed = 42): Promise<AnalysisResult> {
  if (IS_STATIC_DEMO) return staticRunDemo();
  const res = await fetch('/api/demo', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ n_frames: nFrames, seed }),
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Demo failed');
  }
  return res.json();
}

export async function analyzeLocalPaths(payload: {
  topology_path: string;
  trajectory_path: string;
  params_path?: string;
  config?: Partial<GistConfig>;
}): Promise<AnalysisResult> {
  if (IS_STATIC_DEMO) {
    throw new Error(
      'Local MD trajectory streaming runs on your machine via the RustWater binary. Run `rustwater serve` locally, or use the "Load Result JSON" tab to visualize an exported rustwater_result.json right here!'
    );
  }
  const res = await fetch('/api/analyze/local', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(payload),
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Local analysis failed');
  }
  return res.json();
}

export async function analyzeUpload(
  topologyFile: File,
  trajectoryFile: File,
  paramsFile: File | null,
  config: Partial<GistConfig>
): Promise<AnalysisResult> {
  if (IS_STATIC_DEMO) {
    throw new Error(
      'Full MD trajectory GIST analysis requires the local RustWater server (`rustwater serve`). On GitHub Pages you can explore the KRAS G12D demo, upload docked .pdb/.sdf ligands for rescoring, or load any exported rustwater_result.json.'
    );
  }
  const form = new FormData();
  form.append('topology', topologyFile);
  form.append('trajectory', trajectoryFile);
  if (paramsFile) {
    form.append('params', paramsFile);
  }
  form.append('config', JSON.stringify(config));

  const res = await fetch('/api/analyze/upload', {
    method: 'POST',
    body: form,
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Upload analysis failed');
  }
  return res.json();
}

export async function loadResultJson(result: AnalysisResult): Promise<AnalysisResult> {
  if (IS_STATIC_DEMO) return staticLoadResultJson(result);
  const res = await fetch('/api/load', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(result),
  });
  if (!res.ok) {
    throw new Error('Failed to load result JSON');
  }
  return res.json();
}

export async function scoreDisplacement(
  ligandName: string,
  atoms: LigandAtom[],
  description?: string
): Promise<DisplacementScore> {
  if (IS_STATIC_DEMO) return staticScoreDisplacement(ligandName, atoms);
  const res = await fetch('/api/score', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({
      ligand_name: ligandName,
      description,
      atoms,
    }),
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Scoring failed');
  }
  return res.json();
}

export async function fetchInteractions(payload: {
  target: 'water' | 'ligand';
  site_id?: number;
  ligand_index?: number;
  ligand?: LigandStructure;
}): Promise<InteractionProfile> {
  if (IS_STATIC_DEMO) return staticFetchInteractions(payload);
  const res = await fetch('/api/interactions', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(payload),
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Interaction analysis failed');
  }
  return res.json();
}

export async function uploadLigandFile(file: File): Promise<{
  ligand: LigandStructure;
  index: number;
  sample_ligands: LigandStructure[];
}> {
  if (IS_STATIC_DEMO) return staticUploadLigandFile(file);
  const form = new FormData();
  form.append('ligand', file);
  const res = await fetch('/api/ligand/upload', {
    method: 'POST',
    body: form,
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Ligand upload failed');
  }
  return res.json();
}

export async function fetchGrowthVectors(
  ligandIndex: number
): Promise<{ ligand_name: string; vectors: GrowthVectorSuggestion[] }> {
  if (IS_STATIC_DEMO) return staticFetchGrowthVectors(ligandIndex);
  const res = await fetch('/api/design/vectors', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ ligand_index: ligandIndex }),
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Growth vector analysis failed');
  }
  return res.json();
}

export async function rescoreLoadedLigands(
  ligands?: LigandStructure[]
): Promise<{ poses: BatchPoseScore[] }> {
  if (IS_STATIC_DEMO) return staticRescoreLoadedLigands(ligands);
  const res = await fetch('/api/design/rescore', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ ligands }),
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Batch rescore failed');
  }
  return res.json();
}

export async function rescoreUploadedPoses(files: FileList): Promise<{ poses: BatchPoseScore[] }> {
  if (IS_STATIC_DEMO) return staticRescoreUploadedPoses(files);
  const form = new FormData();
  for (let i = 0; i < files.length; i++) {
    form.append('poses', files[i]);
  }
  const res = await fetch('/api/design/rescore/upload', {
    method: 'POST',
    body: form,
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Pose batch upload failed');
  }
  return res.json();
}

export async function runSelectivityDemo(): Promise<SelectivityDiffReport> {
  if (IS_STATIC_DEMO) return staticRunSelectivityDemo();
  const res = await fetch('/api/design/selectivity/demo', { method: 'POST' });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Selectivity diff failed');
  }
  return res.json();
}

export async function runSelectivityCompare(
  offtarget: AnalysisResult,
  matchRadiusA = 2.2
): Promise<SelectivityDiffReport> {
  if (IS_STATIC_DEMO) return staticRunSelectivityDemo();
  const res = await fetch('/api/design/selectivity', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ offtarget, match_radius_a: matchRadiusA }),
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({ error: res.statusText }));
    throw new Error(err.error || 'Selectivity comparison failed');
  }
  return res.json();
}

export function triggerExportDownload(kind: string) {
  if (IS_STATIC_DEMO) {
    void staticTriggerExportDownload(kind);
    return;
  }
  const a = document.createElement('a');
  a.href = `/api/export/${encodeURIComponent(kind)}`;
  a.download = '';
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
}
