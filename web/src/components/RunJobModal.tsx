import React, { useEffect, useState } from 'react';
import { FileJson, HardDrive, Loader2, Play, Upload, X } from 'lucide-react';
import type { AnalysisResult, GistConfig, JobStatus } from '../types';
import { analyzeLocalPaths, analyzeUpload, fetchJobStatus, loadResultJson, runDemo } from '../api';

interface RunJobModalProps {
  open: boolean;
  onClose: () => void;
  onCompleted: (res: AnalysisResult) => void;
}

type Mode = 'upload' | 'local' | 'demo' | 'json';

export const RunJobModal: React.FC<RunJobModalProps> = ({ open, onClose, onCompleted }) => {
  const [mode, setMode] = useState<Mode>('upload');
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);

  // Upload state
  const [topoFile, setTopoFile] = useState<File | null>(null);
  const [trajFile, setTrajFile] = useState<File | null>(null);
  const [paramsFile, setParamsFile] = useState<File | null>(null);

  // Local server path state
  const [topoPath, setTopoPath] = useState('');
  const [trajPath, setTrajPath] = useState('');
  const [paramsPath, setParamsPath] = useState('');

  // GIST physics parameters
  const [waterModel, setWaterModel] = useState<GistConfig['water_model']>('tip3p');
  const [spacing, setSpacing] = useState(0.5);
  const [boxSize, setBoxSize] = useState(16);
  const [temperature, setTemperature] = useState(300);
  const [centerText, setCenterText] = useState('');
  const [knnK, setKnnK] = useState(1);
  const [maxFramesText, setMaxFramesText] = useState('');
  const [stride, setStride] = useState(1);
  const [autoAlign, setAutoAlign] = useState(true);
  const [excludeResText, setExcludeResText] = useState('');
  const [jobStatus, setJobStatus] = useState<JobStatus | null>(null);

  // Poll live backend frame progress while a GIST job is running
  useEffect(() => {
    if (!busy) {
      setJobStatus(null);
      return;
    }
    let cancelled = false;
    const id = setInterval(async () => {
      try {
        const st = await fetchJobStatus();
        if (!cancelled) setJobStatus(st);
      } catch {
        // ignore transient poll errors
      }
    }, 250);
    return () => {
      cancelled = true;
      clearInterval(id);
    };
  }, [busy]);

  // Demo params
  const [demoFrames, setDemoFrames] = useState(120);
  const [demoSeed, setDemoSeed] = useState(42);

  // JSON upload
  const [jsonFile, setJsonFile] = useState<File | null>(null);

  if (!open) return null;

  const parseCenter = (): [number, number, number] | null => {
    const trimmed = centerText.trim();
    if (!trimmed) return null;
    const parts = trimmed.split(',').map((s) => parseFloat(s.trim()));
    if (parts.length === 3 && parts.every((n) => Number.isFinite(n))) {
      return [parts[0], parts[1], parts[2]];
    }
    return null;
  };

  const buildConfig = (): Partial<GistConfig> => {
    const mf = parseInt(maxFramesText.trim(), 10);
    const exclude_residues = excludeResText
      .split(',')
      .map((s) => s.trim().toUpperCase())
      .filter(Boolean);
    return {
      center: parseCenter(),
      box_size: [boxSize, boxSize, boxSize],
      grid_spacing: spacing,
      temperature_k: temperature,
      water_model: waterModel,
      knn_k: knnK,
      stride: Math.max(1, stride),
      max_frames: Number.isFinite(mf) && mf > 0 ? mf : null,
      auto_align: autoAlign,
      exclude_residues,
    };
  };

  const handleSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    setError(null);
    setBusy(true);
    try {
      let res: AnalysisResult;
      if (mode === 'upload') {
        if (!topoFile || !trajFile) {
          throw new Error('Select both a topology (.pdb/.gro/.prmtop/.psf) and trajectory (.dcd/.xtc) file.');
        }
        res = await analyzeUpload(topoFile, trajFile, paramsFile, buildConfig());
      } else if (mode === 'local') {
        if (!topoPath.trim() || !trajPath.trim()) {
          throw new Error('Enter local paths for both topology and trajectory files.');
        }
        res = await analyzeLocalPaths({
          topology_path: topoPath.trim(),
          trajectory_path: trajPath.trim(),
          params_path: paramsPath.trim() || undefined,
          config: buildConfig(),
        });
      } else if (mode === 'demo') {
        res = await runDemo(demoFrames, demoSeed);
      } else {
        if (!jsonFile) throw new Error('Select a rustwater_result.json file.');
        const txt = await jsonFile.text();
        const parsed = JSON.parse(txt) as AnalysisResult;
        res = await loadResultJson(parsed);
      }
      onCompleted(res);
      onClose();
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  };

  return (
    <div className="fixed inset-0 z-50 flex items-center justify-center bg-slate-950/80 p-4 backdrop-blur-sm">
      <div className="w-full max-w-xl rounded-2xl border border-slate-700/80 bg-[#0d1425] shadow-2xl">
        <div className="flex items-center justify-between border-b border-slate-800 px-5 py-3.5">
          <div>
            <h2 className="text-sm font-bold text-white">Run GIST Hydration Analysis</h2>
            <p className="text-[11px] text-slate-400">
              Stream raw .dcd / .xtc trajectories directly — automatic Kabsch pocket alignment &amp; PBC unwrapping built in
            </p>
          </div>
          <button
            onClick={onClose}
            className="rounded-lg p-1 text-slate-400 hover:bg-slate-800 hover:text-white"
          >
            <X className="h-4 w-4" />
          </button>
        </div>

        {/* Mode Tabs */}
        <div className="grid grid-cols-4 gap-1 border-b border-slate-800 bg-slate-950/50 p-2">
          <TabBtn active={mode === 'upload'} onClick={() => setMode('upload')} icon={<Upload className="h-3.5 w-3.5" />} label="Upload MD" />
          <TabBtn active={mode === 'local'} onClick={() => setMode('local')} icon={<HardDrive className="h-3.5 w-3.5" />} label="Local Paths" />
          <TabBtn active={mode === 'demo'} onClick={() => setMode('demo')} icon={<Play className="h-3.5 w-3.5" />} label="KRAS G12D" />
          <TabBtn active={mode === 'json'} onClick={() => setMode('json')} icon={<FileJson className="h-3.5 w-3.5" />} label="Load JSON" />
        </div>

        <form onSubmit={handleSubmit} className="space-y-4 p-5">
          {mode === 'upload' && (
            <div className="space-y-2.5">
              <FileInput label="Topology (.pdb, .gro, .prmtop, .psf)" accept=".pdb,.gro,.prmtop,.parm7,.psf" file={topoFile} onChange={setTopoFile} />
              <FileInput label="Trajectory (.dcd, .xtc)" accept=".dcd,.xtc" file={trajFile} onChange={setTrajFile} />
              <FileInput label="Optional FF Parameters (.prmtop, .psf, .top, .itp)" accept=".prmtop,.parm7,.psf,.top,.itp" file={paramsFile} onChange={setParamsFile} />
            </div>
          )}

          {mode === 'local' && (
            <div className="space-y-2.5">
              <p className="text-[11px] text-slate-400">
                Stream multi-gigabyte raw trajectories directly from disk with zero browser copy overhead.
              </p>
              <TextInput label="Topology Path (.pdb / .gro / .prmtop)" value={topoPath} onChange={setTopoPath} placeholder="/path/to/step5_input.gro" />
              <TextInput label="Trajectory Path (.dcd / .xtc)" value={trajPath} onChange={setTrajPath} placeholder="/path/to/step7_1.xtc" />
              <TextInput label="Optional Force-Field Params (.prmtop / .psf / .top / .itp)" value={paramsPath} onChange={setParamsPath} placeholder="/path/to/topol.top or step5_input.psf (optional)" />
            </div>
          )}

          {(mode === 'upload' || mode === 'local') && (
            <div className="grid grid-cols-3 gap-2.5 rounded-xl border border-slate-800 bg-slate-950/50 p-3">
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Water Model</label>
                <select
                  value={waterModel}
                  onChange={(e) => setWaterModel(e.target.value as GistConfig['water_model'])}
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 text-xs text-white"
                >
                  <option value="tip3p">TIP3P (Standard)</option>
                  <option value="tip3">TIP3 (CHARMM / NAMD)</option>
                  <option value="tip4pew">TIP4P-Ew</option>
                  <option value="tip4p2005">TIP4P/2005</option>
                  <option value="opc">OPC</option>
                  <option value="spce">SPC/E</option>
                  <option value="spc">SPC</option>
                </select>
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Box Size (Å)</label>
                <input
                  type="number"
                  min={6}
                  max={36}
                  step={1}
                  value={boxSize}
                  onChange={(e) => setBoxSize(Number(e.target.value))}
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Grid Spacing (Å)</label>
                <input
                  type="number"
                  min={0.25}
                  max={1.5}
                  step={0.05}
                  value={spacing}
                  onChange={(e) => setSpacing(Number(e.target.value))}
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Temp (K)</label>
                <input
                  type="number"
                  min={250}
                  max={400}
                  value={temperature}
                  onChange={(e) => setTemperature(Number(e.target.value))}
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">k-NN k</label>
                <input
                  type="number"
                  min={1}
                  max={5}
                  value={knnK}
                  onChange={(e) => setKnnK(Number(e.target.value))}
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Center (x,y,z)</label>
                <input
                  type="text"
                  value={centerText}
                  onChange={(e) => setCenterText(e.target.value)}
                  placeholder="auto (LIG / CA)"
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Max Frames</label>
                <input
                  type="number"
                  min={1}
                  value={maxFramesText}
                  onChange={(e) => setMaxFramesText(e.target.value)}
                  placeholder="all"
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Stride</label>
                <input
                  type="number"
                  min={1}
                  max={100}
                  value={stride}
                  onChange={(e) => setStride(Number(e.target.value))}
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div>
                <label className="mb-1 block text-[10px] font-medium text-slate-400">Exclude Res</label>
                <input
                  type="text"
                  value={excludeResText}
                  onChange={(e) => setExcludeResText(e.target.value)}
                  placeholder="e.g. LIG,POPC"
                  className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 font-mono-num text-xs text-white"
                />
              </div>
              <div className="col-span-3 flex items-center justify-between border-t border-slate-800/80 pt-2">
                <div>
                  <div className="text-[11px] font-medium text-slate-200">
                    Auto-align binding pocket (Kabsch RMSD + PBC unwrap)
                  </div>
                  <div className="text-[10px] text-slate-500">
                    Automatically superposes raw unaligned .xtc/.dcd trajectories onto pocket CA atoms on the fly
                  </div>
                </div>
                <input
                  type="checkbox"
                  checked={autoAlign}
                  onChange={(e) => setAutoAlign(e.target.checked)}
                  className="h-4 w-4 cursor-pointer accent-cyan-400"
                />
              </div>
            </div>
          )}

          {mode === 'demo' && (
            <div className="space-y-3 rounded-xl border border-slate-800 bg-slate-950/50 p-3.5">
              <p className="text-xs leading-relaxed text-slate-300">
                Synthesizes the <strong className="text-white">KRAS G12D Switch-II Pocket (S-IIP)</strong> with geometric α2/α3 helices, β-strand floor, oncogenic <strong className="text-emerald-300">Asp12 (G12D)</strong> &amp; Glu62/Asp69 happy bridging waters, deep hydrophobic <strong className="text-rose-300">Val9/Met72/Tyr96</strong> unhappy waters, and two MRTX1133-inspired ligands (<code className="text-purple-300">Core-01</code> vs <code className="text-purple-300">MRTX-Lead</code>).
              </p>
              <div className="grid grid-cols-2 gap-3">
                <div>
                  <label className="mb-1 block text-[11px] text-slate-400">Frames (20–600)</label>
                  <input
                    type="number"
                    min={20}
                    max={600}
                    value={demoFrames}
                    onChange={(e) => setDemoFrames(Number(e.target.value))}
                    className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2.5 py-1.5 font-mono-num text-xs text-white"
                  />
                </div>
                <div>
                  <label className="mb-1 block text-[11px] text-slate-400">Random Seed</label>
                  <input
                    type="number"
                    value={demoSeed}
                    onChange={(e) => setDemoSeed(Number(e.target.value))}
                    className="w-full rounded-lg border border-slate-700 bg-slate-900 px-2.5 py-1.5 font-mono-num text-xs text-white"
                  />
                </div>
              </div>
            </div>
          )}

          {mode === 'json' && (
            <FileInput
              label="Previously Exported rustwater_result.json"
              accept=".json"
              file={jsonFile}
              onChange={setJsonFile}
            />
          )}

          {busy && (
            <div className="rounded-xl border border-cyan-500/30 bg-cyan-950/20 p-3">
              <div className="flex items-center justify-between text-[11px]">
                <span className="font-medium text-cyan-200">
                  {jobStatus?.stage || 'Streaming trajectory & running GIST...'}
                </span>
                <span className="font-mono-num text-cyan-300">
                  {jobStatus
                    ? jobStatus.frames_total
                      ? `${jobStatus.frames_done} / ${jobStatus.frames_total} fr`
                      : `${jobStatus.frames_done} fr`
                    : '...'}
                </span>
              </div>
              <div className="mt-2 h-1.5 w-full overflow-hidden rounded-full bg-slate-800">
                <div
                  className="h-full rounded-full bg-gradient-to-r from-cyan-400 to-blue-500 transition-all duration-200"
                  style={{
                    width:
                      jobStatus?.frames_total && jobStatus.frames_total > 0
                        ? `${Math.min(100, Math.max(8, (jobStatus.frames_done / jobStatus.frames_total) * 100))}%`
                        : '45%',
                  }}
                />
              </div>
            </div>
          )}

          {error && (
            <div className="rounded-lg border border-rose-500/40 bg-rose-500/10 px-3 py-2 text-xs text-rose-300">
              {error}
            </div>
          )}

          <div className="flex items-center justify-end gap-2 pt-1">
            <button
              type="button"
              onClick={onClose}
              className="rounded-lg border border-slate-700 px-3.5 py-1.5 text-xs font-medium text-slate-300 hover:bg-slate-800"
            >
              Cancel
            </button>
            <button
              type="submit"
              disabled={busy}
              className="flex items-center gap-1.5 rounded-lg bg-cyan-500 px-4 py-1.5 text-xs font-semibold text-slate-950 hover:bg-cyan-400 disabled:opacity-50"
            >
              {busy && <Loader2 className="h-3.5 w-3.5 animate-spin" />}
              {busy ? 'Computing GIST...' : 'Run Engine'}
            </button>
          </div>
        </form>
      </div>
    </div>
  );
};

const TabBtn: React.FC<{
  active: boolean;
  onClick: () => void;
  icon: React.ReactNode;
  label: string;
}> = ({ active, onClick, icon, label }) => (
  <button
    type="button"
    onClick={onClick}
    className={`flex items-center justify-center gap-1.5 rounded-lg py-1.5 text-xs font-medium transition ${
      active
        ? 'bg-cyan-500/15 text-cyan-200 ring-1 ring-cyan-500/40'
        : 'text-slate-400 hover:bg-slate-800/60 hover:text-slate-200'
    }`}
  >
    {icon}
    {label}
  </button>
);

const TextInput: React.FC<{
  label: string;
  value: string;
  onChange: (v: string) => void;
  placeholder: string;
}> = ({ label, value, onChange, placeholder }) => (
  <div>
    <label className="mb-1 block text-[11px] font-medium text-slate-300">{label}</label>
    <input
      type="text"
      value={value}
      onChange={(e) => onChange(e.target.value)}
      placeholder={placeholder}
      className="w-full rounded-lg border border-slate-700 bg-slate-900 px-3 py-1.5 font-mono-num text-xs text-white placeholder:text-slate-600 focus:border-cyan-500 focus:outline-none"
    />
  </div>
);

const FileInput: React.FC<{
  label: string;
  accept: string;
  file: File | null;
  onChange: (f: File | null) => void;
}> = ({ label, accept, file, onChange }) => (
  <label className="flex cursor-pointer items-center justify-between rounded-xl border border-dashed border-slate-700 bg-slate-950/60 px-3 py-2.5 transition hover:border-cyan-500/50">
    <div className="min-w-0">
      <div className="text-[11px] font-medium text-slate-300">{label}</div>
      <div className="truncate font-mono-num text-[10px] text-slate-500">
        {file ? `${file.name} (${(file.size / 1024).toFixed(1)} KB)` : 'Click to browse...'}
      </div>
    </div>
    <input
      type="file"
      accept={accept}
      onChange={(e) => onChange(e.target.files?.[0] ?? null)}
      className="hidden"
    />
    <span className="ml-2 shrink-0 rounded-md bg-slate-800 px-2 py-1 text-[10px] font-semibold text-slate-300">
      Browse
    </span>
  </label>
);
