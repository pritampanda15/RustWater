import React, { useEffect, useRef, useState } from 'react';
import {
  AlertTriangle,
  ArrowUpRight,
  GitCompare,
  Layers,
  Loader2,
  Sparkles,
  Trophy,
  Upload,
} from 'lucide-react';
import type {
  AnalysisResult,
  BatchPoseScore,
  GrowthVectorSuggestion,
  LigandStructure,
  SelectivityDiffReport,
  SelectivitySiteDiff,
} from '../types';
import {
  fetchGrowthVectors,
  rescoreLoadedLigands,
  rescoreUploadedPoses,
  runSelectivityCompare,
  runSelectivityDemo,
} from '../api';

export type DesignTab = 'vectors' | 'rescore' | 'selectivity';

interface DesignStudioProps {
  result: AnalysisResult;
  activeTab: DesignTab;
  onChangeTab: (tab: DesignTab) => void;
  growthVectors: GrowthVectorSuggestion[];
  onUpdateVectors: (vecs: GrowthVectorSuggestion[]) => void;
  selectedVectorRank: number | null;
  onSelectVector: (vec: GrowthVectorSuggestion | null) => void;
  onShowcasePose: (lig: LigandStructure) => void;
  selectivityReport: SelectivityDiffReport | null;
  onUpdateSelectivity: (rep: SelectivityDiffReport | null) => void;
  onFocusPoint: (center: [number, number, number], dist?: number) => void;
}

export const DesignStudio: React.FC<DesignStudioProps> = ({
  result,
  activeTab,
  onChangeTab,
  growthVectors,
  onUpdateVectors,
  selectedVectorRank,
  onSelectVector,
  onShowcasePose,
  selectivityReport,
  onUpdateSelectivity,
  onFocusPoint,
}) => {
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);

  // Growth Vectors state
  const [vectorLigIdx, setVectorLigIdx] = useState(0);

  // Batch Rescore state
  const [poses, setPoses] = useState<BatchPoseScore[]>([]);
  const [activePoseName, setActivePoseName] = useState<string | null>(null);
  const sdfInputRef = useRef<HTMLInputElement>(null);

  // Selectivity Diff file input
  const offJsonRef = useRef<HTMLInputElement>(null);

  // Auto-populate Growth Vectors & Batch Rescore on initial tab open or when dataset changes
  useEffect(() => {
    setError(null);
    if (activeTab === 'vectors' && result.sample_ligands.length > 0) {
      const idx = Math.min(vectorLigIdx, result.sample_ligands.length - 1);
      setBusy(true);
      fetchGrowthVectors(idx)
        .then((d) => onUpdateVectors(d.vectors))
        .catch((e) => setError(e instanceof Error ? e.message : String(e)))
        .finally(() => setBusy(false));
    } else if (activeTab === 'rescore' && poses.length === 0 && result.sample_ligands.length > 0) {
      setBusy(true);
      rescoreLoadedLigands()
        .then((d) => setPoses(d.poses))
        .catch((e) => setError(e instanceof Error ? e.message : String(e)))
        .finally(() => setBusy(false));
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [activeTab, result, vectorLigIdx]);

  const handleUploadPoses = async (files: FileList | null) => {
    if (!files || files.length === 0) return;
    setBusy(true);
    setError(null);
    try {
      const resp = await rescoreUploadedPoses(files);
      setPoses(resp.poses);
      if (resp.poses[0]) {
        setActivePoseName(resp.poses[0].name);
        onShowcasePose(resp.poses[0].ligand);
      }
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  };

  const handleRunSelectivityDemo = async () => {
    setBusy(true);
    setError(null);
    try {
      const rep = await runSelectivityDemo();
      onUpdateSelectivity(rep);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  };

  const handleUploadOffTargetJson = async (file: File | null) => {
    if (!file) return;
    setBusy(true);
    setError(null);
    try {
      const txt = await file.text();
      const parsed = JSON.parse(txt) as AnalysisResult;
      const rep = await runSelectivityCompare(parsed);
      onUpdateSelectivity(rep);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  };

  return (
    <div className="flex min-h-0 flex-1 flex-col gap-2.5 overflow-hidden">
      {/* Sub-tabs */}
      <div className="grid grid-cols-3 gap-1 rounded-xl border border-slate-800/80 bg-slate-950/70 p-1">
        <SubTab
          active={activeTab === 'vectors'}
          onClick={() => onChangeTab('vectors')}
          icon={<ArrowUpRight className="h-3 w-3" />}
          label="Growth"
        />
        <SubTab
          active={activeTab === 'rescore'}
          onClick={() => onChangeTab('rescore')}
          icon={<Trophy className="h-3 w-3" />}
          label="Rescore"
        />
        <SubTab
          active={activeTab === 'selectivity'}
          onClick={() => onChangeTab('selectivity')}
          icon={<GitCompare className="h-3 w-3" />}
          label="Selectivity"
        />
      </div>

      {error && (
        <div className="rounded-lg border border-rose-500/40 bg-rose-500/10 px-2.5 py-2 text-[11px] text-rose-300">
          {error}
        </div>
      )}

      {/* TAB 1: AUTO GROWTH-VECTOR SUGGESTER */}
      {activeTab === 'vectors' && (
        <div className="flex min-h-0 flex-1 flex-col gap-2 overflow-hidden">
          <div className="rounded-xl border border-amber-500/25 bg-amber-950/15 p-2.5">
            <div className="flex items-center justify-between gap-2">
              <span className="text-[11px] font-bold text-amber-200">
                Auto Growth-Vector Suggester
              </span>
              {result.sample_ligands.length > 0 && (
                <select
                  value={vectorLigIdx}
                  onChange={(e) => {
                    const idx = Number(e.target.value);
                    setVectorLigIdx(idx);
                    onShowcasePose(result.sample_ligands[idx]);
                  }}
                  className="rounded-md border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[10px] text-white"
                >
                  {result.sample_ligands.map((l, i) => (
                    <option key={`${l.name}-${i}`} value={i}>
                      {l.name.split(' (')[0]}
                    </option>
                  ))}
                </select>
              )}
            </div>
            <p className="mt-1 text-[10.5px] text-slate-400">
              Golden 3D arrows point from ligand exit atoms directly into reachable unhappy waters — click any card to focus &amp; highlight.
            </p>
          </div>

          <div className="min-h-0 flex-1 space-y-2 overflow-y-auto pr-0.5">
            {busy ? (
              <LoadingNote text="Computing exit vectors..." />
            ) : growthVectors.length === 0 ? (
              <div className="rounded-xl border border-slate-800 bg-[#0b1120] p-4 text-center text-[11px] text-slate-400">
                No undisplaced unhappy waters within 1.75–6.8 Å of the selected ligand. Try selecting an earlier hit (like <strong className="text-slate-200">Core-01</strong>) or uploading a scaffold.
              </div>
            ) : (
              growthVectors.map((v) => {
                const selected = selectedVectorRank === v.rank;
                return (
                  <div
                    key={`${v.rank}-${v.site_id}`}
                    onClick={() => {
                      onSelectVector(selected ? null : v);
                      onFocusPoint(v.site_center, 10.0);
                    }}
                    className={`cursor-pointer rounded-xl border p-2.5 transition ${
                      selected
                        ? 'border-amber-400/80 bg-amber-500/15 shadow-lg shadow-amber-500/10'
                        : 'border-slate-800/80 bg-[#0b1120] hover:border-amber-500/40'
                    }`}
                  >
                    <div className="flex items-center justify-between gap-2">
                      <div className="flex items-center gap-1.5">
                        <span className="rounded bg-amber-500/20 px-1.5 py-0.5 font-mono-num text-[10px] font-bold text-amber-300">
                          #{v.rank}
                        </span>
                        <span className="font-mono-num text-xs font-bold text-white">
                          {v.ligand_atom} → {v.site_label}
                        </span>
                        <span className="font-mono-num text-[10px] text-slate-400">
                          {v.distance_a.toFixed(1)} Å
                        </span>
                      </div>
                      <span className="font-mono-num text-xs font-extrabold text-emerald-400">
                        {v.predicted_ddg_kcal.toFixed(2)} kcal
                      </span>
                    </div>

                    <div className="mt-1 flex items-center justify-between text-[10px]">
                      <span className="rounded border border-cyan-500/30 bg-cyan-500/10 px-1.5 py-0.5 font-semibold text-cyan-200">
                        {v.strategy}
                      </span>
                      <span className="font-mono-num text-slate-400">
                        ~{v.estimated_fold_gain >= 1000 ? `${(v.estimated_fold_gain / 1000).toFixed(1)}k` : v.estimated_fold_gain.toFixed(0)}× gain · {v.nearby_residue}
                      </span>
                    </div>

                    <p className="mt-1.5 text-[10.5px] leading-snug text-slate-300">
                      {v.suggested_groups}
                    </p>

                    {v.happy_water_warning && (
                      <div className="mt-1.5 flex items-start gap-1.5 rounded-md border border-rose-500/35 bg-rose-500/10 px-2 py-1 text-[10px] text-rose-300">
                        <AlertTriangle className="mt-0.5 h-3 w-3 shrink-0" />
                        <span>{v.happy_water_warning}</span>
                      </div>
                    )}
                  </div>
                );
              })
            )}
          </div>
        </div>
      )}

      {/* TAB 2: BATCH POSE / R-GROUP RESCORER */}
      {activeTab === 'rescore' && (
        <div className="flex min-h-0 flex-1 flex-col gap-2 overflow-hidden">
          <div className="rounded-xl border border-emerald-500/25 bg-emerald-950/15 p-2.5">
            <div className="flex items-center justify-between gap-2">
              <span className="text-[11px] font-bold text-emerald-200">
                Batch Pose / R-Group Rescorer
              </span>
              <input
                ref={sdfInputRef}
                type="file"
                accept=".sdf,.mol,.pdb"
                multiple
                className="hidden"
                onChange={(e) => {
                  handleUploadPoses(e.target.files);
                  e.target.value = '';
                }}
              />
              <button
                onClick={() => sdfInputRef.current?.click()}
                className="flex items-center gap-1 rounded-lg bg-emerald-500 px-2 py-1 text-[10.5px] font-semibold text-slate-950 hover:bg-emerald-400"
              >
                <Upload className="h-3 w-3" />
                Upload .SDF / .PDB
              </button>
            </div>
            <p className="mt-1 text-[10.5px] text-slate-400">
              Drop multi-pose PandaDock/Vina `.sdf` or `.pdb` libraries to rank by ΔΔG_disp, unhappy displacement, and happy-water preservation.
            </p>
          </div>

          <div className="min-h-0 flex-1 space-y-1.5 overflow-y-auto pr-0.5">
            {busy ? (
              <LoadingNote text="Rescoring docked library..." />
            ) : poses.length === 0 ? (
              <div className="rounded-xl border border-slate-800 bg-[#0b1120] p-4 text-center text-[11px] text-slate-400">
                Upload a multi-molecule `.sdf` or `.pdb` file to rank poses.
              </div>
            ) : (
              poses.map((p) => {
                const active = activePoseName === p.name;
                return (
                  <div
                    key={`${p.rank}-${p.name}`}
                    onClick={() => {
                      setActivePoseName(p.name);
                      onShowcasePose(p.ligand);
                    }}
                    className={`cursor-pointer rounded-xl border p-2.5 transition ${
                      active
                        ? 'border-purple-400/75 bg-purple-500/15'
                        : 'border-slate-800/80 bg-[#0b1120] hover:border-slate-700'
                    }`}
                  >
                    <div className="flex items-center justify-between gap-2">
                      <div className="flex items-center gap-1.5 min-w-0">
                        <span className="rounded bg-slate-800 px-1.5 py-0.5 font-mono-num text-[10px] font-bold text-slate-200">
                          #{p.rank}
                        </span>
                        <span className="truncate text-xs font-bold text-white">{p.name}</span>
                      </div>
                      <span
                        className={`font-mono-num text-xs font-extrabold ${
                          p.ddg_displacement < -1.0
                            ? 'text-emerald-400'
                            : p.ddg_displacement > 0.5
                              ? 'text-rose-400'
                              : 'text-amber-300'
                        }`}
                      >
                        {p.ddg_displacement >= 0 ? '+' : ''}
                        {p.ddg_displacement.toFixed(2)} kcal
                      </span>
                    </div>

                    <div className="mt-1.5 flex flex-wrap gap-1 font-mono-num text-[9.5px]">
                      <span className="rounded bg-rose-500/15 px-1.5 py-0.5 text-rose-300">
                        Unhappy Displaced: {p.unhappy_displaced}
                      </span>
                      <span className="rounded bg-emerald-500/15 px-1.5 py-0.5 text-emerald-300">
                        Happy Bridged: {p.happy_bridged}
                      </span>
                      {p.happy_broken > 0 && (
                        <span className="rounded border border-rose-500/40 bg-rose-500/20 px-1.5 py-0.5 font-bold text-rose-200">
                          ⚠ Happy Broken: {p.happy_broken}
                        </span>
                      )}
                    </div>
                    <div className="mt-1 text-[10px] text-slate-400">{p.verdict}</div>
                  </div>
                );
              })
            )}
          </div>
        </div>
      )}

      {/* TAB 3: SELECTIVITY DIFF MODE */}
      {activeTab === 'selectivity' && (
        <div className="flex min-h-0 flex-1 flex-col gap-2 overflow-hidden">
          <div className="rounded-xl border border-fuchsia-500/25 bg-fuchsia-950/15 p-2.5 space-y-2">
            <div className="flex items-center justify-between">
              <span className="text-[11px] font-bold text-fuchsia-200">
                Selectivity Diff (Target vs. Off-Target)
              </span>
              {selectivityReport && (
                <button
                  onClick={() => onUpdateSelectivity(null)}
                  className="text-[10px] text-slate-400 hover:text-white"
                >
                  Clear
                </button>
              )}
            </div>
            <p className="text-[10.5px] text-slate-400">
              Pinpoints sites unhappy in your Target but happy/bulk-like in an Off-Target (ΔΔG_sel = ΔG_T − ΔG_O) to engineer isoform or mutant selectivity.
            </p>
            <div className="grid grid-cols-2 gap-1.5">
              <button
                onClick={handleRunSelectivityDemo}
                disabled={busy}
                className="flex items-center justify-center gap-1 rounded-lg bg-fuchsia-500 px-2 py-1.5 text-[10.5px] font-semibold text-slate-950 hover:bg-fuchsia-400 disabled:opacity-50"
              >
                <Sparkles className="h-3 w-3" />
                Compare vs WT Demo
              </button>
              <input
                ref={offJsonRef}
                type="file"
                accept=".json"
                className="hidden"
                onChange={(e) => {
                  handleUploadOffTargetJson(e.target.files?.[0] ?? null);
                  e.target.value = '';
                }}
              />
              <button
                onClick={() => offJsonRef.current?.click()}
                disabled={busy}
                className="flex items-center justify-center gap-1 rounded-lg border border-fuchsia-500/40 bg-fuchsia-500/10 px-2 py-1.5 text-[10.5px] font-semibold text-fuchsia-200 hover:bg-fuchsia-500/20 disabled:opacity-50"
              >
                <Layers className="h-3 w-3" />
                Load Off-Target JSON
              </button>
            </div>
          </div>

          <div className="min-h-0 flex-1 space-y-1.5 overflow-y-auto pr-0.5">
            {busy ? (
              <LoadingNote text="Computing selectivity hydration diff..." />
            ) : !selectivityReport ? (
              <div className="rounded-xl border border-slate-800 bg-[#0b1120] p-4 text-center text-[11px] text-slate-400">
                Click <strong className="text-fuchsia-300">Compare vs WT Demo</strong> or load a second <code className="text-slate-200">rustwater_result.json</code> to highlight selectivity hotspots in 3D (magenta halos).
              </div>
            ) : (
              <>
                <div className="grid grid-cols-2 gap-1.5 text-center">
                  <div className="rounded-lg border border-fuchsia-500/30 bg-fuchsia-950/20 py-1.5">
                    <div className="font-mono-num text-sm font-bold text-fuchsia-300">
                      {selectivityReport.n_target_selective}
                    </div>
                    <div className="text-[9.5px] text-slate-400">Target-Selective Sites</div>
                  </div>
                  <div className="rounded-lg border border-cyan-500/30 bg-cyan-950/20 py-1.5">
                    <div className="font-mono-num text-sm font-bold text-cyan-300">
                      +{selectivityReport.best_selectivity_ddg.toFixed(1)} kcal
                    </div>
                    <div className="text-[9.5px] text-slate-400">Top ΔΔG_selectivity</div>
                  </div>
                </div>

                {selectivityReport.diffs.map((d: SelectivitySiteDiff) => {
                  const isSelective = d.status === 'target_selective';
                  const isLiability = d.status === 'offtarget_liability';
                  return (
                    <div
                      key={`${d.rank}-${d.target_label}-${d.offtarget_label}`}
                      onClick={() => onFocusPoint(d.center, 10.5)}
                      className={`cursor-pointer rounded-xl border p-2.5 transition ${
                        isSelective
                          ? 'border-fuchsia-500/50 bg-fuchsia-500/10 hover:border-fuchsia-400'
                          : isLiability
                            ? 'border-cyan-500/40 bg-cyan-500/10 hover:border-cyan-400'
                            : 'border-slate-800/80 bg-[#0b1120] hover:border-slate-700'
                      }`}
                    >
                      <div className="flex items-center justify-between gap-2">
                        <span className="font-mono-num text-xs font-bold text-white">
                          T:{d.target_label ?? '—'} vs O:{d.offtarget_label ?? '—'}{' '}
                          <span className="font-normal text-[10px] text-slate-400">
                            ({d.nearby_residue})
                          </span>
                        </span>
                        <span
                          className={`font-mono-num text-xs font-extrabold ${
                            isSelective
                              ? 'text-fuchsia-300'
                              : isLiability
                                ? 'text-cyan-300'
                                : 'text-slate-400'
                          }`}
                        >
                          {d.ddg_selectivity >= 0 ? '+' : ''}
                          {d.ddg_selectivity.toFixed(2)} kcal
                        </span>
                      </div>
                      <div className="mt-1 flex justify-between font-mono-num text-[10px] text-slate-400">
                        <span>
                          ΔG_T {d.target_delta_g >= 0 ? '+' : ''}{d.target_delta_g.toFixed(1)} · ΔG_O{' '}
                          {d.offtarget_delta_g >= 0 ? '+' : ''}{d.offtarget_delta_g.toFixed(1)}
                        </span>
                        {isSelective && (
                          <span className="font-semibold text-fuchsia-300">
                            ~{d.estimated_selectivity_fold >= 1000 ? `${(d.estimated_selectivity_fold / 1000).toFixed(1)}k` : d.estimated_selectivity_fold.toFixed(0)}× selective
                          </span>
                        )}
                      </div>
                      <p className="mt-1 text-[10px] leading-snug text-slate-300">{d.guidance}</p>
                    </div>
                  );
                })}
              </>
            )}
          </div>
        </div>
      )}
    </div>
  );
};

const SubTab: React.FC<{
  active: boolean;
  onClick: () => void;
  icon: React.ReactNode;
  label: string;
}> = ({ active, onClick, icon, label }) => (
  <button
    onClick={onClick}
    className={`flex items-center justify-center gap-1 rounded-lg py-1.5 text-[11px] font-semibold transition ${
      active
        ? 'bg-cyan-500/20 text-cyan-200 ring-1 ring-cyan-500/40'
        : 'text-slate-400 hover:bg-slate-800/70 hover:text-slate-200'
    }`}
  >
    {icon}
    {label}
  </button>
);

const LoadingNote: React.FC<{ text: string }> = ({ text }) => (
  <div className="flex items-center justify-center gap-2 py-8 text-xs text-slate-400">
    <Loader2 className="h-4 w-4 animate-spin text-cyan-400" />
    {text}
  </div>
);
