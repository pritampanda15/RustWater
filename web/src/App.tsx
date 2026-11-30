import React, { useEffect, useMemo, useState } from 'react';
import { Loader2, Sparkles, SlidersHorizontal } from 'lucide-react';
import type {
  AnalysisResult,
  DisplacementScore,
  GrowthVectorSuggestion,
  InteractionProfile,
  LigandStructure,
  ProbeState,
  SelectivityDiffReport,
  TypedInteraction,
  ViewerLayers,
} from './types';
import {
  fetchActiveResult,
  fetchInteractions,
  runDemo,
  scoreDisplacement,
  uploadLigandFile,
} from './api';
import { HeaderBar } from './components/HeaderBar';
import { Sidebar } from './components/Sidebar';
import { Viewport3D } from './components/Viewport3D';
import { SiteInspector } from './components/SiteInspector';
import { ThermoScatter } from './components/ThermoScatter';
import { SitesTable } from './components/SitesTable';
import { RunJobModal } from './components/RunJobModal';
import { InteractionPopup } from './components/InteractionPopup';
import { GuideModal } from './components/GuideModal';
import { DesignStudio, type DesignTab } from './components/DesignStudio';

export default function App() {
  const [result, setResult] = useState<AnalysisResult | null>(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);
  const [selectedSiteId, setSelectedSiteId] = useState<number | null>(null);
  const [runModalOpen, setRunModalOpen] = useState(false);
  const [guideOpen, setGuideOpen] = useState(false);

  // Right panel mode: Hydration Inspector vs Drug Design Studio
  const [rightMode, setRightMode] = useState<'inspector' | 'design'>('inspector');
  const [designTab, setDesignTab] = useState<DesignTab>('vectors');
  const [growthVectors, setGrowthVectors] = useState<GrowthVectorSuggestion[]>([]);
  const [selectedVectorRank, setSelectedVectorRank] = useState<number | null>(null);
  const [selectivityReport, setSelectivityReport] = useState<SelectivityDiffReport | null>(null);
  const [overrideLigand, setOverrideLigand] = useState<LigandStructure | null>(null);

  // PandaMap Interaction Viewpoint state
  const [interactionProfile, setInteractionProfile] = useState<InteractionProfile | null>(null);
  const [interactionLoading, setInteractionLoading] = useState(false);
  const [hoveredInteraction, setHoveredInteraction] = useState<TypedInteraction | null>(null);
  const [focusRequest, setFocusRequest] = useState<{
    center: [number, number, number];
    distance?: number;
    nonce: number;
  } | null>(null);

  const [layers, setLayers] = useState<ViewerLayers>({
    proteinStyle: 'cartoon',
    sidechains: true,
    sites: true,
    siteLabels: true,
    contacts: true,
    gridBox: false,
    isoField: 'g_o',
    isoValue: 3.5,
    isoWireframe: false,
  });

  const [probe, setProbe] = useState<ProbeState>({
    mode: 'none',
    ligandIndex: 0,
    center: [18, 18, 18],
    radius: 2.2,
  });

  const [displacementScore, setDisplacementScore] = useState<DisplacementScore | null>(null);

  // Load initial active result (or synthesize KRAS G12D demo on startup)
  useEffect(() => {
    let cancelled = false;
    (async () => {
      try {
        let data: AnalysisResult;
        try {
          data = await fetchActiveResult();
        } catch {
          data = await runDemo(90, 42);
        }
        if (!cancelled) {
          applyResult(data);
        }
      } catch (err) {
        if (!cancelled) {
          setError(err instanceof Error ? err.message : 'Failed to connect to RustWater backend');
        }
      } finally {
        if (!cancelled) setLoading(false);
      }
    })();
    return () => {
      cancelled = true;
    };
  }, []);

  const applyResult = (data: AnalysisResult) => {
    setResult(data);
    setSelectedSiteId(data.sites[0]?.id ?? null);
    setInteractionProfile(null);
    setHoveredInteraction(null);
    setGrowthVectors([]);
    setSelectedVectorRank(null);
    setSelectivityReport(null);
    setOverrideLigand(null);
    const hasAutoBound = data.sample_ligands.some((l) => l.name.startsWith('Bound '));
    setProbe({
      mode: hasAutoBound ? 'ligand' : 'none',
      ligandIndex: 0,
      center: data.sites[0]?.center ?? data.config.center ?? [19, 19, 19],
      radius: 2.2,
    });
    setDisplacementScore(null);
  };

  const handleQuickDemo = async () => {
    setLoading(true);
    setError(null);
    try {
      const data = await runDemo(100, Math.floor(Math.random() * 1000) + 1);
      applyResult(data);
    } catch (err) {
      setError(err instanceof Error ? err.message : 'Demo failed');
    } finally {
      setLoading(false);
    }
  };

  const activeLigand = useMemo(() => {
    if (overrideLigand && probe.mode === 'ligand') return overrideLigand;
    if (!result || probe.mode !== 'ligand') return null;
    return result.sample_ligands[probe.ligandIndex] ?? null;
  }, [result, probe.mode, probe.ligandIndex, overrideLigand]);

  const triggerFocus = (center: [number, number, number], distance = 11.0) => {
    setFocusRequest({ center, distance, nonce: Date.now() + Math.random() });
  };

  const handleInspectWater = async (siteId: number) => {
    setSelectedSiteId(siteId);
    const site = result?.sites.find((s) => s.id === siteId);
    if (site) {
      triggerFocus(site.center, 10.5);
    }
    setInteractionLoading(true);
    setHoveredInteraction(null);
    try {
      const prof = await fetchInteractions({ target: 'water', site_id: siteId });
      setInteractionProfile(prof);
    } catch {
      setInteractionProfile(null);
    } finally {
      setInteractionLoading(false);
    }
  };

  const handleShowcaseLigand = (idx: number) => {
    if (!result || !result.sample_ligands[idx]) return;
    setOverrideLigand(null);
    setProbe((prev) => ({ ...prev, mode: 'ligand', ligandIndex: idx }));
    const lig = result.sample_ligands[idx];
    focusOnLigand(lig);
  };

  const handleShowcaseCustomPose = (lig: LigandStructure) => {
    const matchIdx = result?.sample_ligands.findIndex((l) => l.name === lig.name) ?? -1;
    if (matchIdx >= 0) {
      setOverrideLigand(null);
      setProbe((prev) => ({ ...prev, mode: 'ligand', ligandIndex: matchIdx }));
    } else {
      setOverrideLigand(lig);
      setProbe((prev) => ({ ...prev, mode: 'ligand' }));
    }
    focusOnLigand(lig);
  };

  const focusOnLigand = (lig: LigandStructure) => {
    if (lig.atoms.length > 0) {
      const cx = lig.atoms.reduce((s, a) => s + a.pos[0], 0) / lig.atoms.length;
      const cy = lig.atoms.reduce((s, a) => s + a.pos[1], 0) / lig.atoms.length;
      const cz = lig.atoms.reduce((s, a) => s + a.pos[2], 0) / lig.atoms.length;
      triggerFocus([cx, cy, cz], 14.5);
    }
  };

  const handleInspectLigand = async (idx: number) => {
    handleShowcaseLigand(idx);
    setInteractionLoading(true);
    setHoveredInteraction(null);
    try {
      const prof = await fetchInteractions({ target: 'ligand', ligand_index: idx });
      setInteractionProfile(prof);
    } catch {
      setInteractionProfile(null);
    } finally {
      setInteractionLoading(false);
    }
  };

  const handleUploadLigand = async (file: File) => {
    try {
      const resp = await uploadLigandFile(file);
      setOverrideLigand(null);
      setResult((prev) => (prev ? { ...prev, sample_ligands: resp.sample_ligands } : prev));
      setProbe((prev) => ({ ...prev, mode: 'ligand', ligandIndex: resp.index }));
      focusOnLigand(resp.ligand);
      setInteractionLoading(true);
      const prof = await fetchInteractions({ target: 'ligand', ligand_index: resp.index });
      setInteractionProfile(prof);
    } catch (err) {
      setError(err instanceof Error ? err.message : 'Failed to upload ligand');
    } finally {
      setInteractionLoading(false);
    }
  };

  // Recompute displacement ΔΔG_disp whenever ligand or 3D probe changes
  useEffect(() => {
    if (!result || probe.mode === 'none') {
      setDisplacementScore(null);
      return;
    }
    let cancelled = false;
    const timer = setTimeout(async () => {
      try {
        if (probe.mode === 'custom') {
          const s = await scoreDisplacement('Custom 3D Substituent Probe', [
            {
              name: 'PROBE',
              element: 'C',
              pos: probe.center,
              radius: probe.radius,
            },
          ]);
          if (!cancelled) setDisplacementScore(s);
        } else if (activeLigand) {
          const s = await scoreDisplacement(
            activeLigand.name,
            activeLigand.atoms,
            activeLigand.description
          );
          if (!cancelled) setDisplacementScore(s);
        }
      } catch {
        // Ignore transient scoring errors
      }
    }, 60);

    return () => {
      cancelled = true;
      clearTimeout(timer);
    };
  }, [result, probe, activeLigand]);

  const selectedSite = useMemo(
    () => result?.sites.find((s) => s.id === selectedSiteId) ?? null,
    [result, selectedSiteId]
  );

  const visibleVectors = rightMode === 'design' && designTab === 'vectors' ? growthVectors : [];
  const visibleSelectivity =
    rightMode === 'design' && designTab === 'selectivity' ? selectivityReport : null;

  return (
    <div className="flex h-screen w-screen flex-col overflow-hidden bg-[#070b14] text-slate-100">
      <HeaderBar
        summary={result?.summary ?? null}
        busy={loading}
        onOpenRunModal={() => setRunModalOpen(true)}
        onRunQuickDemo={handleQuickDemo}
        onOpenGuide={() => setGuideOpen(true)}
      />

      {loading && !result ? (
        <div className="flex flex-1 flex-col items-center justify-center gap-3">
          <Loader2 className="h-8 w-8 animate-spin text-cyan-400" />
          <p className="text-sm font-medium text-slate-300">
            Computing 3D GIST &amp; R³×SO(3) hydration thermodynamics...
          </p>
        </div>
      ) : error && !result ? (
        <div className="flex flex-1 flex-col items-center justify-center gap-3 p-6 text-center">
          <p className="text-sm font-semibold text-rose-400">{error}</p>
          <button
            onClick={handleQuickDemo}
            className="rounded-lg bg-cyan-500 px-4 py-2 text-xs font-semibold text-slate-950"
          >
            Retry Demo
          </button>
        </div>
      ) : result ? (
        <main className="flex min-h-0 flex-1 overflow-hidden">
          <Sidebar
            result={result}
            selectedSite={selectedSite}
            layers={layers}
            onChangeLayers={setLayers}
            probe={probe}
            onChangeProbe={(next) => {
              setOverrideLigand(null);
              setProbe(next);
            }}
            onShowcaseLigand={handleShowcaseLigand}
            onInspectLigand={handleInspectLigand}
            displacementScore={displacementScore}
          />

          <section className="relative min-w-0 flex-1">
            <Viewport3D
              result={result}
              selectedSiteId={selectedSiteId}
              onSelectSite={setSelectedSiteId}
              onInspectWater={handleInspectWater}
              onShowcaseLigand={handleShowcaseLigand}
              onInspectLigand={handleInspectLigand}
              onHideLigand={() => {
                setOverrideLigand(null);
                setProbe((p) => ({ ...p, mode: 'none' }));
              }}
              onUploadLigand={handleUploadLigand}
              layers={layers}
              probe={probe}
              activeLigand={activeLigand}
              interactionProfile={interactionProfile}
              hoveredInteraction={hoveredInteraction}
              growthVectors={visibleVectors}
              selectedVectorRank={selectedVectorRank}
              selectivityReport={visibleSelectivity}
              focusRequest={focusRequest}
            />

            <InteractionPopup
              profile={interactionProfile}
              loading={interactionLoading}
              site={selectedSite}
              onClose={() => {
                setInteractionProfile(null);
                setHoveredInteraction(null);
              }}
              onFocus3D={(c) => triggerFocus(c, 10.5)}
              onHoverInteraction={setHoveredInteraction}
            />
          </section>

          <aside className="flex h-full w-[404px] shrink-0 flex-col gap-2.5 overflow-y-auto border-l border-slate-800/90 bg-[#080d19] p-3">
            {/* Segmented Mode Switch: Hydration Inspector vs Drug Design Studio */}
            <div className="grid shrink-0 grid-cols-2 gap-1 rounded-xl border border-slate-800 bg-slate-950/80 p-1">
              <button
                onClick={() => setRightMode('inspector')}
                className={`flex items-center justify-center gap-1.5 rounded-lg py-1.5 text-xs font-semibold transition ${
                  rightMode === 'inspector'
                    ? 'bg-slate-800 text-white shadow'
                    : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                <SlidersHorizontal className="h-3.5 w-3.5 text-cyan-400" />
                Inspector
              </button>
              <button
                onClick={() => {
                  setRightMode('design');
                  // Automatically showcase the first hit ligand when entering Growth Vectors so arrows appear immediately!
                  if (designTab === 'vectors' && result.sample_ligands.length > 0 && probe.mode === 'none') {
                    handleShowcaseLigand(0);
                  }
                }}
                className={`flex items-center justify-center gap-1.5 rounded-lg py-1.5 text-xs font-semibold transition ${
                  rightMode === 'design'
                    ? 'bg-gradient-to-r from-amber-500/25 to-fuchsia-500/25 text-amber-200 ring-1 ring-amber-400/40'
                    : 'text-slate-400 hover:text-amber-200'
                }`}
              >
                <Sparkles className="h-3.5 w-3.5 text-amber-400" />
                Design Studio
              </button>
            </div>

            {rightMode === 'inspector' ? (
              <>
                <SiteInspector site={selectedSite} onOpenInteractions={handleInspectWater} />
                <ThermoScatter
                  sites={result.sites}
                  selectedSiteId={selectedSiteId}
                  onSelectSite={handleInspectWater}
                />
                <SitesTable
                  sites={result.sites}
                  selectedSiteId={selectedSiteId}
                  onSelectSite={handleInspectWater}
                />
              </>
            ) : (
              <DesignStudio
                result={result}
                activeTab={designTab}
                onChangeTab={(t) => {
                  setDesignTab(t);
                  if (t === 'vectors' && result.sample_ligands.length > 0 && probe.mode === 'none') {
                    handleShowcaseLigand(0);
                  }
                }}
                growthVectors={growthVectors}
                onUpdateVectors={setGrowthVectors}
                selectedVectorRank={selectedVectorRank}
                onSelectVector={(v) => setSelectedVectorRank(v?.rank ?? null)}
                onShowcasePose={handleShowcaseCustomPose}
                selectivityReport={selectivityReport}
                onUpdateSelectivity={setSelectivityReport}
                onFocusPoint={triggerFocus}
              />
            )}
          </aside>
        </main>
      ) : null}

      <RunJobModal
        open={runModalOpen}
        onClose={() => setRunModalOpen(false)}
        onCompleted={applyResult}
      />

      <GuideModal open={guideOpen} onClose={() => setGuideOpen(false)} />
    </div>
  );
}
