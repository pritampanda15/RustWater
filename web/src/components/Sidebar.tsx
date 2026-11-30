import React from 'react';
import {
  Box,
  Download,
  FlaskConical,
  Layers,
  Target,
  Waves,
} from 'lucide-react';
import type {
  AnalysisResult,
  DisplacementScore,
  HydrationSite,
  IsoField,
  ProbeState,
  ViewerLayers,
} from '../types';
import { triggerExportDownload } from '../api';

interface SidebarProps {
  result: AnalysisResult;
  selectedSite: HydrationSite | null;
  layers: ViewerLayers;
  onChangeLayers: (next: ViewerLayers) => void;
  probe: ProbeState;
  onChangeProbe: (next: ProbeState) => void;
  onShowcaseLigand: (idx: number) => void;
  onInspectLigand: (idx: number) => void;
  displacementScore: DisplacementScore | null;
}

const ISO_PRESETS: Record<IsoField, { label: string; min: number; max: number; step: number; defaultVal: number }> = {
  none: { label: 'Off', min: 0, max: 1, step: 0.1, defaultVal: 0 },
  g_o: { label: 'g(O) Water Density', min: 1.5, max: 12.0, step: 0.25, defaultVal: 3.0 },
  dg_unhappy: { label: 'ΔG Unhappy Hotspots', min: 0.05, max: 2.5, step: 0.05, defaultVal: 0.35 },
  dg_happy: { label: 'ΔG Happy Pockets', min: 0.05, max: 2.0, step: 0.05, defaultVal: 0.25 },
  dh: { label: 'ΔH Enthalpy Density', min: 0.05, max: 2.5, step: 0.05, defaultVal: 0.35 },
  neg_tds: { label: '-TΔS Entropy Penalty', min: 0.05, max: 1.5, step: 0.05, defaultVal: 0.20 },
};

export const Sidebar: React.FC<SidebarProps> = ({
  result,
  selectedSite,
  layers,
  onChangeLayers,
  probe,
  onChangeProbe,
  onShowcaseLigand,
  onInspectLigand,
  displacementScore,
}) => {
  const isoSpec = ISO_PRESETS[layers.isoField];
  const center = result.config.center ?? [18, 18, 18];

  const toggle = (key: keyof ViewerLayers) => {
    onChangeLayers({ ...layers, [key]: !layers[key] });
  };

  const setIsoField = (field: IsoField) => {
    onChangeLayers({
      ...layers,
      isoField: field,
      isoValue: ISO_PRESETS[field].defaultVal,
    });
  };

  return (
    <aside className="flex h-full w-72 shrink-0 flex-col gap-3 overflow-y-auto border-r border-slate-800/90 bg-[#0b1120] p-3">
      {/* 3D Molecular Layers */}
      <Section title="3D Scene Layers" icon={<Layers className="h-3.5 w-3.5 text-cyan-400" />}>
        <div className="mb-2">
          <div className="mb-1 flex items-center justify-between text-[10px] text-slate-400">
            <span>Protein Style</span>
            {layers.proteinStyle === 'cartoon' && (
              <span className="flex items-center gap-1.5 text-[9.5px]">
                <span className="text-sky-400">α-Helix</span>
                <span className="text-indigo-400">β-Sheet</span>
              </span>
            )}
          </div>
          <div className="grid grid-cols-3 gap-1">
            {(['cartoon', 'tube', 'off'] as const).map((style) => (
              <ToggleBtn
                key={style}
                active={layers.proteinStyle === style}
                onClick={() => onChangeLayers({ ...layers, proteinStyle: style })}
                label={style === 'cartoon' ? 'Cartoon' : style === 'tube' ? 'Tube' : 'Off'}
              />
            ))}
          </div>
        </div>
        <div className="grid grid-cols-2 gap-1.5">
          <ToggleBtn active={layers.sidechains} onClick={() => toggle('sidechains')} label="Pocket Sticks" />
          <ToggleBtn active={layers.sites} onClick={() => toggle('sites')} label="Water Sites" />
          <ToggleBtn active={layers.siteLabels} onClick={() => toggle('siteLabels')} label="ΔG Labels" />
          <ToggleBtn active={layers.contacts} onClick={() => toggle('contacts')} label="Contact Lines" />
          <ToggleBtn active={layers.gridBox} onClick={() => toggle('gridBox')} label="GIST Box" />
        </div>
      </Section>

      {/* Volumetric GIST Isosurfaces */}
      <Section title="GIST 3D Isosurface" icon={<Waves className="h-3.5 w-3.5 text-cyan-400" />}>
        <select
          value={layers.isoField}
          onChange={(e) => setIsoField(e.target.value as IsoField)}
          className="w-full rounded-lg border border-slate-700/80 bg-slate-900 px-2.5 py-1.5 text-xs text-slate-200 outline-none focus:border-cyan-500"
        >
          {(Object.keys(ISO_PRESETS) as IsoField[]).map((k) => (
            <option key={k} value={k}>
              {ISO_PRESETS[k].label}
            </option>
          ))}
        </select>

        {layers.isoField !== 'none' && (
          <div className="mt-2.5 space-y-2">
            <div>
              <div className="mb-1 flex justify-between text-[11px]">
                <span className="text-slate-400">Isovalue threshold</span>
                <span className="font-mono-num font-semibold text-cyan-300">
                  {layers.isoValue.toFixed(2)}
                </span>
              </div>
              <input
                type="range"
                min={isoSpec.min}
                max={isoSpec.max}
                step={isoSpec.step}
                value={layers.isoValue}
                onChange={(e) =>
                  onChangeLayers({ ...layers, isoValue: parseFloat(e.target.value) })
                }
                className="h-1.5 w-full cursor-pointer accent-cyan-400"
              />
            </div>
            <label className="flex cursor-pointer items-center justify-between text-[11px] text-slate-300">
              <span>Mesh wireframe mode</span>
              <input
                type="checkbox"
                checked={layers.isoWireframe}
                onChange={() => toggle('isoWireframe')}
                className="accent-cyan-400"
              />
            </label>
          </div>
        )}
      </Section>

      {/* WaterMap / PandaDock Displacement Simulator */}
      <Section
        title="Displacement Scorer"
        icon={<Target className="h-3.5 w-3.5 text-purple-400" />}
      >
        <div className="grid grid-cols-2 gap-1.5">
          <ToggleBtn
            active={probe.mode === 'none'}
            onClick={() => onChangeProbe({ ...probe, mode: 'none' })}
            label="None"
            accent="purple"
          />
          {result.sample_ligands.map((lig, idx) => (
            <ToggleBtn
              key={`${lig.name}-${idx}`}
              active={probe.mode === 'ligand' && probe.ligandIndex === idx}
              onClick={() => onShowcaseLigand(idx)}
              label={lig.name.split(' (')[0]}
              accent="purple"
            />
          ))}
          <ToggleBtn
            active={probe.mode === 'custom'}
            onClick={() =>
              onChangeProbe({
                ...probe,
                mode: 'custom',
                center:
                  result.sites[0]?.center ?? [center[0], center[1], center[2]],
              })
            }
            label="3D Probe"
            accent="purple"
          />
        </div>

        {probe.mode === 'ligand' && result.sample_ligands[probe.ligandIndex] && (
          <button
            onClick={() => onInspectLigand(probe.ligandIndex)}
            className="mt-2 flex w-full items-center justify-center gap-1.5 rounded-lg border border-cyan-500/40 bg-cyan-500/15 py-1.5 text-[11px] font-semibold text-cyan-200 transition hover:bg-cyan-500/25"
          >
            Inspect Ligand Interactions (PandaMap)
          </button>
        )}

        {probe.mode === 'custom' && (
          <div className="mt-2.5 space-y-2 rounded-lg border border-purple-500/25 bg-purple-950/20 p-2">
            {/* 1-click Snap to Selected Water */}
            {selectedSite && (
              <button
                onClick={() =>
                  onChangeProbe({
                    ...probe,
                    center: [...selectedSite.center],
                  })
                }
                className="flex w-full items-center justify-center gap-1.5 rounded-md border border-purple-400/40 bg-purple-500/20 py-1 text-[10.5px] font-semibold text-purple-100 transition hover:bg-purple-500/35"
              >
                <Target className="h-3 w-3" />
                Snap Probe to {selectedSite.label} ({selectedSite.delta_g >= 0 ? '+' : ''}
                {selectedSite.delta_g.toFixed(1)})
              </button>
            )}

            {/* R-group size presets */}
            <div>
              <div className="mb-1 text-[9.5px] font-semibold uppercase tracking-wider text-purple-300/80">
                Substituent Presets
              </div>
              <div className="grid grid-cols-4 gap-1">
                {[
                  { label: '-CH₃', r: 2.0 },
                  { label: '-CF₃', r: 2.6 },
                  { label: 'Ph', r: 3.4 },
                  { label: 'Naph', r: 4.2 },
                ].map((preset) => {
                  const active = Math.abs(probe.radius - preset.r) < 0.08;
                  return (
                    <button
                      key={preset.label}
                      onClick={() => onChangeProbe({ ...probe, radius: preset.r })}
                      title={`${preset.label} (R = ${preset.r.toFixed(1)} Å)`}
                      className={`rounded border py-0.5 font-mono-num text-[10px] font-semibold transition ${
                        active
                          ? 'border-purple-400 bg-purple-500/35 text-white'
                          : 'border-purple-500/25 bg-slate-900/70 text-purple-200 hover:border-purple-400/60'
                      }`}
                    >
                      {preset.label}
                    </button>
                  );
                })}
              </div>
            </div>

            {/* Fine X/Y/Z & Radius sliders */}
            <div className="space-y-1">
              {(['X', 'Y', 'Z'] as const).map((axis, idx) => (
                <div key={axis} className="flex items-center gap-2">
                  <span className="w-3 text-[10px] font-bold text-purple-300">{axis}</span>
                  <input
                    type="range"
                    min={center[idx] - 8}
                    max={center[idx] + 8}
                    step={0.2}
                    value={probe.center[idx]}
                    onChange={(e) => {
                      const nextCenter: [number, number, number] = [...probe.center];
                      nextCenter[idx] = parseFloat(e.target.value);
                      onChangeProbe({ ...probe, center: nextCenter });
                    }}
                    className="h-1 flex-1 accent-purple-400"
                  />
                  <span className="w-9 text-right font-mono-num text-[10px] text-slate-300">
                    {probe.center[idx].toFixed(1)}
                  </span>
                </div>
              ))}
              <div className="flex items-center gap-2 pt-0.5">
                <span className="w-3 text-[10px] font-bold text-purple-300">R</span>
                <input
                  type="range"
                  min={1.2}
                  max={4.5}
                  step={0.1}
                  value={probe.radius}
                  onChange={(e) =>
                    onChangeProbe({ ...probe, radius: parseFloat(e.target.value) })
                  }
                  className="h-1 flex-1 accent-purple-400"
                />
                <span className="w-9 text-right font-mono-num text-[10px] text-slate-300">
                  {probe.radius.toFixed(1)}Å
                </span>
              </div>
            </div>
          </div>
        )}

        {displacementScore && probe.mode !== 'none' && (
          <div className="mt-2.5 rounded-lg border border-slate-800 bg-slate-950/90 p-2.5">
            <div className="flex items-baseline justify-between">
              <span className="text-[10px] uppercase tracking-wider text-slate-400">
                Predicted ΔΔG_disp
              </span>
              <span
                className={`font-mono-num text-sm font-bold ${
                  displacementScore.ddg_displacement < -1.0
                    ? 'text-emerald-400'
                    : displacementScore.ddg_displacement > 0.5
                      ? 'text-rose-400'
                      : 'text-amber-300'
                }`}
              >
                {displacementScore.ddg_displacement >= 0 ? '+' : ''}
                {displacementScore.ddg_displacement.toFixed(2)} kcal/mol
              </span>
            </div>
            <div className="mt-1 flex justify-between font-mono-num text-[10px] text-slate-400">
              <span>ΔΔH {displacementScore.ddh_component.toFixed(1)}</span>
              <span>-TΔΔS {displacementScore.neg_tdds_component.toFixed(1)}</span>
              <span>{displacementScore.displaced_sites.length} sites</span>
            </div>
            {displacementScore.displaced_sites.length > 0 && (
              <div className="mt-2 max-h-24 space-y-1 overflow-y-auto border-t border-slate-800/80 pt-1.5">
                {displacementScore.displaced_sites.map((hit) => (
                  <div
                    key={hit.site_id}
                    className="flex items-center justify-between text-[10px]"
                  >
                    <span className="font-semibold text-slate-300">
                      {hit.label}{' '}
                      <span className="font-normal text-slate-500">
                        ({Math.round(hit.overlap_fraction * 100)}%)
                      </span>
                    </span>
                    <span
                      className={`font-mono-num font-semibold ${
                        hit.ddg_contribution < 0 ? 'text-emerald-400' : 'text-rose-400'
                      }`}
                    >
                      {hit.ddg_contribution >= 0 ? '+' : ''}
                      {hit.ddg_contribution.toFixed(2)}
                    </span>
                  </div>
                ))}
              </div>
            )}
          </div>
        )}
      </Section>

      {/* Export Suite (PyMOL, ChimeraX, OpenDX, PandaDock/PandaMap) */}
      <Section
        title="Export & Integrations"
        icon={<Download className="h-3.5 w-3.5 text-emerald-400" />}
      >
        <div className="grid grid-cols-2 gap-1.5">
          <ExportBtn label="PandaDock JSON" onClick={() => triggerExportDownload('pandadock')} highlight />
          <ExportBtn label="PandaMap JSON" onClick={() => triggerExportDownload('pandamap')} highlight />
          <ExportBtn label="PyMOL (.pml)" onClick={() => triggerExportDownload('pymol')} />
          <ExportBtn label="ChimeraX (.cxc)" onClick={() => triggerExportDownload('chimerax')} />
          <ExportBtn label="OpenDX g(O)" onClick={() => triggerExportDownload('dx_go')} />
          <ExportBtn label="OpenDX ΔG" onClick={() => triggerExportDownload('dx_dg')} />
          <ExportBtn label="Sites (.pdb)" onClick={() => triggerExportDownload('sites_pdb')} />
          <ExportBtn label="Table (.csv)" onClick={() => triggerExportDownload('sites_csv')} />
        </div>
        <button
          onClick={() => triggerExportDownload('json')}
          className="mt-1.5 flex w-full items-center justify-center gap-1.5 rounded-lg border border-slate-800 bg-slate-900/70 py-1.5 text-[11px] font-medium text-slate-300 transition hover:border-slate-700 hover:text-white"
        >
          <Box className="h-3 w-3" />
          Full Bundle (rustwater_result.json)
        </button>
      </Section>

      {/* License Note */}
      <div className="mt-auto flex items-center gap-2 rounded-lg border border-slate-800/70 bg-slate-950/60 px-2.5 py-2 text-[10px] text-slate-400">
        <FlaskConical className="h-3.5 w-3.5 shrink-0 text-cyan-400" />
        <span>
          RustWater Engine · <strong className="text-slate-300">Academic &amp; Non-Commercial License</strong>
        </span>
      </div>
    </aside>
  );
};

const Section: React.FC<{
  title: string;
  icon: React.ReactNode;
  children: React.ReactNode;
}> = ({ title, icon, children }) => (
  <div className="rounded-xl border border-slate-800/80 bg-[#0d1425]/90 p-2.5">
    <div className="mb-2 flex items-center gap-1.5">
      {icon}
      <h2 className="text-[11px] font-semibold uppercase tracking-wider text-slate-300">
        {title}
      </h2>
    </div>
    {children}
  </div>
);

const ToggleBtn: React.FC<{
  active: boolean;
  onClick: () => void;
  label: string;
  accent?: 'cyan' | 'purple';
}> = ({ active, onClick, label, accent = 'cyan' }) => {
  const activeClasses =
    accent === 'purple'
      ? 'border-purple-500/60 bg-purple-500/20 text-purple-200'
      : 'border-cyan-500/50 bg-cyan-500/15 text-cyan-200';
  return (
    <button
      onClick={onClick}
      className={`rounded-lg border px-2 py-1.5 text-[11px] font-medium transition ${
        active
          ? activeClasses
          : 'border-slate-800 bg-slate-900/60 text-slate-400 hover:border-slate-700 hover:text-slate-200'
      }`}
    >
      {label}
    </button>
  );
};

const ExportBtn: React.FC<{
  label: string;
  onClick: () => void;
  highlight?: boolean;
}> = ({ label, onClick, highlight }) => (
  <button
    onClick={onClick}
    className={`rounded-lg border px-2 py-1.5 text-[11px] font-medium transition ${
      highlight
        ? 'border-emerald-500/30 bg-emerald-500/10 text-emerald-300 hover:bg-emerald-500/20'
        : 'border-slate-800 bg-slate-900/60 text-slate-300 hover:border-slate-700 hover:bg-slate-800'
    }`}
  >
    {label}
  </button>
);
