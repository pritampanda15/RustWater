import React from 'react';
import { Atom, Lightbulb, Link2, Sparkles } from 'lucide-react';
import type { HydrationSite } from '../types';
import { siteBadgeLabel, siteColorHex } from '../types';

interface SiteInspectorProps {
  site: HydrationSite | null;
  onOpenInteractions?: (siteId: number) => void;
}

export const SiteInspector: React.FC<SiteInspectorProps> = ({ site, onOpenInteractions }) => {
  if (!site) {
    return (
      <div className="flex flex-col items-center justify-center rounded-xl border border-slate-800/80 bg-[#0b1120] p-6 text-center text-xs text-slate-400">
        <Atom className="mb-2 h-6 w-6 text-slate-600" />
        Click any hydration sphere in 3D or in the table below to inspect its IFST enthalpy/entropy decomposition.
      </div>
    );
  }

  const color = siteColorHex(site.classification);

  return (
    <div className="rounded-xl border border-slate-800/80 bg-[#0b1120] p-3">
      {/* Header row */}
      <div className="flex items-start justify-between gap-2">
        <div>
          <div className="flex items-center gap-2">
            <span
              className="h-3 w-3 rounded-full"
              style={{ backgroundColor: color, boxShadow: `0 0 10px ${color}` }}
            />
            <h3 className="text-base font-bold text-white">{site.label}</h3>
            <span
              className="rounded-full px-2 py-0.5 text-[10px] font-semibold"
              style={{
                backgroundColor: `${color}20`,
                color,
                border: `1px solid ${color}55`,
              }}
            >
              {siteBadgeLabel(site.classification)}
            </span>
          </div>
          <div className="mt-1 font-mono-num text-[10px] text-slate-500">
            ({site.center[0].toFixed(2)}, {site.center[1].toFixed(2)}, {site.center[2].toFixed(2)}) Å ·
            Occ {(site.occupancy * 100).toFixed(0)}% · g(O) {site.peak_g_o.toFixed(1)}×
          </div>
        </div>

        <div className="text-right">
          <div className="text-[10px] uppercase tracking-wider text-slate-500">Excess ΔG</div>
          <div className="font-mono-num text-lg font-extrabold" style={{ color }}>
            {site.delta_g >= 0 ? '+' : ''}
            {site.delta_g.toFixed(2)}
            {typeof site.delta_g_err === 'number' && site.delta_g_err > 0.005 && (
              <span className="ml-1 text-[10.5px] font-medium text-slate-400">
                ±{site.delta_g_err.toFixed(2)}
              </span>
            )}
          </div>
          <div className="font-mono-num text-[9.5px] text-slate-500">kcal/mol</div>
        </div>
      </div>

      {/* IFST Thermodynamic Decomposition Grid */}
      <div className="mt-3 grid grid-cols-2 gap-2">
        <MetricBox
          label="Enthalpy ΔH"
          value={
            typeof site.delta_h_err === 'number' && site.delta_h_err > 0.005
              ? `${fmtSigned(site.delta_h)} ±${site.delta_h_err.toFixed(2)}`
              : fmtSigned(site.delta_h)
          }
          sub={`Esw ${fmtSigned(site.e_sw)} · ΔEww ${fmtSigned(site.de_ww)}`}
          accent={site.delta_h > 0 ? 'text-rose-300' : 'text-emerald-300'}
        />
        <MetricBox
          label="Entropy -TΔS"
          value={`+${site.neg_tds_total.toFixed(2)}`}
          sub={`R³ ${site.neg_tds_trans.toFixed(2)} · SO(3) ${site.neg_tds_orient.toFixed(2)}`}
          accent="text-purple-300"
        />
      </div>

      {/* Micro-environment stats */}
      <div className="mt-2 grid grid-cols-3 gap-1.5 text-center">
        <MiniStat label="Prot H-Bonds" value={site.hbonds_protein.toFixed(1)} />
        <MiniStat label="Water H-Bonds" value={site.hbonds_water.toFixed(1)} />
        <MiniStat label="Burial / Encl." value={`${Math.round(site.enclosure * 100)}%`} />
      </div>

      {/* Medicinal Chemistry Recommendation */}
      <div className="mt-2.5 flex items-start gap-2 rounded-lg border border-slate-800 bg-slate-950/75 p-2 text-[11px] leading-relaxed text-slate-300">
        <Lightbulb className="mt-0.5 h-3.5 w-3.5 shrink-0 text-amber-400" />
        <span>{site.recommendation}</span>
      </div>

      {/* PandaMap Interaction Viewpoint Trigger */}
      {onOpenInteractions && (
        <button
          onClick={() => onOpenInteractions(site.id)}
          className="mt-2.5 flex w-full items-center justify-center gap-1.5 rounded-lg border border-cyan-500/40 bg-cyan-500/15 py-1.5 text-[11px] font-semibold text-cyan-200 transition hover:bg-cyan-500/25"
        >
          <Sparkles className="h-3.5 w-3.5" />
          Open Interaction Viewpoint (PandaMap)
        </button>
      )}

      {/* Enclosing Pocket Residues */}
      {site.nearby_residues.length > 0 && (
        <div className="mt-2.5">
          <div className="mb-1 flex items-center gap-1 text-[10px] font-semibold uppercase tracking-wider text-slate-500">
            <Link2 className="h-3 w-3" />
            Enclosing Binding-Site Residues
          </div>
          <div className="flex flex-wrap gap-1">
            {site.nearby_residues.map((r, i) => (
              <span
                key={`${r.chain_id}-${r.res_seq}-${i}`}
                className={`inline-flex items-center gap-1 rounded-md border px-1.5 py-0.5 font-mono-num text-[10px] ${
                  r.is_polar
                    ? 'border-cyan-500/30 bg-cyan-500/10 text-cyan-200'
                    : 'border-amber-500/25 bg-amber-500/10 text-amber-200'
                }`}
              >
                {r.res_name}
                {r.res_seq}:{r.atom_name}
                <span className="text-slate-400">{r.distance.toFixed(1)}Å</span>
              </span>
            ))}
          </div>
        </div>
      )}
    </div>
  );
};

const MetricBox: React.FC<{
  label: string;
  value: string;
  sub: string;
  accent: string;
}> = ({ label, value, sub, accent }) => (
  <div className="rounded-lg border border-slate-800/80 bg-slate-950/60 px-2.5 py-2">
    <div className="text-[10px] text-slate-400">{label}</div>
    <div className={`font-mono-num text-sm font-bold ${accent}`}>{value}</div>
    <div className="mt-0.5 truncate font-mono-num text-[9.5px] text-slate-500">{sub}</div>
  </div>
);

const MiniStat: React.FC<{ label: string; value: string }> = ({ label, value }) => (
  <div className="rounded-lg border border-slate-800/60 bg-slate-950/40 py-1.5">
    <div className="font-mono-num text-xs font-bold text-slate-200">{value}</div>
    <div className="text-[9.5px] text-slate-500">{label}</div>
  </div>
);

function fmtSigned(v: number): string {
  return `${v >= 0 ? '+' : ''}${v.toFixed(2)}`;
}
