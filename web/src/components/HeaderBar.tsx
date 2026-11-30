import React from 'react';
import {
  Activity,
  ArrowLeft,
  BookOpen,
  Droplets,
  Flame,
  FolderOpen,
  Play,
  ShieldCheck,
  Sparkles,
} from 'lucide-react';
import type { RunSummary } from '../types';
import { IS_STATIC_DEMO } from '../api';

interface HeaderBarProps {
  summary: RunSummary | null;
  busy: boolean;
  onOpenRunModal: () => void;
  onRunQuickDemo: () => void;
  onOpenGuide: () => void;
}

export const HeaderBar: React.FC<HeaderBarProps> = ({
  summary,
  busy,
  onOpenRunModal,
  onRunQuickDemo,
  onOpenGuide,
}) => {
  return (
    <header className="flex h-14 shrink-0 items-center justify-between border-b border-slate-800/90 bg-[#0a0f1d] px-4">
      {/* Brand + System */}
      <div className="flex items-center gap-3 min-w-0">
        {IS_STATIC_DEMO && (
          <a
            href="../"
            title="Back to RustWater documentation & landing page"
            className="flex items-center gap-1 rounded-lg border border-slate-700/80 bg-slate-900 px-2 py-1 text-[11px] font-medium text-slate-300 transition hover:border-cyan-500/50 hover:text-cyan-200"
          >
            <ArrowLeft className="h-3 w-3" />
            Docs
          </a>
        )}
        <div className="flex h-8 w-8 shrink-0 items-center justify-center rounded-lg bg-gradient-to-br from-cyan-500 to-blue-600 shadow-lg shadow-cyan-500/20">
          <Droplets className="h-4.5 w-4.5 text-white" />
        </div>
        <div className="min-w-0">
          <div className="flex items-center gap-2">
            <h1 className="text-sm font-bold tracking-tight text-white">RustWater</h1>
            <span className="rounded border border-cyan-500/30 bg-cyan-500/10 px-1.5 py-0.5 text-[10px] font-semibold text-cyan-300">
              GIST · R³×SO(3)
            </span>
            <span
              title="Academic and Non-Commercial Use License — see LICENSE"
              className="hidden items-center gap-1 rounded border border-slate-700/80 bg-slate-800/70 px-1.5 py-0.5 text-[10px] font-medium text-slate-300 lg:inline-flex"
            >
              <ShieldCheck className="h-3 w-3 text-emerald-400" />
              Academic / Non-Commercial
            </span>
          </div>
          {summary && (
            <p className="truncate text-[11px] text-slate-400">{summary.system_name}</p>
          )}
        </div>
      </div>

      {/* Live KPI Telemetry */}
      {summary && (
        <div className="hidden items-center gap-2 xl:flex">
          <KpiPill
            icon={<Flame className="h-3.5 w-3.5 text-rose-400" />}
            label="Unhappy"
            value={`${summary.n_unhappy}`}
            accent="text-rose-400"
          />
          <KpiPill
            icon={<Sparkles className="h-3.5 w-3.5 text-emerald-400" />}
            label="Happy"
            value={`${summary.n_happy}`}
            accent="text-emerald-400"
          />
          <KpiPill
            icon={<Activity className="h-3.5 w-3.5 text-cyan-400" />}
            label="Throughput"
            value={`${summary.frames_per_sec.toFixed(0)} fr/s`}
            accent="text-cyan-300"
          />
          <div className="rounded-lg border border-slate-800 bg-slate-900/70 px-2.5 py-1 text-[11px] text-slate-400">
            <span className="font-mono-num text-slate-200">{summary.frames_analyzed}</span> fr ·{' '}
            <span className="text-slate-200">{summary.water_model}</span> ·{' '}
            <span className="font-mono-num text-slate-200">{summary.temperature_k.toFixed(0)} K</span>
            {summary.auto_aligned && (
              <>
                {' · '}
                <span className="text-emerald-300" title="Automatic Kabsch pocket alignment">
                  Aligned ({(summary.mean_pocket_rmsd_a ?? 0).toFixed(2)} Å)
                </span>
              </>
            )}
          </div>
        </div>
      )}

      {/* Primary Actions */}
      <div className="flex items-center gap-2">
        <button
          onClick={onOpenGuide}
          title="What do ΔG, ΔH, -TΔS, g(O), and ΔΔG_disp mean?"
          className="flex items-center gap-1.5 rounded-lg border border-slate-700/80 bg-slate-900 px-2.5 py-1.5 text-xs font-medium text-slate-200 transition hover:border-cyan-500/50 hover:bg-slate-800 hover:text-cyan-200"
        >
          <BookOpen className="h-3.5 w-3.5 text-cyan-400" />
          Guide
        </button>
        <button
          onClick={onRunQuickDemo}
          disabled={busy}
          className="flex items-center gap-1.5 rounded-lg border border-slate-700/80 bg-slate-900 px-3 py-1.5 text-xs font-medium text-slate-200 transition hover:border-slate-600 hover:bg-slate-800 disabled:opacity-50"
        >
          <Play className="h-3.5 w-3.5 text-cyan-400" />
          KRAS G12D Demo
        </button>
        <button
          onClick={onOpenRunModal}
          disabled={busy}
          className="flex items-center gap-1.5 rounded-lg bg-cyan-500 px-3 py-1.5 text-xs font-semibold text-slate-950 shadow-md shadow-cyan-500/20 transition hover:bg-cyan-400 disabled:opacity-50"
        >
          <FolderOpen className="h-3.5 w-3.5" />
          Run / Load MD
        </button>
      </div>
    </header>
  );
};

const KpiPill: React.FC<{
  icon: React.ReactNode;
  label: string;
  value: string;
  accent: string;
}> = ({ icon, label, value, accent }) => (
  <div className="flex items-center gap-1.5 rounded-lg border border-slate-800 bg-slate-900/70 px-2.5 py-1">
    {icon}
    <span className="text-[11px] text-slate-400">{label}</span>
    <span className={`font-mono-num text-xs font-bold ${accent}`}>{value}</span>
  </div>
);
