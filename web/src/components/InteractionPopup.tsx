import React, { useMemo, useState } from 'react';
import { Crosshair, Droplets, Hexagon, Loader2, Sparkles, X } from 'lucide-react';
import type { HydrationSite, InteractionProfile, TypedInteraction } from '../types';
import { interactionColorHex, siteColorHex } from '../types';

interface InteractionPopupProps {
  profile: InteractionProfile | null;
  loading: boolean;
  site?: HydrationSite | null;
  onClose: () => void;
  onFocus3D: (center: [number, number, number]) => void;
  onHoverInteraction?: (item: TypedInteraction | null) => void;
}

/**
 * Floating PandaMap-powered Interaction Viewpoint popup.
 * Displays an interactive 2D radial interaction diagram (center water/ligand + surrounding typed contacts),
 * category filter pills, and clickable interaction rows synchronized with 3D contact lines.
 */
export const InteractionPopup: React.FC<InteractionPopupProps> = ({
  profile,
  loading,
  site,
  onClose,
  onFocus3D,
  onHoverInteraction,
}) => {
  const [activeCategory, setActiveCategory] = useState<string>('ALL');
  const [hoveredIdx, setHoveredIdx] = useState<number | null>(null);

  const filtered = useMemo(() => {
    if (!profile) return [];
    if (activeCategory === 'ALL') return profile.interactions;
    return profile.interactions.filter((x) => x.category === activeCategory);
  }, [profile, activeCategory]);

  // Unique radial nodes (group up to 12 closest interactions for a clean, legible 2D PandaMap wheel)
  const diagramItems = useMemo(() => filtered.slice(0, 12), [filtered]);

  if (!loading && !profile) return null;

  const isWater = profile?.target_kind === 'water';
  const centerColor =
    isWater && site ? siteColorHex(site.classification) : '#c084fc';

  const svgSize = 250;
  const cx = svgSize / 2;
  const cy = svgSize / 2;
  const ringR = 88;

  return (
    <div className="pointer-events-auto absolute left-3 top-14 z-30 flex max-h-[calc(100%-5.5rem)] w-[356px] flex-col overflow-hidden rounded-2xl border border-cyan-500/35 bg-[#0a1020]/95 shadow-2xl shadow-black/60 backdrop-blur-xl">
      {/* Header */}
      <div className="flex items-center justify-between border-b border-slate-800/90 bg-slate-950/70 px-3.5 py-2.5">
        <div className="flex items-center gap-2 min-w-0">
          <div
            className="flex h-7 w-7 shrink-0 items-center justify-center rounded-lg border"
            style={{
              backgroundColor: `${centerColor}22`,
              borderColor: `${centerColor}66`,
              color: centerColor,
            }}
          >
            {isWater ? <Droplets className="h-3.5 w-3.5" /> : <Hexagon className="h-3.5 w-3.5" />}
          </div>
          <div className="min-w-0">
            <div className="flex items-center gap-1.5">
              <span className="truncate text-xs font-bold text-white">
                {loading ? 'Analyzing interactions...' : profile?.target_label}
              </span>
              {isWater && site && (
                <span
                  className="font-mono-num text-[11px] font-bold"
                  style={{ color: centerColor }}
                >
                  {site.delta_g >= 0 ? `+${site.delta_g.toFixed(2)}` : site.delta_g.toFixed(2)}
                </span>
              )}
            </div>
            <div className="flex items-center gap-1 text-[10px] text-cyan-300/90">
              <Sparkles className="h-2.5 w-2.5" />
              <span>{profile ? `Powered by ${profile.engine}` : 'PandaMap Interaction View'}</span>
            </div>
          </div>
        </div>

        <div className="flex items-center gap-1">
          {profile && (
            <button
              onClick={() => onFocus3D(profile.target_center)}
              title="Zoom 3D camera to this interaction viewpoint"
              className="rounded-lg border border-slate-700/80 bg-slate-900 p-1.5 text-cyan-300 transition hover:border-cyan-500/50 hover:bg-slate-800"
            >
              <Crosshair className="h-3.5 w-3.5" />
            </button>
          )}
          <button
            onClick={onClose}
            title="Close interaction viewpoint"
            className="rounded-lg p-1.5 text-slate-400 transition hover:bg-slate-800 hover:text-white"
          >
            <X className="h-3.5 w-3.5" />
          </button>
        </div>
      </div>

      {loading ? (
        <div className="flex flex-col items-center justify-center gap-2 py-12 text-xs text-slate-400">
          <Loader2 className="h-5 w-5 animate-spin text-cyan-400" />
          Running PandaMap interaction detection...
        </div>
      ) : profile ? (
        <div className="flex min-h-0 flex-1 flex-col overflow-y-auto p-3 space-y-2.5">
          {/* Interactive 2D PandaMap Radial Diagram */}
          <div className="rounded-xl border border-slate-800/80 bg-[#060a14] p-1.5">
            {diagramItems.length === 0 ? (
              <div className="py-8 text-center text-[11px] text-slate-500">
                No interactions within cutoff for this filter.
              </div>
            ) : (
              <svg viewBox={`0 0 ${svgSize} ${svgSize}`} className="mx-auto h-[225px] w-full select-none">
                {/* Subtle radial distance guides */}
                <circle
                  cx={cx}
                  cy={cy}
                  r={ringR * 0.55}
                  fill="none"
                  stroke="rgba(148,163,184,0.09)"
                  strokeDasharray="2 3"
                />
                <circle
                  cx={cx}
                  cy={cy}
                  r={ringR}
                  fill="none"
                  stroke="rgba(148,163,184,0.12)"
                  strokeDasharray="3 4"
                />

                {/* Interaction edges + residue nodes */}
                {diagramItems.map((item, idx) => {
                  const angle = (idx / diagramItems.length) * Math.PI * 2 - Math.PI / 2;
                  const nx = cx + Math.cos(angle) * ringR;
                  const ny = cy + Math.sin(angle) * ringR;
                  const mx = cx + Math.cos(angle) * (ringR * 0.54);
                  const my = cy + Math.sin(angle) * (ringR * 0.54);
                  const col = interactionColorHex(item.interaction_type);
                  const isHov = hoveredIdx === idx;
                  const isWaterBridge = item.interaction_type === 'water_bridges';
                  const nodeLabel = isWaterBridge
                    ? item.residue_name
                    : `${item.residue_name}${item.residue_number}`;

                  return (
                    <g
                      key={`${item.interaction_type}-${item.residue_number}-${item.protein_atom}-${idx}`}
                      onMouseEnter={() => {
                        setHoveredIdx(idx);
                        onHoverInteraction?.(item);
                      }}
                      onMouseLeave={() => {
                        setHoveredIdx(null);
                        onHoverInteraction?.(null);
                      }}
                      className="cursor-pointer"
                    >
                      <line
                        x1={cx}
                        y1={cy}
                        x2={nx}
                        y2={ny}
                        stroke={col}
                        strokeWidth={isHov ? 2.6 : 1.5}
                        strokeDasharray={
                          item.interaction_type === 'hydrogen_bonds' || isWaterBridge
                            ? '4 2.5'
                            : item.interaction_type === 'hydrophobic'
                              ? '2 2.5'
                              : undefined
                        }
                        strokeOpacity={isHov ? 1 : 0.78}
                      />
                      {/* Distance pill along edge */}
                      <rect
                        x={mx - 14}
                        y={my - 6.5}
                        width={28}
                        height={13}
                        rx={6}
                        fill="#0a1020"
                        stroke={`${col}80`}
                        strokeWidth={0.8}
                      />
                      <text
                        x={mx}
                        y={my + 3}
                        textAnchor="middle"
                        fill={col}
                        fontSize="7.5"
                        fontWeight={600}
                        className="font-mono-num"
                      >
                        {item.distance.toFixed(1)}Å
                      </text>

                      {/* Residue / Water node */}
                      <circle
                        cx={nx}
                        cy={ny}
                        r={isHov ? 20 : 17.5}
                        fill="#0f172a"
                        stroke={col}
                        strokeWidth={isHov ? 2.2 : 1.4}
                      />
                      <text
                        x={nx}
                        y={ny - 1}
                        textAnchor="middle"
                        fill="#f8fafc"
                        fontSize="7.5"
                        fontWeight={700}
                      >
                        {nodeLabel.slice(0, 7)}
                      </text>
                      <text
                        x={nx}
                        y={ny + 8}
                        textAnchor="middle"
                        fill="#94a3b8"
                        fontSize="6.5"
                        className="font-mono-num"
                      >
                        {item.protein_atom || 'O'}
                      </text>
                    </g>
                  );
                })}

                {/* Center target node (Water or Ligand) */}
                <circle
                  cx={cx}
                  cy={cy}
                  r={24}
                  fill={`${centerColor}28`}
                  stroke={centerColor}
                  strokeWidth={2.2}
                />
                <circle cx={cx} cy={cy} r={18} fill="#0b1120" />
                <text
                  x={cx}
                  y={cy - 1}
                  textAnchor="middle"
                  fill="#ffffff"
                  fontSize="9"
                  fontWeight={800}
                >
                  {profile.target_label.slice(0, 9)}
                </text>
                <text
                  x={cx}
                  y={cy + 9}
                  textAnchor="middle"
                  fill={centerColor}
                  fontSize="7"
                  fontWeight={600}
                >
                  {isWater ? 'H₂O' : 'LIGAND'}
                </text>
              </svg>
            )}
          </div>

          {/* Interaction Type Summary & Filter Pills */}
          <div className="flex flex-wrap gap-1">
            <button
              onClick={() => setActiveCategory('ALL')}
              className={`rounded-md border px-2 py-0.5 text-[10px] font-semibold transition ${
                activeCategory === 'ALL'
                  ? 'border-cyan-400/60 bg-cyan-500/20 text-cyan-200'
                  : 'border-slate-800 bg-slate-900 text-slate-400 hover:text-slate-200'
              }`}
            >
              All ({profile.n_interactions})
            </button>
            {Object.entries(profile.by_type).map(([cat, count]) => {
              const sample = profile.interactions.find((x) => x.category === cat);
              const col = interactionColorHex(sample?.interaction_type ?? '');
              const active = activeCategory === cat;
              return (
                <button
                  key={cat}
                  onClick={() => setActiveCategory(active ? 'ALL' : cat)}
                  style={{
                    borderColor: active ? col : `${col}44`,
                    backgroundColor: active ? `${col}28` : `${col}12`,
                    color: col,
                  }}
                  className="rounded-md border px-2 py-0.5 text-[10px] font-semibold transition"
                >
                  {cat} ({count})
                </button>
              );
            })}
          </div>

          {/* Typed Interaction List */}
          <div className="max-h-40 space-y-1 overflow-y-auto pr-0.5">
            {filtered.map((item, idx) => {
              const col = interactionColorHex(item.interaction_type);
              const isWaterBridge = item.interaction_type === 'water_bridges';
              return (
                <div
                  key={`row-${idx}`}
                  onMouseEnter={() => {
                    setHoveredIdx(idx < 12 ? idx : null);
                    onHoverInteraction?.(item);
                  }}
                  onMouseLeave={() => {
                    setHoveredIdx(null);
                    onHoverInteraction?.(null);
                  }}
                  className="flex items-center justify-between rounded-lg border border-slate-800/70 bg-slate-950/60 px-2.5 py-1.5 text-[10.5px] transition hover:border-slate-700 hover:bg-slate-900/90"
                >
                  <div className="flex items-center gap-2 min-w-0">
                    <span
                      className="h-2 w-2 shrink-0 rounded-full"
                      style={{ backgroundColor: col }}
                    />
                    <span className="font-mono-num font-bold text-slate-100">
                      {isWaterBridge
                        ? item.residue_name
                        : `${item.residue_name}${item.residue_number}:${item.protein_atom}`}
                    </span>
                    <span className="truncate text-[10px] text-slate-400">
                      ↔ {item.target_atom}
                    </span>
                  </div>
                  <div className="flex items-center gap-2 shrink-0">
                    <span
                      className="rounded px-1.5 py-0.5 text-[9.5px] font-semibold"
                      style={{ backgroundColor: `${col}1d`, color: col }}
                    >
                      {item.category}
                    </span>
                    <span className="font-mono-num text-[10.5px] font-semibold text-slate-200">
                      {item.distance.toFixed(2)} Å
                    </span>
                  </div>
                </div>
              );
            })}
          </div>
        </div>
      ) : null}
    </div>
  );
};
