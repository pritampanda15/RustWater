import React, { useMemo } from 'react';
import type { HydrationSite } from '../types';
import { siteColorHex } from '../types';

interface ThermoScatterProps {
  sites: HydrationSite[];
  selectedSiteId: number | null;
  onSelectSite: (id: number) => void;
}

/**
 * Interactive ΔH vs -TΔS thermodynamic phase diagram with diagonal iso-ΔG contour lines.
 * Synchronized bidirectionally with the 3D WebGL viewport and sites table.
 */
export const ThermoScatter: React.FC<ThermoScatterProps> = ({
  sites,
  selectedSiteId,
  onSelectSite,
}) => {
  const width = 340;
  const height = 205;
  const pad = { top: 14, right: 16, bottom: 30, left: 40 };
  const plotW = width - pad.left - pad.right;
  const plotH = height - pad.top - pad.bottom;

  const { xMin, xMax, yMin, yMax } = useMemo(() => {
    if (sites.length === 0) {
      return { xMin: -10, xMax: 10, yMin: 0, yMax: 6 };
    }
    let minH = Math.min(...sites.map((s) => s.delta_h), -4);
    let maxH = Math.max(...sites.map((s) => s.delta_h), 6);
    let maxS = Math.max(...sites.map((s) => s.neg_tds_total), 4.5);
    const spanH = Math.max(4, maxH - minH);
    minH = Math.floor(minH - spanH * 0.12);
    maxH = Math.ceil(maxH + spanH * 0.12);
    maxS = Math.ceil((maxS + 0.8) * 10) / 10;
    return { xMin: minH, xMax: maxH, yMin: 0, yMax: maxS };
  }, [sites]);

  const toX = (dh: number) => pad.left + ((dh - xMin) / (xMax - xMin)) * plotW;
  const toY = (tds: number) => pad.top + plotH - ((tds - yMin) / (yMax - yMin)) * plotH;

  // Iso-ΔG lines: ΔH + (-TΔS) = C  =>  (-TΔS) = C - ΔH
  const isoLines = [-2, 0, 2, 5];

  return (
    <div className="rounded-xl border border-slate-800/80 bg-[#0b1120] p-2.5">
      <div className="mb-1 flex items-center justify-between px-1">
        <span className="text-[11px] font-semibold tracking-wide text-slate-300">
          Enthalpy–Entropy Phase Map
        </span>
        <span className="font-mono-num text-[10px] text-slate-500">ΔG = ΔH + (-TΔS)</span>
      </div>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        className="w-full select-none overflow-visible"
      >
        <defs>
          <clipPath id="thermo-plot-clip">
            <rect x={pad.left} y={pad.top} width={plotW} height={plotH} />
          </clipPath>
        </defs>

        {/* Plot background */}
        <rect
          x={pad.left}
          y={pad.top}
          width={plotW}
          height={plotH}
          rx={4}
          fill="#070b14"
          stroke="rgba(148,163,184,0.16)"
        />

        {/* Zero enthalpy vertical reference */}
        {xMin < 0 && xMax > 0 && (
          <line
            x1={toX(0)}
            y1={pad.top}
            x2={toX(0)}
            y2={pad.top + plotH}
            stroke="rgba(148,163,184,0.22)"
            strokeDasharray="3 3"
          />
        )}

        {/* Diagonal iso-ΔG contours */}
        <g clipPath="url(#thermo-plot-clip)">
          {isoLines.map((c) => {
            const x1 = xMin;
            const y1 = c - x1;
            const x2 = xMax;
            const y2 = c - x2;
            const stroke =
              c === 0
                ? 'rgba(248,250,252,0.32)'
                : c > 0
                  ? 'rgba(244,63,94,0.24)'
                  : 'rgba(16,185,129,0.26)';
            return (
              <line
                key={c}
                x1={toX(x1)}
                y1={toY(y1)}
                x2={toX(x2)}
                y2={toY(y2)}
                stroke={stroke}
                strokeWidth={c === 0 ? 1.2 : 1}
                strokeDasharray={c === 0 ? '4 2' : '2 3'}
              />
            );
          })}
        </g>

        {/* Axis labels */}
        <text
          x={pad.left + plotW / 2}
          y={height - 5}
          textAnchor="middle"
          fill="#94a3b8"
          fontSize="10"
        >
          Excess Enthalpy ΔH (kcal/mol)
        </text>
        <text
          x={11}
          y={pad.top + plotH / 2}
          textAnchor="middle"
          fill="#94a3b8"
          fontSize="10"
          transform={`rotate(-90, 11, ${pad.top + plotH / 2})`}
        >
          -TΔS (kcal/mol)
        </text>

        {/* X ticks */}
        {[xMin, Math.round((xMin + xMax) / 2), xMax].map((v) => (
          <text
            key={`x-${v}`}
            x={toX(v)}
            y={pad.top + plotH + 12}
            textAnchor="middle"
            fill="#64748b"
            fontSize="9"
            className="font-mono-num"
          >
            {v > 0 ? `+${v}` : v}
          </text>
        ))}

        {/* Y ticks */}
        {[0, Number((yMax / 2).toFixed(1)), yMax].map((v) => (
          <text
            key={`y-${v}`}
            x={pad.left - 5}
            y={toY(v) + 3}
            textAnchor="end"
            fill="#64748b"
            fontSize="9"
            className="font-mono-num"
          >
            {v.toFixed(1)}
          </text>
        ))}

        {/* Interactive hydration site points */}
        {sites.map((s) => {
          const cx = toX(s.delta_h);
          const cy = toY(s.neg_tds_total);
          const selected = s.id === selectedSiteId;
          const color = siteColorHex(s.classification);
          const r = 4.2 + s.occupancy * 2.8;
          return (
            <g
              key={s.id}
              onClick={() => onSelectSite(s.id)}
              className="cursor-pointer"
            >
              {selected && (
                <circle
                  cx={cx}
                  cy={cy}
                  r={r + 4.5}
                  fill="none"
                  stroke="#22d3ee"
                  strokeWidth={1.6}
                />
              )}
              <circle
                cx={cx}
                cy={cy}
                r={r}
                fill={color}
                fillOpacity={0.85}
                stroke={selected ? '#ffffff' : '#0f172a'}
                strokeWidth={selected ? 1.5 : 1}
              >
                <title>
                  {`${s.label}: ΔG=${s.delta_g >= 0 ? '+' : ''}${s.delta_g.toFixed(2)}, ΔH=${s.delta_h >= 0 ? '+' : ''}${s.delta_h.toFixed(2)}, -TΔS=+${s.neg_tds_total.toFixed(2)} kcal/mol`}
                </title>
              </circle>
              <text
                x={cx + r + 2}
                y={cy + 3}
                fill={selected ? '#e0f2fe' : '#cbd5e1'}
                fontSize="8.5"
                fontWeight={selected ? 700 : 500}
              >
                {s.label}
              </text>
            </g>
          );
        })}
      </svg>
    </div>
  );
};
