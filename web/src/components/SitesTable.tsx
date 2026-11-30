import React, { useMemo, useState } from 'react';
import type { HydrationSite, SiteClassification } from '../types';
import { siteColorHex } from '../types';

interface SitesTableProps {
  sites: HydrationSite[];
  selectedSiteId: number | null;
  onSelectSite: (id: number) => void;
}

type Filter = 'all' | SiteClassification;

export const SitesTable: React.FC<SitesTableProps> = ({
  sites,
  selectedSiteId,
  onSelectSite,
}) => {
  const [filter, setFilter] = useState<Filter>('all');

  const filtered = useMemo(() => {
    if (filter === 'all') return sites;
    return sites.filter((s) => s.classification === filter);
  }, [sites, filter]);

  return (
    <div className="flex min-h-[210px] flex-1 flex-col rounded-xl border border-slate-800/80 bg-[#0b1120]">
      <div className="flex items-center justify-between border-b border-slate-800/80 px-2.5 py-2">
        <span className="text-[11px] font-semibold text-slate-300">
          Hydration Sites ({filtered.length})
        </span>
        <div className="flex gap-1">
          {(['all', 'unhappy', 'marginal', 'happy'] as Filter[]).map((f) => (
            <button
              key={f}
              onClick={() => setFilter(f)}
              className={`rounded-md px-1.5 py-0.5 text-[10px] font-medium capitalize transition ${
                filter === f
                  ? 'bg-cyan-500/20 text-cyan-200'
                  : 'text-slate-400 hover:bg-slate-800 hover:text-slate-200'
              }`}
            >
              {f}
            </button>
          ))}
        </div>
      </div>

      <div className="min-h-0 flex-1 overflow-y-auto">
        <table className="w-full text-left text-[11px]">
          <thead className="sticky top-0 bg-[#0b1120] text-[10px] uppercase tracking-wider text-slate-500">
            <tr className="border-b border-slate-800/70">
              <th className="px-2.5 py-1.5">Site</th>
              <th className="px-1.5 py-1.5 text-right">Occ</th>
              <th className="px-1.5 py-1.5 text-right">ΔG</th>
              <th className="px-1.5 py-1.5 text-right">ΔH</th>
              <th className="px-1.5 py-1.5 text-right">-TΔS</th>
              <th className="px-2 py-1.5">Anchor</th>
            </tr>
          </thead>
          <tbody>
            {filtered.map((s) => {
              const selected = s.id === selectedSiteId;
              const color = siteColorHex(s.classification);
              const anchor = s.nearby_residues[0]
                ? `${s.nearby_residues[0].res_name}${s.nearby_residues[0].res_seq}`
                : '-';
              return (
                <tr
                  key={s.id}
                  onClick={() => onSelectSite(s.id)}
                  className={`cursor-pointer border-b border-slate-800/40 transition ${
                    selected
                      ? 'bg-cyan-500/15 text-white'
                      : 'text-slate-300 hover:bg-slate-800/50'
                  }`}
                >
                  <td className="px-2.5 py-1.5 font-semibold">
                    <span className="inline-flex items-center gap-1.5">
                      <span
                        className="h-2 w-2 rounded-full"
                        style={{ backgroundColor: color }}
                      />
                      {s.label}
                    </span>
                  </td>
                  <td className="px-1.5 py-1.5 text-right font-mono-num text-slate-400">
                    {(s.occupancy * 100).toFixed(0)}%
                  </td>
                  <td
                    className="px-1.5 py-1.5 text-right font-mono-num font-bold"
                    style={{ color }}
                  >
                    {s.delta_g >= 0 ? '+' : ''}
                    {s.delta_g.toFixed(2)}
                  </td>
                  <td className="px-1.5 py-1.5 text-right font-mono-num text-slate-300">
                    {s.delta_h >= 0 ? '+' : ''}
                    {s.delta_h.toFixed(1)}
                  </td>
                  <td className="px-1.5 py-1.5 text-right font-mono-num text-purple-300">
                    +{s.neg_tds_total.toFixed(1)}
                  </td>
                  <td className="px-2 py-1.5 font-mono-num text-[10px] text-slate-400">
                    {anchor}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
    </div>
  );
};
