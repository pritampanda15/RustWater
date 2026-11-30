import React from 'react';
import { BookOpen, Compass, Droplets, Flame, Sparkles, Target, X } from 'lucide-react';

interface GuideModalProps {
  open: boolean;
  onClose: () => void;
}

/**
 * In-app Thermodynamics & Lead-Optimization Field Guide explaining every GIST / IFST metric,
 * classification threshold, and medicinal-chemistry decision rule.
 */
export const GuideModal: React.FC<GuideModalProps> = ({ open, onClose }) => {
  if (!open) return null;

  return (
    <div className="fixed inset-0 z-50 flex items-center justify-center bg-slate-950/80 p-4 backdrop-blur-sm">
      <div className="flex max-h-[88vh] w-full max-w-3xl flex-col overflow-hidden rounded-2xl border border-slate-700/80 bg-[#0c1324] shadow-2xl">
        {/* Header */}
        <div className="flex items-center justify-between border-b border-slate-800 bg-slate-950/70 px-5 py-3.5">
          <div className="flex items-center gap-2.5">
            <div className="flex h-8 w-8 items-center justify-center rounded-lg bg-cyan-500/15 text-cyan-300 ring-1 ring-cyan-500/30">
              <BookOpen className="h-4 w-4" />
            </div>
            <div>
              <h2 className="text-sm font-bold text-white">
                RustWater Hydration Thermodynamics Guide (GIST / IFST)
              </h2>
              <p className="text-[11px] text-slate-400">
                How to read every value in RustWater and turn hydration maps into lead-optimization decisions
              </p>
            </div>
          </div>
          <button
            onClick={onClose}
            className="rounded-lg p-1.5 text-slate-400 hover:bg-slate-800 hover:text-white"
          >
            <X className="h-4 w-4" />
          </button>
        </div>

        {/* Scrollable Content */}
        <div className="space-y-4 overflow-y-auto p-5 text-xs leading-relaxed text-slate-300">
          {/* Master Equation */}
          <div className="rounded-xl border border-cyan-500/25 bg-cyan-950/20 p-3.5">
            <div className="text-[10px] font-bold uppercase tracking-wider text-cyan-300">
              Core Free-Energy Equation (relative to bulk water = 0.0 kcal/mol)
            </div>
            <div className="mt-1.5 font-mono-num text-sm font-bold text-white">
              ΔG = ΔH + (-TΔS) = (E_sw + ΔE_ww) + (-TΔS_trans - TΔS_orient)
            </div>
            <p className="mt-1.5 text-[11px] text-slate-300">
              Every binding-site water is compared against bulk solvent. <strong className="text-rose-300">Positive ΔG</strong> means the water is thermodynamically <em>unhappy</em> (higher energy or lower entropy than bulk), so displacing it with a ligand releases it into bulk and <strong>gains binding affinity</strong>. <strong className="text-emerald-300">Negative ΔG</strong> means the water is <em>happy</em> (more stable than bulk) and should generally be <strong>preserved or bridged</strong>.
            </p>
          </div>

          {/* Color Classification Cards */}
          <div>
            <h3 className="mb-2 flex items-center gap-1.5 text-xs font-bold uppercase tracking-wider text-slate-200">
              <Flame className="h-3.5 w-3.5 text-rose-400" />
              Hydration Site Classifications
            </h3>
            <div className="grid grid-cols-1 gap-2 sm:grid-cols-2">
              <ClassCard
                color="#f43f5e"
                title="Unhappy (Displace!)"
                range="ΔG ≥ +1.5 kcal/mol"
                desc="Frustrated or trapped water (few H-bonds, hydrophobic pocket, or tight confinement). Highest-leverage target: extend a lipophilic or shape-complementary substituent here."
              />
              <ClassCard
                color="#f59e0b"
                title="Marginal (Displaceable)"
                range="0.0 ≤ ΔG < +1.5 kcal/mol"
                desc="Mildly unfavorable or enthalpy–entropy compensating. Displaceable for modest affinity gain if the ligand preserves any polar H-bond it made."
              />
              <ClassCard
                color="#94a3b8"
                title="Bulk-like / Neutral"
                range="-1.0 ≤ ΔG < 0.0 kcal/mol"
                desc="Thermodynamically similar to bulk solvent. Low energetic gain or penalty upon displacement."
              />
              <ClassCard
                color="#10b981"
                title="Happy (Keep / Bridge)"
                range="ΔG < -1.0 kcal/mol"
                desc="Strongly stabilized by protein H-bonds or salt bridges (e.g. KRAS G12D Asp12/Glu62). Preserve as a bridging water or replace with a polar bioisostere matching its exact H-bond geometry."
              />
            </div>
          </div>

          {/* Metric Dictionary */}
          <div>
            <h3 className="mb-2 flex items-center gap-1.5 text-xs font-bold uppercase tracking-wider text-slate-200">
              <Droplets className="h-3.5 w-3.5 text-cyan-400" />
              What Every Number Means
            </h3>
            <div className="overflow-hidden rounded-xl border border-slate-800">
              <table className="w-full text-left text-[11px]">
                <thead className="bg-slate-950/80 text-[10px] uppercase tracking-wider text-slate-400">
                  <tr>
                    <th className="px-3 py-2">Metric</th>
                    <th className="px-3 py-2">Units / Sign</th>
                    <th className="px-3 py-2">Physical Meaning &amp; Interpretation</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-slate-800/70 bg-slate-950/30">
                  <MetricRow
                    name="ΔG (Excess Free Energy)"
                    unit="kcal/mol"
                    desc="Total thermodynamic stability relative to bulk water. Positive (+) = unhappy/displace; Negative (−) = happy/keep."
                  />
                  <MetricRow
                    name="ΔH = E_sw + ΔE_ww"
                    unit="kcal/mol"
                    desc="Excess interaction enthalpy. Positive ΔH means the water lost more bulk water–water H-bonds (ΔE_ww) than it gained from the protein (E_sw)."
                  />
                  <MetricRow
                    name="E_sw (Solute–Water)"
                    unit="kcal/mol"
                    desc="Electrostatic + Lennard-Jones interaction with the protein/ligand. Strongly negative (−5 to −12) indicates strong polar H-bonds; near 0 indicates a hydrophobic cavity."
                  />
                  <MetricRow
                    name="ΔE_ww (Water–Water)"
                    unit="kcal/mol"
                    desc="E_ww − E_bulk (half-counted). Positive values reflect lost water neighbors in a confined binding pocket compared to bulk solvent."
                  />
                  <MetricRow
                    name="-TΔS (Total Entropy)"
                    unit="kcal/mol (+)"
                    desc="Entropic cost of immobilizing a water molecule. Always positive (+) for ordered sites — larger values mean tighter confinement."
                  />
                  <MetricRow
                    name="-TΔS_trans (R³) & -TΔS_orient (SO(3))"
                    unit="kcal/mol (+)"
                    desc="Kozachenko–Leonenko k-NN decomposition: translational spatial restriction in R³ plus orientational locking on SO(3)/C₂ (accounting for H1/H2 symmetry)."
                  />
                  <MetricRow
                    name="Occ (Occupancy)"
                    unit="0–100%"
                    desc="Fraction of MD trajectory frames in which a water oxygen occupies the 1.0 Å hydration site sphere. High occupancy (>60%) means a persistent structural site."
                  />
                  <MetricRow
                    name="g(O) (Water Density)"
                    unit="× bulk"
                    desc="Local oxygen number density divided by bulk water density (0.0334 Å⁻³). Bulk water = 1.0×; ordered binding-site peaks typically reach 3× to 20×."
                  />
                  <MetricRow
                    name="HBp / HBw (H-Bonds)"
                    unit="avg count"
                    desc="Average geometric H-bonds to protein (HBp) and to neighboring waters (HBw). Bulk water averages ~3.4 total H-bonds; unhappy waters often have < 2.5 total."
                  />
                  <MetricRow
                    name="Burial / Enclosure"
                    unit="0–100%"
                    desc="How deeply the site is surrounded by heavy solute atoms within 6 Å. High burial + low HBp is the hallmark of an unhappy hydrophobic water."
                  />
                  <MetricRow
                    name="Predicted ΔΔG_disp"
                    unit="kcal/mol (− good)"
                    desc="Estimated binding free-energy gain from a ligand displacing overlapping sites: ΔΔG_disp = −Σ(overlap × occ × ΔG). More negative = stronger predicted potency boost."
                  />
                </tbody>
              </table>
            </div>
          </div>

          {/* Workflow Tips */}
          <div className="grid grid-cols-1 gap-2.5 sm:grid-cols-2">
            <div className="rounded-xl border border-slate-800 bg-slate-950/50 p-3">
              <div className="mb-1 flex items-center gap-1.5 text-[11px] font-bold text-purple-300">
                <Target className="h-3.5 w-3.5" />
                Enthalpy–Entropy Phase Map
              </div>
              <p className="text-[11px] text-slate-400">
                Sites to the <strong className="text-rose-300">upper-right</strong> of the dashed ΔG = 0 diagonal are doubly unhappy (both poor ΔH and high -TΔS). Sites to the <strong className="text-emerald-300">left</strong> are enthalpically stabilized Happy waters.
              </p>
            </div>
            <div className="rounded-xl border border-slate-800 bg-slate-950/50 p-3">
              <div className="mb-1 flex items-center gap-1.5 text-[11px] font-bold text-cyan-300">
                <Sparkles className="h-3.5 w-3.5" />
                Interactive Controls &amp; PandaMap
              </div>
              <p className="text-[11px] text-slate-400">
                Click any <strong>water sphere</strong> or the <strong>Ligand Sparkles</strong> button to zoom into its 3D microenvironment and open its live <strong>PandaMap</strong> typed interaction diagram. Use the <strong>3D Probe</strong> to test virtual substituents in real time.
              </p>
            </div>
          </div>

          <div className="flex items-center justify-between rounded-xl border border-slate-800/80 bg-slate-950/60 px-3.5 py-2 text-[10.5px] text-slate-400">
            <span className="flex items-center gap-1.5">
              <Compass className="h-3.5 w-3.5 text-cyan-400" />
              Raw `.xtc`/`.dcd` trajectories are automatically Kabsch-aligned on pocket CA atoms on the fly.
            </span>
            <button
              onClick={onClose}
              className="rounded-lg bg-cyan-500 px-3 py-1 text-xs font-semibold text-slate-950 hover:bg-cyan-400"
            >
              Got it
            </button>
          </div>
        </div>
      </div>
    </div>
  );
};

const ClassCard: React.FC<{
  color: string;
  title: string;
  range: string;
  desc: string;
}> = ({ color, title, range, desc }) => (
  <div
    className="rounded-xl border p-2.5"
    style={{ borderColor: `${color}44`, backgroundColor: `${color}10` }}
  >
    <div className="flex items-center justify-between">
      <span className="flex items-center gap-1.5 text-xs font-bold text-white">
        <span className="h-2.5 w-2.5 rounded-full" style={{ backgroundColor: color }} />
        {title}
      </span>
      <span className="font-mono-num text-[10px] font-bold" style={{ color }}>
        {range}
      </span>
    </div>
    <p className="mt-1 text-[11px] text-slate-300">{desc}</p>
  </div>
);

const MetricRow: React.FC<{ name: string; unit: string; desc: string }> = ({
  name,
  unit,
  desc,
}) => (
  <tr>
    <td className="whitespace-nowrap px-3 py-2 font-mono-num font-semibold text-slate-100">
      {name}
    </td>
    <td className="whitespace-nowrap px-3 py-2 font-mono-num text-[10px] text-cyan-300">
      {unit}
    </td>
    <td className="px-3 py-2 text-slate-300">{desc}</td>
  </tr>
);
