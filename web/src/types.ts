export type SiteClassification = 'unhappy' | 'marginal' | 'neutral' | 'happy';

export interface ResidueContact {
  chain_id: string;
  res_name: string;
  res_seq: number;
  atom_name: string;
  distance: number;
  is_polar: boolean;
}

export interface HydrationSite {
  id: number;
  label: string;
  center: [number, number, number];
  radius: number;
  occupancy: number;
  peak_g_o: number;
  n_waters: number;
  e_sw: number;
  de_ww: number;
  delta_h: number;
  neg_tds_trans: number;
  neg_tds_orient: number;
  neg_tds_six: number;
  neg_tds_total: number;
  delta_g: number;
  delta_g_err?: number;
  delta_h_err?: number;
  hbonds_protein: number;
  hbonds_water: number;
  enclosure: number;
  classification: SiteClassification;
  recommendation: string;
  nearby_residues: ResidueContact[];
}

export interface GridMetadata {
  origin: [number, number, number];
  dims: [number, number, number];
  spacing: number;
}

export interface GistGridData {
  meta: GridMetadata;
  g_o: number[];
  e_sw_dens: number[];
  de_ww_dens: number[];
  delta_h_dens: number[];
  neg_tds_trans_dens: number[];
  neg_tds_orient_dens: number[];
  delta_g_dens: number[];
  delta_g_norm: number[];
}

export interface SoluteRenderAtom {
  index: number;
  name: string;
  res_name: string;
  chain_id: string;
  res_seq: number;
  element: string;
  pos: [number, number, number];
  is_backbone: boolean;
  is_pocket: boolean;
  is_polar: boolean;
}

export interface LigandAtom {
  name: string;
  element: string;
  pos: [number, number, number];
  radius: number;
}

export interface LigandStructure {
  name: string;
  description: string;
  atoms: LigandAtom[];
}

export interface DisplacedSiteHit {
  site_id: number;
  label: string;
  classification: SiteClassification;
  overlap_fraction: number;
  site_delta_g: number;
  ddg_contribution: number;
  closest_ligand_atom: string;
  min_distance: number;
}

export interface DisplacementScore {
  ligand_name: string;
  ddg_displacement: number;
  ddh_component: number;
  neg_tdds_component: number;
  displaced_sites: DisplacedSiteHit[];
}

export interface GistConfig {
  center: [number, number, number] | null;
  box_size: [number, number, number];
  grid_spacing: number;
  temperature_k: number;
  water_model: 'tip3p' | 'tip3' | 'tip4pew' | 'tip4p2005' | 'opc' | 'spce' | 'spc';
  cutoff: number;
  knn_k: number;
  start_frame: number;
  max_frames: number | null;
  stride: number;
  hsa_density_threshold: number;
  hsa_site_radius: number;
  hsa_exclusion_radius: number;
  hsa_min_occupancy: number;
  auto_align?: boolean;
  exclude_residues?: string[];
}

export interface JobStatus {
  running: boolean;
  frames_done: number;
  frames_total: number | null;
  stage: string;
  error: string | null;
}

export interface RunSummary {
  system_name: string;
  frames_analyzed: number;
  total_waters: number;
  water_model: string;
  temperature_k: number;
  bulk_energy_kcal: number;
  bulk_density_a3: number;
  elapsed_ms: number;
  frames_per_sec: number;
  n_sites_total: number;
  n_unhappy: number;
  n_marginal: number;
  n_neutral: number;
  n_happy: number;
  total_displaceable_dg: number;
  total_grid_dg: number;
  auto_aligned?: boolean;
  mean_pocket_rmsd_a?: number;
}

export interface AnalysisResult {
  summary: RunSummary;
  config: GistConfig;
  grid: GistGridData;
  sites: HydrationSite[];
  solute_atoms: SoluteRenderAtom[];
  sample_ligands: LigandStructure[];
}

export type IsoField = 'none' | 'g_o' | 'dg_unhappy' | 'dg_happy' | 'dh' | 'neg_tds';

export type ProteinStyle = 'cartoon' | 'tube' | 'off';

export interface ViewerLayers {
  proteinStyle: ProteinStyle;
  sidechains: boolean;
  sites: boolean;
  siteLabels: boolean;
  contacts: boolean;
  gridBox: boolean;
  isoField: IsoField;
  isoValue: number;
  isoWireframe: boolean;
}

export interface ProbeState {
  mode: 'none' | 'ligand' | 'custom';
  ligandIndex: number;
  center: [number, number, number];
  radius: number;
}

export interface TypedInteraction {
  interaction_type: string;
  category: string;
  residue_name: string;
  residue_number: number;
  chain: string;
  protein_atom: string;
  target_atom: string;
  distance: number;
  protein_pos: [number, number, number] | null;
  target_pos: [number, number, number] | null;
}

export interface InteractionProfile {
  engine: string;
  target_kind: 'water' | 'ligand';
  target_label: string;
  target_center: [number, number, number];
  n_interactions: number;
  by_type: Record<string, number>;
  interactions: TypedInteraction[];
}

export interface GrowthVectorSuggestion {
  rank: number;
  site_id: number;
  site_label: string;
  site_center: [number, number, number];
  site_delta_g: number;
  site_occupancy: number;
  ligand_atom: string;
  ligand_element: string;
  exit_pos: [number, number, number];
  distance_a: number;
  predicted_ddg_kcal: number;
  estimated_fold_gain: number;
  strategy: string;
  suggested_groups: string;
  happy_water_warning: string | null;
  nearby_residue: string;
}

export interface BatchPoseScore {
  rank: number;
  name: string;
  n_atoms: number;
  ddg_displacement: number;
  ddh_component: number;
  neg_tdds_component: number;
  unhappy_displaced: number;
  marginal_displaced: number;
  happy_broken: number;
  happy_bridged: number;
  verdict: string;
  ligand: LigandStructure;
}

export interface SelectivitySiteDiff {
  rank: number;
  status: 'target_selective' | 'offtarget_liability' | 'shared_unhappy' | 'shared_happy' | 'neutral';
  target_label: string | null;
  offtarget_label: string | null;
  center: [number, number, number];
  match_distance_a: number | null;
  target_delta_g: number;
  offtarget_delta_g: number;
  ddg_selectivity: number;
  estimated_selectivity_fold: number;
  nearby_residue: string;
  guidance: string;
}

export interface SelectivityDiffReport {
  target_name: string;
  offtarget_name: string;
  n_target_selective: number;
  n_offtarget_liabilities: number;
  best_selectivity_ddg: number;
  diffs: SelectivitySiteDiff[];
}

export function interactionColorHex(itype: string): string {
  switch (itype) {
    case 'hydrogen_bonds':
      return '#22d3ee'; // cyan
    case 'water_bridges':
      return '#38bdf8'; // sky blue
    case 'ionic':
    case 'salt_bridges':
      return '#ec4899'; // pink/magenta
    case 'pi_pi_stacking':
    case 'cation_pi':
    case 'pi_cation':
    case 'alkyl_pi':
    case 'amide_pi':
    case 'donor_pi':
      return '#a855f7'; // violet
    case 'halogen_bonds':
      return '#84cc16'; // lime
    case 'hydrophobic':
      return '#f59e0b'; // amber
    case 'repulsion':
      return '#ef4444'; // red
    default:
      return '#94a3b8';
  }
}

export function siteColorHex(cls: SiteClassification): string {
  switch (cls) {
    case 'unhappy':
      return '#f43f5e';
    case 'marginal':
      return '#f59e0b';
    case 'neutral':
      return '#94a3b8';
    case 'happy':
      return '#10b981';
  }
}

export function siteBadgeLabel(cls: SiteClassification): string {
  switch (cls) {
    case 'unhappy':
      return 'Unhappy · Displace';
    case 'marginal':
      return 'Marginal';
    case 'neutral':
      return 'Bulk-like';
    case 'happy':
      return 'Happy · Keep/Bridge';
  }
}
