/* TandemTwister v0.6.0 side tables (somatic table, molecule table, error model). See backend/somatic.py. */

export type StatusGroup = 'mosaic' | 'not_mosaic' | 'probably_not' | 'not_tested';

export interface SomaticRow {
  region: string;
  motif: string;
  haplotype: number;          // 1/2 = copies (HP tag, or short/long without tags), 0 = the only copy
  reads: number;
  inherited_length: number | null;
  status: string;
  status_group: StatusGroup;
  status_label: string;
  status_explanation: string;
  direction: 'longer' | 'shorter' | null;
  min_change: number | null;
  changed_reads: number;
  fraction: number | null;
  fraction_low: number | null;
  fraction_high: number | null;
  changed_median: number | null;
  changed_min: number | null;
  changed_max: number | null;
  expected_noise: number | null;   // expected fraction of reads that look changed because of errors
  p: number | null;
  q: number | null;
  like_other_haplotype: boolean | null;
  lengths: Array<[number, number]>;
  phasing: string;
  phasing_explanation?: string | null;
  read_kinds: Array<{ length: number; counts: number[] }>;
}

export interface MoleculeRead {
  read: string;
  status: string;
  used: boolean;
  length: number | null;
  min_length: number | null;
  units: number | null;
  motif_path: string | null;
  haplotype: number | null;
  phase_block: number | null;
  phase: number | null;
  strand: string;
  mapq: number | null;
  base_quality: number | null;
  read_length: number | null;
}

export interface MoleculeData {
  reads: MoleculeRead[];
  status_counts: Record<string, number>;
  total: number;
  truncated: boolean;
  status_info?: Record<string, string>;
}

export interface SomaticRegionResponse {
  region_id: string;
  motifs: string[];
  somatic: SomaticRow[] | null;     // null: no somatic table
  molecules: MoleculeData | null;   // null: no molecule table
}

export interface SomaticRun {
  subcommand: 'germline' | 'somatic' | 'assembly' | null;
  reads_type?: string | null;
  tumour_normal?: boolean;
  normal_table?: string | null;
  background?: string | null;
  error_model_input?: string | null;
  somatic_p?: string | null;
  tagged_bam?: boolean;
  homopolymer_model?: boolean;
  molecules?: boolean;
  max_reads?: string | null;
}

export interface SomaticStatus {
  files: { somatic: string | null; error_model: string | null; molecules: string | null };
  run: SomaticRun;
  tt_version: string | null;
  caller?: string | null;
  has_reads?: boolean; // reads with their bases: table of TandemTwister or BAM file of TRGT
  has_somatic: boolean;
  has_molecules: boolean;
  has_error_model: boolean;
}

export interface SomaticBrief {
  region: string; motif: string; haplotype: number; reads: number; inherited_length: number | null;
  status: string; status_label: string; status_group: StatusGroup; direction: 'longer' | 'shorter' | null;
  changed_reads: number; fraction: number | null; fraction_low: number | null; fraction_high: number | null;
  changed_median: number | null; changed_min: number | null; changed_max: number | null;
  p: number | null; q: number | null; phasing: string; gene: string | null;
}

export interface SomaticPoint {
  region: string; haplotype: number; fraction: number; p: number | null; q: number; status: string; status_group: StatusGroup;
  direction: 'longer' | 'shorter' | null; gene: string | null; motif_size: number;
}

export interface SomaticSummary {
  file: string;
  loci: number;
  copies: number;
  tested: number;
  bad_lines: number;
  status_counts: Record<string, number>;
  group_counts: Record<StatusGroup, number>;
  group_labels: Record<StatusGroup, string>;
  status_info: Record<string, { group: StatusGroup; label: string; explanation: string }>;
  phasing_counts: Record<string, number>;
  direction_counts: { longer: number; shorter: number };
  mosaic: SomaticBrief[];
  flagged: SomaticBrief[];
  points: SomaticPoint[];
  points_truncated: boolean;
}

export interface ErrorModel {
  file: string;
  rates: Array<{ motif_size: string; inherited_length: string; units: number; direction: 'longer' | 'shorter';
                 error_rate: number; rho: number; haplotypes: number }>;
  wrong_tags: { rate: number; rho: number; haplotypes: number } | null;
  kinds: Array<{ motif_size: string; units_group: string; factors: number[] }>;
  kind_labels: string[];
  motif_sizes: string[];
  length_classes: string[];
  units: number[];
}

export const GROUP_ORDER: StatusGroup[] = ['mosaic', 'probably_not', 'not_mosaic', 'not_tested'];
export const GROUP_LABEL: Record<StatusGroup, string> = {
  mosaic: 'Mosaic',
  probably_not: 'Changed reads, probably not mosaic',
  not_mosaic: 'Not mosaic',
  not_tested: 'Not tested',
};

/** "Copy 1" etc.; without tags TandemTwister numbers the copies by length (1 = short, 2 = long). */
export function copyLabel(row: Pick<SomaticRow, 'haplotype' | 'phasing'>): string {
  if (row.haplotype === 0) return row.phasing === 'haploid' ? 'Single copy (haploid)' : 'Both copies together';
  if (row.phasing === 'HP') return `Copy ${row.haplotype} · HP${row.haplotype}`;
  if (row.phasing === 'length' || row.phasing === 'close')
    return `Copy ${row.haplotype} · ${row.haplotype === 1 ? 'shorter' : 'longer'} allele`;
  return `Copy ${row.haplotype}`;
}

export const fmtP = (v: number | null | undefined): string => {
  if (v == null) return '–';
  if (v >= 0.01) return v.toFixed(v >= 0.1 ? 2 : 3);
  return v.toExponential(1).replace('e-', '×10⁻').replace(/⁻(\d+)/, (_, d) => '⁻' + d.split('').map((c: string) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join(''));
};

export const fmtPct = (v: number | null | undefined, d = 1): string => (v == null ? '–' : `${(v * 100).toFixed(d)}%`);
