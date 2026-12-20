/** CpG methylation of TandemTwister alleles (-meth: MF/MC/MR), interpreted by backend/methylation.py. */

export type MethStatus = 'no_data' | 'low_coverage' | 'hyper' | 'baseline' | 'raised' | 'measured';

export interface MethAllele {
  label: string;
  mean_5mC: number | null;
  cpg_calls: number | null;
  reads: number | null;
  reliable: boolean;
  status: MethStatus;
  vs_baseline: number | null;
  category?: string;
  units?: number | null;
}

export interface MethBaseline { median: number; q1: number; q3: number; n: number }

export interface MethFlag { level: 'warn' | 'notice' | 'info'; text: string }

export interface LocusMethylation {
  alleles: MethAllele[];
  baseline: MethBaseline | null;
  delta: number | null;
  allele_specific: boolean;
  flags: MethFlag[];
  gene_note: string | null;
  relevant: boolean;
  has_cpg: boolean;
  thresholds: { min_cpg_calls: number; min_reads: number; asm_delta: number; hyper_above_baseline: number; hyper_min: number };
}

export interface CohortMethPoint {
  sample: string;
  hap?: number;
  units: number;
  mean_5mC: number;
  cpg_calls?: number | null;
  reads?: number | null;
  category?: string;
  sex?: string | null;
  superpopulation?: string | null;
}

export const METH_STATUS_LABEL: Record<MethStatus, string> = {
  no_data: 'no CpG calls',
  low_coverage: 'few CpG calls',
  hyper: 'hypermethylated',
  baseline: 'at sample baseline',
  raised: 'above baseline',
  measured: 'measured',
};

export const FLAG_COLOR: Record<MethFlag['level'], string> = {
  warn: '#DC2626',
  notice: '#D97706',
  info: '#64748B',
};

export const pct = (x: number | null | undefined, digits = 0) =>
  x == null ? '—' : `${(x * 100).toFixed(digits)}%`;

/** Worst flag level of a locus, for sorting and badges. */
export const flagRank = (m?: LocusMethylation | null): number => {
  if (!m) return 0;
  if (m.flags.some(f => f.level === 'warn')) return 3;
  if (m.flags.some(f => f.level === 'notice')) return 2;
  return m.relevant ? 1 : 0;
};
