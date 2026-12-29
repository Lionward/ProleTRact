import { ModelChanges } from './modelChanges';
/**
 * Record returned by GET /api/vcf/region/{region} (reads-based, usually diploid).
 * Mirrors parse_record() in proletract/backend/main.py.
 */
export interface AlleleMethylation {
  mean_5mC: number | null; // MF, null when no CpG was called
  cpg_calls: number | null; // MC
  reads: number | null; // MR
}

export interface TRRecord {
  chr: string;
  pos: number; // VCF POS (anchor base since TandemTwister v0.4.0)
  stop: number;
  id: string; // chrom:start-end in BED coordinates
  tr_start?: number; // repeat interval, 1-based inclusive (from ID)
  tr_end?: number;
  motifs: string[];
  motif_ids_h1: string[];
  motif_ids_h2: string[];
  motif_ids_ref: string[];
  ref_CN: number | null;
  CN_H1: string | null;
  CN_H2: string | null;
  spans: string[]; // [REF_SPAN, SP_h1, SP_h2]
  ref_allele: string;
  alt_allele1: string;
  alt_allele2: string;
  gt: string; // './.' for no-calls, '1' for haploid calls
  phased?: boolean;
  ploidy?: number; // 1 or 2
  missing_h1?: boolean;
  missing_h2?: boolean;
  supported_reads_h1: number;
  supported_reads_h2: number;
  dp_combined?: boolean; // single DP for a homozygous call = reads of the locus
  filter?: string[]; // e.g. ['PASS'] or ['LOWQUAL']
  methylation?: AlleleMethylation[] | null; // TandemTwister -meth (MF/MC/MR)
  tt_version?: string | null;
  sample_sex?: 'male' | 'female' | null;
  hemizygous?: boolean; // male chrX/chrY outside the PARs
  hpm?: number | null; // TandemTwister >= v0.5.0 homopolymer model posterior (ranks calls, not calibrated)
  model_changes?: ModelChanges; // TandemTwister >= v0.8.1: alleles changed by the stutter or the homopolymer model
  is_homopolymer?: boolean; // single 1 bp motif
  not_spanning?: number; // TandemTwister >= v0.4.1: reads that end inside the repeat (allele may be longer)
  somatic_run?: boolean; // VCF of `tandemtwister somatic`: only the inherited alleles
}

/** Repeat interval for catalog lookups (falls back to POS/stop for old backends). */
export const repeatInterval = (r: TRRecord): { chr: string; start: number; end: number } => ({
  chr: r.chr,
  start: r.tr_start ?? r.pos,
  end: r.tr_end ?? r.stop,
});

export const isLowQual = (r: TRRecord): boolean => (r.filter || []).includes('LOWQUAL');
