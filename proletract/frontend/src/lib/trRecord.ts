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
  supported_reads_h1: number | null; // null: the caller does not write it
  supported_reads_h2: number | null;
  dp_combined?: boolean; // single DP for a homozygous call = reads of the locus
  filter?: string[]; // e.g. ['PASS'] or ['LOWQUAL']
  methylation?: AlleleMethylation[] | null; // TandemTwister -meth (MF/MC/MR)
  tt_version?: string | null;
  caller?: string | null; // "TandemTwister v0.8.1", "TRGT 5.1.0"
  reference_found_here?: boolean; // the motifs of the reference are not in the VCF, ProleTRact found them
  copy_ranges?: Array<[number, number] | null> | null; // ExpansionHunter, GangSTR: confidence interval of the copy number of each allele
  notes?: string[]; // what one has to know about this locus, e.g. that no read crosses the repeat
  sequences?: 'full' | 'motifs' | 'counts' | 'length'; // what the caller writes about an allele: its bases, the order of its motifs, the copies of one motif, or only its length (bases are N)
  copies_found_here?: boolean; // the VCF has no motif copies of the sample alleles, ProleTRact found them
  motifs_found_here?: boolean; // the VCF names no motif, ProleTRact found it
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

/** What the VCF does not say about the alleles, in one sentence for the locus page; null if nothing is missing. */
export const missingInVcf = (r: TRRecord): string | null => {
  const caller = r.caller || 'This caller';
  if (r.sequences === 'length') return `${caller} writes only the length of each allele, not its bases. So there is no disease category.`;
  if (r.sequences === 'counts') return `${caller} writes only copy numbers. The bases shown are its motif repeated: interruptions and other motifs are not visible.`;
  if (r.sequences === 'motifs') return `${caller} writes only the order of the motifs. The bases shown are put together from them: single changed bases are not visible, and lengths are whole motif copies.`;
  if (r.motifs_found_here) return `${caller} names no motif for this locus. ProleTRact found ${r.motifs.length ? 'the motif and its copies' : 'none'} in the sequence.`;
  if (r.copies_found_here) return `${caller} writes the bases of each allele, not where its motif copies are. ProleTRact found the copies.`;
  return null;
};

/** "27–40" if the caller gives a confidence interval with more than one number. */
export const copyRange = (r: TRRecord, allele: number): string | null => {
  const x = r.copy_ranges?.[allele];
  return x && x[0] !== x[1] ? `${x[0]}–${x[1]}` : null;
};

export const isLowQual = (r: TRRecord): boolean => (r.filter || []).includes('LOWQUAL');
