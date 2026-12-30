import { LocusMethylation } from './methylation';
/**
 * Clinical interpretation returned by the backend (proletract/backend/interpret.py).
 * All views take allele categories and genotype verdicts from here, so they
 * agree with each other and with /api/vcf/pathogenic-overview.
 */

export type AlleleCategory =
  | 'normal' | 'intermediate' | 'premutation' | 'reduced_penetrance'
  | 'pathogenic' | 'indeterminate' | 'unknown' | 'not_classified' | 'no_call';

export type Verdict =
  | 'pathogenic_range' | 'pathogenic_range_single_allele' | 'carrier' | 'premutation'
  | 'intermediate' | 'indeterminate' | 'normal' | 'no_call' | 'unknown' | 'not_classified' | 'not_genotyped';

export interface Interruption {
  sequence: string;
  after_unit: number;
  position: number; // 1-based in the allele without the anchor base
}

export interface AlleleInterpretation {
  category: AlleleCategory;
  units: number | null; // tract length in disease-motif units, interruptions included (clinical size)
  pure_units?: number;  // exact motif copies only
  disease_motif?: string;
  tract_motif?: string;
  units_range?: [number, number]; // confidence interval of units, if the caller writes one
  longest_pure?: number;
  interruptions?: Interruption[];
  n_interruptions?: number;
  purity?: number;
  tract_start?: number | null;
  tract_end?: number | null;
  length_bp?: number;
  motif_counts?: Record<string, number>;
  distance_to_threshold?: number | null;
  contraction_locus?: boolean;
  note?: string;
  background?: BackgroundPlacement | null;
  /** Frameshift-unit locus (MUC1): units = copies of the pathogenic unit */
  variant_unit?: boolean;
  benign_units?: number;
}

/** Long VNTR motifs abbreviated for labels: CCGGGG…(61 bp) */
export const shortMotif = (m?: string | null, keep = 12): string =>
  !m ? '' : m.length > 1 && /^N+$/.test(m) ? `${m.length} bp motif` : m.length <= keep ? m : `${m.slice(0, 6)}…(${m.length} bp)`;

/** Position of one allele in the reference background (backend background.py). */
export interface BackgroundPlacement {
  source: string;
  population: string;
  motif: string;
  units: number;            // in the background's frame (gnomAD region)
  sample_units?: number;    // in this locus' interval
  boundary_offset?: number; // sample_units - units
  units_mode: 'tract' | 'pure_run';
  percentile: number;
  n_alleles: number;
  n_at_or_above: number;
  fraction_at_or_above: number;
  rarity: Rarity;
  seen_in_background: boolean;
  median: number | null;
  p01: number | null;
  p99: number | null;
  max: number;
  robust_z: number | null;
  outlier: boolean;
  beyond_short_read: boolean;
  percentile_reliable: boolean;
  motif_share?: number;
}

export type Rarity = 'very_rare' | 'rare' | 'uncommon' | 'common';

export interface BackgroundMeta {
  source: string;
  name?: string;
  license?: string;
  n_genomes?: number;
  technology?: string;
  caveat?: string;
  notes: string[];
  population: string;
  main_motif?: string;
  units_mode?: string;
  disease_motif_typed?: boolean;
}

export const RARITY_LABEL: Record<string, string> = {
  very_rare: 'Very rare (≤0.1%)',
  rare: 'Rare (≤1%)',
  uncommon: 'Uncommon (≤5%)',
  common: 'Common',
};

/** One hue, darker = rarer (magnitude, not a status). */
export const RARITY_COLOR: Record<string, string> = {
  very_rare: '#5B21B6',
  rare: '#7C3AED',
  uncommon: '#A78BFA',
  common: '#64748B',
};

export const GNOMAD_POPULATIONS: Array<[string, string]> = [
  ['all', 'All'], ['afr', 'African/African American'], ['amr', 'Admixed American'], ['asj', 'Ashkenazi Jewish'],
  ['eas', 'East Asian'], ['fin', 'Finnish'], ['mid', 'Middle Eastern'], ['nfe', 'Non-Finnish European'],
  ['sas', 'South Asian'], ['ami', 'Amish'], ['oth', 'Remaining'],
];

/** "p97" / "p99.9" style percentile text. */
export const fmtPercentile = (p?: number | null): string =>
  p == null ? '—' : p >= 99 || p <= 1 ? `p${p.toFixed(1)}` : `p${Math.round(p)}`;

export interface Ranges {
  benign_min: number | null;
  benign_max: number | null;
  intermediate_min: number | null;
  intermediate_max: number | null;
  pathogenic_min: number | null;
  pathogenic_max: number | null;
}

export interface SubBand { label: string; min: number; max: number; }

export interface CatalogInfo {
  id?: string;
  gene?: string;
  disease?: string;
  disease_id?: string;
  inheritance?: string[] | string;
  inheritance_modes?: string[];
  pathogenic_motifs?: string[];
  benign_motifs?: string[];
  reference_motifs?: string[];
  pathogenic_motifs_gene_orientation?: string[];
  gene_strand?: string;
  age_onset_min?: number | null;
  age_onset_max?: number | null;
  typ_age_onset_min?: number | null;
  typ_age_onset_max?: number | null;
  location_in_gene?: string;
  mechanism?: string;
  omim?: string[];
  genereviews?: string[];
  catalog_source?: string;
  catalog_version?: string;
}

export interface Interpretation {
  locus_id?: string;
  gene?: string;
  disease?: string;
  inheritance: string[];
  verdict: Verdict;
  alleles: AlleleInterpretation[];
  ranges: Ranges;
  sub_bands: SubBand[];
  pathogenic_motifs: string[];
  benign_motifs: string[];
  warnings: string[];
  summary: string;
  catalog?: CatalogInfo;
  background?: BackgroundMeta;
  methylation?: LocusMethylation | null;
}

export const CATEGORY_COLOR: Record<string, string> = {
  normal: '#10B981',
  intermediate: '#F59E0B',
  premutation: '#F97316',
  reduced_penetrance: '#F97316',
  pathogenic: '#EF4444',
  indeterminate: '#94A3B8',
  unknown: '#64748B',
  not_classified: '#64748B',
  no_call: '#64748B',
};

export const CATEGORY_LABEL: Record<string, string> = {
  normal: 'Normal',
  intermediate: 'Intermediate',
  premutation: 'Premutation',
  reduced_penetrance: 'Reduced penetrance',
  pathogenic: 'Pathogenic range',
  indeterminate: 'Between ranges',
  unknown: 'No published range',
  not_classified: 'Not classified',
  no_call: 'No call',
};

export const VERDICT_LABEL: Record<string, string> = {
  pathogenic_range: 'Pathogenic range',
  pathogenic_range_single_allele: 'Pathogenic allele (one haplotype)',
  carrier: 'Carrier',
  premutation: 'Premutation',
  intermediate: 'Intermediate',
  indeterminate: 'Between ranges',
  normal: 'Normal',
  no_call: 'No call',
  unknown: 'No published range',
  not_classified: 'Not classified',
  not_genotyped: 'Not in VCF',
};

export const VERDICT_COLOR: Record<string, string> = {
  pathogenic_range: CATEGORY_COLOR.pathogenic,
  pathogenic_range_single_allele: CATEGORY_COLOR.pathogenic,
  carrier: '#A855F7',
  premutation: CATEGORY_COLOR.premutation,
  intermediate: CATEGORY_COLOR.intermediate,
  indeterminate: CATEGORY_COLOR.indeterminate,
  normal: CATEGORY_COLOR.normal,
  no_call: CATEGORY_COLOR.no_call,
  unknown: CATEGORY_COLOR.unknown,
  not_classified: CATEGORY_COLOR.not_classified,
  not_genotyped: '#475569',
};

/** Allele categories that should be visually flagged as expanded. */
export const isExpanded = (c?: string): boolean => c === 'pathogenic' || c === 'reduced_penetrance';
/** Categories worth highlighting at all (not normal / unknown / no call). */
export const isNotable = (c?: string): boolean =>
  c === 'pathogenic' || c === 'reduced_penetrance' || c === 'premutation' || c === 'intermediate';

export const inheritanceList = (x?: string[] | string | null): string[] =>
  !x ? [] : Array.isArray(x) ? x : x.split(/[,/]/).map(s => s.trim()).filter(Boolean);

const matchAt = (seq: string, i: number, motif: string): boolean => {
  if (i + motif.length > seq.length) return false;
  for (let j = 0; j < motif.length; j++) {
    const m = motif[j];
    if (m !== 'N' && m !== seq[i + j]) return false;
  }
  return true;
};

export interface RunLengthPart { kind: 'run' | 'literal'; text: string; count: number; }

/**
 * Compress an allele to run-length notation, e.g. (CGG)9 AGG (CGG)9 AGG (CGG)10,
 * tiling ``motif`` (IUPAC N allowed) from left to right.
 */
export const runLengthParts = (seq: string, motif: string): RunLengthPart[] => {
  const s = (seq || '').toUpperCase();
  const m = (motif || '').toUpperCase();
  const parts: RunLengthPart[] = [];
  if (!s) return parts;
  if (!m) return [{ kind: 'literal', text: s, count: 1 }];
  let i = 0;
  let lit = '';
  while (i < s.length) {
    if (matchAt(s, i, m)) {
      let n = 0;
      const start = i;
      while (matchAt(s, i, m)) { n++; i += m.length; }
      if (lit) { parts.push({ kind: 'literal', text: lit, count: 1 }); lit = ''; }
      // GCN loci: show the motif, not the exact codons
      parts.push({ kind: 'run', text: m.includes('N') ? m : s.slice(start, start + m.length), count: n });
    } else {
      lit += s[i];
      i++;
    }
  }
  if (lit) parts.push({ kind: 'literal', text: lit, count: 1 });
  return parts;
};

export const runLengthString = (seq: string, motif: string, maxLiteral = 24): string =>
  runLengthParts(seq, motif).map(p => p.kind === 'run'
    ? (p.count > 1 ? `(${p.text})${p.count}` : p.text)
    : (p.text.length > maxLiteral ? `[${p.text.length} bp]` : p.text)).join(' ');

/**
 * Allele interpretation per plot row name: 'Allel1'/'Allel2' for the current
 * sample, '<sample>_h1'/'<sample>_h2' for diploid population records and the
 * sample key itself for haplotype (assembly) records.
 */
export const buildAlleleInterpMap = (
  current: Interpretation | null | undefined,
  populationRecords: { [key: string]: any },
): Map<string, AlleleInterpretation> => {
  const m = new Map<string, AlleleInterpretation>();
  const cur = current?.alleles || [];
  if (cur[0]) m.set('Allel1', cur[0]);
  if (cur[1] || cur[0]) m.set('Allel2', cur[1] || cur[0]);
  Object.entries(populationRecords).forEach(([name, rec]) => {
    const al: AlleleInterpretation[] = rec?.interpretation?.alleles || [];
    if (!al.length) return;
    if (rec.alt_allele !== undefined && rec.alt_allele1 === undefined) {
      m.set(name, al[0]);
    } else {
      m.set(`${name}_h1`, al[0]);
      m.set(`${name}_h2`, al[1] || al[0]); // hemizygous: one interpreted allele
    }
  });
  return m;
};

/** Locus-level interpretation from any population record that carries one. */
export const firstInterpretation = (records: { [key: string]: any }): Interpretation | null => {
  const r = Object.values(records).find((x: any) => x?.interpretation) as any;
  return r ? r.interpretation : null;
};

/** Verdict counts and the samples with a notable verdict. */
export const summarizeVerdicts = (records: { [key: string]: any }) => {
  const counts: { [v: string]: number } = {};
  const notable: Array<{ sample: string; verdict: string; units: Array<number | null>; top?: AlleleInterpretation }> = [];
  let n = 0;
  Object.entries(records).forEach(([sample, r]: [string, any]) => {
    const it = r?.interpretation;
    if (!it?.verdict) return;
    counts[it.verdict] = (counts[it.verdict] || 0) + 1;
    n++;
    if (!['normal', 'no_call', 'unknown', 'not_classified', 'indeterminate'].includes(it.verdict)) {
      const als: AlleleInterpretation[] = it.alleles || [];
      const top = als.reduce<AlleleInterpretation | undefined>((best, a) =>
        a.units != null && (best?.units == null || a.units > best.units) ? a : best, undefined);
      notable.push({ sample, verdict: it.verdict, units: als.map(a => a.units), top });
    }
  });
  const order = ['pathogenic_range', 'pathogenic_range_single_allele', 'carrier', 'premutation', 'intermediate'];
  notable.sort((a, b) => order.indexOf(a.verdict) - order.indexOf(b.verdict) || a.sample.localeCompare(b.sample));
  return { counts, n, notable };
};
