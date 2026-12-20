/**
 * Data helpers shared by the population and cohort plots
 * (PopulationComparison, CohortAnalysis and components/shared/*).
 */

/** Motif colour palette, assigned in a fixed order. */
export const COLOR_PALETTE = [
  '#667eea', '#764ba2', '#f093fb', '#f5576c', '#4fd1c7', '#68d391',
  '#f6e05e', '#f6ad55', '#fc8181', '#7e9af9', '#c084fc', '#f472b6',
  '#60a5fa', '#34d399', '#fbbf24', '#fb7185', '#a78bfa', '#38bdf8',
];

/** The record fields the plots read. */
export interface PlotRecord {
  chr: string;
  pos: number;
  stop: number;
  motifs: string[];
  motif_ids_h1: string[];
  motif_ids_h2: string[];
  motif_ids_ref: string[];
  ref_CN: number | null;
  CN_H1: string | null;
  CN_H2: string | null;
  spans: string[];
  ref_allele: string;
  alt_allele1: string;
  alt_allele2: string;
  gt: string;
  supported_reads_h1: number;
  supported_reads_h2: number;
  id: string;
}

export interface PlotSegment { start: number; end: number; motif: string; motifIndex: number; length: number }

export interface CombinedPlotData {
  motifData: Array<PlotSegment & { sample: string }>;
  heatmapData: Array<{ sample: string; motif: string; count: number }>;
  motifColorMap: { [key: string]: string };
  maxLength: number;
  maxCount: number;
  sortedMotifs: string[];
  sampleDataMap: { [sample: string]: PlotSegment[] };
}

/** Stack/heatmap data by input key (bounded, oldest evicted first). */
export const combinedPlotCache = new Map<string, CombinedPlotData>();

const parsedRangeCache = new Map<string, Array<[number, number]>>();

/** 0-based inclusive motif ranges from a SPANS string like "(1-3)_(4-6)", cached. */
export function parseMotifRange(spanStr: string): Array<[number, number]> {
  if (!spanStr) return [];
  const hit = parsedRangeCache.get(spanStr);
  if (hit) return hit;
  const pattern = /\((\d+)-(\d+)\)/g;
  const ranges: Array<[number, number]> = [];
  let match: RegExpExecArray | null;
  while ((match = pattern.exec(spanStr)) !== null) {
    ranges.push([parseInt(match[1], 10) - 1, parseInt(match[2], 10) - 1]);
  }
  if (parsedRangeCache.size > 1000) {
    const firstKey = parsedRangeCache.keys().next().value;
    if (firstKey) parsedRangeCache.delete(firstKey);
  }
  parsedRangeCache.set(spanStr, ranges);
  return ranges;
}

/** Diploid genotype from two haplotype GTs; motif ids split 1/1 from 1/2. */
export function computeDiploidGenotype(gt_h1: string, gt_h2: string, ids_h1: string[], ids_h2: string[]): string {
  // A no-call haplotype ('.') is missing data, not a reference allele
  const g1 = parseInt(gt_h1, 10);
  const g2 = parseInt(gt_h2, 10);
  if (Number.isNaN(g1) || Number.isNaN(g2)) {
    return `${Number.isNaN(g1) ? '.' : g1}/${Number.isNaN(g2) ? '.' : g2}`;
  }
  if (g1 === 0 && g2 === 0) return '0/0';
  if ((g1 === 0 && g2 === 1) || (g1 === 1 && g2 === 0)) return '0/1';
  if (g1 === 1 && g2 === 1) return ids_h1.join('_') === ids_h2.join('_') ? '1/1' : '1/2';
  return `${g1}/${g2}`;
}

// Rows that are not population members: the reference and the sample being
// viewed. They are drawn for comparison but must not enter any population
// count, frequency or length statistic.
export const NON_POPULATION_ROWS = new Set(['Ref', 'Allel1', 'Allel2', 'Current Sample']);
export const isPopulationRow = (name: string): boolean => !NON_POPULATION_ROWS.has(name);

/** 'hom' | 'het' | 'missing' for a genotype string such as 0/1, 1|1, ./., 1 */
export const zygosity = (gt: string): 'hom' | 'het' | 'missing' | 'haploid' => {
  const alleles = String(gt || '').split(/[/|]/).map(a => a.trim());
  if (alleles.length === 0 || alleles.some(a => a === '' || a === '.')) return 'missing';
  if (alleles.length === 1) return 'haploid';
  return alleles.every(a => a === alleles[0]) ? 'hom' : 'het';
};
