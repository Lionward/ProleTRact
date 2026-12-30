/** Region filter criteria shared by the filter drawer, the locus bar and App. */
export interface FilterCriteria {
  motifSizeMin?: number;
  motifSizeMax?: number;
  cnMin?: number;
  cnMax?: number;
  chromosomes?: string[];
  genotypes?: string[];
  pathogenicOnly?: boolean;
  catalogOnly?: boolean;
  /** Genotype verdicts at catalog loci (see VERDICT_LABEL). */
  clinicalVerdicts?: string[];
  hasAnnotations?: boolean;
  annotationTags?: string[];
}

/** Verdicts worth a look: everything outside the normal range. */
export const FINDING_VERDICTS = [
  'pathogenic_range', 'pathogenic_range_single_allele', 'carrier', 'premutation', 'intermediate', 'indeterminate',
];

/** Verdicts offered in the filter drawer, in clinical order. */
export const VERDICT_CHOICES = [
  'pathogenic_range', 'pathogenic_range_single_allele', 'carrier', 'premutation',
  'intermediate', 'indeterminate', 'normal', 'not_classified', 'unknown', 'no_call',
];

export const hasCriteria = (c: FilterCriteria | null | undefined): boolean =>
  !!c && Object.values(c).some(v => v !== undefined && v !== null && v !== false && !(Array.isArray(v) && v.length === 0));

export type Preset = 'all' | 'catalog' | 'findings' | 'custom';

/** Which locus-bar preset the criteria correspond to. */
export function presetOf(c: FilterCriteria | null | undefined): Preset {
  if (!hasCriteria(c)) return 'all';
  const keys = Object.entries(c as FilterCriteria)
    .filter(([, v]) => v !== undefined && v !== null && v !== false && !(Array.isArray(v) && v.length === 0))
    .map(([k]) => k);
  if (keys.length === 1 && keys[0] === 'catalogOnly') return 'catalog';
  if (keys.length === 1 && keys[0] === 'clinicalVerdicts'
    && [...(c!.clinicalVerdicts || [])].sort().join() === [...FINDING_VERDICTS].sort().join()) return 'findings';
  return 'custom';
}

export interface CriteriaChip { key: keyof FilterCriteria | 'cn' | 'motif'; label: string }

/** Human-readable chips for the active criteria (one per removable part). */
export function criteriaChips(c: FilterCriteria | null | undefined, verdictLabel: Record<string, string>): CriteriaChip[] {
  if (!c) return [];
  const out: CriteriaChip[] = [];
  const range = (lo?: number, hi?: number, unit = '') =>
    lo != null && hi != null ? `${lo}–${hi}${unit}` : lo != null ? `≥ ${lo}${unit}` : `≤ ${hi}${unit}`;
  if (c.catalogOnly) out.push({ key: 'catalogOnly', label: 'Catalog loci' });
  if (c.clinicalVerdicts?.length) {
    const isFindings = [...c.clinicalVerdicts].sort().join() === [...FINDING_VERDICTS].sort().join();
    out.push({ key: 'clinicalVerdicts', label: isFindings ? 'Outside normal range'
      : c.clinicalVerdicts.map(v => verdictLabel[v] || v).join(', ') });
  }
  if (c.pathogenicOnly) out.push({ key: 'pathogenicOnly', label: 'Pathogenic range' });
  if (c.genotypes?.length) out.push({ key: 'genotypes', label: `GT ${c.genotypes.join(', ')}` });
  if (c.chromosomes?.length) out.push({ key: 'chromosomes', label: c.chromosomes.length > 3
    ? `${c.chromosomes.length} chromosomes` : c.chromosomes.join(', ') });
  if (c.cnMin != null || c.cnMax != null) out.push({ key: 'cn', label: `Copies ${range(c.cnMin, c.cnMax)}` });
  if (c.motifSizeMin != null || c.motifSizeMax != null) out.push({ key: 'motif', label: `Motif ${range(c.motifSizeMin, c.motifSizeMax, ' bp')}` });
  if (c.hasAnnotations) out.push({ key: 'hasAnnotations', label: 'Annotated' });
  if (c.annotationTags?.length) out.push({ key: 'annotationTags', label: `Tags: ${c.annotationTags.join(', ')}` });
  return out;
}

export function withoutChip(c: FilterCriteria, key: CriteriaChip['key']): FilterCriteria {
  const next = { ...c };
  if (key === 'cn') { delete next.cnMin; delete next.cnMax; }
  else if (key === 'motif') { delete next.motifSizeMin; delete next.motifSizeMax; }
  else delete next[key];
  return next;
}
