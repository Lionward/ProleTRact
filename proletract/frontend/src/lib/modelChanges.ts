/** What the models of TandemTwister >= v0.8.1 changed at a locus */
export interface RunChange { base: string; from: number; to: number }
export interface ModelChanges {
  /** Two alleles made one by the stutter model (-stm); the kept allele is first */
  stutter: { posterior: number | null; lengths: number[]; reads: number[] | null } | null;
  /** For each allele the runs of one base that the homopolymer model (-hpm) set to another length */
  runs: RunChange[][] | null;
}

const reads = (n: number): string => `${n} ${n === 1 ? 'read' : 'reads'}`;

/** "36 bp (29 reads) and 34 bp (7 reads)" */
export const mergedFrom = (s: NonNullable<ModelChanges['stutter']>): string =>
  s.lengths.map((bp, i) => `${bp.toLocaleString('en-US')} bp${s.reads ? ` (${reads(s.reads[i])})` : ''}`).join(' and ');

const runText = (runs: RunChange[]): string => runs.map(r => `${r.from} → ${r.to} ${r.base}`).join(', ');

/** "both alleles 21 → 18 A", or "allele 1 14 → 15 A; allele 2 9 → 10 T" */
export const changedRuns = (runs: RunChange[][]): string => {
  const texts = runs.map(runText);
  if (texts.length === 2 && texts[0] === texts[1]) return `both alleles ${texts[0]}`;
  return texts.map((t, i) => (t ? `allele ${i + 1} ${t}` : '')).filter(Boolean).join('; ');
};

/** Model named in the comparison of two runs */
export const MODEL_NAME: Record<string, string> = { stutter: 'stutter model', homopolymer: 'homopolymer model' };
