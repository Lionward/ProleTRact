/**
 * Layout helpers for allele tracks: motif/interruption segments from SPANS
 * and collapsing of repeated motif copies into `(CAG)42` run blocks, so long
 * alleles (C9orf72, RFC1, FMR1 full mutations, DMPK) stay fast to render.
 */

/** Alleles longer than this render collapsed / on canvas by default. */
export const LONG_ALLELE_BP = 2000;
/** Minimum consecutive copies of one motif that are collapsed into a block. */
export const MIN_RUN_COPIES = 3;

export interface Segment {
  start: number; // 0-based, inclusive
  end: number;   // 0-based, inclusive
  type: 'motif' | 'interruption';
  motifId?: number;
}

export interface RunBlock {
  kind: 'run';
  start: number;
  end: number;
  motifId: number;
  copies: number;
  /** Index of the first segment of the run (stable key / expand id). */
  first: number;
  segments: Segment[];
}

export interface SegmentBlock {
  kind: 'segment';
  seg: Segment;
  index: number;
}

export type Block = RunBlock | SegmentBlock;

export const parseMotifRange = (spans: string): Array<[number, number]> => {
  if (!spans) return [];
  const out: Array<[number, number]> = [];
  for (const m of Array.from(spans.matchAll(/\((\d+)-(\d+)\)/g))) {
    out.push([parseInt(m[1], 10) - 1, parseInt(m[2], 10) - 1]);
  }
  return out;
};

/** Motif segments from SPANS with the gaps between them as interruptions. */
export const buildSegments = (sequenceLength: number, spans: string, motifIds: string[]): Segment[] => {
  const segments: Segment[] = [];
  let pointer = 0;
  parseMotifRange(spans).forEach(([start, end], idx) => {
    if (start > pointer) segments.push({ start: pointer, end: start - 1, type: 'interruption' });
    const motifId = idx < motifIds.length ? parseInt(motifIds[idx], 10) : 0;
    segments.push({ start, end, type: 'motif', motifId: Number.isNaN(motifId) ? 0 : motifId });
    pointer = end + 1;
  });
  if (pointer < sequenceLength) segments.push({ start: pointer, end: sequenceLength - 1, type: 'interruption' });
  return segments;
};

/**
 * Group adjacent copies of the same motif (no gap between them) into run
 * blocks of at least `minCopies`; everything else stays a single segment.
 */
export const collapseRuns = (segments: Segment[], minCopies = MIN_RUN_COPIES): Block[] => {
  const blocks: Block[] = [];
  let i = 0;
  while (i < segments.length) {
    const s = segments[i];
    let j = i;
    if (s.type === 'motif') {
      while (j + 1 < segments.length && segments[j + 1].type === 'motif'
        && segments[j + 1].motifId === s.motifId && segments[j + 1].start === segments[j].end + 1) j++;
    }
    const copies = j - i + 1;
    if (s.type === 'motif' && copies >= minCopies) {
      blocks.push({
        kind: 'run', start: s.start, end: segments[j].end, motifId: s.motifId ?? 0,
        copies, first: i, segments: segments.slice(i, j + 1),
      });
    } else {
      for (let k = i; k <= j; k++) blocks.push({ kind: 'segment', seg: segments[k], index: k });
    }
    i = j + 1;
  }
  return blocks;
};

/** Index of the segment containing base `pos` (segments are sorted and contiguous). */
export const segmentAt = (segments: Segment[], pos: number): number => {
  let lo = 0;
  let hi = segments.length - 1;
  while (lo <= hi) {
    const mid = (lo + hi) >> 1;
    if (pos < segments[mid].start) hi = mid - 1;
    else if (pos > segments[mid].end) lo = mid + 1;
    else return mid;
  }
  return -1;
};

/** Ruler positions: endpoints and quartiles, deduplicated. */
export const markersFor = (len: number): number[] => Array.from(new Set(
  [0, len * 0.25, len * 0.5, len * 0.75, len].map(Math.round))).sort((a, b) => a - b);
