/**
 * Layout helpers for allele tracks: motif/interruption segments from SPANS
 * and collapsing of repeated motif copies into `(CAG)42` run blocks, so long
 * alleles (C9orf72, RFC1, FMR1 full mutations, DMPK) stay fast to render.
 */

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
  parseMotifRange(spans).forEach(([start, spanEnd], idx) => {
    // spans of another sequence (e.g. GT 0 with a differing ALT) can run past the end
    const end = Math.min(spanEnd, sequenceLength - 1);
    if (start > end) return;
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

/**
 * Length of the repeat in an allele: without the anchor base, and 0 for a
 * deleted repeat, which the VCF writes as a single padding base without motifs.
 */
export const repeatLength = (sequence: string, motifIds: string[], hasAnchor: boolean): number => {
  if (!sequence || sequence === '.') return 0;
  if (sequence.length === 1 && !motifIds.some(id => id && id !== '.')) return 0;
  return sequence.length - (hasAnchor ? 1 : 0);
};

/** Index of the segment containing base `pos` (segments are sorted and contiguous). */
export const segmentAt = (segments: Array<{ start: number; end: number }>, pos: number): number => {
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

/** 'unknown': the caller gives only a length, the bases are N */
export type PartType = 'motif' | 'partial' | 'interruption' | 'anchor' | 'unknown';

export interface TrackPart {
  start: number; // 0-based index in the allele string, inclusive
  end: number;
  type: PartType;
  motifId?: number;
  /** 1-based number of this motif copy in the allele (motif parts only). */
  copy?: number;
}

/**
 * What to draw for one allele. The VCF allele starts with the anchor base when
 * `hasAnchor` is set: it lies outside the repeat and is not an interruption.
 * A remainder at either end that continues the neighbouring motif is a partial
 * copy; every other stretch without a motif is an interruption.
 */
export const trackParts = (
  sequence: string, spans: string, motifIds: string[], motifs: string[], hasAnchor: boolean,
): TrackPart[] => {
  const seq = sequence.toUpperCase();
  const out: TrackPart[] = [];
  let copy = 0;
  const segments = buildSegments(seq.length, spans, motifIds);
  segments.forEach((s, i) => {
    if (s.type === 'motif') {
      copy += 1;
      out.push({ start: s.start, end: s.end, type: 'motif', motifId: s.motifId, copy });
      return;
    }
    let start = s.start;
    if (hasAnchor && start === 0) {
      out.push({ start: 0, end: 0, type: 'anchor' });
      start = 1;
      if (start > s.end) return;
    }
    const text = seq.slice(start, s.end + 1);
    if (/^N+$/.test(text)) {
      out.push({ start, end: s.end, type: 'unknown' });
      return;
    }
    const partialOf = (neighbour: Segment | undefined, fits: (motif: string) => boolean): number | undefined => {
      const motif = neighbour?.motifId !== undefined ? (motifs[neighbour.motifId] || '').toUpperCase() : '';
      return motif.length > text.length && fits(motif) ? neighbour!.motifId : undefined;
    };
    const motifId = i === segments.length - 1 && i > 0 ? partialOf(segments[i - 1], m => m.startsWith(text))
      : i === 0 && segments.length > 1 ? partialOf(segments[1], m => m.endsWith(text)) : undefined;
    out.push({ start, end: s.end, type: motifId === undefined ? 'interruption' : 'partial', motifId });
  });
  return out;
};

/** Evenly spaced round ruler positions (1-based) covering [from, to], at most `maxTicks`. */
export const rulerTicks = (from: number, to: number, maxTicks: number): number[] => {
  const span = Math.max(1, to - from);
  const raw = span / Math.max(1, maxTicks);
  const pow = Math.pow(10, Math.floor(Math.log10(Math.max(raw, 1))));
  const step = Math.max(1, [1, 2, 5, 10].map(k => k * pow).find(v => v >= raw) || 10 * pow);
  const ticks: number[] = [];
  if (from <= 1) ticks.push(1);
  for (let t = Math.max(step, Math.ceil(from / step) * step); t <= to; t += step) if (t !== 1) ticks.push(t);
  return ticks;
};
