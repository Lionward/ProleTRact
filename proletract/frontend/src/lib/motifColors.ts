/**
 * Stable motif colours.
 *
 * Colours used to be assigned by the motif's index in the record's MOTIFS
 * list, so CAG could be blue at one locus and orange at the next (and differ
 * between samples). Here the colour is derived from the motif's canonical form
 * (smallest rotation of the motif and of its reverse complement), so CAG, AGC,
 * GCA and CTG/TGC/GCT all share a colour everywhere in the app.
 */

// Light enough for dark text. No reds or oranges: those mean a clinical category
// or a warning. Motifs are also named in the legend, on the bases and on hover,
// so colour is never the only cue.
const PALETTE = [
  '#A9B7CC', '#56B4E9', '#3FC1A1', '#E79AC6', '#D9C24A', '#7FA8F5',
  '#8CCB6E', '#C39AF0', '#5CC8D6', '#C9A7B8', '#9B8FF0', '#B5CC4E',
  '#D488D9', '#6FB8A8', '#B9A56A', '#8E9BD6', '#A5D9A0', '#A3A3B0',
];

const COMPLEMENT: { [b: string]: string } = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };

export const reverseComplement = (seq: string): string =>
  seq.toUpperCase().split('').reverse().map(b => COMPLEMENT[b] || 'N').join('');

const minRotation = (s: string): string => {
  let best = s;
  for (let i = 1; i < s.length; i++) {
    const r = s.slice(i) + s.slice(0, i);
    if (r < best) best = r;
  }
  return best;
};

/** Canonical motif: smallest rotation over both strands. */
export const canonicalMotif = (motif: string): string => {
  const m = (motif || '').toUpperCase();
  if (!m) return m;
  const a = minRotation(m);
  const b = minRotation(reverseComplement(m));
  return a < b ? a : b;
};

const hash = (s: string): number => {
  let h = 2166136261;
  for (let i = 0; i < s.length; i++) {
    h ^= s.charCodeAt(i);
    h = Math.imul(h, 16777619);
  }
  return h >>> 0;
};

/** Colour for one motif, the same at every locus and in every sample. */
export const motifColor = (motif: string): string => PALETTE[hash(canonicalMotif(motif)) % PALETTE.length];

/** Perceptual distance of two hex colours (OKLab, x100). */
const colourDistance = (a: string, b: string): number => {
  const lab = (hex: string) => {
    const [r, g, bl] = [1, 3, 5].map(i => parseInt(hex.slice(i, i + 2), 16) / 255)
      .map(c => (c <= 0.04045 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4)));
    const l = Math.cbrt(0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * bl);
    const m = Math.cbrt(0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * bl);
    const s = Math.cbrt(0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * bl);
    return [0.2104542553 * l + 0.793617785 * m - 0.0040720468 * s,
      1.9779984951 * l - 2.428592205 * m + 0.4505937099 * s,
      0.0259040371 * l + 0.7827717662 * m - 0.808675766 * s];
  };
  const x = lab(a), y = lab(b);
  return 100 * Math.hypot(x[0] - y[0], x[1] - y[1], x[2] - y[2]);
};
const MIN_DISTANCE = 13;

/** Motifs of the common repeat disorders (canonical forms): they keep their colour, others move. */
const COMMON = ['CAG', 'CGG', 'GAA', 'GGGGCC', 'CCTG', 'ATTCT', 'AAGGG', 'AAAAG'].map(canonicalMotif);

/**
 * Colour per motif index for one record. A motif whose own colour is taken, or
 * hard to tell from one already used in the record, moves to the next slot that
 * stands apart (an ATG interruption must be visible within a CTG repeat).
 */
export const motifColorMap = (motifs: string[]): { [idx: number]: string } => {
  const canon = motifs.map(canonicalMotif);
  const byMotif = new Map<string, string>(); // canonical motif -> colour
  const rank = (m: string) => { const i = COMMON.indexOf(m); return i < 0 ? COMMON.length : i; };
  Array.from(new Set(canon)).sort((a, b) => rank(a) - rank(b)).forEach(m => {
    const used = Array.from(byMotif.values());
    const own = hash(m) % PALETTE.length;
    let best = PALETTE[own];
    let bestDistance = -1;
    for (let k = 0; k < PALETTE.length; k++) {
      const c = PALETTE[(own + k) % PALETTE.length];
      const d = used.length ? Math.min(...used.map(u => colourDistance(u, c))) : Infinity;
      if (d > bestDistance) { best = c; bestDistance = d; }
      if (d >= MIN_DISTANCE) break;
    }
    byMotif.set(m, best);
  });
  const out: { [idx: number]: string } = {};
  canon.forEach((m, idx) => { out[idx] = byMotif.get(m)!; });
  return out;
};
