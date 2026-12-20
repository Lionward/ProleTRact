/**
 * Stable motif colours.
 *
 * Colours used to be assigned by the motif's index in the record's MOTIFS
 * list, so CAG could be blue at one locus and orange at the next (and differ
 * between samples). Here the colour is derived from the motif's canonical form
 * (smallest rotation of the motif and of its reverse complement), so CAG, AGC,
 * GCA and CTG/TGC/GCT all share a colour everywhere in the app.
 */

// Colour-blind friendly base palette (Okabe-Ito + Tol muted, light enough for black text)
const PALETTE = [
  '#56B4E9', '#E69F00', '#009E73', '#F0E442', '#CC79A7', '#D55E00',
  '#88CCEE', '#DDCC77', '#44AA99', '#AA4499', '#999933', '#CC6677',
  '#117733', '#882255', '#6699CC', '#EE8866', '#BBCC33', '#AAAA00',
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

/**
 * Colour per motif index for one record. Distinct canonical motifs that hash
 * to the same palette slot are moved to the next free slot so they stay
 * distinguishable within the record.
 */
export const motifColorMap = (motifs: string[]): { [idx: number]: string } => {
  const out: { [idx: number]: string } = {};
  const used = new Map<string, string>(); // colour -> canonical motif
  motifs.forEach((motif, idx) => {
    const canon = canonicalMotif(motif);
    let slot = hash(canon) % PALETTE.length;
    for (let tries = 0; tries < PALETTE.length; tries++) {
      const c = PALETTE[slot];
      const owner = used.get(c);
      if (owner === undefined || owner === canon) break;
      slot = (slot + 1) % PALETTE.length;
    }
    const colour = PALETTE[slot];
    used.set(colour, canon);
    out[idx] = colour;
  });
  return out;
};
