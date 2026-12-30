import { FigureOptions, PX_PER_MM } from './trackFigure';
import { shortMotif } from './interpretation';

/** One read of ExpansionHunter in the columns of an allele; column 0 is the first base of the repeat */
export interface PileupRead {
  read: string;
  strand: string;
  mate: number;
  /** Copies of the motif that the read passes */
  copies: number;
  start: number;
  /** Lower case = another base than expected, "-" = missing base, "=" = whole copy less than the allele */
  bases: string;
  /** Bases that have no column: more bases or copies than the allele */
  extra: Array<[number, string]>;
  /** Columns of other bases with a low quality */
  low: number[];
  kind: 'spans' | 'left' | 'inside' | 'right';
}

export interface PileupPanel {
  /** "1", "2", "1,2" (both alleles are equal), "both" = fits either allele, "longer" = more copies than any allele */
  key: string;
  copies: number;
  total: number;
  kinds: Record<PileupRead['kind'], number>;
  allele: { start: number; bases: string; changed: Array<{ column: number; base: string; reads: number; of: number; inside: boolean }> };
  reads: PileupRead[];
}

export interface PileupData { unit: string; copies: Array<number | null>; panels: PileupPanel[]; crossing: Array<{ copies: number; reads: number }> }

export type Shape =
  | { kind: 'rect'; x: number; y: number; w: number; h: number; fill: string; opacity?: number }
  | { kind: 'text'; x: number; y: number; text: string; size: number; fill: string; bold?: boolean };

export interface PileupColours { motif: string; flank: string; ink: string; paper: string; muted: string }

const plural = (n: number, one: string, many = `${one}s`) => `${n.toLocaleString('en-US')} ${n === 1 ? one : many}`;

export const panelTitle = (p: PileupPanel): string => (p.key === 'both' ? 'Fit both alleles'
  : p.key === 'longer' ? 'Show more copies than the longest allele'
    : `${p.key === '1,2' ? 'Both alleles' : `Allele ${p.key}`}: ${plural(p.copies, 'copy', 'copies')}`);

export const panelReads = (p: PileupPanel): string => {
  if (!p.total) return 'No read fits only this allele';
  const ends = p.kinds.left + p.kinds.right;
  const { spans, inside } = p.kinds;
  return [plural(p.total, 'read'), spans ? `${spans} ${spans === 1 ? 'crosses' : 'cross'} the repeat` : p.key === 'both' || p.key === 'longer' ? '' : 'none crosses the repeat',
    ends ? `${ends} ${ends === 1 ? 'ends' : 'end'} inside it` : '', inside ? `${inside} ${inside === 1 ? 'lies' : 'lie'} completely inside it` : ''].filter(Boolean).join(' · ');
};

/** Several reads in one row where they do not touch. */
export const packRows = (reads: PileupRead[], gap = 6): PileupRead[][] => {
  const rows: Array<{ end: number; reads: PileupRead[] }> = [];
  reads.forEach(r => {
    const row = rows.find(x => x.reads.every(o => r.start > o.start + o.bases.length + gap || r.start + r.bases.length + gap < o.start));
    if (row) row.reads.push(r); else rows.push({ end: 0, reads: [r] });
  });
  return rows.map(r => r.reads);
};

/** First and last column that any read has */
export const pileupRange = (d: PileupData): [number, number] => {
  const ends = d.panels.flatMap(p => [[p.allele.start, p.allele.start + p.allele.bases.length - 1], ...p.reads.map(r => [r.start, r.start + r.bases.length - 1])]);
  return [Math.min(0, ...ends.map(e => e[0])), Math.max(1, ...ends.map(e => e[1]))];
};

interface Scale { xOf: (column: number) => number; ppb: number; from: number; to: number }

/** One read or allele: coloured copies of the motif, the sequence beside the repeat in grey, other bases dark. */
export const barShapes = (
  o: { start: number; bases: string; extra?: Array<[number, string]>; low?: number[] }, copies: number, k: number, s: Scale,
  y: number, h: number, c: PileupColours, letterSize: number,
): Shape[] => {
  const out: Shape[] = [];
  const end = copies * k;
  const letters = letterSize > 0;
  const gap = k * s.ppb > 5 ? Math.min(1.2, s.ppb * 0.4) : 0;
  const low = new Set(o.low);
  const first = Math.max(o.start, s.from);
  const last = Math.min(o.start + o.bases.length - 1, s.to);
  const at = (col: number) => o.bases[col - o.start];
  const typeOf = (col: number) => {
    const b = at(col);
    if (b === ' ') return 'none';
    if (b === '=') return 'absent';
    if (b === '-') return 'missing';
    return col >= 0 && col < end ? 'motif' : 'flank';
  };
  let col = first;
  while (col <= last) {
    const type = typeOf(col);
    let to = col;
    while (to < last && typeOf(to + 1) === type && !(type === 'motif' && gap > 0 && (to + 1) % k === 0)) to += 1;
    const x = s.xOf(col);
    const w = s.xOf(to + 1) - x;
    if (type === 'motif') out.push({ kind: 'rect', x, y, w: Math.max(0.5, w - ((to + 1) % k === 0 ? gap : 0)), h, fill: c.motif });
    else if (type === 'flank') out.push({ kind: 'rect', x, y, w, h, fill: c.flank });
    else if (type !== 'none') out.push({ kind: 'rect', x, y: y + h / 2 - 0.5, w, h: 1, fill: type === 'absent' ? c.muted : c.ink });
    col = to + 1;
  }
  for (let i = first; i <= last; i++) {
    const b = at(i);
    if (!/[a-z]/i.test(b)) continue;
    const other = b !== b.toUpperCase();
    if (!other && !letters) continue;
    const w = Math.max(1.2, s.ppb - (letters ? 0.6 : 0));
    const poor = low.has(i);
    if (other) out.push({ kind: 'rect', x: s.xOf(i), y, w, h, fill: c.ink, opacity: poor ? 0.35 : 1 });
    if (letters) {
      out.push({ kind: 'text', x: s.xOf(i) + s.ppb / 2, y: y + h / 2, text: b.toUpperCase(), size: letterSize, bold: other,
        fill: other && !poor ? c.paper : i >= 0 && i < end ? '#1b1d27' : c.ink });
    }
  }
  (o.extra || []).forEach(([i]) => {
    // the read has more bases here
    if (i < s.from || i > s.to + 1) return;
    out.push({ kind: 'rect', x: s.xOf(i) - 0.8, y: y - 1, w: 1.6, h: h + 2, fill: c.ink });
    out.push({ kind: 'rect', x: s.xOf(i) - 2.4, y: y - 1, w: 4.8, h: 1.4, fill: c.ink });
    out.push({ kind: 'rect', x: s.xOf(i) - 2.4, y: y + h - 0.4, w: 4.8, h: 1.4, fill: c.ink });
  });
  return out;
};

export const LIGHT: PileupColours & { back: string } = { motif: '', flank: '#d5d8e1', ink: '#1b1d27', paper: '#ffffff', muted: '#6b7084', back: '#ffffff' };
export const DARK: PileupColours & { back: string } = { motif: '', flank: '#434858', ink: '#eceef4', paper: '#15161c', muted: '#a2a8b9', back: '#15161c' };

const escape = (s: string) => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
const n = (x: number) => String(Math.round(x * 100) / 100);

/** The pileup as a standalone SVG, for a paper, a slide or the batch export. */
export const pileupFigure = (
  d: PileupData, o: Pick<FigureOptions, 'range' | 'title' | 'legend' | 'dark' | 'transparent' | 'widthMm' | 'textPt'> & { colour: string },
): { svg: string; width: number; height: number } => {
  const c = { ...(o.dark ? DARK : LIGHT), motif: o.colour };
  const f = (o.textPt * 96) / 72;
  const width = o.widthMm * PX_PER_MM;
  const pad = f * 0.6;
  const k = Math.max(1, d.unit.length);
  const [from, to] = o.range || pileupRange(d);
  const ppb = (width - 2 * pad) / (to - from + 1);
  const scale: Scale = { xOf: col => pad + (col - from) * ppb, ppb, from, to };
  const out: string[] = [];
  const add = (shapes: Shape[]) => shapes.forEach(s => out.push(s.kind === 'rect'
    ? `<rect x="${n(s.x)}" y="${n(s.y)}" width="${n(s.w)}" height="${n(s.h)}" fill="${s.fill}"${s.opacity !== undefined && s.opacity < 1 ? ` opacity="${s.opacity}"` : ''}/>`
    : `<text x="${n(s.x)}" y="${n(s.y + s.size * 0.35)}" font-size="${n(s.size)}" text-anchor="middle" font-family="Menlo, Consolas, monospace"${s.bold ? ' font-weight="600"' : ''} fill="${s.fill}">${s.text}</text>`));
  const words = (x: number, y: number, text: string, size = f, bold = false, fill = c.ink) => out.push(
    `<text x="${n(x)}" y="${n(y)}" font-size="${n(size)}"${bold ? ' font-weight="600"' : ''} fill="${fill}">${escape(text)}</text>`);
  let y = pad;
  if (o.title) { words(pad, y + f * 1.05, o.title, f * 1.2, true); y += f * 2.1; }
  if (o.legend) {
    let x = pad;
    [[c.motif, shortMotif(d.unit)], [c.flank, 'Beside the repeat'], [c.ink, 'Another base']].forEach(([fill, label]) => {
      out.push(`<rect x="${n(x)}" y="${n(y + f * 0.15)}" width="${n(f * 0.8)}" height="${n(f * 0.8)}" fill="${fill}"/>`);
      words(x + f * 1.15, y + f * 0.85, label, f * 0.88, false, c.muted);
      x += f * (2.3 + label.length * (fill === c.motif ? 0.56 : 0.42));
    });
    y += f * 2;
  }
  const bar = f * 0.55;
  const letter = ppb >= f * 0.5 ? Math.min(bar, ppb * 1.3) : 0;
  d.panels.forEach(p => {
    words(pad, y + f, panelTitle(p), f, true);
    words(pad, y + f * 2.1, panelReads(p), f * 0.88, false, c.muted);
    y += f * 2.6;
    add(barShapes(p.allele, p.copies, k, scale, y, f * 1.1, c, letter ? Math.min(f, ppb * 1.3) : 0));
    y += f * 1.6;
    packRows(p.reads.filter(r => r.start <= to && r.start + r.bases.length > from)).forEach(row => {
      row.forEach(r => add(barShapes(r, p.copies, k, scale, y, bar, c, letter)));
      y += f * 0.72;
    });
    y += f * 0.9;
  });
  const height = y + pad;
  return { width, height, svg: `<svg xmlns="http://www.w3.org/2000/svg" width="${n(width / PX_PER_MM)}mm" height="${n(height / PX_PER_MM)}mm" viewBox="0 0 ${n(width)} ${n(height)}" font-family="Helvetica, Arial, sans-serif">`
    + `${o.transparent ? '' : `<rect width="100%" height="100%" fill="${c.back}"/>`}${out.join('')}</svg>` };
};
