import { AlleleInterpretation, CATEGORY_COLOR, CATEGORY_LABEL, isNotable, shortMotif } from './interpretation';
import { TrackPart, rulerTicks, segmentAt } from './trackLayout';

/** The part of a track that a figure needs (see Track in TrackView). */
export interface FigureTrack {
  key: string;
  label: string;
  reference?: boolean;
  state: 'present' | 'deleted' | 'nocall';
  sequence: string;
  length: number;
  parts: TrackPart[];
  runs: Array<{ start: number; end: number; motifId: number; copies: number }>;
  copies: number;
  cn: string | number | null;
  reads?: number;
  /** `reads` counts the whole locus, not this allele */
  readsOfLocus?: boolean;
  interp?: AlleleInterpretation | null;
  thin?: boolean;
  /** The caller only counted the copies: no bases are drawn */
  plain?: boolean;
  open?: 'left' | 'right';
  /** Drawn in place of a repeat */
  message?: string;
}

export interface FigureOptions {
  tracks: FigureTrack[];
  motifs: string[];
  colors: { [idx: number]: string };
  hasAnchor: boolean;
  compact: boolean;
  guide?: { bp: number; label: string } | null;
  /** Keys of rows to emphasise */
  highlighted?: Set<string>;
  /** First and last base to draw, as indices into the allele strings; default: everything */
  range?: [number, number] | null;
  title?: string;
  legend: boolean;
  dark: boolean;
  transparent: boolean;
  widthMm: number;
  /** Text size in points */
  textPt: number;
  /** Width of a text in px, for a font size in px */
  measure?: (text: string, size: number, mono: boolean, bold: boolean) => number;
}

export const PX_PER_MM = 96 / 25.4;
const SANS = 'Helvetica, Arial, sans-serif';
const MONO = 'Menlo, Consolas, "Courier New", monospace';
const LIGHT = { paper: '#ffffff', ink: '#1b1d27', soft: '#474c5e', muted: '#6b7084', line: '#8d91a3', bad: '#ef4444' };
const DARK = { paper: '#15161c', ink: '#eceef4', soft: '#bcc1cf', muted: '#a2a8b9', line: '#6d7286', bad: '#ef4444' };
const MOTIF_INK = '#1b1d27';

const escape = (s: string) => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const n = (x: number) => String(Math.round(x * 100) / 100);
const approximate = (text: string, size: number, mono: boolean) => text.length * size * (mono ? 0.602 : 0.56);

const sizeText = (t: FigureTrack): string => {
  const units = t.interp?.units;
  if (units != null && (units > 0 || !t.copies)) return `${units} ${t.interp?.variant_unit ? 'pathogenic units' : 'units'}`;
  const copies = t.cn || t.copies;
  return copies ? `${copies} copies` : '';
};

/**
 * Allele tracks as a standalone SVG of a given physical width: vector shapes
 * and real text, so it stays sharp in print and can be edited afterwards.
 */
export const trackFigure = (o: FigureOptions): { svg: string; width: number; height: number } => {
  const c = o.dark ? DARK : LIGHT;
  const measure = o.measure || approximate;
  const f = (o.textPt * 96) / 72;
  const small = f * 0.88;
  const width = o.widthMm * PX_PER_MM;
  const pad = f * 0.6;
  const out: string[] = [];
  const text = (x: number, y: number, s: string, a: { size?: number; fill?: string; anchor?: string; bold?: boolean; mono?: boolean } = {}) => {
    out.push(`<text x="${n(x)}" y="${n(y)}" font-size="${n(a.size ?? f)}" fill="${a.fill ?? c.ink}"${a.anchor ? ` text-anchor="${a.anchor}"` : ''}`
      + `${a.bold ? ' font-weight="600"' : ''}${a.mono ? ` font-family="${escape(MONO)}"` : ''}>${escape(s)}</text>`);
  };
  const rect = (x: number, y: number, w: number, h: number, fill: string, r = 0, opacity = 1) => {
    out.push(`<rect x="${n(x)}" y="${n(y)}" width="${n(w)}" height="${n(h)}" fill="${fill}"${r ? ` rx="${n(r)}"` : ''}${opacity < 1 ? ` opacity="${opacity}"` : ''}/>`);
  };

  const category = (t: FigureTrack) => {
    const k = t.interp?.category;
    return k && (!o.compact || isNotable(k)) ? (CATEGORY_LABEL[k] || k).toLowerCase() : '';
  };
  const rows = o.tracks.map(t => {
    if (t.thin) return { t, side: '', sub: '', meta: '', metaSub: '' };
    const size = t.state === 'present' ? sizeText(t) : '';
    const bp = t.state === 'present' ? `${t.length.toLocaleString('en-US')} bp` : '';
    const reads = !t.reference && t.reads !== undefined && t.state === 'present' ? `${t.reads} ${t.reads === 1 ? 'read' : 'reads'}${t.readsOfLocus ? ' (locus)' : ''}` : '';
    return o.compact
      ? { t, side: t.label, sub: category(t), meta: [size, bp].filter(Boolean).join(', '), metaSub: '' }
      : { t, side: t.label, sub: [size, category(t)].filter(Boolean).join(', '), meta: bp, metaSub: reads };
  });

  const strong = (t: FigureTrack) => (o.compact ? !!o.highlighted?.has(t.key) : !t.reference);
  const dots = o.tracks.some(t => t.interp?.category);
  const dot = dots ? f * 1.05 : 0;
  const widest = (xs: number[]) => (xs.length ? Math.max(...xs.map(x => x || 0)) : 0);
  const sideW = widest(rows.map(r => dot + (o.compact
    ? measure(r.side, f, false, true) + (r.sub ? f * 0.6 + measure(r.sub, small, false, false) : 0)
    : Math.max(measure(r.side, f, false, true), measure(r.sub, small, false, false)))));
  const metaW = widest(rows.map(r => Math.max(measure(r.meta, f, false, false), measure(r.metaSub, small, false, false))));
  const left = pad + sideW + f * 0.8;
  const plotW = Math.max(f * 4, width - pad - metaW - f * 0.8 - left);

  const axis = Math.max(1, ...o.tracks.map(t => t.sequence.length));
  const from = Math.max(0, Math.min(o.range?.[0] ?? 0, axis - 1));
  const to = Math.max(from, Math.min(o.range?.[1] ?? axis - 1, axis - 1));
  const ppb = plotW / (to - from + 1);
  const xOf = (index: number) => left + (index - from) * ppb;
  // clipped to the drawn range
  const box = (start: number, end: number): [number, number] => {
    const x0 = xOf(Math.max(start, from));
    return [x0, xOf(Math.min(end, to) + 1) - x0];
  };

  let y = pad;
  if (o.title) {
    text(pad, y + f * 1.05, o.title, { size: f * 1.2, bold: true });
    y += f * 2.1;
  }

  const visible = o.tracks.flatMap(t => t.parts.filter(p => p.end >= from && p.start <= to));
  if (o.legend) {
    const used = new Set(visible.map(p => p.motifId));
    const items: Array<{ label: string; mono: boolean; draw: (x: number, y: number, s: number) => void }> = o.motifs
      .map((m, i) => ({ i, label: shortMotif(m), mono: true, draw: (x: number, yy: number, s: number) => rect(x, yy, s, s, o.colors[i] || '#A3A3B0', s * 0.2) }))
      .filter(m => used.has(m.i));
    if (visible.some(p => p.type === 'interruption')) items.push({ label: 'Interruption', mono: false, draw: (x, yy, s) => rect(x, yy, s, s, c.ink, s * 0.2) });
    if (visible.some(p => p.type === 'partial')) items.push({ label: 'Partial copy (pale)', mono: false, draw: (x, yy, s) => rect(x, yy, s, s, c.line, s * 0.2, 0.45) });
    if (visible.some(p => p.type === 'unknown')) items.push({ label: 'Bases not in the VCF', mono: false, draw: (x, yy, s) => rect(x, yy, s, s, c.line, s * 0.2) });
    if (o.guide) items.push({ label: o.guide.label, mono: false, draw: (x, yy, s) => out.push(`<line x1="${n(x + s / 2)}" x2="${n(x + s / 2)}" y1="${n(yy - 1)}" y2="${n(yy + s + 1)}" stroke="${c.bad}" stroke-width="1.2" stroke-dasharray="3 2"/>`) });
    let x = pad;
    items.forEach(it => {
      const w = f * 1.15 + measure(it.label, small, it.mono, false);
      if (x > pad && x + w > width - pad) { x = pad; y += f * 1.5; }
      it.draw(x, y + f * 0.15, f * 0.8);
      text(x + f * 1.15, y + f * 0.85, it.label, { size: small, fill: c.soft, mono: it.mono });
      x += w + f * 1.1;
    });
    if (items.length) y += f * 2;
  }

  const heightOf = (t: FigureTrack) => f * (t.thin ? 0.62 : o.compact ? 1.55 : 3.1);
  const top = y;
  let below = top;

  rows.forEach(({ t, side, sub, meta, metaSub }) => {
    const rowH = heightOf(t);
    const barH = f * (t.thin ? 0.5 : o.compact ? 1.05 : 1.75);
    const overhang = f * (t.thin ? 0.05 : o.compact ? 0.12 : 0.28);
    // letters in a thin row would be too small to read
    const letters = !t.thin && !t.plain && ppb >= f * 0.55;
    const y0 = below;
    below += rowH;
    const mid = y0 + rowH / 2;
    const one = mid + f * 0.35;
    if (t.interp?.category) out.push(`<circle cx="${n(pad + f * 0.35)}" cy="${n(o.compact || !sub ? mid : mid - f * 0.6)}" r="${n(f * 0.3)}" fill="${CATEGORY_COLOR[t.interp.category] || '#94A3B8'}"/>`);
    const nameFill = t.reference ? c.soft : c.ink;
    if (o.compact) {
      text(pad + dot, one, side, { bold: strong(t), fill: nameFill });
      if (sub) text(pad + sideW, one, sub, { size: small, fill: c.muted, anchor: 'end' });
    } else {
      text(pad + dot, sub ? mid - f * 0.25 : one, side, { bold: strong(t), fill: nameFill });
      if (sub) text(pad + dot, mid + f * 0.95, sub, { size: small, fill: c.muted });
    }
    if (meta) text(width - pad, metaSub ? mid - f * 0.25 : one, meta, { anchor: 'end' });
    if (metaSub) text(width - pad, mid + f * 0.95, metaSub, { size: small, fill: c.muted, anchor: 'end' });
    if (t.state !== 'present') {
      text(left, one, t.message ?? (t.state === 'deleted' ? 'repeat deleted' : 'no call'), { size: small, fill: c.muted });
      return;
    }
    const yb = mid - barH / 2;
    const radius = Math.min(f * 0.25, 3);
    const named = (motifId: number) => {
      const name = o.motifs[motifId] || '';
      return !o.compact && !letters && !t.plain && name.length > 0 && name.length <= 12 && name.length * ppb > measure(name, small, true, false) + f * 0.4;
    };
    // A run whose copies cannot be named is one block with its copy count; one
    // whose copies would be thinner than a hairline is a plain block.
    const blocks = t.runs.filter(r => {
      if (r.end < from || r.start > to || letters || named(r.motifId)) return false;
      const unit = (o.motifs[r.motifId] || ' ').length * ppb;
      return unit < 1.5 || (!o.compact && box(r.start, r.end)[1] >= measure(`×${r.copies}`, f, false, true) + f);
    });
    let next = 0;
    for (let k = Math.max(0, segmentAt(t.parts, Math.min(from, t.sequence.length - 1))); k < t.parts.length && t.parts[k].start <= to; k++) {
      const p = t.parts[k];
      if (p.end < from) continue;
      while (next < blocks.length && blocks[next].end < p.start) next++;
      if (p.type === 'motif' && next < blocks.length && p.start >= blocks[next].start) continue;
      const [x, w] = box(p.start, p.end);
      const gap = w > 5 ? 1 : w > 3 ? 0.5 : 0;
      let ink = MOTIF_INK;
      if (p.type === 'interruption') {
        rect(x, yb - overhang, Math.max(w - gap, 0.8), barH + 2 * overhang, c.ink, w > 6 ? radius : 0);
        ink = c.paper;
      } else if (p.type === 'anchor') {
        if (t.plain || t.sequence[p.start] === ' ') continue;
        ink = c.muted;
      } else if (p.type === 'unknown') {
        rect(x, yb, Math.max(w - gap, 0.4), barH, c.line, w > 6 ? radius : 0);
        continue;
      } else {
        const pale = p.type === 'partial';
        rect(x, yb, Math.max(w - gap, 0.4), barH, o.colors[p.motifId ?? 0] || '#A3A3B0', w > 6 ? radius : 0, pale ? 0.45 : 1);
        if (pale) ink = c.ink;
      }
      if (letters) {
        const size = Math.min(o.compact ? f * 0.85 : f, ppb * 1.3);
        for (let b = Math.max(p.start, from); b <= Math.min(p.end, to); b++) {
          text(xOf(b) + ppb / 2 - gap / 2, mid + size * 0.35, t.sequence[b], { size, fill: ink, anchor: 'middle', mono: true });
        }
      } else if (p.type === 'motif' && p.start >= from && p.end <= to && named(p.motifId ?? 0)) {
        text(x + (w - gap) / 2, mid + small * 0.35, o.motifs[p.motifId ?? 0], { size: small, fill: MOTIF_INK, anchor: 'middle', mono: true });
      }
    }
    blocks.forEach(r => {
      const [x, w] = box(r.start, r.end);
      rect(x, yb, Math.max(w - (w > 5 ? 1 : 0), 0.4), barH, o.colors[r.motifId] || '#A3A3B0', w > 6 ? radius : 0);
      const count = `×${r.copies}`;
      if (!o.compact && w >= measure(count, f, false, true) + f * 0.4) text(x + w / 2, one, count, { fill: MOTIF_INK, anchor: 'middle', bold: true });
    });
    const at = t.open === 'right' ? t.sequence.length : t.parts[0]?.type === 'anchor' ? t.parts[0].end + 1 : 0;
    if (t.open && at >= from && at <= to + 1) {
      const d = t.open === 'right' ? f * 0.35 : -f * 0.35;
      out.push(`<path d="M${n(xOf(at) + d * 0.2)} ${n(yb)}l${n(d)} ${n(barH / 2)}l${n(-d)} ${n(barH / 2)}z" fill="${c.ink}"/>`);
    }
  });

  // ruler, numbered from the first base of the repeat
  const offset = o.hasAnchor ? 0 : 1;
  const end = below;
  if (o.guide) {
    const at = o.guide.bp + (o.hasAnchor ? 1 : 0);
    if (at >= from && at <= to + 1) out.push(`<line x1="${n(xOf(at))}" x2="${n(xOf(at))}" y1="${n(top)}" y2="${n(end)}" stroke="${c.bad}" stroke-width="1.2" stroke-dasharray="4 3"/>`);
  }
  const ruler = end + f * 0.4;
  out.push(`<path d="M${n(xOf(Math.max(from, 1 - offset)))} ${n(ruler)}H${n(left + plotW)}" stroke="${c.line}" fill="none" stroke-width="0.8"/>`);
  const unitW = measure(' bp', small, false, false);
  let previous = -Infinity;
  const ticks = rulerTicks(Math.max(1, from + offset), to + offset, plotW / (f * 5));
  ticks.forEach((pos, i) => {
    const x = xOf(pos - offset) + ppb / 2;
    const label = pos.toLocaleString('en-US') + (i === ticks.length - 1 ? ' bp' : '');
    const half = measure(label, small, false, false) / 2;
    const cx = Math.min(width - pad - half, x + (i === ticks.length - 1 ? unitW / 2 : 0));
    if (cx - half < previous + f * 0.5) return;
    previous = cx + half;
    out.push(`<path d="M${n(x)} ${n(ruler)}v${n(f * 0.35)}" stroke="${c.line}" stroke-width="0.8"/>`);
    text(cx, ruler + f * 1.35, label, { size: small, fill: c.muted, anchor: 'middle' });
  });

  const height = ruler + f * 1.7 + pad * 0.5;
  const background = o.transparent ? '' : `<rect width="100%" height="100%" fill="${c.paper}"/>`;
  return {
    width, height,
    svg: `<svg xmlns="http://www.w3.org/2000/svg" width="${n(width / PX_PER_MM)}mm" height="${n(height / PX_PER_MM)}mm" viewBox="0 0 ${n(width)} ${n(height)}" font-family="${SANS}">${background}${out.join('')}</svg>`,
  };
};

/** Write the print resolution into a PNG (pHYs chunk), so it is placed at its real size. */
export const withDpi = (png: Uint8Array, dpi: number): Uint8Array => {
  const chunk = new Uint8Array(21);
  const view = new DataView(chunk.buffer);
  view.setUint32(0, 9);
  chunk.set([0x70, 0x48, 0x59, 0x73], 4); // "pHYs"
  const perMetre = Math.round(dpi / 0.0254);
  view.setUint32(8, perMetre);
  view.setUint32(12, perMetre);
  chunk[16] = 1; // unit: metre
  let crc = 0xffffffff;
  for (let i = 4; i < 17; i++) {
    crc ^= chunk[i];
    for (let k = 0; k < 8; k++) crc = crc & 1 ? (crc >>> 1) ^ 0xedb88320 : crc >>> 1;
  }
  view.setUint32(17, (crc ^ 0xffffffff) >>> 0);
  const at = 33; // after the signature and IHDR
  const out = new Uint8Array(png.length + chunk.length);
  out.set(png.subarray(0, at));
  out.set(chunk, at);
  out.set(png.subarray(at), at + chunk.length);
  return out;
};
