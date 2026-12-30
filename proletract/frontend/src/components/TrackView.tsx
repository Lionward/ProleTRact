import React, { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import FigureExport from './FigureExport';
import Icon from './Icon';
import { useTheme } from '../contexts/ThemeContext';
import { AlleleMethylation } from '../lib/trRecord';
import { AlleleInterpretation, shortMotif } from '../lib/interpretation';
import { motifColorMap } from '../lib/motifColors';
import { TrackPart, buildSegments, collapseRuns, rulerTicks, segmentAt, trackParts } from '../lib/trackLayout';
import './AlleleTracks.css';

export interface Track {
  key: string;
  label: string;
  reference?: boolean;
  state: 'present' | 'deleted' | 'nocall';
  /** Shown in a figure in place of a repeat */
  message?: string;
  sequence: string;
  /** Bases of the repeat, anchor base excluded. */
  length: number;
  parts: TrackPart[];
  runs: Array<{ start: number; end: number; motifId: number; copies: number }>;
  copies: number;
  coverage: number;
  /** Copy number written in the VCF. */
  cn: string | number | null;
  reads?: number;
  readsOfLocus?: boolean;
  methylation?: AlleleMethylation | null;
  interp?: AlleleInterpretation | null;
  /** The caller only counted the copies: no bases are drawn */
  plain?: boolean;
  /** One of many reads: a thin row */
  thin?: boolean;
  /** Side on which a read ends inside the repeat, so the allele goes on there */
  open?: 'left' | 'right';
}

const RULER_H = 26;
/** Widest zoom: one letter per base with room to read it. */
const MAX_PX_PER_BP = 18;
const LETTER_PX = 8;
const MOTIF_INK = '#1b1d27';
const LEGEND_MAX = 10;

export const buildTrack = (
  base: Pick<Track, 'key' | 'label' | 'reference' | 'cn' | 'reads' | 'readsOfLocus' | 'methylation' | 'interp'>,
  state: Track['state'], sequence: string, spans: string, motifIds: string[], motifs: string[], hasAnchor: boolean,
): Track => {
  if (state !== 'present') return { ...base, state, sequence: '', length: 0, parts: [], runs: [], copies: 0, coverage: 0 };
  const parts = trackParts(sequence, spans, motifIds, motifs, hasAnchor);
  const runs = collapseRuns(buildSegments(sequence.length, spans, motifIds))
    .flatMap(b => (b.kind === 'run' ? [{ start: b.start, end: b.end, motifId: b.motifId, copies: b.copies }] : []));
  const length = sequence.length - (hasAnchor ? 1 : 0);
  const motifParts = parts.filter(p => p.type === 'motif');
  const covered = motifParts.reduce((n, p) => n + p.end - p.start + 1, 0);
  return { ...base, state, sequence, length, parts, runs, copies: motifParts.length, coverage: length ? Math.round((100 * covered) / length) : 0 };
};

const describe = (t: Track, motifs: string[]): string => {
  if (t.state === 'nocall') return `${t.label}: ${t.message ?? 'no call'}`;
  if (t.state === 'deleted') return `${t.label}: repeat deleted`;
  if (t.parts.some(p => p.type === 'unknown')) return `${t.label}: ${t.length} bp, bases not in the VCF`;
  const n = t.parts.filter(p => p.type === 'interruption').length;
  return `${t.label}: ${t.length} bp, ${t.copies} motif copies of ${motifs.map(m => shortMotif(m)).join(', ')}, ${n} interruption${n === 1 ? '' : 's'}`;
};

interface Props {
  title: string;
  tracks: Track[];
  motifs: string[];
  /** The sequences start with the reference base before the repeat. */
  hasAnchor: boolean;
  /** Many rows: thin bars without labels on them. */
  compact?: boolean;
  /** A new value (another locus) resets the zoom. */
  resetKey: unknown;
  renderSide: (t: Track) => React.ReactNode;
  renderMeta: (t: Track) => React.ReactNode;
  /** Text shown instead of a bar for a missing or deleted allele. */
  message: (t: Track) => string;
  /** Extra controls between the legend and the zoom. */
  controls?: React.ReactNode;
  /** Vertical marker, in bases of the repeat. */
  guide?: { bp: number; label: string } | null;
  isHighlighted?: (t: Track) => boolean;
  onRowClick?: (t: Track) => void;
  footer?: React.ReactNode;
  /** Name of the locus; with it the tracks can be saved as a figure. */
  figureName?: string;
}

/**
 * Alleles on one base-pair scale. All tracks scroll and zoom together, from the
 * whole allele down to single letters. Only the visible part is drawn, so
 * alleles of many kb stay fast. Used for one sample (AlleleTracks) and for the
 * alleles of a cohort (CohortTracks).
 */
const TrackView: React.FC<Props> = ({
  title, tracks, motifs, hasAnchor, compact = false, resetKey, renderSide, renderMeta, message, controls, guide,
  isHighlighted, onRowClick, footer, figureName,
}) => {
  const { theme } = useTheme();
  const colors = useMemo(() => motifColorMap(motifs), [motifs]);
  const rowHeight = useCallback((t: Track) => (t.thin ? 13 : compact ? 24 : 48), [compact]);
  const tracksHeight = tracks.reduce((h, t) => h + rowHeight(t), 0);

  const axisLength = Math.max(1, ...tracks.map(t => t.sequence.length));
  const scrollRef = useRef<HTMLDivElement>(null);
  const canvases = useRef<Array<HTMLCanvasElement | null>>([]);
  const rulerRef = useRef<HTMLCanvasElement>(null);
  const [width, setWidth] = useState(0);
  const [scrollLeft, setScrollLeft] = useState(0);
  /** 0 = whole allele, 1 = single bases */
  const [zoom, setZoom] = useState(0);
  const [hover, setHover] = useState<{ track: number; index: number } | null>(null);
  const [allMotifs, setAllMotifs] = useState(false);

  // room for the arrow heads of reads that go on to the right
  const arrows = tracks.some(t => t.open === 'right') ? 8 : 0;
  const fit = Math.min(MAX_PX_PER_BP, width > 0 ? (width - arrows) / axisLength : 1);
  const canZoom = MAX_PX_PER_BP / fit > 1.05;
  const pxPerBp = fit * Math.pow(MAX_PX_PER_BP / fit, zoom);
  const contentWidth = zoom === 0 ? width : Math.ceil(axisLength * pxPerBp) + arrows;

  useLayoutEffect(() => {
    const el = scrollRef.current;
    if (!el) return;
    const measure = () => setWidth(el.clientWidth);
    measure();
    if (typeof ResizeObserver === 'undefined') return;
    const ro = new ResizeObserver(measure);
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  // A new locus starts with the whole allele in view
  useEffect(() => { setZoom(0); setHover(null); setAllMotifs(false); }, [resetKey]);

  // Keep the base under the pointer (or the middle) in place while zooming. From the whole allele,
  // zoom to the start: the middle of the longest allele can be past the end of the others.
  const keep = useRef<{ base: number; x: number } | null>(null);
  const zoomTo = useCallback((next: number, x?: number) => {
    const el = scrollRef.current;
    const at = x ?? (zoom === 0 ? 0 : (el?.clientWidth ?? 0) / 2);
    if (el) keep.current = { base: (el.scrollLeft + at) / pxPerBp, x: at };
    setZoom(Math.min(1, Math.max(0, next)));
  }, [pxPerBp, zoom]);
  useLayoutEffect(() => {
    const el = scrollRef.current;
    if (!el || !keep.current) return;
    el.scrollLeft = keep.current.base * pxPerBp - keep.current.x;
    keep.current = null;
    setScrollLeft(el.scrollLeft);
  }, [pxPerBp]);

  // Ctrl/Cmd + wheel (and trackpad pinch) zooms; needs a non-passive listener
  const wheel = useRef<(e: WheelEvent) => void>(() => undefined);
  wheel.current = e => {
    if (!(e.ctrlKey || e.metaKey) || !canZoom) return;
    e.preventDefault();
    const left = scrollRef.current?.getBoundingClientRect().left ?? 0;
    zoomTo(zoom - e.deltaY * 0.004, e.clientX - left);
  };
  useEffect(() => {
    const el = scrollRef.current;
    if (!el) return;
    const on = (e: WheelEvent) => wheel.current(e);
    el.addEventListener('wheel', on, { passive: false });
    return () => el.removeEventListener('wheel', on);
  }, []);

  useEffect(() => {
    if (width <= 0) return;
    const css = getComputedStyle(document.documentElement);
    const token = (name: string) => css.getPropertyValue(name).trim();
    const ink = token('--text-primary');
    const paper = token('--surface-1');
    const muted = token('--text-muted');
    const line = token('--border-strong');
    const dpr = window.devicePixelRatio || 1;
    const prepare = (canvas: HTMLCanvasElement | null, h: number) => {
      const ctx = canvas?.getContext('2d');
      if (!canvas || !ctx) return null;
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(h * dpr);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.textBaseline = 'middle';
      ctx.textAlign = 'center';
      return ctx;
    };
    const mono = `ui-monospace, "SFMono-Regular", Menlo, Consolas, monospace`;
    const xOf = (index: number) => index * pxPerBp - scrollLeft;
    const firstBase = Math.max(0, Math.floor(scrollLeft / pxPerBp));
    const lastBase = Math.ceil((scrollLeft + width) / pxPerBp);
    const letters = pxPerBp >= LETTER_PX;

    tracks.forEach((t, i) => {
      if (t.state !== 'present') return;
      const rowH = rowHeight(t);
      const barH = t.thin ? 10 : compact ? 16 : 26;
      const barY = (rowH - barH) / 2;
      const overhang = t.thin ? 1.5 : compact ? 2 : 4;
      const ctx = prepare(canvases.current[i], rowH);
      if (!ctx) return;
      const from = Math.max(0, segmentAt(t.parts, Math.min(firstBase, t.sequence.length - 1)));
      const letterSize = Math.min(t.thin ? 9.5 : compact ? 11 : 13, pxPerBp * 1.15);
      // Runs whose units are too narrow to name are drawn as one block with the copy count.
      // The width of the whole run decides, so scrolling does not switch between the two.
      const countFont = '600 11px -apple-system, "Segoe UI", Roboto, Arial, sans-serif';
      ctx.font = countFont;
      const collapsed = (letters && !t.plain) || compact ? [] : t.runs.filter(r => {
        if (r.end < firstBase || r.start > lastBase) return false;
        const name = motifs[r.motifId] || '';
        if (t.plain && name.length * pxPerBp >= String(r.copies).length * 6.7 + 5) return false;
        if (!t.plain && name.length <= 12 && name.length * pxPerBp > name.length * 6.7 + 6) return false;
        return (r.end - r.start + 1) * pxPerBp >= ctx.measureText(`×${r.copies}`).width + 14;
      });
      let next = 0;
      for (let k = from; k < t.parts.length && t.parts[k].start <= lastBase; k++) {
        const p = t.parts[k];
        while (next < collapsed.length && collapsed[next].end < p.start) next++;
        if (p.type === 'motif' && next < collapsed.length && p.start >= collapsed[next].start) continue;
        const x = xOf(p.start);
        const w = (p.end - p.start + 1) * pxPerBp;
        const gap = w > 5 ? 1.5 : w > 3 ? 0.75 : 0;
        const color = (p.motifId !== undefined && colors[p.motifId]) || '#A3A3B0';
        let text = MOTIF_INK;
        let y = barY;
        let h = barH;
        ctx.globalAlpha = 1;
        if (p.type === 'interruption') {
          // Taller and in the text colour: visible in any palette, never a clinical colour
          ctx.fillStyle = ink; text = paper; y -= overhang; h += 2 * overhang;
        } else if (p.type === 'anchor') {
          if (t.plain || t.sequence[p.start] === ' ') continue;
          ctx.fillStyle = 'transparent'; text = muted;
        } else if (p.type === 'unknown') {
          ctx.fillStyle = muted; ctx.globalAlpha = 0.35;
        } else {
          ctx.fillStyle = color;
          if (p.type === 'partial') { ctx.globalAlpha = 0.45; text = ink; }
        }
        const bw = Math.max(w - gap, p.type === 'interruption' ? 2 : 0.6);
        ctx.beginPath();
        if (w > 8 && ctx.roundRect) ctx.roundRect(x, y, bw, h, t.thin ? 2 : 3); else ctx.rect(x, y, bw, h);
        ctx.fill();
        ctx.globalAlpha = 1;
        if (t.plain && p.type === 'motif') {
          // the number of the copy, never bases that nobody has seen
          const label = String(p.copy);
          if (compact || w < label.length * 6.7 + 5) continue;
          ctx.fillStyle = text;
          ctx.font = countFont;
          ctx.fillText(label, x + (w - gap) / 2, rowH / 2 + 0.5);
        } else if (letters && p.type !== 'unknown') {
          ctx.fillStyle = text;
          ctx.font = `${p.type === 'interruption' ? 600 : 500} ${letterSize}px ${mono}`;
          for (let b = Math.max(p.start, firstBase); b <= Math.min(p.end, lastBase); b++) {
            ctx.fillText(t.sequence[b], xOf(b) + pxPerBp / 2 - gap / 2, rowH / 2 + 0.5);
          }
        } else if (p.type === 'motif' && !compact) {
          const name = motifs[p.motifId ?? 0] || '';
          if (name.length <= 12 && w > name.length * 6.7 + 6) {
            ctx.fillStyle = text;
            ctx.font = `500 11px ${mono}`;
            ctx.fillText(name, x + (w - gap) / 2, rowH / 2 + 0.5);
          }
        }
      }
      collapsed.forEach(r => {
        const x = xOf(r.start);
        const bw = (r.end - r.start + 1) * pxPerBp - 1.5;
        ctx.fillStyle = colors[r.motifId] || '#A3A3B0';
        ctx.beginPath();
        if (ctx.roundRect) ctx.roundRect(x, barY, bw, barH, 3); else ctx.rect(x, barY, bw, barH);
        ctx.fill();
        // the count stays in the visible part of the block
        const x0 = Math.max(0, x);
        const x1 = Math.min(width, x + bw);
        const label = `×${r.copies}`;
        ctx.font = countFont;
        if (x1 - x0 < ctx.measureText(label).width + 4) return;
        ctx.fillStyle = MOTIF_INK;
        ctx.fillText(label, (x0 + x1) / 2, rowH / 2 + 0.5);
      });
      if (t.open) {
        // an arrow head on the side where the read stops but the repeat goes on
        const right = t.open === 'right';
        const x = xOf(right ? t.sequence.length : t.parts[0]?.type === 'anchor' ? t.parts[0].end + 1 : 0);
        const d = right ? 5 : -5;
        ctx.fillStyle = ink;
        ctx.beginPath();
        ctx.moveTo(x + d * 0.3, barY); ctx.lineTo(x + d * 1.3, rowH / 2); ctx.lineTo(x + d * 0.3, barY + barH);
        ctx.fill();
      }
    });

    const ctx = prepare(rulerRef.current, RULER_H);
    if (ctx) {
      const offset = hasAnchor ? 0 : 1; // index -> position in the repeat
      ctx.strokeStyle = line;
      ctx.beginPath();
      ctx.moveTo(Math.max(0, xOf(1 - offset)), 0.5);
      ctx.lineTo(Math.min(width, xOf(axisLength)), 0.5);
      ctx.stroke();
      ctx.fillStyle = muted;
      ctx.font = '11px -apple-system, "Segoe UI", Roboto, Arial, sans-serif';
      const visibleTo = Math.min(axisLength - 1 + offset, lastBase + offset);
      let previous = -Infinity;
      rulerTicks(Math.max(1, firstBase + offset), visibleTo, width / 70).forEach(pos => {
        const x = xOf(pos - offset) + pxPerBp / 2;
        const label = pos.toLocaleString('en-US');
        const half = ctx.measureText(label).width / 2;
        const cx = Math.min(width - half, Math.max(half, x));
        if (cx - half < previous + 8) return;
        previous = cx + half;
        ctx.beginPath();
        ctx.moveTo(x, 0); ctx.lineTo(x, 5);
        ctx.stroke();
        ctx.fillText(label, cx, 14);
      });
    }
  }, [tracks, colors, motifs, width, pxPerBp, scrollLeft, axisLength, hasAnchor, theme, compact, rowHeight]);

  const drag = useRef<{ x: number; left: number } | null>(null);
  const onMove = (track: number) => (e: React.PointerEvent<HTMLCanvasElement>) => {
    if (drag.current) {
      const el = scrollRef.current;
      if (el) el.scrollLeft = drag.current.left - (e.clientX - drag.current.x);
      return;
    }
    const index = Math.floor((e.clientX - e.currentTarget.getBoundingClientRect().left + scrollLeft) / pxPerBp);
    setHover(index >= 0 && index < tracks[track].sequence.length ? { track, index } : null);
  };
  const [dragging, setDragging] = useState(false);
  const startDrag = (e: React.PointerEvent<HTMLCanvasElement>) => {
    if (contentWidth <= width || e.pointerType === 'touch') return;
    e.currentTarget.setPointerCapture(e.pointerId);
    drag.current = { x: e.clientX, left: scrollRef.current?.scrollLeft ?? 0 };
    setDragging(true);
    setHover(null);
  };
  const endDrag = () => { drag.current = null; setDragging(false); };

  const onKeyDown = (e: React.KeyboardEvent) => {
    // Arrow keys scroll the tracks here instead of stepping to the next locus
    if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') e.nativeEvent.stopPropagation();
    else if (e.key === '+' || e.key === '=') { e.preventDefault(); zoomTo(zoom + 0.2); }
    else if (e.key === '-') { e.preventDefault(); zoomTo(zoom - 0.2); }
  };

  const readout = (): React.ReactNode => {
    if (!hover) return canZoom ? 'Hover a repeat unit for details. Ctrl/⌘ + scroll zooms, drag to move.' : 'Hover a repeat unit for details.';
    const t = tracks[hover.track];
    const p = t?.parts[segmentAt(t.parts, hover.index)];
    if (!t || !p) return null;
    const shift = hasAnchor ? 0 : 1;
    const from = p.start + shift;
    const to = p.end + shift;
    const seq = t.sequence.slice(p.start, p.end + 1);
    const text = seq.length > 40 ? `${seq.slice(0, 40)}…` : seq;
    const where = from === to ? `base ${from}` : `bases ${from.toLocaleString('en-US')}–${to.toLocaleString('en-US')}`;
    if (t.plain && p.type === 'motif') return <><strong>{t.label}</strong> · {shortMotif(motifs[p.motifId ?? 0])} copy {p.copy} of {t.copies} · the caller counts the copies, it does not write their bases</>;
    if (p.type === 'anchor' && !text.trim()) return <><strong>{t.label}</strong> · the read ends inside the repeat</>;
    if (p.type === 'unknown') return <><strong>{t.label}</strong> · {t.length.toLocaleString('en-US')} bp, the bases are not in the VCF</>;
    if (p.type === 'anchor' && text === 'N') return <><strong>{t.label}</strong> · the base before the repeat, not in the VCF</>;
    if (p.type === 'anchor') return <><strong>{t.label}</strong> · anchor base <code>{text}</code>, the reference base before the repeat</>;
    const motif = p.motifId !== undefined ? shortMotif(motifs[p.motifId]) : '';
    return (
      <>
        <strong>{t.label}</strong> · {p.type === 'motif' ? <>{motif} copy {p.copy} of {t.copies}</>
          : p.type === 'partial' ? <>partial copy of {motif}</> : <>interruption</>} · <code>{text}</code> · {where}
      </>
    );
  };

  const [figure, setFigure] = useState<{ view: [number, number] | null } | null>(null);
  const figureData = useMemo(() => ({
    tracks, motifs, colors, hasAnchor, compact, guide, highlighted: new Set(tracks.filter(t => isHighlighted?.(t)).map(t => t.key)),
  // isHighlighted is rebuilt on every render; the rows are taken when the dialog opens
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }), [tracks, motifs, colors, hasAnchor, compact, guide, figure]);
  const closeFigure = useCallback(() => setFigure(null), []);
  const openFigure = () => setFigure({
    view: zoom > 0 ? [Math.floor(scrollLeft / pxPerBp), Math.min(axisLength, Math.ceil((scrollLeft + width) / pxPerBp)) - 1] : null,
  });

  const has = (type: TrackPart['type']) => tracks.some(t => t.parts.some(p => p.type === type));
  const shownMotifs = allMotifs ? motifs : motifs.slice(0, LEGEND_MAX);

  const repeatLength = axisLength - (hasAnchor ? 1 : 0);
  const guideX = guide && guide.bp <= repeatLength ? (guide.bp + (hasAnchor ? 1 : 0)) * pxPerBp - scrollLeft : null;
  const rowClass = (t: Track) => `at-row ${t.reference ? 'reference' : ''} ${t.thin ? 'thin' : ''} ${isHighlighted?.(t) ? 'highlighted' : ''} ${onRowClick && !t.reference ? 'clickable' : ''}`;

  return (
    <section className="allele-tracks card" aria-label={title}>
      <header className={`at-head ${compact && motifs.length > 4 ? 'many' : ''}`}>
        <h3>{title}</h3>
        <div className="at-legend" aria-label="Legend">
          {shownMotifs.map((m, i) => (
            <span key={i} title={`${m} (${m.length} bp motif)`}><i style={{ background: colors[i] }} /><code>{shortMotif(m)}</code></span>
          ))}
          {motifs.length > LEGEND_MAX && (
            <button type="button" className="at-text-button" onClick={() => setAllMotifs(a => !a)}>
              {allMotifs ? 'Show fewer' : `${motifs.length - LEGEND_MAX} more motifs`}
            </button>
          )}
          {has('interruption') && <span title="Bases that match no motif of this locus"><i className="at-interruption" />Interruption</span>}
          {has('partial') && <span title="Incomplete motif copy at the end of the repeat"><i className="at-partial" />Partial copy</span>}
          {has('unknown') && <span title="The caller gives the length of these alleles, not their bases"><i className="at-unknown" />Bases not in the VCF</span>}
          {guide && <span title="Threshold length for a repeat of the disease motif only"><i className="at-guide-key" />{guide.label}{guide.bp > repeatLength ? ' (longer than shown)' : ''}</span>}
        </div>
        {controls}
        {canZoom && (
          <div className="at-zoom" role="group" aria-label="Zoom">
            <button type="button" onClick={() => zoomTo(0)} disabled={zoom === 0} title="Show the whole allele">Fit</button>
            <button type="button" className="at-icon-button" onClick={() => zoomTo(zoom - 0.2)} disabled={zoom === 0} aria-label="Zoom out"><Icon name="minus" /></button>
            <input type="range" min={0} max={1} step={0.01} value={zoom} onChange={e => zoomTo(Number(e.target.value))} aria-label="Zoom level" />
            <button type="button" className="at-icon-button" onClick={() => zoomTo(zoom + 0.2)} disabled={zoom === 1} aria-label="Zoom in"><Icon name="plus" /></button>
            <button type="button" onClick={() => zoomTo(1)} disabled={zoom === 1} title="Zoom to single bases">Bases</button>
          </div>
        )}
        {figureName !== undefined && (
          <button type="button" className="at-figure" onClick={openFigure} title="Save these alleles as an image for a paper or a slide"><Icon name="image" /> Figure</button>
        )}
      </header>

      <div className={`at-grid ${compact ? 'compact' : ''}`}>
        <div className="at-side">
          {tracks.map(t => (
            <div key={t.key} className={rowClass(t)} style={{ height: rowHeight(t) }} title={t.interp?.note || (t.thin ? t.label : undefined)}
              onClick={onRowClick && !t.reference ? () => onRowClick(t) : undefined}>
              {renderSide(t)}
            </div>
          ))}
        </div>

        <div className={`at-scroll ${contentWidth > width ? 'pannable' : ''} ${dragging ? 'dragging' : ''}`} ref={scrollRef}
          tabIndex={0} role="group" aria-label="Allele tracks, one base-pair scale"
          onScroll={e => { setScrollLeft(e.currentTarget.scrollLeft); setHover(null); }} onKeyDown={onKeyDown}>
          <div style={{ width: contentWidth || '100%' }}>
            <div className="at-view" style={{ width: width || '100%' }} onPointerLeave={() => setHover(null)}>
              {tracks.map((t, i) => (t.state === 'present' ? (
                <canvas key={t.key} ref={el => { canvases.current[i] = el; }} className={isHighlighted?.(t) ? 'highlighted' : undefined}
                  style={{ width: '100%', height: rowHeight(t) }}
                  role="img" aria-label={describe(t, motifs)}
                  onPointerMove={onMove(i)} onPointerDown={startDrag} onPointerUp={endDrag} onPointerCancel={endDrag} />
              ) : (
                <div key={t.key} className={`at-message ${isHighlighted?.(t) ? 'highlighted' : ''}`} style={{ height: rowHeight(t) }}>{message(t)}</div>
              )))}
              <canvas ref={rulerRef} style={{ width: '100%', height: RULER_H }} aria-hidden="true" />
              {guideX !== null && guideX >= 0 && guideX <= width && <div className="at-guide" style={{ left: guideX, height: tracksHeight }} />}
              {hover && <div className="at-cursor" style={{ left: (hover.index + 0.5) * pxPerBp - scrollLeft, height: tracksHeight }} />}
            </div>
          </div>
        </div>

        <div className="at-side at-meta">
          {tracks.map(t => <div key={t.key} className={rowClass(t)} style={{ height: rowHeight(t) }}>{renderMeta(t)}</div>)}
        </div>
      </div>
      <div className="at-readout">{readout()}</div>
      {footer}
      {figure && <FigureExport data={figureData} view={figure.view} name={figureName || ''} onClose={closeFigure} />}
    </section>
  );
};

export default TrackView;
