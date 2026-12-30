import React, { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import FigureExport from './FigureExport';
import Icon from './Icon';
import { useTheme } from '../contexts/ThemeContext';
import { shortMotif } from '../lib/interpretation';
import { motifColorMap } from '../lib/motifColors';
import { DARK, LIGHT, PileupData, PileupRead, barShapes, packRows, panelReads, panelTitle, pileupFigure, pileupRange } from '../lib/pileup';
import { rulerTicks } from '../lib/trackLayout';
import './ReadPileup.css';

interface Props { data: PileupData; name: string; caller: string }

const MAX_PX_PER_BP = 14;
const LETTER_PX = 7.5;
const ALLELE_H = 18;
const ROW_H = 13;
const BAR_H = 10;
const HEAD_GAP = 6;
const RULER_H = 24;

/** The reads of a short-read caller, lined up along each allele with the sequence beside the repeat. */
const ReadPileup: React.FC<Props> = ({ data, name, caller }) => {
  const { theme } = useTheme();
  const k = Math.max(1, data.unit.length);
  const colour = useMemo(() => motifColorMap([data.unit])[0], [data.unit]);
  const panels = useMemo(() => data.panels.map(p => ({ p, rows: packRows(p.reads) })), [data]);
  const [from, to] = useMemo(() => pileupRange(data), [data]);
  const span = to - from + 1;

  const scrollRef = useRef<HTMLDivElement>(null);
  const canvases = useRef<Array<HTMLCanvasElement | null>>([]);
  const ruler = useRef<HTMLCanvasElement>(null);
  const [width, setWidth] = useState(0);
  const [scrollLeft, setScrollLeft] = useState(0);
  const [zoom, setZoom] = useState(0);
  const [hover, setHover] = useState<{ read: PileupRead; panel: number; column: number } | null>(null);
  const [figure, setFigure] = useState<{ view: [number, number] | null } | null>(null);

  const fit = width > 0 ? Math.min(MAX_PX_PER_BP, width / span) : 1;
  const ppb = fit * Math.pow(MAX_PX_PER_BP / fit, zoom);
  const contentWidth = zoom === 0 ? width : Math.ceil(span * ppb);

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
  useEffect(() => { setZoom(0); setHover(null); }, [data]);

  // zooming keeps the base under the pointer in place; from the whole view, the start of the repeat
  const keep = useRef<{ column: number; x: number } | null>(null);
  const zoomTo = useCallback((next: number, x?: number) => {
    const el = scrollRef.current;
    if (el) {
      keep.current = x === undefined && zoom === 0 ? { column: -from, x: 60 }
        : { column: (el.scrollLeft + (x ?? el.clientWidth / 2)) / ppb, x: x ?? el.clientWidth / 2 };
    }
    setZoom(Math.min(1, Math.max(0, next)));
  }, [ppb, zoom, from]);
  useLayoutEffect(() => {
    const el = scrollRef.current;
    if (!el || !keep.current) return;
    el.scrollLeft = keep.current.column * ppb - keep.current.x;
    keep.current = null;
    setScrollLeft(el.scrollLeft);
  }, [ppb]);
  const wheel = useRef<(e: WheelEvent) => void>(() => undefined);
  wheel.current = e => {
    if (!(e.ctrlKey || e.metaKey)) return;
    e.preventDefault();
    zoomTo(zoom - e.deltaY * 0.004, e.clientX - (scrollRef.current?.getBoundingClientRect().left ?? 0));
  };
  useEffect(() => {
    const el = scrollRef.current;
    if (!el) return;
    const on = (e: WheelEvent) => wheel.current(e);
    el.addEventListener('wheel', on, { passive: false });
    return () => el.removeEventListener('wheel', on);
  }, []);

  const firstColumn = from + Math.floor(scrollLeft / ppb);
  const lastColumn = Math.min(to, from + Math.ceil((scrollLeft + width) / ppb));
  const flank = theme === 'dark' ? DARK.flank : LIGHT.flank;

  useEffect(() => {
    if (width <= 0) return;
    const base = theme === 'dark' ? DARK : LIGHT;
    const colours = { ...base, motif: colour };
    const dpr = window.devicePixelRatio || 1;
    const prepare = (canvas: HTMLCanvasElement | null, h: number) => {
      const ctx = canvas?.getContext('2d');
      if (!canvas || !ctx) return null;
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(h * dpr);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      return ctx;
    };
    const scale = { xOf: (c: number) => (c - from) * ppb - scrollLeft, ppb, from: firstColumn, to: lastColumn };
    const size = ppb >= LETTER_PX ? Math.min(10, ppb * 1.15) : 0;
    panels.forEach(({ p, rows }, i) => {
      const ctx = prepare(canvases.current[i], ALLELE_H + HEAD_GAP + rows.length * ROW_H);
      if (!ctx) return;
      const shapes = [...barShapes(p.allele, p.copies, k, scale, 1, ALLELE_H - 2, colours, size && Math.min(12, ppb * 1.15)),
        ...rows.flatMap((row, j) => row.flatMap(r => barShapes(r, p.copies, k, scale, ALLELE_H + HEAD_GAP + j * ROW_H + 1, BAR_H, colours, size)))];
      shapes.forEach(s => {
        ctx.fillStyle = s.fill;
        if (s.kind === 'rect') {
          ctx.globalAlpha = s.opacity ?? 1;
          ctx.fillRect(s.x, s.y, s.w, s.h);
          ctx.globalAlpha = 1;
        } else {
          ctx.font = `${s.bold ? 600 : 500} ${s.size}px ui-monospace, Menlo, Consolas, monospace`;
          ctx.fillText(s.text, s.x, s.y + 0.5);
        }
      });
    });
    const ctx = prepare(ruler.current, RULER_H);
    if (ctx) {
      ctx.fillStyle = base.muted;
      ctx.font = '11px -apple-system, "Segoe UI", Roboto, Arial, sans-serif';
      ctx.fillRect(0, 0, width, 1);
      const step = (() => { const t = rulerTicks(1, Math.max(2, width / ppb), width / 80); return t.length > 2 ? t[2] - t[1] : t[1] ?? 10; })();
      for (let v = Math.ceil(firstColumn / step) * step; v <= lastColumn; v += step) {
        // no base 0: the repeat begins with base 1, the base before it is -1
        const column = v > 0 ? v - 1 : v;
        const x = scale.xOf(column) + ppb / 2;
        const label = v === 0 ? '1' : v.toLocaleString('en-US').replace('-', '−');
        const half = ctx.measureText(label).width / 2;
        if (x - half < 0 || x + half > width) continue;
        ctx.fillRect(x, 0, 1, 5);
        ctx.fillText(label, x, 14);
      }
    }
  }, [panels, colour, width, ppb, scrollLeft, firstColumn, lastColumn, from, k, theme]);

  const onMove = (i: number) => (e: React.PointerEvent<HTMLCanvasElement>) => {
    const box = e.currentTarget.getBoundingClientRect();
    const column = from + Math.floor((e.clientX - box.left + scrollLeft) / ppb);
    const row = panels[i].rows[Math.floor((e.clientY - box.top - ALLELE_H - HEAD_GAP) / ROW_H)];
    const read = row?.find(r => column >= r.start && column < r.start + r.bases.length);
    setHover(read ? { read, panel: i, column } : null);
  };

  const readout = (): React.ReactNode => {
    if (!hover) return 'Hover a read for details. Ctrl/⌘ + scroll zooms.';
    const { read: r, column } = hover;
    const end = data.panels[hover.panel].copies * k;
    const base = r.bases[column - r.start];
    const copies = `${r.copies} ${r.copies === 1 ? 'copy' : 'copies'}`;
    const what = r.kind === 'spans' ? `crosses the repeat with ${copies}` : r.kind === 'inside' ? `lies inside the repeat (${copies}), its place there is not known`
      : `ends inside the repeat after ${copies}`;
    return (
      <>
        <strong>{r.read}</strong> · read {r.mate}, {r.strand} strand · {what}
        {/[A-Za-z]/.test(base) && <> · <code>{base.toUpperCase()}</code>{base !== base.toUpperCase() && (r.low.includes(column) ? ' (another base, low quality)' : ' (another base)')}
          {column >= 0 && column < end && r.kind !== 'inside' ? ` in copy ${Math.floor(column / k) + 1}` : ''}</>}
      </>
    );
  };

  const changed = data.panels.filter(p => p.key === '1' || p.key === '2' || p.key === '1,2')
    .map(p => ({ p, inside: p.allele.changed.filter(x => x.inside && x.base !== '-' && x.base !== '=') })).filter(x => x.inside.length);
  const calls = data.copies.filter((x): x is number => x !== null);
  const other = data.crossing.filter(x => !calls.includes(x.copies));
  const hidden = data.panels.some(p => p.reads.length < p.total);
  const show = (kind: PileupRead['kind']) => data.panels.some(p => p.kinds[kind] > 0);
  const render = useCallback((o: Parameters<React.ComponentProps<typeof FigureExport>['render'] & {}>[0]) => pileupFigure(data, { ...o, colour }), [data, colour]);
  const closeFigure = useCallback(() => setFigure(null), []);

  return (
    <section className="allele-tracks card" aria-label="Reads" style={{ '--rp-flank': flank } as React.CSSProperties}>
      <header className="at-head">
        <h3>Reads</h3>
        <div className="at-legend" aria-label="Legend">
          <span><i style={{ background: colour }} /><code>{shortMotif(data.unit)}</code></span>
          <span title="The sequence on both sides of the repeat"><i className="rp-legend-flank" />Beside the repeat</span>
          <span title="Paler where the read has a low quality"><i className="rp-legend-other" />Another base</span>
        </div>
        <div className="at-zoom" role="group" aria-label="Zoom">
          <button type="button" onClick={() => zoomTo(0)} disabled={zoom === 0} title="Show the whole reads">Fit</button>
          <button type="button" className="at-icon-button" onClick={() => zoomTo(zoom - 0.2)} disabled={zoom === 0} aria-label="Zoom out"><Icon name="minus" /></button>
          <input type="range" min={0} max={1} step={0.01} value={zoom} onChange={e => zoomTo(Number(e.target.value))} aria-label="Zoom level" />
          <button type="button" className="at-icon-button" onClick={() => zoomTo(zoom + 0.2)} disabled={zoom === 1} aria-label="Zoom in"><Icon name="plus" /></button>
          <button type="button" onClick={() => zoomTo(1)} disabled={zoom === 1} title="Zoom to single bases">Bases</button>
        </div>
        <button type="button" className="at-figure" title="Save the reads as an image for a paper or a slide"
          onClick={() => setFigure({ view: zoom > 0 ? [Math.max(from, firstColumn), lastColumn] : null })}><Icon name="image" /> Figure</button>
      </header>
      <div className="at-scroll" ref={scrollRef} tabIndex={0} role="group" aria-label="Reads along the alleles, one base-pair scale"
        onScroll={e => { setScrollLeft(e.currentTarget.scrollLeft); setHover(null); }}
        onKeyDown={e => {
          if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') e.nativeEvent.stopPropagation();
          else if (e.key === '+' || e.key === '=') { e.preventDefault(); zoomTo(zoom + 0.2); }
          else if (e.key === '-') { e.preventDefault(); zoomTo(zoom - 0.2); }
        }}>
        <div style={{ width: contentWidth || '100%' }}>
          <div className="at-view" style={{ width: width || '100%' }} onPointerLeave={() => setHover(null)}>
            {panels.map(({ p, rows }, i) => (
              <React.Fragment key={p.key}>
                <div className="rp-panel-head"><strong>{panelTitle(p)}</strong><span>{panelReads(p)}</span></div>
                <canvas ref={el => { canvases.current[i] = el; }} className="rp-canvas" style={{ height: ALLELE_H + HEAD_GAP + rows.length * ROW_H }}
                  role="img" aria-label={`${panelTitle(p)}, ${panelReads(p)}`} onPointerMove={onMove(i)} />
              </React.Fragment>
            ))}
            <canvas ref={ruler} className="rp-canvas" style={{ height: RULER_H }} aria-hidden="true" />
          </div>
        </div>
      </div>
      <div className="at-readout">{readout()}</div>
      <ul className="rp-notes">
        <li>The thick bar is the allele: the number of copies is from {caller}, and other bases are marked where most of the reads show them.</li>
        {changed.map(({ p, inside }) => (
          <li key={p.key}>{panelTitle(p).split(':')[0]}: most reads show another base than the motif at {inside.length === 1
            ? `base ${inside[0].column + 1} of the repeat (${inside[0].base}, ${inside[0].reads} of ${inside[0].of} reads)` : `${inside.length} places in the repeat`}. {caller} does not report this.</li>
        ))}
        {other.length > 0 && <li>Some reads cross the repeat with another number of copies: {other.map(x => `${x.copies} (${x.reads} ${x.reads === 1 ? 'read' : 'reads'})`).join(', ')}. They are drawn at the nearest allele.</li>}
        {data.panels.some(p => p.key === 'both') && <li>Reads that end inside the repeat can fit both alleles. They have their own group, because nothing shows which allele they are from.</li>}
        {show('inside') && <li>Reads completely inside the repeat are spread over the allele. Their place in it is not known.</li>}
        {hidden && <li>At most 300 reads of a group are drawn.</li>}
      </ul>
      {figure && <FigureExport render={render} suffix="reads" view={figure.view} name={name} onClose={closeFigure} />}
    </section>
  );
};

export default ReadPileup;
