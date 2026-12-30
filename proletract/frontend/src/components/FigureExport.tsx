import React, { useEffect, useMemo, useState } from 'react';
import { createPortal } from 'react-dom';
import Icon from './Icon';
import { FigureOptions, PX_PER_MM, trackFigure } from '../lib/trackFigure';
import { DPI, SIZES, measure, save, toPng } from '../lib/saveFigure';
import { notify } from '../lib/notify';
import './FigureExport.css';

interface Props {
  data?: Pick<FigureOptions, 'tracks' | 'motifs' | 'colors' | 'hasAnchor' | 'compact' | 'guide' | 'highlighted'>;
  /** Draws another figure than allele tracks */
  render?: (o: Pick<FigureOptions, 'range' | 'title' | 'legend' | 'dark' | 'transparent' | 'widthMm' | 'textPt'>) => { svg: string; width: number; height: number };
  /** End of the file name */
  suffix?: string;
  /** Bases on screen when zoomed in */
  view: [number, number] | null;
  /** Locus, for the title and the file name */
  name: string;
  onClose: () => void;
}

/** Allele tracks as a figure for a paper or a slide, with a preview. */
const FigureExport: React.FC<Props> = ({ data, render, suffix = 'alleles', view, name, onClose }) => {
  const [size, setSize] = useState(SIZES[1]);
  const [dark, setDark] = useState(false);
  const [transparent, setTransparent] = useState(false);
  const [legend, setLegend] = useState(true);
  const [title, setTitle] = useState(name);
  const [zoomed, setZoomed] = useState(!!view);
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    const escape = (e: KeyboardEvent) => { if (e.key === 'Escape') onClose(); };
    window.addEventListener('keydown', escape);
    return () => window.removeEventListener('keydown', escape);
  }, [onClose]);

  const figure = useMemo(() => {
    const options = { dark, transparent, legend, title: title.trim(), range: zoomed ? view : null, widthMm: size.widthMm, textPt: size.textPt };
    if (render) return render(options);
    return data ? trackFigure({ ...data, ...options, measure }) : { svg: '', width: 1, height: 1 };
  }, [data, render, dark, transparent, legend, title, zoomed, view, size]);
  const preview = useMemo(() => `data:image/svg+xml;charset=utf-8,${encodeURIComponent(figure.svg)}`, [figure]);

  const heightMm = figure.height / PX_PER_MM;
  const filename = `${(name || 'alleles').replace(/[^\w.-]+/g, '_')}_${suffix}`;
  const savePng = async () => {
    setBusy(true);
    try {
      const { blob, dpi } = await toPng(figure);
      save(blob, `${filename}.png`);
      if (dpi < DPI - 1) notify.info(`The figure is very tall, so the PNG has ${Math.round(dpi)} dpi. The SVG has no such limit.`);
    } catch {
      notify.error('The PNG could not be made. The SVG file still works.');
    } finally {
      setBusy(false);
    }
  };

  const choice = (label: string, selected: boolean, choose: () => void) => (
    <button key={label} type="button" aria-pressed={selected} onClick={choose}>{label}</button>
  );

  return createPortal(
    <div className="dialog-scrim figure-scrim" onMouseDown={e => { if (e.target === e.currentTarget) onClose(); }}>
      <div className="figure-dialog" role="dialog" aria-modal="true" aria-label="Save as figure">
        <header>
          <h2>Save as figure</h2>
          <button type="button" className="ui-button quiet" onClick={onClose} aria-label="Close"><Icon name="close" /></button>
        </header>
        <div className={`figure-preview ${transparent ? 'transparent' : ''}`}>
          <img src={preview} alt="Preview of the figure" style={{ width: `${(100 * size.widthMm) / 300}%`, minWidth: 'min(100%, 420px)' }} />
        </div>
        <div className="figure-options">
          <label className="figure-title">Title<input value={title} onChange={e => setTitle(e.target.value)} placeholder="No title" /></label>
          <div><span>Size</span><div className="figure-choices" role="group" aria-label="Size">{SIZES.map(s => choice(s.label, s.id === size.id, () => setSize(s)))}</div></div>
          <div><span>Colours</span><div className="figure-choices" role="group" aria-label="Colours">{choice('Light', !dark, () => setDark(false))}{choice('Dark', dark, () => setDark(true))}</div></div>
          {view && <div><span>Show</span><div className="figure-choices" role="group" aria-label="Part to show">{choice('Current zoom', zoomed, () => setZoomed(true))}{choice(render ? 'Whole reads' : 'Whole alleles', !zoomed, () => setZoomed(false))}</div></div>}
          <label className="figure-check"><input type="checkbox" checked={legend} onChange={e => setLegend(e.target.checked)} /> Legend</label>
          <label className="figure-check"><input type="checkbox" checked={transparent} onChange={e => setTransparent(e.target.checked)} /> Transparent background</label>
        </div>
        <footer>
          <span>{size.widthMm} × {Math.round(heightMm)} mm, {size.textPt} pt text{heightMm > 240 && size.id !== 'slide' ? '. Taller than a page' : ''}</span>
          <button type="button" className="ui-button" onClick={savePng} disabled={busy}><Icon name="download" /> PNG, {DPI} dpi</button>
          <button type="button" className="ui-button primary" onClick={() => save(new Blob([figure.svg], { type: 'image/svg+xml;charset=utf-8' }), `${filename}.svg`)}><Icon name="download" /> SVG</button>
        </footer>
      </div>
    </div>, document.body);
};

export default FigureExport;
