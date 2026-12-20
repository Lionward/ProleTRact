import React, { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import {
  BackgroundPlacement, Ranges, SubBand, CATEGORY_COLOR, CATEGORY_LABEL, RARITY_COLOR, RARITY_LABEL,
  GNOMAD_POPULATIONS, fmtPercentile,
} from '../lib/interpretation';
import './ReferenceBackground.css';

import { API_BASE } from '../lib/api';
import { maxOf, minOf } from '../lib/clusterStats';

export interface BackgroundMarker {
  label: string;
  placement?: BackgroundPlacement | null;
  category?: string;
}

interface Props {
  chr: string;
  start: number; // repeat interval, 1-based
  end: number;
  markers?: BackgroundMarker[];
  ranges?: Ranges | null;
  subBands?: SubBand[];
  /** Extra histogram drawn as an outline (e.g. the loaded cohort), in this locus' units. */
  overlay?: { label: string; hist: Array<[number, number]> } | null;
  compact?: boolean;
}

interface Summary {
  gene?: string;
  region: string;
  main_motif: string;
  units_mode: 'tract' | 'pure_run';
  disease_motif_typed: boolean;
  multi_motif: boolean;
  n_alleles: number;
  motif_share: Record<string, number>;
  notes: string[];
  motifs: Record<string, { n_alleles: number; populations: Record<string, Array<[number, number]>> }>;
  source_info: { name?: string; license?: string; n_genomes?: number; technology?: string; caveat?: string; citation?: string; url?: string };
}

/** Percentile and tail fraction of ``u`` in a histogram (mid-rank, like the backend). */
const placeIn = (hist: Array<[number, number]>, u: number) => {
  let below = 0, equal = 0, total = 0;
  hist.forEach(([s, n]) => { total += n; if (s < u) below += n; else if (s === u) equal += n; });
  if (!total) return null;
  const atOrAbove = total - below;
  const frac = atOrAbove / total;
  const rarity = frac <= 0.001 ? 'very_rare' : frac <= 0.01 ? 'rare' : frac <= 0.05 ? 'uncommon' : 'common';
  return { pct: (100 * (below + 0.5 * equal)) / total, atOrAbove, frac, total, rarity };
};

const W = 760, H = 170, M = { l: 44, r: 12, t: 30, b: 32 };

const ReferenceBackground: React.FC<Props> = ({ chr, start, end, markers = [], ranges, subBands = [], overlay, compact }) => {
  const [data, setData] = useState<Summary | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [population, setPopulation] = useState('all');
  const [motif, setMotif] = useState<string | null>(null);
  const [logScale, setLogScale] = useState(true);
  const [hover, setHover] = useState<{ x: number; size: number; n: number; pct: number } | null>(null);

  useEffect(() => {
    let cancelled = false;
    setData(null); setError(null);
    axios.get(`${API_BASE}/api/population/frequency`, { params: { chr, start, end } })
      .then(r => { if (!cancelled) setData(r.data); })
      .catch(e => { if (!cancelled) setError(e?.response?.status === 404 ? 'none' : (e?.message || 'error')); });
    return () => { cancelled = true; };
  }, [chr, start, end]);

  const placed = markers.filter(m => m.placement);
  const activeMotif = motif && data?.motifs[motif] ? motif
    : (placed[0]?.placement?.motif && data?.motifs[placed[0].placement.motif] ? placed[0].placement.motif : data?.main_motif || '');
  const m = data?.motifs[activeMotif];
  const pops = m ? GNOMAD_POPULATIONS.filter(([k]) => m.populations[k]) : [];
  const pop = m?.populations[population] ? population : 'all';
  const hist: Array<[number, number]> = useMemo(() => (m?.populations[pop] || []) as Array<[number, number]>, [m, pop]);
  // gnomAD sizes -> this locus' units (catalog interval) via the REF-allele offset
  const offset = placed.find(x => x.placement?.motif === activeMotif)?.placement?.boundary_offset ?? 0;
  const sameFrame = !!data && data.disease_motif_typed && data.units_mode === 'tract';
  const total = hist.reduce((a, [, n]) => a + n, 0);

  if (error === 'none') return compact ? null : <div className="refbg refbg-empty">No reference background for this locus.</div>;
  if (error) return <div className="refbg refbg-empty">Reference background unavailable ({error}).</div>;
  if (!data || !m) return <div className="refbg refbg-empty">Loading reference background…</div>;

  // x domain in this locus' units
  const xs = hist.map(([s]) => s + offset);
  const markerUnits = placed.filter(p => p.placement!.motif === activeMotif).map(p => p.placement!.units + offset);
  const overlayXs = overlay?.hist.map(([s]) => s) || [];
  const xMin = Math.max(0, minOf([...xs, ...markerUnits, ...overlayXs]) - 1);
  const xMax = maxOf([...xs, ...markerUnits, ...overlayXs]) + 1;
  const bw = (W - M.l - M.r) / Math.max(1, xMax - xMin + 1);
  const xOf = (u: number) => M.l + (u - xMin) * bw;
  const maxN = Math.max(1, ...hist.map(([, n]) => n));
  const ov = overlay?.hist || [];
  const ovTotal = ov.reduce((a, [, n]) => a + n, 0);
  const yOf = (frac: number) => {
    const f = Math.max(0, frac);
    const v = logScale ? Math.log10(1 + f * 1e5) / Math.log10(1 + (maxN / total) * 1e5) : f / (maxN / total);
    return H - M.b - Math.min(1, v) * (H - M.t - M.b);
  };
  const ticks: number[] = [];
  const step = Math.max(1, Math.ceil((xMax - xMin) / 10 / 5) * 5);
  for (let t = Math.ceil(xMin / step) * step; t <= xMax; t += step) ticks.push(t);

  const bands: Array<{ lo: number; hi: number; cat: string }> = [];
  if (sameFrame && ranges) {
    const add = (lo: number | null | undefined, hi: number | null | undefined, cat: string) => {
      if (lo == null && hi == null) return;
      const a = Math.max(xMin, lo ?? xMin), b = Math.min(xMax, hi ?? xMax);
      if (b >= a) bands.push({ lo: a, hi: b, cat });
    };
    add(ranges.intermediate_min, ranges.intermediate_max, 'intermediate');
    subBands.forEach(sb => add(sb.min, sb.max, sb.label));
    add(ranges.pathogenic_min, ranges.pathogenic_max, 'pathogenic');
  }
  const si = data.source_info || {};

  return (
    <div className={`refbg ${compact ? 'compact' : ''}`}>
      <div className="refbg-head">
        <div className="refbg-title">
          Reference population · {si.name || 'gnomAD STR'}
          <span className="refbg-sub"> {total.toLocaleString()} alleles in {activeMotif} units{data.units_mode === 'pure_run' ? ' (longest pure run)' : ''}</span>
        </div>
        <div className="refbg-controls">
          {data.multi_motif && (
            <select value={activeMotif} onChange={e => setMotif(e.target.value)} title="Motif the alleles were typed in">
              {Object.keys(data.motifs).map(k => (
                <option key={k} value={k}>{k} ({Math.round((data.motif_share[k] || 0) * 1000) / 10}%)</option>
              ))}
            </select>
          )}
          <select value={pop} onChange={e => setPopulation(e.target.value)} title="gnomAD genetic ancestry group">
            {pops.map(([k, label]) => <option key={k} value={k}>{label}</option>)}
          </select>
          <label className="refbg-toggle"><input type="checkbox" checked={logScale} onChange={e => setLogScale(e.target.checked)} /> log scale</label>
        </div>
      </div>

      <div className="refbg-chart" onMouseLeave={() => setHover(null)}>
        <svg viewBox={`0 0 ${W} ${H}`} width="100%" role="img" aria-label={`Allele size distribution at ${data.gene || data.region}`}>
          {bands.map((b, i) => (
            <g key={i}>
              <rect x={xOf(b.lo)} y={M.t} width={Math.max(1, (b.hi - b.lo + 1) * bw)} height={H - M.t - M.b}
                    fill={CATEGORY_COLOR[b.cat] || '#94A3B8'} opacity={0.1} />
              {(b.hi - b.lo + 1) * bw > 7 * (CATEGORY_LABEL[b.cat] || b.cat).length && (
                <text x={xOf(b.lo) + 3} y={M.t + 10} className="refbg-band-label">{CATEGORY_LABEL[b.cat] || b.cat}</text>
              )}
            </g>
          ))}
          <line x1={M.l} x2={W - M.r} y1={H - M.b} y2={H - M.b} className="refbg-axis" />
          {ticks.map(t => (
            <g key={t}>
              <line x1={xOf(t) + bw / 2} x2={xOf(t) + bw / 2} y1={H - M.b} y2={H - M.b + 4} className="refbg-axis" />
              <text x={xOf(t) + bw / 2} y={H - M.b + 16} textAnchor="middle" className="refbg-tick">{t}</text>
            </g>
          ))}
          <text x={M.l - 6} y={M.t + 4} textAnchor="end" className="refbg-tick">{logScale ? 'log' : `${Math.round((100 * maxN) / total)}%`}</text>
          <text x={W - M.r} y={H - 3} textAnchor="end" className="refbg-tick">units{offset ? ` (gnomAD size ${offset > 0 ? '+' : ''}${offset})` : ''}</text>
          {hist.map(([s, n]) => {
            const x = xOf(s + offset);
            const y = yOf(n / total);
            const w = Math.max(1, bw - (bw > 4 ? 2 : 0));
            return <rect key={s} x={x} y={y} width={w} height={Math.max(0.5, H - M.b - y)} rx={bw > 6 ? 2 : 0} className="refbg-bar" />;
          })}
          {ovTotal > 0 && ov.map(([s, n]) => {
            // hollow bars: no line is drawn across sizes the cohort does not have
            const y = yOf(n / ovTotal);
            return <rect key={`o${s}`} x={xOf(s) + 0.5} y={y} width={Math.max(1, bw - 1)} height={Math.max(0.5, H - M.b - y)} className="refbg-overlay" />;
          })}
          {markerUnits.length > 0 && placed.filter(p => p.placement!.motif === activeMotif).map((p, i) => {
            const u = p.placement!.units + offset;
            const x = xOf(u) + bw / 2;
            const color = CATEGORY_COLOR[p.category || ''] || '#e5e7eb';
            return (
              <g key={i}>
                <line x1={x} x2={x} y1={14 + (i % 2) * 11} y2={H - M.b} stroke={color} strokeWidth={2} />
                <text x={x} y={11 + (i % 2) * 11} textAnchor={x > W - 80 ? 'end' : 'middle'} className="refbg-marker-label">
                  {p.label} {u}
                </text>
              </g>
            );
          })}
          {/* hover targets: full-height columns */}
          {hist.map(([s, n]) => (
            <rect key={`h${s}`} x={xOf(s + offset)} y={M.t} width={Math.max(bw, 3)} height={H - M.t - M.b} fill="transparent"
                  onMouseEnter={() => setHover({ x: xOf(s + offset), size: s, n, pct: (100 * n) / total })} />
          ))}
        </svg>
        {hover && (
          <div className="refbg-tooltip" style={{ left: `${(100 * hover.x) / W}%` }}>
            <strong>{hover.size + offset} units</strong>{offset ? ` (gnomAD ${hover.size})` : ''}<br />
            {hover.n.toLocaleString()} alleles · {hover.pct < 0.1 ? hover.pct.toFixed(3) : hover.pct.toFixed(1)}%
          </div>
        )}
      </div>
      {overlay && ovTotal > 0 && <div className="refbg-legend"><span className="refbg-swatch bar" /> gnomAD <span className="refbg-swatch line" /> {overlay.label}</div>}

      {placed.length > 0 && (
        <table className="refbg-table">
          <thead>
            <tr>
              <th>Allele</th>
              <th title="Units in the reference's motif, in this locus' interval">Units</th>
              <th title="Mid-rank percentile in the selected population">Percentile</th>
              <th title="Population alleles at least this long">≥ this size</th>
              <th>Rarity</th>
            </tr>
          </thead>
          <tbody>
            {placed.map((p, i) => {
              const pl = p.placement!;
              const h = (data.motifs[pl.motif]?.populations[pop] || []) as Array<[number, number]>;
              const r = placeIn(h, pl.units);
              const rar = pl.beyond_short_read ? null : r?.rarity;
              return (
                <tr key={i}>
                  <td>{p.label}</td>
                  <td className="num">{pl.units + (pl.boundary_offset || 0)}{pl.motif !== activeMotif ? ` ${pl.motif}` : ''}</td>
                  <td className="num">{r ? fmtPercentile(r.pct) : '—'}</td>
                  <td className="num">{r ? `${r.atOrAbove.toLocaleString()} / ${r.total.toLocaleString()} (${(100 * r.frac).toFixed(r.frac < 0.01 ? 2 : 1)}%)` : '—'}</td>
                  <td>
                    {pl.beyond_short_read
                      ? <span className="refbg-note" title="Longer than 150 bp short reads: gnomAD sizes in this range are estimates and truncated">beyond short-read range</span>
                      : rar && <span className="rarity-chip" style={{ background: RARITY_COLOR[rar] }}>{RARITY_LABEL[rar]}</span>}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      )}

      <div className="refbg-foot">
        {data.notes.map((n, i) => <div key={i}>ℹ {n}</div>)}
        {offset !== 0 && <div>ℹ The catalog interval holds {Math.abs(offset)} {offset > 0 ? 'more' : 'fewer'} units than gnomAD's region; gnomAD sizes are shifted by {offset > 0 ? '+' : ''}{offset} to match.</div>}
        {!sameFrame && ranges && <div>ℹ Clinical ranges are not drawn: the reference is not sized in the disease motif's units.</div>}
        <div className="refbg-source">
          This tool includes data from gnomAD ({si.n_genomes?.toLocaleString() || '18,511'} genomes; {si.technology || 'ExpansionHunter, 150 bp reads'}; {si.license?.split(' (')[0] || 'CC0'}).
          {si.caveat ? ` ${si.caveat}` : ''}
        </div>
      </div>
    </div>
  );
};

export default ReferenceBackground;
