import React, { useMemo, useState } from 'react';
import { CATEGORY_COLOR, CATEGORY_LABEL, Ranges, fmtPercentile } from '../lib/interpretation';
import { exportToCSV, generateFilename } from '../utils/exportUtils';
import './LocusCohortView.css';

/** One cohort allele (backend cohort.locus_stats()['alleles'], or derived from population records). */
export interface CohortAllele {
  sample: string;
  hap?: number | null;
  units: number;
  category?: string | null;
  superpopulation?: string | null;
  sex?: string | null;
  n_interruptions?: number | null;
  interruption_seqs?: string[];
  structure?: string | null;
  mean_5mC?: number | null;
  percentile?: number | null;
}

interface Prop { k: number; n: number; p: number | null; lo: number | null; hi: number | null }
interface CarrierBlock { n_samples: number; n_alleles: number; rows: { [cat: string]: { carriers: Prop; alleles?: Prop } } }
interface Outlier { sample: string; hap?: number; units: number; category: string; robust_z: number | null; percentile?: number | null; superpopulation?: string | null; reasons: string[] }

export interface FocalAllele { label: string; units: number | null; category?: string | null }

interface Props {
  alleles: CohortAllele[];
  /** The sample being viewed (individual mode) or the selected cohort sample. */
  focal?: FocalAllele[];
  focalName?: string;
  /** Axis unit, e.g. "CAG units" or "bp". */
  unitLabel: string;
  ranges?: Ranges | null;
  carriers?: { [group: string]: CarrierBlock };
  outliers?: Outlier[];
  outlierRule?: string;
  interruptions?: { alleles_interrupted: Prop; top_sequences: Array<[string, number]> };
  gene?: string | null;
  nSamples?: number;
  onSampleClick?: (sample: string) => void;
}

const pct = (p: number | null | undefined, d = 1) => (p == null ? '—' : `${(100 * p).toFixed(d)}%`);
const SEX_COLOR: Record<string, string> = { female: '#8B5CF6', male: '#0EA5E9' };
const catColor = (c?: string | null) => CATEGORY_COLOR[c || ''] || '#94A3B8';
const CARRIER_ROWS: Array<[string, string]> = [
  ['pathogenic_genotype', 'Pathogenic genotype'], ['pathogenic', 'Pathogenic-range allele'],
  ['reduced_penetrance', 'Reduced penetrance'], ['premutation', 'Premutation'], ['intermediate', 'Intermediate'],
];
const OUTLIER_REASON: Record<string, string> = {
  cohort: 'long for this cohort', reference: 'rare in gnomAD', pathogenic: 'pathogenic range',
  premutation: 'premutation', intermediate: 'intermediate', reduced_penetrance: 'reduced penetrance',
};

/** Mid-rank percentile of value v among xs, and how many are strictly longer. */
function standing(v: number, xs: number[]) {
  let below = 0, equal = 0, above = 0;
  for (const x of xs) { if (x < v) below++; else if (x > v) above++; else equal++; }
  return { pct: xs.length ? (below + equal / 2) / xs.length : null, above, equal, n: xs.length };
}

/* ------------------------------------------------------------------ plot */

type Split = 'none' | 'superpopulation' | 'sex';

const CohortDistribution: React.FC<{
  alleles: CohortAllele[]; focal: FocalAllele[]; focalName: string; unitLabel: string; ranges?: Ranges | null;
  split: Split; colorBy: 'category' | 'sex'; onSampleClick?: (s: string) => void;
}> = ({ alleles, focal, focalName, unitLabel, ranges, split, colorBy, onSampleClick }) => {
  const [hover, setHover] = useState<{ a: CohortAllele; x: number; y: number } | null>(null);
  const W = 900, L = split === 'none' ? 16 : 84, R = 18, TOP = 34, BOTTOM = 32, DOT = 6.5;

  const layout = useMemo(() => {
    const vals = [...alleles.map(a => a.units), ...focal.filter(f => f.units != null).map(f => f.units as number)];
    if (ranges?.pathogenic_min != null) vals.push(ranges.pathogenic_min);
    const lo = Math.max(0, Math.min(...vals)), hi = Math.max(...vals, lo + 1);
    const log = lo > 0 && hi / Math.max(lo, 1) > 8;
    const a0 = log ? Math.log(Math.max(lo * 0.85, 0.5)) : Math.max(0, lo - (hi - lo) * 0.04 - 1);
    const a1 = log ? Math.log(hi * 1.12) : hi + (hi - lo) * 0.05 + 1;
    const fx = (u: number) => L + ((log ? Math.log(Math.max(u, 0.5)) : u) - a0) / (a1 - a0) * (W - L - R);
    const keyOf = (a: CohortAllele) => split === 'none' ? 'All' : ((split === 'sex' ? a.sex : a.superpopulation) || 'unknown');
    const groups = Array.from(new Set(alleles.map(keyOf))).sort((x, y) => (x === 'unknown' ? 1 : y === 'unknown' ? -1 : x.localeCompare(y)));
    // beeswarm per group: columns of DOT px, stacked outward from the row centre
    const placed: Array<{ a: CohortAllele; x: number; dy: number; g: number }> = [];
    const rowHalf: number[] = [];
    const dense: Array<{ x: number; g: number; n: number }> = [];
    groups.forEach((g, gi) => {
      const cols = new Map<number, number>();
      const items = alleles.filter(a => keyOf(a) === g).sort((p, q) => p.units - q.units);
      let maxStack = 0;
      const tmp: Array<{ a: CohortAllele; x: number; k: number }> = [];
      items.forEach(a => {
        const x = fx(a.units);
        const c = Math.round(x / DOT);
        const k = cols.get(c) || 0;
        cols.set(c, k + 1);
        maxStack = Math.max(maxStack, k + 1);
        tmp.push({ a, x, k });
      });
      const half = Math.min(54, Math.max(12, (maxStack / 2) * DOT + 4));
      const step = Math.min(DOT, (half * 2 - 8) / Math.max(1, maxStack));
      const colX = new Map<number, number>();
      tmp.forEach(t => { const c = Math.round(t.x / DOT); if (!colX.has(c)) colX.set(c, t.x); });
      // label the densest columns, at least 34 px apart so neighbouring counts do not overlap
      const cand = Array.from(cols.entries()).filter(([, n]) => n >= 12).sort((p, q) => q[1] - p[1]);
      const kept: number[] = [];
      cand.forEach(([c, n]) => {
        const x = colX.get(c) as number;
        if (kept.every(k => Math.abs(k - x) >= 34)) { kept.push(x); dense.push({ x, g: gi, n }); }
      });
      tmp.forEach(t => placed.push({ a: t.a, x: t.x, dy: (t.k % 2 ? 1 : -1) * Math.ceil(t.k / 2) * step, g: gi }));
      rowHalf.push(half);
    });
    const rowY: number[] = [];
    let y = TOP;
    rowHalf.forEach(h => { rowY.push(y + h); y += 2 * h + 6; });
    const H = y + BOTTOM;
    const ticks = log
      ? [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000].filter(t => fx(t) >= L - 1 && fx(t) <= W - R + 1)
      : (() => { const step = Math.max(1, Math.ceil((hi - lo) / 8 / 5) * 5 || 1); const out = []; for (let t = Math.ceil(lo / step) * step; t <= hi * 1.05; t += step) out.push(t); return out; })();
    return { fx, groups, placed, rowY, rowHalf, H, ticks, log, dense };
  }, [alleles, focal, ranges, split, L]);

  const { fx, groups, placed, rowY, rowHalf, H, ticks, log, dense } = layout;
  const bands: Array<{ from: number; to: number; cls: string; label: string }> = [];
  if (ranges) {
    const xmin = L, xmax = W - R;
    const clamp = (v: number) => Math.max(xmin, Math.min(xmax, v));
    if (ranges.benign_max != null) bands.push({ from: xmin, to: clamp(fx(ranges.benign_max + 0.5)), cls: 'normal', label: 'normal' });
    if (ranges.intermediate_min != null && ranges.intermediate_max != null)
      bands.push({ from: clamp(fx(ranges.intermediate_min - 0.5)), to: clamp(fx(ranges.intermediate_max + 0.5)), cls: 'intermediate', label: 'intermediate' });
    if (ranges.pathogenic_min != null && (ranges.pathogenic_max == null || ranges.benign_min == null || ranges.pathogenic_max >= ranges.benign_min))
      bands.push({ from: clamp(fx(ranges.pathogenic_min - 0.5)), to: xmax, cls: 'pathogenic', label: `pathogenic ≥${ranges.pathogenic_min}` });
  }
  const color = (a: CohortAllele) => colorBy === 'sex' ? SEX_COLOR[(a.sex || '').toLowerCase()] || '#94A3B8' : catColor(a.category);
  const focalPts = focal.filter(f => f.units != null);
  // focal labels: spread when close
  const fl = focalPts.map(f => fx(f.units as number));
  if (fl.length === 2 && Math.abs(fl[0] - fl[1]) < 110) { const m = (fl[0] + fl[1]) / 2, s = fl[0] <= fl[1] ? -1 : 1; fl[0] = m + s * 55; fl[1] = m - s * 55; }

  return (
    <div className="lcv-plot-wrap" onMouseLeave={() => setHover(null)}>
      <svg viewBox={`0 0 ${W} ${H}`} className="lcv-plot" role="img"
        aria-label={`Allele sizes of ${alleles.length} cohort alleles${focalPts.length ? ' with this sample marked' : ''}`}>
        {bands.map(b => b.to > b.from && (
          <g key={b.cls}>
            <rect x={b.from} y={TOP - 6} width={b.to - b.from} height={H - TOP - BOTTOM + 6} className={`lcv-band ${b.cls}`} />
            <text x={b.cls === 'normal' ? b.from + 4 : b.from + 4} y={TOP - 10} className={`lcv-band-label ${b.cls}`}>{b.label}</text>
          </g>
        ))}
        {ticks.map(t => (
          <g key={t}>
            <line x1={fx(t)} x2={fx(t)} y1={TOP - 6} y2={H - BOTTOM} className="lcv-grid" />
            <text x={fx(t)} y={H - BOTTOM + 14} textAnchor="middle" className="lcv-tick">{t}</text>
          </g>
        ))}
        <text x={(L + W - R) / 2} y={H - 4} textAnchor="middle" className="lcv-axis">{unitLabel}{log ? ' (log scale)' : ''}</text>
        {groups.map((g, gi) => (
          <g key={g}>
            {split !== 'none' && <text x={L - 8} y={rowY[gi] + 4} textAnchor="end" className="lcv-row-label">{g}</text>}
            {gi > 0 && <line x1={L} x2={W - R} y1={rowY[gi] - rowHalf[gi] - 3} y2={rowY[gi] - rowHalf[gi] - 3} className="lcv-row-sep" />}
          </g>
        ))}
        {placed.map((p, i) => (
          <circle key={i} cx={p.x} cy={rowY[p.g] + p.dy} r={DOT / 2 - 0.3} fill={color(p.a)} className="lcv-dot"
            onMouseEnter={() => setHover({ a: p.a, x: p.x, y: rowY[p.g] + p.dy })}
            onClick={() => onSampleClick?.(p.a.sample)} style={{ cursor: onSampleClick ? 'pointer' : 'default' }} />
        ))}
        {dense.map((d, i) => (
          <text key={`d${i}`} x={d.x + DOT} y={rowY[d.g] - rowHalf[d.g] + 10} className="lcv-dense-label">{d.n}×</text>
        ))}
        {focalPts.map((f, i) => {
          const x = fx(f.units as number);
          return (
            <g key={f.label} className="lcv-focal">
              <line x1={x} x2={x} y1={TOP - 2} y2={H - BOTTOM} />
              <line x1={x} x2={fl[i]} y1={TOP - 2} y2={TOP - 8} className="lcv-focal-leader" />
              <text x={fl[i]} y={TOP - 12} textAnchor="middle">{focalName} {f.label} · {f.units}</text>
            </g>
          );
        })}
      </svg>
      {hover && (
        <div className="lcv-tooltip" style={{ left: `${(hover.x / W) * 100}%`, top: `${(hover.y / H) * 100}%` }}>
          <strong>{hover.a.sample}</strong>{hover.a.hap ? ` · H${hover.a.hap}` : ''}
          {(hover.a.superpopulation || hover.a.sex) && <span> · {[hover.a.superpopulation, hover.a.sex].filter(Boolean).join(', ')}</span>}<br />
          {hover.a.units} {unitLabel}{hover.a.category ? ` · ${CATEGORY_LABEL[hover.a.category] || hover.a.category}` : ''}
          {hover.a.n_interruptions ? <><br />{hover.a.n_interruptions} interruption(s){hover.a.interruption_seqs?.length ? ` (${hover.a.interruption_seqs.join(', ')})` : ''}</> : null}
          {hover.a.mean_5mC != null && <><br />5mC {pct(hover.a.mean_5mC, 0)}</>}
          {onSampleClick && <><br /><em>click to select</em></>}
        </div>
      )}
    </div>
  );
};

/* ------------------------------------------------------------------ view */

/**
 * The cohort at one locus, organised around one question: is this allele
 * unusual, and how? Standing of the sample (percentile, rank, ancestry-matched),
 * every cohort allele on the size axis against the clinical ranges, carriers
 * with 95 % CIs, and the unusual alleles of the cohort.
 */
const LocusCohortView: React.FC<Props> = ({
  alleles, focal = [], focalName = 'This sample', unitLabel, ranges, carriers, outliers, outlierRule,
  interruptions, gene, nSamples, onSampleClick,
}) => {
  const focalLabel = focalName === 'This sample' ? 'this sample' : focalName;
  const groups = useMemo(() => Array.from(new Set(alleles.map(a => a.superpopulation).filter(Boolean) as string[])).sort(), [alleles]);
  const hasSex = alleles.some(a => a.sex);
  const [group, setGroup] = useState<string>('all');
  const [split, setSplit] = useState<Split>('none');
  const [colorBy, setColorBy] = useState<'category' | 'sex'>('category');

  const ref = useMemo(() => (group === 'all' ? alleles : alleles.filter(a => a.superpopulation === group)), [alleles, group]);
  const units = useMemo(() => ref.map(a => a.units), [ref]);
  const maxU = units.length ? Math.max(...units) : null;
  const catCounts = useMemo(() => {
    const c: Record<string, number> = {};
    ref.forEach(a => { const k = a.category || 'unknown'; c[k] = (c[k] || 0) + 1; });
    return Object.entries(c).sort((a, b) => b[1] - a[1]);
  }, [ref]);
  const cats = Array.from(new Set(alleles.map(a => a.category || 'unknown')));
  const carrierBlock = carriers ? carriers[group] || carriers.all : null;

  const exportAlleles = () => exportToCSV(alleles.map(a => ({
    gene: gene || '', sample: a.sample, haplotype: a.hap ?? '', units: a.units, category: a.category || '',
    superpopulation: a.superpopulation || '', sex: a.sex || '', interruptions: a.n_interruptions ?? '',
    interruption_sequences: (a.interruption_seqs || []).join(';'), structure: a.structure || '',
    mean_5mC: a.mean_5mC ?? '', gnomad_percentile: a.percentile ?? '',
  })), generateFilename(`cohort_alleles_${gene || 'locus'}`, 'csv'));

  return (
    <div className="lcv">
      {/* 1. where this sample stands */}
      <section className="lcv-card lcv-standing">
        <div className="lcv-card-head">
          <h3>{focal.length ? `Where ${focalLabel} stands` : 'Cohort at this locus'}</h3>
          <div className="lcv-controls">
            {groups.length > 1 && (
              <label className="lcv-select">compare with
                <select value={group} onChange={e => setGroup(e.target.value)}>
                  <option value="all">all {nSamples ?? ''} samples</option>
                  {groups.map(g => <option key={g} value={g}>{g} only</option>)}
                </select>
              </label>
            )}
            <button type="button" className="lcv-link" onClick={exportAlleles}>⬇ alleles CSV</button>
          </div>
        </div>
        {focal.length > 0 && (
          <div className="lcv-standing-rows">
            {focal.map(f => {
              if (f.units == null) return <div key={f.label} className="lcv-standing-row"><strong>{f.label}</strong> not called</div>;
              const s = standing(f.units, units);
              const longest = maxU != null && f.units > maxU;
              return (
                <div key={f.label} className="lcv-standing-row">
                  <span className="lcv-allele-tag" style={{ borderColor: catColor(f.category) }}>{f.label}</span>
                  <span className="lcv-big">{f.units}</span><span className="lcv-unit">{unitLabel}</span>
                  <span className="lcv-pct" title="Mid-rank percentile among the cohort alleles">
                    {s.pct == null ? '—' : longest ? 'longer than every cohort allele' : `${fmtPercentile(100 * s.pct)} of the cohort`}
                  </span>
                  <span className="lcv-muted">
                    {longest ? `cohort maximum ${maxU}` : `${s.above} of ${s.n} alleles are longer${s.equal ? `, ${s.equal} the same size` : ''}`}
                  </span>
                </div>
              );
            })}
          </div>
        )}
        <div className="lcv-composition">
          <span className="lcv-muted">{ref.length} alleles{group !== 'all' ? ` (${group})` : ''}:</span>
          {catCounts.map(([c, n]) => (
            <span key={c} className="lcv-cat"><i style={{ background: catColor(c) }} />{CATEGORY_LABEL[c] || c} {n} ({pct(n / Math.max(1, ref.length), 0)})</span>
          ))}
        </div>
      </section>

      {/* 2. distribution */}
      <section className="lcv-card">
        <div className="lcv-card-head">
          <h3>Allele sizes in the cohort</h3>
          <div className="lcv-controls">
            {(groups.length > 1 || hasSex) && (
              <span className="lcv-seg" role="group" aria-label="Split rows by">split
                <button type="button" className={split === 'none' ? 'on' : ''} onClick={() => setSplit('none')}>none</button>
                {groups.length > 1 && <button type="button" className={split === 'superpopulation' ? 'on' : ''} onClick={() => setSplit('superpopulation')}>ancestry</button>}
                {hasSex && <button type="button" className={split === 'sex' ? 'on' : ''} onClick={() => setSplit('sex')}>sex</button>}
              </span>
            )}
            {hasSex && (
              <span className="lcv-seg" role="group" aria-label="Colour by">colour
                <button type="button" className={colorBy === 'category' ? 'on' : ''} onClick={() => setColorBy('category')}>category</button>
                <button type="button" className={colorBy === 'sex' ? 'on' : ''} onClick={() => setColorBy('sex')}>sex</button>
              </span>
            )}
          </div>
        </div>
        <CohortDistribution alleles={alleles} focal={focal} focalName={focalName} unitLabel={unitLabel} ranges={ranges}
          split={split} colorBy={colorBy} onSampleClick={onSampleClick} />
        <div className="lcv-legend">
          {colorBy === 'category'
            ? cats.map(c => <span key={c}><i style={{ background: catColor(c) }} />{CATEGORY_LABEL[c] || c}</span>)
            : Object.entries(SEX_COLOR).map(([k, c]) => <span key={k}><i style={{ background: c }} />{k}</span>)}
          {focal.length > 0 && <span><i className="lcv-focal-key" />{focalLabel}</span>}
          <span className="lcv-muted">one dot per allele; hover for details</span>
        </div>
      </section>

      {/* 3. carriers, unusual alleles, interruptions */}
      {(carrierBlock || (outliers && outliers.length) || interruptions) && (
        <div className="lcv-grid">
          {carrierBlock && (
            <section className="lcv-card">
              <h3>Carriers <span className="lcv-muted">({carrierBlock.n_samples} samples{group !== 'all' ? `, ${group}` : ''}; Wilson 95% CI)</span></h3>
              <table className="lcv-table">
                <tbody>
                  {CARRIER_ROWS.filter(([k]) => carrierBlock.rows[k] && (k === 'pathogenic_genotype' || carrierBlock.rows[k].carriers.k > 0)).map(([k, label]) => {
                    const v = carrierBlock.rows[k].carriers;
                    return (
                      <tr key={k}>
                        <td><i className="lcv-sw" style={{ background: catColor(k === 'pathogenic_genotype' ? 'pathogenic' : k) }} />{label}</td>
                        <td className="num">{v.k}/{v.n}</td>
                        <td className="num"><strong>{pct(v.p)}</strong> <span className="lcv-muted">{pct(v.lo, 0)}–{pct(v.hi, 0)}</span></td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
              {interruptions && interruptions.alleles_interrupted.n > 0 && (
                <p className="lcv-small">
                  Interrupted alleles: <strong>{pct(interruptions.alleles_interrupted.p, 0)}</strong>
                  {interruptions.top_sequences.length > 0 && <> · most common {interruptions.top_sequences.slice(0, 3).map(([q, n]) => `${q} (${n})`).join(', ')}</>}
                </p>
              )}
            </section>
          )}
          {outliers && (
            <section className="lcv-card">
              <h3>Unusual alleles in the cohort <span className="lcv-muted" title={outlierRule}>({outliers.length})</span></h3>
              {outliers.length === 0 ? <p className="lcv-muted lcv-small">None: every allele is in the normal range and not unusually long.</p> : (
                <table className="lcv-table">
                  <thead><tr><th>Sample</th><th className="num">Size</th><th>Why</th></tr></thead>
                  <tbody>
                    {outliers.slice(0, 8).map((o, i) => (
                      <tr key={i} onClick={() => onSampleClick?.(o.sample)} className={onSampleClick ? 'clickable' : ''}>
                        <td>{o.sample}{o.hap ? <span className="lcv-muted"> H{o.hap}</span> : null}{o.superpopulation ? <span className="lcv-muted"> · {o.superpopulation}</span> : null}</td>
                        <td className="num"><i className="lcv-sw" style={{ background: catColor(o.category) }} />{o.units}</td>
                        <td className="lcv-small">{o.reasons.map(r => OUTLIER_REASON[r] || r).join(', ')}{o.robust_z != null && o.reasons.includes('cohort') ? ` (z ${o.robust_z})` : ''}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              )}
              {outliers.length > 8 && <p className="lcv-muted lcv-small">+{outliers.length - 8} more in the alleles CSV.</p>}
            </section>
          )}
        </div>
      )}
    </div>
  );
};

export default LocusCohortView;
