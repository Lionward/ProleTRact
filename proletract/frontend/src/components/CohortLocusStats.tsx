import React, { useEffect, useMemo, useState } from 'react';
import Icon from './Icon';
import axios from 'axios';
import ReferenceBackground, { BackgroundMarker } from './ReferenceBackground';
import {
  Ranges, SubBand, CATEGORY_COLOR, CATEGORY_LABEL, VERDICT_COLOR, VERDICT_LABEL, RARITY_LABEL, fmtPercentile,
} from '../lib/interpretation';
import { exportToCSV, generateFilename } from '../utils/exportUtils';
import './CohortLocusStats.css';

import { API_BASE } from '../lib/api';
import { maxOf, minOf } from '../lib/clusterStats';

interface Prop { k: number; n: number; p: number | null; lo: number | null; hi: number | null; }
interface CarrierBlock { n_samples: number; n_alleles: number; rows: { [cat: string]: { carriers: Prop; alleles?: Prop } }; }
interface Summ { n_alleles: number; median: number | null; p05: number | null; p95: number | null; min: number | null; max: number | null; }
interface Outlier { sample: string; hap?: number; units: number; category: string; robust_z: number | null; percentile?: number | null; rarity?: string | null; superpopulation?: string | null; reasons: string[]; }
interface WaterfallRow { sample: string; units: number; other_units: number | null; category: string; verdict: string; superpopulation?: string | null; sex?: string | null; percentile?: number | null; }

export interface LocusStats {
  gene: string;
  catalog_id: string;
  n_samples: number;
  n_alleles_called: number;
  superpopulations: string[];
  summary: { [group: string]: Summ };
  distributions: { [group: string]: Array<[number, number]> };
  carriers: { [group: string]: CarrierBlock };
  verdicts: { [v: string]: number };
  interruptions: { alleles_interrupted: Prop; by_category: { [c: string]: Prop }; top_sequences: Array<[string, number]> };
  outliers: Outlier[];
  outlier_rule: string;
  waterfall: WaterfallRow[];
  catalog: Ranges & { pathogenic_motifs?: string[]; inheritance?: string[] };
  mode: string;
  n_files: number;
  manifest: string | null;
}

interface Props {
  folderPath: string;
  region: string;
  mode?: string;
  /** Alleles of the sample being viewed (individual mode), drawn as markers. */
  markers?: BackgroundMarker[];
  subBands?: SubBand[];
}

const parseRegion = (r: string): [string, number, number] | null => {
  const m = /^([^:]+):(\d+)-(\d+)/.exec(r.replace(/,/g, ''));
  return m ? [m[1], +m[2], +m[3]] : null;
};

const pct = (p: number | null | undefined, digits = 1) => (p == null ? '—' : `${(100 * p).toFixed(digits)}%`);
const PropCell: React.FC<{ v?: Prop }> = ({ v }) => !v || !v.n ? <span className="cls-muted">—</span> : (
  <span title={`${v.k} of ${v.n}; Wilson 95% CI ${pct(v.lo)}–${pct(v.hi)}`}>
    <strong>{v.k}</strong>/{v.n} <span>{pct(v.p)}</span>
    <span className="cls-ci">{pct(v.lo, 0)}–{pct(v.hi, 0)}</span>
  </span>
);

const ROW_LABEL: { [k: string]: string } = {
  intermediate: CATEGORY_LABEL.intermediate, premutation: CATEGORY_LABEL.premutation,
  reduced_penetrance: CATEGORY_LABEL.reduced_penetrance, pathogenic: 'Pathogenic-range allele',
  pathogenic_genotype: 'Pathogenic genotype',
};

/** Small histogram with the shared x domain (one per superpopulation). */
const MiniHist: React.FC<{ title: string; hist: Array<[number, number]>; xMin: number; xMax: number; ranges: Ranges; summ?: Summ }> =
  ({ title, hist, xMin, xMax, ranges, summ }) => {
    const W = 260, H = 90, L = 4, R = 4, T = 16, B = 14;
    const total = hist.reduce((a, [, n]) => a + n, 0);
    const maxN = Math.max(1, ...hist.map(([, n]) => n));
    const bw = (W - L - R) / Math.max(1, xMax - xMin + 1);
    const x = (u: number) => L + (u - xMin) * bw;
    const pmin = ranges.pathogenic_min;
    return (
      <div className="cls-mini">
        <svg viewBox={`0 0 ${W} ${H}`} width="100%">
          <text x={L} y={11} className="cls-mini-title">{title}</text>
          <text x={W - R} y={11} textAnchor="end" className="cls-mini-sub">{total} alleles · median {summ?.median ?? '—'}</text>
          {pmin != null && pmin <= xMax && (
            <rect x={x(Math.max(xMin, pmin))} y={T} width={Math.max(1, (xMax - Math.max(xMin, pmin) + 1) * bw)} height={H - T - B}
                  fill={CATEGORY_COLOR.pathogenic} opacity={0.1} />
          )}
          {hist.map(([u, n]) => {
            const h = (n / maxN) * (H - T - B);
            return (
              <rect key={u} x={x(u)} y={H - B - h} width={Math.max(1, bw - (bw > 4 ? 1.5 : 0))} height={h} className="cls-bar">
                <title>{`${u} units: ${n} allele${n > 1 ? 's' : ''}`}</title>
              </rect>
            );
          })}
          <line x1={L} x2={W - R} y1={H - B} y2={H - B} className="cls-axis" />
          <text x={L} y={H - 2} className="cls-mini-sub">{xMin}</text>
          <text x={W - R} y={H - 2} textAnchor="end" className="cls-mini-sub">{xMax}</text>
        </svg>
      </div>
    );
  };

/** One bar per sample (longest allele), longest first; threshold line at pathogenic_min. */
const Waterfall: React.FC<{ rows: WaterfallRow[]; ranges: Ranges }> = ({ rows, ranges }) => {
  const [hover, setHover] = useState<number | null>(null);
  if (!rows.length) return null;
  const W = 760, H = 200, L = 40, R = 8, T = 10, B = 22;
  const maxU = maxOf(rows.map(r => r.units), ranges.pathogenic_min ?? 0) * 1.05;
  const bw = (W - L - R) / rows.length;
  const y = (u: number) => H - B - (u / maxU) * (H - T - B);
  const ticks = [0, Math.round(maxU / 2), Math.round(maxU)];
  const h = hover != null ? rows[hover] : null;
  return (
    <div className="cls-chart" onMouseLeave={() => setHover(null)}>
      <svg viewBox={`0 0 ${W} ${H}`} width="100%" role="img" aria-label="Longest allele per sample">
        {ticks.map(t => (
          <g key={t}>
            <line x1={L} x2={W - R} y1={y(t)} y2={y(t)} className="cls-grid" />
            <text x={L - 4} y={y(t) + 3} textAnchor="end" className="cls-tick">{t}</text>
          </g>
        ))}
        {rows.map((r, i) => {
          const top = y(r.units);
          return (
            <g key={r.sample}>
              <rect x={L + i * bw + (bw > 4 ? 1 : 0)} y={top} width={Math.max(0.8, bw - (bw > 4 ? 2 : 0))} height={H - B - top}
                    rx={bw > 8 ? 2 : 0} fill={CATEGORY_COLOR[r.category] || '#94A3B8'} opacity={hover == null || hover === i ? 1 : 0.55} />
              <rect x={L + i * bw} y={T} width={bw} height={H - T - B} fill="transparent" onMouseEnter={() => setHover(i)} />
            </g>
          );
        })}
        {ranges.pathogenic_min != null && (
          <g>
            <line x1={L} x2={W - R} y1={y(ranges.pathogenic_min)} y2={y(ranges.pathogenic_min)} className="cls-threshold" />
            <text x={W - R} y={y(ranges.pathogenic_min) - 3} textAnchor="end" className="cls-tick">pathogenic ≥{ranges.pathogenic_min}</text>
          </g>
        )}
        <text x={L} y={H - 6} className="cls-tick">{rows.length} samples, longest allele first</text>
      </svg>
      {h && (
        <div className="cls-tooltip" style={{ left: `${(100 * (L + hover! * bw + bw / 2)) / W}%` }}>
          <strong>{h.sample}</strong>{h.superpopulation ? ` · ${h.superpopulation}` : ''}{h.sex ? ` · ${h.sex}` : ''}<br />
          {h.units}{h.other_units != null ? ` / ${h.other_units}` : ''} units · {CATEGORY_LABEL[h.category] || h.category}<br />
          {VERDICT_LABEL[h.verdict] || h.verdict}{h.percentile != null ? ` · gnomAD ${fmtPercentile(h.percentile)}` : ''}
        </div>
      )}
      <div className="cls-legend">
        {Array.from(new Set(rows.map(r => r.category))).map(c => (
          <span key={c}><span className="cls-swatch" style={{ background: CATEGORY_COLOR[c] || '#94A3B8' }} />{CATEGORY_LABEL[c] || c}</span>
        ))}
      </div>
    </div>
  );
};

const CohortLocusStats: React.FC<Props> = ({ folderPath, region, mode, markers, subBands }) => {
  const [stats, setStats] = useState<LocusStats | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [loading, setLoading] = useState(false);
  const [open, setOpen] = useState(true);
  const parsed = parseRegion(region);

  useEffect(() => {
    if (!folderPath || !parsed) return;
    const controller = new AbortController();
    setLoading(true); setError(null); setStats(null);
    axios.get(`${API_BASE}/api/population/locus-stats`, {
      params: { folder_path: folderPath, chr: parsed[0], start: parsed[1], end: parsed[2], mode }, signal: controller.signal,
    })
      .then(r => { if (!controller.signal.aborted) setStats(r.data); })
      .catch(e => {
        if (axios.isCancel(e) || controller.signal.aborted) return;
        setError(e?.response?.status === 404 ? 'none' : (e?.response?.data?.detail || e?.message || 'error'));
      })
      .finally(() => { if (!controller.signal.aborted) setLoading(false); });
    return () => controller.abort();
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [folderPath, region, mode]);

  const domain = useMemo(() => {
    if (!stats) return [0, 1];
    const all = stats.distributions.all || [];
    return [Math.max(0, minOf(all.map(([u]) => u)) - 1), maxOf(all.map(([u]) => u)) + 1];
  }, [stats]);

  if (error === 'none' || !parsed) return null;
  if (loading) return <div className="population-section cls"><div className="cls-muted">Computing cohort statistics for all samples…</div></div>;
  if (error) return <div className="population-section cls"><div className="cls-muted">Cohort statistics unavailable: {error}</div></div>;
  if (!stats) return null;

  const groups = stats.superpopulations.filter(g => g !== 'unknown');
  const cols = ['all', ...stats.superpopulations.filter(() => stats.superpopulations.length > 1)];
  const ranges: Ranges = stats.catalog;
  const ii = stats.interruptions;

  const exportCarriers = () => exportToCSV(
    Object.keys(stats.carriers.all.rows).flatMap(cat => cols.map(g => {
      const r = stats.carriers[g].rows[cat];
      return {
        gene: stats.gene, category: cat, group: g,
        carriers: r.carriers.k, samples: r.carriers.n, carrier_freq: r.carriers.p, carrier_ci_lo: r.carriers.lo, carrier_ci_hi: r.carriers.hi,
        alleles: r.alleles?.k ?? '', allele_n: r.alleles?.n ?? '', allele_freq: r.alleles?.p ?? '', allele_ci_lo: r.alleles?.lo ?? '', allele_ci_hi: r.alleles?.hi ?? '',
      };
    })), generateFilename(`carriers_${stats.gene}`, 'csv'));

  return (
    <div className="population-section cls">
      <div className="section-header-collapsible" onClick={() => setOpen(o => !o)}>
        <h3>Cohort statistics · {stats.gene}</h3>
        <span className="cls-muted">
          {stats.n_samples} samples · {stats.n_alleles_called} alleles called
          {stats.manifest ? ` · manifest ${stats.manifest.split('/').slice(-2).join('/')}` : ' · no cohort manifest'}
          {' '}{open ? '▾' : '▸'}
        </span>
      </div>
      {open && (
        <>
          <div className="cls-verdicts">
            {Object.entries(stats.verdicts).sort((a, b) => b[1] - a[1]).map(([v, n]) => (
              <span key={v} className="category-chip" style={{ background: VERDICT_COLOR[v] || '#64748B' }}>{VERDICT_LABEL[v] || v}: {n}</span>
            ))}
          </div>

          <ReferenceBackground
            chr={parsed[0]} start={parsed[1]} end={parsed[2]}
            ranges={ranges} subBands={subBands}
            markers={markers}
            overlay={{ label: `this cohort (${stats.n_alleles_called} alleles)`, hist: stats.distributions.all || [] }}
            compact
          />

          {groups.length > 1 && (
            <>
              <div className="cls-subtitle">Allele sizes by superpopulation</div>
              <div className="cls-grid-multiples">
                {groups.map(g => (
                  <MiniHist key={g} title={g} hist={stats.distributions[g] || []} xMin={domain[0]} xMax={domain[1]} ranges={ranges} summ={stats.summary[g]} />
                ))}
              </div>
            </>
          )}

          <div className="cls-subtitle">
            Carriers <span className="cls-muted">(Wilson 95% CI)</span>
            <button className="cls-link" onClick={exportCarriers}><Icon name="download" /> CSV</button>
          </div>
          <div className="cls-table-wrap">
            <table className="cls-table">
              <thead>
                <tr><th></th>{cols.map(g => <th key={g}>{g === 'all' ? `All (${stats.carriers.all.n_samples})` : `${g} (${stats.carriers[g].n_samples})`}</th>)}</tr>
              </thead>
              <tbody>
                {Object.keys(stats.carriers.all.rows)
                  .filter(cat => cat === 'pathogenic_genotype' || cat === 'pathogenic' || cat === 'intermediate' || stats.carriers.all.rows[cat].carriers.k > 0
                    || (cat === 'premutation' && ranges && (subBands || []).some(s => s.label === 'premutation'))
                    || (cat === 'reduced_penetrance' && (subBands || []).some(s => s.label === 'reduced_penetrance')))
                  .map(cat => (
                    <tr key={cat}>
                      <td><span className="cls-swatch" style={{ background: CATEGORY_COLOR[cat === 'pathogenic_genotype' ? 'pathogenic' : cat] }} />{ROW_LABEL[cat] || cat}
                        <span className="cls-muted"> {cat === 'pathogenic_genotype' ? 'samples' : 'carriers'}</span></td>
                      {cols.map(g => <td key={g}><PropCell v={stats.carriers[g].rows[cat]?.carriers} /></td>)}
                    </tr>
                  ))}
              </tbody>
            </table>
          </div>

          <div className="cls-subtitle">Longest allele per sample</div>
          <Waterfall rows={stats.waterfall} ranges={ranges} />

          <div className="cls-two">
            <div>
              <div className="cls-subtitle">Interruptions</div>
              <div className="cls-kv"><span>Alleles with ≥1 interruption</span><PropCell v={ii.alleles_interrupted} /></div>
              {Object.entries(ii.by_category).map(([c, v]) => (
                <div key={c} className="cls-kv"><span>· {CATEGORY_LABEL[c] || c}</span><PropCell v={v} /></div>
              ))}
              {ii.top_sequences.length > 0 && (
                <div className="cls-kv"><span>Most common</span>
                  <code>{ii.top_sequences.slice(0, 5).map(([s, n]) => `${s.length > 12 ? s.slice(0, 10) + '…' : s} ×${n}`).join(', ')}</code></div>
              )}
            </div>
            <div>
              <div className="cls-subtitle" title={stats.outlier_rule}>Outliers ({stats.outliers.length})</div>
              {stats.outliers.length === 0 ? <div className="cls-muted">None.</div> : (
                <div className="cls-table-wrap cls-outliers">
                  <table className="cls-table">
                    <thead><tr><th>Sample</th><th>Units</th><th>Category</th><th title="Cohort robust z (MAD)">z</th><th>gnomAD</th><th>Why</th></tr></thead>
                    <tbody>
                      {stats.outliers.slice(0, 100).map((o, i) => (
                        <tr key={i}>
                          <td>{o.sample}{o.hap ? <span className="cls-muted"> h{o.hap}</span> : null}{o.superpopulation ? <span className="cls-muted"> · {o.superpopulation}</span> : null}</td>
                          <td className="num">{o.units}</td>
                          <td><span className="category-chip" style={{ background: CATEGORY_COLOR[o.category] || '#64748B' }}>{CATEGORY_LABEL[o.category] || o.category}</span></td>
                          <td className="num">{o.robust_z ?? '—'}</td>
                          <td className="num" title={o.rarity ? RARITY_LABEL[o.rarity] : ''}>{fmtPercentile(o.percentile)}</td>
                          <td className="cls-muted">{o.reasons.join(', ')}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              )}
            </div>
          </div>
          <div className="cls-foot">
            Statistics over all {stats.n_files} VCFs of the folder ({stats.mode === 'cohort-assembly' ? 'haplotype VCFs merged per sample' : 'one diploid VCF per sample'}).
            Superpopulation and sex come from {stats.manifest ? 'the cohort manifest' : 'nowhere yet: add a cohort.tsv (sample, vcf, superpopulation, sex, …) to the folder'}.
          </div>
        </>
      )}
    </div>
  );
};

export default CohortLocusStats;
