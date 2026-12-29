import React, { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import { API_BASE } from '../lib/api';
import {
  SomaticRegionResponse, SomaticRow, MoleculeData, MoleculeRead, copyLabel, fmtP, fmtPct,
} from '../lib/somatic';
import './Somatic.css';

/*
 * Locus page: the Somatic tab, or below the reads when there is no somatic table. Shows TandemTwister v0.6.0's side tables for one locus:
 *  - the somatic table (one card per copy): status, read-length histogram around the inherited
 *    length, fraction of changed reads with its 95% interval against the expected error rate;
 *  - the molecule table (-mol true): every read at its repeat length, and why reads were not used.
 */

interface Props {
  vcfPath: string;
  region: string;
  active: boolean;           // fetch when the tab is opened
  somaticRun?: boolean;      // the VCF comes from `tandemtwister somatic`
  vcfAlleleBp?: Array<number | null>;   // allele lengths of the VCF call (bp), for the ±1 bp homopolymer note
  isHomopolymer?: boolean;
}

const SomaticLocusPanel: React.FC<Props> = ({ vcfPath, region, active, somaticRun, vcfAlleleBp, isHomopolymer }) => {
  const [data, setData] = useState<SomaticRegionResponse | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [loading, setLoading] = useState(false);

  useEffect(() => {
    if (!active || !vcfPath || !region) return;
    let cancelled = false;
    setLoading(true); setError(null);
    axios.get(`${API_BASE}/api/vcf/somatic/region`, { params: { vcf_path: vcfPath, region } })
      .then(r => { if (!cancelled) setData(r.data); })
      .catch(e => { if (!cancelled) { setError(e.response?.data?.detail || e.message); setData(null); } })
      .finally(() => { if (!cancelled) setLoading(false); });
    return () => { cancelled = true; };
  }, [vcfPath, region, active]);

  if (!active) return null;
  if (loading && !data) return <div className="som-empty">Loading the side tables…</div>;
  if (error) return <div className="som-empty som-error">Could not read the somatic / molecule tables: {error}</div>;
  if (!data) return null;

  if (data.somatic === null && data.molecules === null) {
    return (
      <div className="som som-none">
        <h3>No somatic or read tables for this VCF</h3>
        <p>
          TandemTwister v0.6.0 writes them next to the VCF, with the same <code>-o</code> prefix:
        </p>
        <ul>
          <li><code>&lt;output&gt;.somatic.tsv.gz</code>: <code>tandemtwister somatic …</code> tests every copy of every repeat for mosaicism (reads with another length than the inherited one).</li>
          <li><code>&lt;output&gt;.molecules.tsv.gz</code>: add <code>-mol true</code> (germline or somatic) to get one row per read.</li>
        </ul>
      </div>
    );
  }

  const rows = data.somatic || [];
  const motifLen = (data.motifs[0] || rows[0]?.motif || 'N').length;
  return (
    <div className="som">
      {somaticRun && (
        <div className="som-note">
          This VCF comes from <code>tandemtwister somatic</code>: it holds only the two <b>inherited</b> alleles.
          Lengths found in only some cells are shown here.
        </div>
      )}
      {data.somatic !== null && rows.length === 0 && (
        <div className="som-note">The somatic table has no row for this locus ({data.region_id}).</div>
      )}
      {rows.length > 0 && (
        <SomaticCopies rows={rows} motifLen={motifLen} vcfAlleleBp={vcfAlleleBp} isHomopolymer={isHomopolymer} />
      )}
      {data.molecules && <ReadStrip mol={data.molecules} motifLen={motifLen} rows={rows} />}
      {data.molecules === null && rows.length > 0 && (
        <p className="som-sub">Run with <code>-mol true</code> to see every read and why reads were not used.</p>
      )}
    </div>
  );
};

/* ---------------------------------------------------------------- copies */
const SomaticCopies: React.FC<{ rows: SomaticRow[]; motifLen: number; vcfAlleleBp?: Array<number | null>; isHomopolymer?: boolean }> =
  ({ rows, motifLen, vcfAlleleBp, isHomopolymer }) => {
  // one x scale for all copies, so a copy's changed reads can be compared with the other copy
  const domain = useMemo(() => {
    let lo = Infinity, hi = -Infinity;
    rows.forEach(r => {
      r.lengths.forEach(([L]) => { lo = Math.min(lo, L); hi = Math.max(hi, L); });
      if (r.inherited_length != null) { lo = Math.min(lo, r.inherited_length); hi = Math.max(hi, r.inherited_length); }
    });
    if (!isFinite(lo)) return [0, 1] as [number, number];
    const pad = Math.max(motifLen, Math.round((hi - lo) * 0.04));
    return [Math.max(0, lo - pad), hi + pad] as [number, number];
  }, [rows, motifLen]);
  const fracMax = useMemo(() => {
    const m = Math.max(0.1, ...rows.map(r => Math.max(r.fraction_high ?? 0, r.expected_noise ?? 0)));
    return Math.min(1, Math.ceil(m * 1.15 * 10) / 10);
  }, [rows]);
  const hpNote = isHomopolymer && vcfAlleleBp && rows.some((r, i) => {
    const v = vcfAlleleBp[rows.length === 1 ? 0 : i];
    return v != null && r.inherited_length != null && v !== r.inherited_length;
  });
  const mosaicCount = rows.filter(r => r.status === 'mosaic').length;

  return (
    <section className="som-card">
      <div className="som-card-head">
        <div>
          <h3>Somatic mosaicism</h3>
          <p className="som-sub">
            {mosaicCount > 0
              ? `${mosaicCount} of ${rows.length} cop${rows.length > 1 ? 'ies' : 'y'} with more changed reads than sequencing errors explain.`
              : `No mosaic copy at this locus.`}
            {' '}Reads separated by {rows[0].phasing_explanation || rows[0].phasing}.
          </p>
        </div>
        <HistLegend />
      </div>
      {hpNote && (
        <div className="som-note subtle">
          Homopolymer: the somatic test compares reads with their most common length, the VCF uses the homopolymer
          model (-hpm), so the inherited length here can differ from the VCF allele, mostly by 1 bp.
        </div>
      )}
      <div className="som-copies">
        {rows.map(r => <CopyCard key={r.haplotype} row={r} domain={domain} fracMax={fracMax} motifLen={motifLen} />)}
      </div>
    </section>
  );
};

const HistLegend: React.FC = () => (
  <div className="som-legend" aria-label="Legend">
    <span><i className="sw inherited" />inherited length</span>
    <span><i className="sw near" />within one motif</span>
    <span><i className="sw longer" />longer</span>
    <span><i className="sw shorter" />shorter</span>
  </div>
);

const CopyCard: React.FC<{ row: SomaticRow; domain: [number, number]; fracMax: number; motifLen: number }> =
  ({ row, domain, fracMax, motifLen }) => {
  const tested = row.status === 'mosaic' || row.status === 'not_mosaic';
  const changedBp = row.changed_median != null && row.inherited_length != null ? row.changed_median - row.inherited_length : null;
  return (
    <div className={`som-copy grp-${row.status_group}`}>
      <div className="som-copy-head">
        <span className="som-copy-title">{copyLabel(row)}</span>
        <span className={`som-badge grp-${row.status_group}`} title={row.status_explanation}>
          <span aria-hidden>{GROUP_ICON[row.status_group]}</span> {row.status_label}
        </span>
      </div>
      <p className="som-expl">{row.status_explanation}</p>
      <LengthHistogram row={row} domain={domain} motifLen={motifLen} />
      {row.changed_reads > 0 && row.fraction != null && (
        <FractionBar row={row} max={fracMax} />
      )}
      <dl className="som-stats">
        <div><dt>Reads</dt><dd>{row.reads}</dd></div>
        <div><dt>Inherited</dt><dd>{row.inherited_length ?? '–'} bp{row.inherited_length != null && motifLen > 0 ? <span className="muted"> · {(row.inherited_length / motifLen).toFixed(motifLen > 1 ? 1 : 0)} units</span> : null}</dd></div>
        <div><dt>Changed reads</dt><dd>{row.changed_reads}{row.direction ? <span className="muted"> {row.direction}</span> : null}</dd></div>
        {changedBp != null && (
          <div><dt>Change (median)</dt><dd>{changedBp > 0 ? '+' : ''}{changedBp} bp<span className="muted"> · {row.changed_min}–{row.changed_max} bp</span></dd></div>
        )}
        {row.changed_reads > 0 && <div><dt>p / q</dt><dd>{fmtP(row.p)} / <b>{fmtP(row.q)}</b></dd></div>}
        {!tested && row.changed_reads === 0 && <div><dt>Test</dt><dd className="muted">not run</dd></div>}
      </dl>
      {row.read_kinds.length > 0 && <ReadKinds row={row} />}
    </div>
  );
};

const GROUP_ICON: Record<string, string> = { mosaic: '◆', not_mosaic: '✓', probably_not: '!', not_tested: '–' };

/* Read-length histogram of one copy. Bars: reads per repeat length (bp). */
const LengthHistogram: React.FC<{ row: SomaticRow; domain: [number, number]; motifLen: number }> = ({ row, domain, motifLen }) => {
  const [hover, setHover] = useState<number | null>(null);
  const W = 760, H = 170, L = 40, R = 10, T = 16, B = 28;
  const [x0, x1] = domain;
  const span = Math.max(1, x1 - x0);
  const xOf = (v: number) => L + ((v - x0) / span) * (W - L - R);
  const maxN = Math.max(1, ...row.lengths.map(([, n]) => n));
  const bw = Math.max(2, Math.min(14, ((W - L - R) / span) * 0.8));
  const inh = row.inherited_length;
  const minChange = row.min_change ?? motifLen;
  const kind = (len: number) => {
    if (inh == null) return 'near';
    const d = len - inh;
    if (d === 0) return 'inherited';
    if (d >= minChange) return 'longer';
    if (-d >= minChange) return 'shorter';
    return 'near';
  };
  const ticks = niceTicks(x0, x1, 6);
  // square-root scale: a mosaic copy has a few changed reads next to many inherited ones
  const yOf = (n: number) => H - B - (H - B - T) * Math.sqrt(n / maxN);
  const yTicks = Array.from(new Set([1, ...niceTicks(0, maxN, 3)].filter(t => Number.isInteger(t) && t > 0 && t <= maxN)));
  const hovered = hover != null ? row.lengths.find(([len]) => len === hover) : null;
  return (
    <div className="som-chart">
      <svg viewBox={`0 0 ${W} ${H}`} role="img"
        aria-label={`Read lengths of ${copyLabel(row)}: ${row.lengths.map(([l, n]) => `${n} reads at ${l} bp`).join(', ')}`}
        onMouseLeave={() => setHover(null)}>
        {yTicks.map(t => {
          const y = yOf(t);
          return <g key={t}><line className="som-grid" x1={L} x2={W - R} y1={y} y2={y} /><text className="som-tick" x={L - 5} y={y + 3} textAnchor="end">{t}</text></g>;
        })}
        {inh != null && row.min_change != null && (
          <rect className="som-zone" x={xOf(inh - minChange + 0.5)} y={T} width={Math.max(0, xOf(inh + minChange - 0.5) - xOf(inh - minChange + 0.5))} height={H - B - T}>
            <title>Lengths within one change step ({minChange} bp) of the inherited length are not counted as changed</title>
          </rect>
        )}
        {inh != null && (
          <g className="som-inh">
            <line x1={xOf(inh)} x2={xOf(inh)} y1={T - 6} y2={H - B} />
            <text x={xOf(inh)} y={T - 6} textAnchor="middle" dy="-1">inherited {inh} bp</text>
          </g>
        )}
        {row.lengths.map(([len, n]) => {
          const h = Math.max(1.5, H - B - yOf(n));
          const x = xOf(len) - bw / 2;
          return (
            <g key={len} onMouseEnter={() => setHover(len)}>
              <rect x={x - 3} y={T} width={bw + 6} height={H - B - T} fill="transparent" />
              <rect className={`som-bar ${kind(len)}`} x={x} y={H - B - h} width={bw} height={h} rx={Math.min(3, bw / 2)} />
            </g>
          );
        })}
        <line className="som-axis" x1={L} x2={W - R} y1={H - B} y2={H - B} />
        {ticks.map(t => <text key={t} className="som-tick" x={xOf(t)} y={H - B + 13} textAnchor="middle">{t}</text>)}
        <text className="som-axis-label" x={(L + W - R) / 2} y={H - 3} textAnchor="middle">repeat length in the read (bp)</text>
        <text className="som-axis-label" transform={`translate(9 ${(T + H - B) / 2}) rotate(-90)`} textAnchor="middle">reads (√ scale)</text>
      </svg>
      {hovered && (
        <div className="som-tip">
          <b>{hovered[0]} bp</b>{motifLen > 1 ? ` (${(hovered[0] / motifLen).toFixed(1)} units)` : ''} · {hovered[1]} read{hovered[1] > 1 ? 's' : ''}
          {inh != null && hovered[0] !== inh ? ` · ${hovered[0] > inh ? '+' : ''}${hovered[0] - inh} bp` : ' · inherited'}
        </div>
      )}
    </div>
  );
};

/* Fraction of changed reads with its 95% interval, against the expected error fraction. */
const FractionBar: React.FC<{ row: SomaticRow; max: number }> = ({ row, max }) => {
  const W = 760, H = 46, L = 34, R = 10;
  const xOf = (v: number) => L + (Math.min(v, max) / max) * (W - L - R);
  const f = row.fraction ?? 0, lo = row.fraction_low ?? f, hi = row.fraction_high ?? f;
  const noise = row.expected_noise;
  const ticks = niceTicks(0, max, 5);
  return (
    <div className="som-chart">
      <svg viewBox={`0 0 ${W} ${H}`} role="img"
        aria-label={`${fmtPct(f)} of the reads changed (95% interval ${fmtPct(lo)} to ${fmtPct(hi)})${noise != null ? `, errors explain ${fmtPct(noise)}` : ''}`}>
        <line className="som-axis" x1={L} x2={W - R} y1={20} y2={20} />
        {noise != null && (
          <g className="som-noise">
            <rect x={L} y={13} width={Math.max(1, xOf(noise) - L)} height={14} rx={2} />
            <line x1={xOf(noise)} x2={xOf(noise)} y1={9} y2={31} />
          </g>
        )}
        <rect className={`som-ci grp-${row.status_group}`} x={xOf(lo)} y={16} width={Math.max(2, xOf(hi) - xOf(lo))} height={8} rx={4} />
        <circle className={`som-dot grp-${row.status_group}`} cx={xOf(f)} cy={20} r={5.5} />
        <text className="som-val" x={xOf(f)} y={9} textAnchor="middle">{fmtPct(f)}</text>
        {ticks.map(t => <text key={t} className="som-tick" x={xOf(t)} y={42} textAnchor="middle">{Math.round(t * 100)}%</text>)}
      </svg>
      <div className="som-frac-caption">
        Changed reads {fmtPct(f)} (95% interval {fmtPct(lo)}–{fmtPct(hi)})
        {noise != null && <> · errors explain about <b>{fmtPct(noise, 1)}</b> (grey)</>}
      </div>
    </div>
  );
};

/* Reads by strand x base quality (ONT errors differ by strand and quality). */
const KIND_SHORT = ['+ low', '+ mid', '+ high', '− low', '− mid', '− high'];
const ReadKinds: React.FC<{ row: SomaticRow }> = ({ row }) => {
  const inh = row.inherited_length;
  const totals = [0, 0, 0, 0, 0, 0], changed = [0, 0, 0, 0, 0, 0];
  const step = row.min_change ?? 1;
  row.read_kinds.forEach(k => k.counts.forEach((c, i) => {
    totals[i] += c;
    if (inh != null && Math.abs(k.length - inh) >= step) changed[i] += c;
  }));
  const n = totals.reduce((a, b) => a + b, 0);
  if (!n) return null;
  return (
    <details className="som-kinds">
      <summary>Reads by strand and base quality</summary>
      <table>
        <thead><tr><th>Kind</th>{KIND_SHORT.map(k => <th key={k} className="num">{k}</th>)}</tr></thead>
        <tbody>
          <tr><td>reads</td>{totals.map((t, i) => <td key={i} className="num">{t}</td>)}</tr>
          <tr><td>changed</td>{changed.map((t, i) => <td key={i} className="num">{t}</td>)}</tr>
        </tbody>
      </table>
      <p className="som-sub">+ = the strand that shows the motif, − = the other strand; base quality &lt;28, 28–35, ≥36. Changed reads piling up on one strand or at low quality point to sequencing errors.</p>
    </details>
  );
};

/* ------------------------------------------------------------ read strip */
const USED_STATUSES = new Set(['spanning', 'clipped_spanning']);
const ReadStrip: React.FC<{ mol: MoleculeData; motifLen: number; rows: SomaticRow[] }> = ({ mol, motifLen, rows }) => {
  const [hover, setHover] = useState<MoleculeRead | null>(null);
  const plotted = mol.reads.filter(r => (r.length != null && USED_STATUSES.has(r.status)) || (r.status === 'ends_in_repeat' && r.min_length != null));
  const haps = Array.from(new Set(plotted.map(r => r.haplotype ?? 0))).sort((a, b) => a - b);
  const W = 760, rowH = 46, L = 64, R = 12, T = 8, B = 30;
  const H = T + B + Math.max(1, haps.length) * rowH;
  let lo = Infinity, hi = -Infinity;
  plotted.forEach(r => { const v = (r.length ?? r.min_length) as number; lo = Math.min(lo, v); hi = Math.max(hi, v); });
  rows.forEach(r => { if (r.inherited_length != null) { lo = Math.min(lo, r.inherited_length); hi = Math.max(hi, r.inherited_length); } });
  if (!isFinite(lo)) { lo = 0; hi = 1; }
  const pad = Math.max(motifLen, Math.round((hi - lo) * 0.04));
  const x0 = Math.max(0, lo - pad), x1 = hi + pad;
  const xOf = (v: number) => L + ((v - x0) / Math.max(1, x1 - x0)) * (W - L - R);
  const ticks = niceTicks(x0, x1, 6);
  const jitter = (s: string) => { let h = 0; for (let i = 0; i < s.length; i++) h = (h * 31 + s.charCodeAt(i)) | 0; return ((h >>> 0) % 1000) / 1000; };
  const notShown = Object.entries(mol.status_counts).filter(([s]) => !USED_STATUSES.has(s) && s !== 'ends_in_repeat');
  const used = Object.entries(mol.status_counts).filter(([s]) => USED_STATUSES.has(s)).reduce((a, [, n]) => a + n, 0);
  const ends = mol.status_counts['ends_in_repeat'] || 0;
  const hapLabel = (h: number) => {
    const row = rows.find(r => r.haplotype === h);
    return h === 0 ? (row?.phasing === 'haploid' ? 'one copy' : 'untagged') : `HP ${h}`;
  };

  return (
    <section className="som-card">
      <div className="som-card-head">
        <div>
          <h3>Length of every read</h3>
          <p className="som-sub">
            {used} reads used{ends ? `, ${ends} end inside the repeat` : ''}
            {notShown.length ? `, ${notShown.reduce((a, [, n]) => a + n, 0)} not used` : ''} (molecule table, <code>-mol true</code>).
            One dot per read at its repeat length; ▸ marks a read that ends inside the repeat, so the allele is at least that long.
          </p>
        </div>
        <div className="som-legend">
          <span><i className="sw dot-plus" />+ strand</span>
          <span><i className="sw dot-minus" />− strand</span>
          <span><i className="sw ends">▸</i>ends in repeat</span>
        </div>
      </div>
      <div className="som-chart">
        <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-label={`Repeat length of ${plotted.length} reads by haplotype`} onMouseLeave={() => setHover(null)}>
          {haps.map((h, i) => {
            const y0 = T + i * rowH;
            const inh = rows.find(r => r.haplotype === h)?.inherited_length;
            return (
              <g key={h}>
                <rect className="som-lane" x={L} y={y0 + 3} width={W - L - R} height={rowH - 6} rx={6} />
                <text className="som-lane-label" x={L - 8} y={y0 + rowH / 2 + 4} textAnchor="end">{hapLabel(h)}</text>
                {inh != null && <line className="som-inh-lane" x1={xOf(inh)} x2={xOf(inh)} y1={y0 + 3} y2={y0 + rowH - 3} />}
                {plotted.filter(r => (r.haplotype ?? 0) === h).map(r => {
                  const cy = y0 + 9 + jitter(r.read) * (rowH - 18);
                  if (r.status === 'ends_in_repeat') {
                    const x = xOf(r.min_length as number);
                    return <path key={r.read} className="som-ends" d={`M${x - 4},${cy - 5} L${x + 4},${cy} L${x - 4},${cy + 5} Z`}
                      onMouseEnter={() => setHover(r)} />;
                  }
                  return <circle key={r.read} className={`som-read ${r.strand === '-' ? 'minus' : 'plus'}`} cx={xOf(r.length as number)} cy={cy} r={3.4}
                    onMouseEnter={() => setHover(r)} />;
                })}
              </g>
            );
          })}
          <line className="som-axis" x1={L} x2={W - R} y1={H - B} y2={H - B} />
          {ticks.map(t => <text key={t} className="som-tick" x={xOf(t)} y={H - B + 13} textAnchor="middle">{t}</text>)}
          <text className="som-axis-label" x={(L + W - R) / 2} y={H - 3} textAnchor="middle">repeat length in the read (bp)</text>
        </svg>
        {hover && (
          <div className="som-tip">
            <b>{hover.status === 'ends_in_repeat' ? `≥ ${hover.min_length}` : hover.length} bp</b>
            {hover.units != null && <> · {hover.units} units</>} · {hover.strand} strand · MAPQ {hover.mapq ?? '–'}
            {hover.base_quality != null && <> · BQ {hover.base_quality}</>}
            {hover.phase_block != null && <> · PS {hover.phase_block}</>}
            <div className="som-tip-sub">{mol.status_info?.[hover.status] || hover.status}{hover.motif_path ? ` · motifs ${hover.motif_path}` : ''}</div>
          </div>
        )}
      </div>
      {notShown.length > 0 && (
        <div className="som-chips">
          <span className="muted">Not used:</span>
          {notShown.sort((a, b) => b[1] - a[1]).map(([s, n]) => (
            <span key={s} className="som-chip" title={mol.status_info?.[s] || s}>{s.replace(/_/g, ' ')} <b>{n}</b></span>
          ))}
        </div>
      )}
      {mol.truncated && <p className="som-sub">Showing the first {mol.reads.length} of {mol.total} reads.</p>}
    </section>
  );
};

/* ---------------------------------------------------------------- utils */
export function niceTicks(lo: number, hi: number, n: number): number[] {
  const span = hi - lo;
  if (!(span > 0)) return [lo];
  const raw = span / Math.max(1, n);
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 5, 10].map(m => m * mag).find(s => s >= raw) || raw;
  const out: number[] = [];
  for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step) out.push(+t.toFixed(10));
  return out;
}

export default SomaticLocusPanel;
