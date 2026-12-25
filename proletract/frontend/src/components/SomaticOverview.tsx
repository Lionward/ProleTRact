import React, { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import { API_BASE } from '../lib/api';
import {
  SomaticStatus, SomaticSummary, SomaticBrief, SomaticPoint, ErrorModel, StatusGroup,
  GROUP_ORDER, GROUP_LABEL, copyLabel, fmtP, fmtPct,
} from '../lib/somatic';
import { niceTicks } from './SomaticLocusPanel';
import './Somatic.css';

/*
 * "Somatic" tab: genome-wide view of a TandemTwister v0.6.0 somatic run.
 *  - how many copies were tested and what came out (status breakdown, with the reason for every status)
 *  - fraction of changed reads against the evidence (-log10 p), mosaic copies labelled
 *  - the mosaic copies as a table (click -> locus page)
 *  - the learned error model (what the test compares against)
 */

interface Props {
  vcfPath: string;
  active: boolean;
  status: SomaticStatus | null;
  onOpenRegion?: (region: string) => void;
}

const SomaticOverview: React.FC<Props> = ({ vcfPath, active, status, onOpenRegion }) => {
  const [summary, setSummary] = useState<SomaticSummary | null>(null);
  const [model, setModel] = useState<ErrorModel | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [loading, setLoading] = useState(false);

  useEffect(() => {
    setSummary(null); setModel(null); setError(null);
  }, [vcfPath]);

  useEffect(() => {
    if (!active || !vcfPath || !status) return;
    let cancelled = false;
    if (status.has_somatic && !summary) {
      setLoading(true);
      axios.get(`${API_BASE}/api/vcf/somatic/summary`, { params: { vcf_path: vcfPath } })
        .then(r => { if (!cancelled) setSummary(r.data); })
        .catch(e => { if (!cancelled) setError(e.response?.data?.detail || e.message); })
        .finally(() => { if (!cancelled) setLoading(false); });
    }
    if (status.has_error_model && !model) {
      axios.get(`${API_BASE}/api/vcf/somatic/error-model`, { params: { vcf_path: vcfPath } })
        .then(r => { if (!cancelled) setModel(r.data); })
        .catch(() => { /* optional */ });
    }
    return () => { cancelled = true; };
  }, [active, vcfPath, status, summary, model]);

  if (!active) return null;
  if (!status) return <div className="som-empty">Checking for somatic tables…</div>;
  const run = status.run;

  const open = (region: string) => {
    if (!onOpenRegion) return;
    // the somatic table uses the VCF ID (chr:start-end, BED start); the locus page takes chr:pos-stop of the
    // record, which is the same interval for TandemTwister >= v0.4.0 (POS = anchor base = BED start)
    const m = region.match(/^([^:]+):(\d+)-(\d+)$/);
    onOpenRegion(m ? `${m[1]}:${m[2]}-${m[3]}` : region);
  };

  return (
    <div className="somov">
      <header className="somov-head">
        <div>
          <h2>Somatic mosaicism</h2>
          <div className="somov-run">
            <span>{run.subcommand ? <code>tandemtwister {run.subcommand}</code> : 'TandemTwister'} {status.tt_version}</span>
            {run.reads_type && <span>{run.reads_type} reads{['ONT', 'CLR'].includes((run.reads_type || '').toUpperCase()) ? ' (experimental for the somatic test)' : ''}</span>}
            <span>{run.tagged_bam ? 'phased BAM (-btg 1)' : 'no haplotype tags: copies separated by length'}</span>
            {run.tumour_normal && <span>tumour vs normal (-nm)</span>}
            {run.background && <span>background samples (-bg)</span>}
            {run.error_model_input && <span>error model from another run (-em)</span>}
            <span>p cutoff {run.somatic_p || '0.001'}</span>
          </div>
        </div>
      </header>

      {!status.has_somatic && <NoSomatic status={status} />}
      {status.has_somatic && loading && !summary && <div className="som-empty">Reading the somatic table…</div>}
      {error && <div className="som-empty som-error">{error}</div>}
      {summary && <SummaryView s={summary} pCut={Number(run.somatic_p) || 0.001} onOpen={open} />}
      {model && <ErrorModelCard m={model} />}
    </div>
  );
};

const NoSomatic: React.FC<{ status: SomaticStatus }> = ({ status }) => (
  <div className="somov-empty">
    <b>No somatic table next to this VCF.</b>
    <ul>
      <li>Run <code>tandemtwister somatic -b sample.bam … -o sample</code> (TandemTwister ≥ v0.6.0). It writes <code>sample.somatic.tsv.gz</code> next to <code>sample.vcf.gz</code>; load that VCF here.</li>
      <li>Best with a phased BAM (<code>-btg 1</code>) and ≥ 10 reads per copy (about 30×). For tumour/normal, run the normal first and pass it to the tumour with <code>-nm</code>.</li>
      {status.has_molecules && <li>This run has a molecule table: the Locus page shows every read under <i>Somatic &amp; reads</i>.</li>}
    </ul>
  </div>
);

/* ---------------------------------------------------------------- summary */
const SummaryView: React.FC<{ s: SomaticSummary; pCut: number; onOpen: (r: string) => void }> = ({ s, pCut, onOpen }) => {
  const [list, setList] = useState<'mosaic' | 'flagged'>('mosaic');
  const [hl, setHl] = useState<string | null>(null);
  const g = s.group_counts;
  return (
    <>
      <div className="somov-tiles">
        <div className="somov-tile mosaic">
          <div className="k">Mosaic copies</div>
          <div className="v">{s.status_counts.mosaic || 0}</div>
          <div className="d">{s.direction_counts.longer} longer · {s.direction_counts.shorter} shorter · at {new Set(s.mosaic.map(m => m.region)).size} loci</div>
        </div>
        <div className="somov-tile">
          <div className="k">Tested copies</div>
          <div className="v">{s.tested.toLocaleString()}</div>
          <div className="d">of {s.copies.toLocaleString()} copies at {s.loci.toLocaleString()} loci ({fmtPct(s.copies ? s.tested / s.copies : 0, 0)})</div>
        </div>
        <div className="somov-tile">
          <div className="k">Probably not mosaic</div>
          <div className="v">{g.probably_not || 0}</div>
          <div className="d">changed reads explained by tags, copies or errors</div>
        </div>
        <div className="somov-tile">
          <div className="k">Not tested</div>
          <div className="v">{g.not_tested || 0}</div>
          <div className="d">{topReasons(s, 'not_tested')}</div>
        </div>
      </div>

      <div className="somov-grid">
        <section className="som-card">
          <h3>Outcome of every copy</h3>
          <p className="som-sub">One row per copy of each repeat in the somatic table. Hover a status for what it means.</p>
          <div className="somov-stack" role="img" aria-label={GROUP_ORDER.map(k => `${GROUP_LABEL[k]} ${g[k] || 0}`).join(', ')}>
            {GROUP_ORDER.filter(k => g[k]).map(k => (
              <div key={k} className={`somov-seg ${k}`} style={{ flexGrow: g[k] }} title={`${GROUP_LABEL[k]}: ${g[k]}`} />
            ))}
          </div>
          <table className="somov-status">
            <tbody>
              {GROUP_ORDER.map(k => (
                <React.Fragment key={k}>
                  <tr className="grp">
                    <td><span className={`somov-sw ${k}`} />{GROUP_LABEL[k]}</td>
                    <td className="num">{(g[k] || 0).toLocaleString()}</td>
                    <td className="num muted">{fmtPct(s.copies ? (g[k] || 0) / s.copies : 0)}</td>
                  </tr>
                  {k !== 'mosaic' && k !== 'not_mosaic' && Object.entries(s.status_counts)
                    .filter(([st]) => s.status_info[st]?.group === k)
                    .sort((a, b) => b[1] - a[1])
                    .map(([st, n]) => (
                      <tr key={st} className="sub" title={s.status_info[st]?.explanation}>
                        <td>{s.status_info[st]?.label || st}</td>
                        <td className="num">{n.toLocaleString()}</td>
                        <td className="muted" style={{ fontSize: 11.5 }}>{s.status_info[st]?.explanation}</td>
                      </tr>
                    ))}
                </React.Fragment>
              ))}
            </tbody>
          </table>
        </section>

        <section className="som-card">
          <h3>Changed reads against the evidence</h3>
          <p className="som-sub">
            Copies with changed reads. A copy is called mosaic when its p-value is at most {pCut} (dashed line) and the
            changed reads cannot be explained another way. Click a point to open the locus.
            {s.points_truncated ? ' Not-mosaic points thinned for speed.' : ''}
          </p>
          <Scatter points={s.points} pCut={pCut} onOpen={onOpen} hl={hl} setHl={setHl} />
        </section>
      </div>

      <section className="som-card">
        <div className="som-card-head">
          <div>
            <h3>{list === 'mosaic' ? 'Mosaic copies' : 'Changed reads, probably not mosaic'}</h3>
            <p className="som-sub">
              {list === 'mosaic'
                ? 'Sorted by q (false discovery rate over the tested copies): the most certain first. Click a row to open the locus.'
                : 'These copies have changed reads, but TandemTwister found a likelier explanation (status).'}
            </p>
          </div>
          <div className="somov-tabs" role="tablist">
            <button role="tab" aria-selected={list === 'mosaic'} className={list === 'mosaic' ? 'on' : ''} onClick={() => setList('mosaic')}>Mosaic ({s.mosaic.length})</button>
            <button role="tab" aria-selected={list === 'flagged'} className={list === 'flagged' ? 'on' : ''} onClick={() => setList('flagged')}>Probably not ({s.flagged.length})</button>
          </div>
        </div>
        <CallTable rows={list === 'mosaic' ? s.mosaic : s.flagged} onOpen={onOpen} showStatus={list === 'flagged'} setHl={setHl} />
      </section>
    </>
  );
};

function topReasons(s: SomaticSummary, group: StatusGroup): string {
  const r = Object.entries(s.status_counts).filter(([st]) => s.status_info[st]?.group === group).sort((a, b) => b[1] - a[1]);
  if (!r.length) return 'none';
  return r.slice(0, 3).map(([st, n]) => `${n} ${(s.status_info[st]?.label || st).toLowerCase()}`).join(' · ');
}

/* fraction of changed reads (x) vs -log10 p (y) */
const Scatter: React.FC<{ points: SomaticPoint[]; pCut: number; onOpen: (r: string) => void; hl: string | null; setHl: (k: string | null) => void }> =
  ({ points, pCut, onOpen, hl, setHl }) => {
  const [hover, setHover] = useState<SomaticPoint | null>(null);
  const W = 520, H = 300, L = 44, R = 14, T = 12, B = 34;
  const ys = points.map(p => -Math.log10(Math.max(p.p ?? p.q ?? 1, 1e-300)));
  const yMax = Math.max(-Math.log10(pCut) * 1.4, ...ys.map(y => Math.min(y, 50))) * 1.05;
  const xMax = Math.min(1, Math.max(0.2, ...points.map(p => p.fraction)) * 1.1);
  const xOf = (v: number) => L + (v / xMax) * (W - L - R);
  const yOf = (v: number) => H - B - (Math.min(v, yMax) / yMax) * (H - B - T);
  const order: Record<string, number> = { not_tested: 0, not_mosaic: 1, probably_not: 2, mosaic: 3 };
  const sorted = useMemo(() => points.map((p, i) => ({ p, y: ys[i] })).sort((a, b) => order[a.p.status_group] - order[b.p.status_group]),
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [points]);
  const labels = sorted.filter(d => d.p.status === 'mosaic').sort((a, b) => b.y - a.y).slice(0, 10);
  const key = (p: SomaticPoint) => `${p.region}|${p.haplotype}`;
  if (!points.length) return <p className="som-sub">No copy has changed reads.</p>;
  return (
    <div className="som-chart">
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-label={`${points.length} copies with changed reads; ${labels.length} mosaic copies labelled`} onMouseLeave={() => { setHover(null); setHl(null); }}>
        {niceTicks(0, yMax, 5).map(t => (
          <g key={`y${t}`}><line className="som-grid" x1={L} x2={W - R} y1={yOf(t)} y2={yOf(t)} />
            <text className="som-tick" x={L - 6} y={yOf(t) + 3} textAnchor="end">{t}</text></g>
        ))}
        {niceTicks(0, xMax, 5).map(t => (
          <text key={`x${t}`} className="som-tick" x={xOf(t)} y={H - B + 14} textAnchor="middle">{Math.round(t * 100)}%</text>
        ))}
        <line className="somov-thr" x1={L} x2={W - R} y1={yOf(-Math.log10(pCut))} y2={yOf(-Math.log10(pCut))} />
        <text className="somov-thr-label" x={W - R} y={yOf(-Math.log10(pCut)) - 4} textAnchor="end">p = {pCut}</text>
        <line className="som-axis" x1={L} x2={W - R} y1={H - B} y2={H - B} />
        <line className="som-axis" x1={L} x2={L} y1={T} y2={H - B} />
        {sorted.map(({ p, y }) => (
          <circle key={key(p)} className={`somov-pt ${p.status_group}${hl === key(p) ? ' hl' : ''}`} cx={xOf(p.fraction)} cy={yOf(y)}
            r={p.status_group === 'mosaic' ? 5.5 : 4}
            onMouseEnter={() => { setHover(p); setHl(key(p)); }} onClick={() => onOpen(p.region)} />
        ))}
        {labels.map(({ p, y }) => (
          <text key={`l${key(p)}`} className="somov-ptlabel" x={xOf(p.fraction) + 8} y={yOf(y) + 4}>{p.gene || p.region.split(':')[0]}</text>
        ))}
        <text className="som-axis-label" x={(L + W - R) / 2} y={H - 4} textAnchor="middle">fraction of the reads of the copy with a new length</text>
        <text className="som-axis-label" transform={`translate(12 ${(T + H - B) / 2}) rotate(-90)`} textAnchor="middle">−log10 p</text>
      </svg>
      {hover && (
        <div className="som-tip">
          <b>{hover.gene ? `${hover.gene} · ` : ''}{hover.region}</b> · {copyLabel({ haplotype: hover.haplotype, phasing: hover.haplotype ? 'HP' : 'haploid' })}
          <div className="som-tip-sub">{fmtPct(hover.fraction)} changed{hover.direction ? ` (${hover.direction})` : ''} · p {fmtP(hover.p)} · q {fmtP(hover.q)} · {hover.status.replace(/_/g, ' ')}</div>
        </div>
      )}
      <div className="som-legend" style={{ marginTop: 4 }}>
        <span><i className="somov-sw mosaic" />mosaic</span>
        <span><i className="somov-sw probably_not" />probably not mosaic</span>
        <span><i className="somov-sw not_mosaic" />not mosaic</span>
      </div>
    </div>
  );
};

type SortKey = 'q' | 'fraction' | 'change' | 'gene';
const CallTable: React.FC<{ rows: SomaticBrief[]; onOpen: (r: string) => void; showStatus: boolean; setHl: (k: string | null) => void }> =
  ({ rows, onOpen, showStatus, setHl }) => {
  const [sort, setSort] = useState<SortKey>(showStatus ? 'fraction' : 'q');
  useEffect(() => setSort(showStatus ? 'fraction' : 'q'), [showStatus]);
  const sorted = useMemo(() => {
    const r = [...rows];
    const ch = (x: SomaticBrief) => (x.changed_median != null && x.inherited_length != null ? Math.abs(x.changed_median - x.inherited_length) : 0);
    if (sort === 'q') r.sort((a, b) => (a.q ?? 1) - (b.q ?? 1));
    if (sort === 'fraction') r.sort((a, b) => (b.fraction ?? 0) - (a.fraction ?? 0));
    if (sort === 'change') r.sort((a, b) => ch(b) - ch(a));
    if (sort === 'gene') r.sort((a, b) => (a.gene || '~').localeCompare(b.gene || '~'));
    return r;
  }, [rows, sort]);
  if (!rows.length) return <p className="som-sub">None.</p>;
  const th = (k: SortKey, label: string, cls = '') => (
    <th className={`sortable ${cls}`} onClick={() => setSort(k)} aria-sort={sort === k ? 'descending' : 'none'}>{label}{sort === k ? ' ▾' : ''}</th>
  );
  return (
    <div style={{ overflowX: 'auto' }}>
      <table className="somov-table">
        <thead>
          <tr>
            {th('gene', 'Locus')}
            <th>Copy</th>
            {showStatus && <th>Status</th>}
            <th className="num">Inherited</th>
            {th('change', 'Changed reads (median)', 'num')}
            {th('fraction', 'Fraction · 95% interval')}
            <th className="num">Reads</th>
            <th className="num">p</th>
            {th('q', 'q', 'num')}
          </tr>
        </thead>
        <tbody>
          {sorted.map(r => {
            const d = r.changed_median != null && r.inherited_length != null ? r.changed_median - r.inherited_length : null;
            const lo = r.fraction_low ?? 0, hi = r.fraction_high ?? 0, f = r.fraction ?? 0;
            return (
              <tr key={`${r.region}|${r.haplotype}`} className="clickable" onClick={() => onOpen(r.region)}
                onMouseEnter={() => setHl(`${r.region}|${r.haplotype}`)} onMouseLeave={() => setHl(null)}>
                <td>{r.gene && <span className="somov-gene">{r.gene}</span>}<span className="somov-region">{r.region}</span> <span className="muted">{r.motif.length <= 8 ? r.motif : `${r.motif.slice(0, 8)}…`}</span></td>
                <td>{r.haplotype === 0 ? 'single' : `${r.phasing === 'HP' ? 'HP' : '#'}${r.haplotype}`}</td>
                {showStatus && <td>{r.status_label}</td>}
                <td className="num">{r.inherited_length ?? '–'} bp</td>
                <td className="num"><span className={`somov-dir ${r.direction || ''}`}>{d != null ? `${d > 0 ? '+' : ''}${d} bp` : '–'}</span><span className="muted"> · {r.changed_reads}</span></td>
                <td>
                  {fmtPct(f)}
                  <span className="somov-ci" title={`95% interval ${fmtPct(lo)}–${fmtPct(hi)}`}>
                    <i style={{ left: `${lo * 100}%`, width: `${Math.max(2, (hi - lo) * 100)}%` }} />
                    <b style={{ left: `${f * 100}%` }} />
                  </span>
                </td>
                <td className="num">{r.reads}</td>
                <td className="num">{fmtP(r.p)}</td>
                <td className="num"><b>{fmtP(r.q)}</b></td>
              </tr>
            );
          })}
        </tbody>
      </table>
    </div>
  );
};

/* ------------------------------------------------------------ error model */
const ErrorModelCard: React.FC<{ m: ErrorModel }> = ({ m }) => {
  const [dir, setDir] = useState<'longer' | 'shorter'>('longer');
  const [units, setUnits] = useState<number>(m.units[0] ?? 1);
  const cell = (ms: string, ln: string) => m.rates.find(r => r.motif_size === ms && r.inherited_length === ln && r.units === units && r.direction === dir);
  const vals = m.rates.filter(r => r.units === units && r.direction === dir && r.error_rate > 0).map(r => r.error_rate);
  const lo = Math.log10(Math.max(1e-6, Math.min(...vals, 1))), hi = Math.log10(Math.max(1e-6, Math.max(...vals, 1e-6)));
  // sequential, one hue (indigo), light -> dark with the error rate (log scale)
  const ramp = ['#eef2ff', '#e0e7ff', '#c7d2fe', '#a5b4fc', '#818cf8', '#6366f1', '#4f46e5', '#4338ca', '#3730a3'];
  const color = (v: number) => {
    const t = hi > lo ? (Math.log10(v) - lo) / (hi - lo) : 0.5;
    return ramp[Math.max(0, Math.min(ramp.length - 1, Math.round(t * (ramp.length - 1))))];
  };
  if (!m.rates.length) {
    return (
      <section className="som-card">
        <h3>Error model</h3>
        <p className="som-sub">The error model is empty: too few regions to learn the sequencing errors, so no copy was tested. Use <code>-em</code> with the error model of a larger run, or <code>-bg</code> with healthy samples.</p>
        {m.wrong_tags && m.wrong_tags.haplotypes > 0 && <p className="som-sub">Wrong haplotype tag rate {fmtPct(m.wrong_tags.rate, 2)}.</p>}
      </section>
    );
  }
  return (
    <section className="som-card">
      <div className="som-card-head">
        <div>
          <h3>Learned error model</h3>
          <p className="som-sub">
            How often sequencing errors change a repeat by {units} motif{units > 1 ? 's' : ''} ({dir}), by motif size and inherited length.
            The somatic test counts a copy as mosaic only when it has more changed reads than this.
            {m.wrong_tags && m.wrong_tags.haplotypes > 0 && <> Reads with the wrong haplotype tag: <b>{fmtPct(m.wrong_tags.rate, 2)}</b> (learned from {m.wrong_tags.haplotypes?.toLocaleString()} copies).</>}
          </p>
        </div>
        <div style={{ display: 'flex', gap: 8, flexWrap: 'wrap' }}>
          <div className="somov-tabs" role="tablist" aria-label="Direction">
            {(['longer', 'shorter'] as const).map(d => <button key={d} className={dir === d ? 'on' : ''} onClick={() => setDir(d)}>{d}</button>)}
          </div>
          <div className="somov-tabs" role="tablist" aria-label="Change size in motifs">
            {m.units.map(u => <button key={u} className={units === u ? 'on' : ''} onClick={() => setUnits(u)}>{u} motif{u > 1 ? 's' : ''}</button>)}
          </div>
        </div>
      </div>
      <div style={{ overflowX: 'auto' }}>
        <table className="somov-heat">
          <thead>
            <tr><th>motif size \ length</th>{m.length_classes.map(l => <th key={l}>{l} bp</th>)}</tr>
          </thead>
          <tbody>
            {m.motif_sizes.map(ms => (
              <tr key={ms}>
                <th style={{ textAlign: 'right' }}>{ms} bp</th>
                {m.length_classes.map(ln => {
                  const c = cell(ms, ln);
                  if (!c) return <td key={ln} style={{ background: 'transparent', color: '#94a3b8' }}>–</td>;
                  const bg = color(c.error_rate);
                  const dark = ramp.indexOf(bg) >= 5;
                  return (
                    <td key={ln} style={{ background: bg, color: dark ? '#fff' : '#1e1b4b' }}
                      title={`${ms} bp motif, ${ln} bp: ${fmtPct(c.error_rate, 2)} of reads ${dir} by ${units} motif(s) · learned from ${c.haplotypes} copies (rho ${c.rho})`}>
                      {c.error_rate >= 0.001 ? `${(c.error_rate * 100).toFixed(c.error_rate >= 0.1 ? 0 : 1)}%` : '<0.1%'}
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </section>
  );
};

export default SomaticOverview;
