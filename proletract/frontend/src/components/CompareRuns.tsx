import React, { useEffect, useState } from 'react';
import Icon from './Icon';
import FileBrowser from './FileBrowser';
import axios from 'axios';
import { CATEGORY_COLOR, CATEGORY_LABEL, VERDICT_COLOR, VERDICT_LABEL } from '../lib/interpretation';
import { exportToCSV, generateFilename } from '../utils/exportUtils';
import './CohortLocusStats.css';
import './PathogenicOverview.css';
import './PopulationCoverageNote.css';

import { API_BASE } from '../lib/api';
import { MODEL_NAME } from '../lib/modelChanges';

interface Discordant { id: string; region: string; motif?: string; len_a: number[]; len_b: number[]; max_diff_bp: number; max_diff_units: number; ploidy_differs: boolean; ref_len: number; models?: { a: string[]; b: string[] }; }
interface CatRow { catalog_id: string; gene: string; region?: string; a: Array<{ units: number | null; category: string }>; b: Array<{ units: number | null; category: string }>; verdict_a: string; verdict_b: string; max_unit_diff: number | null; }
interface Result {
  a: { files: string[]; samples: string[]; n_loci: number }; b: { files: string[]; samples: string[]; n_loci: number };
  n_shared: number; n_only_a: number; n_only_b: number; n_called_both: number; n_called_only_a: number; n_called_only_b: number;
  n_identical_sequence: number | null; n_identical_length: number; n_ploidy_differs: number;
  length_diff_histogram: Array<[string, number]>; n_explained_by_models?: number; n_discordant: number; discordant: Discordant[];
  catalog: CatRow[]; n_catalog_verdict_differs: number;
}

interface Props { vcfPath: string; onOpenRegion?: (region: string) => void; }

const Tile: React.FC<{ label: string; value: React.ReactNode; sub?: string }> = ({ label, value, sub }) => (
  <div className="cmp-tile"><div className="cmp-tile-value">{value}</div><div className="cmp-tile-label">{label}</div>{sub && <div className="cls-muted">{sub}</div>}</div>
);

const Units: React.FC<{ a: Array<{ units: number | null; category: string }> }> = ({ a }) => !a.length ? <span className="cls-muted">—</span> : (
  <>{a.map((x, i) => <span key={i} className="overview-unit" style={{ color: CATEGORY_COLOR[x.category] }} title={CATEGORY_LABEL[x.category]}>{x.units ?? '·'}</span>)}</>
);

/** "A: stutter model": what changed the alleles of one run, when that explains the difference */
const reason = (m?: { a: string[]; b: string[] }): string => (m ? (['a', 'b'] as const)
  .filter(k => m[k].length).map(k => `${k.toUpperCase()}: ${m[k].map(x => MODEL_NAME[x] || x).join(' + ')}`).join(' · ') : '');

/** Compare the loaded VCF (A) with another run of the same sample (B). */
const CompareRuns: React.FC<Props> = ({ vcfPath, onOpenRegion }) => {
  const [b, setB] = useState('');
  const [b2, setB2] = useState('');
  const [res, setRes] = useState<Result | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [catAll, setCatAll] = useState(false);
  const [browsing, setBrowsing] = useState<'b' | 'b2' | null>(null);
  const [siblings, setSiblings] = useState<Array<{ name: string; path: string }>>([]);
  const dirOf = (p: string) => p.replace(/\/[^/]+$/, '');

  // Other VCFs next to A: the usual place for another run of the same sample
  useEffect(() => {
    if (!vcfPath) return;
    axios.get(`${API_BASE}/api/files/browse`, { params: { path: dirOf(vcfPath), mode: 'file' } })
      .then(r => setSiblings((r.data.files || []).filter((f: { path: string }) => f.path !== vcfPath).slice(0, 12)))
      .catch(() => setSiblings([]));
  }, [vcfPath]);

  const run = () => {
    if (!b.trim()) return;
    setLoading(true); setError(null);
    axios.get(`${API_BASE}/api/compare`, { params: { vcf_a: vcfPath, vcf_b: b.trim(), vcf_b2: b2.trim() || undefined } })
      .then(r => setRes(r.data))
      .catch(e => setError(e?.response?.data?.detail || e?.message || 'comparison failed'))
      .finally(() => setLoading(false));
  };

  const pct = (n: number, d: number) => d ? `${((100 * n) / d).toFixed(n === d ? 0 : 2)}%` : '—';
  const histMax = res ? Math.max(1, ...res.length_diff_histogram.map(([, n]) => n)) : 1;
  const catRows = (res?.catalog || []).filter(r => catAll || r.verdict_a !== r.verdict_b || (r.max_unit_diff ?? 0) > 0);

  return (
    <div className="pathogenic-overview">
      <div className="overview-header">
        <div>
          <h2>Compare runs</h2>
          <p className="overview-sub">The loaded VCF (A) against another run of the same sample (B): other parameters, another version, or the assembly-based calls (give both haplotype VCFs).</p>
        </div>
      </div>
      <div className="cmp-form">
        <label>A <code title={vcfPath}>{vcfPath.split('/').pop()}</code></label>
        <div className="cmp-file">
          <input className="overview-search" placeholder="B: path to VCF (or haplotype 1 VCF)" value={b}
            onChange={e => setB(e.target.value)} onKeyDown={e => { if (e.key === 'Enter') run(); }} />
          <button type="button" className="cmp-browse" onClick={() => setBrowsing('b')}>Browse…</button>
        </div>
        <div className="cmp-file cmp-file-small">
          <input className="overview-search" placeholder="B haplotype 2 VCF (optional)" value={b2}
            onChange={e => setB2(e.target.value)} onKeyDown={e => { if (e.key === 'Enter') run(); }} />
          <button type="button" className="cmp-browse" onClick={() => setBrowsing('b2')}>Browse…</button>
        </div>
        <button className="overview-export" onClick={run} disabled={loading || !b.trim()}>{loading ? 'Comparing…' : 'Compare'}</button>
      </div>
      {siblings.length > 0 && !b && (
        <div className="cmp-siblings">
          <span className="cls-muted">Other VCFs in the same folder:</span>
          {siblings.map(f => (
            <button key={f.path} type="button" className="pop-coverage-chip" onClick={() => setB(f.path)} title={f.path}>{f.name}</button>
          ))}
        </div>
      )}
      <FileBrowser
        isOpen={browsing !== null}
        onClose={() => setBrowsing(null)}
        onSelect={(path) => { if (browsing === 'b2') setB2(path); else setB(path); setBrowsing(null); }}
        mode="file"
        initialPath={dirOf((browsing === 'b2' ? b2 : b) || vcfPath)}
        title={browsing === 'b2' ? 'Select B haplotype 2 VCF' : 'Select VCF B'}
      />
      {error && <div className="error-message">Error: {error}</div>}
      {res && (
        <>
          <div className="cmp-tiles">
            <Tile label="loci in both" value={res.n_shared.toLocaleString()} sub={`${res.n_only_a} only in A · ${res.n_only_b} only in B`} />
            {res.n_identical_sequence != null
              ? <Tile label="identical sequence" value={pct(res.n_identical_sequence, res.n_called_both)} sub={`${res.n_identical_sequence.toLocaleString()} of ${res.n_called_both.toLocaleString()} called in both`} />
              : <Tile label="identical sequence" value="–" sub="one of the files has no allele sequences" />}
            <Tile label="identical length" value={pct(res.n_identical_length, res.n_called_both)} />
            <Tile label="discordant loci" value={res.n_discordant.toLocaleString()} sub={`${res.n_called_only_a} called only in A · ${res.n_called_only_b} only in B`} />
            {!!res.n_explained_by_models && <Tile label="explained by a model" value={res.n_explained_by_models.toLocaleString()} sub="of the discordant loci: only one run was corrected" />}
            <Tile label="catalog verdicts differ" value={res.n_catalog_verdict_differs} sub={`of ${res.catalog.length} catalog loci`} />
          </div>

          <div className="cls-subtitle">Largest allele-length difference per locus (bp)</div>
          <div className="cmp-hist">
            {res.length_diff_histogram.map(([bin, n]) => (
              <div key={bin} className="cmp-hist-row" title={`${n.toLocaleString()} loci`}>
                <span className="cmp-hist-label">{bin}</span>
                <span className="cmp-hist-bar"><span style={{ width: `${n ? Math.max(0.5, (100 * Math.log10(1 + n)) / Math.log10(1 + histMax)) : 0}%` }} /></span>
                <span className="cmp-hist-n">{n.toLocaleString()}</span>
              </div>
            ))}
            <div className="cls-muted">bar length on a log scale</div>
          </div>

          <div className="cls-subtitle">
            Pathogenic catalog loci
            <label className="cls-muted" style={{ textTransform: 'none', letterSpacing: 0 }}><input type="checkbox" checked={catAll} onChange={e => setCatAll(e.target.checked)} /> show identical loci</label>
          </div>
          {catRows.length === 0 ? <div className="cls-muted">All {res.catalog.length} catalog loci agree (same units and verdict).</div> : (
            <div className="cls-table-wrap">
              <table className="cls-table">
                <thead><tr><th>Gene</th><th>A units</th><th>B units</th><th>Max Δ units</th><th>Verdict A</th><th>Verdict B</th><th></th></tr></thead>
                <tbody>
                  {catRows.map(r => (
                    <tr key={r.catalog_id}>
                      <td><strong>{r.gene}</strong></td>
                      <td className="overview-units"><Units a={r.a} /></td>
                      <td className="overview-units"><Units a={r.b} /></td>
                      <td className="num">{r.max_unit_diff ?? '—'}</td>
                      <td><span className="category-chip" style={{ background: VERDICT_COLOR[r.verdict_a] || '#64748B' }}>{VERDICT_LABEL[r.verdict_a] || r.verdict_a}</span></td>
                      <td><span className="category-chip" style={{ background: VERDICT_COLOR[r.verdict_b] || '#64748B' }}>{VERDICT_LABEL[r.verdict_b] || r.verdict_b}</span></td>
                      <td>{onOpenRegion && r.region && <button className="cls-link" onClick={() => onOpenRegion(r.region!)}>Open →</button>}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}

          <div className="cls-subtitle">
            Most discordant loci ({res.discordant.length}{res.n_discordant > res.discordant.length ? ` of ${res.n_discordant.toLocaleString()}` : ''})
            {res.discordant.length > 0 && <button className="cls-link" onClick={() => exportToCSV(res.discordant.map(d => ({
              id: d.id, motif: d.motif ?? '', len_a: d.len_a.join('/'), len_b: d.len_b.join('/'), max_diff_bp: d.max_diff_bp,
              max_diff_units: d.max_diff_units, ploidy_differs: d.ploidy_differs, ref_len: d.ref_len, reason: reason(d.models),
            })), generateFilename('run_comparison', 'csv'))}><Icon name="download" /> CSV</button>}
          </div>
          {res.discordant.length === 0 ? <div className="cls-muted">No locus differs in allele length.</div> : (
            <div className="cls-table-wrap" style={{ maxHeight: 420, overflowY: 'auto' }}>
              <table className="cls-table">
                <thead><tr><th>Locus</th><th>Motif</th><th>A length (bp)</th><th>B length (bp)</th><th>Max Δ</th><th>Ref</th>{!!res.n_explained_by_models && <th title="Without the change of this model, both runs have the same lengths">Reason</th>}<th></th></tr></thead>
                <tbody>
                  {res.discordant.map(d => (
                    <tr key={d.id}>
                      <td><code>{d.id}</code></td>
                      <td><code title={d.motif}>{(d.motif || '').length > 12 ? `${d.motif!.slice(0, 10)}… (${d.motif!.length})` : d.motif}</code></td>
                      <td className="num">{d.len_a.join(' / ')}</td>
                      <td className="num">{d.len_b.join(' / ')}</td>
                      <td className="num"><strong>{d.max_diff_bp} bp</strong> <span className="cls-muted">({d.max_diff_units} units){d.ploidy_differs ? ' · ploidy' : ''}</span></td>
                      <td className="num">{d.ref_len}</td>
                      {!!res.n_explained_by_models && <td>{reason(d.models)}</td>}
                      <td>{onOpenRegion && <button className="cls-link" onClick={() => onOpenRegion(d.id)}>Open →</button>}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
          <p className="overview-footnote">A: {res.a.files.join(' + ')} ({res.a.samples.join(', ')}) · B: {res.b.files.join(' + ')} ({res.b.samples.join(', ')}). Loci are joined by ID; unphased alleles are paired by the smallest length difference; a male's chrX 1/1 in a reads VCF matches one assembly haplotype.</p>
        </>
      )}
    </div>
  );
};

export default CompareRuns;
