import React, { useState } from 'react';
import axios from 'axios';
import Icon from './Icon';
import { CATEGORY_COLOR, CATEGORY_LABEL } from '../lib/interpretation';
import './CohortLocusStats.css';

import { API_BASE } from '../lib/api';

interface BriefAllele { units: number; category: string; structure?: string; percentile?: number | null; }
interface Transmission {
  from: 'father' | 'mother'; child: BriefAllele; parent: BriefAllele | null; change: number | null;
  kind: 'stable' | 'expansion' | 'contraction' | 'parent_not_called'; category_change: boolean; origin_ambiguous?: boolean;
  alternative?: { from: 'father' | 'mother'; parent: BriefAllele; change: number };
}
interface TrioLocus {
  catalog_id: string; gene: string; disease?: string; inheritance?: string; region?: string; pathogenic_min?: number | null;
  hemizygous_child: boolean; child: BriefAllele[]; father: BriefAllele[]; mother: BriefAllele[];
  status: string; transmissions: Transmission[]; origin_ambiguous?: boolean; reason?: string;
}
interface Family {
  family?: string; child: string; father: string; mother: string; child_sex?: string | null;
  n_loci: number; counts: { [s: string]: number }; loci: TrioLocus[]; parents_found: { father: boolean; mother: boolean };
}

const STATUS_LABEL: { [s: string]: string } = {
  expansion_to_more_severe_category: 'Expanded into a more severe category',
  length_change: 'Size change on transmission',
  incomplete: 'Incomplete (a member not called)',
  stable: 'Stable',
};
const STATUS_COLOR: { [s: string]: string } = {
  expansion_to_more_severe_category: CATEGORY_COLOR.pathogenic, length_change: CATEGORY_COLOR.intermediate,
  incomplete: '#64748B', stable: CATEGORY_COLOR.normal,
};

const Alleles: React.FC<{ a: BriefAllele[] }> = ({ a }) => !a.length ? <span className="cls-muted">no call</span> : (
  <>{a.map((x, i) => (
    <span key={i} className="cls-outlier-chip" style={{ borderColor: CATEGORY_COLOR[x.category] || '#94A3B8' }}
      title={`${CATEGORY_LABEL[x.category] || x.category}${x.structure ? `\n${x.structure}` : ''}`}>{x.units}</span>
  ))}</>
);

interface Props { folderPath: string; mode: string; onOpenRegion?: (region: string) => void; }

/** Parent -> child transmission per catalog locus for the trios in the cohort manifest. */
const TrioView: React.FC<Props> = ({ folderPath, mode, onOpenRegion }) => {
  const [families, setFamilies] = useState<Family[] | null>(null);
  const [idx, setIdx] = useState(0);
  const [showStable, setShowStable] = useState(false);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [tol, setTol] = useState(1);

  const load = () => {
    setLoading(true); setError(null);
    axios.get(`${API_BASE}/api/population/trios`, { params: { folder_path: folderPath, mode } })
      .then(r => { setFamilies(r.data.families); setTol(r.data.tolerance_units); setIdx(0); })
      .catch(e => setError(e?.response?.data?.detail || e?.message || 'failed'))
      .finally(() => setLoading(false));
  };

  const fam = families?.[idx];
  const loci = (fam?.loci || []).filter(l => showStable || l.status !== 'stable');

  return (
    <section className="card cls">
      <div className="lcv-card-head">
        <h3 className="card-title">Parent to child transmission</h3>
        <span className="lcv-controls">
          {families && families.length > 0 && (
            <select className="overview-pop" value={idx} onChange={e => setIdx(+e.target.value)}>
              {families.map((f, i) => <option key={f.child} value={i}>{f.family ? `${f.family}: ` : ''}{f.child} ({f.father} × {f.mother})</option>)}
            </select>
          )}
          {families && <label className="cls-muted"><input type="checkbox" checked={showStable} onChange={e => setShowStable(e.target.checked)} /> show stable loci</label>}
          <button className="cohort-run" onClick={load} disabled={loading}>{loading ? 'Loading…' : families ? 'Reload' : 'Analyse trios'}</button>
        </span>
      </div>
      {!families && !loading && !error && (
        <div className="cls-muted">Needs a cohort.tsv with <code>father</code> and <code>mother</code> columns. For every catalog locus the child's alleles are traced to the parents, with size changes on transmission.</div>
      )}
      {error && <div className="cls-muted">Trio analysis failed: {error}</div>}
      {families && families.length === 0 && <div className="cls-muted">No trios in the manifest (samples with both father and mother listed and present in the folder).</div>}
      {fam && (
        <>
          <div className="cls-verdicts">
            <span className="cls-muted">{fam.child}{fam.child_sex ? ` (${fam.child_sex})` : ''} · {fam.n_loci} loci:</span>
            {Object.entries(fam.counts).map(([s, n]) => (
              <span key={s} className="category-chip" style={{ background: STATUS_COLOR[s] || '#64748B' }}>{STATUS_LABEL[s] || s}: {n}</span>
            ))}
            {(!fam.parents_found.father || !fam.parents_found.mother) && <span className="cls-muted"><Icon name="warning" /> a parent's VCF is missing from the folder</span>}
          </div>
          <div className="cls-table-wrap" style={{ maxHeight: 'calc(100vh - 290px)', minHeight: 240, overflowY: 'auto' }}>
            <table className="cls-table">
              <thead>
                <tr><th>Gene</th><th>Inh.</th><th>Father</th><th>Mother</th><th>Child</th><th>Transmission</th><th>Status</th><th></th></tr>
              </thead>
              <tbody>
                {loci.map(l => (
                  <tr key={l.catalog_id}>
                    <td title={l.disease}><strong>{l.gene}</strong>{l.hemizygous_child ? <span className="cls-muted"> X</span> : null}</td>
                    <td>{l.inheritance}</td>
                    <td><Alleles a={l.father} /></td>
                    <td><Alleles a={l.mother} /></td>
                    <td><Alleles a={l.child} /></td>
                    <td style={{ whiteSpace: 'normal', minWidth: 220 }}>
                      {l.transmissions.length === 0 ? <span className="cls-muted">{l.reason || '—'}</span> : l.transmissions.map((t, i) => (
                        <div key={i}>
                          <span className="cls-muted">{t.from}</span>{' '}
                          {t.parent ? t.parent.units : '?'} → <strong>{t.child.units}</strong>
                          {t.change != null && t.kind !== 'stable' && <strong style={{ color: t.change > 0 ? CATEGORY_COLOR.pathogenic : '#60A5FA' }}> ({t.change > 0 ? '+' : ''}{t.change})</strong>}
                          {t.origin_ambiguous && t.alternative && (
                            <span title="Both parents carry the child's other allele: the parent of origin cannot be told from sizes">
                              {' '}<em className="cls-muted">or</em> <span className="cls-muted">{t.alternative.from}</span> {t.alternative.parent.units} → <strong>{t.child.units}</strong>
                              <strong style={{ color: t.alternative.change > 0 ? CATEGORY_COLOR.pathogenic : '#60A5FA' }}> ({t.alternative.change > 0 ? '+' : ''}{t.alternative.change})</strong>
                              <span className="cls-muted"> · origin unresolved</span>
                            </span>
                          )}
                          {t.category_change && t.parent && <span className="cls-muted"> {CATEGORY_LABEL[t.parent.category]} → {CATEGORY_LABEL[t.child.category]}</span>}
                          {t.kind === 'parent_not_called' && <span className="cls-muted"> parent not called</span>}
                        </div>
                      ))}
                    </td>
                    <td><span className="category-chip" style={{ background: STATUS_COLOR[l.status] || '#64748B' }}>{STATUS_LABEL[l.status] || l.status}</span></td>
                    <td>{onOpenRegion && l.region && <button className="lcv-link" onClick={() => onOpenRegion(l.region!)}>Open →</button>}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <div className="cls-foot">
            Child alleles are assigned to the parents with the smallest total size difference; a son's chrX allele comes from his mother.
            Changes of ≤{tol} unit count as stable (calling noise). "origin unresolved": both parents carry the child's other allele, so the parent of origin cannot be told from sizes alone; both candidate changes are shown.
          </div>
        </>
      )}
    </section>
  );
};

export default TrioView;
