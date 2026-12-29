import React, { useState } from 'react';
import Icon from './Icon';
import axios from 'axios';
import { CATEGORY_COLOR, CATEGORY_LABEL, VERDICT_COLOR, VERDICT_LABEL } from '../lib/interpretation';
import { exportToCSV, generateFilename } from '../utils/exportUtils';
import './CohortLocusStats.css';

import { API_BASE } from '../lib/api';

interface ScanOutlier { sample: string; hap?: number; units: number; category: string; robust_z: number | null; percentile?: number | null; superpopulation?: string | null; reasons: string[]; }
interface ScanRow {
  catalog_id: string; gene: string; disease?: string; inheritance?: string; region?: string;
  n_samples: number; n_alleles_called: number; pathogenic_min?: number | null;
  summary: { median: number | null; p95: number | null; max: number | null };
  verdicts: { [v: string]: number };
  outliers: ScanOutlier[];
}

interface Props {
  folderPath: string;
  mode: string;
  onOpenRegion?: (region: string) => void;
}

const AT_RISK = ['pathogenic_range', 'pathogenic_range_single_allele', 'premutation', 'intermediate', 'carrier'];

/** Every catalog locus across the cohort (GET /api/population/outlier-scan), loci with outliers first. */
const CohortOutlierScan: React.FC<Props> = ({ folderPath, mode, onOpenRegion }) => {
  const [rows, setRows] = useState<ScanRow[] | null>(null);
  const [meta, setMeta] = useState<{ n_files: number; manifest: string | null } | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [onlyFlagged, setOnlyFlagged] = useState(true);
  const [scannedFor, setScannedFor] = useState('');

  const run = () => {
    setLoading(true); setError(null);
    axios.get(`${API_BASE}/api/population/outlier-scan`, { params: { folder_path: folderPath, mode } })
      .then(r => { setRows(r.data.rows); setMeta({ n_files: r.data.n_files, manifest: r.data.manifest }); setScannedFor(folderPath); })
      .catch(e => setError(e?.response?.data?.detail || e?.message || 'scan failed'))
      .finally(() => setLoading(false));
  };

  const stale = rows && scannedFor !== folderPath;
  const shown = (rows || []).filter(r => !onlyFlagged || r.outliers.length > 0);

  const exportRows = () => exportToCSV((rows || []).flatMap(r => r.outliers.map(o => ({
    gene: r.gene, catalog_id: r.catalog_id, region: r.region ?? '', sample: o.sample, haplotype: o.hap ?? '',
    units: o.units, category: o.category, robust_z: o.robust_z ?? '', gnomad_percentile: o.percentile ?? '',
    superpopulation: o.superpopulation ?? '', reasons: o.reasons.join('|'),
  }))), generateFilename('cohort_outliers', 'csv'));

  return (
    <section className="card cls">
      <div className="lcv-card-head">
        <h3 className="card-title">Unusual alleles at every catalog locus</h3>
        <span className="lcv-controls">
          {rows && <label className="cls-muted"><input type="checkbox" checked={onlyFlagged} onChange={e => setOnlyFlagged(e.target.checked)} /> loci with outliers only</label>}
          {rows && <button className="lcv-link" onClick={exportRows}><Icon name="download" /> CSV</button>}
          <button className="cohort-run" onClick={run} disabled={loading}>{loading ? 'Scanning…' : rows && !stale ? 'Re-scan' : 'Scan cohort'}</button>
        </span>
      </div>
      {!rows && !loading && !error && (
        <div className="cls-muted">Interprets every pathogenic catalog locus in every VCF of the folder and lists alleles outside the normal range,
          rare in gnomAD, or far above the cohort median.</div>
      )}
      {error && <div className="cls-muted">Scan failed: {error}</div>}
      {rows && (
        <>
          <div className="cls-muted" style={{ margin: '0.3rem 0 0.5rem' }}>
            {rows.length} loci · {meta?.n_files} VCFs · {rows.filter(r => r.outliers.length).length} loci with outliers
            {stale ? ' · folder changed, re-scan' : ''}
          </div>
          <div className="cls-table-wrap" style={{ maxHeight: 'calc(100vh - 290px)', minHeight: 240, overflowY: 'auto' }}>
            <table className="cls-table">
              <thead>
                <tr><th>Gene</th><th>Inh.</th><th title="Samples with a call">n</th><th>Median</th><th>Max</th><th>Genotypes to review</th><th>Outlier alleles</th><th></th></tr>
              </thead>
              <tbody>
                {shown.map(r => (
                  <tr key={r.catalog_id}>
                    <td title={r.disease}><strong>{r.gene}</strong></td>
                    <td>{r.inheritance}</td>
                    <td className="num">{r.n_samples}</td>
                    <td className="num">{r.summary.median ?? '—'}</td>
                    <td className="num">{r.summary.max ?? '—'}{r.pathogenic_min != null ? <span className="cls-muted"> / ≥{r.pathogenic_min}</span> : null}</td>
                    <td style={{ whiteSpace: 'normal' }}>
                      {AT_RISK.filter(v => r.verdicts[v]).map(v => (
                        <span key={v} className="category-chip" style={{ background: VERDICT_COLOR[v], marginRight: 4 }}>{VERDICT_LABEL[v]}: {r.verdicts[v]}</span>
                      ))}
                    </td>
                    <td style={{ whiteSpace: 'normal', minWidth: 240, maxWidth: 360 }}>
                      {r.outliers.slice(0, 4).map((o, i) => (
                        <span key={i} className="cls-outlier-chip" style={{ borderColor: CATEGORY_COLOR[o.category] || '#94A3B8' }}
                          title={`${o.sample}${o.hap ? ` h${o.hap}` : ''}: ${o.units} units, ${CATEGORY_LABEL[o.category] || o.category}; ${o.reasons.join(', ')}${o.robust_z != null ? `; z ${o.robust_z}` : ''}${o.percentile != null ? `; gnomAD p${o.percentile}` : ''}`}>
                          {o.sample} {o.units}
                        </span>
                      ))}
                      {r.outliers.length > 4 && <span className="cls-muted">+{r.outliers.length - 4}</span>}
                    </td>
                    <td>{onOpenRegion && r.region && <button className="lcv-link" onClick={() => onOpenRegion(r.region!)}>Open →</button>}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <div className="cls-foot">Outlier: an allele outside the normal range, in the longest 1% of gnomAD (within short-read range), or ≥3.5 robust SD above the cohort median.</div>
        </>
      )}
    </section>
  );
};

export default CohortOutlierScan;
