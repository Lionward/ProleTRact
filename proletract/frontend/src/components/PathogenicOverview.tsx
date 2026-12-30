import React, { useEffect, useMemo, useState } from 'react';
import Icon from './Icon';
import axios from 'axios';
import ThresholdGauge from './ThresholdGauge';
import ThresholdMap from './ThresholdMap';
import MethylationOverview from './MethylationOverview';
import { LocusMethylation, MethBaseline } from '../lib/methylation';
import {
  Ranges, SubBand, CATEGORY_COLOR, CATEGORY_LABEL, VERDICT_COLOR, VERDICT_LABEL,
  BackgroundPlacement, RARITY_COLOR, RARITY_LABEL, GNOMAD_POPULATIONS, fmtPercentile,
} from '../lib/interpretation';
import { exportToCSV, generateFilename } from '../utils/exportUtils';
import './PathogenicOverview.css';

import { API_BASE } from '../lib/api';

interface OverviewAllele {
  units: number | null;
  category: string;
  disease_motif?: string;
  longest_pure?: number;
  n_interruptions?: number;
  distance_to_threshold?: number | null;
  note?: string;
  background?: BackgroundPlacement | null;
}

interface OverviewRow {
  catalog_id: string;
  gene: string;
  disease?: string;
  inheritance?: string;
  chrom: string;
  catalog_region: string;
  region: string | null;
  verdict: string;
  alleles: OverviewAllele[];
  pathogenic_motifs?: string[];
  pathogenic_min?: number | null;
  max_distance_to_threshold?: number | null;
  max_percentile?: number | null;
  background_outlier?: boolean;
  ranges?: Ranges;
  sub_bands?: SubBand[];
  warnings?: string[];
  summary?: string;
  hemizygous?: boolean;
  methylation?: LocusMethylation | null;
}

interface OverviewResponse {
  rows: OverviewRow[];
  counts: { [verdict: string]: number };
  catalog: { source?: string; source_version?: string; source_url?: string; source_license?: string };
  methylation_baseline?: MethBaseline | null;
  has_methylation?: boolean;
}

interface PathogenicOverviewProps {
  vcfPath: string;
  active: boolean;                      // fetch only once the tab is opened
  onOpenRegion?: (region: string) => void;
}

const VERDICT_ORDER = ['pathogenic_range', 'pathogenic_range_single_allele', 'carrier', 'premutation',
  'intermediate', 'indeterminate', 'normal', 'not_classified', 'unknown', 'no_call', 'not_genotyped'];

const PopulationCell: React.FC<{ alleles: OverviewAllele[] }> = ({ alleles }) => {
  const placed = alleles.map(a => a.background).filter((b): b is BackgroundPlacement => !!b);
  if (!placed.length) return <span className="overview-muted">—</span>;
  const top = placed.reduce((a, b) => (b.percentile > a.percentile ? b : a));
  const tip = placed.map((b, i) => `A${i + 1}: ${fmtPercentile(b.percentile)} (${b.units} ${b.motif}${b.boundary_offset ? `, offset ${b.boundary_offset}` : ''})`
    + (b.beyond_short_read ? ' beyond short-read range' : ` ${RARITY_LABEL[b.rarity]}`)).join('\n');
  return (
    <span title={tip}>
      {fmtPercentile(top.percentile)}
      {top.beyond_short_read ? <span className="overview-muted"> long</span>
        : top.rarity !== 'common' && <> <span className="rarity-chip" style={{ background: RARITY_COLOR[top.rarity] }}>{top.rarity.replace('_', ' ')}</span></>}
    </span>
  );
};

/**
 * One row per catalog locus for the loaded sample: the "what is in this
 * genome?" view (GET /api/vcf/pathogenic-overview).
 */
const PathogenicOverview: React.FC<PathogenicOverviewProps> = ({ vcfPath, active, onOpenRegion }) => {
  const [data, setData] = useState<OverviewResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [query, setQuery] = useState('');
  const [verdictFilter, setVerdictFilter] = useState<string | null>(null);
  const [showNotGenotyped, setShowNotGenotyped] = useState(false);
  const [loadedFor, setLoadedFor] = useState<string | null>(null);
  const [population, setPopulation] = useState('all');
  const [rareOnly, setRareOnly] = useState(false);
  const loadKey = `${vcfPath}|${population}`;

  useEffect(() => {
    if (!active || !vcfPath || loadedFor === loadKey) return;
    const controller = new AbortController();
    setLoading(true);
    setError(null);
    axios.get(`${API_BASE}/api/vcf/pathogenic-overview`, { params: { vcf_path: vcfPath, population }, signal: controller.signal })
      .then(r => {
        if (controller.signal.aborted) return;
        setData(r.data);
        setLoadedFor(loadKey);
      })
      .catch(err => {
        if (axios.isCancel(err) || controller.signal.aborted) return;
        setError(err.response?.data?.detail || 'Failed to load the pathogenic overview');
      })
      .finally(() => { if (!controller.signal.aborted) setLoading(false); });
    return () => controller.abort();
  }, [active, vcfPath, loadedFor, loadKey, population]);

  // New file: forget the old table
  useEffect(() => { setData(null); setLoadedFor(null); setVerdictFilter(null); }, [vcfPath]);

  const rows = useMemo(() => {
    if (!data) return [];
    const q = query.trim().toLowerCase();
    return data.rows.filter(r =>
      (showNotGenotyped || r.verdict !== 'not_genotyped' || verdictFilter === 'not_genotyped') &&
      (!verdictFilter || r.verdict === verdictFilter) &&
      (!rareOnly || !!r.background_outlier) &&
      (!q || r.gene?.toLowerCase().includes(q) || r.disease?.toLowerCase().includes(q) || r.catalog_id?.toLowerCase().includes(q)));
  }, [data, query, verdictFilter, showNotGenotyped, rareOnly]);

  const exportRows = () => {
    if (!data) return;
    exportToCSV(data.rows.map(r => ({
      gene: r.gene, disease: r.disease, inheritance: r.inheritance, catalog_id: r.catalog_id,
      region: r.region ?? '', verdict: r.verdict,
      allele_units: r.alleles.map(a => a.units ?? '.').join('/'),
      allele_categories: r.alleles.map(a => a.category).join('/'),
      disease_motif: r.alleles.find(a => a.disease_motif)?.disease_motif ?? (r.pathogenic_motifs || []).join('|'),
      pathogenic_min: r.pathogenic_min ?? '',
      max_distance_to_threshold: r.max_distance_to_threshold ?? '',
      population: population,
      allele_percentiles: r.alleles.map(a => a.background?.percentile ?? '.').join('/'),
      allele_rarity: r.alleles.map(a => a.background ? (a.background.beyond_short_read ? 'beyond_short_read' : a.background.rarity) : '.').join('/'),
      warnings: (r.warnings || []).join('; '),
    })), generateFilename('pathogenic_overview', 'csv'));
  };

  if (!active && !data) return null;
  if (loading) return <div className="loading-message">Interpreting catalog loci…</div>;
  if (error) return <div className="error-message">Error: {error}</div>;
  if (!data) return null;

  const counts = data.counts || {};
  const flagged = (counts.pathogenic_range || 0) + (counts.pathogenic_range_single_allele || 0);

  return (
    <div className="pathogenic-overview">
      <div className="overview-header">
        <div>
          <h2>Pathogenic repeat overview</h2>
          <p className="overview-sub">
            {data.rows.length} catalog loci · {flagged > 0
              ? <strong style={{ color: VERDICT_COLOR.pathogenic_range }}>{flagged} in the pathogenic range</strong>
              : data.rows.some(r => r.verdict === 'not_classified') ? 'not classified: this file has the lengths of the alleles, not their sequences' : 'none in the pathogenic range'}
            {' '}· ranges from {data.catalog?.source || 'catalog'}{data.catalog?.source_version ? ` ${data.catalog.source_version}` : ''}
          </p>
        </div>
        <div className="overview-actions">
          <a className="overview-export" target="_blank" rel="noopener noreferrer"
            href={`${API_BASE}/api/vcf/report?vcf_path=${encodeURIComponent(vcfPath)}&population=${population}`}
            title="One-page report of this sample (opens in a new tab; print it to PDF)"><Icon name="file" /> Report</a>
          <a className="overview-export" href={`${API_BASE}/api/vcf/report?vcf_path=${encodeURIComponent(vcfPath)}&population=${population}&format=tsv`}
            title="One row per locus and allele, for LIMS import"><Icon name="download" /> TSV</a>
          <button className="overview-export" onClick={exportRows}><Icon name="download" /> CSV</button>
        </div>
      </div>

      <ThresholdMap rows={data.rows} onOpenRegion={onOpenRegion} />
      {data.has_methylation && (
        <MethylationOverview rows={data.rows} baseline={data.methylation_baseline} onOpenRegion={onOpenRegion} />
      )}

      <div className="overview-chips">
        <button className={`overview-chip ${verdictFilter === null ? 'active' : ''}`} onClick={() => setVerdictFilter(null)}>All</button>
        {VERDICT_ORDER.filter(v => counts[v]).map(v => (
          <button key={v} className={`overview-chip ${verdictFilter === v ? 'active' : ''}`}
            style={{ borderColor: VERDICT_COLOR[v], ...(verdictFilter === v ? { background: VERDICT_COLOR[v] } : {}) }}
            onClick={() => setVerdictFilter(verdictFilter === v ? null : v)}>
            {VERDICT_LABEL[v] || v} <span className="overview-chip-count">{counts[v]}</span>
          </button>
        ))}
        <input className="overview-search" placeholder="Filter gene / disease" value={query} onChange={e => setQuery(e.target.value)} />
        <label className="overview-toggle" title="Alleles in the longest 1% of the reference population (sizes within short-read range only)">
          <input type="checkbox" checked={rareOnly} onChange={e => setRareOnly(e.target.checked)} /> rare in population
          {' '}({data.rows.filter(r => r.background_outlier).length})
        </label>
        <select className="overview-pop" value={population} onChange={e => setPopulation(e.target.value)} title="gnomAD genetic ancestry group used for the percentiles">
          {GNOMAD_POPULATIONS.map(([k, label]) => <option key={k} value={k}>{k === 'all' ? 'gnomAD: all' : label}</option>)}
        </select>
        <label className="overview-toggle">
          <input type="checkbox" checked={showNotGenotyped} onChange={e => setShowNotGenotyped(e.target.checked)} /> show loci not in the VCF
        </label>
      </div>

      <div className="overview-table-wrap">
      <table className="overview-table">
        <thead>
          <tr>
            <th>Gene</th>
            <th>Disease</th>
            <th>Inh.</th>
            <th title="Disease-motif units per allele, counted from the sequence">Units</th>
            <th>Ranges</th>
            <th title="Units relative to the pathogenic minimum (max over alleles)">vs. threshold</th>
            <th title="Highest allele percentile among gnomAD genomes (selected ancestry group)">Population</th>
            <th>Verdict</th>
            <th></th>
          </tr>
        </thead>
        <tbody>
          {rows.map(r => {
            const motif = r.alleles.find(a => a.disease_motif)?.disease_motif || r.pathogenic_motifs?.[0];
            const contraction = !!r.ranges && r.ranges.pathogenic_max != null && r.ranges.benign_min != null && r.ranges.pathogenic_max < r.ranges.benign_min;
            return (
              <tr key={r.catalog_id} className={`verdict-${r.verdict}`} title={r.summary}>
                <td className="overview-gene">{r.gene}</td>
                <td className="overview-disease" title={r.disease}>{r.disease}</td>
                <td>{r.inheritance}</td>
                <td className="overview-units">
                  {r.alleles.length === 0 ? '—' : r.alleles.map((a, i) => (
                    <span key={i} className="overview-unit" style={{ color: CATEGORY_COLOR[a.category] }}
                      title={`${CATEGORY_LABEL[a.category] || a.category}${a.longest_pure != null ? `, longest pure run ${a.longest_pure}` : ''}${a.n_interruptions ? `, ${a.n_interruptions} interruption${a.n_interruptions === 1 ? '' : 's'}` : ''}${a.note ? ` — ${a.note}` : ''}`}>
                      {a.units ?? '·'}
                    </span>
                  ))}
                  {motif && r.alleles.length > 0 && <span className="overview-motif" title={motif}>{motif.length > 8 ? `${motif.slice(0, 6)}… (${motif.length} bp)` : motif}</span>}
                </td>
                <td className="overview-gauge">
                  {r.ranges && (r.ranges.pathogenic_min != null || r.ranges.pathogenic_max != null) ? (
                    <ThresholdGauge compact ranges={r.ranges} subBands={r.sub_bands} contraction={contraction} motif={motif}
                      markers={r.alleles.map((a, i) => ({ label: `A${i + 1}`, units: a.units, category: a.category }))} />
                  ) : <span className="overview-muted">no published range</span>}
                </td>
                <td className="num">{r.max_distance_to_threshold == null ? '—' : r.max_distance_to_threshold > 0 ? `+${r.max_distance_to_threshold}` : r.max_distance_to_threshold}</td>
                <td className="num"><PopulationCell alleles={r.alleles} /></td>
                <td>
                  <span className="category-chip" style={{ background: VERDICT_COLOR[r.verdict] || '#64748B' }}>{VERDICT_LABEL[r.verdict] || r.verdict}</span>
                  {r.warnings && r.warnings.length > 0 && <span className="overview-warn" title={r.warnings.join('\n')}> ⚠</span>}
                </td>
                <td>
                  {r.region && onOpenRegion && (
                    <button className="overview-open" onClick={() => onOpenRegion(r.region as string)} title={`Open ${r.region}`}>Open →</button>
                  )}
                </td>
              </tr>
            );
          })}
        </tbody>
      </table>
      </div>
      {rows.length === 0 && <div className="no-data-message">No loci match the filter.</div>}
      <p className="overview-footnote">
        Units count the disease motif in the allele sequence (any phase; N = any base), so interrupted or benign-motif alleles are not over-called.
        Population percentiles: gnomAD STR (18,511 genomes, short reads; this tool includes data from gnomAD), measured in the motif and interval gnomAD typed.
        Verdicts take inheritance into account (recessive: both alleles; X-linked recessive: hemizygous males). Research use only.
      </p>
    </div>
  );
};

export default PathogenicOverview;
