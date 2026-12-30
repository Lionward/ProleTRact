import React, { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import { ModelChanges, changedRuns } from '../lib/modelChanges';
import { API_BASE } from '../lib/api';
import './SampleQC.css';

/* ------------------------------------------------------------------ types */
interface Bin { from: number | null; to: number | null; n: number }
interface DeltaBin { side: 'con' | 'same' | 'exp'; lo: number; hi: number | null; n: number }
interface Change {
  region: string; chrom: string; start: number; end: number; delta_bp: number; ref_bp: number; allele_bp: number;
  motif: string | null; unit_len: number | null; cn: number | null; cn_ref: number | null; fold: number | null;
  gene?: string | null; catalog?: boolean;
}
export interface SampleQCData {
  run: {
    sample: string | null; tt_version: string | null; caller?: string | null; command: string | null; sex_given: string | null;
    read_type: string | null; catalog: string | null; reference: string | null; methylation: boolean;
    depth_field: boolean; mode: 'reads' | 'assembly'; subcommand?: string | null;
  };
  loci: number; called: number; no_call: number; partial_call: number; lowqual: number;
  zygosity: { hom_ref: number; het: number; hom_alt: number; no_call: number };
  tr_type: Record<string, number>;
  motif_len: Array<{ len: number; n: number }>;
  chromosomes: Array<{ chrom: string; loci: number; no_call: number }>;
  depth: null | {
    median: number; q1: number; q3: number; n_alleles: number; low_support_threshold: number;
    low_support_loci: number; histogram: Bin[];
  };
  length_change: { histogram: DeltaBin[]; n_alleles: number; changed: number; expansions: Change[]; contractions: Change[] };
  sex_check: {
    given: string | null; inferred: string | null; status: string; x_nonpar_called: number; x_nonpar_het: number;
    x_het_share: number | null; y_nonpar_called: number; y_nonpar_total: number; basis: string | null;
    votes: Record<string, string>; x_depth_ratio: number | null; x_depth_loci: number;
  };
  methylation: null | {
    alleles: number; reliable: number; baseline: { median: number; q1: number; q3: number; n: number } | null;
    histogram: Bin[]; min_cpg_calls: number; min_reads: number;
  };
  // TandemTwister >= v0.5.0 homopolymer model (-hpm)
  homopolymer?: null | {
    loci: number; called: number; het: number; het_share: number | null; with_hpm: number; model_in_header: boolean;
    hpm_median: number | null; hpm_histogram: Bin[]; delta_histogram: Array<{ delta: number; n: number }>;
  };
  // TandemTwister >= v0.7.0: models that can change an allele; the VCF says where since v0.8.1
  models?: null | {
    stutter: boolean; homopolymer: boolean; recorded: boolean; stutter_loci: number; run_loci: number;
    top: Array<ModelChanges & { region: string; motif: string | null }>;
  };
  // TandemTwister >= v0.4.1 NOT_SPANNING
  not_spanning?: null | {
    loci: number; reads: number;
    top: Array<{ region: string; chrom: string; start: number; end: number; not_spanning: number; motif: string | null; gene?: string | null }>;
  };
}

type Status = 'good' | 'warning' | 'critical' | 'neutral';
const STATUS_ICON: Record<Status, string> = { good: '✓', warning: '!', critical: '✕', neutral: '–' };
const STATUS_WORD: Record<Status, string> = { good: 'OK', warning: 'Check', critical: 'Problem', neutral: 'n/a' };

const fmt = (n: number) => n.toLocaleString('en-US');
const pct = (a: number, b: number, d = 1) => (b ? `${((100 * a) / b).toFixed(d)}%` : '–');

/* ------------------------------------------------------------- component */
interface Props {
  vcfPath: string;
  onOpenRegion?: (region: string) => void;
}

const SampleQC: React.FC<Props> = ({ vcfPath, onOpenRegion }) => {
  const [data, setData] = useState<SampleQCData | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [loading, setLoading] = useState(false);

  useEffect(() => {
    if (!vcfPath) { setData(null); return; }
    let cancelled = false;
    setLoading(true); setError(null);
    axios.get(`${API_BASE}/api/vcf/qc`, { params: { vcf_path: vcfPath } })
      .then(r => { if (!cancelled) setData(r.data); })
      .catch(e => { if (!cancelled) { setError(e.response?.data?.detail || e.message); setData(null); } })
      .finally(() => { if (!cancelled) setLoading(false); });
    return () => { cancelled = true; };
  }, [vcfPath]);

  if (loading && !data) return <div className="qc-empty">Computing sample QC…</div>;
  if (error) return <div className="qc-empty qc-error">Sample QC failed: {error}</div>;
  if (!data) return null;
  return <QCView d={data} onOpenRegion={onOpenRegion} />;
};

/* ------------------------------------------------------------------ view */
const QCView: React.FC<{ d: SampleQCData; onOpenRegion?: (r: string) => void }> = ({ d, onOpenRegion }) => {
  const [showCmd, setShowCmd] = useState(false);
  const callRate = d.loci ? d.called / d.loci : 0;
  const trgt = !!d.run.caller?.startsWith('TRGT');
  const caller = d.run.caller?.split(' ')[0] || 'TandemTwister';
  const other = !trgt && caller !== 'TandemTwister';
  const sexOption = trgt ? '--karyotype' : other ? 'sex' : '-s';

  const checks = useMemo(() => {
    const out: Array<{ key: string; title: string; status: Status; value: string; detail: string }> = [];
    out.push({
      key: 'call', title: 'Call rate',
      status: callRate >= 0.95 ? 'good' : callRate >= 0.85 ? 'warning' : 'critical',
      value: pct(d.called, d.loci),
      detail: `${fmt(d.called)} of ${fmt(d.loci)} loci genotyped · ${fmt(d.lowqual)} LOWQUAL (${pct(d.lowqual, d.loci)})`,
    });
    if (d.depth) {
      const share = d.called ? d.depth.low_support_loci / d.called : 0;
      out.push({
        key: 'depth', title: 'Read support',
        status: d.depth.median < d.depth.low_support_threshold ? 'critical' : share <= 0.05 ? 'good' : share <= 0.15 ? 'warning' : 'critical',
        value: `${d.depth.median} reads`,
        detail: `median per allele (IQR ${d.depth.q1}–${d.depth.q3}) · ${fmt(d.depth.low_support_loci)} loci with an allele under ${d.depth.low_support_threshold} reads`,
      });
    } else {
      out.push({ key: 'depth', title: 'Read support', status: 'neutral', value: 'no DP',
        detail: d.run.mode === 'assembly' ? 'assembly VCFs carry no read depth' : other ? `${caller} writes no reads per allele` : 'the VCF has no DP field' });
    }
    const sc = d.sex_check;
    const sexStatus: Status = sc.status === 'match' ? 'good' : sc.status === 'mismatch' ? 'critical'
      : sc.status === 'unclear' ? 'warning' : 'neutral';
    const sexValue = sc.status === 'match' ? `${sc.inferred}` : sc.status === 'mismatch' ? `${sc.inferred}?`
      : sc.status === 'unclear' ? 'unclear' : sc.status === 'no_sex_given' ? `${sc.inferred}` : 'not testable';
    const sexDetail = sc.status === 'match' ? `data agree with ${sexOption} ${sc.given}`
      : sc.status === 'mismatch' ? `run used ${sexOption} ${sc.given}; chrX/chrY calls on hemizygous loci may be wrong`
      : sc.status === 'no_sex_given' && other ? `inferred from chrX/chrY; ${caller} files do not name the sex`
      : sc.status === 'no_sex_given' ? `no ${sexOption} in the command; males are shown as diploid on chrX`
      : sc.status === 'unclear' ? 'evidence is weak or disagrees; see the sex check below'
      : `too few chrX/chrY loci in the catalog (${sc.x_nonpar_called} chrX, ${sc.y_nonpar_total} chrY)`;
    out.push({ key: 'sex', title: 'Sex check', status: sexStatus, value: sexValue, detail: sexDetail });
    if (d.methylation) {
      const m = d.methylation;
      out.push({
        key: 'meth', title: 'CpG methylation', status: m.reliable > 0 ? 'good' : 'warning',
        value: pct(m.reliable, m.alleles, 0),
        detail: `${fmt(m.reliable)} of ${fmt(m.alleles)} alleles with ≥${m.min_cpg_calls} CpG calls${m.baseline ? ` · sample baseline ${m.baseline.median.toFixed(2)}` : ''}`,
      });
    } else {
      out.push({ key: 'meth', title: 'CpG methylation', status: 'neutral', value: 'not run',
        detail: caller === 'ATaRVa' ? 'the reads given to ATaRVa had no methylation tags (MM, ML)' : other ? `ProleTRact reads no methylation from ${caller} files` : trgt ? 'the reads given to TRGT had no methylation tags (MM, ML)' : 'TandemTwister ≥ v0.4.0 with -meth true adds MF/MC/MR' });
    }
    if (d.homopolymer && d.homopolymer.called > 0) {
      const h = d.homopolymer;
      const share = h.het_share ?? 0;
      out.push({
        key: 'hp', title: 'Homopolymers', status: share > 0.6 ? 'warning' : 'good',
        value: `${pct(h.het, h.called, 0)} het`,
        detail: `${fmt(h.called)} homopolymer calls${h.with_hpm ? ` · ${fmt(h.with_hpm)} with HPM (median ${h.hpm_median})` : ''}${share > 0.6 ? ' · many heterozygous calls: without phasing the homopolymer model calls too many' : ''}`,
      });
    }
    return out;
  }, [d, callRate, trgt, sexOption]);

  const problems = checks.filter(c => c.status === 'critical' || c.status === 'warning');

  return (
    <div className="qc">
      <header className="qc-head">
        <div>
          <h2>Sample QC</h2>
          <div className="qc-run">
            <strong>{d.run.sample || 'sample'}</strong>
            {d.run.caller && <span>{d.run.caller}{d.run.subcommand ? ` ${d.run.subcommand}` : ''}</span>}
            {d.run.read_type && <span>{d.run.read_type} reads</span>}
            {d.run.mode === 'assembly' && <span>assembly</span>}
            <span>sex: {d.run.sex_given ? `${d.run.sex_given} (${sexOption})` : 'not given'}</span>
            <span>{fmt(d.loci)} catalog loci</span>
            {d.run.catalog && <span title={d.run.catalog}>catalog {basename(d.run.catalog)}</span>}
            {d.run.command && (
              <button type="button" className="qc-linkbtn" onClick={() => setShowCmd(s => !s)}>
                {showCmd ? 'hide command' : 'command'}
              </button>
            )}
          </div>
          {showCmd && d.run.command && <pre className="qc-cmd">{d.run.command}</pre>}
        </div>
        <div className={`qc-overall ${problems.length ? (problems.some(p => p.status === 'critical') ? 'critical' : 'warning') : 'good'}`}>
          {problems.length === 0 ? '✓ No QC concerns' : `${problems.length} item${problems.length > 1 ? 's' : ''} to check`}
        </div>
      </header>

      <div className="qc-checks">
        {checks.map(c => (
          <div key={c.key} className={`qc-check ${c.status}`}>
            <div className="qc-check-top">
              <span className="qc-check-title">{c.title}</span>
              <span className={`qc-status ${c.status}`}><span aria-hidden>{STATUS_ICON[c.status]}</span> {STATUS_WORD[c.status]}</span>
            </div>
            <div className="qc-check-value">{c.value}</div>
            <div className="qc-check-detail">{c.detail}</div>
          </div>
        ))}
      </div>

      <div className="qc-grid">
        {d.depth && (
          <section className="qc-card">
            <h3>Reads per allele</h3>
            <p className="qc-sub">{fmt(d.depth.n_alleles)} alleles · bars under {d.depth.low_support_threshold} reads are low support (amber)</p>
            <BinChart bins={d.depth.histogram} unit="reads"
              color={b => (b.to != null && b.to <= d.depth!.low_support_threshold ? '#D97706' : '#4F46E5')}
              marker={{ at: d.depth.median, label: `median ${d.depth.median}` }} />
          </section>
        )}
        <section className="qc-card">
          <h3>Genotype against the reference</h3>
          <p className="qc-sub">By allele length, so it is comparable across samples (GT indices are not)</p>
          <Zygosity z={d.zygosity} />
        </section>
      </div>

      <section className="qc-card">
        <h3>Length change against the reference</h3>
        <p className="qc-sub">
          {fmt(d.length_change.changed)} of {fmt(d.length_change.n_alleles)} distinct alleles differ from the reference
          ({pct(d.length_change.changed, d.length_change.n_alleles)}). Unchanged alleles are left out of the chart.
        </p>
        <DeltaChart bins={d.length_change.histogram} />
        <div className="qc-grid qc-tables">
          <ChangeTable title="Largest expansions" rows={d.length_change.expansions} onOpen={onOpenRegion} />
          <ChangeTable title="Largest contractions" rows={d.length_change.contractions} onOpen={onOpenRegion} />
        </div>
      </section>

      <div className="qc-grid">
        <SexCard sc={d.sex_check} option={sexOption} caller={caller} />
        {d.methylation && d.methylation.reliable > 0 && (
          <section className="qc-card">
            <h3>Methylation of reliable alleles</h3>
            <p className="qc-sub">
              Mean 5mC probability (MF). Unmethylated repeats sit near the sample baseline
              {d.methylation.baseline ? ` (median ${d.methylation.baseline.median.toFixed(2)}, IQR ${d.methylation.baseline.q1.toFixed(2)}–${d.methylation.baseline.q3.toFixed(2)})` : ''}, not at 0.
            </p>
            <BinChart bins={d.methylation.histogram} unit="MF" color={() => '#4F46E5'} decimals={1}
              band={d.methylation.baseline ? { from: d.methylation.baseline.q1, to: d.methylation.baseline.q3, label: 'baseline IQR' } : undefined} />
          </section>
        )}
      </div>

      {(d.homopolymer || d.not_spanning || d.models) && (
        <div className="qc-grid">
          {d.homopolymer && <HomopolymerCard h={d.homopolymer} trgt={trgt} />}
          {d.models && <ModelCard m={d.models} onOpen={onOpenRegion} />}
          {d.not_spanning && <NotSpanningCard ns={d.not_spanning} onOpen={onOpenRegion} />}
        </div>
      )}

      <details className="qc-card qc-catalog">
        <summary>Catalog composition <span className="qc-sub">{Object.entries(d.tr_type).map(([k, v]) => `${fmt(v)} ${k}`).join(' · ')} · {d.chromosomes.length} chromosomes</span></summary>
        <div className="qc-grid">
          <div>
            <h4>Loci by longest motif</h4>
            <BinChart unit="bp motif" color={() => '#64748B'}
              bins={d.motif_len.map(m => ({ from: m.len, to: m.len + 1, n: m.n }))}
              labelOf={b => (b.from === 0 ? '?' : (b.from as number) > 10 ? '>10' : String(b.from))} />
          </div>
          <div>
            <h4>Loci per chromosome <span className="qc-sub">(dark part: no call)</span></h4>
            <ChromChart rows={d.chromosomes} />
          </div>
        </div>
      </details>
    </div>
  );
};

const basename = (p: string) => p.split('/').pop() || p;

/* ---------------------------------------------------------------- charts */
const binLabel = (b: Bin, decimals = 0) => {
  const f = (x: number) => (decimals ? x.toFixed(decimals) : String(x));
  if (b.from == null) return `<${f(b.to as number)}`;
  if (b.to == null) return `≥${f(b.from)}`;
  if (!decimals && (b.to as number) - b.from === 1) return f(b.from);
  return `${f(b.from)}–${f(b.to as number)}`;
};

const BinChart: React.FC<{
  bins: Bin[]; unit: string; color: (b: Bin) => string; decimals?: number;
  marker?: { at: number; label: string }; band?: { from: number; to: number; label: string };
  labelOf?: (b: Bin) => string;
}> = ({ bins, unit, color, decimals = 0, marker, band, labelOf }) => {
  const [hover, setHover] = useState<number | null>(null);
  const W = 520, H = 170, L = 8, R = 8, T = 20, B = 30;
  const max = Math.max(1, ...bins.map(b => b.n));
  const bw = (W - L - R) / Math.max(1, bins.length);
  const total = bins.reduce((s, b) => s + b.n, 0);
  // label only every second or third bin when the labels would run into each other
  const labels = bins.map(b => (labelOf ? labelOf(b) : binLabel(b, decimals)));
  const every = Math.ceil(Math.max(1, ...labels.map(l => l.length * 6.5 + 6)) / bw);
  // position of a value along the binned axis (linear inside its bin)
  const xOf = (v: number) => {
    for (let i = 0; i < bins.length; i++) {
      const b = bins[i];
      const lo = b.from ?? -Infinity, hi = b.to ?? Infinity;
      if (v >= lo && v < hi) {
        const frac = isFinite(lo) && isFinite(hi) ? (v - lo) / (hi - lo) : 0.5;
        return L + (i + frac) * bw;
      }
    }
    return v < (bins[0]?.from ?? 0) ? L : W - R;
  };
  return (
    <div className="qc-chart" onMouseLeave={() => setHover(null)}>
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-label={`Histogram of ${unit}`}>
        {band && <rect x={xOf(band.from)} y={T} width={Math.max(2, xOf(band.to) - xOf(band.from))} height={H - T - B} className="qc-band" />}
        {band && <text x={(xOf(band.from) + xOf(band.to)) / 2} y={T - 5} textAnchor="middle" className="qc-band-label">{band.label}</text>}
        <line x1={L} x2={W - R} y1={H - B} y2={H - B} className="qc-axis" />
        {bins.map((b, i) => {
          const h = ((H - T - B) * b.n) / max;
          return (
            <g key={i} onMouseEnter={() => setHover(i)}>
              <rect x={L + i * bw} y={T} width={bw} height={H - T - B} fill="transparent" />
              {b.n > 0 && <rect x={L + i * bw + 1} y={H - B - h} width={Math.max(1, bw - 2)} height={h} rx={2}
                fill={color(b)} opacity={hover == null || hover === i ? 1 : 0.55} />}
              {i % every === 0 && <text x={L + i * bw + bw / 2} y={H - B + 13} textAnchor="middle" className="qc-tick">{labels[i]}</text>}
            </g>
          );
        })}
        {marker && (
          <g className="qc-marker">
            <line x1={xOf(marker.at)} x2={xOf(marker.at)} y1={T - 4} y2={H - B} />
            <text x={xOf(marker.at)} y={T - 6} textAnchor="middle">{marker.label}</text>
          </g>
        )}
        <text x={W / 2} y={H - 3} textAnchor="middle" className="qc-axis-label">{unit}</text>
      </svg>
      {hover != null && (
        <div className="qc-tip">
          {labels[hover]} {unit}: <strong>{fmt(bins[hover].n)}</strong> ({pct(bins[hover].n, total)})
        </div>
      )}
    </div>
  );
};

const DeltaChart: React.FC<{ bins: DeltaBin[] }> = ({ bins }) => {
  const [hover, setHover] = useState<number | null>(null);
  const shown = bins.filter(b => b.side !== 'same');
  const W = 900, H = 180, L = 10, R = 10, T = 22, B = 34;
  const max = Math.max(1, ...shown.map(b => b.n));
  const bw = (W - L - R) / Math.max(1, shown.length);
  const total = shown.reduce((s, b) => s + b.n, 0);
  const split = shown.findIndex(b => b.side === 'exp');
  const label = (b: DeltaBin) => {
    const sign = b.side === 'con' ? '−' : '+';
    return b.hi == null ? `${sign}${b.lo}+` : b.lo === b.hi ? `${sign}${b.lo}` : `${sign}${b.lo}–${b.hi}`;
  };
  return (
    <div className="qc-chart" onMouseLeave={() => setHover(null)}>
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-label="Allele length minus reference length, in base pairs">
        <line x1={L} x2={W - R} y1={H - B} y2={H - B} className="qc-axis" />
        {split > 0 && <line x1={L + split * bw} x2={L + split * bw} y1={T - 12} y2={H - B + 4} className="qc-zero" />}
        {split > 0 && <text x={L + split * bw - 8} y={T - 6} textAnchor="end" className="qc-side contraction">◀ shorter than reference</text>}
        {split > 0 && <text x={L + split * bw + 8} y={T - 6} className="qc-side expansion">longer than reference ▶</text>}
        {shown.map((b, i) => {
          const h = ((H - T - B - 12) * b.n) / max;
          const c = b.side === 'con' ? '#2563EB' : '#EA580C';
          return (
            <g key={i} onMouseEnter={() => setHover(i)}>
              <rect x={L + i * bw} y={T} width={bw} height={H - T - B} fill="transparent" />
              {b.n > 0 && <rect x={L + i * bw + 2} y={H - B - h} width={bw - 4} height={h} rx={2} fill={c}
                opacity={hover == null || hover === i ? 1 : 0.55} />}
              {b.n > 0 && <text x={L + i * bw + bw / 2} y={H - B - h - 3} textAnchor="middle" className="qc-val">{fmt(b.n)}</text>}
              <text x={L + i * bw + bw / 2} y={H - B + 13} textAnchor="middle" className="qc-tick">{label(b)}</text>
            </g>
          );
        })}
        <text x={W / 2} y={H - 4} textAnchor="middle" className="qc-axis-label">allele length − reference length (bp)</text>
      </svg>
      {hover != null && (
        <div className="qc-tip">{label(shown[hover])} bp: <strong>{fmt(shown[hover].n)}</strong> alleles ({pct(shown[hover].n, total)} of changed)</div>
      )}
    </div>
  );
};

const ZYG: Array<{ key: keyof SampleQCData['zygosity']; label: string; color: string; hint: string }> = [
  { key: 'hom_ref', label: 'Both alleles = reference', color: '#94A3B8', hint: 'same length as the reference' },
  { key: 'het', label: 'Two different alleles', color: '#4F46E5', hint: 'heterozygous by length' },
  { key: 'hom_alt', label: 'Both alleles ≠ reference', color: '#0D9488', hint: 'homozygous (or hemizygous) non-reference' },
  { key: 'no_call', label: 'No call', color: '#E2E8F0', hint: 'GT ./.' },
];

const Zygosity: React.FC<{ z: SampleQCData['zygosity'] }> = ({ z }) => {
  const total = ZYG.reduce((s, k) => s + z[k.key], 0) || 1;
  return (
    <div className="qc-zyg">
      <div className="qc-zyg-bar" role="img" aria-label="Genotype classes">
        {ZYG.map(k => z[k.key] > 0 && (
          <div key={k.key} className={`qc-zyg-seg ${k.key}`} style={{ width: `${(100 * z[k.key]) / total}%`, background: k.color }}
            title={`${k.label}: ${fmt(z[k.key])} (${pct(z[k.key], total)})`} />
        ))}
      </div>
      <table className="qc-zyg-table">
        <tbody>
          {ZYG.map(k => (
            <tr key={k.key}>
              <td><span className={`qc-swatch ${k.key}`} style={{ background: k.color }} />{k.label}</td>
              <td className="num">{fmt(z[k.key])}</td>
              <td className="num muted">{pct(z[k.key], total)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
};

const ChangeTable: React.FC<{ title: string; rows: Change[]; onOpen?: (r: string) => void }> = ({ title, rows, onOpen }) => (
  <div className="qc-change">
    <h4>{title}</h4>
    {rows.length === 0 ? <div className="qc-sub">none</div> : (
      <table>
        <thead><tr><th>Locus</th><th>Motif</th><th className="num">Units (ref → allele)</th><th className="num">Δ bp</th></tr></thead>
        <tbody>
          {rows.map(r => (
            <tr key={r.region} onClick={() => onOpen?.(r.region)} className={onOpen ? 'clickable' : ''}
              title={onOpen ? 'Open this locus' : undefined}>
              <td>
                {r.gene ? <span className="qc-gene">{r.gene}</span> : null}
                <span className="qc-region">{r.region}</span>
              </td>
              <td className="qc-motif" title={r.motif || ''}>{r.motif ? (r.motif.length > 12 ? `${r.motif.slice(0, 11)}…` : r.motif) : '–'}</td>
              <td className="num">{r.cn_ref ?? '?'} → {r.cn ?? '?'}{r.fold ? <span className="muted"> ×{r.fold}</span> : null}</td>
              <td className={`num ${r.delta_bp > 0 ? 'exp' : 'con'}`}>{r.delta_bp > 0 ? '+' : ''}{fmt(r.delta_bp)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    )}
  </div>
);

const SexCard: React.FC<{ sc: SampleQCData['sex_check']; option: string; caller: string }> = ({ sc, option, caller }) => {
  const VOTE_LABEL: Record<string, string> = { chrY: 'chrY loci called', depth: 'chrX / autosome read depth', heterozygosity: 'chrX heterozygosity' };
  return (
    <section className="qc-card">
      <h3>Sex check</h3>
      <p className="qc-sub">Which sex the reads point to, {option === 'sex' ? <>from the chrX/chrY calls. {caller} files do not name the sex.</> : <>compared with the {option} option of {caller} (it decides how chrX/chrY are called).</>}</p>
      <table className="qc-sex">
        <tbody>
          <tr><td>Given to {caller}</td><td><strong>{sc.given ?? 'not given'}</strong></td><td /></tr>
          <tr>
            <td>{VOTE_LABEL.chrY}</td>
            <td>{sc.y_nonpar_total ? `${sc.y_nonpar_called} of ${sc.y_nonpar_total}` : 'no chrY loci'}</td>
            <td>{sc.votes.chrY ? <Vote v={sc.votes.chrY} /> : null}</td>
          </tr>
          <tr>
            <td>{VOTE_LABEL.depth}</td>
            <td>{sc.x_depth_ratio != null ? `${sc.x_depth_ratio.toFixed(2)} (≈0.5 male, ≈1 female)` : `too few chrX loci (${sc.x_depth_loci})`}</td>
            <td>{sc.votes.depth ? <Vote v={sc.votes.depth} /> : null}</td>
          </tr>
          <tr>
            <td>{VOTE_LABEL.heterozygosity}</td>
            <td>
              {sc.x_nonpar_called ? `${sc.x_nonpar_het} of ${sc.x_nonpar_called} loci` : 'no chrX loci'}
              {sc.given === 'male' && <span className="muted"> · not used: {option} male makes chrX calls hemizygous</span>}
            </td>
            <td>{sc.votes.heterozygosity ? <Vote v={sc.votes.heterozygosity} /> : null}</td>
          </tr>
          <tr className="qc-sex-result">
            <td>Inferred</td>
            <td><strong>{sc.inferred ?? 'not testable'}</strong></td>
            <td>{sc.status === 'match' ? <span className="qc-status good">✓ matches</span>
              : sc.status === 'mismatch' ? <span className="qc-status critical">✕ differs from {option}</span>
              : sc.status === 'unclear' ? <span className="qc-status warning">! unclear</span> : null}</td>
          </tr>
        </tbody>
      </table>
    </section>
  );
};

const HomopolymerCard: React.FC<{ h: NonNullable<SampleQCData['homopolymer']>; trgt: boolean }> = ({ h, trgt }) => {
  const max = Math.max(1, ...h.delta_histogram.map(b => b.n));
  return (
    <section className="qc-card">
      <h3>Homopolymers <span className="qc-sub">(1 bp motifs)</span></h3>
      <p className="qc-sub">
        {fmt(h.called)} of {fmt(h.loci)} called · {fmt(h.het)} heterozygous ({pct(h.het, h.called)}).
        {h.with_hpm > 0
          ? <> {fmt(h.with_hpm)} genotyped with the homopolymer model (HPM): the posterior ranks the calls but is too high as a probability. Some loci have all ONT reads off by the same 1 bp, and without phasing the model calls too many heterozygotes.</>
          : !trgt && <> No HPM field: the homopolymer model (-hpm, TandemTwister ≥ v0.5.0, default for ONT/CLR) was not used.</>}
      </p>
      {h.with_hpm > 0 && (
        <>
          <h4>HPM of the calls</h4>
          <BinChart bins={h.hpm_histogram} unit="HPM" color={() => '#0F766E'} decimals={2} />
        </>
      )}
      <h4>Allele length − reference (bp)</h4>
      <div className="qc-hp-delta" role="img" aria-label={h.delta_histogram.map(b => `${b.delta} bp: ${b.n}`).join(', ')}>
        {h.delta_histogram.map(b => (
          <div key={b.delta} className="qc-hp-col" title={`${b.delta > 0 ? '+' : ''}${b.delta} bp: ${b.n} alleles`}>
            <span className="qc-hp-n">{b.n}</span>
            <div className={`qc-hp-bar ${b.delta < 0 ? 'con' : b.delta > 0 ? 'exp' : 'same'}`} style={{ height: `${(60 * b.n) / max}px` }} />
            <span className="qc-hp-x">{b.delta > 0 ? '+' : ''}{b.delta}{Math.abs(b.delta) === 5 ? '+' : ''}</span>
          </div>
        ))}
      </div>
    </section>
  );
};

const ModelCard: React.FC<{ m: NonNullable<SampleQCData['models']>; onOpen?: (r: string) => void }> = ({ m, onOpen }) => {
  const names = [m.stutter && 'stutter model (-stm)', m.homopolymer && 'homopolymer model (-hpm)'].filter(Boolean).join(' and ');
  return (
    <section className="qc-card qc-change">
      <h3>Alleles corrected by a model</h3>
      <p className="qc-sub">
        This run used the {names}.{' '}
        {!m.recorded ? <>The VCF does not say which loci were changed: this needs TandemTwister 0.8.1 or later.</> : <>
          {m.stutter && <>At {fmt(m.stutter_loci)} {m.stutter_loci === 1 ? 'locus' : 'loci'} two alleles were made one. </>}
          {m.homopolymer && <>At {fmt(m.run_loci)} {m.run_loci === 1 ? 'locus' : 'loci'} a run of one base inside the repeat got another length. </>}
          {m.top.length > 0 && 'Largest changes:'}
        </>}
      </p>
      {m.top.length > 0 && (
        <table>
          <thead><tr><th>Locus</th><th>Change</th></tr></thead>
          <tbody>
            {m.top.map(r => (
              <tr key={r.region} className={onOpen ? 'clickable' : ''} onClick={() => onOpen?.(r.region)}>
                <td><span className="qc-region">{r.region}</span> <span className="qc-motif">{r.motif && r.motif.length > 10 ? `${r.motif.slice(0, 10)}…` : r.motif}</span></td>
                <td>{[r.stutter && `${r.stutter.lengths.join(' / ')} bp → ${r.stutter.lengths[0]} bp`, r.runs && changedRuns(r.runs)].filter(Boolean).join('; ')}</td>
              </tr>
            ))}
          </tbody>
        </table>
      )}
    </section>
  );
};

const NotSpanningCard: React.FC<{ ns: NonNullable<SampleQCData['not_spanning']>; onOpen?: (r: string) => void }> = ({ ns, onOpen }) => (
  <section className="qc-card qc-change">
    <h3>Reads that end inside the repeat</h3>
    <p className="qc-sub">
      {fmt(ns.loci)} loci have reads cut off inside the repeat ({fmt(ns.reads)} reads, NOT_SPANNING). They are not used,
      so an allele there may be longer than reported: check large expansions.
    </p>
    <table>
      <thead><tr><th>Locus</th><th className="num">Reads</th></tr></thead>
      <tbody>
        {ns.top.map(r => (
          <tr key={r.region} className={onOpen ? 'clickable' : ''} onClick={() => onOpen?.(r.region)}>
            <td>{r.gene && <span className="qc-gene">{r.gene}</span>}<span className="qc-region">{r.region}</span> <span className="qc-motif">{r.motif && r.motif.length > 10 ? `${r.motif.slice(0, 10)}…` : r.motif}</span></td>
            <td className="num">{r.not_spanning}</td>
          </tr>
        ))}
      </tbody>
    </table>
  </section>
);

const Vote: React.FC<{ v: string }> = ({ v }) => <span className={`qc-vote ${v}`}>{v}</span>;

const ChromChart: React.FC<{ rows: SampleQCData['chromosomes'] }> = ({ rows }) => {
  const max = Math.max(1, ...rows.map(r => r.loci));
  return (
    <div className="qc-chroms">
      {rows.map(r => (
        <div key={r.chrom} className="qc-chrom" title={`${r.chrom}: ${fmt(r.loci)} loci, ${fmt(r.no_call)} no call`}>
          <span className="qc-chrom-name">{r.chrom.replace(/^chr/, '')}</span>
          <span className="qc-chrom-track">
            <span className="qc-chrom-bar" style={{ width: `${(100 * r.loci) / max}%` }}>
              {r.no_call > 0 && <span className="qc-chrom-nc" style={{ width: `${(100 * r.no_call) / r.loci}%` }} />}
            </span>
          </span>
          <span className="qc-chrom-n">{fmt(r.loci)}</span>
        </div>
      ))}
    </div>
  );
};

export default SampleQC;
