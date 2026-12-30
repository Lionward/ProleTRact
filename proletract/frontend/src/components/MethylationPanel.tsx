import React, { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import { API_BASE } from '../lib/api';
import { CATEGORY_COLOR, CATEGORY_LABEL } from '../lib/interpretation';
import {
  LocusMethylation, CohortMethPoint, MethAllele, FLAG_COLOR, METH_STATUS_LABEL, pct,
} from '../lib/methylation';
import './MethylationPanel.css';

interface Props {
  methylation: LocusMethylation;
  gene?: string;
  chr: string;
  trStart?: number;
  trEnd?: number;
  pathogenicMin?: number | null;
  populationFolder?: string;
}

const SEX_COLOR: Record<string, string> = { female: '#8B5CF6', male: '#0EA5E9' };

const dotColor = (a: MethAllele) => CATEGORY_COLOR[a.category || ''] || '#64748B';

/* -------- strip: 0-100 % with the sample baseline band and the two alleles -------- */
const MethStrip: React.FC<{ m: LocusMethylation }> = ({ m }) => {
  const W = 640, H = 74, L = 14, R = 14, Y = 44;
  const x = (v: number) => L + v * (W - L - R);
  const called = m.alleles.filter(a => a.mean_5mC != null);
  const b = m.baseline;
  // labels above the dots; push apart when the alleles are close
  const lx = called.map(a => x(a.mean_5mC as number));
  if (lx.length === 2 && Math.abs(lx[0] - lx[1]) < 70) {
    const mid = (lx[0] + lx[1]) / 2, s = lx[0] <= lx[1] ? -1 : 1;
    lx[0] = mid + s * 35; lx[1] = mid - s * 35;
  }
  return (
    <svg className="meth-strip" viewBox={`0 0 ${W} ${H}`} role="img"
      aria-label={`5mC per allele: ${called.map(a => `${a.label} ${pct(a.mean_5mC)}`).join(', ')}`}>
      <rect x={L} y={Y - 5} width={W - L - R} height={10} rx={5} className="meth-track" />
      {b && (
        <g>
          <rect x={x(b.q1)} y={Y - 9} width={Math.max(2, x(b.q3) - x(b.q1))} height={18} rx={3} className="meth-baseline">
            <title>{`Sample baseline: median ${pct(b.median)}, IQR ${pct(b.q1)}–${pct(b.q3)} over ${b.n} well-covered alleles`}</title>
          </rect>
          <line x1={x(b.median)} x2={x(b.median)} y1={Y - 12} y2={Y + 12} className="meth-baseline-median" />
        </g>
      )}
      {[0, 0.25, 0.5, 0.75, 1].map(t => (
        <text key={t} x={x(t)} y={H - 3} textAnchor="middle" className="meth-tick">{t * 100}%</text>
      ))}
      {called.length === 2 && (
        <line x1={x(called[0].mean_5mC as number)} x2={x(called[1].mean_5mC as number)} y1={Y} y2={Y}
          className={`meth-link ${m.allele_specific ? 'asm' : ''}`} />
      )}
      {called.map((a, i) => {
        const cx = x(a.mean_5mC as number);
        return (
          <g key={a.label}>
            <line x1={cx} x2={lx[i]} y1={Y - 8} y2={20} className="meth-leader" />
            <text x={lx[i]} y={15} textAnchor="middle" className="meth-dot-label">{a.label} {pct(a.mean_5mC)}</text>
            <circle cx={cx} cy={Y} r={7} fill={a.reliable ? dotColor(a) : 'var(--meth-surface, #fff)'}
              stroke={dotColor(a)} strokeWidth={a.reliable ? 2 : 2.5} className="meth-dot">
              <title>{`${a.label}: ${pct(a.mean_5mC, 1)} mean 5mC · ${a.cpg_calls ?? 0} CpG calls · ${a.reads ?? 0} reads · ${METH_STATUS_LABEL[a.status]}${a.category ? ` · ${CATEGORY_LABEL[a.category] || a.category}` : ''}`}</title>
            </circle>
          </g>
        );
      })}
    </svg>
  );
};

/* -------- cohort: repeat size vs 5mC -------- */
const CohortScatter: React.FC<{
  points: CohortMethPoint[]; sample: MethAllele[]; pathogenicMin?: number | null; baselineMedian?: number;
}> = ({ points, sample, pathogenicMin }) => {
  const [hover, setHover] = useState<{ p: CohortMethPoint; x: number; y: number } | null>(null);
  const hasSex = points.some(p => p.sex);
  const [colorBy, setColorBy] = useState<'category' | 'sex'>('category');
  const colorOf = (p: CohortMethPoint) => colorBy === 'sex'
    ? SEX_COLOR[(p.sex || '').toLowerCase()] || '#94A3B8'
    : CATEGORY_COLOR[p.category || ''] || '#94A3B8';
  const W = 640, H = 230, M = { l: 44, r: 14, t: 14, b: 34 };
  const units = [...points.map(p => p.units), ...sample.filter(a => a.units != null).map(a => a.units as number)];
  const umin = Math.max(1, Math.min(...units)), umax = Math.max(...units, pathogenicMin || 0);
  const logx = umax / umin > 8;
  const fx = (u: number) => {
    const t = logx ? (Math.log(Math.max(u, 1)) - Math.log(umin)) / Math.max(1e-9, Math.log(umax * 1.15) - Math.log(umin))
      : (u - umin * 0.9) / Math.max(1e-9, umax * 1.08 - umin * 0.9);
    return M.l + Math.min(1, Math.max(0, t)) * (W - M.l - M.r);
  };
  const fy = (v: number) => M.t + (1 - v) * (H - M.t - M.b);
  const ticks = useMemo(() => {
    if (!logx) {
      const step = Math.max(1, Math.ceil((umax - umin) / 6));
      const out: number[] = [];
      for (let v = Math.ceil(umin / step) * step; v <= umax * 1.05; v += step) out.push(v);
      return out;
    }
    return [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000].filter(v => v >= umin * 0.9 && v <= umax * 1.15);
  }, [logx, umin, umax]);
  const cats = Array.from(new Set(points.map(p => p.category || 'unknown')));
  return (
    <div className="meth-scatter-wrap">
      <svg className="meth-scatter" viewBox={`0 0 ${W} ${H}`} role="img" aria-label="Repeat size against 5mC in the cohort"
        onMouseLeave={() => setHover(null)}>
        {[0, 0.25, 0.5, 0.75, 1].map(t => (
          <g key={t}>
            <line x1={M.l} x2={W - M.r} y1={fy(t)} y2={fy(t)} className="meth-grid" />
            <text x={M.l - 6} y={fy(t) + 3} textAnchor="end" className="meth-tick">{t * 100}%</text>
          </g>
        ))}
        {ticks.map(v => (
          <text key={v} x={fx(v)} y={H - M.b + 14} textAnchor="middle" className="meth-tick">{v}</text>
        ))}
        <text x={(M.l + W - M.r) / 2} y={H - 4} textAnchor="middle" className="meth-axis-label">
          repeat size (units{logx ? ', log scale' : ''})
        </text>
        <text transform={`translate(11 ${(M.t + H - M.b) / 2}) rotate(-90)`} textAnchor="middle" className="meth-axis-label">mean 5mC</text>
        {pathogenicMin != null && pathogenicMin >= umin * 0.9 && (
          <g>
            <line x1={fx(pathogenicMin)} x2={fx(pathogenicMin)} y1={M.t} y2={H - M.b} className="meth-threshold" />
            <text x={fx(pathogenicMin) + 4} y={M.t + 9} className="meth-threshold-label">pathogenic ≥{pathogenicMin}</text>
          </g>
        )}
        {points.map((p, i) => (
          <circle key={i} cx={fx(p.units)} cy={fy(p.mean_5mC)} r={4}
            fill={colorOf(p)} className="meth-cohort-dot"
            onMouseEnter={() => setHover({ p, x: fx(p.units), y: fy(p.mean_5mC) })} />
        ))}
        {sample.filter(a => a.mean_5mC != null && a.units != null).map(a => (
          <g key={a.label}>
            <circle cx={fx(a.units as number)} cy={fy(a.mean_5mC as number)} r={8} className="meth-sample-ring" stroke={dotColor(a)} />
            <text x={fx(a.units as number) + 11} y={fy(a.mean_5mC as number) + 4} className="meth-dot-label">{a.label}</text>
          </g>
        ))}
      </svg>
      {hover && (
        <div className="meth-tooltip" style={{ left: `${(hover.x / W) * 100}%`, top: `${(hover.y / H) * 100}%` }}>
          <strong>{hover.p.sample}</strong>{hover.p.hap ? ` · H${hover.p.hap}` : ''}{hover.p.sex ? ` · ${hover.p.sex}` : ''}<br />
          {hover.p.units} units · {pct(hover.p.mean_5mC)} 5mC<br />
          {CATEGORY_LABEL[hover.p.category || ''] || hover.p.category}{hover.p.cpg_calls != null ? ` · ${hover.p.cpg_calls} CpG calls` : ''}
        </div>
      )}
      <div className="meth-legend">
        {colorBy === 'category'
          ? cats.map(c => (
            <span key={c}><i style={{ background: CATEGORY_COLOR[c] || '#94A3B8' }} />{CATEGORY_LABEL[c] || c}</span>))
          : Object.entries(SEX_COLOR).map(([k, c]) => <span key={k}><i style={{ background: c }} />{k}</span>)}
        <span><i className="ring" />this sample</span>
        {hasSex && (
          <span className="meth-colorby" role="group" aria-label="Colour points by">
            colour by
            <button type="button" className={colorBy === 'category' ? 'on' : ''} onClick={() => setColorBy('category')}>size category</button>
            <button type="button" className={colorBy === 'sex' ? 'on' : ''} onClick={() => setColorBy('sex')}>sex</button>
          </span>
        )}
      </div>
    </div>
  );
};

/**
 * CpG methylation of the alleles at one locus: where each allele sits relative to
 * the sample's own baseline, allele-specific methylation, gene-specific reading
 * (silencing of expansions, X inactivation) and, with a population folder, the
 * cohort's repeat size vs 5mC.
 */
const MethylationPanel: React.FC<Props> = ({ methylation: m, gene, chr, trStart, trEnd, pathogenicMin, populationFolder }) => {
  const [cohort, setCohort] = useState<{ points: CohortMethPoint[]; by_category: Record<string, { n: number; median: number }> } | null>(null);
  const [cohortState, setCohortState] = useState<'idle' | 'loading' | 'error'>('idle');
  const called = m.alleles.filter(a => a.mean_5mC != null);

  useEffect(() => {
    setCohort(null);
    if (!populationFolder || trStart == null || trEnd == null || called.length === 0) return;
    let live = true;
    setCohortState('loading');
    axios.get(`${API_BASE}/api/population/locus-methylation`, {
      params: { folder_path: populationFolder, chr, start: trStart, end: trEnd },
    }).then(r => { if (live) { setCohort(r.data); setCohortState('idle'); } })
      .catch(() => { if (live) setCohortState('error'); });
    return () => { live = false; };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [populationFolder, chr, trStart, trEnd, called.length]);

  if (called.length === 0) {
    return (
      <div className="meth-panel meth-panel-empty">
        <span className="meth-title">Methylation (5mC)</span>
        <span className="meth-empty-text">{m.flags[0]?.text || 'No CpG calls at this locus.'}</span>
      </div>
    );
  }

  return (
    <div className="meth-panel">
      <div className="meth-head">
        <div>
          <span className="meth-title">Methylation (5mC)</span>
          {m.baseline && (
            <span className="meth-sub">
              sample baseline {pct(m.baseline.median)} (IQR {pct(m.baseline.q1)}–{pct(m.baseline.q3)}, {m.baseline.n} alleles)
            </span>
          )}
        </div>
        {m.delta != null && (
          <span className={`meth-delta ${m.allele_specific ? 'asm' : ''}`}
            title={`Difference between the alleles; ≥${Math.round(m.thresholds.asm_delta * 100)} points with enough CpG calls counts as allele-specific methylation`}>
            Δ {Math.abs(Math.round(m.delta * 100))} pts{m.allele_specific ? ' · allele-specific' : ''}
          </span>
        )}
      </div>

      <MethStrip m={m} />

      <div className="meth-alleles">
        {m.alleles.map(a => (
          <span key={a.label} className="meth-allele">
            <i style={{ background: a.reliable ? dotColor(a) : 'transparent', borderColor: dotColor(a) }} />
            <strong>{a.label}</strong> {pct(a.mean_5mC)}
            <span className="meth-muted"> · {a.cpg_calls ?? 0} CpG calls · {a.reads ?? 0} reads · {METH_STATUS_LABEL[a.status]}</span>
          </span>
        ))}
      </div>

      {m.flags.length > 0 && (
        <ul className="meth-flags">
          {m.flags.map((f, i) => (
            <li key={i} style={{ borderLeftColor: FLAG_COLOR[f.level] }}>
              <span className="meth-flag-level" style={{ color: FLAG_COLOR[f.level] }}>
                {f.level === 'warn' ? '⚠' : f.level === 'notice' ? '◆' : 'ℹ'}
              </span>{' '}{f.text}
            </li>
          ))}
        </ul>
      )}

      {m.gene_note && <p className="meth-gene-note"><strong>{gene}:</strong> {m.gene_note}</p>}

      {populationFolder && (
        <div className="meth-cohort">
          <div className="meth-cohort-title">
            Cohort: repeat size vs 5mC
            {cohort && Object.keys(cohort.by_category).length > 0 && (
              <span className="meth-muted">
                {' '}· median {Object.entries(cohort.by_category).map(([c, v]) => `${CATEGORY_LABEL[c] || c} ${pct(v.median)} (n=${v.n})`).join(', ')}
              </span>
            )}
          </div>
          {cohortState === 'loading' && <p className="meth-muted">Loading cohort methylation…</p>}
          {cohortState === 'error' && <p className="meth-muted">The population folder has no methylation at this locus.</p>}
          {cohort && cohort.points.length === 0 && <p className="meth-muted">No methylation fields in the population VCFs here (TandemTwister -meth).</p>}
          {cohort && cohort.points.length > 0 && (
            <CohortScatter points={cohort.points} sample={m.alleles} pathogenicMin={pathogenicMin} />
          )}
        </div>
      )}

      <p className="meth-footnote">
        MF is the mean 5mC probability of the allele's CpG calls (MF of TandemTwister -meth, AM of TRGT, and for ATaRVa its MA, the mean share of methylated CpGs per read; these two do not count the calls, so their number is the CpGs of the allele times its reads). Soft probabilities put
        unmethylated repeats above 0 %, so alleles are read against this sample's baseline and the cohort, not a
        fixed cut-off. Hollow dots: fewer than {m.thresholds.min_cpg_calls} CpG calls or {m.thresholds.min_reads} reads.
      </p>
    </div>
  );
};

export default MethylationPanel;
