import React, { useMemo, useState } from 'react';
import { CATEGORY_COLOR, CATEGORY_LABEL } from '../lib/interpretation';
import { LocusMethylation, MethBaseline, FLAG_COLOR, flagRank, pct } from '../lib/methylation';
import './MethylationPanel.css';

export interface MethOverviewRow {
  gene: string;
  region: string | null;
  verdict: string;
  methylation?: LocusMethylation | null;
}

interface Props {
  rows: MethOverviewRow[];
  baseline?: MethBaseline | null;
  onOpenRegion?: (region: string) => void;
}

const INITIAL = 14;

/**
 * 5mC of both alleles at every catalog locus of the sample (dumbbell chart):
 * which loci are methylated above the sample's own baseline, and where the two
 * haplotypes differ. Flagged loci (expanded and methylated, allele-specific) and
 * loci where methylation is part of the mechanism come first.
 */
const MethylationOverview: React.FC<Props> = ({ rows, baseline, onOpenRegion }) => {
  const [showAll, setShowAll] = useState(false);
  const [hover, setHover] = useState<string | null>(null);

  const { list, noCpg, total } = useMemo(() => {
    const withMeth = rows.filter(r => r.methylation && r.region);
    const called = withMeth.filter(r => r.methylation!.alleles.some(a => a.mean_5mC != null));
    called.sort((a, b) => {
      const fr = flagRank(b.methylation) - flagRank(a.methylation);
      if (fr) return fr;
      const da = Math.abs(a.methylation!.delta ?? 0), db = Math.abs(b.methylation!.delta ?? 0);
      if (db !== da) return db - da;
      const ma = Math.max(...a.methylation!.alleles.map(x => x.mean_5mC ?? 0));
      const mb = Math.max(...b.methylation!.alleles.map(x => x.mean_5mC ?? 0));
      return mb - ma;
    });
    return { list: called, noCpg: withMeth.length - called.length, total: withMeth.length };
  }, [rows]);

  if (total === 0) return null;
  const shown = showAll ? list : list.slice(0, INITIAL);
  const W = 900, LABEL = 120, RIGHT = 150, ROW = 22, TOP = 22;
  const H = TOP + shown.length * ROW + 8;
  const x = (v: number) => LABEL + v * (W - LABEL - RIGHT);

  return (
    <div className="meth-overview">
      <div className="meth-head">
        <div>
          <span className="meth-title">CpG methylation by locus</span>
          <span className="meth-sub">
            {list.length} loci with CpG calls{noCpg > 0 && ` · ${noCpg} without (CAG/CTG-type repeats have no CpG; TandemTwister -mflank adds the flanks)`}
          </span>
        </div>
        <div className="meth-legend">
          <span><i className="band" />sample baseline (IQR)</span>
          <span><i style={{ background: '#64748B' }} />allele (colour = size category)</span>
          <span><i className="ring" />few CpG calls</span>
          <span><i className="bar-asm" />allele-specific</span>
        </div>
      </div>
      <svg viewBox={`0 0 ${W} ${H}`} className="meth-dumbbell" role="img" aria-label="5mC per allele for each locus">
        {baseline && (
          <rect x={x(baseline.q1)} y={TOP - 6} width={Math.max(2, x(baseline.q3) - x(baseline.q1))} height={H - TOP}
            className="meth-baseline" opacity={0.55} />
        )}
        {[0, 0.25, 0.5, 0.75, 1].map(t => (
          <g key={t}>
            <line x1={x(t)} x2={x(t)} y1={TOP - 6} y2={H - 4} className="meth-grid" />
            <text x={x(t)} y={12} textAnchor="middle" className="meth-tick">{t * 100}%</text>
          </g>
        ))}
        {shown.map((r, i) => {
          const m = r.methylation!;
          const y = TOP + i * ROW + ROW / 2;
          const pts = m.alleles.filter(a => a.mean_5mC != null);
          const worst = m.flags.find(f => f.level === 'warn') || m.flags.find(f => f.level === 'notice');
          const key = r.region as string;
          return (
            <g key={key} className={`meth-row ${hover === key ? 'hover' : ''}`}
              onMouseEnter={() => setHover(key)} onMouseLeave={() => setHover(null)}
              onClick={() => r.region && onOpenRegion?.(r.region)} style={{ cursor: onOpenRegion ? 'pointer' : 'default' }}>
              <title>{`${r.gene}: ${m.alleles.map(a => `${a.label} ${pct(a.mean_5mC)} (${a.cpg_calls ?? 0} CpG calls${a.category ? `, ${CATEGORY_LABEL[a.category] || a.category}` : ''})`).join(' · ')}${worst ? `\n${worst.text}` : ''}\nClick to open the locus`}</title>
              <rect x={0} y={y - ROW / 2} width={W} height={ROW} className="meth-row-bg" />
              <text x={LABEL - 10} y={y + 4} textAnchor="end" className={`meth-row-label ${m.relevant ? 'relevant' : ''}`}>{r.gene}</text>
              {pts.length === 2 && (
                <line x1={x(pts[0].mean_5mC!)} x2={x(pts[1].mean_5mC!)} y1={y} y2={y}
                  className={`meth-link ${m.allele_specific ? 'asm' : ''}`} />
              )}
              {pts.map(a => {
                const c = CATEGORY_COLOR[a.category || ''] || '#64748B';
                return <circle key={a.label} cx={x(a.mean_5mC!)} cy={y} r={5.5}
                  fill={a.reliable ? c : 'var(--meth-surface, #fff)'} stroke={a.reliable ? 'var(--meth-surface, #fff)' : c}
                  strokeWidth={a.reliable ? 1.5 : 2} />;
              })}
              <text x={W - RIGHT + 10} y={y + 4} className="meth-row-note">
                {worst && <tspan fill={FLAG_COLOR[worst.level]} fontWeight={700}>{worst.level === 'warn' ? '⚠ ' : '◆ '}</tspan>}
                {m.delta != null ? `Δ ${Math.abs(Math.round(m.delta * 100))} pts` : pts.length === 1 ? pct(pts[0].mean_5mC) : ''}
                {m.alleles.some(a => a.status === 'hyper') ? ' · 5mC ↑' : ''}
              </text>
            </g>
          );
        })}
      </svg>
      {list.length > INITIAL && (
        <button type="button" className="link-button meth-more" onClick={() => setShowAll(s => !s)}>
          {showAll ? 'Show fewer' : `Show all ${list.length} loci`}
        </button>
      )}
    </div>
  );
};

export default MethylationOverview;
