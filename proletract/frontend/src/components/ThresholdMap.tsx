import React, { useMemo, useState } from 'react';
import { CATEGORY_COLOR, CATEGORY_LABEL } from '../lib/interpretation';
import './ThresholdMap.css';

export interface ThresholdMapRow {
  gene: string;
  region: string | null;
  pathogenic_min?: number | null;
  ranges?: { benign_min?: number | null; benign_max?: number | null; pathogenic_max?: number | null } | null;
  alleles: Array<{ units: number | null; category: string; disease_motif?: string }>;
}

interface Props {
  rows: ThresholdMapRow[];
  onOpenRegion?: (region: string) => void;
}

interface Dot {
  gene: string;
  region: string | null;
  units: number;
  min: number;
  ratio: number;
  category: string;
  motif?: string;
  x: number;
  y: number;
}

const W = 900, H = 200, M = { l: 16, r: 16, t: 40, b: 30 };
const R = 4.5;
const LEGEND = ['normal', 'intermediate', 'premutation', 'pathogenic', 'indeterminate'];

/**
 * Every allele of every catalog locus on one axis: its size divided by the
 * locus' pathogenic threshold (log scale). Loci approaching their threshold
 * stand out at once, whatever their absolute repeat size.
 */
const ThresholdMap: React.FC<Props> = ({ rows, onOpenRegion }) => {
  const [hover, setHover] = useState<Dot | null>(null);

  const { dots, ticks, xOf, labels, contraction } = useMemo(() => {
    const raw: Omit<Dot, 'x' | 'y'>[] = [];
    let contraction = 0;
    rows.forEach(r => {
      const min = r.pathogenic_min;
      if (!min || min <= 0) return;
      // Contraction loci (disease below the normal range): "size / minimum" is meaningless
      const rg = r.ranges;
      if (rg && rg.benign_min != null && rg.pathogenic_max != null && rg.pathogenic_max < rg.benign_min) { contraction++; return; }
      r.alleles.forEach(a => {
        if (a.units == null || a.units <= 0) return;
        raw.push({ gene: r.gene, region: r.region, units: a.units, min, ratio: a.units / min, category: a.category, motif: a.disease_motif });
      });
    });
    const ratios = raw.map(d => d.ratio);
    let lo = 0.05, hi = 2;
    ratios.forEach(v => { if (v < lo) lo = v; if (v * 1.15 > hi) hi = v * 1.15; });
    const llo = Math.log10(lo), lhi = Math.log10(hi);
    const xOf = (v: number) => M.l + ((Math.log10(v) - llo) / (lhi - llo)) * (W - M.l - M.r);
    const ticks = [0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10, 20].filter(t => t >= lo && t <= hi);

    // Beeswarm: stack dots that would overlap, alternating above/below the axis line
    const midY = M.t + (H - M.t - M.b) / 2;
    const placed: Dot[] = [];
    [...raw].sort((a, b) => a.ratio - b.ratio).forEach(d => {
      const x = xOf(d.ratio);
      for (let k = 0; k < 40; k++) {
        const off = (k % 2 === 0 ? 1 : -1) * Math.ceil(k / 2) * (R * 2 + 1);
        const y = midY + off;
        if (y < M.t + R || y > H - M.b - R) continue;
        if (!placed.some(p => Math.abs(p.x - x) < R * 2 + 1 && Math.abs(p.y - y) < R * 2 + 1)) {
          placed.push({ ...d, x, y });
          return;
        }
      }
      placed.push({ ...d, x, y: midY });
    });

    // Name the loci closest to (or past) their threshold
    const byGene = new Map<string, Dot>();
    placed.forEach(d => { const c = byGene.get(d.gene); if (!c || d.ratio > c.ratio) byGene.set(d.gene, d); });
    const top = Array.from(byGene.values()).filter(d => d.ratio >= 0.5).sort((a, b) => b.ratio - a.ratio).slice(0, 6);
    // Spread the labels along the top so they never overlap; leader lines point at the dots
    const sorted = top.sort((a, b) => a.x - b.x);
    const wOf = (g: string) => g.length * 6.6 + 8;
    const lx = sorted.map(d => d.x);
    for (let i = 1; i < lx.length; i++) {
      lx[i] = Math.max(lx[i], lx[i - 1] + (wOf(sorted[i - 1].gene) + wOf(sorted[i].gene)) / 2);
    }
    for (let i = lx.length - 1; i >= 0; i--) {
      const maxX = i === lx.length - 1 ? W - M.r - wOf(sorted[i].gene) / 2
        : lx[i + 1] - (wOf(sorted[i].gene) + wOf(sorted[i + 1].gene)) / 2;
      lx[i] = Math.min(lx[i], maxX);
    }
    const labels = sorted.map((d, i) => ({ d, lx: Math.max(M.l + wOf(d.gene) / 2, lx[i]) }));
    return { dots: placed, ticks, xOf, labels, contraction };
  }, [rows]);

  if (!dots.length) return null;
  const thrX = xOf(1);

  return (
    <div className="threshold-map">
      <div className="threshold-map-head">
        <div>
          <div className="threshold-map-title">Distance to the pathogenic threshold</div>
          <div className="threshold-map-sub">Each dot is one allele: repeat units ÷ the locus&apos; pathogenic minimum (log scale). Click a dot to open the locus.{contraction > 0 && ` ${contraction} contraction loci not shown.`}</div>
        </div>
        <div className="threshold-map-legend">
          {LEGEND.filter(c => dots.some(d => d.category === c)).map(c => (
            <span key={c}><i style={{ background: CATEGORY_COLOR[c] }} />{CATEGORY_LABEL[c] || c}</span>
          ))}
        </div>
      </div>
      <div className="threshold-map-plot">
        <svg viewBox={`0 0 ${W} ${H}`} width="100%" role="img"
          aria-label={`Allele sizes relative to the pathogenic threshold for ${new Set(dots.map(d => d.gene)).size} loci`}>
          <rect x={thrX} y={M.t - 4} width={Math.max(0, W - M.r - thrX)} height={H - M.t - M.b + 8} className="tm-zone" />
          <line x1={M.l} x2={W - M.r} y1={H - M.b} y2={H - M.b} className="tm-axis" />
          {ticks.map(t => (
            <g key={t}>
              <line x1={xOf(t)} x2={xOf(t)} y1={M.t - 4} y2={H - M.b} className={t === 1 ? 'tm-threshold' : 'tm-grid'} />
              <text x={xOf(t)} y={H - M.b + 14} className="tm-tick">{t === 1 ? 'threshold' : `×${t}`}</text>
            </g>
          ))}
          {labels.map(({ d, lx }) => (
            <g key={d.gene}>
              <polyline points={`${d.x},${d.y - R - 1} ${d.x},${M.t - 6} ${lx},${M.t - 14}`} className="tm-leader" />
              <text x={lx} y={M.t - 18} className="tm-label">{d.gene}</text>
            </g>
          ))}
          {dots.map((d, i) => (
            <circle key={i} cx={d.x} cy={d.y} r={hover === d ? R + 1.5 : R}
              fill={CATEGORY_COLOR[d.category] || '#94A3B8'} className="tm-dot"
              onMouseEnter={() => setHover(d)} onMouseLeave={() => setHover(null)}
              onClick={() => d.region && onOpenRegion?.(d.region)}
              style={{ cursor: d.region && onOpenRegion ? 'pointer' : 'default' }} />
          ))}
        </svg>
        {hover && (
          <div className="tm-tooltip" style={{ left: `${(hover.x / W) * 100}%`, top: `${(hover.y / H) * 100}%` }}>
            <strong>{hover.gene}</strong> · {hover.units} {hover.motif || 'units'}
            <br />{CATEGORY_LABEL[hover.category] || hover.category} · threshold {hover.min} ({Math.round(hover.ratio * 100)}%)
          </div>
        )}
      </div>
    </div>
  );
};

export default ThresholdMap;
