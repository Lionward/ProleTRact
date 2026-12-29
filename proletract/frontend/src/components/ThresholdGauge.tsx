import React from 'react';
import { Ranges, SubBand, CATEGORY_COLOR, CATEGORY_LABEL } from '../lib/interpretation';
import './ThresholdGauge.css';

export interface GaugeMarker {
  label: string;          // e.g. "A1"
  units: number | null;
  category?: string;
}

interface ThresholdGaugeProps {
  ranges: Ranges;
  subBands?: SubBand[];
  markers: GaugeMarker[];
  motif?: string;
  contraction?: boolean;
  compact?: boolean;      // overview table rows: no labels below the bar
}

interface Band { from: number; to: number; category: string; label: string; }

/**
 * Horizontal ruler in disease-motif units with the published normal /
 * intermediate / pathogenic ranges and one marker per allele.
 */
const ThresholdGauge: React.FC<ThresholdGaugeProps> = ({ ranges, subBands = [], markers, motif, contraction, compact }) => {
  const { benign_min: bmin, benign_max: bmax, intermediate_min: imin, intermediate_max: imax,
          pathogenic_min: pmin, pathogenic_max: pmax } = ranges;
  if (pmin == null && pmax == null && bmax == null) return null;

  // Alleles of the same size share one marker ("A1, A2 · 28")
  const grouped: GaugeMarker[] = [];
  markers.forEach(m => {
    const g = grouped.find(x => x.units === m.units && m.units != null);
    if (g) g.label = `${g.label}, ${m.label.replace(/^This sample /, '')}`;
    else grouped.push({ ...m });
  });
  const unitsList = markers.map(m => m.units).filter((u): u is number => u != null);

  const maxAllele = unitsList.length ? Math.max(...unitsList) : 0;
  const anchor = contraction ? (bmax ?? bmin ?? 4) : (pmin ?? imax ?? bmax ?? 10);
  // Show the pathogenic threshold comfortably, and every allele
  const hi = Math.max(Math.ceil(anchor * 1.5), Math.ceil(maxAllele * 1.1) + 1, 5);
  const x = (u: number) => `${Math.min(100, Math.max(0, (u / hi) * 100))}%`;
  const w = (a: number, b: number) => `${Math.max(0, (Math.min(b, hi) - Math.max(a, 0)) / hi * 100)}%`;

  // Two label rows when labels would collide (~14% of the width per label)
  const rowOf = new Map<GaugeMarker, number>();
  let lastPos: number[] = [-1, -1];
  [...grouped].filter(m => m.units != null).sort((a, b) => (a.units as number) - (b.units as number)).forEach(m => {
    const pos = ((m.units as number) / hi) * 100;
    const minGap = Math.min(30, 4 + m.label.length * 0.9);
    const row = pos - lastPos[0] >= minGap || lastPos[0] < 0 ? 0 : (pos - lastPos[1] >= minGap || lastPos[1] < 0 ? 1 : 0);
    rowOf.set(m, row);
    lastPos[row] = pos;
  });
  const edgeShift = (m: GaugeMarker) => { const p = ((m.units as number) / hi) * 100; return p < 8 ? '50%' : p > 92 ? '-50%' : '0'; };
  const twoRows = Array.from(rowOf.values()).some(r => r === 1);

  const bands: Band[] = [];
  if (contraction) {
    if (pmax != null) bands.push({ from: 0, to: pmax + 1, category: 'pathogenic', label: `≤${pmax}` });
    if (bmin != null) bands.push({ from: bmin, to: (bmax ?? bmin) + 1, category: 'normal', label: `${bmin}${bmax != null && bmax !== bmin ? `–${bmax}` : ''}` });
  } else {
    if (bmax != null) bands.push({ from: bmin ?? 0, to: bmax + 1, category: 'normal', label: `${bmin ?? 0}–${bmax}` });
    else if (imin == null && pmin != null) bands.push({ from: 0, to: pmin, category: 'normal', label: `<${pmin}` });
    if (imin != null) bands.push({ from: imin, to: (imax ?? (pmin != null ? pmin - 1 : imin)) + 1, category: 'intermediate', label: `${imin}–${imax ?? ''}` });
    if (pmin != null) bands.push({ from: pmin, to: (pmax != null && pmax < hi ? pmax + 1 : hi), category: 'pathogenic', label: `≥${pmin}` });
    subBands.forEach(sb => bands.push({ from: sb.min, to: sb.max + 1, category: sb.label, label: `${sb.min}–${sb.max}` }));
  }

  const ticks = Array.from(new Set(
    (contraction ? [pmax, bmin] : [bmax != null ? bmax + 1 : null, imin, pmin, ...subBands.map(s => s.min)])
      .filter((t): t is number => t != null && t > 0 && t < hi)));

  return (
    <div className={`threshold-gauge ${compact ? 'compact' : ''}`}>
      {!compact && (
        <div className="gauge-markers" style={twoRows ? { height: 56 } : undefined}>
          {grouped.map((m, i) => m.units == null ? null : (
            <div key={i} className="gauge-marker" style={{ left: x(m.units + 0.5), bottom: 0 }}
              title={`${m.label}: ${m.units} ${motif || 'units'}${m.category ? ` (${CATEGORY_LABEL[m.category] || m.category})` : ''}`}>
              <span className="gauge-marker-label" style={{ transform: `translateX(${edgeShift(m)})`, borderColor: CATEGORY_COLOR[m.category || ''] || '#94A3B8' }}>
                {m.label} · {m.units}
              </span>
              <span className="gauge-marker-pin" style={{ background: CATEGORY_COLOR[m.category || ''] || '#94A3B8', ...(twoRows && rowOf.get(m) !== 1 ? { height: 30 } : {}) }} />
            </div>
          ))}
        </div>
      )}
      <div className="gauge-bar" role="img"
        aria-label={`Repeat size ranges in ${motif || 'motif'} units; alleles: ${markers.map(m => `${m.label} ${m.units ?? 'no call'}`).join(', ')}`}>
        {bands.map((b, i) => (
          <div key={i} className="gauge-band" title={`${CATEGORY_LABEL[b.category] || b.category}: ${b.label} units`}
            style={{ left: x(b.from), width: w(b.from, b.to), background: CATEGORY_COLOR[b.category] || '#94A3B8' }} />
        ))}
        {compact && markers.map((m, i) => m.units == null ? null : (
          <div key={i} className="gauge-tick-marker" style={{ left: x(m.units + 0.5) }}
            title={`${m.label}: ${m.units} units (${CATEGORY_LABEL[m.category || ''] || m.category || ''})`} />
        ))}
        {!compact && markers.map((m, i) => m.units == null ? null : (
          <div key={i} className="gauge-line" style={{ left: x(m.units + 0.5) }} />
        ))}
      </div>
      {!compact && (
        <div className="gauge-axis">
          <span className="gauge-axis-label" style={{ left: 0 }}>0</span>
          {ticks.map(t => <span key={t} className="gauge-axis-label" style={{ left: x(t) }}>{t}</span>)}
          <span className="gauge-axis-label end" style={{ left: '100%' }}>{hi}{pmax == null || pmax > hi ? '+' : ''}</span>
        </div>
      )}
      {!compact && (
        <div className="gauge-legend">
          {Array.from(new Set(bands.map(b => b.category))).map(c => (
            <span key={c} className="gauge-legend-item">
              <span className="gauge-legend-swatch" style={{ background: CATEGORY_COLOR[c] }} />
              {CATEGORY_LABEL[c] || c}
            </span>
          ))}
          <span className="gauge-legend-item">
            <span className="gauge-legend-swatch" style={{ background: 'var(--background-tertiary, #2a2b35)' }} />
            Not covered by published ranges
          </span>
          <span className="gauge-legend-unit">units of {motif || 'the disease motif'}</span>
        </div>
      )}
    </div>
  );
};

export default ThresholdGauge;
