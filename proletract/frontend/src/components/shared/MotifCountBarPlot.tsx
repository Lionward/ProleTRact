import React, { memo, useMemo } from 'react';
import Icon from '../Icon';
import '../PopulationComparison.css';
import { COLOR_PALETTE } from '../../lib/plotData';
import { maxOf } from '../../lib/clusterStats';

/** Motif copies per sample (interruptions excluded), with the pathogenic threshold. */
interface BarPlotProps {
  sequences: Array<{ name: string; sequence: string }>;
  motifIdsList: string[][];
  sortedSamples?: string[];
  pathogenicThreshold?: number;
  /** Order bars by motif count (highest first) instead of the sample order. */
  sortByCount?: boolean;
}

const MotifCountBarPlot: React.FC<BarPlotProps> = memo(({ sequences, motifIdsList, sortedSamples, pathogenicThreshold, sortByCount = false }) => {
  // Create a map for quick lookup
  const sequenceMap = useMemo(() => {
    const map = new Map<string, { sequence: string; index: number }>();
    sequences.forEach((seq, idx) => {
      map.set(seq.name, { sequence: seq.sequence, index: idx });
    });
    return map;
  }, [sequences]);

  const motifCounts = useMemo(() => {
    // Use sortedSamples if provided, otherwise use sequences order (maintains consistent sorting across plots)
    const sampleOrder = sortedSamples && sortedSamples.length > 0 
      ? sortedSamples 
      : sequences.map(s => s.name);
    
    const counts = sampleOrder.map((sampleName) => {
      const seqData = sequenceMap.get(sampleName);
      if (!seqData) return { sample: sampleName, count: 0 };
      const motifIds = motifIdsList[seqData.index] || [];
      return { sample: sampleName, count: motifIds.filter(id => id && id !== '.' && id !== '').length };
    });
    return sortByCount ? counts.sort((x, y) => y.count - x.count) : counts;
  }, [sequences, motifIdsList, sortedSamples, sequenceMap, sortByCount]);
  
  const maxCount = maxOf(motifCounts.map(m => m.count), 1);
  
  // Extend maxCount to include threshold if it's above current max
  const effectiveMaxCount = useMemo(() => {
    if (pathogenicThreshold !== undefined && pathogenicThreshold !== null && pathogenicThreshold > 0) {
      const thresholdNum = typeof pathogenicThreshold === 'number' ? pathogenicThreshold : parseFloat(String(pathogenicThreshold));
      if (!isNaN(thresholdNum) && thresholdNum > maxCount) {
        // Round up to next nice number (e.g., if threshold is 20, use 20 or round to 25)
        return Math.max(thresholdNum, Math.ceil(thresholdNum / 5) * 5);
      }
    }
    return maxCount;
  }, [maxCount, pathogenicThreshold]);
  
  const stats = useMemo(() => {
    const total = motifCounts.reduce((sum, item) => sum + item.count, 0);
    const avg = total / motifCounts.length;
    const sorted = [...motifCounts].sort((a, b) => a.count - b.count);
    const median = sorted.length > 0 
      ? sorted[Math.floor(sorted.length / 2)].count 
      : 0;
    return { total, avg: Math.round(avg * 10) / 10, median };
  }, [motifCounts]);
  
  const yAxisTicks = useMemo(() => {
    const numTicks = 6;
    const ticks: number[] = [];
    for (let i = 0; i <= numTicks; i++) {
      const value = Math.round((effectiveMaxCount / numTicks) * i);
      ticks.push(value);
    }
    return ticks.reverse();
  }, [effectiveMaxCount]);
  
  const CHART_HEIGHT = 350;
  const BAR_WIDTH = 60;
  const BAR_GAP = 20;
  const Y_AXIS_WIDTH = 60;
  
  return (
    <div className="bar-plot-v2">
      <div className="bar-plot-stats-v2">
        <div className="stat-card-v2">
          <div className="stat-info-v2">
            <div className="stat-label-v2">Total Motifs</div>
            <div className="stat-value-v2">{stats.total}</div>
          </div>
        </div>
        <div className="stat-card-v2">
          <div className="stat-info-v2">
            <div className="stat-label-v2">Average</div>
            <div className="stat-value-v2">{stats.avg}</div>
          </div>
        </div>
        <div className="stat-card-v2">
          <div className="stat-info-v2">
            <div className="stat-label-v2">Median</div>
            <div className="stat-value-v2">{stats.median}</div>
          </div>
        </div>
        <div className="stat-card-v2">
          <div className="stat-info-v2">
            <div className="stat-label-v2">Maximum</div>
            <div className="stat-value-v2">{maxCount}</div>
          </div>
        </div>
      </div>
      
      <div className="bar-plot-chart-new">
        <div className="chart-unified-container" style={{ height: `${CHART_HEIGHT}px` }}>
          <div className="y-axis-new" style={{ width: `${Y_AXIS_WIDTH}px`, height: `${CHART_HEIGHT}px` }}>
            <div className="y-axis-label-new">Count</div>
            {yAxisTicks.map((tick, i) => {
              const yPosition = (i / (yAxisTicks.length - 1)) * CHART_HEIGHT;
              return (
                <div 
                  key={i} 
                  className="y-tick-new"
                  style={{ top: `${yPosition}px` }}
                >
                  <span className="tick-line-new"></span>
                  <span className="tick-label-new">{tick}</span>
                </div>
              );
            })}
          </div>
          
          <div className="chart-area-new" style={{ flex: 1, height: `${CHART_HEIGHT}px`, position: 'relative' }}>
            {yAxisTicks.map((tick, i) => {
              const yPosition = (i / (yAxisTicks.length - 1)) * CHART_HEIGHT;
              return (
                <div 
                  key={i} 
                  className="grid-line-new"
                  style={{ top: `${yPosition}px` }}
                ></div>
              );
            })}
            
            {/* Pathogenic threshold line */}
            {pathogenicThreshold !== undefined && pathogenicThreshold !== null && pathogenicThreshold > 0 && (() => {
              const thresholdNum = typeof pathogenicThreshold === 'number' ? pathogenicThreshold : parseFloat(String(pathogenicThreshold));
              if (isNaN(thresholdNum) || thresholdNum <= 0) return null;
              
              // Calculate position based on Y-axis scale (0 to effectiveMaxCount)
              // The Y-axis represents counts from 0 (bottom) to effectiveMaxCount (top)
              // Position threshold at its actual value on the Y-axis
              const bottomPosition = (thresholdNum / effectiveMaxCount) * CHART_HEIGHT;
              
              return (
                <>
                  <div
                    style={{
                      position: 'absolute',
                      left: 0,
                      right: 0,
                      bottom: `${bottomPosition}px`,
                      height: '2px',
                      backgroundColor: '#EF4444',
                      borderTop: '2px dashed #EF4444',
                      zIndex: 10,
                      pointerEvents: 'none'
                    }}
                    title={`Pathogenic Threshold: ${thresholdNum} repeats`}
                  />
                  <div
                    style={{
                      position: 'absolute',
                      left: '8px',
                      bottom: `${bottomPosition - 20}px`,
                      color: '#DC2626',
                      fontWeight: 'bold',
                      fontSize: '16px',
                      zIndex: 11,
                      pointerEvents: 'none',
                      backgroundColor: 'rgba(255, 255, 255, 0.9)',
                      padding: '2px 6px',
                      borderRadius: '4px'
                    }}
                  >
                    <Icon name="warning" /> Pathogenic Threshold
                  </div>
                </>
              );
            })()}
            
            <div className="bars-container-new" style={{ paddingLeft: '0.5rem' }}>
              {motifCounts.map((item, index) => {
                const barHeight = effectiveMaxCount > 0 ? (item.count / effectiveMaxCount) * CHART_HEIGHT : 0;
                const color = COLOR_PALETTE[index % COLOR_PALETTE.length];
                const leftPosition = index * (BAR_WIDTH + BAR_GAP);
                const exceedsThreshold = pathogenicThreshold && pathogenicThreshold > 0 && item.count >= pathogenicThreshold;
                
                return (
                  <div
                    key={item.sample}
                    className="bar-new"
                    style={{
                      position: 'absolute',
                      left: `${leftPosition}px`,
                      bottom: '0',
                      width: `${BAR_WIDTH}px`,
                      height: `${barHeight}px`,
                      backgroundColor: color,
                      border: exceedsThreshold ? '3px solid #DC2626' : 'none',
                      boxShadow: exceedsThreshold ? '0 0 8px rgba(220, 38, 38, 0.5)' : 'none'
                    }}
                    title={`${item.sample}: ${item.count} motifs${exceedsThreshold ? ' (PATHOGENIC)' : ''}`}
                  >
                    {barHeight > 30 && (
                      <span className="bar-count-new">{item.count}</span>
                    )}
                  </div>
                );
              })}
            </div>
          </div>
        </div>
        
        <div className="x-axis-labels-new">
          <div className="x-axis-labels-container" style={{ paddingLeft: `${Y_AXIS_WIDTH + 0.5}rem` }}>
            {motifCounts.map((item, index) => {
              const leftPosition = index * (BAR_WIDTH + BAR_GAP);
              return (
                <div
                  key={item.sample}
                  className="x-label-new"
                  style={{ 
                    left: `${leftPosition}px`,
                    width: `${BAR_WIDTH}px`
                  }}
                >
                  {item.sample}
                </div>
              );
            })}
          </div>
        </div>
      </div>
    </div>
  );
});
MotifCountBarPlot.displayName = 'MotifCountBarPlot';

export default MotifCountBarPlot;
