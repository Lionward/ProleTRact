import React, { memo, useMemo } from 'react';
import '../PopulationComparison.css';
import { AlleleInterpretation, CATEGORY_COLOR, CATEGORY_LABEL, isNotable } from '../../lib/interpretation';
import { COLOR_PALETTE, PlotRecord, combinedPlotCache, parseMotifRange } from '../../lib/plotData';

/**
 * Motif stack plot with a per-motif count heatmap on the same rows, used by
 * the population comparison and the cohort view.
 */
interface CombinedStackHeatmapProps {
  record: PlotRecord;
  sequences: Array<{ name: string; sequence: string }>;
  spanList: string[];
  motifIdsList: string[][];
  sortedSamples: string[];
  pathogenicThreshold?: number; // pathogenic_min in disease-motif units
  diseaseMotifLength?: number;
  alleleInterp?: Map<string, AlleleInterpretation>;
  /** How a notable allele is marked: a coloured row frame (cohort) or a chip after the bar (population). */
  flagStyle?: 'frame' | 'chip';
}

const CombinedStackHeatmap: React.FC<CombinedStackHeatmapProps> = memo(({ 
  record, 
  sequences, 
  spanList, 
  motifIdsList, 
  sortedSamples,
  pathogenicThreshold,
  diseaseMotifLength,
  alleleInterp,
  flagStyle = 'frame',
}) => {
  const plotCacheKey = useMemo(() => {
    if (!sequences || sequences.length === 0) {
      return null; // Don't create cache key if no sequences
    }
    const seqKey = sequences.map(s => s.name).join(',');
    const spanKey = spanList.join('|');
    const motifKey = motifIdsList.map(m => m.join('_')).join('|');
    return `${record.id}:${seqKey}:${spanKey}:${motifKey}`;
  }, [record.id, sequences, spanList, motifIdsList]);
  
  const plotData = useMemo(() => {
    // Don't compute plot data if we don't have sequences
    if (!sequences || sequences.length === 0) {
      return null;
    }
    
    if (plotCacheKey) {
      const cached = combinedPlotCache.get(plotCacheKey);
      if (cached) {
        return cached;
      }
    }
    
    
    const stackData: Array<{
      sample: string;
      start: number;
      end: number;
      motif: string;
      motifIndex: number;
      length: number;
    }> = [];
    
    for (let seqIdx = 0; seqIdx < sequences.length; seqIdx++) {
      const seq = sequences[seqIdx];
      const span = spanList[seqIdx] || '';
      const motifIds = motifIdsList[seqIdx] || [];
      const ranges = parseMotifRange(span);
      
      if (ranges.length === 0 && (!seq.sequence || seq.sequence.length === 0)) {
        stackData.push({
          sample: seq.name,
          start: 0,
          end: 0,
          motif: 'Interruption',
          motifIndex: -1,
          length: 0
        });
        continue;
      }
      
      let previousEnd = 0;
      for (let rangeIdx = 0; rangeIdx < ranges.length; rangeIdx++) {
        const [start, end] = ranges[rangeIdx];
        
        if (start > previousEnd) {
          stackData.push({
            sample: seq.name,
            start: previousEnd,
            end: start,
            motif: 'Interruption',
            motifIndex: -1,
            length: start - previousEnd
          });
        }
        
        const motifId = parseInt(motifIds[rangeIdx] || '0');
        const motifName = (record.motifs && record.motifs.length > 0 && record.motifs[motifId]) 
          ? record.motifs[motifId] 
          : 'Unknown';
        stackData.push({
          sample: seq.name,
          start: start,
          end: end + 1,
          motif: motifName,
          motifIndex: motifId,
          length: end + 1 - start
        });
        
        previousEnd = end + 1;
      }
      
      if (seq.sequence && seq.sequence.length > 0) {
        if (previousEnd < seq.sequence.length) {
          stackData.push({
            sample: seq.name,
            start: previousEnd,
            end: seq.sequence.length,
            motif: 'Interruption',
            motifIndex: -1,
            length: seq.sequence.length - previousEnd
          });
        }
      } else if (ranges.length === 0) {
        stackData.push({
          sample: seq.name,
          start: 0,
          end: 0,
          motif: 'Interruption',
          motifIndex: -1,
          length: 0
        });
      }
    }
    
    const heatData: Array<{ sample: string; motif: string; count: number }> = [];
    
    for (let seqIdx = 0; seqIdx < sequences.length; seqIdx++) {
      const seq = sequences[seqIdx];
      const motifIds = motifIdsList[seqIdx] || [];
      const motifCounts: { [motif: string]: number } = {};
      
      for (let i = 0; i < motifIds.length; i++) {
        const motifId = motifIds[i];
        if (motifId && motifId !== '.' && motifId !== '') {
          const motifIdx = parseInt(motifId);
          if (!isNaN(motifIdx) && motifIdx >= 0 && motifIdx < record.motifs.length) {
            const motifName = record.motifs[motifIdx];
            motifCounts[motifName] = (motifCounts[motifName] || 0) + 1;
          }
        }
      }
      
      for (const [motif, count] of Object.entries(motifCounts)) {
        heatData.push({ sample: seq.name, motif, count });
      }
    }
  
    const motifTotalsMap = new Map<string, number>();
    for (const d of heatData) {
      motifTotalsMap.set(d.motif, (motifTotalsMap.get(d.motif) || 0) + d.count);
    }
    
    const motifTotals = Array.from(motifTotalsMap.entries())
      .map(([motif, total]) => ({ motif, total }))
      .sort((a, b) => b.total - a.total);
    const sortedMots = motifTotals.map(m => m.motif);
    
    const uniqueStackMotifsSet = new Set<string>();
    for (const d of stackData) {
      if (d.motif !== 'Interruption') {
        uniqueStackMotifsSet.add(d.motif);
      }
    }
    const uniqueStackMotifs = Array.from(uniqueStackMotifsSet);
    const colorMap: { [key: string]: string } = {};
    for (let idx = 0; idx < uniqueStackMotifs.length; idx++) {
      const motif = uniqueStackMotifs[idx];
      const motifIdx = record.motifs.indexOf(motif);
      if (motifIdx >= 0) {
        colorMap[motif] = COLOR_PALETTE[motifIdx % COLOR_PALETTE.length];
      } else {
        colorMap[motif] = COLOR_PALETTE[idx % COLOR_PALETTE.length];
      }
    }
    colorMap['Interruption'] = '#ef4444';
    
    // Calculate maxLen from actual sequence lengths, not from stackData (which is based on SP ranges)
    let maxLen = 1;
    for (const seq of sequences) {
      if (seq.sequence && seq.sequence.length > maxLen) {
        maxLen = seq.sequence.length;
      }
    }
    
    let maxCnt = 1;
    for (const d of heatData) {
      if (d.count > maxCnt) maxCnt = d.count;
    }
    
    const sampleDataMap: { [sample: string]: Array<{
      start: number;
      end: number;
      motif: string;
      motifIndex: number;
      length: number;
    }> } = {};
    
    for (const sample of sortedSamples) {
      sampleDataMap[sample] = [];
    }
    
    for (const item of stackData) {
      if (sampleDataMap[item.sample]) {
        sampleDataMap[item.sample].push(item);
      }
    }
    
    for (const sample of sortedSamples) {
      sampleDataMap[sample].sort((a, b) => a.start - b.start);
    }
    
    const result = {
      motifData: stackData,
      heatmapData: heatData,
      motifColorMap: colorMap,
      maxLength: maxLen,
      maxCount: maxCnt,
      sortedMotifs: sortedMots,
      sampleDataMap: sampleDataMap
    };
    
    if (plotCacheKey) {
      combinedPlotCache.set(plotCacheKey, result);
      
      if (combinedPlotCache.size > 50) {
        const firstKey = combinedPlotCache.keys().next().value;
        if (firstKey) {
          combinedPlotCache.delete(firstKey);
        }
      }
    }
    
    return result;
  }, [sequences, spanList, motifIdsList, record.motifs, plotCacheKey, sortedSamples]);
  
  const { motifData = [], heatmapData = [], motifColorMap = {}, maxLength = 1, maxCount = 1, sortedMotifs = [], sampleDataMap = {} } = plotData || {};
  
  const heatmapDataMap = useMemo(() => {
    const map: { [key: string]: number } = {};
    heatmapData.forEach(d => {
      map[`${d.sample}_${d.motif}`] = d.count;
    });
    return map;
  }, [heatmapData]);
  
  const getHeatmapColor = useMemo(() => {
    return (count: number) => {
      const intensity = count / maxCount;
      if (intensity < 0.33) {
        const t = intensity / 0.33;
        const r = Math.round(255 - t * 100);
        const g = Math.round(200 - t * 150);
        const b = Math.round(220 - t * 50);
        return `rgb(${r}, ${g}, ${b})`;
      } else if (intensity < 0.66) {
        const t = (intensity - 0.33) / 0.33;
        const r = Math.round(155 - t * 80);
        const g = Math.round(50 + t * 30);
        const b = Math.round(170 + t * 50);
        return `rgb(${r}, ${g}, ${b})`;
      } else {
        const t = (intensity - 0.66) / 0.34;
        const r = Math.round(75 - t * 30);
        const g = Math.round(80 + t * 20);
        const b = Math.round(220 + t * 35);
        return `rgb(${r}, ${g}, ${b})`;
      }
    };
  }, [maxCount]);
  
  const uniqueMotifsForLegend = useMemo(() => {
    const uniqueMotifs = new Set<string>();
    for (const d of motifData) {
      if (d.motif !== 'Interruption') {
        uniqueMotifs.add(d.motif);
      }
    }
    return Array.from(uniqueMotifs);
  }, [motifData]);
  
  // Early return if we don't have the required data - check sequences first
  if (!sequences || sequences.length === 0) {
    return (
      <div className="info-message">
        <p>No sequences available to display</p>
      </div>
    );
  }
  
  if (!sortedSamples || sortedSamples.length === 0) {
    return (
      <div className="info-message">
        <p>No samples available to display</p>
      </div>
    );
  }
  
  if (!plotData) {
    return (
      <div className="info-message">
        <p>Computing plot data...</p>
      </div>
    );
  }
  
  return (
    <div className="combined-stack-heatmap">
      <div className="combined-legend">
        <div className="legend-section">
          <div className="legend-title">Motifs:</div>
          <div className="legend-items-scrollable">
            {uniqueMotifsForLegend.map(motif => (
              <div key={motif} className="legend-item-compact">
                <span className="legend-color-compact" style={{ backgroundColor: motifColorMap[motif] }} />
                <span className="legend-text-compact" title={motif}>
                  {motif.length > 12 ? motif.substring(0, 12) + '...' : motif}
                </span>
              </div>
            ))}
            <div className="legend-item-compact">
              <span className="legend-color-compact" style={{ backgroundColor: '#ef4444' }} />
              <span className="legend-text-compact">Interruption</span>
            </div>
          </div>
        </div>
      </div>

      <div className="combined-header">
        <div className="combined-sample-label-header">Sample</div>
        <div className="combined-heatmap-header">
          <div className="heatmap-count-legend">
            <div className="legend-title">Heatmap Count:</div>
            <div className="legend-gradient">
              <span>0</span>
              <div className="gradient-bar" />
              <span>{maxCount}</span>
            </div>
          </div>
        </div>
        <div className="combined-stack-header">Sequence Length</div>
      </div>
      <div className="combined-body">
        {sortedSamples.map(sample => {
          const sampleStackData = sampleDataMap[sample] || [];
          // Use actual sequence length instead of calculating from stack data (which only includes motif spans)
          const sequenceIdx = sequences.findIndex(s => s.name === sample);
          const actualSequenceLength = sequenceIdx >= 0 && sequences[sequenceIdx] ? sequences[sequenceIdx].sequence.length : 0;
          // Calculate displayed length from stack data for visualization scaling
          let displayedLength = 0;
          for (const d of sampleStackData) {
            if (d.end > displayedLength) displayedLength = d.end;
          }
          // Use actual sequence length if available, otherwise fall back to displayed length
          const totalLength = actualSequenceLength > 0 ? actualSequenceLength : (displayedLength > 0 ? displayedLength : 1);
          
          // Allele category from the interpretation engine (motif-aware units)
          const interp = alleleInterp?.get(sample);
          const flagColor = interp && isNotable(interp.category) ? CATEGORY_COLOR[interp.category] : undefined;
          const exceedsThreshold = flagStyle === 'frame' && !!flagColor;

          return (
            <div 
              key={sample} 
              className={`combined-row ${sample === 'Ref' || sample.startsWith('Allel') ? 'current-sample-row' : ''} ${exceedsThreshold ? 'pathogenic-row' : ''}`}
              style={exceedsThreshold ? {
                border: `3px solid ${flagColor}`,
                borderRadius: '4px',
                boxShadow: `0 0 8px ${flagColor}66`
              } : {}}
              title={interp && interp.units != null ? `${sample}: ${interp.units} ${interp.disease_motif || ''} units (${CATEGORY_LABEL[interp.category] || interp.category})` : undefined}
            >
              <div className="combined-sample-label">{sample}</div>
              <div className="combined-heatmap-cells-wrapper">
                <div className="combined-heatmap-cells">
                  {sortedMotifs.map(motif => {
                    const count = heatmapDataMap[`${sample}_${motif}`] || 0;
                    const color = getHeatmapColor(count);
                    return (
                      <div
                        key={`${sample}_${motif}`}
                        className="heatmap-cell"
                        style={{
                          backgroundColor: count > 0 ? color : '#f3f4f6',
                          opacity: count > 0 ? 1 : 0.6
                        }}
                        title={`${sample} - ${motif}: ${count}`}
                      >
                      </div>
                    );
                  })}
                </div>
              </div>
              <div className="combined-stack-bars-container" style={{ position: 'relative' }}>
                {/* Pathogenic threshold line */}
                {pathogenicThreshold !== undefined && pathogenicThreshold !== null && pathogenicThreshold > 0 && (() => {
                  const thresholdNum = typeof pathogenicThreshold === 'number' ? pathogenicThreshold : parseFloat(String(pathogenicThreshold));
                  if (isNaN(thresholdNum) || thresholdNum <= 0) return null;
                  
                  const avgMotifLength = diseaseMotifLength || (record.motifs.length > 0 ? record.motifs[0].length : 1);
                  const pathogenicThresholdLength = thresholdNum * avgMotifLength;
                  const isOutsideRange = pathogenicThresholdLength > maxLength;
                  const thresholdPercent = isOutsideRange 
                    ? 100 // Show at right edge if outside range
                    : (pathogenicThresholdLength / maxLength) * 100;
                  
                  return (
                    <div
                      style={{
                        position: 'absolute',
                        left: `${thresholdPercent}%`,
                        top: 0,
                        bottom: 0,
                        width: '2px',
                        backgroundColor: '#EF4444',
                        borderLeft: isOutsideRange ? '2px solid #EF4444' : '2px dashed #EF4444',
                        zIndex: 10,
                        pointerEvents: 'none',
                        opacity: isOutsideRange ? 0.5 : 1
                      }}
                      title={`Pathogenic minimum: ${thresholdNum} units (~${pathogenicThresholdLength} bp of pure repeat)${isOutsideRange ? ' (beyond visible range)' : ''}. Row frames use motif-aware counts.`}
                    />
                  );
                })()}
                {/* Allele category chip after the bar (population view) */}
                {flagStyle === 'chip' && interp && isNotable(interp.category) && (
                  <div
                    className="category-chip"
                    style={{
                      position: 'absolute', top: '50%', transform: 'translateY(-50%)', zIndex: 11,
                      background: CATEGORY_COLOR[interp.category], whiteSpace: 'nowrap',
                      // after the bar when there is room, otherwise inside its right end so it is never clipped
                      ...(totalLength / maxLength > 0.7
                        ? { right: `${100 - (totalLength / maxLength) * 100}%`, marginRight: '6px',
                            boxShadow: '0 0 0 2px rgba(255,255,255,0.9)' }
                        : { left: `${(totalLength / maxLength) * 100}%`, marginLeft: '8px' }),
                    }}
                    title={`${interp.units} ${interp.disease_motif || ''} units${interp.note ? ` — ${interp.note}` : ''}`}
                  >
                    {CATEGORY_LABEL[interp.category]} · {interp.units}
                  </div>
                )}
                <div className="combined-stack-bars" style={{ width: `${Math.max((totalLength / maxLength) * 100, 0)}%` }}>
                  {sampleStackData.length > 0 ? sampleStackData.map((segment, idx) => {
                    const widthPercent = totalLength > 0 ? (segment.length / totalLength) * 100 : 0;
                    const color = motifColorMap[segment.motif] || '#9ca3af';
                    return (
                      <div
                        key={idx}
                        className="stack-plot-segment"
                        style={{
                          width: `${widthPercent}%`,
                          backgroundColor: color,
                          borderRight: idx < sampleStackData.length - 1 ? '1px solid rgba(0,0,0,0.1)' : 'none'
                        }}
                        title={`${segment.motif}: ${segment.start}-${segment.end} (${segment.length}bp)`}
                      />
                    );
                  }) : (
                    <div 
                      className="stack-plot-segment"
                      style={{
                        width: '100%',
                        backgroundColor: '#f3f4f6',
                        opacity: 0.5
                      }}
                      title="No data"
                    />
                  )}
                </div>
              </div>
              <div className="combined-length-label">{totalLength > 0 ? `${totalLength}bp` : '0bp'}</div>
            </div>
          );
        })}
      </div>
      
      <div className="combined-footer">
        <div className="combined-sample-label-footer"></div>
        <div className="combined-heatmap-footer-wrapper">
          <div className="combined-heatmap-footer">
            {sortedMotifs.map(motif => (
              <div key={motif} className="heatmap-motif-footer" title={motif}>
                <span>{motif.length > 6 ? motif.substring(0, 6) + '...' : motif}</span>
              </div>
            ))}
          </div>
        </div>
        <div className="combined-stack-footer"></div>
      </div>
    </div>
  );
});
CombinedStackHeatmap.displayName = 'CombinedStackHeatmap';

export default CombinedStackHeatmap;
