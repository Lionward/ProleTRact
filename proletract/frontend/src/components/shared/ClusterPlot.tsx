import React, { memo, useEffect, useMemo, useRef, useState } from 'react';
import Icon from '../Icon';
import '../PopulationComparison.css';
import { maxOf, standardScaler } from '../../lib/clusterStats';
import { useClustering } from '../../lib/statsWorker';

/** k-means clustering of alleles by copy number and/or length (computed in the stats worker). */
interface ClusterPlotProps {
  sequences: Array<{ name: string; sequence: string }>;
  motifIdsList: string[][];
}

const ClusterPlot: React.FC<ClusterPlotProps> = memo(({ sequences, motifIdsList }) => {
  const [clusterBy, setClusterBy] = useState<'Copy Number' | 'Length' | 'Both'>('Both');
  const [numClusters, setNumClusters] = useState<number | null>(null);
  const [userChangedK, setUserChangedK] = useState<boolean>(false);

  const sampleStats = useMemo(() => {
    return sequences
      .map((seq, idx) => {
        const motifIds = motifIdsList[idx] || [];
        const validMotifs = motifIds.filter(id => id && id !== '.' && id !== '');
        const copyNumber = validMotifs.length;
        const length = seq.sequence.length;
        return { sample: seq.name, copyNumber, length };
      })
      .filter(stat => stat.sample !== 'Interruption');
  }, [sequences, motifIdsList]);

  const prevClusterBy = useRef(clusterBy);
  useEffect(() => {
    if (prevClusterBy.current !== clusterBy) {
      setNumClusters(null);
      setUserChangedK(false);
      prevClusterBy.current = clusterBy;
    }
  }, [clusterBy]);

  // k-means and silhouette run in the stats worker for large populations
  const clusterRequest = useMemo(() => {
    if (sampleStats.length < 2) return null;
    const X = clusterBy === 'Both'
      ? standardScaler(sampleStats.map(s => [s.copyNumber, s.length]))
      : sampleStats.map(s => [clusterBy === 'Copy Number' ? s.copyNumber : s.length]);
    return { data: X, k: userChangedK && numClusters !== null ? numClusters : null };
  }, [sampleStats, clusterBy, userChangedK, numClusters]);
  const clustering = useClustering(clusterRequest);
  const suggestedK = clustering?.suggestedK ?? 2;
  const actualK = clustering?.k ?? (userChangedK && numClusters !== null ? numClusters : suggestedK);
  const actualNumClusters = clustering?.actualNumClusters ?? 0;
  const labels = useMemo(() => clustering?.labels ?? [], [clustering]);
  const clusterColors = useMemo(() => {
    const colors = ["#2E86AB", "#A23B72", "#F18F01", "#C73E1D", "#6A994E", "#7209B7", "#4361EE", "#4CC9F0"];
    const out: { [key: number]: string } = {};
    Array.from(new Set(labels)).sort((x, y) => x - y).forEach((c, i) => { out[c] = colors[i % colors.length]; });
    return out;
  }, [labels]);

  const isCurrentSample = (sampleName: string): boolean => {
    return sampleName === 'Ref' || sampleName === 'Current Sample' ||
           sampleName.startsWith('Allel') || sampleName.startsWith('Allele');
  };

  const maxCopyNumber = maxOf(sampleStats.map(s => s.copyNumber), 1);
  const maxLength = maxOf(sampleStats.map(s => s.length), 1);

  if (sampleStats.length < 2) {
    return <div className="info-message">Need at least 2 samples for clustering.</div>;
  }

  return (
    <div className="cluster-plot-container">
      <div className="cluster-plot-controls">
        <div className="cluster-control-group">
          <label>Cluster by:</label>
          <div className="cluster-radio-group">
            <label>
              <input type="radio" value="Copy Number" checked={clusterBy === 'Copy Number'} onChange={(e) => setClusterBy(e.target.value as 'Copy Number')} />
              Copy Number
            </label>
            <label>
              <input type="radio" value="Length" checked={clusterBy === 'Length'} onChange={(e) => setClusterBy(e.target.value as 'Length')} />
              Length
            </label>
            <label>
              <input type="radio" value="Both" checked={clusterBy === 'Both'} onChange={(e) => setClusterBy(e.target.value as 'Both')} />
              Both
            </label>
          </div>
        </div>
        <div className="cluster-control-group">
          <label htmlFor="num-clusters">
            Number of Clusters (K):
            <span className="cluster-suggested">(Suggested: {suggestedK})</span>
            {actualNumClusters > 0 && actualNumClusters < actualK && (
              <span className="cluster-warning" title={`Only ${actualNumClusters} clusters were created (some clusters were empty)`}>
                <Icon name="warning" /> Actual: {actualNumClusters}
              </span>
            )}
          </label>
          <input
            id="num-clusters"
            type="number"
            min={2}
            max={Math.min(8, sampleStats.length)}
            value={actualK}
            onChange={(e) => {
              const val = parseInt(e.target.value);
              if (!isNaN(val) && val >= 2 && val <= Math.min(8, sampleStats.length)) {
                setNumClusters(val);
                setUserChangedK(true);
              }
            }}
            onBlur={(e) => {
              const val = parseInt(e.target.value);
              if (isNaN(val) || val < 2) { setNumClusters(2); setUserChangedK(true); }
              else if (val > Math.min(8, sampleStats.length)) { setNumClusters(Math.min(8, sampleStats.length)); setUserChangedK(true); }
            }}
            title="Choose number of clusters. Current cluster number is calculated using silhouette score."
          />
        </div>
      </div>
      <div className="cluster-plot-scatter">
        <div className="cluster-plot-axis-labels">
          <div className="y-axis-label">{clusterBy === 'Both' ? 'Copy Number' : clusterBy}</div>
          <div className="cluster-plot-area">
            {sampleStats.map((stat, idx) => {
              const clusterLabel = labels[idx] || 0;
              const color = clusterColors[clusterLabel] || '#9ca3af';
              const isCurrent = isCurrentSample(stat.sample);
              let xPercent: number, yPercent: number;
              if (clusterBy === 'Both') {
                xPercent = (stat.length / maxLength) * 100;
                yPercent = 100 - (stat.copyNumber / maxCopyNumber) * 100;
              } else if (clusterBy === 'Copy Number') {
                xPercent = (stat.copyNumber / maxCopyNumber) * 100;
                yPercent = 50;
              } else {
                xPercent = (stat.length / maxLength) * 100;
                yPercent = 50;
              }
              return (
                <div
                  key={stat.sample}
                  className={`cluster-plot-point ${isCurrent ? 'current-sample' : ''}`}
                  style={{
                    left: `${xPercent}%`,
                    bottom: `${yPercent}%`,
                    backgroundColor: color,
                    borderColor: isCurrent ? '#dc2626' : color,
                    borderWidth: isCurrent ? '3px' : '2px'
                  }}
                  title={`${stat.sample}: Cluster=${clusterLabel}, Copy Number=${stat.copyNumber}, Length=${stat.length}bp`}
                >
                  <span className="cluster-point-label">{stat.sample}</span>
                  {clusterLabel > 0 && <span className="cluster-number-badge">{clusterLabel}</span>}
                </div>
              );
            })}
            <div className="cluster-grid-lines">
              {[0, 25, 50, 75, 100].map(percent => (
                <React.Fragment key={percent}>
                  <div className="grid-line-vertical" style={{ left: `${percent}%` }} />
                  {clusterBy === 'Both' && <div className="grid-line-horizontal" style={{ bottom: `${percent}%` }} />}
                </React.Fragment>
              ))}
            </div>
          </div>
          <div className="x-axis-label">{clusterBy === 'Both' ? 'Length (bp)' : clusterBy}</div>
        </div>
      </div>
      <div className="cluster-plot-legend">
        <div className="legend-clusters">
          <h4>Clusters</h4>
          <div className="cluster-legend-items">
            {Object.entries(clusterColors).map(([cluster, color]) => (
              <div key={cluster} className="cluster-legend-item">
                <span className="cluster-legend-color" style={{ backgroundColor: color }} />
                <span>Cluster {cluster}</span>
              </div>
            ))}
          </div>
        </div>
        <div className="legend-note">
          <span className="legend-current-marker" /> = Current Sample / Reference
        </div>
      </div>
    </div>
  );
});
ClusterPlot.displayName = 'ClusterPlot';

export default ClusterPlot;
