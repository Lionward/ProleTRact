import React, { memo } from 'react';
import '../PopulationComparison.css';
import { isPopulationRow, zygosity } from '../../lib/plotData';

/** Genotype frequencies of the population with the current sample's genotype highlighted. */
interface GenotypeComparisonMatrixProps {
  genotypes: { [sample: string]: string };
}

const GenotypeComparisonMatrix: React.FC<GenotypeComparisonMatrixProps> = memo(({ genotypes }) => {
  // Group genotypes
  const genotypeGroups: { [gt: string]: string[] } = {};
  for (const [sample, gt] of Object.entries(genotypes)) {
    if (!genotypeGroups[gt]) {
      genotypeGroups[gt] = [];
    }
    genotypeGroups[gt].push(sample);
  }
  
  // Sort groups by genotype
  const sortedGroups = Object.entries(genotypeGroups).sort(([a], [b]) => a.localeCompare(b));
  
  // Get genotype info
  const getGenotypeInfo = (gt: string) => {
    if (gt === '0/0') return { description: 'Homozygous Reference', color: '#10b981', bgColor: '#d1fae5' };
    if (gt === '0/1') return { description: 'Heterozygous', color: '#f59e0b', bgColor: '#fef3c7' };
    if (gt === '1/1') return { description: 'Homozygous Alternate', color: '#f97316', bgColor: '#ffedd5' };
    if (gt === '1/2') return { description: 'Heterozygous Alternate', color: '#ef4444', bgColor: '#fee2e2' };
    return { description: 'Unknown', color: '#6b7280', bgColor: '#f3f4f6' };
  };
  
  // Calculate summary stats
  // Counts are over population samples (not Ref / current sample) and count
  // samples, not genotype categories.
  const popEntries = Object.entries(genotypes).filter(([sample]) => isPopulationRow(sample));
  const totalSamples = popEntries.length;
  const uniqueGenotypes = new Set(popEntries.map(([, gt]) => gt)).size;
  const homozygous = popEntries.filter(([, gt]) => zygosity(gt) === 'hom').length;
  const heterozygous = popEntries.filter(([, gt]) => zygosity(gt) === 'het').length;
  const missing = popEntries.filter(([, gt]) => zygosity(gt) === 'missing').length;
  
  return (
    <div className="genotype-matrix">
      {/* Summary Statistics */}
      <div className="genotype-summary">
        <div className="summary-item">
          <span className="summary-label">Total Samples</span>
          <span className="summary-value">{totalSamples}</span>
        </div>
        <div className="summary-item">
          <span className="summary-label">Unique Genotypes</span>
          <span className="summary-value">{uniqueGenotypes}</span>
        </div>
        <div className="summary-item">
          <span className="summary-label">Homozygous</span>
          <span className="summary-value">{homozygous}</span>
        </div>
        <div className="summary-item">
          <span className="summary-label">Heterozygous</span>
          <span className="summary-value">{heterozygous}</span>
        </div>
        <div className="summary-item">
          <span className="summary-label">Missing</span>
          <span className="summary-value">{missing}</span>
        </div>
      </div>
      
      {/* Grouped View */}
      <div className="genotype-groups">
        {sortedGroups.map(([gt, samples]) => {
          const info = getGenotypeInfo(gt);
          return (
            <div key={gt} className="genotype-group">
              <div className="genotype-group-header">
                <span className="genotype-icon" style={{ width: 10, height: 10, borderRadius: '50%', background: info.color }} />
                <span className="genotype-value">{gt}</span>
                <span className="genotype-description">- {info.description}</span>
                <span className="genotype-count">({samples.length} samples)</span>
              </div>
              <div className="genotype-samples-tags">
                {samples.map(sample => (
                  <span 
                    key={sample} 
                    className="genotype-tag"
                    data-genotype={gt}
                    style={{ 
                      borderColor: info.color,
                      backgroundColor: info.bgColor,
                      color: info.color
                    }}
                    title={`${sample} - ${gt} (${info.description})`}
                  >
                    {sample}
                  </span>
                ))}
              </div>
            </div>
          );
        })}
      </div>
    </div>
  );
});
GenotypeComparisonMatrix.displayName = 'GenotypeComparisonMatrix';

export default GenotypeComparisonMatrix;
