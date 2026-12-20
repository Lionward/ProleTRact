import React, { useState } from 'react';
import { usePopulationCoverage } from '../lib/populationCoverage';
import './PopulationCoverageNote.css';

interface Props {
  folder: string;
  vcfPath: string;
  region: string;
  onRegionSelect?: (region: string) => void;
}

/**
 * Shown instead of a bare "no data" message: says why the population has no
 * record here (it does not genotype this locus) and offers the loci that the
 * population and the sample have in common.
 */
const PopulationCoverageNote: React.FC<Props> = ({ folder, vcfPath, region, onRegionSelect }) => {
  const { coverage, error, loading } = usePopulationCoverage(folder, vcfPath);
  const [showAll, setShowAll] = useState(false);
  const folderName = folder.split('/').filter(Boolean).pop() || folder;

  return (
    <div className="pop-coverage-note">
      <h4>The population does not genotype {region}</h4>
      {loading && <p className="muted">Checking which of your loci the population covers…</p>}
      {error && <p className="muted">Could not check population coverage: {error}</p>}
      {coverage && (
        <>
          <p>
            <strong>{folderName}</strong> has {coverage.population_files} VCF files with{' '}
            {coverage.population_loci.toLocaleString()} loci
            {coverage.population_chromosomes.length <= 3 && ` (on ${coverage.population_chromosomes.join(', ')} only)`}.
            It shares <strong>{coverage.shared_count}</strong> of the {coverage.sample_loci.toLocaleString()} loci in your VCF.
          </p>
          {coverage.shared_count === 0 && coverage.population_span && Object.keys(coverage.population_span).length <= 3 && (
            <p>
              Population loci lie at{' '}
              {Object.entries(coverage.population_span).map(([c, [a, b]]) => `${c}:${a.toLocaleString()}–${b.toLocaleString()}`).join(', ')}.
              {coverage.nearest_gap_bp != null && ` The closest one is ${coverage.nearest_gap_bp.toLocaleString()} bp from any of your loci.`}
            </p>
          )}
          {coverage.shared_count === 0 && (coverage.near_miss_count ?? 0) === 0 && (
            <p className="muted">
              No population locus lies within {coverage.near_miss_bp ?? 10} bp of one of yours, so this is a different set of loci,
              not a 0-/1-based coordinate offset.
            </p>
          )}
          {(coverage.near_miss_count ?? 0) > 0 && (
            <p className="pop-coverage-warn">
              {coverage.near_miss_count} of your loci have a population locus within {coverage.near_miss_bp ?? 10} bp but no overlap.
              The two VCFs may use different coordinates (0- vs 1-based, or a TandemTwister version before v0.4.0).
            </p>
          )}
          {coverage.population_tt_version && coverage.sample_tt_version
            && coverage.population_tt_version !== coverage.sample_tt_version && (
            <p className="pop-coverage-warn">
              Different TandemTwister versions: population {coverage.population_tt_version}, sample {coverage.sample_tt_version}.
              Loci are matched by repeat interval, but catalogs may differ between versions.
            </p>
          )}
          {coverage.shared_count === 0 ? (
            <p className="muted">
              Load a population genotyped on the same catalog as this sample (the same TandemTwister region BED)
              to compare alleles. The gnomAD reference background above still applies at catalog loci.
            </p>
          ) : (
            <>
              <p className="muted">Loci you can compare:</p>
              <div className="pop-coverage-list">
                {(showAll ? coverage.shared : coverage.shared.slice(0, 24)).map(s => (
                  <button key={s.region} type="button" className="pop-coverage-chip"
                    onClick={() => onRegionSelect?.(s.region)} title={s.region}>
                    {s.gene || s.region}
                  </button>
                ))}
                {!showAll && coverage.shared.length > 24 && (
                  <button type="button" className="pop-coverage-more" onClick={() => setShowAll(true)}>
                    +{coverage.shared.length - 24} more
                  </button>
                )}
              </div>
            </>
          )}
        </>
      )}
    </div>
  );
};

export default PopulationCoverageNote;
