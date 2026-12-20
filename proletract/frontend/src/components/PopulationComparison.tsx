import React, { useState, useEffect, useMemo, memo, useRef, useCallback } from 'react';
import axios from 'axios';
import './PopulationComparison.css';
import ExportMenu from './ExportMenu';
import LocusCohortView, { CohortAllele, FocalAllele } from './LocusCohortView';
import { exportToFASTA, generateFilename } from '../utils/exportUtils';
import {
  Interpretation, buildAlleleInterpMap, shortMotif,
} from '../lib/interpretation';

import { API_BASE } from '../lib/api';
import CombinedStackHeatmap from './shared/CombinedStackHeatmap';
import PopulationCoverageNote from './PopulationCoverageNote';
import { COLOR_PALETTE, PlotRecord as Record, combinedPlotCache, computeDiploidGenotype, parseMotifRange } from '../lib/plotData';


// Cache for processed data by region
const processedDataCache = new Map<string, {
  genotypeComparisonData: { [sample: string]: string };
  sequencesData: { sequences: Array<{ name: string; sequence: string }>; spanList: string[]; motifIdsList: string[][]; sortedSamples: string[] };
  populationRecords: { [key: string]: PopulationRecord };
}>();

interface PopulationRecord {
  chr: string;
  pos: number;
  stop: number;
  motifs: string[];
  motif_ids_h?: string[];  // For assembly/single-haplotype records
  motif_ids_h1?: string[]; // For diploid records
  motif_ids_h2?: string[];  // For diploid records
  motif_ids_ref: string[];
  ref_CN: number;
  CN_H?: number;  // For assembly/single-haplotype records
  CN_H1?: string | null;  // For diploid records
  CN_H2?: string | null;  // For diploid records
  spans: string | string[];
  ref_allele: string;
  alt_allele?: string;  // For assembly/single-haplotype records
  alt_allele1?: string; // For diploid records
  alt_allele2?: string;  // For diploid records
  gt: string;  // Can be "0", "1" (single-allele) or "0/0", "0/1", "1/1" (diploid)
  id: string;
  // Additional fields for haplotype-specific files
  original_sample_name?: string;
  base_sample_name?: string;
  haplotype?: string;
}


interface LocusStatsLite {
  n_samples: number;
  excluded_sample?: string | null;
  alleles: CohortAllele[];
  carriers?: React.ComponentProps<typeof LocusCohortView>['carriers'];
  outliers?: React.ComponentProps<typeof LocusCohortView>['outliers'];
  outlier_rule?: string;
  interruptions?: React.ComponentProps<typeof LocusCohortView>['interruptions'];
}

interface PopulationComparisonProps {
  record: Record;
  region: string;
  publicVcfFolder?: string;
  /** Interpretation of the current sample (from /api/vcf/region). */
  interpretation?: Interpretation | null;
  /** The loaded sample VCF (used to explain missing population coverage). */
  vcfPath?: string;
  onRegionSelect?: (region: string) => void;
}

const PopulationComparison: React.FC<PopulationComparisonProps> = ({ record, region, publicVcfFolder, interpretation, vcfPath, onRegionSelect }) => {
  const [populationRecords, setPopulationRecords] = useState<{ [key: string]: PopulationRecord }>({});
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  // Search and filter state
  const [searchQuery, setSearchQuery] = useState('');
  
  // Sort state
  const sortBy = 'length' as 'length' | 'motifCount' | 'name' | 'genotype';
  const sortDirection = 'desc' as 'asc' | 'desc';

  // Create cache key
  const cacheKey = useMemo(() => {
    if (!publicVcfFolder || !region) return null;
    return `${publicVcfFolder}:${region}:${record.id}`;
  }, [publicVcfFolder, region, record.id]);

  // Try to get cached data immediately - this makes switching instant
  const cachedData = useMemo(() => {
    if (!cacheKey) return null;
    return processedDataCache.get(cacheKey) || null;
  }, [cacheKey]);

  // Use cached data if available, otherwise use state
  const effectivePopulationRecords = useMemo(() => {
    if (cachedData && Object.keys(cachedData.populationRecords).length > 0) {
      return cachedData.populationRecords;
    }
    return populationRecords;
  }, [cachedData, populationRecords]);

  // Process population records and create genotype comparison data
  // Must be called before any early returns (React Hooks rules)
  const genotypeComparisonData = useMemo(() => {
    if (!publicVcfFolder) return {};
    
    // Check cache first - instant return
    if (cachedData && Object.keys(cachedData.genotypeComparisonData).length > 0) {
      return cachedData.genotypeComparisonData;
    }
    
    if (Object.keys(effectivePopulationRecords).length === 0) {
      return {};
    }
    
    const data = computeGenotypeComparison(record, effectivePopulationRecords);
    
    // Cache the result
    if (cacheKey) {
      const cached = processedDataCache.get(cacheKey);
      if (cached) {
        cached.genotypeComparisonData = data;
      } else {
        processedDataCache.set(cacheKey, {
          genotypeComparisonData: data,
          sequencesData: { sequences: [], spanList: [], motifIdsList: [], sortedSamples: [] },
          populationRecords: effectivePopulationRecords
        });
      }
    }
    
    return data;
  }, [record, effectivePopulationRecords, publicVcfFolder, cacheKey, cachedData]);

  // Create sequences data for stack plot and bar plot
  // Must be called before any early returns (React Hooks rules)
  const sequencesData = useMemo(() => {
    if (!publicVcfFolder) {
      return { sequences: [], spanList: [], motifIdsList: [], sortedSamples: [] };
    }
    
    // Check cache first - instant return
    if (cachedData && cachedData.sequencesData.sortedSamples.length > 0) {
      return cachedData.sequencesData;
    }
    
    if (Object.keys(effectivePopulationRecords).length === 0) {
      return { sequences: [], spanList: [], motifIdsList: [], sortedSamples: [] };
    }
    
    const data = createSequencesData(record, effectivePopulationRecords);
    
    // Cache the result
    if (cacheKey) {
      const cached = processedDataCache.get(cacheKey);
      if (cached) {
        cached.sequencesData = data;
        cached.populationRecords = effectivePopulationRecords;
      } else {
        processedDataCache.set(cacheKey, {
          genotypeComparisonData: {},
          sequencesData: data,
          populationRecords: effectivePopulationRecords
        });
      }
    }
    
    return data;
  }, [record, effectivePopulationRecords, publicVcfFolder, cacheKey, cachedData]);

  // Memoize sequences data to prevent unnecessary re-renders - MUST be called before any early returns
  const memoizedSequences = useMemo(() => sequencesData.sequences, [sequencesData.sequences]);
  const memoizedSpanList = useMemo(() => sequencesData.spanList, [sequencesData.spanList]);
  const memoizedMotifIdsList = useMemo(() => sequencesData.motifIdsList, [sequencesData.motifIdsList]);
  const memoizedSortedSamples = useMemo(() => sequencesData.sortedSamples, [sequencesData.sortedSamples]);
  
  // Helper functions for sorting
  const getSampleLength = useCallback((sample: string): number => {
    const seqIdx = memoizedSequences.findIndex(s => s.name === sample);
    if (seqIdx === -1) return 0;
    return memoizedSequences[seqIdx].sequence.length;
  }, [memoizedSequences]);
  
  const getMotifCount = useCallback((sample: string): number => {
    const seqIdx = memoizedSequences.findIndex(s => s.name === sample);
    if (seqIdx === -1) return 0;
    const motifIds = memoizedMotifIdsList[seqIdx] || [];
    return motifIds.filter(id => id && id !== '.' && id !== '').length;
  }, [memoizedSequences, memoizedMotifIdsList]);
  
  const getSampleGenotype = useCallback((sample: string): string => {
    let genotype = genotypeComparisonData[sample] || '';
    if (!genotype && (sample.endsWith('_h1') || sample.endsWith('_h2'))) {
      const baseName = sample.slice(0, -3);
      genotype = genotypeComparisonData[baseName] || '';
    }
    return genotype ? String(genotype).trim() : '';
  }, [genotypeComparisonData]);
  
  // Filter samples based on search query and selected genotypes
  const filteredSamples = useMemo(() => (!searchQuery ? memoizedSortedSamples
    : memoizedSortedSamples.filter(sample => sample === 'Ref' || sample.startsWith('Allel')
      || sample.toLowerCase().includes(searchQuery.toLowerCase()))), [memoizedSortedSamples, searchQuery]);
  
  // Sort filtered samples
  const sortedFilteredSamples = useMemo(() => {
    const samples = [...filteredSamples];
    
    // Separate reference/allele samples from population samples
    const refAlleleSamples = samples.filter(s => s === 'Ref' || s.startsWith('Allel'));
    const populationSamples = samples.filter(s => s !== 'Ref' && !s.startsWith('Allel'));
    
    // Sort population samples
    populationSamples.sort((a, b) => {
      let comparison = 0;
      switch(sortBy) {
        case 'length':
          comparison = getSampleLength(a) - getSampleLength(b);
          break;
        case 'motifCount':
          comparison = getMotifCount(a) - getMotifCount(b);
          break;
        case 'genotype':
          comparison = getSampleGenotype(a).localeCompare(getSampleGenotype(b));
          break;
        case 'name':
          comparison = a.localeCompare(b);
          break;
      }
      return sortDirection === 'asc' ? comparison : -comparison;
    });
    
    // Always keep reference/allele samples at the top
    return [...refAlleleSamples, ...populationSamples];
  }, [filteredSamples, sortBy, sortDirection, getSampleLength, getMotifCount, getSampleGenotype]);
  
  
  // One classification for every row (see lib/interpretation.ts)
  const alleleInterp = useMemo(() => buildAlleleInterpMap(interpretation, populationRecords), [interpretation, populationRecords]);
  const locusInterp: Interpretation | null = useMemo(() => {
    if (interpretation) return interpretation;
    const any = Object.values(populationRecords).find((r: any) => r?.interpretation) as any;
    return any ? any.interpretation : null;
  }, [interpretation, populationRecords]);
  const pathogenicMin = locusInterp?.ranges?.pathogenic_min ?? undefined;
  const diseaseMotifLen = (locusInterp?.alleles.find(a => a.disease_motif)?.disease_motif || locusInterp?.pathogenic_motifs?.[0] || '').length || undefined;
  // the sample being viewed may itself be in the population folder: leave it out of its own comparison
  const selfName = useMemo(() => (vcfPath || '').split('/').pop()?.replace(/\.vcf(\.gz)?$/i, '').replace(/_h[12]$/, '') || '', [vcfPath]);
  const isSelf = useCallback((sample: string) => !!selfName && sample.replace(/_h[12]$/, '') === selfName, [selfName]);
  // ---- cohort statistics at catalog loci (per allele, manifest-aware) ----
  const [locusStats, setLocusStats] = useState<LocusStatsLite | null>(null);
  const [locusStatsState, setLocusStatsState] = useState<'idle' | 'loading' | 'none'>('idle');
  const isCatalogLocus = !!locusInterp;
  useEffect(() => {
    setLocusStats(null);
    const m = /^([^:]+):(\d+)-(\d+)/.exec((region || '').replace(/,/g, ''));
    if (!publicVcfFolder || !m || !isCatalogLocus) { setLocusStatsState('none'); return; }
    const controller = new AbortController();
    setLocusStatsState('loading');
    axios.get(`${API_BASE}/api/population/locus-stats`, {
      params: { folder_path: publicVcfFolder, chr: m[1], start: +m[2], end: +m[3], exclude_sample: selfName || undefined },
      signal: controller.signal,
    }).then(r => { if (!controller.signal.aborted) { setLocusStats(r.data); setLocusStatsState('idle'); } })
      .catch(() => { if (!controller.signal.aborted) setLocusStatsState('none'); });
    return () => controller.abort();
  }, [publicVcfFolder, region, isCatalogLocus, selfName]);

  // every cohort allele: disease-motif units at catalog loci, otherwise allele length in bp
  const cohortAlleles: CohortAllele[] = useMemo(() => {
    if (locusStats?.alleles?.length) return locusStats.alleles.filter(a => !isSelf(a.sample));
    if (isCatalogLocus && locusStatsState === 'loading') return [];
    return memoizedSequences
      .filter(sq => sq.name !== 'Ref' && !sq.name.startsWith('Allel') && !isSelf(sq.name))
      .map(sq => {
        const hm = /_h([12])$/.exec(sq.name);
        return { sample: hm ? sq.name.slice(0, -3) : sq.name, hap: hm ? +hm[1] : null, units: Math.max(0, sq.sequence.length - 1) };
      });
  }, [locusStats, isCatalogLocus, locusStatsState, memoizedSequences, isSelf]);
  const selfInCohort = useMemo(() => !!locusStats?.excluded_sample
    || memoizedSequences.some(sq => isSelf(sq.name)), [locusStats, memoizedSequences, isSelf]);
  const useUnits = !!locusStats?.alleles?.length;
  const diseaseMotif = locusInterp?.alleles.find(a => a.disease_motif)?.disease_motif || locusInterp?.pathogenic_motifs?.[0];
  const unitLabel = useUnits ? `${shortMotif(diseaseMotif) || 'motif'} units` : 'bp';
  const focalAlleles: FocalAllele[] = useMemo(() => {
    if (useUnits && interpretation) {
      return interpretation.alleles.map((a, i, arr) => ({ label: arr.length === 1 ? 'allele' : `A${i + 1}`, units: a.units, category: a.category }));
    }
    return memoizedSequences.filter(sq => sq.name.startsWith('Allel'))
      .map((sq, i, arr) => ({ label: arr.length === 1 ? 'allele' : `A${i + 1}`, units: Math.max(0, sq.sequence.length - 1) }));
  }, [useUnits, interpretation, memoizedSequences]);
  const folderName = (publicVcfFolder || '').split('/').filter(Boolean).slice(-2).join('/');

  // ---- allele structure rows ----
  const [structMode, setStructMode] = useState<'focus' | 'all'>('focus');
  const [structLimit, setStructLimit] = useState(60);
  const structData = useMemo(() => {
    const lenOf = new Map(memoizedSequences.map(sq => [sq.name, sq.sequence.length]));
    const top = memoizedSortedSamples.filter(sm => sm === 'Ref' || sm.startsWith('Allel'));
    let pop = memoizedSortedSamples.filter(sm => sm !== 'Ref' && !sm.startsWith('Allel') && !isSelf(sm));
    if (searchQuery) pop = pop.filter(sm => sm.toLowerCase().includes(searchQuery.toLowerCase()));
    pop.sort((a, b) => (lenOf.get(b) || 0) - (lenOf.get(a) || 0));
    const total = pop.length;
    let chosen: string[];
    if (structMode === 'all' || searchQuery) {
      chosen = pop.slice(0, structLimit);
    } else {
      const focalLens = top.filter(sm => sm.startsWith('Allel')).map(sm => lenOf.get(sm) || 0);
      const dist = (sm: string) => Math.min(...focalLens.map(f => Math.abs((lenOf.get(sm) || 0) - f)));
      const closest = focalLens.length ? [...pop].sort((a, b) => dist(a) - dist(b)).slice(0, 12) : [];
      const set = new Set([...pop.slice(0, 8), ...closest]);
      chosen = pop.filter(sm => set.has(sm));
    }
    const samples = [...top, ...chosen];
    const idx = new Map(memoizedSequences.map((sq, i) => [sq.name, i]));
    const ids = samples.map(sm => idx.get(sm)).filter((i): i is number => i !== undefined);
    return {
      samples, total, shown: chosen.length,
      sequences: ids.map(i => memoizedSequences[i]),
      spanList: ids.map(i => memoizedSpanList[i]),
      motifIdsList: ids.map(i => memoizedMotifIdsList[i]),
    };
  }, [memoizedSequences, memoizedSortedSamples, memoizedSpanList, memoizedMotifIdsList, searchQuery, structMode, structLimit, isSelf]);

  

  

  

  

  
  // Export to CSV function
  const exportToCSV = useCallback(() => {
    const headers = ['Sample', 'Genotype', 'Length (bp)', 'Motif Count', 'Sequence'];
    const rows = sortedFilteredSamples.map(sample => {
      const genotype = getSampleGenotype(sample);
      const length = getSampleLength(sample);
      const motifCount = getMotifCount(sample);
      const seqIdx = memoizedSequences.findIndex(s => s.name === sample);
      const sequence = seqIdx !== -1 ? memoizedSequences[seqIdx].sequence : '';
      
      return [sample, genotype, length.toString(), motifCount.toString(), sequence];
    });
    
    const csvContent = [
      headers.join(','),
      ...rows.map(row => row.map(cell => `"${String(cell).replace(/"/g, '""')}"`).join(','))
    ].join('\n');
    
    const blob = new Blob([csvContent], { type: 'text/csv;charset=utf-8;' });
    const link = document.createElement('a');
    const url = URL.createObjectURL(blob);
    link.setAttribute('href', url);
    link.setAttribute('download', `population_comparison_${region || 'data'}_${new Date().toISOString().split('T')[0]}.csv`);
    link.style.visibility = 'hidden';
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
  }, [sortedFilteredSamples, getSampleGenotype, getSampleLength, getMotifCount, memoizedSequences, region]);
  


  // Track last fetched region to avoid refetching
  const lastFetchedRegion = useRef<string>('');
  const lastFetchedFolder = useRef<string>('');
  
  // Check if we have any population records - MUST be called before any early returns
  const hasData = useMemo(() => {
    if (cachedData && Object.keys(cachedData.populationRecords).length > 0) {
      return true;
    }
    if (Object.keys(effectivePopulationRecords).length > 0) {
      return true;
    }
    return false;
  }, [cachedData, effectivePopulationRecords]);

  // Hooks for export functionality - MUST be called before any early returns
  const populationComparisonRef = useRef<HTMLDivElement>(null);
  
  const handleExportFASTA = useCallback(() => {
    const sequences = memoizedSequences.map(seq => ({
      name: seq.name,
      sequence: seq.sequence
    }));
    exportToFASTA(sequences, generateFilename('population_sequences', 'fasta'));
  }, [memoizedSequences]);
  
  useEffect(() => {
    if (!publicVcfFolder || !region) {
      setPopulationRecords({});
      lastFetchedRegion.current = '';
      lastFetchedFolder.current = '';
      setLoading(false);
      return;
    }

    // Check cache FIRST - if we have cached data, use it immediately and skip fetch
    if (cacheKey && processedDataCache.has(cacheKey)) {
      const cached = processedDataCache.get(cacheKey)!;
      if (Object.keys(cached.populationRecords).length > 0) {
        // We have cached data - use it immediately, no loading state, no API call
        setPopulationRecords(cached.populationRecords);
        setLoading(false);
        setError(null);
        lastFetchedRegion.current = region;
        lastFetchedFolder.current = publicVcfFolder;
        return; // Skip API call entirely - instant display
      }
    }
    
    // Skip if we already have data for this exact region and folder
    if (lastFetchedRegion.current === region && lastFetchedFolder.current === publicVcfFolder) {
      return; // Already fetched, skip
    }

    // Only fetch if we don't have cached data. Abort when the region changes
    // so an old region's response can never replace the new one.
    const controller = new AbortController();
    const fetchPopulationData = async () => {
      setLoading(true);
      setError(null);
      try {
        const response = await axios.get(`${API_BASE}/api/population/region/${encodeURIComponent(region)}`, {
          params: { folder_path: publicVcfFolder },
          signal: controller.signal,
        });
        if (controller.signal.aborted) return;
        const records = response.data.records || {};
        
        if (Object.keys(records).length === 0) {
          console.warn(`No population records found for region ${region} in folder ${publicVcfFolder}`);
        }
        
        setPopulationRecords(records);
        lastFetchedRegion.current = region;
        lastFetchedFolder.current = publicVcfFolder;
        
        // Update cache with fetched records
        if (cacheKey) {
          const cached = processedDataCache.get(cacheKey);
          if (cached) {
            cached.populationRecords = records;
          } else {
            processedDataCache.set(cacheKey, {
              genotypeComparisonData: {},
              sequencesData: { sequences: [], spanList: [], motifIdsList: [], sortedSamples: [] },
              populationRecords: records
            });
          }
        }
        
              // Pre-compute all data in parallel using Promise.all for instant subsequent renders
        // This runs asynchronously and doesn't block the UI
        if (cacheKey && record) {
          // Use requestIdleCallback if available, otherwise setTimeout for next tick
          const scheduleWork = (callback: () => void, delay: number = 0) => {
            if (typeof requestIdleCallback !== 'undefined' && delay === 0) {
              requestIdleCallback(callback, { timeout: 1000 });
            } else {
              setTimeout(callback, delay);
            }
          };
          
          // Process in parallel - compute genotype and sequences data simultaneously
          Promise.all([
            // Compute genotype comparison
            new Promise<void>((resolve) => {
              scheduleWork(() => {
                const genotypeData = computeGenotypeComparison(record, records);
                const cached = processedDataCache.get(cacheKey!);
                if (cached) {
                  cached.genotypeComparisonData = genotypeData;
                }
                resolve();
              });
            }),
            // Compute sequences data
            new Promise<void>((resolve) => {
              scheduleWork(() => {
                const seqData = createSequencesData(record, records);
                const cached = processedDataCache.get(cacheKey!);
                if (cached) {
                  cached.sequencesData = seqData;
                }
                resolve();
              });
            })
          ]).then(() => {
            // After both are done, pre-compute plot data if we have sequences
            const cached = processedDataCache.get(cacheKey!);
            if (cached && cached.sequencesData.sortedSamples.length > 0) {
              // Pre-compute plot data in background (non-blocking)
              scheduleWork(() => {
                precomputePlotData(
                  record,
                  cached.sequencesData.sequences,
                  cached.sequencesData.spanList,
                  cached.sequencesData.motifIdsList,
                  cached.sequencesData.sortedSamples
                );
              });
            }
          });
        }
      } catch (err: any) {
        if (axios.isCancel(err) || controller.signal.aborted) return;
        console.error('Error loading population data:', err);
        const errorMessage = err.response?.data?.detail || err.message || 'Failed to load population data';
        setError(errorMessage);
        setPopulationRecords({});
        lastFetchedRegion.current = '';
        lastFetchedFolder.current = '';
      } finally {
        if (!controller.signal.aborted) setLoading(false);
      }
    };

    fetchPopulationData();
    return () => controller.abort();
  }, [publicVcfFolder, region, cacheKey]);

  if (!publicVcfFolder) {
    return (
      <div className="population-no-data">
        <p>No population folder specified. Please load a public VCF folder from the sidebar.</p>
      </div>
    );
  }

  if (error) {
    return <div className="population-error">Error: {error}</div>;
  }

  // Show loading only if we don't have cached data
  if (loading && !hasData) {
    return <div className="population-loading">Loading population data...</div>;
  }

  if (!hasData) {
    return (
      <div className="population-no-data">
        {publicVcfFolder && vcfPath ? (
          <PopulationCoverageNote folder={publicVcfFolder} vcfPath={vcfPath} region={region} onRegionSelect={onRegionSelect} />
        ) : (
          <p>No population data found for this region.</p>
        )}
      </div>
    );
  }

  return (
    <div className="population-comparison pop-v2" ref={populationComparisonRef}>
      <div className="pop-v2-head">
        <div>
          <h2>Population</h2>
          <span className="pop-v2-sub">
            {folderName} · {cohortAlleles.length} alleles{locusStats ? ` from ${locusStats.n_samples} samples` : ''}
            {selfInCohort && <span title={`${selfName} is in the population folder and is left out of its own comparison`}> · {selfName} excluded</span>}
            {locusStatsState === 'loading' && ' · computing cohort statistics…'}
          </span>
        </div>
        <ExportMenu
          elementRef={populationComparisonRef}
          filename="population_comparison"
          onExportCSV={exportToCSV}
          onExportFASTA={handleExportFASTA}
          showImageExport={true}
          showDataExport={true}
        />
      </div>

      {cohortAlleles.length > 0 && (
        <LocusCohortView
          alleles={cohortAlleles}
          focal={focalAlleles}
          unitLabel={unitLabel}
          ranges={locusInterp?.ranges}
          carriers={locusStats?.carriers}
          outliers={locusStats?.outliers}
          outlierRule={locusStats?.outlier_rule}
          interruptions={locusStats?.interruptions}
          gene={locusInterp?.gene}
          nSamples={locusStats?.n_samples}
        />
      )}

      {/* Allele structure: the motif composition of each allele */}
      <section className="lcv-card pop-v2-structure">
        <div className="lcv-card-head">
          <h3>Allele structures <span className="lcv-muted">(motif composition per allele)</span></h3>
          <div className="lcv-controls">
            <span className="lcv-seg" role="group" aria-label="Rows">rows
              <button type="button" className={structMode === 'focus' ? 'on' : ''} onClick={() => setStructMode('focus')}
                title="This sample, the cohort alleles closest in size to it, and the longest ones">closest &amp; longest</button>
              <button type="button" className={structMode === 'all' ? 'on' : ''} onClick={() => setStructMode('all')}>all, longest first</button>
            </span>
            <input type="search" className="pop-v2-search" placeholder="Find sample…" value={searchQuery}
              onChange={(e) => setSearchQuery(e.target.value)} aria-label="Find sample" />
          </div>
        </div>
        <CombinedStackHeatmap
          record={record}
          sequences={structData.sequences}
          spanList={structData.spanList}
          motifIdsList={structData.motifIdsList}
          sortedSamples={structData.samples}
          pathogenicThreshold={pathogenicMin}
          diseaseMotifLength={diseaseMotifLen}
          alleleInterp={alleleInterp}
          flagStyle="chip"
        />
        {structMode === 'all' && structData.total > structData.shown && (
          <button type="button" className="lcv-link pop-v2-more" onClick={() => setStructLimit(l => l + 60)}>
            Show {Math.min(60, structData.total - structData.shown)} more ({structData.shown} of {structData.total})
          </button>
        )}
      </section>
    </div>
  );
};

// Helper function to compute genotype comparison
function computeGenotypeComparison(
  record: Record,
  populationRecords: { [key: string]: PopulationRecord }
): { [sample: string]: string } {
  const genotypes: { [sample: string]: string } = {};
  
  // Add current sample
  genotypes['Current Sample'] = record.gt;
  
  // Group h1 and h2 records by base sample name (for separate h1/h2 records)
  const sampleGroups: { [base: string]: { h1?: PopulationRecord; h2?: PopulationRecord } } = {};
  
  for (const [sampleName, popRecord] of Object.entries(populationRecords)) {
    const recordAny = popRecord as any;
    
    // Check if this is a diploid record with both alt_allele1 and alt_allele2
    if (recordAny.alt_allele1 !== undefined || recordAny.alt_allele2 !== undefined) {
      // Diploid record - use the gt field directly if available, or compute from haplotypes
      if (recordAny.alt_allele1 && recordAny.alt_allele2) {
        // Both alleles available - use gt field if it's already a diploid format, otherwise compute
        if (popRecord.gt && (popRecord.gt.includes('/') || popRecord.gt.includes('|'))) {
          // Already in diploid format (e.g., "0/1" or "0|1")
          genotypes[sampleName] = popRecord.gt;
        } else {
          // Need to compute from individual haplotypes
          const ids_h1 = recordAny.motif_ids_h1 || popRecord.motif_ids_h || [];
          const ids_h2 = recordAny.motif_ids_h2 || popRecord.motif_ids_h || [];
          // Parse gt to get individual haplotypes, or default to "1" if alt alleles exist
          const gt_h1 = recordAny.gt_h1 || (recordAny.alt_allele1 ? '1' : '0');
          const gt_h2 = recordAny.gt_h2 || (recordAny.alt_allele2 ? '1' : '0');
          genotypes[sampleName] = computeDiploidGenotype(gt_h1, gt_h2, ids_h1, ids_h2);
        }
      } else {
        // One or no allele sequence (haploid call, deletion or no-call):
        // one entry per sample, so it is counted once.
        genotypes[sampleName] = popRecord.gt || './.';
      }
    } else if (sampleName.endsWith('_h1')) {
      // Separate h1 record
      const baseName = sampleName.slice(0, -3);
      if (!sampleGroups[baseName]) sampleGroups[baseName] = {};
      sampleGroups[baseName].h1 = popRecord;
    } else if (sampleName.endsWith('_h2')) {
      // Separate h2 record
      const baseName = sampleName.slice(0, -3);
      if (!sampleGroups[baseName]) sampleGroups[baseName] = {};
      sampleGroups[baseName].h2 = popRecord;
    } else {
      // Single haplotype file (assembly format or single allele)
      genotypes[sampleName] = popRecord.gt || '0';
    }
  }
  
  // Compute diploid genotypes from h1/h2 pairs (for separate records)
  for (const [baseName, group] of Object.entries(sampleGroups)) {
    if (group.h1 && group.h2) {
      // Both haplotypes available - compute diploid genotype
      const gt_h1 = group.h1.gt || '0';
      const gt_h2 = group.h2.gt || '0';
      const ids_h1 = group.h1.motif_ids_h || [];
      const ids_h2 = group.h2.motif_ids_h || [];
      
      genotypes[baseName] = computeDiploidGenotype(gt_h1, gt_h2, ids_h1, ids_h2);
    } else if (group.h1) {
      genotypes[baseName] = group.h1.gt || '0';
    } else if (group.h2) {
      genotypes[baseName] = group.h2.gt || '0';
    }
  }
  
  return genotypes;
}


// Create sequences data for plots - optimized with chunked processing
function createSequencesData(
  record: Record,
  populationRecords: { [key: string]: PopulationRecord }
) {
  const sequences: Array<{ name: string; sequence: string }> = [];
  const spanList: string[] = [];
  const motifIdsList: string[][] = [];
  
  // Add reference
  sequences.push({ name: 'Ref', sequence: record.ref_allele });
  spanList.push(record.spans[0] || '');
  motifIdsList.push(record.motif_ids_ref || []);
  
  // Add allele 1
  sequences.push({ name: 'Allel1', sequence: record.alt_allele1 });
  spanList.push(record.spans[1] || '');
  motifIdsList.push(record.motif_ids_h1 || []);
  
  // Add allele 2 if present
  if (record.alt_allele2 && record.alt_allele2 !== '') {
    sequences.push({ name: 'Allel2', sequence: record.alt_allele2 });
    spanList.push(record.spans[2] || '');
    motifIdsList.push(record.motif_ids_h2 || []);
  }
  
  // Add population samples - optimized with direct iteration
  // Handle both assembly format (alt_allele) and diploid format (alt_allele1/alt_allele2)
  const popEntries = Object.entries(populationRecords);
  for (let i = 0; i < popEntries.length; i++) {
    const [sampleName, popRecord] = popEntries[i];
    const recordAny = popRecord as any;
    
    if (popRecord.alt_allele && popRecord.alt_allele !== '') {
      // Assembly format - single haplotype
      sequences.push({ name: sampleName, sequence: popRecord.alt_allele });
      // Handle spans as either string or string array
      const spansValue = Array.isArray(popRecord.spans) ? popRecord.spans[0] || '' : (popRecord.spans || '');
      spanList.push(spansValue);
      motifIdsList.push(popRecord.motif_ids_h || []);
    } else if (recordAny.alt_allele1 !== undefined) {
      // Regular format - may have multiple haplotypes
      if (recordAny.alt_allele1 && recordAny.alt_allele1 !== '') {
        sequences.push({ name: `${sampleName}_h1`, sequence: recordAny.alt_allele1 });
        spanList.push(Array.isArray(recordAny.spans) ? recordAny.spans[1] || '' : (recordAny.spans || ''));
        motifIdsList.push(recordAny.motif_ids_h1 || []);
      }
      if (recordAny.alt_allele2 && recordAny.alt_allele2 !== '') {
        sequences.push({ name: `${sampleName}_h2`, sequence: recordAny.alt_allele2 });
        spanList.push(Array.isArray(recordAny.spans) ? recordAny.spans[2] || '' : (recordAny.spans || ''));
        motifIdsList.push(recordAny.motif_ids_h2 || []);
      }
    }
  }
  
  // Calculate sorted samples by total length (for consistent ordering across plots)
  // Optimize: pre-compute lengths with single-pass calculation
  // Use chunked processing for large datasets to avoid blocking
  const sampleLengths: Array<{ sample: string; totalLength: number }> = [];
  const CHUNK_SIZE = 50; // Process 50 samples at a time
  
  // Process in chunks if we have many samples
  if (sequences.length > CHUNK_SIZE) {
    // For large datasets, we'll process synchronously but in optimized chunks
    // This is still faster than the original approach
    for (let chunkStart = 0; chunkStart < sequences.length; chunkStart += CHUNK_SIZE) {
      const chunkEnd = Math.min(chunkStart + CHUNK_SIZE, sequences.length);
      for (let idx = chunkStart; idx < chunkEnd; idx++) {
        const span = spanList[idx] || '';
        const ranges = parseMotifRange(span); // Now cached
        // Optimize: single-pass sum calculation
        let totalLength = 0;
        for (let r = 0; r < ranges.length; r++) {
          const [start, end] = ranges[r];
          totalLength += (end + 1 - start);
        }
        sampleLengths.push({ sample: sequences[idx].name, totalLength });
      }
    }
  } else {
    // For smaller datasets, process all at once
    for (let idx = 0; idx < sequences.length; idx++) {
      const span = spanList[idx] || '';
      const ranges = parseMotifRange(span); // Now cached
      // Optimize: single-pass sum calculation
      let totalLength = 0;
      for (let r = 0; r < ranges.length; r++) {
        const [start, end] = ranges[r];
        totalLength += (end + 1 - start);
      }
      sampleLengths.push({ sample: sequences[idx].name, totalLength });
    }
  }
  
  // Sort in-place for better performance
  sampleLengths.sort((a, b) => b.totalLength - a.totalLength);
  const sortedSamples = sampleLengths.map(s => s.sample);
  
  return { sequences, spanList, motifIdsList, sortedSamples };
}

// Pre-compute plot data asynchronously to avoid blocking render
function precomputePlotData(
  record: Record,
  sequences: Array<{ name: string; sequence: string }>,
  spanList: string[],
  motifIdsList: string[][],
  sortedSamples: string[]
) {
  // Create cache key
  const seqKey = sequences.map(s => s.name).join(',');
  const spanKey = spanList.join('|');
  const motifKey = motifIdsList.map(m => m.join('_')).join('|');
  const plotCacheKey = `${record.id}:${seqKey}:${spanKey}:${motifKey}`;
  
  // Check if already cached
  if (combinedPlotCache.has(plotCacheKey)) {
    return; // Already computed
  }
  
  // Process motif data for stack plot - optimized with chunked processing
  const stackData: Array<{
    sample: string;
    start: number;
    end: number;
    motif: string;
    motifIndex: number;
    length: number;
  }> = [];
  
  const CHUNK_SIZE = 20; // Process 20 sequences at a time
  
  // Process sequences in chunks
  for (let chunkStart = 0; chunkStart < sequences.length; chunkStart += CHUNK_SIZE) {
    const chunkEnd = Math.min(chunkStart + CHUNK_SIZE, sequences.length);
    
    for (let seqIdx = chunkStart; seqIdx < chunkEnd; seqIdx++) {
      const seq = sequences[seqIdx];
      const span = spanList[seqIdx] || '';
      const motifIds = motifIdsList[seqIdx] || [];
      const ranges = parseMotifRange(span);
      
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
        const motifName = record.motifs[motifId] || 'Unknown';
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
    }
  }
  
  // Process heatmap data - optimized with pre-allocated arrays
  const heatData: Array<{ sample: string; motif: string; count: number }> = [];
  const heatDataMap = new Map<string, number>();
  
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

  // Get unique motifs and sort - optimized
  const motifTotalsMap = new Map<string, number>();
  for (const d of heatData) {
    motifTotalsMap.set(d.motif, (motifTotalsMap.get(d.motif) || 0) + d.count);
  }
  
  const motifTotals = Array.from(motifTotalsMap.entries())
    .map(([motif, total]) => ({ motif, total }))
    .sort((a, b) => b.total - a.total);
  const sortedMots = motifTotals.map(m => m.motif);
  
  // Color mapping - optimized: use Set directly and single pass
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
  
  // Optimize: calculate max in single pass
  let maxLen = 1;
  let maxCnt = 1;
  for (const d of stackData) {
    if (d.end > maxLen) maxLen = d.end;
  }
  for (const d of heatData) {
    if (d.count > maxCnt) maxCnt = d.count;
  }
  
  // Pre-compute sample data for faster rendering
  const sampleDataMap: { [sample: string]: Array<{
    start: number;
    end: number;
    motif: string;
    motifIndex: number;
    length: number;
  }> } = {};
  
  // Initialize all samples with empty arrays
  for (const sample of sortedSamples) {
    sampleDataMap[sample] = [];
  }
  
  // Build map in one pass
  for (const item of stackData) {
    if (sampleDataMap[item.sample]) {
      sampleDataMap[item.sample].push(item);
    }
  }
  
  // Sort each sample's data once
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
  
  // Cache the result
  combinedPlotCache.set(plotCacheKey, result);
  
  // Limit cache size to prevent memory issues (keep last 50 entries)
  if (combinedPlotCache.size > 50) {
    const firstKey = combinedPlotCache.keys().next().value;
    if (firstKey) {
      combinedPlotCache.delete(firstKey);
    }
  }
}

// Genotype Comparison Matrix Component

// Combined Stack Plot and Heatmap Component (for perfect alignment)

export default memo(PopulationComparison);

