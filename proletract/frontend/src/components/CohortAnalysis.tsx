import React, { useState, useEffect, useMemo, useCallback, useRef } from 'react';
import axios from 'axios';
import './PopulationComparison.css'; // shared pop-v2 / lcv styles
import ExportMenu from './ExportMenu';
import { exportToCSV, exportToFASTA, generateFilename } from '../utils/exportUtils';
import { buildAlleleInterpMap, firstInterpretation, shortMotif } from '../lib/interpretation';
import { API_BASE } from '../lib/api';
import CombinedStackHeatmap from './shared/CombinedStackHeatmap';
import LocusCohortView, { CohortAllele, FocalAllele } from './LocusCohortView';


/**
 * One motif list for the whole cohort. MI values are indices into each
 * record's own MOTIFS list, so before records are drawn together their ids
 * must be translated into this shared list (otherwise colours and names are
 * mixed up between samples). Sorted so the order does not change while
 * batches of samples are still loading.
 */
const cohortMotifUnion = (records: { [k: string]: { motifs?: string[] } }): string[] => {
  const set = new Set<string>();
  Object.values(records).forEach(rec => (rec.motifs || []).forEach(m => {
    if (m && typeof m === 'string' && m.trim() !== '') set.add(m);
  }));
  return Array.from(set).sort();
};

const remapMotifIds = (ids: string[] | undefined, recMotifs: string[] | undefined, union: string[]): string[] => {
  if (!ids) return [];
  if (!recMotifs || recMotifs.length === 0) return ids;
  return ids.map(id => {
    const i = parseInt(id, 10);
    if (Number.isNaN(i) || i < 0 || i >= recMotifs.length) return id;
    const g = union.indexOf(recMotifs[i]);
    return g >= 0 ? String(g) : id;
  });
};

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
  alt_allele1?: string;  // For diploid records
  alt_allele2?: string;  // For diploid records
  gt: string;  // Can be "0", "1" (single-allele) or "0/0", "0/1", "1/1" (diploid)
  id: string;
  // Additional fields for haplotype-specific files
  original_sample_name?: string;
  base_sample_name?: string;
  haplotype?: string;
}

type CohortMode = 'cohort-read' | 'cohort-assembly';

interface CohortAnalysisProps {
  mode: CohortMode;
  region: string;
  publicVcfFolder?: string;
  record?: any; // Optional record for reference/allele comparison
}


interface LocusStatsLite {
  n_samples: number;
  alleles: CohortAllele[];
  carriers?: React.ComponentProps<typeof LocusCohortView>['carriers'];
  outliers?: React.ComponentProps<typeof LocusCohortView>['outliers'];
  outlier_rule?: string;
  interruptions?: React.ComponentProps<typeof LocusCohortView>['interruptions'];
}

/** "NA12878_h1" / "NA12878_hap2" -> ["NA12878", 1|2]; plain names -> [name, null]. */
const splitHap = (name: string): [string, number | null] => {
  const m = /^(.*?)[_.-](?:h|hap|haplotype_?)([12])$/i.exec(name);
  return m ? [m[1], +m[2]] : [name, null];
};

const CohortAnalysis: React.FC<CohortAnalysisProps> = ({ mode, region, publicVcfFolder, record }) => {
  const [populationRecords, setPopulationRecords] = useState<{ [key: string]: PopulationRecord }>({});
  const [sampleIds, setSampleIds] = useState<Array<{ sample_name: string; file_path: string }>>([]);
  const [loadedSamples, setLoadedSamples] = useState<Set<string>>(new Set());
  const [loadingIds, setLoadingIds] = useState(false);
  const [loadingRecords, setLoadingRecords] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [firstSampleRecord, setFirstSampleRecord] = useState<PopulationRecord | null>(null);
  /** Sample in focus (base name, without _h1/_h2). */
  const [selectedSample, setSelectedSample] = useState<string | null>(null);
  const [searchQuery, setSearchQuery] = useState('');
  const BATCH_SIZE = 50;

  // Ref to prevent concurrent loadRecordsBatch calls (set synchronously before async work)
  const loadingRecordsRef = useRef(false);
  // Bumped whenever region/folder/mode change: responses of an older
  // generation are dropped instead of being merged into the new region.
  const generationRef = useRef(0);
  // Mirror of loadedSamples readable outside of state updaters
  const loadedRef = useRef<Set<string>>(new Set());
  useEffect(() => { loadedRef.current = loadedSamples; }, [loadedSamples]);
  const cohortRef = useRef<HTMLDivElement>(null);

  // Create sequences data from population records
  const sequencesData = useMemo(() => {
    if (!publicVcfFolder || Object.keys(populationRecords).length === 0) {
      return { sequences: [], spanList: [], motifIdsList: [], sortedSamples: [] };
    }

    const sequences: Array<{ name: string; sequence: string }> = [];
    const spanList: string[] = [];
    const motifIdsList: string[][] = [];
    const union = cohortMotifUnion(populationRecords);

    // Extract reference from first available record (all records have the same ref_allele for the same region)
    // Priority: 1) record prop, 2) firstSampleRecord, 3) first loaded population record
    let refData: { ref_allele: string; spans: string | string[]; motif_ids_ref: string[]; motifs?: string[] } | null = null;
    
    if (record && record.ref_allele) {
      // Use record prop if available
      refData = {
        ref_allele: record.ref_allele,
        spans: record.spans || [],
        motif_ids_ref: record.motif_ids_ref || [],
        motifs: record.motifs
      };
    } else if (firstSampleRecord && firstSampleRecord.ref_allele) {
      // Use first sample record from backend
      refData = {
        ref_allele: firstSampleRecord.ref_allele,
        spans: firstSampleRecord.spans || '',
        motif_ids_ref: firstSampleRecord.motif_ids_ref || [],
        motifs: firstSampleRecord.motifs
      };
    } else {
      // Extract from first loaded population record
      const firstRecord = Object.values(populationRecords)[0];
      if (firstRecord && firstRecord.ref_allele) {
        refData = {
          ref_allele: firstRecord.ref_allele,
          spans: firstRecord.spans || '',
          motif_ids_ref: firstRecord.motif_ids_ref || [],
          motifs: firstRecord.motifs
        };
      }
    }
    
    // Add reference to sequences if available
    if (refData && refData.ref_allele) {
      sequences.push({ name: 'Ref', sequence: refData.ref_allele });
      const spansValue = Array.isArray(refData.spans) ? refData.spans[0] || '' : (refData.spans || '');
      spanList.push(spansValue);
      motifIdsList.push(remapMotifIds(refData.motif_ids_ref, refData.motifs, union));
    }

    // Process population samples - now using sample names from VCF headers
    // Samples are no longer grouped by h1/h2 suffix, just use the sample name directly
    for (const [sampleName, popRecord] of Object.entries(populationRecords)) {
      // Check if this record has alt_allele (assembly format) or alt_allele1/alt_allele2 (regular format)
      const recordAny = popRecord as any;
      
      
      if (popRecord.alt_allele && popRecord.alt_allele !== '') {
        // Assembly format - single haplotype
        sequences.push({ name: sampleName, sequence: popRecord.alt_allele });
        // Handle spans as either string or string array
        const spansValue = Array.isArray(popRecord.spans) ? popRecord.spans[0] || '' : (popRecord.spans || '');
        spanList.push(spansValue);
        motifIdsList.push(remapMotifIds(popRecord.motif_ids_h, popRecord.motifs, union));
      } else if (recordAny.alt_allele1 !== undefined) {
        // Regular format - may have multiple haplotypes
        if (recordAny.alt_allele1 && recordAny.alt_allele1 !== '') {
          sequences.push({ name: `${sampleName}_h1`, sequence: recordAny.alt_allele1 });
          spanList.push(Array.isArray(recordAny.spans) ? recordAny.spans[1] || '' : (recordAny.spans || ''));
          motifIdsList.push(remapMotifIds(recordAny.motif_ids_h1, popRecord.motifs, union));
        }
        // haploid calls (ploidy 1 / male chrX) have no second haplotype
        if (recordAny.alt_allele2 && recordAny.alt_allele2 !== '' && (recordAny.ploidy ?? 2) === 2 && !recordAny.hemizygous) {
          sequences.push({ name: `${sampleName}_h2`, sequence: recordAny.alt_allele2 });
          spanList.push(Array.isArray(recordAny.spans) ? recordAny.spans[2] || '' : (recordAny.spans || ''));
          motifIdsList.push(remapMotifIds(recordAny.motif_ids_h2, popRecord.motifs, union));
        }
      } else {
      }
    }

    // Sort samples by actual sequence length (not span-based length)
    const sampleLengths = sequences.map((seq) => {
      const totalLength = seq.sequence ? seq.sequence.length : 0;
      return { sample: seq.name, totalLength };
    }).sort((a, b) => b.totalLength - a.totalLength);
    
    const sortedSamples = sampleLengths.map(s => s.sample);


    return { sequences, spanList, motifIdsList, sortedSamples };
  }, [populationRecords, publicVcfFolder, record, firstSampleRecord]);


  // Fetch population data
  // First, load just the sample IDs (fast)
  useEffect(() => {
    if (!publicVcfFolder || !region) {
      setSampleIds([]);
      setPopulationRecords({});
      setLoadedSamples(new Set());
      setLoadingIds(false);
      setFirstSampleRecord(null);
      setSelectedSample(null);
      return;
    }
    
    // Reset state when region changes
    generationRef.current += 1;
    const generation = generationRef.current;
    const controller = new AbortController();
    loadingRecordsRef.current = false;
    setLoadingRecords(false);
    setSampleIds([]);
    setPopulationRecords({});
    setLoadedSamples(new Set());
    setFirstSampleRecord(null);
    setSelectedSample(null);
    setError(null);

    const fetchSampleIds = async () => {
      setLoadingIds(true);
      setError(null);
      
      
      try {
        const url = `${API_BASE}/api/population/region/${encodeURIComponent(region)}/ids`;
        
        
        const response = await axios.get(url, {
          params: { folder_path: publicVcfFolder, mode: mode },
          signal: controller.signal,
        });
        if (generation !== generationRef.current) return;
        
        
        
        const ids = response.data.sample_ids || [];
        setSampleIds(ids);
        
        // If first sample's record is included, add it immediately
        if (response.data.first_record && response.data.first_sample) {
          const firstSampleName = response.data.first_sample;
          setFirstSampleRecord(response.data.first_record);
          setPopulationRecords(prev => ({
            ...prev,
            [firstSampleName]: response.data.first_record
          }));
          setLoadedSamples(prev => {
            const newSet = new Set(prev);
            newSet.add(firstSampleName);
            return newSet;
          });
        }
        
        // The progressive loader effect below loads the remaining samples in batches.
      } catch (err: any) {
        if (axios.isCancel(err) || generation !== generationRef.current) return;
        console.error('Error loading sample IDs:', err);
        setError(err.response?.data?.detail || err.message || 'Failed to load sample IDs');
        setSampleIds([]);
      } finally {
        if (generation === generationRef.current) setLoadingIds(false);
      }
    };

    fetchSampleIds();
    return () => controller.abort();
  }, [publicVcfFolder, region, mode]);

  // Function to load records for specific samples
  const loadRecordsBatch = useCallback(async (sampleNames: string[]) => {
    if (!publicVcfFolder || !region || sampleNames.length === 0) return;
    const toLoad = sampleNames.filter(name => !loadedRef.current.has(name));
    if (toLoad.length === 0 || loadingRecordsRef.current) return;

    loadingRecordsRef.current = true;
    setLoadingRecords(true);
    const generation = generationRef.current;
    try {
      const url = `${API_BASE}/api/population/region/${encodeURIComponent(region)}/samples`;
      const response = await axios.get(url, {
        params: { folder_path: publicVcfFolder, sample_names: toLoad.join(','), mode: mode }
      });
      if (generation !== generationRef.current) return; // region changed meanwhile
      const records = response.data.records || {};
      setPopulationRecords(prevRecords => ({ ...prevRecords, ...records }));
    } catch (err: any) {
      if (generation !== generationRef.current) return;
      // Mark the batch as done anyway (samples stay without a record) so the
      // loader does not retry the same failing request every 500 ms forever.
      console.error('Error loading records batch:', err);
    } finally {
      if (generation === generationRef.current) {
        setLoadedSamples(prevSet => {
          const newSet = new Set(prevSet);
          toLoad.forEach(name => newSet.add(name));
          return newSet;
        });
        loadingRecordsRef.current = false;
        setLoadingRecords(false);
      }
    }
  }, [publicVcfFolder, region, mode]);

  // Load more records progressively
  useEffect(() => {
    if (sampleIds.length === 0 || loadedSamples.size >= sampleIds.length) return;
    // Prevent duplicate loads - check both state and ref (ref is set synchronously)
    if (loadingRecords || loadingRecordsRef.current) return;
    
    // Load next batch if we have unloaded samples
    const unloadedSamples = sampleIds
      .filter(id => !loadedSamples.has(id.sample_name))
      .slice(0, BATCH_SIZE)
      .map(id => id.sample_name);
    
    if (unloadedSamples.length > 0) {
      // Load next batch after a short delay to allow UI to render
      const timer = setTimeout(() => {
        if (!loadingRecordsRef.current) {
          loadRecordsBatch(unloadedSamples);
        }
      }, 500);
      
      return () => clearTimeout(timer);
    }
  }, [sampleIds, loadedSamples, loadingRecords, loadRecordsBatch]);


  // ---- interpretation and cohort statistics ----
  const locusInterp = useMemo(() => firstInterpretation(populationRecords), [populationRecords]);
  const alleleInterp = useMemo(() => buildAlleleInterpMap(null, populationRecords), [populationRecords]);
  const pathogenicMin = locusInterp?.ranges?.pathogenic_min ?? undefined;
  const diseaseMotif = locusInterp?.alleles.find(a => a.disease_motif)?.disease_motif || locusInterp?.pathogenic_motifs?.[0];
  const diseaseMotifLen = diseaseMotif?.length || undefined;
  const isCatalogLocus = !!locusInterp;

  const [locusStats, setLocusStats] = useState<LocusStatsLite | null>(null);
  const [locusStatsState, setLocusStatsState] = useState<'idle' | 'loading' | 'none'>('idle');
  useEffect(() => {
    setLocusStats(null);
    const m = /^([^:]+):(\d+)-(\d+)/.exec((region || '').replace(/,/g, ''));
    if (!publicVcfFolder || !m || !isCatalogLocus) { setLocusStatsState('none'); return; }
    const controller = new AbortController();
    setLocusStatsState('loading');
    axios.get(`${API_BASE}/api/population/locus-stats`, {
      params: { folder_path: publicVcfFolder, chr: m[1], start: +m[2], end: +m[3], mode },
      signal: controller.signal,
    }).then(r => { if (!controller.signal.aborted) { setLocusStats(r.data); setLocusStatsState('idle'); } })
      .catch(() => { if (!controller.signal.aborted) setLocusStatsState('none'); });
    return () => controller.abort();
  }, [publicVcfFolder, region, isCatalogLocus, mode]);

  const useUnits = !!locusStats?.alleles?.length;
  const unitLabel = useUnits ? `${shortMotif(diseaseMotif) || 'motif'} units` : 'bp';

  // every cohort allele: disease-motif units at catalog loci (backend), otherwise allele length in bp
  const allAlleles: CohortAllele[] = useMemo(() => {
    if (useUnits) return locusStats!.alleles;
    if (isCatalogLocus && locusStatsState === 'loading') return [];
    return sequencesData.sequences.filter(sq => sq.name !== 'Ref').map(sq => {
      const [sample, hap] = splitHap(sq.name);
      return { sample, hap, units: Math.max(0, sq.sequence.length - 1) };
    });
  }, [useUnits, locusStats, isCatalogLocus, locusStatsState, sequencesData]);

  const sampleNames = useMemo(() => {
    const s = new Set<string>();
    sampleIds.forEach(id => s.add(splitHap(id.sample_name)[0]));
    allAlleles.forEach(a => s.add(a.sample));
    return Array.from(s).sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
  }, [sampleIds, allAlleles]);

  // the focused sample is drawn as lines and compared with everyone else
  const cohortAlleles = useMemo(() => (selectedSample ? allAlleles.filter(a => a.sample !== selectedSample) : allAlleles),
    [allAlleles, selectedSample]);
  const focalAlleles: FocalAllele[] = useMemo(() => {
    if (!selectedSample) return [];
    const mine = allAlleles.filter(a => a.sample === selectedSample).sort((a, b) => (a.hap ?? 0) - (b.hap ?? 0));
    return mine.map((a, i) => ({ label: mine.length === 1 ? 'allele' : a.hap ? `H${a.hap}` : `A${i + 1}`, units: a.units, category: a.category }));
  }, [allAlleles, selectedSample]);

  // ---- allele structure rows ----
  const [structMode, setStructMode] = useState<'focus' | 'all'>('focus');
  const [structLimit, setStructLimit] = useState(60);
  const structData = useMemo(() => {
    const seqs = sequencesData.sequences;
    const lenOf = new Map(seqs.map(sq => [sq.name, sq.sequence.length]));
    const isMine = (n: string) => !!selectedSample && splitHap(n)[0] === selectedSample;
    const top = ['Ref', ...seqs.filter(sq => isMine(sq.name)).map(sq => sq.name)].filter(n => lenOf.has(n));
    let pop = seqs.map(sq => sq.name).filter(n => n !== 'Ref' && !isMine(n));
    if (searchQuery) pop = pop.filter(n => n.toLowerCase().includes(searchQuery.toLowerCase()));
    pop.sort((a, b) => (lenOf.get(b) || 0) - (lenOf.get(a) || 0));
    const total = pop.length;
    let chosen: string[];
    if (structMode === 'all' || searchQuery) {
      chosen = pop.slice(0, structLimit);
    } else {
      const focalLens = top.filter(n => n !== 'Ref').map(n => lenOf.get(n) || 0);
      const dist = (n: string) => Math.min(...focalLens.map(f => Math.abs((lenOf.get(n) || 0) - f)));
      const closest = focalLens.length ? [...pop].sort((a, b) => dist(a) - dist(b)).slice(0, 12) : [];
      const set = new Set([...pop.slice(0, focalLens.length ? 8 : 20), ...closest]);
      chosen = pop.filter(n => set.has(n));
    }
    const samples = [...top, ...chosen];
    const idx = new Map(seqs.map((sq, i) => [sq.name, i]));
    const ids = samples.map(n => idx.get(n)).filter((i): i is number => i !== undefined);
    return {
      samples, total, shown: chosen.length,
      sequences: ids.map(i => seqs[i]),
      spanList: ids.map(i => sequencesData.spanList[i]),
      motifIdsList: ids.map(i => sequencesData.motifIdsList[i]),
    };
  }, [sequencesData, selectedSample, searchQuery, structMode, structLimit]);

  // the heatmap colours motif ids by this shared motif list (ids were remapped to it in sequencesData)
  const plotRecord = useMemo(() => {
    const motifs = cohortMotifUnion(populationRecords);
    const first: any = Object.values(populationRecords)[0] || {};
    return {
      ...(record || {}), chr: first.chr || '', pos: first.pos || 0, stop: first.stop || 0,
      motifs: motifs.length ? motifs : ['Unknown'], id: region || 'cohort',
    } as any;
  }, [populationRecords, record, region]);

  const focusSample = useCallback((s: string | null) => {
    setSelectedSample(prev => (s && prev === s ? null : s));
    setStructMode('focus');
  }, []);

  const handleExportCSV = useCallback(() => {
    exportToCSV(sequencesData.sequences.map((sq, i) => ({
      Sample: sq.name,
      'Length (bp)': sq.sequence.length,
      'Motif count': (sequencesData.motifIdsList[i] || []).filter(id => id && id !== '.').length,
      Sequence: sq.sequence,
    })), generateFilename('cohort_alleles', 'csv'));
  }, [sequencesData]);
  const handleExportFASTA = useCallback(() => {
    exportToFASTA(sequencesData.sequences.map(sq => ({ name: sq.name, sequence: sq.sequence })),
      generateFilename('cohort_sequences', 'fasta'));
  }, [sequencesData]);

  if (!publicVcfFolder) {
    return <div className="population-no-data"><p>No cohort folder specified. Load a cohort folder from the sidebar.</p></div>;
  }
  if (error) return <div className="population-error">Error: {error}</div>;
  if (loadingIds && Object.keys(populationRecords).length === 0) {
    return <div className="population-loading">Loading cohort data…</div>;
  }
  if (Object.keys(populationRecords).length === 0 && !loadingRecords) {
    return <div className="population-no-data"><p>No cohort data found for region: {region}</p></div>;
  }

  const folderName = (publicVcfFolder || '').split('/').filter(Boolean).slice(-2).join('/');
  const nSamples = locusStats?.n_samples ?? sampleIds.length;
  const stillLoading = sampleIds.length > 0 && loadedSamples.size < sampleIds.length;

  return (
    <div className="population-comparison pop-v2" ref={cohortRef}>
      <div className="pop-v2-head">
        <div>
          <h2>{locusInterp?.gene ? `${locusInterp.gene} in the cohort` : 'Cohort'}</h2>
          <span className="pop-v2-sub">
            {folderName} · {region} · {allAlleles.length} alleles from {nSamples} samples
            {locusInterp?.disease ? ` · ${locusInterp.disease}` : ''}
            {stillLoading && ` · loading sequences ${loadedSamples.size}/${sampleIds.length}`}
            {locusStatsState === 'loading' && ' · computing cohort statistics…'}
          </span>
        </div>
        <div className="pop-v2-head-tools">
          <label className="pop-v2-focus">
            Focus on
            <select value={selectedSample || ''} onChange={e => focusSample(e.target.value || null)} aria-label="Sample in focus">
              <option value="">— whole cohort —</option>
              {sampleNames.map(s => <option key={s} value={s}>{s}</option>)}
            </select>
          </label>
          <ExportMenu
            elementRef={cohortRef}
            filename="cohort_analysis"
            onExportCSV={handleExportCSV}
            onExportFASTA={handleExportFASTA}
            showImageExport={true}
            showDataExport={true}
          />
        </div>
      </div>
      {!selectedSample && allAlleles.length > 0 && (
        <p className="pop-v2-hint">Click a dot, an unusual allele or pick a sample above to see where it stands in the cohort.</p>
      )}

      {allAlleles.length > 0 && (
        <LocusCohortView
          alleles={cohortAlleles}
          focal={focalAlleles}
          focalName={selectedSample || 'This sample'}
          unitLabel={unitLabel}
          ranges={locusInterp?.ranges}
          carriers={locusStats?.carriers}
          outliers={locusStats?.outliers}
          outlierRule={locusStats?.outlier_rule}
          interruptions={locusStats?.interruptions}
          gene={locusInterp?.gene}
          nSamples={locusStats?.n_samples}
          onSampleClick={s => focusSample(splitHap(s)[0])}
        />
      )}

      <section className="lcv-card pop-v2-structure">
        <div className="lcv-card-head">
          <h3>Allele structures <span className="lcv-muted">(motif composition per allele)</span></h3>
          <div className="lcv-controls">
            <span className="lcv-seg" role="group" aria-label="Rows">rows
              <button type="button" className={structMode === 'focus' ? 'on' : ''} onClick={() => setStructMode('focus')}
                title={selectedSample ? 'The focused sample, the alleles closest in size to it, and the longest ones' : 'The 20 longest alleles'}>
                {selectedSample ? 'closest & longest' : 'longest'}
              </button>
              <button type="button" className={structMode === 'all' ? 'on' : ''} onClick={() => setStructMode('all')}>all, longest first</button>
            </span>
            <input type="search" className="pop-v2-search" placeholder="Find sample…" value={searchQuery}
              onChange={(e) => setSearchQuery(e.target.value)} aria-label="Find sample" />
          </div>
        </div>
        <CombinedStackHeatmap
          record={plotRecord}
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

export default CohortAnalysis;
