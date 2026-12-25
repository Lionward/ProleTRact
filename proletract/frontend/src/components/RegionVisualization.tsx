import React, { useEffect, useLayoutEffect, useMemo, useState, useRef } from 'react';
import axios from 'axios';
import './RegionVisualization.css';
import PopulationComparison from './PopulationComparison';
import PathogenicityPanel from './PathogenicityPanel';
import MethylationPanel from './MethylationPanel';
import AnnotationPanel from './AnnotationPanel';
import RegionInfoCard from './RegionInfoCard';
import { TRRecord, isLowQual, AlleleMethylation } from '../lib/trRecord';
import { shortMotif, Interpretation, AlleleInterpretation, CATEGORY_COLOR, CATEGORY_LABEL, VERDICT_COLOR, VERDICT_LABEL, isNotable } from '../lib/interpretation';
import { motifColorMap as buildMotifColorMap } from '../lib/motifColors';

import { API_BASE } from '../lib/api';
import { LONG_ALLELE_BP, Block, buildSegments, collapseRuns, markersFor, parseMotifRange } from '../lib/trackLayout';
import AlleleBarCanvas from './AlleleBarCanvas';
import SomaticLocusPanel from './SomaticLocusPanel';
import { SomaticStatus } from '../lib/somatic';


interface RegionVisualizationProps {
  region: string;
  vcfPath: string;
  publicVcfFolder?: string;
  onRegionSelect?: (region: string) => void;
  somaticStatus?: SomaticStatus | null;
}

const RegionVisualization: React.FC<RegionVisualizationProps> = ({ 
  region, 
  vcfPath,
  publicVcfFolder,
  onRegionSelect,
  somaticStatus
}) => {
  const [record, setRecord] = useState<TRRecord | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [searchQuery, setSearchQuery] = useState('');
  const [availableRegions, setAvailableRegions] = useState<string[]>([]);
  const [activeViewTab, setActiveViewTab] = useState<'sequence' | 'population' | 'somatic'>('sequence');
  const [interpretation, setInterpretation] = useState<Interpretation | null>(null);
  const hasSideTables = !!somaticStatus && (somaticStatus.has_somatic || somaticStatus.has_molecules);
  useEffect(() => {
    if (!hasSideTables && activeViewTab === 'somatic') setActiveViewTab('sequence');
  }, [hasSideTables, activeViewTab]);
  const [viewMode, setViewMode] = useState<ViewMode>('sequence');
  const scrollPositionRef = useRef<number>(0);

  // get regions for the search dropdown
  useEffect(() => {
    if (!vcfPath) {
      setAvailableRegions([]);
      return;
    }

    const fetchRegions = async () => {
      try {
        const response = await axios.get(`${API_BASE}/api/vcf/regions`, {
          params: { vcf_path: vcfPath }
        });
        setAvailableRegions(response.data.regions || []);
      } catch (err) {
        // if this fails, autocomplete just wont work, no big deal
        console.error('Failed to fetch regions for autocomplete:', err);
      }
    };

    fetchRegions();
  }, [vcfPath]);

  // keep track of scroll position as user scrolls
  useEffect(() => {
    const handleScroll = () => {
      scrollPositionRef.current = window.scrollY || document.documentElement.scrollTop;
    };

    window.addEventListener('scroll', handleScroll, { passive: true });
    return () => window.removeEventListener('scroll', handleScroll);
  }, []);

  useEffect(() => {
    if (!region || !vcfPath) {
      setRecord(null);
      return;
    }

    // save where we are scrolled to before switching regions
    const savedScrollPosition = scrollPositionRef.current || (window.scrollY || document.documentElement.scrollTop);
    // Ignore responses of regions the user already navigated away from
    const controller = new AbortController();

    const fetchRegionData = async () => {
      setLoading(true);
      setError(null);
      try {
        const response = await axios.get(`${API_BASE}/api/vcf/region/${encodeURIComponent(region)}`, {
          params: { vcf_path: vcfPath },
          signal: controller.signal,
        });
        if (controller.signal.aborted) return;
        setRecord(response.data.record);
        setInterpretation(response.data.interpretation || null);
      } catch (err: any) {
        if (axios.isCancel(err) || controller.signal.aborted) return;
        setError(err.response?.data?.detail || 'Failed to load region data');
        setRecord(null);
        setInterpretation(null);
      } finally {
        if (!controller.signal.aborted) {
          setLoading(false);
          // restore scroll position - try a few times since the DOM might not be ready yet
          const restoreScroll = () => {
            window.scrollTo({ top: savedScrollPosition, behavior: 'auto' });
          };
          restoreScroll();
          requestAnimationFrame(restoreScroll);
          setTimeout(restoreScroll, 10);
        }
      }
    };

    fetchRegionData();
    return () => controller.abort();
  }, [region, vcfPath]);

  const handleSearch = (query: string) => {
    setSearchQuery(query);
  };

  const handleSearchSubmit = async (selectedRegion?: string) => {
    const regionToSearch = selectedRegion || searchQuery;
    if (!regionToSearch || !onRegionSelect) return;
    
    const trimmedQuery = regionToSearch.trim();
    
    // Try to parse and validate the region format
    const regionPattern = /^([\w]+):(\d+)-(\d+)$/;
    const match = trimmedQuery.match(regionPattern);
    
    if (match) {
      // It's a valid region format
      onRegionSelect(trimmedQuery);
      setSearchQuery('');
    } else {
      // It might be a gene name - search for it
      try {
        const response = await axios.get(`${API_BASE}/api/pathogenic/search`, {
          params: { gene: trimmedQuery }
        });
        if (response.data.success && response.data.regions && response.data.regions.length > 0) {
          const firstRegion = response.data.regions[0];
          onRegionSelect(firstRegion.region);
          setSearchQuery('');
        } else {
          // Show error or message that no gene found
        }
      } catch (err) {
        console.error('Error searching by gene:', err);
      }
    }
  };


  if (loading) {
    return <div className="loading-message">Loading region data...</div>;
  }

  if (error) {
    return <div className="error-message">Error: {error}</div>;
  }

  if (!record) {
    return (
      <div className="region-visualization-container">
        <div style={{ marginBottom: '1rem' }}>
          <RegionSearchBar 
            value={searchQuery} 
            onChange={handleSearch}
            onSubmit={handleSearchSubmit}
            placeholder="Search region (e.g., chr1:1000-2000) or gene name"
            availableRegions={availableRegions}
          />
        </div>
        <div className="no-data-message">No data available for this region</div>
      </div>
    );
  }

  const panelProps = {
    interpretation,
    sequences: interpretationSequences(record),
    alleleLabels: interpretation && interpretation.alleles.length === 1 ? ['Allele'] : ['Allele 1', 'Allele 2'],
    chr: record.chr,
    trStart: record.tr_start,
    trEnd: record.tr_end,
    region,
    showTitle: false,
  };

  return (
    <div className="region-visualization-container">
      <div style={{ marginBottom: '1rem' }}>
        <RegionSearchBar 
          value={searchQuery} 
          onChange={handleSearch}
          onSubmit={handleSearchSubmit}
          placeholder={`Search region (e.g., ${record.chr}:${record.pos}-${record.stop}) or gene name`}
          availableRegions={availableRegions}
        />
      </div>
      
      <RegionInfoCard
        chr={record.chr}
        pos={record.pos}
        stop={record.stop}
        region={region}
        gene={interpretation?.gene}
        disease={interpretation?.disease}
        inheritance={interpretation?.inheritance}
        verdictLabel={interpretation ? VERDICT_LABEL[interpretation.verdict] || interpretation.verdict : undefined}
        verdictColor={interpretation ? VERDICT_COLOR[interpretation.verdict] : undefined}
        genotype={record.hemizygous && record.gt.includes('/') ? record.gt.split('/')[0] : record.gt}
        detail={<>
          {record.id !== region && <>ID {record.id} · </>}
          {record.tr_start !== undefined && record.tr_end !== undefined && (
            <span title="Repeat interval without the anchor base (1-based, inclusive)">repeat {record.chr}:{record.tr_start}-{record.tr_end} · </span>
          )}
          {record.tt_version && <>TandemTwister {record.tt_version}</>}
        </>}
        badges={<>
          {isLowQual(record) && <span className="deleted-badge" title="FILTER=LOWQUAL in the VCF">LOWQUAL</span>}
          {record.hemizygous && <span className="deleted-badge" style={{ background: '#6366F1' }} title="Male sample, chrX/chrY outside the pseudo-autosomal regions: one allele">Hemizygous</span>}
          {record.phased && <span className="deleted-badge" style={{ background: '#0EA5E9' }} title="Phased genotype (|)">Phased</span>}
          {interpretation?.methylation?.alleles.some(a => a.status === 'hyper') && (
            <span className="deleted-badge" style={{ background: '#7C3AED' }}
              title={`Hypermethylated allele: ${interpretation.methylation.alleles.filter(a => a.status === 'hyper').map(a => `${a.label} ${Math.round((a.mean_5mC || 0) * 100)}%`).join(', ')}`}>5mC ↑</span>
          )}
          {record.hpm != null && (
            <span className="deleted-badge" style={{ background: '#0F766E' }}
              title={`Homopolymer genotyped with the homopolymer model (-hpm). HPM ${record.hpm} is the posterior of this genotype under the model: it ranks calls (higher = more certain), but it is too high as a probability of being right. ONT reads of a homopolymer can all be off by the same 1 bp.`}>
              HPM {record.hpm.toFixed(2)}
            </span>
          )}
          {!!record.not_spanning && (
            <span className="deleted-badge" style={{ background: '#B45309' }}
              title={`${record.not_spanning} read${record.not_spanning > 1 ? 's' : ''} end inside the repeat and were not used: an allele may be longer than reported (common for large expansions).`}>
              {record.not_spanning} read{record.not_spanning > 1 ? 's' : ''} end in repeat
            </span>
          )}
          {record.somatic_run && (
            <span className="deleted-badge" style={{ background: '#7C3AED' }}
              title="VCF of tandemtwister somatic: it holds the two inherited alleles; mosaic lengths are in the Somatic & reads tab">
              Somatic run
            </span>
          )}
          {interpretation?.methylation?.allele_specific && (
            <span className="deleted-badge" style={{ background: '#D97706' }} title="The two alleles differ in CpG methylation">Allele-specific 5mC</span>
          )}
        </>}
      />

      {/* Sample alleles vs the population folder */}
      <div className="region-view-tabs" role="tablist">
        <button
          role="tab"
          aria-selected={activeViewTab === 'sequence'}
          className={`view-tab-button ${activeViewTab === 'sequence' ? 'active' : ''}`}
          onClick={() => setActiveViewTab('sequence')}
        >
          Alleles &amp; interpretation
        </button>
        <button
          role="tab"
          aria-selected={activeViewTab === 'population'}
          className={`view-tab-button ${activeViewTab === 'population' ? 'active' : ''}`}
          onClick={() => setActiveViewTab('population')}
          title={publicVcfFolder ? 'Compare with the loaded population folder' : 'Load population data in the sidebar first'}
        >
          Population{!publicVcfFolder && <span className="view-tab-hint"> · not loaded</span>}
        </button>
        {hasSideTables && (
          <button
            role="tab"
            aria-selected={activeViewTab === 'somatic'}
            className={`view-tab-button ${activeViewTab === 'somatic' ? 'active' : ''}`}
            onClick={() => setActiveViewTab('somatic')}
            title="TandemTwister v0.6.0: somatic mosaicism of each copy and every read at this locus"
          >
            {somaticStatus?.has_somatic ? 'Somatic & reads' : 'Reads'}
          </button>
        )}
      </div>

      {/* Keep all tabs mounted but hidden - prevents recalculation on tab switch */}
      <div className={`view-tab-content ${activeViewTab === 'sequence' ? 'tab-active' : 'tab-hidden'}`}>
        {/* Verdict first, then the alleles, then the supporting detail */}
        <PathogenicityPanel {...panelProps} part="summary" />
        {interpretation?.methylation && (
          <MethylationPanel
            methylation={interpretation.methylation}
            gene={interpretation.gene}
            chr={record.chr}
            trStart={record.tr_start}
            trEnd={record.tr_end}
            pathogenicMin={interpretation.ranges?.pathogenic_min}
            populationFolder={publicVcfFolder}
          />
        )}
        <RegionDisplay
          record={record}
          interpretation={interpretation}
          viewMode={viewMode}
          onViewModeChange={setViewMode}
        />
        <PathogenicityPanel {...panelProps} part="details" />
        <AnnotationPanel region={region} />
      </div>

      {hasSideTables && (
        <div className={`view-tab-content ${activeViewTab === 'somatic' ? 'tab-active' : 'tab-hidden'}`}>
          <SomaticLocusPanel
            vcfPath={vcfPath}
            region={region}
            active={activeViewTab === 'somatic'}
            somaticRun={record.somatic_run}
            isHomopolymer={record.is_homopolymer}
            vcfAlleleBp={[
              record.missing_h1 || !record.alt_allele1 ? null : record.alt_allele1.length - 1,
              record.ploidy === 1 || record.missing_h2 || !record.alt_allele2 ? null : record.alt_allele2.length - 1,
            ]}
          />
        </div>
      )}

      <div className={`view-tab-content ${activeViewTab === 'population' ? 'tab-active' : 'tab-hidden'}`}>
        <PopulationComparison 
          record={record} 
          region={region}
          publicVcfFolder={publicVcfFolder}
          interpretation={interpretation}
          vcfPath={vcfPath}
          onRegionSelect={onRegionSelect}
        />
      </div>
    </div>
  );
};

/** Allele sequences in the order of interpretation.alleles (h1, then h2 unless haploid/hemizygous). */
const interpretationSequences = (r: TRRecord): Array<string | null> => {
  const single = (r.ploidy ?? 2) === 1 || !!r.hemizygous;
  const seq = (missing: boolean | undefined, s: string) => (missing || !s || s === '.' ? null : s);
  const out = [seq(r.missing_h1, r.alt_allele1)];
  if (!single) out.push(seq(r.missing_h2, r.alt_allele2));
  return out;
};

interface RegionSearchBarProps {
  value: string;
  onChange: (value: string) => void;
  onSubmit: (selectedRegion?: string) => void;
  placeholder: string;
  availableRegions: string[];
  showAllWhenEmpty?: boolean; // Show all regions when input is empty (for filter mode)
}

const RegionSearchBar: React.FC<RegionSearchBarProps> = ({ 
  value, 
  onChange, 
  onSubmit, 
  placeholder,
  availableRegions,
  showAllWhenEmpty = false
}) => {
  const [showSuggestions, setShowSuggestions] = useState(false);
  const [highlightedIndex, setHighlightedIndex] = useState(-1);
  const [geneSearchResults, setGeneSearchResults] = useState<Array<{
    region: string;
    chr: string;
    start: number;
    end: number;
    gene: string;
    disease?: string;
    inheritance?: string;
    motif?: string;
    pathogenic_threshold?: number;
  }>>([]);
  const [isSearchingGene, setIsSearchingGene] = useState(false);
  const searchRef = useRef<HTMLDivElement>(null);
  const inputRef = useRef<HTMLInputElement>(null);

  // Check if query is a region format (chr:start-end) or a gene name
  const isRegionFormat = (query: string): boolean => {
    const regionPattern = /^([\w]+):(\d+)-(\d+)$/;
    return regionPattern.test(query.trim());
  };

  // Filter regions based on search query
  const filteredRegions = React.useMemo(() => {
    const query = value ? value.toLowerCase().trim() : '';
    
    // If no query and showAllWhenEmpty is true, show all available regions
    if (!query && showAllWhenEmpty) {
      // Show all available regions (which are already filtered if pathogenic filter is on)
      return availableRegions.slice(0, 50); // Show up to 50 when filter is active
    }
    
    // If no query and showAllWhenEmpty is false, return empty (original behavior)
    if (!query) {
      return [];
    }
    
    // If it's a region format, don't filter by substring
    if (isRegionFormat(value)) {
      return availableRegions.filter(region => region === value.trim()).slice(0, 1);
    }
    
    return availableRegions
      .filter(region => region.toLowerCase().includes(query))
      .slice(0, 10); // Limit to 10 suggestions
  }, [value, availableRegions, showAllWhenEmpty]);

  // Search by gene when query is not a region format
  useEffect(() => {
    const query = value.trim();
    if (!query || isRegionFormat(query)) {
      setGeneSearchResults([]);
      setIsSearchingGene(false);
      return;
    }

    // Debounce gene search
    const timeoutId = setTimeout(async () => {
      setIsSearchingGene(true);
      try {
        const response = await axios.get(`${API_BASE}/api/pathogenic/search`, {
          params: { gene: query }
        });
        if (response.data.success && response.data.regions) {
          setGeneSearchResults(response.data.regions.slice(0, 10)); // Limit to 10 results
        } else {
          setGeneSearchResults([]);
        }
      } catch (err) {
        console.error('Error searching by gene:', err);
        setGeneSearchResults([]);
      } finally {
        setIsSearchingGene(false);
      }
    }, 300); // 300ms debounce

    return () => clearTimeout(timeoutId);
  }, [value]);

  // Handle click outside to close suggestions
  useEffect(() => {
    const handleClickOutside = (event: MouseEvent) => {
      if (searchRef.current && !searchRef.current.contains(event.target as Node)) {
        setShowSuggestions(false);
      }
    };

    document.addEventListener('mousedown', handleClickOutside);
    return () => {
      document.removeEventListener('mousedown', handleClickOutside);
    };
  }, []);

  const handleInputChange = (newValue: string) => {
    onChange(newValue);
    setShowSuggestions(true);
    setHighlightedIndex(-1);
  };

  const handleSelectRegion = (selectedRegion: string) => {
    onChange(selectedRegion);
    setShowSuggestions(false);
    onSubmit(selectedRegion);
  };

  const allSuggestions = React.useMemo(() => {
    const suggestions: Array<{ type: 'region' | 'gene'; value: string; label: string; data?: any }> = [];
    
    // Add region suggestions
    filteredRegions.forEach(region => {
      suggestions.push({ type: 'region', value: region, label: region });
    });
    
    // Add gene search results
    geneSearchResults.forEach(result => {
      const label = `${result.region}${result.gene ? ` (${result.gene})` : ''}${result.disease ? ` - ${result.disease}` : ''}`;
      suggestions.push({ 
        type: 'gene', 
        value: result.region, 
        label,
        data: result
      });
    });
    
    return suggestions;
  }, [filteredRegions, geneSearchResults]);

  // Auto-show suggestions when filter is active and there are filtered regions
  useEffect(() => {
    if (showAllWhenEmpty && filteredRegions.length > 0) {
      setShowSuggestions(true);
    }
  }, [showAllWhenEmpty, filteredRegions.length]);

  const handleKeyDown = (e: React.KeyboardEvent<HTMLInputElement>) => {
    if (!showSuggestions || allSuggestions.length === 0) {
      if (e.key === 'Enter') {
        onSubmit();
      }
      return;
    }

    switch (e.key) {
      case 'ArrowDown':
        e.preventDefault();
        setHighlightedIndex(prev => 
          prev < allSuggestions.length - 1 ? prev + 1 : prev
        );
        break;
      case 'ArrowUp':
        e.preventDefault();
        setHighlightedIndex(prev => prev > 0 ? prev - 1 : -1);
        break;
      case 'Enter':
        e.preventDefault();
        if (highlightedIndex >= 0 && highlightedIndex < allSuggestions.length) {
          handleSelectRegion(allSuggestions[highlightedIndex].value);
        } else {
          onSubmit();
        }
        break;
      case 'Escape':
        setShowSuggestions(false);
        setHighlightedIndex(-1);
        break;
    }
  };

  return (
    <div className="region-search-bar-container" ref={searchRef}>
      <div className="region-search-bar">
        <div className="search-icon">🔍</div>
        <input
          ref={inputRef}
          data-region-search
          type="text"
          className="search-input"
          value={value}
          onChange={(e) => handleInputChange(e.target.value)}
          onFocus={() => setShowSuggestions(true)}
          onKeyDown={handleKeyDown}
          placeholder={placeholder}
        />
        {value && (
          <button 
            className="search-button"
            onClick={() => onSubmit()}
            title="Search region"
          >
            Go
          </button>
        )}
      </div>
      {showSuggestions && (allSuggestions.length > 0 || isSearchingGene) && (
        <div className="search-suggestions">
          {isSearchingGene && allSuggestions.length === 0 && (
            <div className="suggestion-item" style={{ fontStyle: 'italic', color: '#9ca3af' }}>
              Searching for gene...
            </div>
          )}
          {allSuggestions.map((suggestion, index) => (
            <div
              key={`${suggestion.type}-${suggestion.value}-${index}`}
              className={`suggestion-item ${index === highlightedIndex ? 'highlighted' : ''}`}
              onClick={() => handleSelectRegion(suggestion.value)}
              onMouseEnter={() => setHighlightedIndex(index)}
              title={suggestion.type === 'gene' && suggestion.data?.disease ? suggestion.data.disease : undefined}
            >
              {suggestion.type === 'gene' && <span style={{ marginRight: '8px' }}>🧬</span>}
              {suggestion.label}
            </div>
          ))}
          {!isSearchingGene && allSuggestions.length === 0 && value.trim() && (
            <div className="suggestion-item" style={{ fontStyle: 'italic', color: '#9ca3af' }}>
              No matches found. Try a region (e.g., chr1:1000-2000) or gene name.
            </div>
          )}
        </div>
      )}
    </div>
  );
};

const calculateMotifCoverage = (sequence: string, spans: string): number => {
  if (!sequence || !spans) return 0;
  const ranges = parseMotifRange(spans);
  let motifLength = 0;
  ranges.forEach(([start, end]) => {
    motifLength += (end - start + 1);
  });
  return sequence.length > 0 ? Math.round((motifLength / sequence.length) * 100) : 0;
};

const calculateMotifCount = (motifIds: string[]): number => {
  return motifIds.filter(id => id !== '.' && id !== '').length;
};

interface SequenceMetadata {
  length: number;
  motifCoverage: number;
  motifCount: number;
  supportingReads?: number;
  readsCombined?: boolean; // homozygous call: DP counts the reads of the whole locus
  methylation?: AlleleMethylation | null;
}

type ViewMode = 'sequence' | 'bar';

interface SequenceTrackProps {
  sequence: string;
  motifIds: string[];
  spans: string;
  label: string;
  metadata: SequenceMetadata;
  motifColors: { [key: number]: string };
  motifNames: string[];
  isReference?: boolean;
  /** Allele category from the interpretation engine (drives the frame colour). */
  interp?: AlleleInterpretation | null;
  viewMode?: ViewMode; // 'sequence' or 'bar'
  /** Bar view: length (bp) that spans the full width, shared by all tracks. */
  axisLength?: number;
}

const SequenceTrack: React.FC<SequenceTrackProps> = ({
  sequence,
  motifIds,
  spans,
  label,
  metadata,
  motifColors,
  motifNames,
  isReference = false,
  interp = null,
  viewMode = 'sequence',
  axisLength,
}) => {
  const scrollContainerRef = useRef<HTMLDivElement>(null);
  const sequenceRef = useRef<HTMLDivElement>(null);
  const hasSequence = !!sequence && sequence !== '.';
  const sequenceLength = hasSequence ? sequence.length : 0;
  const isLong = sequenceLength > LONG_ALLELE_BP;

  const segments = useMemo(
    () => (hasSequence ? buildSegments(sequenceLength, spans, motifIds) : []),
    [hasSequence, sequenceLength, spans, motifIds]);
  const blocks = useMemo(() => collapseRuns(segments), [segments]);
  const hasRuns = blocks.some(b => b.kind === 'run');

  // Long alleles start with repeat runs collapsed into (MOTIF)n blocks
  const [collapsed, setCollapsed] = useState(isLong);
  const [expandedRuns, setExpandedRuns] = useState<Set<number>>(new Set());
  useEffect(() => { setCollapsed(isLong); setExpandedRuns(new Set()); }, [isLong, spans]);

  const uniqueMarkers = markersFor(sequenceLength);
  // Ruler positions measured from the rendered segments (padding and collapsed blocks included)
  const [markerPx, setMarkerPx] = useState<number[] | null>(null);
  useLayoutEffect(() => {
    if (viewMode !== 'sequence' || !sequenceRef.current) return;
    const line = sequenceRef.current;
    const els = Array.from(line.querySelectorAll<HTMLElement>('[data-start]'));
    if (!els.length) { setMarkerPx(null); return; }
    const spansPx = els.map(el => {
      const cs = window.getComputedStyle(el);
      const padL = parseFloat(cs.paddingLeft) || 0;
      const padR = parseFloat(cs.paddingRight) || 0;
      return {
        start: Number(el.dataset.start), end: Number(el.dataset.end),
        left: el.offsetLeft + el.clientLeft + padL, width: Math.max(el.clientWidth - padL - padR, 0),
      };
    });
    const last = spansPx[spansPx.length - 1];
    const px = uniqueMarkers.map(pos => {
      if (pos > last.end) return last.left + last.width;
      const hit = spansPx.find(sp => pos >= sp.start && pos <= sp.end) || spansPx[0];
      return hit.left + ((pos - hit.start) / (hit.end - hit.start + 1)) * hit.width;
    });
    // Drop labels that would collide (collapsed runs squeeze many bp into a few px)
    const MIN_GAP = 44;
    const keep = px.map(() => true);
    let prev = -Infinity;
    px.forEach((x, i) => {
      if (i === px.length - 1) {
        // keep the end marker, drop the previous one instead if they collide
        for (let j = i - 1; j > 0 && x - px[j] < MIN_GAP; j--) keep[j] = false;
        return;
      }
      if (x - prev < MIN_GAP && i > 0) keep[i] = false; else prev = x;
    });
    setMarkerPx(px.map((x, i) => (keep[i] ? x : NaN)));
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [viewMode, blocks, collapsed, expandedRuns, sequenceLength]);

  if (!hasSequence) {
    return (
      <div className={`sequence-track ${isReference ? 'reference-track' : ''}`}>
        <div className="sequence-header">
          <div className="sequence-label-container">
            <span className="sequence-label">{label}</span>
          </div>
          <SequenceMetadataDisplay metadata={metadata} />
        </div>
        <div className="sequence-content no-sequence">No sequence data</div>
      </div>
    );
  }

  // Bar view: every track uses the same bp scale so lengths are comparable
  const barAxis = Math.max(axisLength || sequenceLength, sequenceLength, 1);
  const barMarkers = markersFor(barAxis);

  const motifColor = (id?: number) => (id !== undefined ? motifColors[id] : undefined) || '#cccccc';
  const motifName = (id?: number) => (id !== undefined && motifNames[id]) || `Motif ${id}`;

  // Frame colour from the interpretation: only intermediate and above are highlighted
  const category = !isReference && interp ? interp.category : undefined;
  const frameColor = category && (isNotable(category) || category === 'normal') ? CATEGORY_COLOR[category] : undefined;
  const frameStyle: React.CSSProperties = frameColor ? {
    border: `3px solid ${frameColor}`,
    borderRadius: '6px',
    boxShadow: isNotable(category) ? `0 0 8px ${frameColor}55` : undefined,
  } : {};
  const frameClass = category ? `allele-${category}` : '';
  const categoryBadge = category && interp && interp.units != null ? (
    <span className="deleted-badge" style={{ background: CATEGORY_COLOR[category] || '#64748B' }}
      title={`${interp.units} ${interp.disease_motif || ''} units in the main tract${interp.note ? ` — ${interp.note}` : ''}`}>
      {CATEGORY_LABEL[category] || category} · {interp.variant_unit ? `${interp.units} pathogenic unit${interp.units === 1 ? '' : 's'}` : `${interp.units} ${shortMotif(interp.disease_motif)}`}
    </span>
  ) : null;

  const header = (extra?: React.ReactNode) => (
    <div className="sequence-header">
      <div className="sequence-label-container">
        <span className="sequence-label">{label}</span>
        {categoryBadge}
        {extra}
      </div>
      <SequenceMetadataDisplay metadata={metadata} />
    </div>
  );

  // Render bar view
  if (viewMode === 'bar') {
    // Thousands of copies: one canvas instead of one DOM node per copy
    const useCanvas = isLong || segments.length > 400;
    return (
      <div
        className={`sequence-track bar-view ${isReference ? 'reference-track' : ''} ${frameClass}`}
        style={frameStyle}
      >
        {header()}
        <div className="bar-view-container">
          {useCanvas ? (
            <div className="bar-view-wrapper canvas" style={{ width: `${(sequenceLength / barAxis) * 100}%` }}>
              <AlleleBarCanvas segments={segments} sequenceLength={sequenceLength}
                motifColors={motifColors} motifNames={motifNames} />
            </div>
          ) : (
            <div className="bar-view-wrapper" style={{ width: `${(sequenceLength / barAxis) * 100}%` }}>
              {segments.map((seg, idx) => {
                const segLength = seg.end - seg.start + 1;
                const segWidthPercent = (segLength / sequenceLength) * 100;
                if (seg.type === 'interruption') {
                  return (
                    <div
                      key={idx}
                      className="bar-segment interruption"
                      style={{ width: `${segWidthPercent}%` }}
                      title={`Interruption\nPosition: ${seg.start + 1}-${seg.end + 1}\nLength: ${segLength} bp`}
                    />
                  );
                }
                return (
                  <div
                    key={idx}
                    className="bar-segment motif"
                    style={{
                      width: `${segWidthPercent}%`,
                      backgroundColor: motifColor(seg.motifId),
                      borderColor: `rgba(0, 0, 0, 0.4)`
                    }}
                    title={`${motifName(seg.motifId)}\nPosition: ${seg.start + 1}-${seg.end + 1}\nLength: ${segLength} bp`}
                  />
                );
              })}
            </div>
          )}

          <div className="bar-view-scale">
            <div className="scale-line" />
            {barMarkers.map((pos, idx) => (
              <div
                key={idx}
                className="scale-marker"
                style={{ left: `${(pos / barAxis) * 100}%` }}
              >
                <div className="scale-tick" />
                <div className="scale-label">{pos}</div>
              </div>
            ))}
          </div>
        </div>
      </div>
    );
  }

  const renderSegment = (seg: { start: number; end: number; type: string; motifId?: number }, key: string) => {
    const seq = sequence.substring(seg.start, seg.end + 1);
    if (seg.type === 'interruption') {
      return (
        <span
          key={key}
          data-start={seg.start}
          data-end={seg.end}
          className="sequence-segment interruption"
          title={`Interruption: ${seq}\nPosition: ${seg.start + 1}-${seg.end + 1}`}
        >
          {seq}
        </span>
      );
    }
    return (
      <span
        key={key}
        data-start={seg.start}
        data-end={seg.end}
        className="sequence-segment motif"
        style={{ backgroundColor: motifColor(seg.motifId), color: '#1f2937', borderColor: 'rgba(0, 0, 0, 0.25)' }}
        title={`${motifName(seg.motifId)}\nSequence: ${seq}\nPosition: ${seg.start + 1}-${seg.end + 1}\nLength: ${seg.end - seg.start + 1} bp`}
      >
        {seq}
      </span>
    );
  };

  const toggleRun = (first: number) => setExpandedRuns(prev => {
    const next = new Set(prev);
    if (next.has(first)) next.delete(first); else next.add(first);
    return next;
  });

  const renderBlock = (b: Block) => {
    if (b.kind === 'segment') return renderSegment(b.seg, `s${b.index}`);
    if (!collapsed || expandedRuns.has(b.first)) {
      const parts = b.segments.map((seg, k) => renderSegment(seg, `s${b.first + k}`));
      if (!collapsed) return parts;
      return (
        <React.Fragment key={`r${b.first}`}>
          <button type="button" className="run-collapse-handle" onClick={() => toggleRun(b.first)}
            title="Collapse this run">−</button>
          {parts}
        </React.Fragment>
      );
    }
    const name = motifName(b.motifId);
    return (
      <span
        key={`r${b.first}`}
        data-start={b.start}
        data-end={b.end}
        className="sequence-segment motif run-block"
        style={{ backgroundColor: motifColor(b.motifId), color: '#1f2937', borderColor: 'rgba(0, 0, 0, 0.35)' }}
        role="button"
        tabIndex={0}
        onClick={() => toggleRun(b.first)}
        onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); toggleRun(b.first); } }}
        title={`${b.copies} copies of ${name}\nPosition: ${b.start + 1}-${b.end + 1}\nLength: ${b.end - b.start + 1} bp\nClick to expand`}
      >
        ({name}){b.copies}
      </span>
    );
  };

  const runToggle = hasRuns ? (
    <button type="button" className="run-toggle"
      onClick={() => { setCollapsed(c => !c); setExpandedRuns(new Set()); }}
      title={collapsed ? 'Show every motif copy' : 'Collapse repeated copies into (motif)n blocks'}>
      {collapsed ? 'Expand runs' : 'Collapse runs'}
    </button>
  ) : null;

  // Render sequence view (default)
  return (
    <div
      className={`sequence-track ${isReference ? 'reference-track' : ''} ${frameClass}`}
      style={frameStyle}
    >
      {header()}
      {runToggle && <div className="run-toggle-row">{runToggle}</div>}

      <div
        className="sequence-scroll-container"
        ref={scrollContainerRef}
      >
        <div className="sequence-content-wrapper">
          <div className="sequence-line" ref={sequenceRef}>
            {blocks.map(renderBlock)}
          </div>

          <div className="sequence-scale">
            <div className="scale-line" />
            {uniqueMarkers.map((pos, idx) => (markerPx && Number.isNaN(markerPx[idx])) ? null : (
              <div
                key={idx}
                className={markerPx ? 'scale-marker measured' : 'scale-marker'}
                style={markerPx ? { left: `${markerPx[idx]}px` } : { left: `${(pos / sequenceLength) * 100}%` }}
              >
                <div className="scale-tick" />
                <div className="scale-label">{pos}</div>
              </div>
            ))}
          </div>
        </div>
      </div>
    </div>
  );
};

interface SequenceMetadataDisplayProps {
  metadata: SequenceMetadata;
}

const SequenceMetadataDisplay: React.FC<SequenceMetadataDisplayProps> = ({ metadata }) => {
  return (
    <div className="sequence-metadata">
      <div className="metadata-item">
        <span className="metadata-label">Length:</span>
        <span className="metadata-value">{metadata.length} bp</span>
      </div>
      <div className="metadata-item">
        <span className="metadata-label">Motif Coverage:</span>
        <span className="metadata-value">{metadata.motifCoverage}%</span>
      </div>
      <div className="metadata-item">
        <span className="metadata-label">Motif Count:</span>
        <span className="metadata-value">{metadata.motifCount}</span>
      </div>
      {metadata.supportingReads !== undefined && (
        <div className="metadata-item" title={metadata.readsCombined ? 'Homozygous call: TandemTwister reports one read count for the locus (both alleles together)' : 'Reads supporting this allele'}>
          <span className="metadata-label">{metadata.readsCombined ? 'Reads (locus):' : 'Reads:'}</span>
          <span className="metadata-value">{metadata.supportingReads}</span>
        </div>
      )}
      {metadata.methylation && (
        <div className="metadata-item" title={`Mean CpG 5mC probability of this allele (MF), from ${metadata.methylation.cpg_calls ?? 0} CpG calls in ${metadata.methylation.reads ?? 0} reads`}>
          <span className="metadata-label">5mC:</span>
          <span className="metadata-value">
            {metadata.methylation.mean_5mC === null || metadata.methylation.mean_5mC === undefined
              ? 'no CpG calls'
              : `${Math.round(metadata.methylation.mean_5mC * 100)}% (${metadata.methylation.reads ?? 0} reads)`}
          </span>
        </div>
      )}
    </div>
  );
};

interface RegionDisplayProps {
  record: TRRecord;
  interpretation?: Interpretation | null;
  viewMode: ViewMode;
  onViewModeChange: (mode: ViewMode) => void;
}

type AlleleState = 'present' | 'deleted' | 'nocall' | 'absent';

/** What to draw for one haplotype of a (possibly haploid / no-call) record. */
const alleleState = (record: TRRecord, hap: 1 | 2): AlleleState => {
  const ploidy = record.ploidy ?? 2;
  if (hap === 2 && (ploidy === 1 || record.hemizygous)) return 'absent';
  const missing = hap === 1 ? record.missing_h1 : record.missing_h2;
  if (missing || record.gt === './.' || record.gt === '.') return 'nocall';
  const cn = hap === 1 ? record.CN_H1 : record.CN_H2;
  const seq = hap === 1 ? record.alt_allele1 : record.alt_allele2;
  if (cn === '0') return 'deleted';
  if (!seq || seq === '.') return 'nocall';
  return 'present';
};

const PlaceholderTrack: React.FC<{ label: string; badge: string; message: string; className?: string }> = ({ label, badge, message, className = 'deleted-allele' }) => (
  <div className={`sequence-track ${className}`}>
    <div className="sequence-header">
      <div className="sequence-label-container">
        <span className="sequence-label">{label}</span>
        <span className="deleted-badge">{badge}</span>
      </div>
    </div>
    <div className="sequence-content deleted-content">
      <div className="deleted-message">{message}</div>
    </div>
  </div>
);

const RegionDisplay: React.FC<RegionDisplayProps> = ({ record, interpretation, viewMode, onViewModeChange }) => {

  const motifColorMap = buildMotifColorMap(record.motifs);
  const ploidy = record.ploidy ?? 2;
  const singleAllele = ploidy === 1 || !!record.hemizygous;
  const meth = record.methylation || null;

  const refMetadata: SequenceMetadata = {
    length: record.ref_allele?.length || 0,
    motifCoverage: calculateMotifCoverage(record.ref_allele, record.spans[0] || ''),
    motifCount: calculateMotifCount(record.motif_ids_ref),
  };

  const h1Metadata: SequenceMetadata = {
    length: record.alt_allele1?.length || 0,
    motifCoverage: calculateMotifCoverage(record.alt_allele1, record.spans[1] || ''),
    motifCount: calculateMotifCount(record.motif_ids_h1),
    supportingReads: record.supported_reads_h1,
    readsCombined: !!record.dp_combined,
    methylation: meth ? meth[0] : null,
  };

  const h2Metadata: SequenceMetadata = {
    length: record.alt_allele2?.length || 0,
    motifCoverage: calculateMotifCoverage(record.alt_allele2, record.spans[2] || ''),
    motifCount: calculateMotifCount(record.motif_ids_h2),
    supportingReads: record.supported_reads_h2,
    readsCombined: !!record.dp_combined,
    methylation: meth && meth.length > 1 ? meth[1] : null,
  };

  // interpretation.alleles: [h1] for haploid / hemizygous calls, else [h1, h2]
  const interpOf = (hap: 1 | 2): AlleleInterpretation | null =>
    interpretation?.alleles?.[singleAllele ? 0 : hap - 1] ?? null;
  // Bar view: one bp scale for the reference and both alleles
  const axisLength = Math.max(
    record.ref_allele?.length || 0,
    alleleState(record, 1) === 'present' ? record.alt_allele1?.length || 0 : 0,
    alleleState(record, 2) === 'present' ? record.alt_allele2?.length || 0 : 0,
  );

  const renderAllele = (hap: 1 | 2) => {
    const state = alleleState(record, hap);
    const label = singleAllele ? (record.hemizygous ? 'Allele (hemizygous)' : 'Allele (haploid)') : `Allele ${hap}`;
    if (state === 'absent') return null;
    if (state === 'nocall') {
      return <PlaceholderTrack label={label} badge="No call" className="deleted-allele nocall-allele"
        message="No genotype at this locus (./.), e.g. no spanning reads. This is missing data, not a deletion." />;
    }
    if (state === 'deleted') {
      return <PlaceholderTrack label={label} badge="Deleted" message="The repeat is deleted on this allele (CN = 0)." />;
    }
    const motifIds = hap === 1 ? record.motif_ids_h1 : record.motif_ids_h2;
    return (
      <SequenceTrack
        sequence={hap === 1 ? record.alt_allele1 : record.alt_allele2}
        motifIds={motifIds}
        spans={record.spans[hap] || ''}
        label={label}
        metadata={hap === 1 ? h1Metadata : h2Metadata}
        motifColors={motifColorMap}
        motifNames={record.motifs}
        interp={interpOf(hap)}
        viewMode={viewMode}
        axisLength={axisLength}
      />
    );
  };

  return (
    <div className="region-visualization">
      <div className="alleles-toolbar">
        <h3 className="alleles-title">Alleles</h3>
        <div className="alleles-stats">
          <span title="Copy number of the reference allele">Ref <strong>{record.ref_CN ?? '—'}</strong></span>
          <span>{singleAllele ? 'Allele' : 'H1'} <strong>{record.CN_H1 ?? '—'}</strong></span>
          {!singleAllele && <span>H2 <strong>{record.CN_H2 ?? '—'}</strong></span>}
          <span className="alleles-stats-unit">copies</span>
        </div>
        <div className="alleles-legend" aria-label="Motif legend">
          {record.motifs.map((motif, idx) => (
            <span key={idx} className="legend-item compact" title={`${motif.length} bp motif`}>
              <span className="legend-color" style={{ backgroundColor: motifColorMap[idx] }} />
              <span className="legend-text">{motif}</span>
            </span>
          ))}
          <span className="legend-item compact">
            <span className="legend-color interruption" />
            <span className="legend-text">Interruption</span>
          </span>
        </div>
        <div className="view-mode-buttons compact" role="group" aria-label="Display mode">
          <button
            className={`view-mode-btn ${viewMode === 'sequence' ? 'active' : ''}`}
            onClick={() => onViewModeChange('sequence')}
            title="Show the DNA sequence with colour-coded motifs"
          >
            Sequence
          </button>
          <button
            className={`view-mode-btn ${viewMode === 'bar' ? 'active' : ''}`}
            onClick={() => onViewModeChange('bar')}
            title="Show motifs as coloured bars on a shared bp scale (lengths are comparable between tracks)"
          >
            Bar
          </button>
        </div>
      </div>

      <div className="sequences-container">
        <SequenceTrack
          sequence={record.ref_allele}
          motifIds={record.motif_ids_ref}
          spans={record.spans[0] || ''}
          label="Reference"
          metadata={refMetadata}
          motifColors={motifColorMap}
          motifNames={record.motifs}
          isReference={true}
          viewMode={viewMode}
          axisLength={axisLength}
        />
        {renderAllele(1)}
        {renderAllele(2)}
      </div>
    </div>
  );
};

export default RegionVisualization;
export { RegionSearchBar };
