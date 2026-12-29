import React, { useState, useEffect, useRef, useCallback } from 'react';
import axios from 'axios';
import './App.css';
import Sidebar from './components/Sidebar';
import MainContent from './components/MainContent';
import FilterPanel from './components/FilterPanel';
import LocusNavigator from './components/LocusNavigator';
import { VCFData, FilterResponse } from './types';

// API base URL - works both locally and through SSH forwarding
// When accessing via SSH forwarding, use localhost since ports are forwarded
import { API_BASE } from './lib/api';
import { askConfirm, askText, clearErrors, errorText, notify } from './lib/notify';
import { DataMode, RecentData, rememberData } from './lib/recentData';
import { sessionData, useSessions } from './lib/sessions';
import { compareRegions, overlapping } from './lib/regions';

type AppMode = 'individual' | 'cohort-read' | 'cohort-assembly';

// Cache structure for mode-specific state
interface ModeCache {
  // Individual mode cache
  individual: {
    vcfPath: string;
    vcfData: VCFData | null;
    selectedGenotypes: string[];
    availableGenotypes: string[];
    availableChromosomes: string[];
    regions: FilterResponse | null;
    currentPage: number;
    selectedRegion: string;
    publicVcfFolder: string;
  };
  // Cohort mode cache (shared between read and assembly)
  'cohort-read': {
    cohortFolder: string;
    publicVcfFolder: string;
    selectedRegion: string;
    cohortAvailableRegions: string[];
  };
  'cohort-assembly': {
    cohortFolder: string;
    publicVcfFolder: string;
    selectedRegion: string;
    cohortAvailableRegions: string[];
  };
}

const LAST_STATE_KEY = 'proletract_last_state';

const App: React.FC = () => {
  const [mode, setMode] = useState<AppMode>('individual');
  const [vcfPath, setVcfPath] = useState<string>('');
  const [vcfData, setVcfData] = useState<VCFData | null>(null);
  const [selectedGenotypes, setSelectedGenotypes] = useState<string[]>([]);
  const [availableGenotypes, setAvailableGenotypes] = useState<string[]>([]);
  const [availableChromosomes, setAvailableChromosomes] = useState<string[]>([]);
  const [regions, setRegions] = useState<FilterResponse | null>(null);
  // Advanced filter criteria currently applied (null = only the genotype filter).
  // Paging and next/previous must re-use them, otherwise they silently drop the filter.
  const [activeCriteria, setActiveCriteria] = useState<any | null>(null);
  const [currentPage, setCurrentPage] = useState(0);
  const [loading, setLoading] = useState(false);
  const [selectedRegion, setSelectedRegion] = useState<string>('');
  const [publicVcfFolder, setPublicVcfFolder] = useState<string>('');
  const [cohortFolder, setCohortFolder] = useState<string>('');
  // Loci of the loaded cohort, in genome order
  const [cohortAvailableRegions, setCohortAvailableRegions] = useState<string[]>([]);
  const [loadingCohortRegions, setLoadingCohortRegions] = useState(false);
  const [cohortFiles, setCohortFiles] = useState<Record<string, number>>({}); // folder -> number of VCF files
  const cohortFetch = useRef<string | null>(null); // folder whose loci are being read
  const [browseRequest, setBrowseRequest] = useState(0);
  const [showFilterPanel, setShowFilterPanel] = useState(false);
  const [filterClearKey, setFilterClearKey] = useState(0);

  const { sessions, save: saveSession, remove: removeSession } = useSessions();
  const isRestoringFromSession = useRef(false);

  // Current state, for a session and for a page reload
  const getSessionData = useCallback(() => ({
    vcfPath: vcfPath || '',
    selectedRegion: selectedRegion || '',
    selectedGenotypes: selectedGenotypes || [],
    publicVcfFolder: publicVcfFolder || '',
    cohortFolder: cohortFolder || '',
    mode: mode as 'individual' | 'cohort-read' | 'cohort-assembly',
  }), [vcfPath, selectedRegion, selectedGenotypes, publicVcfFolder, cohortFolder, mode]);

  // Restore a saved session, or the state before a page reload
  const handleSessionLoadRequested = useCallback((session: { vcfPath?: string; selectedRegion?: string; selectedGenotypes?: string[]; publicVcfFolder?: string; cohortFolder?: string; mode?: string }) => {
    if (isRestoringFromSession.current) return;
    isRestoringFromSession.current = true;
    const targetMode = (session.mode === 'cohort-read' || session.mode === 'cohort-assembly') ? session.mode as AppMode : 'individual';
    setMode(targetMode);
    setVcfPath(session.vcfPath || '');
    setSelectedRegion(session.selectedRegion || '');
    setSelectedGenotypes(session.selectedGenotypes || []);
    setPublicVcfFolder(session.publicVcfFolder || '');
    setCohortFolder(session.cohortFolder || '');
    const folder = session.publicVcfFolder || session.cohortFolder || '';
    if (session.vcfPath && targetMode === 'individual') {
      // a file that was moved or deleted must not count as the open one
      loadVCF(session.vcfPath, session.selectedRegion || undefined).then(ok => { if (!ok) setVcfPath(''); });
    } else if (folder && (targetMode === 'cohort-read' || targetMode === 'cohort-assembly')) {
      loadCohortFolder(folder, true, targetMode as DataMode).then(ok => { if (!ok) { setCohortFolder(''); setPublicVcfFolder(''); } });
    }
    isRestoringFromSession.current = false;
  }, []);

  // Remember the working state so a page reload brings the user back to it
  useEffect(() => {
    if (isRestoringFromSession.current) return;
    if (!vcfPath && !cohortFolder && !publicVcfFolder) return;
    try { localStorage.setItem(LAST_STATE_KEY, JSON.stringify(getSessionData())); } catch { /* storage full or blocked */ }
  }, [getSessionData, vcfPath, cohortFolder, publicVcfFolder]);
  useEffect(() => {
    try {
      const last = JSON.parse(localStorage.getItem(LAST_STATE_KEY) || 'null');
      if (last && (last.vcfPath || last.cohortFolder || last.publicVcfFolder)) handleSessionLoadRequested(last);
    } catch { /* ignore a corrupt entry */ }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const saveCurrentSession = async () => {
    const state = getSessionData();
    const name = await askText({ title: 'Save as a session', label: 'Name', value: sessionData(state).replace(/\.vcf(\.gz)?$/, ''), confirm: 'Save session' });
    if (!name) return;
    if (sessions.some(s => s.name === name)
      && !await askConfirm({ title: 'Replace the saved session?', message: `“${name}” exists already.`, confirm: 'Replace session' })) return;
    if (saveSession(name, state)) notify.success(`Session “${name}” saved.`);
  };

  // Cache for mode-specific state
  const modeCache = useRef<ModeCache>({
    individual: {
      vcfPath: '',
      vcfData: null,
      selectedGenotypes: [],
      availableGenotypes: [],
      availableChromosomes: [],
      regions: null,
      currentPage: 0,
      selectedRegion: '',
      publicVcfFolder: ''
    },
    'cohort-read': {
      cohortFolder: '',
      publicVcfFolder: '',
      selectedRegion: '',
      cohortAvailableRegions: []
    },
    'cohort-assembly': {
      cohortFolder: '',
      publicVcfFolder: '',
      selectedRegion: '',
      cohortAvailableRegions: []
    }
  });

  /** Load a VCF; it becomes the active one only when that worked. */
  const loadVCF = async (pathToUse: string, restoreRegion?: string): Promise<boolean> => {
    if (!pathToUse) return false;
    
    setLoading(true);
    try {
      const response = await axios.post(`${API_BASE}/api/vcf/load`, {
        vcf_path: pathToUse
      });
      
      if (!restoreRegion) setSelectedRegion('');
      setVcfPath(pathToUse);
      setVcfData({
        path: pathToUse,
        totalRegions: response.data.total_regions ?? null,
        availableGenotypes: response.data.available_genotypes ?? [],
        availableChromosomes: response.data.available_chromosomes ?? []
      });
      
      setAvailableGenotypes(response.data.available_genotypes ?? []);
      setAvailableChromosomes(response.data.available_chromosomes ?? []);
      setSelectedGenotypes(response.data.available_genotypes ?? []);
      
      // Load first page (builds index on first use when lazy-loaded)
      setActiveCriteria(null);
      // When restoring a region, open the page that contains it so the locus
      // navigator and the page list agree with the selection.
      let startPage = 0;
      if (restoreRegion) {
        try {
          const pageRes = await axios.get(`${API_BASE}/api/vcf/region-page`, {
            params: { vcf_path: pathToUse, region: restoreRegion, page_size: 50 },
          });
          if (pageRes.data?.success) startPage = pageRes.data.page ?? 0;
          if (pageRes.data?.region) restoreRegion = pageRes.data.region; // as the VCF names it
        } catch {
          // region not in this VCF; fall back to the first page
        }
      }
      await filterRegions(response.data.available_genotypes ?? [], startPage, restoreRegion, false, pathToUse);
      if (restoreRegion) setSelectedRegion(restoreRegion);
      clearErrors();
      rememberData(pathToUse, 'individual');
      return true;
    } catch (error: any) {
      console.error('Error loading VCF:', error);
      notify.error(errorText(error));
      return false;
    } finally {
      setLoading(false);
    }
  };

  const filterRegions = async (genotypes: string[], page: number, preserveSelectedRegion?: string, selectLastRegion?: boolean, overrideVcfPath?: string) => {
    const pathToUse = overrideVcfPath ?? vcfPath;
    if (!pathToUse) return;
    
    setLoading(true);
    try {
      const response = await axios.post<FilterResponse>(`${API_BASE}/api/vcf/filter`, {
        vcf_path: pathToUse,
        genotype_filter: genotypes.length === availableGenotypes.length ? null : genotypes,
        page: page,
        page_size: 50
      });
      
      setRegions(response.data);
      setCurrentPage(page);
      // Lazy load: first filter builds index and returns available_genotypes
      if (response.data.available_genotypes?.length) {
        setAvailableGenotypes(response.data.available_genotypes);
        setSelectedGenotypes(response.data.available_genotypes);
      }
      
      // If we're preserving a selected region and it's on this page, keep it
      // If selectLastRegion is true, select the last region on the page
      // Otherwise, select the first region on the page
      if (preserveSelectedRegion) {
        const regionOnPage = response.data.records.find(r => r.region === preserveSelectedRegion);
        if (regionOnPage) {
          setSelectedRegion(preserveSelectedRegion);
        } else if (response.data.records.length > 0) {
          setSelectedRegion(response.data.records[0].region);
        }
      } else if (selectLastRegion && response.data.records.length > 0) {
        setSelectedRegion(response.data.records[response.data.records.length - 1].region);
      } else if (response.data.records.length > 0) {
        setSelectedRegion(response.data.records[0].region);
      }
    } catch (error: any) {
      console.error('Error filtering regions:', error);
      notify.error(errorText(error));
    } finally {
      setLoading(false);
    }
  };

  // Advanced filter function
  const hasCriteria = (c: any): boolean =>
    !!c && Object.values(c).some(v => v !== undefined && v !== null && v !== false && !(Array.isArray(v) && v.length === 0));

  const handleAdvancedFilter = async (
    criteria: any,
    page: number = 0,
    selection: { preserve?: string; selectLast?: boolean; selectIndex?: number } = {}
  ) => {
    if (!vcfPath) {
      return;
    }
    setActiveCriteria(hasCriteria(criteria) ? criteria : null);
    
    setLoading(true);
    try {
      // Collect annotations from localStorage for filtering
      let annotatedRegions = new Set<string>();
      if (criteria.hasAnnotations || criteria.annotationTags) {
        try {
          // Try both storage keys (for compatibility)
          const stored1 = localStorage.getItem('proletract_annotations');
          if (stored1) {
            const allAnnotations = JSON.parse(stored1);
            if (Array.isArray(allAnnotations)) {
              allAnnotations.forEach((ann: any) => {
                if (ann.region) {
                  if (criteria.hasAnnotations) {
                    annotatedRegions.add(ann.region);
                  } else if (criteria.annotationTags && criteria.annotationTags.length > 0) {
                    const annTags = ann.tags || [];
                    if (criteria.annotationTags.some((tag: string) => annTags.includes(tag))) {
                      annotatedRegions.add(ann.region);
                    }
                  }
                }
              });
            }
          }
          // Also check individual region annotations
          for (let i = 0; i < localStorage.length; i++) {
            const key = localStorage.key(i);
            if (key && key.startsWith('annotation_')) {
              let ann: any = {};
              try {
                ann = JSON.parse(localStorage.getItem(key) || '{}') || {};
              } catch {
                continue; // one corrupt entry must not abort the whole filter
              }
              if (ann.region) {
                if (criteria.hasAnnotations) {
                  annotatedRegions.add(ann.region);
                } else if (criteria.annotationTags && criteria.annotationTags.length > 0) {
                  const annTags = ann.tags || [];
                  if (criteria.annotationTags.some((tag: string) => annTags.includes(tag))) {
                    annotatedRegions.add(ann.region);
                  }
                }
              }
            }
          }
        } catch (err) {
          console.error('Error loading annotations from localStorage:', err);
        }
      }
      
      const apiPayload = {
        vcf_path: vcfPath,
        motif_size_min: criteria.motifSizeMin,
        motif_size_max: criteria.motifSizeMax,
        cn_min: criteria.cnMin,
        cn_max: criteria.cnMax,
        chromosomes: criteria.chromosomes,
        genotypes: criteria.genotypes,
        pathogenic_only: criteria.pathogenicOnly || false,
        catalog_only: criteria.catalogOnly || false,
        clinical_verdicts: criteria.clinicalVerdicts?.length ? criteria.clinicalVerdicts : null,
        has_annotations: false, // We'll filter on frontend for annotations
        annotation_tags: criteria.annotationTags,
        // null = no annotation filter; [] = annotation filter active but nothing annotated
        annotated_regions: (criteria.hasAnnotations || criteria.annotationTags?.length) ? Array.from(annotatedRegions) : null,
        page: page,
        page_size: 50
      };
      
      const response = await axios.post<FilterResponse>(`${API_BASE}/api/vcf/filter-advanced`, apiPayload);
      
      setRegions(response.data);
      setCurrentPage(page);
      if (response.data.available_genotypes?.length) {
        setAvailableGenotypes(response.data.available_genotypes);
        setSelectedGenotypes(response.data.available_genotypes);
      }
      
      // Update selected genotypes if filter includes genotypes
      if (criteria.genotypes && criteria.genotypes.length > 0) {
        setSelectedGenotypes(criteria.genotypes);
      }
      
      // Select a region on the page (first by default)
      const recs = response.data.records;
      if (recs.length > 0) {
        if (selection.preserve && recs.some(r => r.region === selection.preserve)) {
          setSelectedRegion(selection.preserve);
        } else if (selection.selectIndex !== undefined && selection.selectIndex < recs.length) {
          setSelectedRegion(recs[selection.selectIndex].region);
        } else if (selection.selectLast) {
          setSelectedRegion(recs[recs.length - 1].region);
        } else {
          setSelectedRegion(recs[0].region);
        }
      } else {
        // the locus bar says that nothing matches
        setSelectedRegion('');
      }
    } catch (error: any) {
      console.error('Error applying advanced filter:', error);
      notify.error(errorText(error));
    } finally {
      setLoading(false);
    }
  };

  // Criteria set from the locus bar: keep the filter drawer in sync, then filter
  const applyCriteria = async (criteria: any) => {
    if (hasCriteria(criteria)) localStorage.setItem('filter_criteria_current', JSON.stringify(criteria));
    else localStorage.removeItem('filter_criteria_current');
    setFilterClearKey(k => k + 1);
    await handleAdvancedFilter(criteria, 0);
  };

  // Page through whatever filter is active (advanced criteria or genotypes only)
  const goToPage = (page: number, preserve?: string, selectLast?: boolean, selectIndex?: number) => {
    if (activeCriteria) {
      return handleAdvancedFilter(activeCriteria, page, { preserve, selectLast, selectIndex });
    }
    return filterRegions(selectedGenotypes, page, preserve, selectLast);
  };

  // Jump to a specific region number (1-indexed)
  const handleJumpToRegion = async (regionNumber: number) => {
    if (!regions || !vcfPath) return;
    
    // Convert to 0-indexed
    const regionIndex = regionNumber - 1;
    
    // Validate range
    if (regionIndex < 0 || regionIndex >= regions.total_matching) {
      notify.info(`Enter a number from 1 to ${regions.total_matching.toLocaleString('en-US')}.`);
      return;
    }
    
    if (activeCriteria) {
      // region-by-index only knows the genotype filter; with advanced criteria
      // the page/offset follow directly from the index.
      await goToPage(Math.floor(regionIndex / 50), undefined, false, regionIndex % 50);
      return;
    }

    try {
      const genotypeFilter = selectedGenotypes.length === availableGenotypes.length 
        ? null 
        : selectedGenotypes.join(',');
      
      const response = await axios.get(`${API_BASE}/api/vcf/region-by-index`, {
        params: {
          vcf_path: vcfPath,
          region_index: regionIndex,
          genotype_filter: genotypeFilter,
          page_size: 50
        }
      });
      
      if (response.data.success && response.data.region) {
        const targetPage = response.data.page;
        // Navigate to that page and select the region
        await filterRegions(selectedGenotypes, targetPage, response.data.region);
      }
    } catch (error: any) {
      console.error('Error finding region by index:', error);
      notify.error(errorText(error));
    }
  };

  // Navigate to next region (single step)
  const handleNextRegion = () => {
    if (!regions || !selectedRegion) return;
    
    const currentIndex = regions.records.findIndex(r => r.region === selectedRegion);
    
    if (currentIndex === -1) {
      if (regions.records.length > 0) {
        setSelectedRegion(regions.records[0].region);
      }
      return;
    }
    
    if (currentIndex < regions.records.length - 1) {
      setSelectedRegion(regions.records[currentIndex + 1].region);
    } else if (currentPage < regions.total_pages - 1) {
      goToPage(currentPage + 1);
    }
  };

  // Navigate to previous region (single step)
  const handlePreviousRegion = async () => {
    if (!regions || !selectedRegion) return;
    
    const currentIndex = regions.records.findIndex(r => r.region === selectedRegion);
    
    if (currentIndex === -1) {
      if (regions.records.length > 0) {
        setSelectedRegion(regions.records[regions.records.length - 1].region);
      }
      return;
    }
    
    if (currentIndex > 0) {
      setSelectedRegion(regions.records[currentIndex - 1].region);
    } else if (currentPage > 0) {
      await goToPage(currentPage - 1, undefined, true);
    }
  };

  // Open a locus by its region. Catalog and typed coordinates rarely equal the
  // region of the record in the VCF, so the server finds the locus that overlaps.
  const handleRegionSelect = async (region: string) => {
    if (isCohortMode || !vcfPath || !regions || regions.records.some(r => r.region === region)) {
      setSelectedRegion(region);
      return;
    }
    // with advanced criteria the page is unknown: only the locus itself is looked up
    const genotypeFilter = activeCriteria || selectedGenotypes.length === availableGenotypes.length
      ? null : selectedGenotypes.join(',');
    try {
      const { data } = await axios.get(`${API_BASE}/api/vcf/region-page`, {
        params: { vcf_path: vcfPath, region, genotype_filter: genotypeFilter, page_size: 50 },
      });
      if (data.success && !activeCriteria) await filterRegions(selectedGenotypes, data.page, data.region);
      setSelectedRegion(data.region);
    } catch (error: any) {
      notify.error(errorText(error));
    }
  };

  const openRecent = (item: RecentData) => {
    if (item.mode !== mode) handleModeChange(item.mode);
    if (item.mode === 'individual') loadVCF(item.path);
    else loadCohortFolder(item.path, true, item.mode);
  };

  const loadPublicVCF = async (folder: string): Promise<boolean> => {
    if (!folder) return false;
    setLoading(true);
    try {
      const response = await axios.post(`${API_BASE}/api/population/load`, { folder_path: folder });
      if (response.data.success && response.data.file_count > 0) {
        setPublicVcfFolder(folder);  // activates population comparison for this folder
        return true;
      }
      notify.error('There are no VCF files in that folder.');
      return false;
    } catch (error: any) {
      console.error('Error loading population VCF files:', error);
      notify.error(errorText(error));
      return false;
    } finally {
      setLoading(false);
    }
  };

  const loadCohortFolder = async (folder: string, quiet = false, kind: DataMode = mode): Promise<boolean> => {
    if (!folder) return false;
    setLoading(true);
    try {
      const response = await axios.post(`${API_BASE}/api/population/load`, { folder_path: folder });
      if (!response.data.success) return false;
      clearErrors();
      setCohortAvailableRegions([]);
      setPublicVcfFolder(folder);
      setCohortFolder(folder);
      if (kind !== 'individual') rememberData(folder, kind);
      setCohortFiles(prev => ({ ...prev, [folder]: response.data.file_count }));
      if (!quiet) notify.success(`Loaded ${response.data.file_count.toLocaleString('en-US')} VCF files.`);
      fetchCohortRegions(folder);
      return true;
    } catch (error: any) {
      console.error('Error loading cohort VCF files:', error);
      notify.error(errorText(error));
      return false;
    } finally {
      setLoading(false);
    }
  };

  // Loci of the cohort. Slow for large folders, so a request already running is not repeated.
  const fetchCohortRegions = async (folder: string) => {
    if (!folder || cohortFetch.current === folder) return;
    cohortFetch.current = folder;
    setLoadingCohortRegions(true);
    try {
      const response = await axios.get(`${API_BASE}/api/population/regions`, { params: { folder_path: folder } });
      if (cohortFetch.current !== folder) return; // another folder or mode was opened meanwhile
      const loci: string[] = [...(response.data.regions || [])].sort(compareRegions);
      setCohortAvailableRegions(loci);
      // Keep the locus if this cohort has it, else start with the first one
      if (loci.length > 0) {
        setSelectedRegion(prev => (prev && (loci.includes(prev) || overlapping(loci, prev)) ? prev : loci[0]));
      }
    } catch (error: any) {
      if (cohortFetch.current === folder) notify.error(errorText(error));
    } finally {
      if (cohortFetch.current === folder) {
        cohortFetch.current = null;
        setLoadingCohortRegions(false);
      }
    }
  };

  // Helper to check if current mode is any cohort mode
  const isCohortMode = mode === 'cohort-read' || mode === 'cohort-assembly';

  // Keep individual mode cache updated
  useEffect(() => {
    if (mode === 'individual') {
      modeCache.current.individual = {
        vcfPath,
        vcfData,
        selectedGenotypes,
        availableGenotypes,
        availableChromosomes,
        regions,
        currentPage,
        selectedRegion,
        publicVcfFolder
      };
    }
  }, [mode, vcfPath, vcfData, selectedGenotypes, availableGenotypes, availableChromosomes, regions, currentPage, selectedRegion, publicVcfFolder]);

  // Keep cohort mode cache updated
  useEffect(() => {
    if (isCohortMode) {
      modeCache.current[mode] = {
        cohortFolder,
        publicVcfFolder,
        selectedRegion,
        cohortAvailableRegions
      };
    }
  }, [mode, cohortFolder, publicVcfFolder, selectedRegion, cohortAvailableRegions, isCohortMode]);

  // Fetch regions when cohort folder changes (only if not already cached)
  useEffect(() => {
    if (isCohortMode) {
      const cohortFolderPath = publicVcfFolder || cohortFolder;
      if (cohortFolderPath && cohortAvailableRegions.length === 0) {
        fetchCohortRegions(cohortFolderPath);
      } else if (!cohortFolderPath) {
        setCohortAvailableRegions([]);
      }
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [mode, publicVcfFolder, cohortFolder, isCohortMode]);

  // Save current mode state to cache before switching
  const saveCurrentModeState = () => {
    if (mode === 'individual') {
      modeCache.current.individual = {
        vcfPath,
        vcfData,
        selectedGenotypes,
        availableGenotypes,
        availableChromosomes,
        regions,
        currentPage,
        selectedRegion,
        publicVcfFolder
      };
    } else if (isCohortMode) {
      modeCache.current[mode] = {
        cohortFolder,
        publicVcfFolder,
        selectedRegion,
        cohortAvailableRegions
      };
    }
  };

  // Restore state from cache when switching to a mode
  const restoreModeState = (targetMode: AppMode) => {
    if (targetMode === 'individual') {
      const cached = modeCache.current.individual;
      setVcfPath(cached.vcfPath);
      setVcfData(cached.vcfData);
      setSelectedGenotypes(cached.selectedGenotypes);
      setAvailableGenotypes(cached.availableGenotypes);
      setAvailableChromosomes(cached.availableChromosomes);
      setRegions(cached.regions);
      setCurrentPage(cached.currentPage);
      setSelectedRegion(cached.selectedRegion);
      setPublicVcfFolder(cached.publicVcfFolder);
    } else if (targetMode === 'cohort-read' || targetMode === 'cohort-assembly') {
      const cached = modeCache.current[targetMode];
      setCohortFolder(cached.cohortFolder);
      setPublicVcfFolder(cached.publicVcfFolder);
      setSelectedRegion(cached.selectedRegion);
      setCohortAvailableRegions(cached.cohortAvailableRegions);
      
      // If cohort folder is loaded, fetch regions if not already cached
      const cohortFolderPath = cached.publicVcfFolder || cached.cohortFolder;
      if (cohortFolderPath && cached.cohortAvailableRegions.length === 0) {
        fetchCohortRegions(cohortFolderPath);
      }
    }
  };

  // Reset state when switching modes
  const handleModeChange = (newMode: AppMode) => {
    if (newMode !== mode) {
      // Save current mode state before switching
      saveCurrentModeState();
      
      cohortFetch.current = null;
      setLoadingCohortRegions(false);

      // Switch mode
      setMode(newMode);
      
      // Restore the new mode's cached state
      restoreModeState(newMode);
    }
  };

  return (
    <div className="app-container">
      <Sidebar
        mode={mode}
        onModeChange={handleModeChange}
        vcfPath={vcfPath}
        totalLoci={vcfData?.path === vcfPath ? vcfData.totalRegions : null}
        onLoadVCF={path => loadVCF(path)}
        publicVcfFolder={publicVcfFolder}
        onLoadPublicVCF={loadPublicVCF}
        onClearPublicVCF={() => setPublicVcfFolder('')}
        cohortFolder={publicVcfFolder && cohortFolder}
        cohortFiles={cohortFiles[cohortFolder]}
        cohortLoci={cohortAvailableRegions.length}
        loadingCohortLoci={loadingCohortRegions}
        onLoadCohortFolder={folder => loadCohortFolder(folder)}
        loading={loading}
        browseRequest={browseRequest}
      />
      <div className="app-wrapper">
        <MainContent
          mode={mode}
          selectedRegion={selectedRegion}
          vcfPath={vcfPath}
          loading={loading}
          publicVcfFolder={publicVcfFolder}
          cohortFolder={cohortFolder}
          regions={mode === 'individual' ? regions : undefined}
          cohortRegions={cohortAvailableRegions}
          loadingCohortRegions={loadingCohortRegions}
          onOpenRecent={openRecent}
          onOpenData={target => { handleModeChange(target); setBrowseRequest(n => n + 1); }}
          onOpenFilters={mode === 'individual' && vcfPath ? () => setShowFilterPanel(true) : undefined}
          onRegionSelect={handleRegionSelect}
          sessions={sessions}
          onSaveSession={(mode === 'individual' ? vcfPath : publicVcfFolder || cohortFolder) ? saveCurrentSession : undefined}
          onOpenSession={handleSessionLoadRequested}
          onRemoveSession={removeSession}
          onNextRegion={mode === 'individual' ? handleNextRegion : undefined}
          onPrevRegion={mode === 'individual' ? () => { handlePreviousRegion(); } : undefined}
          regionToolbar={mode === 'individual' && vcfPath ? (
            <LocusNavigator
              regions={regions}
              currentPage={currentPage}
              selectedRegion={selectedRegion}
              criteria={activeCriteria}
              loading={loading}
              onPrevious={handlePreviousRegion}
              onNext={handleNextRegion}
              onJump={handleJumpToRegion}
              onSelect={setSelectedRegion}
              onCriteria={applyCriteria}
              onOpenFilters={() => setShowFilterPanel(true)}
            />
          ) : undefined}
          onClearFilter={mode === 'individual' && vcfPath ? async () => {
            localStorage.removeItem('filter_criteria_current');
            setFilterClearKey(k => k + 1);
            await handleAdvancedFilter({}, 0);
          } : undefined}
        />
        {mode === 'individual' && (
          <>
            <FilterPanel
              key={filterClearKey}
              isOpen={showFilterPanel}
              onClose={() => setShowFilterPanel(false)}
              vcfPath={vcfPath}
              availableGenotypes={availableGenotypes}
              selectedGenotypes={selectedGenotypes}
              availableChromosomes={availableChromosomes}
              loading={loading}
              onApplyFilter={(criteria) => handleAdvancedFilter(criteria, 0)}
            />

          </>
        )}
      </div>
    </div>
  );
};

export default App;
