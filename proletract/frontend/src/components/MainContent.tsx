import React, { useCallback, useState, useEffect } from 'react';
import Icon from './Icon';
import './MainContent.css';
import RegionVisualization from './RegionVisualization';
import SampleQC from './SampleQC';
import PathogenicOverview from './PathogenicOverview';
import CompareRuns from './CompareRuns';
import SomaticOverview from './SomaticOverview';
import axios from 'axios';
import { API_BASE } from '../lib/api';
import { SomaticStatus } from '../lib/somatic';
import CohortModeView from './CohortModeView';
import AppHeader, { Page } from './AppHeader';
import BatchExport from './BatchExport';
import BookmarksPanel from './BookmarksPanel';
import SessionsPanel from './SessionsPanel';
import { Session } from '../lib/sessions';
import CommandPalette, { PaletteAction } from './CommandPalette';
import { useBookmarks } from '../lib/bookmarks';
import KeyboardShortcutsHelp from './KeyboardShortcutsHelp';
import Tutorial from './Tutorial';
import InstructionsPage from './InstructionsPage';
import FeaturesPage from './FeaturesPage';
import Welcome from './Welcome';
import { RecentData } from '../lib/recentData';
import { useKeyboardShortcuts, createAppShortcuts } from '../hooks/useKeyboardShortcuts';
import { useTheme } from '../contexts/ThemeContext';
import { FilterResponse } from '../types';

type AppMode = 'individual' | 'cohort-read' | 'cohort-assembly';

interface MainContentProps {
  mode: AppMode;
  selectedRegion: string;
  vcfPath: string;
  loading: boolean;
  publicVcfFolder?: string;
  cohortFolder?: string;
  regions?: FilterResponse | null;
  /** Loci of the loaded cohort */
  cohortRegions: string[];
  loadingCohortRegions: boolean;
  /** Go to a mode and choose the file or folder for it */
  onOpenData: (mode: AppMode) => void;
  onOpenRecent: (item: RecentData) => void;
  onOpenFilters?: () => void;
  onRegionSelect: (region: string) => void;
  sessions: Session[];
  onSaveSession?: () => void;
  onOpenSession: (session: Session) => void;
  onRemoveSession: (id: string) => void;
  onClearFilter?: () => void;
  /** Locus navigation and filters, shown at the top of the Region tab. */
  regionToolbar?: React.ReactNode;
  /** ←/→ on the Locus tab */
  onNextRegion?: () => void;
  onPrevRegion?: () => void;
}

const MainContent: React.FC<MainContentProps> = ({
  mode,
  selectedRegion,
  vcfPath,
  loading,
  publicVcfFolder,
  cohortFolder,
  regions,
  onRegionSelect,
  sessions,
  onSaveSession,
  onOpenSession,
  onRemoveSession,
  onClearFilter,
  regionToolbar,
  onNextRegion,
  onPrevRegion,
  cohortRegions,
  loadingCohortRegions,
  onOpenData,
  onOpenRecent,
  onOpenFilters,
}) => {
  // A geneticist starts from the findings: the overview is the landing tab
  const [activeTab, setActiveTab] = useState<'visualization' | 'statistics' | 'overview' | 'compare' | 'somatic'>('overview');
  useEffect(() => { if (vcfPath) setActiveTab('overview'); }, [vcfPath]);
  // TandemTwister v0.6.0 side tables (somatic table, molecule table, error model) next to the VCF
  const [somaticStatus, setSomaticStatus] = useState<SomaticStatus | null>(null);
  useEffect(() => {
    setSomaticStatus(null);
    if (!vcfPath || mode !== 'individual') return;
    let cancelled = false;
    axios.get(`${API_BASE}/api/vcf/somatic/status`, { params: { vcf_path: vcfPath } })
      .then(r => { if (!cancelled) setSomaticStatus(r.data); })
      .catch(() => { /* older backend or no file: no somatic tab */ });
    return () => { cancelled = true; };
  }, [vcfPath, mode]);
  const showSomaticTab = !!somaticStatus && (somaticStatus.has_somatic || somaticStatus.run.subcommand === 'somatic');
  const [showShortcutsHelp, setShowShortcutsHelp] = useState(false);
  const [showSearch, setShowSearch] = useState(false);
  const [showExport, setShowExport] = useState(false);
  const [showTutorial, setShowTutorial] = useState(() => !localStorage.getItem('proletract_tutorial_seen'));
  const [currentPage, setCurrentPage] = useState<Page>('main');
  const { theme, toggleTheme } = useTheme();
  const { bookmarks, add: addBookmark, remove: removeBookmark } = useBookmarks();

  const isCohort = mode !== 'individual';
  const cohortLoaded = isCohort && !!publicVcfFolder && !!cohortFolder;
  const dataPath = isCohort ? (cohortLoaded ? cohortFolder || '' : '') : vcfPath;
  const canExport = isCohort ? cohortLoaded && !loadingCohortRegions : !!vcfPath;
  const dataset = dataPath.replace(/\/+$/, '').split('/').pop();

  // Loci visited last in this data, for the empty search
  const [recent, setRecent] = useState<string[]>([]);
  useEffect(() => { setRecent([]); }, [mode, dataPath]);
  useEffect(() => {
    if (selectedRegion) setRecent(prev => [selectedRegion, ...prev.filter(r => r !== selectedRegion)].slice(0, 5));
  }, [selectedRegion]);

  const openLocus = useCallback((region: string) => {
    onRegionSelect(region);
    setActiveTab('visualization');
    setCurrentPage('main');
  }, [onRegionSelect]);

  const shortcuts = createAppShortcuts({
    onSearch: () => setShowSearch(true),
    onHelp: () => setShowShortcutsHelp(true),
    onNextRegion: onNextRegion ? () => { if (activeTab === 'visualization') onNextRegion(); } : undefined,
    onPrevRegion: onPrevRegion ? () => { if (activeTab === 'visualization') onPrevRegion(); } : undefined,
  });
  useKeyboardShortcuts(shortcuts);

  const goTab = (tab: typeof activeTab) => () => { setCurrentPage('main'); setActiveTab(tab); };
  const actions: PaletteAction[] = [
    ...(vcfPath && !isCohort ? [
      { id: 'overview', label: 'Overview', icon: 'overview' as const, keywords: 'pathogenic findings', run: goTab('overview') },
      { id: 'locus', label: 'Locus', icon: 'locus' as const, keywords: 'region alleles', run: goTab('visualization') },
      { id: 'qc', label: 'Sample QC', icon: 'chart' as const, keywords: 'quality statistics coverage', run: goTab('statistics') },
      ...(showSomaticTab ? [{ id: 'somatic', label: 'Somatic', icon: 'mosaic' as const, keywords: 'mosaicism', run: goTab('somatic') }] : []),
      { id: 'compare', label: 'Compare runs', icon: 'compare' as const, run: goTab('compare') },
    ] : []),
    ...(onOpenFilters ? [{ id: 'filters', label: 'Filter loci', icon: 'list' as const, keywords: 'genotype chromosome motif', run: () => { goTab('visualization')(); onOpenFilters(); } }] : []),
    { id: 'open-vcf', label: 'Open a VCF file', icon: 'file', keywords: 'load single sample', run: () => { setCurrentPage('main'); onOpenData('individual'); } },
    { id: 'open-reads', label: 'Open a cohort from reads', icon: 'people', keywords: 'load folder', run: () => { setCurrentPage('main'); onOpenData('cohort-read'); } },
    { id: 'open-assembly', label: 'Open a cohort from assemblies', icon: 'folder', keywords: 'load folder haplotype', run: () => { setCurrentPage('main'); onOpenData('cohort-assembly'); } },
    ...(onSaveSession ? [{ id: 'save-session', label: 'Save as a session', icon: 'save' as const, keywords: 'sessions', run: onSaveSession }] : []),
    ...sessions.slice(0, 20).map(s => ({ id: s.id, label: `Open session ${s.name}`, icon: 'save' as const, keywords: 'sessions restore', run: () => { setCurrentPage('main'); onOpenSession(s); } })),
    ...(canExport ? [{ id: 'export', label: 'Export many figures and reports', icon: 'download' as const, keywords: 'batch zip svg png csv save all', run: () => setShowExport(true) }] : []),
    { id: 'theme', label: theme === 'dark' ? 'Switch to light mode' : 'Switch to dark mode', icon: theme === 'dark' ? 'sun' : 'moon', keywords: 'theme', run: toggleTheme },
    { id: 'instructions', label: 'Instructions', icon: 'book', keywords: 'help manual', run: () => setCurrentPage('instructions') },
    { id: 'features', label: 'Features', icon: 'list', keywords: 'roadmap', run: () => setCurrentPage('features') },
    { id: 'tutorial', label: 'Tutorial', icon: 'play', keywords: 'help tour', run: () => { setCurrentPage('main'); setShowTutorial(true); } },
    { id: 'shortcuts', label: 'Keyboard shortcuts', icon: 'keyboard', keywords: 'help keys', hint: '?', run: () => setShowShortcutsHelp(true) },
  ];

  return (
    <div className="main-content">
      <AppHeader
        page={currentPage}
        onPage={page => { setCurrentPage(page); window.scrollTo(0, 0); }}
        dataset={dataset}
        loading={loading || (isCohort && loadingCohortRegions)}
        onSearch={() => setShowSearch(true)}
        onTutorial={() => { setCurrentPage('main'); setShowTutorial(true); }}
        onShortcuts={() => setShowShortcutsHelp(true)}
        menus={currentPage === 'main' && (
          <>
            <BookmarksPanel bookmarks={bookmarks} currentRegion={dataPath ? selectedRegion : ''} onAdd={addBookmark} onRemove={removeBookmark} onSelect={openLocus} />
            <SessionsPanel sessions={sessions} onSave={onSaveSession} onOpen={onOpenSession} onRemove={onRemoveSession} />
            {canExport && <button type="button" className="nav-link-btn" onClick={() => setShowExport(true)} title="Export many figures and reports"><Icon name="download" /> <span className="nav-label">Export</span></button>}
          </>
        )}
      />

      {currentPage !== 'main' && (
        <div className="content-wrapper">{currentPage === 'instructions' ? <InstructionsPage /> : <FeaturesPage />}</div>
      )}

      {/* Main Content Area */}
      <div className="content-wrapper" hidden={currentPage !== 'main'}>
        {!dataPath ? (
          <Welcome mode={mode} onOpen={onOpenData} onOpenRecent={onOpenRecent} onTutorial={() => setShowTutorial(true)} />
        ) : isCohort ? (
          // Cohort Mode View
          <CohortModeView 
            mode={mode}
            cohortFolder={cohortFolder || ''}
            publicVcfFolder={publicVcfFolder || ''}
            loading={loading}
            selectedRegion={selectedRegion}
            onRegionSelect={onRegionSelect}
          />
        ) : (
          // Individual Mode View
          <>
        {vcfPath && (
          <>
            {/* Modern Tabs */}
            <div className="content-tabs modern">
              <button
                className={`tab-button modern ${activeTab === 'overview' ? 'active' : ''}`}
                onClick={() => setActiveTab('overview')}
                title="Every pathogenic catalog locus for this sample, worst first"
              >
                <span className="tab-icon"><Icon name="dna" /></span>
                <span className="tab-label">Overview</span>
                {activeTab === 'overview' && <div className="tab-indicator"></div>}
              </button>
              <button
                className={`tab-button modern ${activeTab === 'visualization' ? 'active' : ''}`}
                onClick={() => setActiveTab('visualization')}
                title="Alleles, interpretation and population at one locus"
              >
                <span className="tab-icon"><Icon name="locus" /></span>
                <span className="tab-label">Locus</span>
                {activeTab === 'visualization' && <div className="tab-indicator"></div>}
              </button>
              <button
                className={`tab-button modern ${activeTab === 'statistics' ? 'active' : ''}`}
                onClick={() => setActiveTab('statistics')}
                title="Is this run trustworthy? Call rate, read support, sex check, changes against the reference"
              >
                <span className="tab-icon"><Icon name="chart" /></span>
                <span className="tab-label">Sample QC</span>
                {activeTab === 'statistics' && <div className="tab-indicator"></div>}
              </button>
              {showSomaticTab && (
                <button
                  className={`tab-button modern ${activeTab === 'somatic' ? 'active' : ''}`}
                  onClick={() => setActiveTab('somatic')}
                  title="Somatic mosaicism: repeats with another length in some of the cells (tandemtwister somatic)"
                >
                  <span className="tab-icon"><Icon name="mosaic" /></span>
                  <span className="tab-label">Somatic</span>
                  {activeTab === 'somatic' && <div className="tab-indicator"></div>}
                </button>
              )}
              <button
                className={`tab-button modern ${activeTab === 'compare' ? 'active' : ''}`}
                onClick={() => setActiveTab('compare')}
                title="Compare this VCF with another run of the same sample"
              >
                <span className="tab-icon"><Icon name="compare" /></span>
                <span className="tab-label">Compare Runs</span>
                {activeTab === 'compare' && <div className="tab-indicator"></div>}
              </button>
            </div>

            {/* Tab Content - Keep both mounted but hide inactive ones */}
            <div className={`tab-content ${activeTab === 'statistics' ? 'tab-active' : 'tab-hidden'}`}>
              <SampleQC vcfPath={vcfPath}
                onOpenRegion={openLocus} />
            </div>

            <div className={`tab-content ${activeTab === 'overview' ? 'tab-active' : 'tab-hidden'}`}>
              <PathogenicOverview
                vcfPath={vcfPath}
                active={activeTab === 'overview'}
                onOpenRegion={openLocus}
              />
            </div>

            {showSomaticTab && (
              <div className={`tab-content ${activeTab === 'somatic' ? 'tab-active' : 'tab-hidden'}`}>
                <SomaticOverview
                  vcfPath={vcfPath}
                  active={activeTab === 'somatic'}
                  status={somaticStatus}
                  onOpenRegion={openLocus}
                />
              </div>
            )}

            <div className={`tab-content ${activeTab === 'compare' ? 'tab-active' : 'tab-hidden'}`}>
              <CompareRuns
                vcfPath={vcfPath}
                onOpenRegion={openLocus}
              />
            </div>

            <div className={`tab-content ${activeTab === 'visualization' ? 'tab-active' : 'tab-hidden'}`}>
              {activeTab === 'visualization' && regionToolbar}
              {selectedRegion ? (
                <div className="visualization-area">
                  <RegionVisualization 
                    region={selectedRegion} 
                    vcfPath={vcfPath}
                    publicVcfFolder={publicVcfFolder}
                    onRegionSelect={onRegionSelect}
                    somaticStatus={somaticStatus}
                  />
                </div>
              ) : (
                <div className="no-region-selected">
                  {regions && regions.total_matching === 0 && regions.records.length === 0 && onClearFilter ? (
                    <>
                      <div className="empty-state-icon"><Icon name="search" /></div>
                      <h3>No regions match the current filter</h3>
                      <p>No pathogenic regions were found, or no regions match your filter criteria.</p>
                      <button
                        className="ui-button primary clear-filter-btn"
                        onClick={onClearFilter}
                      >
                        Clear filter &amp; show all regions
                      </button>
                    </>
                  ) : (
                    <>
                      <div className="empty-state-icon"><Icon name="map" /></div>
                      <h3>No region selected</h3>
                      <p>Pick a locus in the bar above, search for a gene, or open one from the Overview.</p>
                    </>
                  )}
                </div>
              )}
            </div>
          </>
        )}
          </>
        )}
      </div>

      <KeyboardShortcutsHelp shortcuts={shortcuts} isOpen={showShortcutsHelp} onClose={() => setShowShortcutsHelp(false)} />
      {showTutorial && <Tutorial onClose={() => setShowTutorial(false)} />}
      {showExport && canExport && (
        <BatchExport vcfPath={isCohort ? undefined : vcfPath} folder={isCohort ? publicVcfFolder || cohortFolder : undefined} cohortRegions={cohortRegions}
          bookmarks={bookmarks} currentRegion={selectedRegion || undefined} onClose={() => setShowExport(false)} />
      )}
      {showSearch && (
        <CommandPalette onClose={() => setShowSearch(false)} vcfPath={isCohort ? undefined : vcfPath || undefined}
          cohortRegions={cohortLoaded ? cohortRegions : undefined} recent={recent} bookmarks={bookmarks} actions={actions} onOpenLocus={openLocus} />
      )}
    </div>
  );
};

export default MainContent;

