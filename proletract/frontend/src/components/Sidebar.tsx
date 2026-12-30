import React, { useState, useEffect, useRef } from 'react';
import Icon, { IconName } from './Icon';
import DataSource from './DataSource';
import { callerNames } from '../lib/callers';
import './Sidebar.css';
import { usePopulationCoverage } from '../lib/populationCoverage';

/** How much of the sample the population folder covers. */
const PopulationCoverageLine: React.FC<{ folder: string; vcfPath: string }> = ({ folder, vcfPath }) => {
  const { coverage, loading } = usePopulationCoverage(folder, vcfPath);
  if (loading) return <>Checking coverage…</>;
  if (!coverage) return null;
  return (
    <span className={coverage.shared_count === 0 ? 'none' : ''}
      title={`${coverage.population_files} files, ${coverage.population_loci} loci in the population`}>
      {coverage.population_files} files, {coverage.shared_count === 0 ? 'none' : coverage.shared_count.toLocaleString('en-US')} of your {coverage.sample_loci.toLocaleString('en-US')} loci
    </span>
  );
};

type AppMode = 'individual' | 'cohort-read' | 'cohort-assembly';

const MODES: Array<{ mode: AppMode; icon: IconName; label: string; description: string }> = [
  { mode: 'individual', icon: 'person', label: 'Single sample', description: 'One VCF file' },
  { mode: 'cohort-read', icon: 'people', label: 'Cohort from reads', description: 'Folder of diploid VCF files' },
  { mode: 'cohort-assembly', icon: 'dna', label: 'Cohort from assemblies', description: 'Folder with one VCF per haplotype' },
];

interface SidebarProps {
  mode: AppMode;
  onModeChange: (mode: AppMode) => void;
  /** The loaded VCF, and its number of loci */
  vcfPath: string;
  totalLoci?: number | null;
  onLoadVCF: (path: string) => Promise<boolean>;
  publicVcfFolder: string;
  onLoadPublicVCF: (folder: string) => Promise<boolean>;
  onClearPublicVCF: () => void;
  cohortFolder: string;
  cohortFiles?: number;
  cohortLoci: number;
  loadingCohortLoci: boolean;
  onLoadCohortFolder: (folder: string) => Promise<boolean>;
  loading: boolean;
  /** Changes when another part of the app asks to choose a file for the current mode */
  browseRequest: number;
}

const Sidebar: React.FC<SidebarProps> = ({
  mode, onModeChange, vcfPath, totalLoci, onLoadVCF, publicVcfFolder, onLoadPublicVCF, onClearPublicVCF,
  cohortFolder, cohortFiles, cohortLoci, loadingCohortLoci, onLoadCohortFolder, loading, browseRequest,
}) => {
  const [sidebarCollapsed, setSidebarCollapsed] = useState(() => window.innerWidth <= 768);
  useEffect(() => { if (browseRequest) setSidebarCollapsed(false); }, [browseRequest]);

  // On a narrow window the sidebar covers the page: make room once data is open
  useEffect(() => { if (totalLoci || cohortLoci) setSidebarCollapsed(c => c || window.innerWidth <= 768); }, [totalLoci, cohortLoci, vcfPath, cohortFolder]);

  // Resizable sidebar state
  const [sidebarWidth, setSidebarWidth] = useState(() => {
    const saved = localStorage.getItem('sidebar-width');
    const n = saved ? parseInt(saved, 10) : NaN;
    return Number.isFinite(n) && n >= 200 && n <= 1200 ? n : 320;
  });
  const [isResizing, setIsResizing] = useState(false);
  const sidebarRef = useRef<HTMLDivElement>(null);

  // Save sidebar width to localStorage and update CSS variable
  useEffect(() => {
    if (!sidebarCollapsed) {
      localStorage.setItem('sidebar-width', sidebarWidth.toString());
      document.documentElement.style.setProperty('--sidebar-width', `${sidebarWidth}px`);
    } else {
      document.documentElement.style.setProperty('--sidebar-width', '70px');
    }
  }, [sidebarWidth, sidebarCollapsed]);

  // Initialize CSS variable on mount
  useEffect(() => {
    document.documentElement.style.setProperty('--sidebar-width', sidebarCollapsed ? '70px' : `${sidebarWidth}px`);
  }, []);

  // Handle resize start
  const handleResizeStart = (e: React.MouseEvent) => {
    e.preventDefault();
    setIsResizing(true);
  };

  // Handle resize
  useEffect(() => {
    if (!isResizing) {
      document.body.classList.remove('resizing');
      return;
    }

    document.body.classList.add('resizing');

    const handleMouseMove = (e: MouseEvent) => {
      if (!sidebarRef.current) return;
      
      const newWidth = e.clientX;
      const minWidth = 250;
      const maxWidth = Math.min(window.innerWidth * 0.6, 800);
      
      if (newWidth >= minWidth && newWidth <= maxWidth) {
        setSidebarWidth(newWidth);
      }
    };

    const handleMouseUp = () => {
      setIsResizing(false);
      document.body.classList.remove('resizing');
    };

    document.addEventListener('mousemove', handleMouseMove);
    document.addEventListener('mouseup', handleMouseUp);
    document.body.style.cursor = 'col-resize';
    document.body.style.userSelect = 'none';

    return () => {
      document.removeEventListener('mousemove', handleMouseMove);
      document.removeEventListener('mouseup', handleMouseUp);
      document.body.style.cursor = '';
      document.body.style.userSelect = '';
      document.body.classList.remove('resizing');
    };
  }, [isResizing]);

  return (
    <>
      <div 
        ref={sidebarRef}
        className={`sidebar ${sidebarCollapsed ? 'collapsed' : ''} ${isResizing ? 'resizing' : ''}`}
        style={!sidebarCollapsed ? { width: `${sidebarWidth}px` } : undefined}
      >
        {/* Sidebar Header with Logo */}
        <div className="sidebar-header">
          <div className="sidebar-brand">
            <img 
              src="/ProleTRact_logo.svg" 
              alt="ProleTRact Logo" 
              className={sidebarCollapsed ? "sidebar-logo-collapsed" : "sidebar-logo"}
            />
          </div>
        </div>
        
        <nav className="sidebar-mode-selector" aria-label="Kind of data">
          {MODES.map(m => (
            <button key={m.mode} type="button" className={`sidebar-mode-button ${mode === m.mode ? 'active' : ''}`}
              aria-current={mode === m.mode} onClick={() => onModeChange(m.mode)} title={`${m.label}: ${m.description}`}>
              <span className="sidebar-mode-icon"><Icon name={m.icon} /></span>
              <span className="sidebar-mode-content">
                <span className="sidebar-mode-label">{m.label}</span>
                <span className="sidebar-mode-description">{m.description}</span>
              </span>
            </button>
          ))}
        </nav>

        <div className="sidebar-data" hidden={sidebarCollapsed}>
          {mode === 'individual' ? (
            <>
              <DataSource key="vcf" title="VCF file" loaded={vcfPath} kind="file" placeholder="/path/to/file.vcf.gz" browseRequest={browseRequest}
                hint={`From ${callerNames('or')}.`} loadLabel="Load VCF" busy={loading} onLoad={onLoadVCF}
                detail={totalLoci != null ? `${totalLoci.toLocaleString('en-US')} loci` : undefined} />
              {vcfPath && (
                <DataSource key="population" title="Population" loaded={publicVcfFolder} kind="folder" placeholder="/path/to/population/folder"
                  optional="Compare with a population" hint="A folder of VCF files to compare this sample with." loadLabel="Load population" busy={loading}
                  onLoad={onLoadPublicVCF} onClear={onClearPublicVCF}
                  detail={publicVcfFolder ? <PopulationCoverageLine folder={publicVcfFolder} vcfPath={vcfPath} /> : undefined} />
              )}
            </>
          ) : (
            <DataSource key={mode} title="Cohort folder" loaded={cohortFolder} kind="folder" placeholder="/path/to/cohort/folder" browseRequest={browseRequest}
              hint={mode === 'cohort-read' ? 'One .vcf.gz file per sample.' : 'One .vcf.gz file per haplotype, named …_h1 and …_h2.'}
              loadLabel="Load cohort" busy={loading} onLoad={onLoadCohortFolder}
              detail={[cohortFiles ? `${cohortFiles.toLocaleString('en-US')} files` : '',
                loadingCohortLoci ? 'reading loci…' : cohortLoci ? `${cohortLoci.toLocaleString('en-US')} loci` : ''].filter(Boolean).join(', ')} />
          )}
        </div>

        {/* Resize Handle */}
        {!sidebarCollapsed && (
          <div
            className="sidebar-resize-handle"
            onMouseDown={handleResizeStart}
            title="Drag to resize sidebar"
          />
        )}
      </div>
      
      {/* Fixed Toggle Buttons - Always visible */}
      <button 
        className={`sidebar-toggle-fixed sidebar-toggle-left ${sidebarCollapsed ? 'hidden' : ''}`}
        onClick={() => setSidebarCollapsed(true)}
        title="Collapse sidebar"
        aria-label="Collapse sidebar"
      >
        <Icon name="chevron-left" />
      </button>
      
      <button 
        className={`sidebar-toggle-fixed sidebar-toggle-right ${!sidebarCollapsed ? 'hidden' : ''}`}
        onClick={() => setSidebarCollapsed(false)}
        title="Expand sidebar"
        aria-label="Expand sidebar"
      >
        <Icon name="chevron-right" />
      </button>
      
      {/* Overlay for mobile when sidebar is open */}
      {!sidebarCollapsed && <div className="sidebar-overlay" onClick={() => setSidebarCollapsed(true)}></div>}
    </>
  );
};

export default Sidebar;
