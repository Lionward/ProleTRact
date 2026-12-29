import React, { useEffect, useMemo, useRef, useState } from 'react';
import Icon from './Icon';
import axios from 'axios';
import CohortAnalysis from './CohortAnalysis';
import CohortOutlierScan from './CohortOutlierScan';
import TrioView from './TrioView';
import { compareRegions, locate, overlapping } from '../lib/regions';
import './RegionVisualization.css';
import './LocusNavigator.css';
import './CohortModeView.css';

import { API_BASE } from '../lib/api';

type AppMode = 'cohort-read' | 'cohort-assembly';
type CohortTab = 'locus' | 'scan' | 'trios';

interface CohortModeViewProps {
  mode: AppMode;
  cohortFolder: string;
  publicVcfFolder: string;
  loading: boolean;
  selectedRegion?: string;
  onRegionSelect?: (region: string) => void;
}

const MENU_MAX = 200;

/** Previous/next and a searchable list of the cohort's loci. */
const CohortLocusBar: React.FC<{ regions: string[]; genes: Map<string, string>; region: string; loading: boolean; onSelect: (r: string) => void }> =
  ({ regions, genes, region, loading, onSelect }) => {
    const [open, setOpen] = useState(false);
    const [query, setQuery] = useState('');
    const [jump, setJump] = useState<string | null>(null);
    const pickerRef = useRef<HTMLDivElement>(null);
    const { index, previous, next } = useMemo(
      () => locate(regions, regions.includes(region) ? region : overlapping(regions, region) || region), [regions, region]);

    useEffect(() => {
      if (!open) return;
      const close = (e: MouseEvent) => { if (!pickerRef.current?.contains(e.target as Node)) setOpen(false); };
      document.addEventListener('mousedown', close);
      return () => document.removeEventListener('mousedown', close);
    }, [open]);

    const q = query.trim().toLowerCase().replace(/,/g, '');
    const matches = useMemo(() => (open ? regions.map((r, i) => ({ r, i })).filter(x => !q || `${x.r} ${genes.get(x.r) || ''}`.toLowerCase().includes(q)) : []), [open, regions, genes, q]);
    // without a search, list the loci around the current one
    const from = q || index === null ? 0 : Math.max(0, Math.min(index - 20, matches.length - MENU_MAX));
    const listed = matches.slice(from, from + MENU_MAX);
    const pick = (r: string) => { onSelect(r); setOpen(false); setQuery(''); };
    const submitJump = () => {
      const n = parseInt((jump || '').replace(/,/g, ''), 10);
      if (n >= 1 && n <= regions.length) onSelect(regions[n - 1]);
      setJump(null);
    };

    return (
      <div className="locus-nav" role="navigation" aria-label="Locus navigation">
        <div className="locus-nav-row">
          <div className="locus-nav-step">
            <button type="button" className="locus-nav-btn" onClick={() => previous && onSelect(previous)} disabled={loading || !previous}
              title="Previous locus" aria-label="Previous locus">‹</button>
            <div className="locus-nav-current" ref={pickerRef}>
              <button type="button" className="locus-nav-label" onClick={() => setOpen(o => !o)} disabled={!regions.length}
                title="Pick a locus" aria-expanded={open}>
                <span className="locus-nav-gene">{(index !== null && genes.get(regions[index])) || region || 'Pick a locus'}</span>
                {index !== null && genes.get(regions[index]) && <span className="locus-nav-region">{region}</span>}
                <span className="locus-nav-caret">▾</span>
              </button>
              {open && (
                <div className="locus-nav-menu cohort-locus-menu">
                  <input type="search" autoFocus value={query} onChange={e => setQuery(e.target.value)} placeholder="Gene or position, e.g. ATXN1"
                    aria-label="Filter loci"
                    onKeyDown={e => { if (e.key === 'Escape') setOpen(false); if (e.key === 'Enter' && listed.length) pick(listed[0].r); }} />
                  <ul>
                    {listed.map(({ r, i }) => (
                      <li key={r}>
                        <button type="button" className={r === region ? 'selected' : ''} onClick={() => pick(r)}
                          ref={r === region && !q ? el => el?.scrollIntoView({ block: 'nearest' }) : undefined}>
                          <span className="locus-nav-menu-n">{i + 1}</span>{genes.get(r) && <strong>{genes.get(r)}</strong>}<span className="locus-nav-region">{r}</span>
                        </button>
                      </li>
                    ))}
                    {matches.length === 0 && <li className="locus-nav-menu-note">No locus matches.</li>}
                    {matches.length > listed.length && <li className="locus-nav-menu-note">{listed.length} of {matches.length.toLocaleString('en-US')} loci shown; type to narrow down.</li>}
                  </ul>
                </div>
              )}
            </div>
            <button type="button" className="locus-nav-btn" onClick={() => next && onSelect(next)} disabled={loading || !next}
              title="Next locus" aria-label="Next locus">›</button>
            <span className="locus-nav-count">
              {jump !== null ? (
                <input className="locus-nav-jump" autoFocus value={jump} onChange={e => setJump(e.target.value)} onBlur={submitJump}
                  onKeyDown={e => { if (e.key === 'Enter') submitJump(); if (e.key === 'Escape') setJump(null); }} aria-label="Locus number" />
              ) : (
                <button type="button" className="locus-nav-pos" onClick={() => setJump(String((index ?? 0) + 1))}
                  title={index === null ? 'This region is not in the cohort files' : 'Jump to locus number'}>{index === null ? '–' : (index + 1).toLocaleString('en-US')}</button>
              )}
              <span> of {regions.length.toLocaleString('en-US')}</span>
            </span>
          </div>
        </div>
      </div>
    );
  };

const CohortModeView: React.FC<CohortModeViewProps> = ({
  mode,
  cohortFolder,
  publicVcfFolder,
  selectedRegion = '',
  onRegionSelect
}) => {
  const [regions, setRegions] = useState<string[]>([]);
  const [catalog, setCatalog] = useState<Array<{ gene: string; region: string }>>([]);
  const [loadingRegions, setLoadingRegions] = useState(false);
  const [tab, setTab] = useState<CohortTab>('locus');

  // Determine the actual cohort folder path
  const cohortFolderPath = publicVcfFolder || cohortFolder;

  useEffect(() => {
    setRegions([]);
    if (!cohortFolderPath) return;
    let cancelled = false;
    setLoadingRegions(true);
    axios.get(`${API_BASE}/api/population/regions`, { params: { folder_path: cohortFolderPath } })
      .then(r => { if (!cancelled) setRegions([...(r.data.regions || [])].sort(compareRegions)); })
      .catch(err => { if (!cancelled) console.error('Failed to fetch regions:', err); })
      .finally(() => { if (!cancelled) setLoadingRegions(false); });
    return () => { cancelled = true; };
  }, [cohortFolderPath]);

  useEffect(() => {
    let cancelled = false;
    axios.get(`${API_BASE}/api/pathogenic/search`, { params: { gene: '' } })
      .then(r => { if (!cancelled) setCatalog(r.data.regions || []); })
      .catch(() => undefined); // the loci then go by their coordinates
    return () => { cancelled = true; };
  }, []);

  /** Gene of each catalog locus, by its region in the cohort */
  const genes = useMemo(() => {
    const out = new Map<string, string>();
    catalog.forEach(c => { const r = overlapping(regions, c.region); if (r && c.gene) out.set(r, c.gene); });
    return out;
  }, [catalog, regions]);

  // A locus chosen elsewhere (search, bookmark) opens
  useEffect(() => { setTab('locus'); }, [selectedRegion, cohortFolderPath]);

  const select = (region: string) => onRegionSelect?.(region);
  const openCatalogRegion = (region: string) => { select(overlapping(regions, region) || region); setTab('locus'); };

  const tabs: Array<[CohortTab, string, React.ComponentProps<typeof Icon>['name'], string]> = [
    ['locus', 'Locus', 'locus', 'Every allele of the cohort at one locus'],
    ['scan', 'Outlier scan', 'search', 'Unusual alleles at every catalog locus'],
    ['trios', 'Trios', 'people', 'Parent to child transmission at every catalog locus'],
  ];

  return (
    <div className="cohort-mode-view">
      <div className="content-tabs modern">
        {tabs.map(([key, label, icon, hint]) => (
          <button key={key} type="button" className={`tab-button modern ${tab === key ? 'active' : ''}`} onClick={() => setTab(key)} title={hint}>
            <span className="tab-icon"><Icon name={icon} /></span>
            <span className="tab-label">{label}</span>
          </button>
        ))}
      </div>

      {/* Tabs stay mounted: a scan or a loaded locus is kept while switching */}
      <div hidden={tab !== 'locus'}>
        <CohortLocusBar regions={regions} genes={genes} region={selectedRegion} loading={loadingRegions} onSelect={select} />
        {selectedRegion ? (
          <CohortAnalysis mode={mode} region={selectedRegion} publicVcfFolder={cohortFolderPath} />
        ) : (
          <div className="card cohort-empty">
            <h3 className="card-title">No locus selected</h3>
            <p>Pick a locus above, or search for a gene or coordinates with the search field at the top.</p>
          </div>
        )}
      </div>
      <div hidden={tab !== 'scan'}><CohortOutlierScan folderPath={cohortFolderPath} mode={mode} onOpenRegion={openCatalogRegion} /></div>
      <div hidden={tab !== 'trios'}><TrioView folderPath={cohortFolderPath} mode={mode} onOpenRegion={openCatalogRegion} /></div>
    </div>
  );
};

export default CohortModeView;
