import React, { useEffect, useMemo, useRef, useState } from 'react';
import axios from 'axios';
import Icon, { IconName } from './Icon';
import { API_BASE } from '../lib/api';
import { VERDICT_COLOR, VERDICT_LABEL } from '../lib/interpretation';
import { overlapping, searchCoordinates } from '../lib/regions';
import './CommandPalette.css';

export interface PaletteAction { id: string; label: string; icon: IconName; hint?: string; keywords?: string; run: () => void }

interface GeneHit { gene: string; disease?: string; region: string | null; catalog_region: string; clinical_verdict?: string | null }
interface Item { key: string; group: string; icon: IconName; label: string; detail?: string; mono?: boolean; verdict?: string | null; hint?: string; disabled?: boolean; run: () => void }

interface Props {
  onClose: () => void;
  /** The loaded VCF (single sample), searched by the server */
  vcfPath?: string;
  /** The loci of the loaded cohort, searched here */
  cohortRegions?: string[];
  recent: string[];
  bookmarks: Array<{ id: string; name: string; region: string }>;
  actions: PaletteAction[];
  onOpenLocus: (region: string) => void;
}

const LIMIT = 8;

/** Search for a gene, a disease or coordinates, and jump to any part of the app (⌘K). */
const CommandPalette: React.FC<Props> = ({ onClose, vcfPath, cohortRegions, recent, bookmarks, actions, onOpenLocus }) => {
  const [query, setQuery] = useState('');
  const [found, setFound] = useState<{ query: string; genes: GeneHit[]; regions: string[]; failed?: boolean }>({ query: '', genes: [], regions: [] });
  const [active, setActive] = useState(0);
  const listRef = useRef<HTMLUListElement>(null);
  const before = useRef(document.activeElement as HTMLElement | null);
  const q = query.trim();
  const canSearch = !!vcfPath || !!cohortRegions;

  useEffect(() => {
    const previous = before.current;
    return () => previous?.focus?.();
  }, []);

  useEffect(() => {
    if (!q || !canSearch) { setFound({ query: q, genes: [], regions: [] }); return; }
    const controller = new AbortController();
    const timer = window.setTimeout(async () => {
      try {
        if (vcfPath) {
          const { data } = await axios.get(`${API_BASE}/api/vcf/search`, { params: { vcf_path: vcfPath, q, limit: LIMIT }, signal: controller.signal });
          setFound({ query: q, genes: data.genes, regions: data.regions });
          return;
        }
        const all = cohortRegions || [];
        const regions = searchCoordinates(all, q, LIMIT);
        const { data } = await axios.get(`${API_BASE}/api/pathogenic/search`, { params: { gene: q }, signal: controller.signal });
        const genes: GeneHit[] = (data.regions || []).slice(0, LIMIT).map((g: any) => (
          { gene: g.gene, disease: g.disease, catalog_region: g.region, region: overlapping(all, g.region) }));
        setFound({ query: q, genes, regions });
      } catch (err) {
        if (!axios.isCancel(err)) setFound({ query: q, genes: [], regions: [], failed: true });
      }
    }, 120);
    return () => { window.clearTimeout(timer); controller.abort(); };
  }, [q, vcfPath, cohortRegions, canSearch]);

  const items = useMemo<Item[]>(() => {
    const text = q.toLowerCase();
    const open = (region: string) => () => onOpenLocus(region);
    const out: Item[] = [];
    if (q) {
      const seen = new Set<string>();
      found.genes.forEach(g => {
        if (g.region) seen.add(g.region);
        out.push({
          key: `gene:${g.catalog_region}`, group: 'Loci', icon: 'locus', label: g.gene, detail: g.disease, verdict: g.clinical_verdict,
          hint: g.region || 'not in this data', disabled: !g.region, run: g.region ? open(g.region) : () => undefined,
        });
      });
      found.regions.filter(r => !seen.has(r)).forEach(r => out.push({ key: `region:${r}`, group: 'Loci', icon: 'locus', label: r, mono: true, run: open(r) }));
    } else if (canSearch) {
      recent.forEach(r => out.push({ key: `recent:${r}`, group: 'Recent loci', icon: 'locus', label: r, mono: true, run: open(r) }));
    }
    if (canSearch) {
      bookmarks.filter(b => q ? `${b.name} ${b.region}`.toLowerCase().includes(text) : true).slice(0, q ? LIMIT : 4)
        .forEach(b => out.push({ key: `bookmark:${b.id}`, group: 'Bookmarks', icon: 'bookmark', label: b.name, hint: b.name === b.region ? undefined : b.region, run: open(b.region) }));
    }
    actions.filter(a => !q || `${a.label} ${a.keywords || ''}`.toLowerCase().includes(text))
      .forEach(a => out.push({ key: `action:${a.id}`, group: 'Go to', icon: a.icon, label: a.label, hint: a.hint, run: a.run }));
    return out;
  }, [q, found, recent, bookmarks, actions, canSearch, onOpenLocus]);

  // The first usable hit is selected, so Enter opens it
  useEffect(() => { setActive(items.findIndex(i => !i.disabled)); }, [q, found]); // eslint-disable-line react-hooks/exhaustive-deps
  useEffect(() => { listRef.current?.querySelector('[aria-selected="true"]')?.scrollIntoView({ block: 'nearest' }); }, [active]);

  const step = (by: number) => {
    if (!items.some(i => !i.disabled)) return;
    let next = active;
    do next = (next + by + items.length) % items.length; while (items[next].disabled);
    setActive(next);
  };
  const searching = canSearch && found.query !== q;
  const run = (item?: Item) => { if (item && !item.disabled) { onClose(); item.run(); } };
  const onKeyDown = (e: React.KeyboardEvent) => {
    if (e.key === 'Escape') { e.stopPropagation(); onClose(); }
    else if (e.key === 'ArrowDown') { e.preventDefault(); step(1); }
    else if (e.key === 'ArrowUp') { e.preventDefault(); step(-1); }
    // results of an earlier query are still listed while the new ones load
    else if (e.key === 'Enter') { e.preventDefault(); if (!searching) run(items[active]); }
  };
  const nothing = q && !searching && items.length === 0;

  return (
    <div className="palette-scrim" onMouseDown={e => { if (e.target === e.currentTarget) onClose(); }}>
      <div className="palette" role="dialog" aria-modal="true" aria-label="Quick search" onKeyDown={onKeyDown}>
        <div className="palette-input">
          <Icon name="search" />
          <input autoFocus value={query} onChange={e => setQuery(e.target.value)} role="combobox" aria-expanded aria-controls="palette-list"
            aria-activedescendant={items[active] ? `palette-${active}` : undefined} spellCheck={false} autoComplete="off"
            aria-label="Search" placeholder={canSearch ? 'Gene, disease, chr4:3,074,876 or a page' : 'Search pages and actions'} />
          <kbd>esc</kbd>
        </div>
        <ul id="palette-list" role="listbox" ref={listRef}>
          {items.map((it, i) => (
            <React.Fragment key={it.key}>
              {(i === 0 || items[i - 1].group !== it.group) && <li className="palette-group" role="presentation">{it.group}</li>}
              <li id={`palette-${i}`} role="option" aria-selected={i === active} aria-disabled={it.disabled}
                className="palette-item" onMouseMove={() => { if (!it.disabled && i !== active) setActive(i); }} onClick={() => run(it)}>
                <Icon name={it.icon} />
                <span className={`palette-label ${it.mono ? 'mono' : ''}`}>{it.label}</span>
                {it.verdict && <i className="palette-dot" style={{ background: VERDICT_COLOR[it.verdict] || '#94A3B8' }} title={VERDICT_LABEL[it.verdict] || it.verdict} />}
                {it.detail && <span className="palette-detail">{it.detail}</span>}
                {it.hint && <span className="palette-hint">{it.hint}</span>}
              </li>
            </React.Fragment>
          ))}
          {nothing && (
            <li className="palette-empty">
              {found.failed ? 'The search failed. Is the ProleTRact server still running?'
                : <>Nothing matches “{q}”. Gene names cover the pathogenic repeat catalog; any other locus is found by its coordinates.</>}
            </li>
          )}
        </ul>
      </div>
    </div>
  );
};

export default CommandPalette;
