import React, { useEffect, useRef, useState } from 'react';
import { FilterResponse } from '../types';
import { VERDICT_COLOR, VERDICT_LABEL } from '../lib/interpretation';
import {
  FilterCriteria, FINDING_VERDICTS, Preset, criteriaChips, presetOf, withoutChip,
} from '../lib/filterCriteria';
import './LocusNavigator.css';

const PAGE_SIZE = 50;

interface Props {
  regions: FilterResponse | null;
  currentPage: number;
  selectedRegion: string;
  criteria: FilterCriteria | null;
  loading: boolean;
  onPrevious: () => void;
  onNext: () => void;
  onJump: (regionNumber: number) => void;
  onSelect: (region: string) => void;
  onCriteria: (criteria: FilterCriteria) => void;
  onOpenFilters: () => void;
}

/**
 * Top bar of the Region tab: where you are in the locus list, previous/next,
 * a locus picker for the current page, one-click scopes (all / catalog /
 * outside normal range), and the active filters as removable chips.
 * Replaces the floating pager and the floating filter button.
 */
const LocusNavigator: React.FC<Props> = ({
  regions, currentPage, selectedRegion, criteria, loading,
  onPrevious, onNext, onJump, onSelect, onCriteria, onOpenFilters,
}) => {
  const [editing, setEditing] = useState(false);
  const [jump, setJump] = useState('');
  const [pickerOpen, setPickerOpen] = useState(false);
  const inputRef = useRef<HTMLInputElement>(null);
  const pickerRef = useRef<HTMLDivElement>(null);

  useEffect(() => { if (editing) inputRef.current?.select(); }, [editing]);
  useEffect(() => {
    if (!pickerOpen) return;
    const close = (e: MouseEvent) => { if (!pickerRef.current?.contains(e.target as Node)) setPickerOpen(false); };
    document.addEventListener('mousedown', close);
    return () => document.removeEventListener('mousedown', close);
  }, [pickerOpen]);

  if (!regions) return null;
  const total = regions.total_matching;
  const idx = regions.records.findIndex(r => r.region === selectedRegion);
  const position = idx >= 0 ? currentPage * PAGE_SIZE + idx + 1 : null;
  const current = idx >= 0 ? regions.records[idx] : null;
  const atStart = position === 1;
  const atEnd = position === total;
  const preset = presetOf(criteria);
  const chips = criteriaChips(criteria, VERDICT_LABEL);
  const nFilters = chips.length;

  const submitJump = () => {
    const n = parseInt(jump.replace(/,/g, ''), 10);
    if (!Number.isNaN(n) && n >= 1 && n <= total) onJump(n);
    setEditing(false);
  };

  const setPreset = (p: Preset) => {
    if (p === 'all') onCriteria({});
    else if (p === 'catalog') onCriteria({ catalogOnly: true });
    else if (p === 'findings') onCriteria({ clinicalVerdicts: [...FINDING_VERDICTS] });
  };

  const verdictDot = (v?: string | null) => v ? (
    <span className="locus-dot" style={{ background: VERDICT_COLOR[v] || '#94A3B8' }} title={VERDICT_LABEL[v] || v} />
  ) : null;

  return (
    <div className="locus-nav" role="navigation" aria-label="Locus navigation">
      <div className="locus-nav-row">
        <div className="locus-nav-step">
          <button type="button" className="locus-nav-btn" onClick={onPrevious} disabled={loading || atStart || total === 0}
            title="Previous locus (←)" aria-label="Previous locus">‹</button>
          <div className="locus-nav-current" ref={pickerRef}>
            <button type="button" className="locus-nav-label" onClick={() => setPickerOpen(o => !o)}
              disabled={total === 0} title="Pick a locus on this page">
              {verdictDot(current?.clinical_verdict)}
              <span className="locus-nav-gene">{current?.gene || current?.region || selectedRegion || 'No locus'}</span>
              {current?.gene && <span className="locus-nav-region">{current.region}</span>}
              <span className="locus-nav-caret">▾</span>
            </button>
            {pickerOpen && (
              <ul className="locus-nav-menu" role="listbox">
                {regions.records.map((r, i) => (
                  <li key={r.region}>
                    <button type="button" role="option" aria-selected={r.region === selectedRegion}
                      className={r.region === selectedRegion ? 'selected' : ''}
                      onClick={() => { onSelect(r.region); setPickerOpen(false); }}>
                      <span className="locus-nav-menu-n">{currentPage * PAGE_SIZE + i + 1}</span>
                      {verdictDot(r.clinical_verdict)}
                      <span className="locus-nav-gene">{r.gene || r.region}</span>
                      {r.gene && <span className="locus-nav-region">{r.region}</span>}
                      <span className="locus-nav-gt">{r.genotype}</span>
                    </button>
                  </li>
                ))}
                {regions.total_pages > 1 && (
                  <li className="locus-nav-menu-note">
                    Page {currentPage + 1} of {regions.total_pages} · type a number to jump further
                  </li>
                )}
              </ul>
            )}
          </div>
          <button type="button" className="locus-nav-btn" onClick={onNext} disabled={loading || atEnd || total === 0}
            title="Next locus (→)" aria-label="Next locus">›</button>
          <span className="locus-nav-count">
            {editing ? (
              <input ref={inputRef} className="locus-nav-jump" value={jump} onChange={e => setJump(e.target.value)}
                onBlur={submitJump} onKeyDown={e => { if (e.key === 'Enter') submitJump(); if (e.key === 'Escape') setEditing(false); }}
                aria-label="Locus number" />
            ) : (
              <button type="button" className="locus-nav-pos" onClick={() => { setJump(String(position ?? 1)); setEditing(true); }}
                title="Jump to locus number">{position ?? '–'}</button>
            )}
            <span> of {total.toLocaleString()}</span>
            {total !== regions.total_regions && <span className="muted"> ({regions.total_regions.toLocaleString()} in VCF)</span>}
          </span>
        </div>

        <div className="locus-nav-scope" role="group" aria-label="Which loci to step through">
          {([['all', 'All loci'], ['catalog', 'Catalog loci'], ['findings', 'Outside normal']] as Array<[Preset, string]>).map(([p, label]) => (
            <button key={p} type="button" className={preset === p ? 'active' : ''} onClick={() => setPreset(p)}
              disabled={loading}
              title={p === 'findings' ? 'Catalog loci whose genotype is intermediate, premutation, carrier or pathogenic'
                : p === 'catalog' ? 'Only loci in the pathogenic repeat catalog' : 'Every locus in the VCF'}>
              {label}
            </button>
          ))}
          <button type="button" className={`locus-nav-more ${preset === 'custom' ? 'active' : ''}`} onClick={onOpenFilters}>
            Filters{nFilters > 0 && preset === 'custom' ? <span className="locus-nav-badge">{nFilters}</span> : null}
          </button>
        </div>
      </div>

      {preset === 'custom' && chips.length > 0 && (
        <div className="locus-nav-chips">
          {chips.map(ch => (
            <span key={ch.key} className="locus-nav-chip">
              {ch.label}
              <button type="button" aria-label={`Remove ${ch.label}`} onClick={() => onCriteria(withoutChip(criteria || {}, ch.key))}>×</button>
            </span>
          ))}
          <button type="button" className="locus-nav-clear" onClick={() => onCriteria({})}>Clear all</button>
        </div>
      )}
      {total === 0 && (
        <div className="locus-nav-empty">No loci match these filters. <button type="button" onClick={() => onCriteria({})}>Show all loci</button></div>
      )}
    </div>
  );
};

export default LocusNavigator;
