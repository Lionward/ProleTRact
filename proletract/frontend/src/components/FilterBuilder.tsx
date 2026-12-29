import React, { useState, useEffect, useRef } from 'react';
import { askConfirm, notify } from '../lib/notify';
import './FilterBuilder.css';
import { FilterCriteria, FINDING_VERDICTS, VERDICT_CHOICES } from '../lib/filterCriteria';
import { VERDICT_COLOR, VERDICT_LABEL } from '../lib/interpretation';


interface FilterPreset {
  id: string;
  name: string;
  criteria: FilterCriteria;
  createdAt: number;
}

interface FilterBuilderProps {
  vcfPath: string;
  availableGenotypes: string[];
  selectedGenotypes?: string[];
  availableChromosomes?: string[];
  loading?: boolean;
  onFilterChange?: (criteria: FilterCriteria) => void;
  onApplyFilter?: (criteria: FilterCriteria) => void;
}

interface QuickFilterDef {
  name: string;
  criteria: FilterCriteria;
  isActive: (c: FilterCriteria) => boolean;
  clearCriteria: Partial<FilterCriteria>;
}

const QUICK_FILTERS: QuickFilterDef[] = [
  { name: 'Catalog loci', criteria: { catalogOnly: true }, isActive: (c) => c.catalogOnly === true, clearCriteria: { catalogOnly: undefined } },
  {
    name: 'Outside normal range', criteria: { clinicalVerdicts: [...FINDING_VERDICTS] },
    isActive: (c) => [...(c.clinicalVerdicts || [])].sort().join() === [...FINDING_VERDICTS].sort().join(),
    clearCriteria: { clinicalVerdicts: undefined },
  },
  { name: 'Pathogenic range', criteria: { pathogenicOnly: true }, isActive: (c) => c.pathogenicOnly === true, clearCriteria: { pathogenicOnly: false } }
];

const FilterBuilder: React.FC<FilterBuilderProps> = ({
  vcfPath,
  availableGenotypes,
  selectedGenotypes = availableGenotypes,
  availableChromosomes = [],
  loading = false,
  onFilterChange,
  onApplyFilter
}) => {
  // Load criteria from localStorage for persistence across panel open/close
  const [criteria, setCriteria] = useState<FilterCriteria>(() => {
    const stored = localStorage.getItem('filter_criteria_current');
    if (stored) {
      try {
        return JSON.parse(stored) as FilterCriteria;
      } catch (err) {
        return {};
      }
    }
    return {};
  });
  const [presets, setPresets] = useState<FilterPreset[]>([]);
  const [presetName, setPresetName] = useState('');
  const [showPresetDialog, setShowPresetDialog] = useState(false);
  const [selectedPreset, setSelectedPreset] = useState<string | null>(null);

  // Load presets from localStorage
  useEffect(() => {
    const stored = localStorage.getItem('filter_presets');
    if (stored) {
      try {
        const parsed = JSON.parse(stored) as FilterPreset[];
        setPresets(parsed);
      } catch (err) {
        console.error('Failed to load filter presets:', err);
      }
    }
  }, []);

  // Edits apply on their own after a short pause (no separate Apply step)
  const pendingApply = useRef(false);
  useEffect(() => {
    if (!pendingApply.current) return;
    const t = window.setTimeout(() => { pendingApply.current = false; applyFilter(); }, 450);
    return () => window.clearTimeout(t);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [criteria]);

  // Save criteria to localStorage whenever it changes
  useEffect(() => {
    localStorage.setItem('filter_criteria_current', JSON.stringify(criteria));
  }, [criteria]);

  // Save presets to localStorage
  const savePresets = (newPresets: FilterPreset[]) => {
    localStorage.setItem('filter_presets', JSON.stringify(newPresets));
    setPresets(newPresets);
  };

  // Update criteria
  const updateCriteria = (updates: Partial<FilterCriteria>) => {
    const newCriteria = { ...criteria, ...updates };
    pendingApply.current = true;
    setCriteria(newCriteria);
    if (onFilterChange) {
      onFilterChange(newCriteria);
    }
  };

  // Toggle quick filter (press/unpress like genotype buttons)
  const toggleQuickFilter = (quick: QuickFilterDef) => {
    const isActive = quick.isActive(criteria);
    const newCriteria = isActive
      ? { ...criteria, ...quick.clearCriteria }
      : { ...criteria, ...quick.criteria };
    setCriteria(newCriteria);
    if (onApplyFilter) {
      onApplyFilter(newCriteria);
    }
  };

  // Save preset
  const savePreset = () => {
    if (!presetName.trim()) {
      notify.info('Enter a name for the preset.');
      return;
    }

    const newPreset: FilterPreset = {
      id: `preset_${Date.now()}`,
      name: presetName.trim(),
      criteria: { ...criteria },
      createdAt: Date.now()
    };

    const newPresets = [...presets, newPreset];
    savePresets(newPresets);
    setPresetName('');
    setShowPresetDialog(false);
  };

  // Load preset
  const loadPreset = (presetId: string) => {
    const preset = presets.find(p => p.id === presetId);
    if (preset) {
      setCriteria(preset.criteria);
      setSelectedPreset(presetId);
      if (onApplyFilter) {
        onApplyFilter(preset.criteria);
      }
    }
  };

  // Delete preset
  const deletePreset = async (presetId: string) => {
    const name = presets.find(p => p.id === presetId)?.name || '';
    if (await askConfirm({ title: 'Delete this filter preset?', message: name, confirm: 'Delete preset', danger: true })) {
      const newPresets = presets.filter(p => p.id !== presetId);
      savePresets(newPresets);
      if (selectedPreset === presetId) {
        setSelectedPreset(null);
      }
    }
  };

  // Clear filter
  const clearFilter = () => {
    setCriteria({});
    localStorage.removeItem('filter_criteria_current');
    setSelectedPreset(null);
    if (onApplyFilter) {
      onApplyFilter({});
    }
  };

  // Toggle chromosome
  const toggleChromosome = (chr: string) => {
    const current = criteria.chromosomes || [];
    const updated = current.includes(chr)
      ? current.filter(c => c !== chr)
      : [...current, chr];
    updateCriteria({ chromosomes: updated.length > 0 ? updated : undefined });
  };

  const toggleVerdict = (v: string) => {
    const current = criteria.clinicalVerdicts || [];
    const updated = current.includes(v) ? current.filter(x => x !== v) : [...current, v];
    updateCriteria({ clinicalVerdicts: updated.length > 0 ? updated : undefined });
  };

  // Toggle genotype
  const toggleGenotype = (gt: string) => {
    const current = criteria.genotypes || [];
    const updated = current.includes(gt)
      ? current.filter(g => g !== gt)
      : [...current, gt];
    updateCriteria({ genotypes: updated.length > 0 ? updated : undefined });
  };

  // Apply filter - use selectedGenotypes when criteria.genotypes is undefined
  const applyFilter = () => {
    // Every genotype selected is the same as no genotype filter
    const gts = criteria.genotypes;
    const payload = { ...criteria, genotypes: gts && gts.length < availableGenotypes.length ? gts : undefined };
    if (onApplyFilter) {
      onApplyFilter(payload);
    }
  };

  return (
    <div className="filter-builder">
      <div className="filter-builder-header">
        <button
          className="filter-btn filter-btn-secondary"
          onClick={clearFilter}
          title="Clear all filters"
        >
          Clear
        </button>
      </div>

      {/* Quick Filters - toggle buttons like genotype chips */}
      <div className="filter-section">
        <label className="filter-label">Quick Filters</label>
        <div className="quick-filters">
          {QUICK_FILTERS.map((quick, idx) => (
            <button
              key={idx}
              className={`quick-filter-btn ${quick.isActive(criteria) ? 'selected' : ''}`}
              onClick={() => toggleQuickFilter(quick)}
              title={quick.name}
            >
              {quick.name}
            </button>
          ))}
        </div>
      </div>

      {/* Clinical verdict at catalog loci */}
      <div className="filter-section">
        <label className="filter-label">Clinical verdict <span className="filter-label-hint">catalog loci</span></label>
        <div className="filter-chips">
          {VERDICT_CHOICES.map(v => (
            <button key={v} type="button"
              className={`filter-chip ${(criteria.clinicalVerdicts || []).includes(v) ? 'selected' : ''}`}
              onClick={() => toggleVerdict(v)}>
              <span className="filter-chip-dot" style={{ background: VERDICT_COLOR[v] || '#94A3B8' }} />
              {VERDICT_LABEL[v] || v}
            </button>
          ))}
        </div>
      </div>

      {/* Motif Size Range */}
      <div className="filter-section">
        <label className="filter-label">Motif size (bp)</label>
        <div className="filter-range">
          <input
            type="number"
            className="filter-input filter-input-number"
            placeholder="Min"
            value={criteria.motifSizeMin || ''}
            onChange={(e) =>
              updateCriteria({
                motifSizeMin: e.target.value ? parseInt(e.target.value, 10) : undefined
              })
            }
          />
          <span className="filter-range-separator">to</span>
          <input
            type="number"
            className="filter-input filter-input-number"
            placeholder="Max"
            value={criteria.motifSizeMax || ''}
            onChange={(e) =>
              updateCriteria({
                motifSizeMax: e.target.value ? parseInt(e.target.value, 10) : undefined
              })
            }
          />
        </div>
      </div>

      {/* Copy Number Range */}
      <div className="filter-section">
        <label className="filter-label">Copy number (any allele)</label>
        <div className="filter-range">
          <input
            type="number"
            className="filter-input filter-input-number"
            placeholder="Min CN"
            value={criteria.cnMin || ''}
            onChange={(e) =>
              updateCriteria({
                cnMin: e.target.value ? parseFloat(e.target.value) : undefined
              })
            }
          />
          <span className="filter-range-separator">to</span>
          <input
            type="number"
            className="filter-input filter-input-number"
            placeholder="Max CN"
            value={criteria.cnMax || ''}
            onChange={(e) =>
              updateCriteria({
                cnMax: e.target.value ? parseFloat(e.target.value) : undefined
              })
            }
          />
        </div>
      </div>

      {/* Chromosomes */}
      {availableChromosomes.length > 0 && (
        <div className="filter-section">
          <label className="filter-label">Chromosomes</label>
          <div className="filter-chips">
            {availableChromosomes.map(chr => (
              <button
                key={chr}
                className={`filter-chip ${(criteria.chromosomes || []).includes(chr) ? 'selected' : ''}`}
                onClick={() => toggleChromosome(chr)}
              >
                {chr}
              </button>
            ))}
          </div>
        </div>
      )}

      {/* Genotypes - sync with selectedGenotypes when criteria.genotypes is undefined */}
      {availableGenotypes.length > 0 && (
        <div className="filter-section">
          <label className="filter-label">Genotypes</label>
          <div className="filter-chips">
            {availableGenotypes.map(gt => {
              const activeGenotypes = criteria.genotypes ?? selectedGenotypes;
              const isSelected = activeGenotypes.includes(gt);
              return (
                <button
                  key={gt}
                  className={`filter-chip ${isSelected ? 'selected' : ''}`}
                  onClick={() => toggleGenotype(gt)}
                >
                  {gt}
                </button>
              );
            })}
          </div>
        </div>
      )}

      {/* Annotations filter */}
      <div className="filter-section">
        <label className="filter-label">Additional</label>
        <div className="filter-checkboxes">
          <label className="filter-checkbox">
            <input
              type="checkbox"
              checked={criteria.hasAnnotations || false}
              onChange={(e) => updateCriteria({ hasAnnotations: e.target.checked || undefined })}
            />
            <span>Has annotations</span>
          </label>
        </div>
      </div>

      {/* Presets */}
      <div className="filter-section">
        <div className="filter-presets-header">
          <label className="filter-label">Saved Presets</label>
          <button
            className="filter-btn filter-btn-link"
            onClick={() => setShowPresetDialog(true)}
            title="Save current filter as preset"
          >
            + Save Preset
          </button>
        </div>
        {presets.length > 0 ? (
          <div className="filter-presets">
            {presets.map(preset => (
              <div key={preset.id} className="filter-preset-item">
                <button
                  className={`filter-preset-btn ${selectedPreset === preset.id ? 'active' : ''}`}
                  onClick={() => loadPreset(preset.id)}
                  title={preset.name}
                >
                  {preset.name}
                </button>
                <button
                  className="filter-preset-delete"
                  onClick={() => deletePreset(preset.id)}
                  title="Delete preset"
                >
                  ×
                </button>
              </div>
            ))}
          </div>
        ) : (
          <div className="filter-presets-empty">No saved presets</div>
        )}
      </div>

      {/* Apply Button */}
      <div className="filter-actions">
        <button
          className="filter-btn filter-btn-primary"
          onClick={applyFilter}
          disabled={loading}
        >
          {loading ? 'Applying…' : 'Apply now'}
        </button>
      </div>

      {/* Save Preset Dialog */}
      {showPresetDialog && (
        <div className="filter-dialog-overlay" onClick={() => setShowPresetDialog(false)}>
          <div className="filter-dialog" onClick={(e) => e.stopPropagation()}>
            <h4 className="filter-dialog-title">Save Filter Preset</h4>
            <input
              type="text"
              className="filter-input"
              placeholder="Preset name"
              value={presetName}
              onChange={(e) => setPresetName(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === 'Enter') {
                  savePreset();
                } else if (e.key === 'Escape') {
                  setShowPresetDialog(false);
                }
              }}
              autoFocus
            />
            <div className="filter-dialog-actions">
              <button
                className="filter-btn filter-btn-secondary"
                onClick={() => setShowPresetDialog(false)}
              >
                Cancel
              </button>
              <button
                className="filter-btn filter-btn-primary"
                onClick={savePreset}
              >
                Save
              </button>
            </div>
          </div>
        </div>
      )}
    </div>
  );
};

export default FilterBuilder;
