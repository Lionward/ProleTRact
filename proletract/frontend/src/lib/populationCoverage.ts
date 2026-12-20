import { useEffect, useState } from 'react';
import axios from 'axios';
import { API_BASE } from './api';

export interface PopulationCoverage {
  population_files: number;
  population_loci: number;
  population_chromosomes: string[];
  population_tt_version: string | null;
  sample_loci: number;
  sample_tt_version: string | null;
  shared_count: number;
  shared: Array<{ region: string; population_region: string; gene: string | null }>;
  near_miss_count?: number;
  near_miss_bp?: number;
  nearest_gap_bp?: number | null;
  population_span?: Record<string, [number, number]>;
}

const cache = new Map<string, PopulationCoverage>();

/** Which loci of the loaded sample VCF the population folder also genotypes. */
export function usePopulationCoverage(folder?: string, vcfPath?: string): {
  coverage: PopulationCoverage | null; error: string | null; loading: boolean;
} {
  const key = folder && vcfPath ? `${folder}\u0000${vcfPath}` : '';
  const [state, setState] = useState<{ coverage: PopulationCoverage | null; error: string | null; loading: boolean }>(
    { coverage: key ? cache.get(key) || null : null, error: null, loading: false });
  useEffect(() => {
    if (!key) { setState({ coverage: null, error: null, loading: false }); return; }
    const hit = cache.get(key);
    if (hit) { setState({ coverage: hit, error: null, loading: false }); return; }
    let live = true;
    setState({ coverage: null, error: null, loading: true });
    axios.get<PopulationCoverage>(`${API_BASE}/api/population/coverage`, { params: { folder_path: folder, vcf_path: vcfPath } })
      .then(r => { cache.set(key, r.data); if (live) setState({ coverage: r.data, error: null, loading: false }); })
      .catch(e => { if (live) setState({ coverage: null, error: e?.response?.data?.detail || String(e), loading: false }); });
    return () => { live = false; };
  }, [key, folder, vcfPath]);
  return state;
}
