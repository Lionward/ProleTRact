export interface VCFData {
  path: string;
  totalRegions: number | null;
  availableGenotypes: string[];
  availableChromosomes?: string[];
}

export interface RegionInfo {
  id: string;
  region: string;
  genotype: string;
  /** Catalog gene when the region is a pathogenic catalog locus. */
  gene?: string | null;
  clinical_verdict?: string | null;
}

export interface FilterResponse {
  records: RegionInfo[];
  total_matching: number;
  total_regions: number;
  current_page: number;
  total_pages: number;
  available_genotypes?: string[];
}

