import React, { useMemo, useState } from 'react';
import { CATEGORY_COLOR, CATEGORY_LABEL } from '../lib/interpretation';
import './RegionInfoCard.css';
import './PopulationComparison.css'; // Reuse styles

interface RegionInfoCardProps {
  chr: string;
  pos: number;
  stop: number;
  region?: string;
  /** Length of the repeat itself, without the VCF anchor base. */
  repeatLength?: number;
  currentAlleles?: string[];
  gene?: string;
  disease?: string;
  inheritance?: string[];
  /** Genotype verdict label and colour (catalog loci). */
  verdictLabel?: string;
  verdictColor?: string;
  genotype?: string;
  /** Secondary line, e.g. VCF ID and TandemTwister version. */
  detail?: React.ReactNode;
  badges?: React.ReactNode;
  /** Headline allele sizes, e.g. { label: 'Allele 1', value: 30, category: 'normal' }. */
  sizes?: Array<{ label: string; value: React.ReactNode; category?: string; title?: string; range?: string | null }>;
}

const RegionInfoCard: React.FC<RegionInfoCardProps> = ({
  chr,
  pos,
  stop,
  repeatLength,
  currentAlleles = [],
  gene,
  disease,
  inheritance,
  verdictLabel,
  verdictColor,
  genotype,
  detail,
  badges,
  sizes = [],
}) => {
  const [copied, setCopied] = useState(false);
  // Generate database URLs for the current region
  const databaseUrls = useMemo(() => {
    const urls: { [key: string]: { url: string } } = {};
    
    const start = pos;
    const end = stop;
    const pos_range = `${start}-${end}`;
    
    // Remove 'chr' prefix if present for some databases
    const chrom_no_chr = chr.replace(/^chr/i, '');
    
    if (chr && pos_range) {
      // UCSC
      urls['UCSC'] = {
        url: `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${chr}:${pos_range}`
      };
      
      if (chrom_no_chr) {
        // Ensembl
        urls['Ensembl'] = {
          url: `https://www.ensembl.org/Homo_sapiens/Location/View?r=${chrom_no_chr}:${pos_range}`
        };
        
        // NCBI
        urls['NCBI'] = {
          url: start && end 
            ? `https://www.ncbi.nlm.nih.gov/genome/gdv/browser/?context=genome&acc=GCF_000001405.40&chr=${chrom_no_chr}&from=${start}&to=${end}`
            : `https://www.ncbi.nlm.nih.gov/genome/gdv/browser/?context=genome&acc=GCF_000001405.40&chr=${chrom_no_chr}`
        };
        
        // DECIPHER
        urls['DECIPHER'] = {
          url: `https://www.deciphergenomics.org/browser#q/grch38:${chrom_no_chr}:${pos_range}`
        };
      }
      
      if (chrom_no_chr && start && end) {
        // gnomAD
        urls['gnomAD'] = {
          url: `https://gnomad.broadinstitute.org/region/${chrom_no_chr}-${start}-${end}`
        };
      }
      
      if (chr && pos_range) {
        // TRExplorer
        urls['TRExplorer'] = {
          url: `https://trexplorer.broadinstitute.org/#sc=isPathogenic&sd=DESC&showRs=1&searchQuery=${chr}:${pos_range}&showColumns=0i1i2i3i4i7i21i17`
        };
      }
    }
    
    return urls;
  }, [chr, pos, stop]);

  // Format region as chr:start-end (without commas)
  const regionString = `${chr}:${pos}-${stop}`;
  const length = repeatLength ?? stop - pos + 1;

  const copyRegion = () => {
    navigator.clipboard?.writeText(regionString).then(() => {
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1200);
    }).catch(() => undefined);
  };

  return (
    <div className="locus-header">
      <div className="locus-header-main">
        <div className="locus-header-title">
          {gene && <h2 className="locus-header-gene">{gene}</h2>}
          {verdictLabel && (
            <span className="locus-header-verdict" style={{ background: verdictColor || '#64748B' }}>{verdictLabel}</span>
          )}
          {inheritance && inheritance.length > 0 && <span className="locus-header-inh">{inheritance.join('/')}</span>}
          {badges}
          {disease && <span className="locus-header-disease" title={disease}>{disease}</span>}
        </div>
        <div className="locus-header-coords">
          <button type="button" className="locus-header-region" onClick={copyRegion} title="Copy region">
            {regionString}{copied ? ' ✓' : ''}
          </button>
          <span>{length.toLocaleString()} bp</span>
          {genotype && <span>GT <strong>{genotype}</strong></span>}
          {currentAlleles.map((a, i) => <span key={i} className="allele-badge-center">{a}</span>)}
          {detail && <span className="locus-header-detail">{detail}</span>}
        </div>
      </div>
      {sizes.length > 0 && (
        <dl className="locus-header-sizes">
          {sizes.map(z => (
            <div key={z.label} title={z.title}>
              <dt>
                {z.category && <span className="locus-header-dot" title={CATEGORY_LABEL[z.category] || z.category}
                  style={{ background: CATEGORY_COLOR[z.category] || '#94A3B8' }} />}
                {z.label}
              </dt>
              <dd>{z.value}{z.range && <span className="locus-header-range" title="Confidence interval of the copy number, from the VCF">{z.range}</span>}</dd>
            </div>
          ))}
        </dl>
      )}
      {Object.keys(databaseUrls).length > 0 && (
        <nav className="locus-header-links" aria-label="External databases">
          {Object.entries(databaseUrls).map(([name, { url }]) => (
            <a key={name} href={url} target="_blank" rel="noopener noreferrer">{name} ↗</a>
          ))}
        </nav>
      )}
    </div>
  );
};

export default RegionInfoCard;

