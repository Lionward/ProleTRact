import React from 'react';
import Icon, { IconName } from './Icon';
import CallerList from './CallerList';
import { CALLERS } from '../lib/callers';
import './FeaturesPage.css';

const AVAILABLE: Array<{ icon: IconName; title: string; items: string[] }> = [
  {
    icon: 'person', title: 'One sample', items: [
      'Overview of every pathogenic catalog locus, worst first, with the distance to its threshold',
      'Reference and alleles on one scale, from the whole allele down to single bases',
      'Sample QC: call rate, read support, sex check, methylation and changes against the reference',
      'Comparison with another run of the same sample',
    ],
  },
  {
    icon: 'shield', title: 'Clinical interpretation', items: [
      'Ranges, disease motifs and inheritance from the STRchive catalog',
      'Allele sizes counted in units of the disease motif, interruptions included',
      'Allele size percentiles in 18,511 gnomAD genomes, by ancestry',
      'CpG methylation per allele, compared with the baseline of the sample',
    ],
  },
  {
    icon: 'people', title: 'Cohorts and populations', items: [
      'Allele sizes, carriers and unusual alleles at one locus, split by ancestry or sex',
      'Motif structure of every allele on one scale',
      'Outlier scan over all catalog loci, and parent to child changes in trios',
      'One sample compared with a population folder of your own',
    ],
  },
  {
    icon: 'mosaic', title: 'Somatic repeats and reads', items: [
      'Mosaic copies found by TandemTwister somatic, with the reason for each status',
      'Read lengths around the inherited length, for each haplotype',
      'The motifs and bases of every read next to the allele it supports',
      'Reads that end inside the repeat, or that were not used for the call',
      'The learned error model of the run',
    ],
  },
  {
    icon: 'search', title: 'Finding your way', items: [
      'Quick search for genes, diseases, coordinates, bookmarks and pages',
      'Filters by verdict, genotype, chromosome, motif size and copy number',
      'Bookmarks, saved sessions and your own annotations',
      'Light and dark mode, and keyboard shortcuts',
    ],
  },
  {
    icon: 'download', title: 'Getting results out', items: [
      'Allele plots as SVG or PNG figures, sized for a paper or a slide',
      'Figures, tables and reports of many loci and samples in one ZIP file',
      'One-page report of a sample, ready to print to PDF',
      'CSV tables of the overview, the outlier scan and cohort alleles',
      'Cohort and population views as PNG, SVG, CSV, JSON or FASTA',
      'A local REST API, documented at /docs on the ProleTRact server',
    ],
  },
];

const PLANNED: Array<{ title: string; text: string }> = [
  { title: 'Grouping of similar alleles', text: 'Clusters by motif structure as well as size, to find shared haplotypes in a cohort.' },
  { title: 'Very large cohorts', text: 'Faster loading for folders with thousands of files.' },
];

const FeaturesPage: React.FC = () => (
  <div className="features-page">
    <header className="features-header">
      <h1>What ProleTRact can do</h1>
      <p>ProleTRact is the companion viewer of TandemTwister, the tandem repeat genotyper for long reads and assemblies. It also reads the VCFs of {CALLERS.length - 1} other genotypers.</p>
      <div className="features-logos">
        <img src="/ProleTRact_logo.svg" alt="ProleTRact" />
        <img src="/logos/TandemTwister.svg" alt="TandemTwister"
          onError={e => { e.currentTarget.style.display = 'none'; }} />
      </div>
    </header>

    <section>
      <h2>Supported tools</h2>
      <p>ProleTRact recognizes the tool from the file. Each locus page says what the file does not contain.</p>
      <CallerList details />
    </section>

    <section>
      <h2>Available now</h2>
      <div className="features-grid">
        {AVAILABLE.map(group => (
          <article key={group.title}>
            <h3><Icon name={group.icon} /> {group.title}</h3>
            <ul>{group.items.map(item => <li key={item}>{item}</li>)}</ul>
          </article>
        ))}
      </div>
    </section>

    <section>
      <h2>Planned</h2>
      <dl className="features-planned">
        {PLANNED.map(p => <div key={p.title}><dt>{p.title}</dt><dd>{p.text}</dd></div>)}
      </dl>
    </section>

    <section>
      <h2>Take part</h2>
      <p>The source code of ProleTRact is public, and free to use for non-commercial purposes. Report a problem, suggest a feature or contribute code on GitHub.</p>
      <div className="features-links">
        <a href="https://github.com/Lionward/ProleTRact" target="_blank" rel="noopener noreferrer"><Icon name="link" /> ProleTRact on GitHub</a>
        <a href="https://github.com/Lionward/tandemtwister" target="_blank" rel="noopener noreferrer"><Icon name="link" /> TandemTwister on GitHub</a>
      </div>
    </section>
  </div>
);

export default FeaturesPage;
