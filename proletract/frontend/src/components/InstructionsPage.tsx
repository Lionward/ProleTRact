import React from 'react';
import { MOD_KEY } from '../hooks/useKeyboardShortcuts';
import './InstructionsPage.css';

const InstructionsPage: React.FC = () => (
  <div className="instructions-page">
    <h1>Instructions</h1>
    <p className="instructions-lead">How to load data from TandemTwister and other genotypers, and how to read each view.</p>

    <section>
      <h2>Load your data</h2>
      <p>Choose the kind of data at the top of the sidebar, then type a path or browse to it. Files must be bgzipped (<code>.vcf.gz</code>) and tabix-indexed. Files of TRGT (1.0 or newer), LongTR, STRdust, ATaRVa, STRkit, TREAT, vamos, Straglr, inquiSTR (<code>--vcf</code>), HipSTR, ExpansionHunter and GangSTR can be loaded as these tools write them; ProleTRact makes a sorted copy in its own folder.</p>
      <p>Not every tool writes the same. LongTR, STRdust, ATaRVa, STRkit, TREAT (<code>assembly</code>) and HipSTR give the bases of each allele, and ProleTRact finds the motif copies. ExpansionHunter and GangSTR give copy numbers with a range, but not the bases: if no read crosses the repeat, the allele can be longer than the number. vamos gives only the order of the motifs. Straglr, inquiSTR and TREAT (<code>reads</code>) give only lengths, so these files have no disease categories.</p>
      <dl>
        <div><dt>Single sample</dt><dd>One VCF file. A population folder can be added to compare the sample with.</dd></div>
        <div><dt>Cohort from reads</dt><dd>A folder with one diploid VCF per sample.</dd></div>
        <div><dt>Cohort from assemblies</dt><dd>A folder with one VCF per haplotype, named <code>…_h1</code> and <code>…_h2</code>.</dd></div>
      </dl>
      <p>With a sample table (<code>cohort.tsv</code>) in the folder, cohorts can be split by ancestry and sex, and trios are recognised.</p>
    </section>

    <section>
      <h2>Find a locus</h2>
      <p>Press <kbd>{MOD_KEY}K</kbd> or use the search field at the top. It understands gene and disease names of the pathogenic catalog, and coordinates
        such as <code>chr4:3,074,876</code>. A gene marked “not in this data” is in the catalog, but was not genotyped in your file.</p>
      <p>On the Locus tab, the bar above the plot moves to the previous or next locus. It can be limited to catalog loci, or to loci outside the normal range.
        “Filters” adds genotype, chromosome, motif size and copy number.</p>
    </section>

    <section>
      <h2>One sample</h2>
      <dl>
        <div><dt>Overview</dt><dd>Every pathogenic catalog locus, worst first. The map shows how far each allele is from its pathogenic threshold. “Report” opens a one-page summary to print.</dd></div>
        <div><dt>Locus</dt><dd>The reference and the alleles of one repeat, the interpretation with the published ranges, the place of each allele in gnomAD, and methylation if the VCF has it.</dd></div>
        <div><dt>Locus, Reads</dt><dd>Every read below the allele it supports, so you can judge a call yourself. Needs a TandemTwister run (v0.8.1 or later) with <code>-rs true</code>, or the <code>.spanning.bam</code> file of TRGT or the <code>_realigned.bam</code> file of ExpansionHunter next to the VCF.</dd></div>
        <div><dt>Locus, Population</dt><dd>Where the alleles stand among those of the population folder, and who carries something similar.</dd></div>
        <div><dt>Sample QC</dt><dd>Whether the run can be trusted: call rate, read support, sex check, and the largest changes against the reference.</dd></div>
        <div><dt>Somatic</dt><dd>Shown when the output of <code>tandemtwister somatic</code> lies next to the VCF: repeats with another length in some of the cells.</dd></div>
        <div><dt>Compare runs</dt><dd>The differences to another run of the same sample.</dd></div>
      </dl>
    </section>

    <section>
      <h2>Read the allele tracks</h2>
      <p>Each colour is one motif, the same in every track. All tracks share one base-pair scale, so a longer bar is a longer allele.
        Long runs of the same motif are drawn as one block with the number of copies, for example ×11.</p>
      <p>Zoom in to see single copies and then single bases. Point at a copy for its position and sequence. Interruptions (see the legend) are sequence that matches no motif.</p>
      <p>“Figure” saves the tracks as an SVG or PNG file, sized for a journal column, a full page or a slide. When you are zoomed in, it can save just that part.</p>
      <p>“Export” at the top saves many figures, a table and reports in one ZIP file: for the findings, all disease loci, your bookmarks or a list of genes, and in a cohort for all or some samples.</p>
      <p>Green, amber and red are used only for clinical categories and quality. Purple marks what is selected.</p>
    </section>

    <section>
      <h2>A cohort</h2>
      <dl>
        <div><dt>Locus</dt><dd>One dot per allele, with the intermediate and pathogenic ranges shaded at catalog loci. Pick a sample, or click a dot, to see where its alleles stand. Below are the motifs of the alleles, longest first.</dd></div>
        <div><dt>Outlier scan</dt><dd>Unusual alleles at every catalog locus at once.</dd></div>
        <div><dt>Trios</dt><dd>Changes from parent to child at every catalog locus.</dd></div>
      </dl>
    </section>

    <section>
      <h2>Bookmarks and sessions</h2>
      <p>A bookmark remembers one locus. A session remembers the loaded files and the locus. Both are kept in this browser on this computer.</p>
    </section>

    <section>
      <h2>Keyboard shortcuts</h2>
      <dl>
        <div><dt><kbd>{MOD_KEY}K</kbd> or <kbd>/</kbd></dt><dd>Search genes, loci and pages</dd></div>
        <div><dt><kbd>←</kbd> <kbd>→</kbd></dt><dd>Previous or next locus, on the Locus tab of a sample</dd></div>
        <div><dt><kbd>?</kbd></dt><dd>Show the shortcuts</dd></div>
      </dl>
    </section>
  </div>
);

export default InstructionsPage;
