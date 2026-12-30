import React, { useEffect, useState, useRef } from 'react';
import axios from 'axios';
import './RegionVisualization.css';
import PopulationComparison from './PopulationComparison';
import PathogenicityPanel from './PathogenicityPanel';
import MethylationPanel from './MethylationPanel';
import AnnotationPanel from './AnnotationPanel';
import RegionInfoCard from './RegionInfoCard';
import { changedRuns, mergedFrom } from '../lib/modelChanges';
import { TRRecord, copyRange, isLowQual } from '../lib/trRecord';
import { Interpretation, VERDICT_COLOR, VERDICT_LABEL } from '../lib/interpretation';

import { API_BASE } from '../lib/api';
import AlleleTracks from './AlleleTracks';
import ReferenceBackground from './ReferenceBackground';
import ThresholdGauge from './ThresholdGauge';
import ReadView from './ReadView';
import SomaticLocusPanel from './SomaticLocusPanel';
import { SomaticStatus } from '../lib/somatic';


interface RegionVisualizationProps {
  region: string;
  vcfPath: string;
  publicVcfFolder?: string;
  somaticStatus?: SomaticStatus | null;
  onRegionSelect?: (region: string) => void;
}

const RegionVisualization: React.FC<RegionVisualizationProps> = ({ 
  region: requested,
  vcfPath,
  publicVcfFolder,
  somaticStatus,
  onRegionSelect,
}) => {
  // The locus on screen stays until the next one has loaded
  const [shown, setShown] = useState<{ record: TRRecord; region: string } | null>(null);
  const record = shown?.record ?? null;
  const region = shown?.region ?? requested;
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [activeViewTab, setActiveViewTab] = useState<'sequence' | 'reads' | 'population' | 'somatic'>('sequence');
  const [interpretation, setInterpretation] = useState<Interpretation | null>(null);
  const hasSomatic = !!somaticStatus?.has_somatic;
  useEffect(() => {
    if (!hasSomatic && activeViewTab === 'somatic') setActiveViewTab('sequence');
  }, [hasSomatic, activeViewTab]);
  const scrollPositionRef = useRef<number>(0);

  // keep track of scroll position as user scrolls
  useEffect(() => {
    const handleScroll = () => {
      scrollPositionRef.current = window.scrollY || document.documentElement.scrollTop;
    };

    window.addEventListener('scroll', handleScroll, { passive: true });
    return () => window.removeEventListener('scroll', handleScroll);
  }, []);

  useEffect(() => {
    if (!requested || !vcfPath) {
      setShown(null);
      return;
    }

    // save where we are scrolled to before switching regions
    const savedScrollPosition = scrollPositionRef.current || (window.scrollY || document.documentElement.scrollTop);
    // Ignore responses of regions the user already navigated away from
    const controller = new AbortController();

    const fetchRegionData = async () => {
      setLoading(true);
      setError(null);
      try {
        const response = await axios.get(`${API_BASE}/api/vcf/region/${encodeURIComponent(requested)}`, {
          params: { vcf_path: vcfPath },
          signal: controller.signal,
        });
        if (controller.signal.aborted) return;
        setShown({ record: response.data.record, region: requested });
        setInterpretation(response.data.interpretation || null);
      } catch (err: any) {
        if (axios.isCancel(err) || controller.signal.aborted) return;
        setError(err.response?.data?.detail || 'Failed to load region data');
        setShown(null);
        setInterpretation(null);
      } finally {
        if (!controller.signal.aborted) {
          setLoading(false);
          // restore scroll position - try a few times since the DOM might not be ready yet
          const restoreScroll = () => {
            window.scrollTo({ top: savedScrollPosition, behavior: 'auto' });
          };
          restoreScroll();
          requestAnimationFrame(restoreScroll);
          setTimeout(restoreScroll, 10);
        }
      }
    };

    fetchRegionData();
    return () => controller.abort();
  }, [requested, vcfPath]);

  if (error) return <div className="error-message">{error}</div>;
  if (!record) return loading ? <div className="loading-message">Loading the locus…</div> : <div className="no-data-message">No data for this locus.</div>;

  const panelProps = {
    interpretation,
    sequences: interpretationSequences(record),
    alleleLabels: interpretation && interpretation.alleles.length === 1 ? ['Allele'] : ['Allele 1', 'Allele 2'],
    chr: record.chr,
    trStart: record.tr_start,
    trEnd: record.tr_end,
    region,
    showTitle: false,
  };

  // the somatic test and the length of every read; without the test the lengths are below the reads
  const sideTables = (tab: 'somatic' | 'reads') => (
    <SomaticLocusPanel
      vcfPath={vcfPath}
      region={region}
      active={activeViewTab === tab}
      somaticRun={record.somatic_run}
      isHomopolymer={record.is_homopolymer}
      vcfAlleleBp={[
        record.missing_h1 || !record.alt_allele1 ? null : record.alt_allele1.length - 1,
        record.ploidy === 1 || record.missing_h2 || !record.alt_allele2 ? null : record.alt_allele2.length - 1,
      ]}
    />
  );

  return (
    <div className={`region-visualization-container ${loading ? 'is-loading' : ''}`} aria-busy={loading}>
      {/* Sample alleles vs the population folder */}
      <div className="region-view-tabs" role="tablist">
        <button
          role="tab"
          aria-selected={activeViewTab === 'sequence'}
          className={`view-tab-button ${activeViewTab === 'sequence' ? 'active' : ''}`}
          onClick={() => setActiveViewTab('sequence')}
        >
          Alleles &amp; interpretation
        </button>
        <button
          role="tab"
          aria-selected={activeViewTab === 'reads'}
          className={`view-tab-button ${activeViewTab === 'reads' ? 'active' : ''}`}
          onClick={() => setActiveViewTab('reads')}
          title="The sequencing reads behind each allele"
        >
          Reads
        </button>
        <button
          role="tab"
          aria-selected={activeViewTab === 'population'}
          className={`view-tab-button ${activeViewTab === 'population' ? 'active' : ''}`}
          onClick={() => setActiveViewTab('population')}
          title={publicVcfFolder ? 'Compare with the loaded population folder' : 'Load population data in the sidebar first'}
        >
          Population{!publicVcfFolder && <span className="view-tab-hint"> · not loaded</span>}
        </button>
        {hasSomatic && (
          <button
            role="tab"
            aria-selected={activeViewTab === 'somatic'}
            className={`view-tab-button ${activeViewTab === 'somatic' ? 'active' : ''}`}
            onClick={() => setActiveViewTab('somatic')}
            title="TandemTwister v0.6.0: somatic mosaicism of each copy at this locus"
          >
            Somatic
          </button>
        )}
      </div>

      <RegionInfoCard
        chr={record.chr}
        pos={record.pos}
        stop={record.stop}
        region={region}
        repeatLength={record.tr_start != null && record.tr_end != null ? record.tr_end - record.tr_start + 1 : undefined}
        gene={interpretation?.gene}
        disease={interpretation?.disease}
        inheritance={interpretation?.inheritance}
        verdictLabel={interpretation ? VERDICT_LABEL[interpretation.verdict] || interpretation.verdict : undefined}
        verdictColor={interpretation ? VERDICT_COLOR[interpretation.verdict] : undefined}
        genotype={record.hemizygous && record.gt.includes('/') ? record.gt.split('/')[0] : record.gt}
        detail={<>
          {record.id !== region && <>ID {record.id} · </>}
          {record.tr_start !== undefined && record.tr_end !== undefined && (
            <span title="Repeat interval without the anchor base (1-based, inclusive)">repeat {record.chr}:{record.tr_start}-{record.tr_end} · </span>
          )}
          {record.caller}
        </>}
        sizes={headlineSizes(record, interpretation, panelProps.alleleLabels)}
        badges={<>
          {isLowQual(record) && <span className="deleted-badge" title="FILTER=LOWQUAL in the VCF">LOWQUAL</span>}
          {record.hemizygous && <span className="deleted-badge" style={{ background: '#6366F1' }} title="Male sample, chrX/chrY outside the pseudo-autosomal regions: one allele">Hemizygous</span>}
          {record.phased && <span className="deleted-badge" style={{ background: '#0EA5E9' }} title="Phased genotype (|)">Phased</span>}
          {interpretation?.methylation?.alleles.some(a => a.status === 'hyper') && (
            <span className="deleted-badge" style={{ background: '#7C3AED' }}
              title={`Hypermethylated allele: ${interpretation.methylation.alleles.filter(a => a.status === 'hyper').map(a => `${a.label} ${Math.round((a.mean_5mC || 0) * 100)}%`).join(', ')}`}>5mC ↑</span>
          )}
          {record.hpm != null && (
            <span className="deleted-badge" style={{ background: '#0F766E' }}
              title={`Homopolymer genotyped with the homopolymer model (-hpm). HPM ${record.hpm} is the posterior of this genotype under the model: it ranks calls (higher = more certain), but it is too high as a probability of being right. ONT reads of a homopolymer can all be off by the same 1 bp.`}>
              HPM {record.hpm.toFixed(2)}
            </span>
          )}
          {record.model_changes?.stutter && (
            <span className="deleted-badge" style={{ background: '#0F766E' }}
              title={`The reads were first split into two alleles of ${mergedFrom(record.model_changes.stutter)}. The stutter model (-stm) decided that they are one allele of ${record.model_changes.stutter.lengths[0]} bp${record.model_changes.stutter.posterior != null ? ` (posterior ${record.model_changes.stutter.posterior.toFixed(3)})` : ''}. See the reads to check it.`}>
              Merged: {record.model_changes.stutter.lengths.join(' / ')} bp → {record.model_changes.stutter.lengths[0]} bp
            </span>
          )}
          {record.model_changes?.runs && (
            <span className="deleted-badge" style={{ background: '#0F766E' }}
              title={`The homopolymer model (-hpm) set the length of a run of one base inside the repeat: ${changedRuns(record.model_changes.runs)}.`}>
              Run length corrected
            </span>
          )}
          {!!record.not_spanning && (
            <span className="deleted-badge" style={{ background: '#B45309' }}
              title={`${record.not_spanning} read${record.not_spanning > 1 ? 's' : ''} end inside the repeat${record.caller?.startsWith('TRGT') ? '' : ' and were not used'}: an allele may be longer than reported (common for large expansions).`}>
              {record.not_spanning} {record.not_spanning === 1 ? 'read ends' : 'reads end'} in repeat
            </span>
          )}
          {record.somatic_run && (
            <span className="deleted-badge" style={{ background: '#7C3AED' }}
              title="VCF of tandemtwister somatic: it holds the two inherited alleles; mosaic lengths are in the Somatic tab">
              Somatic run
            </span>
          )}
          {interpretation?.methylation?.allele_specific && (
            <span className="deleted-badge" style={{ background: '#D97706' }} title="The two alleles differ in CpG methylation">Allele-specific 5mC</span>
          )}
        </>}
      />

      {/* Keep all tabs mounted but hidden - prevents recalculation on tab switch */}
      <div className={`view-tab-content ${activeViewTab === 'sequence' ? 'tab-active' : 'tab-hidden'}`}>
        {/* Size against the threshold, then the alleles, then the supporting detail */}
        {interpretation && <SizeCard record={record} interpretation={interpretation} labels={panelProps.alleleLabels} />}
        <AlleleTracks record={record} region={region} interpretation={interpretation} />
        <PathogenicityPanel {...panelProps} part="summary" />
        {interpretation?.methylation && (
          <MethylationPanel
            methylation={interpretation.methylation}
            gene={interpretation.gene}
            chr={record.chr}
            trStart={record.tr_start}
            trEnd={record.tr_end}
            pathogenicMin={interpretation.ranges?.pathogenic_min}
            populationFolder={publicVcfFolder}
          />
        )}
        <PathogenicityPanel {...panelProps} part="details" />
        <AnnotationPanel region={region} />
      </div>

      <div className={`view-tab-content ${activeViewTab === 'reads' ? 'tab-active' : 'tab-hidden'}`}>
        <ReadView record={record} region={region} vcfPath={vcfPath} interpretation={interpretation} active={activeViewTab === 'reads'} />
        {!hasSomatic && somaticStatus?.has_molecules && sideTables('reads')}
      </div>

      {hasSomatic && (
        <div className={`view-tab-content ${activeViewTab === 'somatic' ? 'tab-active' : 'tab-hidden'}`}>
          {sideTables('somatic')}
        </div>
      )}

      <div className={`view-tab-content ${activeViewTab === 'population' ? 'tab-active' : 'tab-hidden'}`}>
        <PopulationComparison 
          record={record} 
          region={region}
          publicVcfFolder={publicVcfFolder}
          interpretation={interpretation}
          vcfPath={vcfPath}
          onRegionSelect={onRegionSelect}
        />
      </div>
    </div>
  );
};

/** Allele sequences in the order of interpretation.alleles (h1, then h2 unless haploid/hemizygous). */
const interpretationSequences = (r: TRRecord): Array<string | null> => {
  const single = (r.ploidy ?? 2) === 1 || !!r.hemizygous;
  const seq = (missing: boolean | undefined, s: string) => (missing || !s || s === '.' ? null : s);
  const out = [seq(r.missing_h1, r.alt_allele1)];
  if (!single) out.push(seq(r.missing_h2, r.alt_allele2));
  return out;
};

/** Allele sizes against the published ranges and gnomAD, in one plot when both use the same units. */
const SizeCard: React.FC<{ record: TRRecord; interpretation: Interpretation; labels: string[] }> = ({ record, interpretation: it, labels }) => {
  const r = it.ranges;
  const hasRanges = r.pathogenic_min != null || r.pathogenic_max != null;
  const motif = it.alleles.find(a => a.disease_motif)?.disease_motif || it.pathogenic_motifs[0];
  const label = (i: number) => labels[i] || `A${i + 1}`;
  const gauge = hasRanges ? (
    <ThresholdGauge ranges={r} subBands={it.sub_bands} motif={motif} contraction={it.alleles.some(a => a.contraction_locus)}
      markers={it.alleles.map((a, i) => ({ label: label(i), units: a.units, category: a.category }))} />
  ) : undefined;
  if (it.background && record.tr_start != null && record.tr_end != null) {
    return (
      <section className="card" aria-label="Allele size in context">
        <ReferenceBackground title="Allele size in context" foldNotes gauge={gauge} diseaseMotifs={it.pathogenic_motifs}
          chr={record.chr} start={record.tr_start} end={record.tr_end} ranges={r} subBands={it.sub_bands}
          markers={it.alleles.map((a, i) => ({ label: label(i), placement: a.background, category: a.category, units: a.units }))} />
      </section>
    );
  }
  return gauge ? <section className="card" aria-label="Allele size in context"><h3 className="card-title">Allele size in context</h3>{gauge}</section> : null;
};

/** Headline numbers of the locus header. */
const headlineSizes = (record: TRRecord, it: Interpretation | null, labels: string[]) => {
  if (!it) {
    const single = (record.ploidy ?? 2) === 1 || !!record.hemizygous;
    if (record.CN_H1 == null && record.CN_H2 == null && record.sequences && !(record.missing_h1 && (single || record.missing_h2))) {   // no motif: lengths
      const bp = (missing: boolean | undefined, seq: string) => (missing || !seq ? '–' : `${(seq.length - 1).toLocaleString('en-US')} bp`);
      return [
        { label: 'Reference', value: bp(false, record.ref_allele), title: 'Length of the reference allele' },
        { label: single ? 'Allele' : 'Allele 1', value: bp(record.missing_h1, record.alt_allele1), title: 'Length of the allele' },
        ...(single ? [] : [{ label: 'Allele 2', value: bp(record.missing_h2, record.alt_allele2), title: 'Length of the allele' }]),
      ];
    }
    const cnTitle = record.copies_found_here ? 'Copies counted by ProleTRact in the allele' : 'Copy number in the VCF';
    return [
      { label: 'Reference', value: record.ref_CN || record.motif_ids_ref?.length || '–', title: record.reference_found_here ? 'Copies in the reference, counted by ProleTRact: the VCF does not have them' : 'Copy number of the reference allele' },
      { label: single ? 'Allele' : 'Allele 1', value: record.CN_H1 ?? '–', range: copyRange(record, 0), title: cnTitle },
      ...(single ? [] : [{ label: 'Allele 2', value: record.CN_H2 ?? '–', range: copyRange(record, 1), title: cnTitle }]),
    ];
  }
  const r = it.ranges;
  const contraction = it.alleles.some(a => a.contraction_locus);
  const threshold = contraction ? (r.pathogenic_max != null ? `≤${r.pathogenic_max}` : null) : (r.pathogenic_min != null ? `≥${r.pathogenic_min}` : null);
  // RFC1: 0 units of the disease motif although the allele has copies of another one
  const otherMotif = it.alleles.some((a, i) => a.units === 0 && Number(i === 0 ? record.CN_H1 : record.CN_H2) > 0);
  const motif = otherMotif ? ` ${it.alleles.find(a => a.disease_motif)?.disease_motif || it.pathogenic_motifs[0] || ''}` : '';
  return [
    ...it.alleles.map((a, i) => ({
      label: `${labels[i] || `Allele ${i + 1}`}${motif}`, value: a.units ?? '–', range: a.units_range && a.units_range[0] !== a.units_range[1] ? `${a.units_range[0]}–${a.units_range[1]}` : null, category: a.category,
      title: a.variant_unit ? 'Pathogenic (frameshift) units' : `Units of ${a.disease_motif || 'the disease motif'}, interruptions included`,
    })),
    ...(threshold ? [{ label: `Pathogenic${motif}`, value: threshold, title: 'Published pathogenic range, in the same units' }] : []),
  ];
};

export default RegionVisualization;
