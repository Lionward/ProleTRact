import React, { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import { API_BASE } from '../lib/api';
import { TRRecord } from '../lib/trRecord';
import { Interpretation } from '../lib/interpretation';
import { ReadData, ReadGroup, SortKey, groupLabel, readTracks } from '../lib/reads';
import { startsWithAnchor } from '../lib/recordTracks';
import { changedRuns, mergedFrom } from '../lib/modelChanges';
import TrackView, { Track } from './TrackView';
import ReadPileup from './ReadPileup';

interface Props {
  record: TRRecord;
  region: string;
  vcfPath: string;
  interpretation?: Interpretation | null;
  /** Fetch when the tab is opened */
  active: boolean;
}

const SORTS: Array<[SortKey, string]> = [['length', 'Length'], ['strand', 'Strand'], ['haplotype', 'HP tag'], ['methylation', 'Methylation']];
const PER_GROUP = 60;
const MORE = 500;

/** Every read at one locus, drawn like the alleles and grouped by the allele it supports. */
const ReadView: React.FC<Props> = ({ record, region, vcfPath, interpretation, active }) => {
  const [data, setData] = useState<ReadData | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [sort, setSort] = useState<SortKey>('length');
  const [limit, setLimit] = useState(PER_GROUP);
  /** Group shown alone, on its own scale */
  const [only, setOnly] = useState<string | null>(null);

  useEffect(() => { setData(null); setLimit(PER_GROUP); setOnly(null); }, [vcfPath, region]);
  useEffect(() => {
    if (!active) return;
    const controller = new AbortController();
    setError(null);
    axios.get(`${API_BASE}/api/vcf/reads`, { params: { vcf_path: vcfPath, region, per_group: limit }, signal: controller.signal })
      .then(r => setData(r.data))
      .catch(e => { if (!axios.isCancel(e)) setError(e.response?.data?.detail || e.message); });
    return () => controller.abort();
  }, [active, vcfPath, region, limit]);

  const hasAnchor = startsWithAnchor(record);
  const { tracks, groupOf } = useMemo(
    () => (data?.has_sequences ? readTracks({ ...data, groups: data.groups.filter(g => !only || g.key === only) }, record, interpretation, hasAnchor, sort) : { tracks: [] as Track[], groupOf: new Map<string, ReadGroup>() }),
    [data, record, interpretation, hasAnchor, sort, only]);

  if (!active) return null;
  if (error) return <div className="error-message">The reads could not be loaded: {error}</div>;
  if (!data) return <div className="loading-message">Loading the reads…</div>;
  if (data.pileup) {
    return data.pileup.panels.length
      ? <ReadPileup data={data.pileup} caller="ExpansionHunter" name={[interpretation?.gene, region, 'reads'].filter(Boolean).join(' ')} />
      : <div className="no-data-message">No read touches the repeat at this locus.</div>;
  }
  if (!data.has_sequences && record.caller?.startsWith('ExpansionHunter')) {
    return (
      <section className="card read-help">
        <h3 className="card-title">See the reads behind each allele</h3>
        <p>ExpansionHunter writes them to <code>&lt;prefix&gt;_realigned.bam</code>, next to <code>&lt;prefix&gt;.vcf</code>. Keep both files together, with the same prefix.</p>
      </section>
    );
  }
  if (!data.has_sequences && record.caller?.startsWith('TRGT')) {
    return (
      <section className="card read-help">
        <h3 className="card-title">See the reads behind each allele</h3>
        <p>TRGT writes them to <code>&lt;output&gt;.spanning.bam</code>. Put this file next to the VCF, with the same name before the ending.</p>
        <p className="muted">It is not written with <code>--disable-bam-output</code>.</p>
      </section>
    );
  }
  if (!data.has_sequences && record.caller && !record.caller.startsWith('TandemTwister')) {
    return (
      <section className="card read-help">
        <h3 className="card-title">No reads for this file</h3>
        <p>The read view works with files of TandemTwister, TRGT and ExpansionHunter. {record.caller.split(' ')[0]} writes no reads that ProleTRact can show.</p>
      </section>
    );
  }
  if (!data.has_sequences) {
    return (
      <section className="card read-help">
        <h3 className="card-title">See the reads behind each allele</h3>
        <p>{data.available ? 'The table of the reads next to this VCF has no sequences.' : 'There is no table of the reads next to this VCF.'}{' '}
          Run TandemTwister 0.8.1 or newer with <code>-rs true</code>. It writes <code>&lt;output&gt;.molecules.tsv.gz</code>, and ProleTRact finds it when it lies next to the VCF:</p>
        <pre>tandemtwister germline -b sample.bam -r ref.fa -m repeats.bed -o sample -sn sample -rt CCS -s 0 -rs true</pre>
        <p className="muted">The VCF does not change. Add <code>-meth true</code> for the methylation of each read.</p>
      </section>
    );
  }
  if (!tracks.length) return <div className="no-data-message">No read reaches into the repeat at this locus.</div>;

  const visible = data.groups.filter(g => !only || g.key === only);
  const shown = visible.reduce((n, g) => n + g.reads.length, 0);
  const total = visible.reduce((n, g) => n + g.total, 0);
  const all = data.groups.flatMap(g => g.reads);
  const sorts = SORTS.filter(([k]) => k === 'length' || k === 'strand'
    || (k === 'haplotype' ? all.some(r => r.haplotype) : all.some(r => r.methylation !== null)));

  const renderSide = (t: Track) => {
    const g = groupOf.get(t.key);
    if (t.thin) return null;
    return <><span className="at-name">{t.label}</span>{g && <span className="at-units">{g.total} {g.total === 1 ? 'read' : 'reads'}</span>}</>;
  };
  const renderMeta = (t: Track) => {
    if (t.thin) {
      return <><span>{t.open ? '≥ ' : ''}{t.length.toLocaleString('en-US')} bp</span>{t.methylation?.mean_5mC != null && <span>5mC {Math.round(t.methylation.mean_5mC * 100)}%</span>}</>;
    }
    const g = groupOf.get(t.key);
    if (t.state !== 'present') return null;
    return <><span className="at-units">{t.length.toLocaleString('en-US')} bp</span>
      {g && g.identical !== null && <span className="at-sub" title={`${g.within_one_motif} of ${g.total} are within one motif of this length`}>{g.identical} identical</span>}</>;
  };

  return (
    <TrackView
      title="Reads" compact figureName={[interpretation?.gene, region, 'reads'].filter(Boolean).join(' ')}
      tracks={tracks} motifs={record.motifs} hasAnchor={hasAnchor} resetKey={`${region} ${only}`}
      renderSide={renderSide} renderMeta={renderMeta}
      message={t => (t.key === 'ends' ? 'The repeat is at least as long as these reads show.'
        : t.key === 'none' ? 'Used reads that fit no allele of the VCF, or a locus called with the homopolymer model.' : 'No sequence in the VCF.')}
      controls={<>
        {data.groups.length > 1 && (
          <label className="read-sort">Show <select value={only ?? ''} onChange={e => setOnly(e.target.value || null)}>
            <option value="">All reads</option>
            {data.groups.map(g => <option key={g.key} value={g.key}>{groupLabel(g.key)}</option>)}
          </select></label>
        )}
        <label className="read-sort">Sort by <select value={sort} onChange={e => setSort(e.target.value as SortKey)}>
          {sorts.map(([k, label]) => <option key={k} value={k}>{label}</option>)}
        </select></label>
      </>}
      footer={
        <p className="read-note">
          Each thin row is one read. The row above a group is the allele in the VCF.
          {tracks.some(t => t.open) && ' An arrow marks where a read ends but the repeat goes on.'}
          {record.model_changes?.stutter && <> The stutter model made two alleles one: {mergedFrom(record.model_changes.stutter)}. So these reads can have two common lengths.</>}
          {record.model_changes?.runs && <> The homopolymer model corrected a run of one base ({changedRuns(record.model_changes.runs)}), so most reads can differ from the allele there.</>}
          {shown < total && <> Showing {shown} of {total} reads, spread evenly over the lengths.{' '}
            {limit < MORE && <button type="button" className="at-text-button" onClick={() => setLimit(MORE)}>Show more</button>}</>}
        </p>
      }
    />
  );
};

export default ReadView;
