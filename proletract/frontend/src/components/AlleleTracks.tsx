import React, { useMemo, useState } from 'react';
import Icon from './Icon';
import { TRRecord } from '../lib/trRecord';
import { CATEGORY_COLOR, CATEGORY_LABEL, Interpretation } from '../lib/interpretation';
import { recordTracks, startsWithAnchor } from '../lib/recordTracks';
import TrackView, { Track } from './TrackView';

interface Props {
  record: TRRecord;
  region: string;
  interpretation?: Interpretation | null;
}

/** Reference and sample alleles of one record. */
const AlleleTracks: React.FC<Props> = ({ record, region, interpretation }) => {
  const motifs = record.motifs;
  const hasAnchor = startsWithAnchor(record);
  const [copied, setCopied] = useState<string | null>(null);

  const tracks = useMemo(() => recordTracks(record, interpretation), [record, interpretation]);

  const copySequence = (t: Track) => {
    navigator.clipboard?.writeText(t.sequence.slice(hasAnchor ? 1 : 0)).then(() => {
      setCopied(t.key);
      window.setTimeout(() => setCopied(null), 1200);
    }).catch(() => undefined);
  };

  const renderSide = (t: Track) => {
    const category = t.interp?.category;
    const units = t.interp?.units;
    return (
      <>
        <span className="at-name">
          {category && <i className="at-dot" style={{ background: CATEGORY_COLOR[category] || '#94A3B8' }} />}
          {t.label}
        </span>
        <span className="at-sub">
          {t.state !== 'present' ? (t.state === 'deleted' ? 'CN 0' : './.')
            : units != null ? `${units} ${t.interp?.variant_unit ? 'pathogenic units' : 'units'}${category ? ` · ${(CATEGORY_LABEL[category] || category).toLowerCase()}` : ''}`
              : `${t.cn || t.copies} copies`}
        </span>
      </>
    );
  };

  const renderMeta = (t: Track) => t.state === 'present' && (
    <>
      <span className="at-name" title={`${t.copies} motif copies in the VCF, ${t.coverage}% of the bases covered by motifs`}>
        {t.length.toLocaleString('en-US')} bp
        <button type="button" className="at-icon-button" onClick={() => copySequence(t)}
          title={hasAnchor ? 'Copy the sequence (without the anchor base)' : 'Copy the sequence'} aria-label={`Copy the sequence of ${t.label}`}>
          <Icon name={copied === t.key ? 'check' : 'copy'} />
        </button>
      </span>
      <span className="at-sub">
        {!t.reference && t.reads !== undefined && (
          <span title={record.dp_combined ? 'Homozygous call: TandemTwister reports one read count for the locus (both alleles together)' : 'Reads supporting this allele'}>
            {t.reads} {t.reads === 1 ? 'read' : 'reads'}{record.dp_combined ? ' (locus)' : ''}
          </span>
        )}
        {t.methylation?.mean_5mC != null && (
          <span title={`Mean CpG 5mC probability (MF), from ${t.methylation.cpg_calls ?? 0} CpG calls in ${t.methylation.reads ?? 0} reads`}>
            {' · '}5mC {Math.round(t.methylation.mean_5mC * 100)}%
          </span>
        )}
      </span>
    </>
  );

  return (
    <TrackView
      title="Allele structure" figureName={[interpretation?.gene, region].filter(Boolean).join(' ')} tracks={tracks} motifs={motifs} hasAnchor={hasAnchor} resetKey={record}
      renderSide={renderSide} renderMeta={renderMeta}
      message={t => t.reference ? 'No reference sequence in the VCF.'
        : t.state === 'deleted' ? 'The repeat is deleted on this allele (CN = 0).'
          : 'No genotype at this locus (./.), e.g. no spanning reads. This is missing data, not a deletion.'}
    />
  );
};

export default AlleleTracks;
