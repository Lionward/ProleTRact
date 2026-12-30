import React, { useMemo } from 'react';
import { AlleleInterpretation, CATEGORY_COLOR, CATEGORY_LABEL, isNotable, shortMotif } from '../lib/interpretation';
import { canonicalMotif } from '../lib/motifColors';
import { repeatLength } from '../lib/trackLayout';
import TrackView, { Track, buildTrack } from './TrackView';

interface Props {
  /** Rows in display order; "Ref" is the reference allele. */
  sequences: Array<{ name: string; sequence: string }>;
  spanList: string[];
  /** Motif ids per row, as indices into `motifs`. */
  motifIdsList: string[][];
  motifs: string[];
  hasAnchor: boolean;
  /** The caller only counted the copies: no bases are drawn */
  plain?: boolean;
  alleleInterp?: Map<string, AlleleInterpretation>;
  pathogenicMin?: number;
  diseaseMotif?: string;
  isHighlighted?: (name: string) => boolean;
  labelOf?: (name: string) => string;
  onRowClick?: (name: string) => void;
  controls?: React.ReactNode;
  footer?: React.ReactNode;
  resetKey: unknown;
  figureName?: string;
}

const defaultLabel = (name: string) => name.replace(/[_.-](?:h|hap|haplotype_?)([12])$/i, ' H$1');

/** Allele structures of a cohort: one thin row per allele, all on the same scale. */
const CohortTracks: React.FC<Props> = ({
  sequences, spanList, motifIdsList, motifs, hasAnchor, plain = false, alleleInterp, pathogenicMin, diseaseMotif,
  isHighlighted, labelOf = defaultLabel, onRowClick, controls, footer, resetKey, figureName,
}) => {
  const tracks = useMemo<Track[]>(() => {
    const ref = sequences.findIndex(sq => sq.name === 'Ref');
    return sequences.map((sq, i) => {
    const reference = sq.name === 'Ref';
    const interp = alleleInterp?.get(sq.name) ?? null;
    const empty = repeatLength(sq.sequence, motifIdsList[i] || [], hasAnchor) === 0;
    // the same sequence is always drawn with the same motifs as the reference row
    const from = ref >= 0 && sq.sequence === sequences[ref].sequence ? ref : i;
    const track = buildTrack({ key: sq.name, label: reference ? 'Reference' : labelOf(sq.name), reference, cn: null, interp },
      empty ? 'deleted' : 'present', sq.sequence, spanList[from] || '', motifIdsList[from] || [], motifs, hasAnchor);
    return plain ? { ...track, plain } : track;
    });
  // labelOf is a pure formatter
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [sequences, spanList, motifIdsList, motifs, hasAnchor, plain, alleleInterp]);

  // A length threshold only means something where the repeat is made of the disease motif (not at RFC1)
  const guide = useMemo(() => {
    if (!pathogenicMin || !diseaseMotif) return null;
    const target = canonicalMotif(diseaseMotif);
    if (!motifs.length || motifs.some(m => canonicalMotif(m) !== target)) return null;
    const bp = pathogenicMin * diseaseMotif.length;
    return { bp, label: `Pathogenic from ${pathogenicMin} units (${bp.toLocaleString('en-US')} bp)` };
  }, [pathogenicMin, diseaseMotif, motifs]);

  if (!sequences.length) return null;

  const composition = (t: Track) => {
    const n = new Map<number, number>();
    t.parts.forEach(p => { if (p.type === 'motif') n.set(p.motifId ?? 0, (n.get(p.motifId ?? 0) || 0) + 1); });
    return Array.from(n.entries()).sort((a, b) => b[1] - a[1]).map(([id, k]) => `${shortMotif(motifs[id])} ×${k}`).join(', ');
  };

  return (
    <TrackView
      title="Allele structures" figureName={figureName} tracks={tracks} motifs={motifs} hasAnchor={hasAnchor} compact resetKey={resetKey}
      guide={guide} controls={controls} footer={footer}
      isHighlighted={isHighlighted ? t => isHighlighted(t.key) : undefined}
      onRowClick={onRowClick ? t => onRowClick(t.key) : undefined}
      message={() => 'Repeat deleted'}
      renderSide={t => {
        const category = t.interp?.category;
        return (
          <>
            <span className="at-name" title={composition(t) || undefined}>
              <i className="at-dot" style={{ background: category ? CATEGORY_COLOR[category] || '#94A3B8' : 'transparent' }}
                title={category ? CATEGORY_LABEL[category] || category : undefined} />
              {t.label}
            </span>
            {category && isNotable(category) && <span className="at-sub">{(CATEGORY_LABEL[category] || category).toLowerCase()}</span>}
          </>
        );
      }}
      renderMeta={t => (
        <>
          <span className="at-units">{t.interp?.units != null && (t.interp.units > 0 || !t.copies) ? `${t.interp.units} units` : t.copies ? `${t.copies} copies` : ''}</span>
          <span className="at-sub">{t.length.toLocaleString('en-US')} bp</span>
        </>
      )}
    />
  );
};

export default CohortTracks;
