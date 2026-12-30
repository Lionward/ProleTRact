import { Track, buildTrack } from '../components/TrackView';
import { Interpretation } from './interpretation';
import { TRRecord } from './trRecord';

/** TandemTwister >= 0.4.0 puts POS on the base before the repeat. */
export const startsWithAnchor = (record: TRRecord): boolean => record.tr_start !== undefined && record.tr_start === record.pos + 1;

type AlleleState = 'present' | 'deleted' | 'nocall' | 'absent';

/** What to draw for one haplotype of a (possibly haploid / no-call) record. */
const alleleState = (record: TRRecord, hap: 1 | 2): AlleleState => {
  const ploidy = record.ploidy ?? 2;
  if (hap === 2 && (ploidy === 1 || record.hemizygous)) return 'absent';
  const missing = hap === 1 ? record.missing_h1 : record.missing_h2;
  if (missing || record.gt === './.' || record.gt === '.') return 'nocall';
  const cn = hap === 1 ? record.CN_H1 : record.CN_H2;
  const seq = hap === 1 ? record.alt_allele1 : record.alt_allele2;
  if (cn === '0') return 'deleted';
  if (!seq || seq === '.') return 'nocall';
  return 'present';
};

/** Reference and sample alleles of one record, as rows to draw. */
export const recordTracks = (record: TRRecord, interpretation?: Interpretation | null): Track[] => {
  const motifs = record.motifs;
  const hasAnchor = startsWithAnchor(record);
  const single = (record.ploidy ?? 2) === 1 || !!record.hemizygous;
  const present = !!record.ref_allele && record.ref_allele !== '.';
  const out = [buildTrack({ key: 'ref', label: 'Reference', reference: true, cn: record.ref_CN },
    present ? 'present' : 'nocall', record.ref_allele, record.spans[0] || '', record.motif_ids_ref, motifs, hasAnchor)];
  ([1, 2] as const).forEach(hap => {
    const state = alleleState(record, hap);
    if (state === 'absent') return;
    const label = single ? (record.hemizygous ? 'Allele (hemizygous)' : 'Allele (haploid)') : `Allele ${hap}`;
    out.push(buildTrack({
      key: `h${hap}`, label,
      cn: hap === 1 ? record.CN_H1 : record.CN_H2,
      reads: (hap === 1 ? record.supported_reads_h1 : record.supported_reads_h2) ?? undefined,
      readsOfLocus: !!record.dp_combined,
      methylation: record.methylation?.[hap - 1] ?? null,
      interp: interpretation?.alleles?.[single ? 0 : hap - 1] ?? null,
    }, state, hap === 1 ? record.alt_allele1 : record.alt_allele2, record.spans[hap] || '',
    hap === 1 ? record.motif_ids_h1 : record.motif_ids_h2, motifs, hasAnchor));
  });
  if (record.sequences === 'counts') out.forEach(t => { t.plain = true; });
  return out;
};
