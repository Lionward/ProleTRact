import { Track, buildTrack } from '../components/TrackView';
import { Interpretation } from './interpretation';
import { TRRecord } from './trRecord';
import { PileupData } from './pileup';

/** One read of GET /api/vcf/reads */
export interface Read {
  read: string;
  status: string;
  /** Bases of the repeat; for a read that ends inside it, the bases it has */
  length: number;
  /** Border of the repeat that a read reaches when it ends inside it */
  side: 'left' | 'right' | null;
  sequence: string;
  spans: string;
  motif_ids: string[];
  haplotype: number | null;
  strand: string;
  mapq: number | null;
  base_quality: number | null;
  read_length: number | null;
  methylation: number | null;
  cpgs: number | null;
  identical: boolean | null;
}

export interface ReadGroup {
  /** Allele of the VCF ("1", "2", "1,2" when there is only one), "." = no allele, "ends" = ends inside the repeat */
  key: string;
  total: number;
  reads: Read[];
  identical: number | null;
  within_one_motif: number | null;
}

export interface ReadData {
  available: boolean;
  has_sequences: boolean;
  motifs: string[];
  groups: ReadGroup[];
  /** Short reads of ExpansionHunter, lined up along the alleles */
  pileup?: PileupData;
}

export type SortKey = 'length' | 'strand' | 'haplotype' | 'methylation';

const order: Record<SortKey, (a: Read, b: Read) => number> = {
  length: () => 0, // as sent: longest first
  strand: (a, b) => a.strand.localeCompare(b.strand),
  haplotype: (a, b) => (a.haplotype || 9) - (b.haplotype || 9),
  methylation: (a, b) => (b.methylation ?? -1) - (a.methylation ?? -1),
};

const readLabel = (r: Read): string => [
  r.read, `${r.strand} strand`, r.haplotype ? `HP ${r.haplotype}` : '', r.mapq !== null ? `MAPQ ${r.mapq}` : '',
  r.base_quality !== null ? `base quality ${Math.round(r.base_quality)}` : '',
].filter(Boolean).join(', ');

/** Move a track to the right by whole bases; the free space is drawn as nothing. */
const shifted = (t: Track, by: number): Track => (by <= 0 ? t : {
  ...t,
  sequence: ' '.repeat(by) + t.sequence,
  parts: [{ start: 0, end: by - 1, type: 'anchor' }, ...t.parts.map(p => ({ ...p, start: p.start + by, end: p.end + by }))],
  runs: t.runs.map(r => ({ ...r, start: r.start + by, end: r.end + by })),
});

export const groupLabel = (key: string): string => (key === 'ends' ? 'End inside the repeat' : key === '.' ? 'No allele'
  : key === '1,2' ? 'Both alleles' : `Allele ${key}`);

/** Rows of the read view: each allele of the VCF, followed by its reads. */
export const readTracks = (
  data: ReadData, record: TRRecord, interpretation: Interpretation | null | undefined, hasAnchor: boolean, sort: SortKey,
): { tracks: Track[]; groupOf: Map<string, ReadGroup> } => {
  const motifs = record.motifs;
  const tracks: Track[] = [];
  const groupOf = new Map<string, ReadGroup>();
  // the table can list the motifs in another order than the VCF
  const vcfId = data.motifs.map((m, i) => { const at = motifs.indexOf(m); return String(at < 0 ? i : at); });
  const single = (record.ploidy ?? 2) === 1 || !!record.hemizygous;
  // reads that reach the right border end where the longest one ends
  const longest = Math.max(1, ...data.groups.flatMap(g => g.reads.map(r => r.sequence.length + (g.key === 'ends' && hasAnchor ? 1 : 0))));

  data.groups.forEach(g => {
    const partial = g.key === 'ends';
    const second = g.key === '2';
    const header = partial || g.key === '.' ? (partial ? 'ends' : 'none') : `h${g.key}`;
    if (partial || g.key === '.') {
      tracks.push({
        key: header, label: groupLabel(g.key), state: 'nocall', message: g.key === 'ends' ? 'the repeat is at least this long' : 'not used for the call', sequence: '', length: 0, parts: [], runs: [], copies: 0, coverage: 0, cn: null,
      });
    } else {
      const sequence = second ? record.alt_allele2 : record.alt_allele1;
      tracks.push(buildTrack({
        key: header, label: single ? 'Allele' : groupLabel(g.key),
        cn: second ? record.CN_H2 : record.CN_H1, reads: g.total,
        interp: interpretation?.alleles?.[single || !second ? 0 : 1] ?? null,
      }, sequence && sequence !== '.' ? 'present' : 'nocall', sequence, record.spans[second ? 2 : 1] || '',
      second ? record.motif_ids_h2 : record.motif_ids_h1, motifs, hasAnchor));
    }
    groupOf.set(header, g);
    [...g.reads].sort(order[sort]).forEach((r, i) => {
      const t = buildTrack({
        key: `${header}:${i}:${r.read}`, label: readLabel(r), cn: null,
        methylation: r.methylation === null ? null : { mean_5mC: r.methylation, cpg_calls: r.cpgs, reads: 1 } as Track['methylation'],
      }, 'present', r.sequence, r.spans, r.motif_ids.map(id => vcfId[Number(id)] ?? id), motifs, hasAnchor && !partial);
      t.thin = true;
      if (!partial) { tracks.push(t); return; }
      // the table has these reads without the base in front of the repeat
      const from = hasAnchor ? 1 : 0;
      if (r.side) t.open = r.side === 'left' ? 'right' : 'left';
      tracks.push(shifted(t, r.side === 'right' ? Math.max(from, longest - t.sequence.length) : from));
    });
  });
  return { tracks, groupOf };
};
