import { Read, ReadData, readTracks } from './reads';
import { TRRecord } from './trRecord';

const spans = (n: number, from: number) => Array.from({ length: n }, (_, i) => `(${from + 3 * i}-${from + 3 * i + 2})`).join('_');
const read = (units: number, extra: Partial<Read> = {}): Read => ({
  read: `r${units}`, status: 'spanning', length: 3 * units, side: null, sequence: `T${'CAG'.repeat(units)}`, spans: spans(units, 2), motif_ids: Array(units).fill('0'),
  haplotype: null, strand: '+', mapq: 60, base_quality: 30, read_length: 5000, methylation: null, cpgs: null, identical: null, ...extra,
});
const partial = (units: number, side: 'left' | 'right') => read(units, { status: 'ends_in_repeat', side, sequence: 'CAG'.repeat(units), spans: spans(units, 1) });
const record = {
  chr: 'chr1', pos: 100, stop: 130, tr_start: 101, tr_end: 130, motifs: ['CCG', 'CAG'], motif_ids_h1: Array(10).fill('1'), motif_ids_h2: Array(20).fill('1'), motif_ids_ref: [],
  CN_H1: '10', CN_H2: '20', spans: ['', spans(10, 2), spans(20, 2)], ref_allele: 'T', alt_allele1: `T${'CAG'.repeat(10)}`, alt_allele2: `T${'CAG'.repeat(20)}`, gt: '1/2',
} as unknown as TRRecord;
const group = (key: string, reads: Read[]) => ({ key, total: reads.length, reads, identical: null, within_one_motif: null });

test('reads follow their allele, and use the motif numbers of the VCF', () => {
  const data: ReadData = { available: true, has_sequences: true, motifs: ['CAG'], groups: [group('1', [read(10), read(9)]), group('2', [read(20)])] };
  const { tracks } = readTracks(data, record, null, true, 'length');
  expect(tracks.map(t => [t.key.split(':')[0], !!t.thin, t.length])).toEqual([['h1', false, 30], ['h1', true, 30], ['h1', true, 27], ['h2', false, 60], ['h2', true, 60]]);
  expect(tracks[1].parts.filter(p => p.type === 'motif').every(p => p.motifId === 1)).toBe(true);
  expect(tracks[1].parts.map(p => [p.start, p.end])).toEqual(tracks[0].parts.map(p => [p.start, p.end]));
});

test('a read that ends inside the repeat lies at the border it reaches and is open on the other side', () => {
  const data: ReadData = { available: true, has_sequences: true, motifs: ['CAG'], groups: [group('2', [read(20)]), group('ends', [partial(5, 'left'), partial(5, 'right')])] };
  const [, spanning, , left, right] = readTracks(data, record, null, true, 'length').tracks;
  const motif = (t: typeof left) => t.parts.filter(p => p.type === 'motif');
  expect(left.open).toBe('right');
  expect(motif(left)[0].start).toBe(motif(spanning)[0].start);
  expect(right.open).toBe('left');
  expect(motif(right)[4].end).toBe(motif(spanning)[19].end);
  expect(right.length).toBe(15);
});
