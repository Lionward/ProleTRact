import { recordTracks } from './recordTracks';
import { trackParts } from './trackLayout';
import { TRRecord, copyRange, missingInVcf } from './trRecord';

const record = (over: Partial<TRRecord>): TRRecord => ({
  chr: 'chr1', pos: 99, stop: 109, id: 'chr1:99-109', tr_start: 100, tr_end: 109, motifs: [], motif_ids_h1: [], motif_ids_h2: [],
  motif_ids_ref: [], ref_CN: null, CN_H1: null, CN_H2: null, spans: ['', '', ''], ref_allele: 'N'.repeat(11), alt_allele1: 'N'.repeat(11),
  alt_allele2: 'N'.repeat(26), gt: '0/1', ploidy: 2, supported_reads_h1: null, supported_reads_h2: null, sequences: 'length', caller: 'inquiSTR 0.33.0', ...over,
});

test('alleles without bases are drawn as unknown, not as interruptions', () => {
  const [ref, a, b] = recordTracks(record({}));
  expect([ref.length, a.length, b.length]).toEqual([10, 10, 25]);
  expect(b.parts.map(p => p.type)).toEqual(['anchor', 'unknown']);
  expect(b.reads).toBeUndefined();
});

test('an N inside a known sequence is still an interruption', () => {
  expect(trackParts('NCAGNACAG', '(2-4)_(7-9)', ['0', '0'], ['CAG'], true).map(p => p.type)).toEqual(['anchor', 'motif', 'interruption', 'motif']);
});

test('a range is shown only if it has more than one number', () => {
  const r = record({ sequences: 'counts', caller: 'GangSTR 2.5.0', copy_ranges: [[4, 4], [8, 14]] });
  expect([copyRange(r, 0), copyRange(r, 1), copyRange(record({}), 0)]).toEqual([null, '8–14', null]);
  expect(missingInVcf(r)).toContain('only copy numbers');
});

test('the page says what the file does not contain', () => {
  expect(missingInVcf(record({}))).toContain('only the length');
  expect(missingInVcf(record({ sequences: 'motifs', caller: 'vamos 3.1.1' }))).toContain('vamos 3.1.1 writes only the order');
  expect(missingInVcf(record({ sequences: 'full', copies_found_here: true, caller: 'LongTR' }))).toContain('found the copies');
  expect(missingInVcf(record({ sequences: 'full', caller: 'TRGT 5.1.0' }))).toBeNull();
});
