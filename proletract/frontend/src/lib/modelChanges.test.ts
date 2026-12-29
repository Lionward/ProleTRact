import { changedRuns, mergedFrom } from './modelChanges';

test('the merged alleles are listed with their reads, the kept one first', () => {
  expect(mergedFrom({ posterior: 0.98, lengths: [36, 34], reads: [29, 1] })).toBe('36 bp (29 reads) and 34 bp (1 read)');
  expect(mergedFrom({ posterior: null, lengths: [1200, 1198], reads: null })).toBe('1,200 bp and 1,198 bp');
});

test('the changed runs name the allele', () => {
  const a = { base: 'A', from: 21, to: 18 };
  const t = { base: 'T', from: 9, to: 8 };
  expect(changedRuns([[a], [a]])).toBe('both alleles 21 → 18 A');
  expect(changedRuns([[], [t]])).toBe('allele 2 9 → 8 T');
  expect(changedRuns([[t], [t, a]])).toBe('allele 1 9 → 8 T; allele 2 9 → 8 T, 21 → 18 A');
});
