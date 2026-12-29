import { compareRegions, locate, overlapping, searchCoordinates } from './regions';

const sorted = ['chr10:5-9', 'chrX:1-4', 'chr2:50-60', 'chr2:7-9', 'chrM:1-2'].sort(compareRegions);

test('regions sort in genome order', () => {
  expect(sorted).toEqual(['chr2:7-9', 'chr2:50-60', 'chr10:5-9', 'chrM:1-2', 'chrX:1-4']);
});

test('a listed region has its index and neighbours', () => {
  expect(locate(sorted, 'chr2:50-60')).toEqual({ index: 1, previous: 'chr2:7-9', next: 'chr10:5-9' });
  expect(locate(sorted, 'chr2:7-9').previous).toBeNull();
  expect(locate(sorted, 'chrX:1-4').next).toBeNull();
});

test('stepping works from a region that is not in the list', () => {
  expect(locate(sorted, 'chr2:20-30')).toEqual({ index: null, previous: 'chr2:7-9', next: 'chr2:50-60' });
  expect(locate(sorted, 'chrY:1-2')).toEqual({ index: null, previous: 'chrX:1-4', next: null });
  expect(locate([], 'chr1:1-2')).toEqual({ index: null, previous: null, next: null });
});

test('a catalog interval finds the overlapping cohort region', () => {
  expect(overlapping(sorted, 'chr2:55-90')).toBe('chr2:50-60');
  expect(overlapping(sorted, 'chr3:55-90')).toBeNull();
});

test('typed coordinates find loci by range, by one position and while typing', () => {
  expect(searchCoordinates(sorted, 'chr2:55-90', 8)).toEqual(['chr2:50-60']);
  expect(searchCoordinates(sorted, 'CHR2:5,5', 8)).toEqual(['chr2:50-60']);
  expect(searchCoordinates(sorted, 'x:2', 8)).toEqual(['chrX:1-4']);
  expect(searchCoordinates(sorted, 'chr2:5', 8)).toEqual(['chr2:50-60']);
  expect(searchCoordinates(sorted, 'HTT', 8)).toEqual([]);
});
