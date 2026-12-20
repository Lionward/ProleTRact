import { kMeans, maxOf, minOf, runClustering, silhouetteScore, standardScaler } from './clusterStats';
import { buildSegments, collapseRuns, segmentAt } from './trackLayout';

test('two well separated groups give k = 2 and a high silhouette', () => {
  const data = [...Array.from({ length: 30 }, (_, i) => [i * 0.1]), ...Array.from({ length: 30 }, (_, i) => [100 + i * 0.1])];
  const r = runClustering({ data, k: null });
  expect(r.suggestedK).toBe(2);
  expect(new Set(r.labels.slice(0, 30)).size).toBe(1);
  expect(r.labels[0]).not.toBe(r.labels[59]);
  expect(silhouetteScore(data, kMeans(data, 2))).toBeGreaterThan(0.9);
});

test('maxOf/minOf handle arrays too large to spread', () => {
  const big = Array.from({ length: 300000 }, (_, i) => i);
  expect(maxOf(big)).toBe(299999);
  expect(minOf(big)).toBe(0);
  expect(maxOf([], 1)).toBe(1);
});

test('standardScaler centres each column', () => {
  const s = standardScaler([[1, 10], [3, 30]]);
  expect(s.map(r => r[0])).toEqual([-1, 1]);
});

test('runs of one motif collapse into a block, interruptions stay', () => {
  // CAG x4, interruption CAA, CAG x2
  const seq = 'CAGCAGCAGCAGCAACAGCAG';
  const segs = buildSegments(seq.length, '(1-3)_(4-6)_(7-9)_(10-12)_(16-18)_(19-21)', ['0', '0', '0', '0', '0', '0']);
  const blocks = collapseRuns(segs);
  expect(blocks[0]).toMatchObject({ kind: 'run', copies: 4, start: 0, end: 11 });
  expect(blocks[1]).toMatchObject({ kind: 'segment', seg: { type: 'interruption', start: 12, end: 14 } });
  expect(blocks.filter(b => b.kind === 'segment')).toHaveLength(3);
  expect(segs[segmentAt(segs, 13)].type).toBe('interruption');
});
