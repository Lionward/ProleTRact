/**
 * Clustering statistics (k-means, silhouette, k selection) as pure functions,
 * so they can run in a Web Worker (see workers/stats.worker.ts) or inline.
 */

export type Point = number[];

export interface KMetric { k: number; actualK: number; silhouette: number; inertia: number }

export interface ClusterRequest {
  /** Feature rows, already scaled if scaling is wanted. */
  data: Point[];
  /** Fixed k; when null the k with the best silhouette (2..8) is chosen. */
  k: number | null;
}

export interface ClusterResult {
  suggestedK: number;
  metrics: KMetric[];
  /** 1-based, relabelled in order of first cluster id; empty when k is invalid. */
  labels: number[];
  k: number;
  actualNumClusters: number;
}

/** Silhouette on at most this many points (a deterministic subsample beyond). */
export const SILHOUETTE_SAMPLE = 1500;

/** Largest / smallest value without spreading the array onto the call stack. */
export const maxOf = (values: Iterable<number>, init = -Infinity): number => {
  let m = init;
  for (const v of Array.from(values)) if (v > m) m = v;
  return m;
};
export const minOf = (values: Iterable<number>, init = Infinity): number => {
  let m = init;
  for (const v of Array.from(values)) if (v < m) m = v;
  return m;
};

export function standardScaler(data: Point[]): Point[] {
  if (data.length === 0) return [];
  const dims = data[0].length;
  const mean = new Array(dims).fill(0);
  const std = new Array(dims).fill(0);
  for (const row of data) for (let i = 0; i < dims; i++) mean[i] += row[i];
  for (let i = 0; i < dims; i++) mean[i] /= data.length;
  for (const row of data) for (let i = 0; i < dims; i++) std[i] += (row[i] - mean[i]) ** 2;
  for (let i = 0; i < dims; i++) std[i] = Math.sqrt(std[i] / data.length) || 1;
  return data.map(row => row.map((v, i) => (v - mean[i]) / std[i]));
}

const dist2 = (a: Point, b: Point): number => {
  let s = 0;
  for (let i = 0; i < a.length; i++) { const d = a[i] - b[i]; s += d * d; }
  return s;
};

const seeded = (seed: number) => () => {
  seed = (seed * 9301 + 49297) % 233280;
  return seed / 233280;
};

/** Lloyd's k-means with seeded initial centroids; returns 0-based labels. */
export function kMeans(data: Point[], k: number, maxIterations = 100, randomSeed = 42): number[] {
  const n = data.length;
  if (n === 0 || k <= 0 || k > n) return [];
  const random = seeded(randomSeed);
  const dims = data[0].length;
  const used = new Set<number>();
  const centroids: Point[] = [];
  for (let i = 0; i < k; i++) {
    let idx: number;
    do { idx = Math.floor(random() * n); } while (used.has(idx));
    used.add(idx);
    centroids.push([...data[idx]]);
  }
  const labels = new Array<number>(n).fill(-1);
  for (let iter = 0; iter < maxIterations; iter++) {
    let changed = false;
    for (let p = 0; p < n; p++) {
      let best = 0;
      let bestD = Infinity;
      for (let c = 0; c < k; c++) {
        const d = dist2(data[p], centroids[c]);
        if (d < bestD) { bestD = d; best = c; }
      }
      if (labels[p] !== best) { labels[p] = best; changed = true; }
    }
    if (!changed) break;
    const sums = Array.from({ length: k }, () => new Array(dims).fill(0));
    const counts = new Array(k).fill(0);
    for (let p = 0; p < n; p++) {
      counts[labels[p]]++;
      for (let j = 0; j < dims; j++) sums[labels[p]][j] += data[p][j];
    }
    for (let c = 0; c < k; c++) if (counts[c] > 0) centroids[c] = sums[c].map(s => s / counts[c]);
  }
  return labels;
}

/** Mean silhouette; -1 when there are fewer than two clusters. */
export function silhouetteScore(data: Point[], labels: number[]): number {
  let idx = data.map((_, i) => i);
  if (idx.length > SILHOUETTE_SAMPLE) {
    const step = idx.length / SILHOUETTE_SAMPLE;
    idx = Array.from({ length: SILHOUETTE_SAMPLE }, (_, i) => Math.floor(i * step));
  }
  const clusters = Array.from(new Set(idx.map(i => labels[i])));
  if (idx.length === 0 || clusters.length < 2) return -1;
  const slot = new Map(clusters.map((c, i) => [c, i]));
  let total = 0;
  const sums = new Array(clusters.length);
  const counts = new Array(clusters.length);
  for (const i of idx) {
    sums.fill(0); counts.fill(0);
    for (const j of idx) {
      if (i === j) continue;
      const s = slot.get(labels[j]) as number;
      sums[s] += Math.sqrt(dist2(data[i], data[j]));
      counts[s]++;
    }
    const own = slot.get(labels[i]) as number;
    const a = counts[own] > 0 ? sums[own] / counts[own] : 0;
    let b = Infinity;
    for (let s = 0; s < clusters.length; s++) if (s !== own && counts[s] > 0) b = Math.min(b, sums[s] / counts[s]);
    if (b === Infinity) b = a;
    total += b > a ? (b - a) / Math.max(a, b) : 0;
  }
  return total / idx.length;
}

function inertia(data: Point[], labels: number[], k: number): number {
  const dims = data[0]?.length || 0;
  const sums = Array.from({ length: k }, () => new Array(dims).fill(0));
  const counts = new Array(k).fill(0);
  data.forEach((p, i) => { counts[labels[i]]++; p.forEach((v, j) => { sums[labels[i]][j] += v; }); });
  const cents = sums.map((s, c) => (counts[c] ? s.map(v => v / counts[c]) : null));
  return data.reduce((acc, p, i) => acc + (cents[labels[i]] ? dist2(p, cents[labels[i]] as Point) : 0), 0);
}

/** k = 2..8 with silhouette and inertia; the suggested k maximises silhouette. */
export function chooseK(data: Point[]): { suggestedK: number; metrics: KMetric[] } {
  const metrics: KMetric[] = [];
  const maxK = Math.min(8, data.length - 1);
  for (let k = 2; k <= maxK; k++) {
    const labels = kMeans(data, k);
    metrics.push({
      k, actualK: new Set(labels).size, silhouette: silhouetteScore(data, labels), inertia: inertia(data, labels, k),
    });
  }
  let suggestedK = 2;
  const valid = metrics.filter(m => !Number.isNaN(m.silhouette) && m.silhouette !== -1);
  if (valid.length) {
    const perfect = valid.filter(m => m.actualK === m.k);
    const pool = perfect.length ? perfect : valid;
    suggestedK = pool.reduce((best, m) => (m.silhouette > best.silhouette ? m : best), pool[0]).k;
  } else if (metrics.length > 1) {
    const diffs = metrics.slice(1).map((m, i) => metrics[i].inertia - m.inertia);
    suggestedK = metrics[diffs.indexOf(maxOf(diffs)) + 1]?.k || 2;
  }
  return { suggestedK, metrics };
}

/** k selection (unless k is fixed) and final 1-based labels. */
export function runClustering({ data, k }: ClusterRequest): ClusterResult {
  if (data.length < 2) return { suggestedK: 2, metrics: [], labels: [], k: 2, actualNumClusters: 0 };
  const { suggestedK, metrics } = chooseK(data);
  const useK = k ?? suggestedK;
  if (useK < 2 || useK > data.length) return { suggestedK, metrics, labels: [], k: useK, actualNumClusters: 0 };
  const raw = kMeans(data, useK);
  const order = Array.from(new Set(raw)).sort((a, b) => a - b);
  const map = new Map(order.map((l, i) => [l, i + 1]));
  return { suggestedK, metrics, labels: raw.map(l => map.get(l) || 1), k: useK, actualNumClusters: order.length };
}
