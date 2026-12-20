import { useEffect, useState } from 'react';
import { ClusterRequest, ClusterResult, runClustering } from './clusterStats';

/**
 * Runs heavy statistics off the main thread. One shared worker; requests are
 * matched to replies by id. Falls back to inline computation when workers
 * are unavailable (tests, old browsers) or the input is small.
 */

/** Below this many points the inline computation is faster than a round trip. */
export const WORKER_MIN_POINTS = 200;

let worker: Worker | null = null;
let workerBroken = false;
let nextId = 1;
const pending = new Map<number, { resolve: (r: any) => void; reject: (e: Error) => void }>();

function getWorker(): Worker | null {
  if (workerBroken || typeof Worker === 'undefined') return null;
  if (!worker) {
    try {
      worker = new Worker(new URL('../workers/stats.worker.ts', import.meta.url));
      worker.onmessage = (e: MessageEvent<{ id: number; result?: any; error?: string }>) => {
        const p = pending.get(e.data.id);
        if (!p) return;
        pending.delete(e.data.id);
        if (e.data.error) p.reject(new Error(e.data.error)); else p.resolve(e.data.result);
      };
      worker.onerror = () => {
        workerBroken = true;
        pending.forEach(p => p.reject(new Error('stats worker failed')));
        pending.clear();
        worker = null;
      };
    } catch {
      workerBroken = true;
      return null;
    }
  }
  return worker;
}

export function clusterAsync(req: ClusterRequest): Promise<ClusterResult> {
  const w = req.data.length >= WORKER_MIN_POINTS ? getWorker() : null;
  if (!w) return Promise.resolve(runClustering(req));
  const id = nextId++;
  return new Promise<ClusterResult>((resolve, reject) => {
    pending.set(id, { resolve, reject });
    w.postMessage({ id, task: 'cluster', payload: req });
  }).catch(() => runClustering(req));
}

/** React hook: clustering result for `req` (null while computing). */
export function useClustering(req: ClusterRequest | null): ClusterResult | null {
  const [result, setResult] = useState<ClusterResult | null>(null);
  useEffect(() => {
    if (!req) { setResult(null); return; }
    let live = true;
    setResult(null);
    clusterAsync(req).then(r => { if (live) setResult(r); });
    return () => { live = false; };
  }, [req]);
  return result;
}
