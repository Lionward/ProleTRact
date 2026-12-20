/* eslint-disable no-restricted-globals */
import { ClusterRequest, runClustering } from '../lib/clusterStats';

interface Msg { id: number; task: 'cluster'; payload: ClusterRequest }

self.onmessage = (e: MessageEvent<Msg>) => {
  const { id, task, payload } = e.data;
  try {
    if (task === 'cluster') {
      (self as unknown as Worker).postMessage({ id, result: runClustering(payload) });
    } else {
      (self as unknown as Worker).postMessage({ id, error: `unknown task ${task}` });
    }
  } catch (err) {
    (self as unknown as Worker).postMessage({ id, error: String(err) });
  }
};

export {};
