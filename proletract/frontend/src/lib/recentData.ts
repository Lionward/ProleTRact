/** Files and folders opened last, kept in this browser. */
export type DataMode = 'individual' | 'cohort-read' | 'cohort-assembly';
export interface RecentData { path: string; mode: DataMode }

const KEY = 'proletract_recent_data';

export const recentData = (): RecentData[] => {
  try {
    const stored = JSON.parse(localStorage.getItem(KEY) || '[]');
    return Array.isArray(stored) ? stored.filter(r => r && typeof r.path === 'string' && r.path && typeof r.mode === 'string') : [];
  } catch {
    return [];
  }
};

const save = (list: RecentData[]) => {
  try { localStorage.setItem(KEY, JSON.stringify(list)); } catch { /* storage full or blocked */ }
};

export const rememberData = (path: string, mode: DataMode) =>
  save([{ path, mode }, ...recentData().filter(r => r.path !== path || r.mode !== mode)].slice(0, 6));

export const forgetData = (item: RecentData) =>
  save(recentData().filter(r => r.path !== item.path || r.mode !== item.mode));
