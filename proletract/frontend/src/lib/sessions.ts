import { useCallback, useState } from 'react';
import { notify } from './notify';

export interface SessionState { vcfPath?: string; selectedRegion?: string; publicVcfFolder?: string; cohortFolder?: string; mode?: string }
export interface Session extends SessionState { id: string; name: string; timestamp: number }

const STORAGE_KEY = 'proletract_sessions';

const read = (): Session[] => {
  try {
    const stored = JSON.parse(localStorage.getItem(STORAGE_KEY) || '[]');
    return Array.isArray(stored) ? stored.filter(s => s && s.id && s.name) : [];
  } catch {
    return [];
  }
};

/** Name of the file or folder a session opens. */
export const sessionData = (s: SessionState): string =>
  ((s.mode?.startsWith('cohort') ? s.publicVcfFolder || s.cohortFolder : s.vcfPath) || '').split('/').filter(Boolean).pop() || '';

/** Saved sessions (loaded files and locus), kept in this browser; newest first. */
export const useSessions = () => {
  const [sessions, setSessions] = useState<Session[]>(read);
  const store = useCallback((next: Session[]) => {
    try {
      localStorage.setItem(STORAGE_KEY, JSON.stringify(next));
      setSessions(next);
      return true;
    } catch {
      notify.error('The session could not be saved: the browser storage is full or blocked.');
      return false;
    }
  }, []);
  /** A session of the same name is replaced. */
  const save = (name: string, state: SessionState) => store([
    { ...state, name, id: `session_${Date.now()}_${Math.random().toString(36).slice(2, 11)}`, timestamp: Date.now() },
    ...sessions.filter(s => s.name !== name),
  ]);
  const remove = (id: string) => store(sessions.filter(s => s.id !== id));
  return { sessions, save, remove };
};
