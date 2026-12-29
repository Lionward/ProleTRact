import { useCallback, useState } from 'react';
import { notify } from './notify';

export interface Bookmark { id: string; region: string; name: string; folder?: string; timestamp: number; notes?: string }

const STORAGE_KEY = 'proletract_bookmarks';

const read = (): Bookmark[] => {
  try {
    const stored = JSON.parse(localStorage.getItem(STORAGE_KEY) || '[]');
    return Array.isArray(stored) ? stored : [];
  } catch {
    return [];
  }
};

/** Bookmarked loci, kept in this browser. */
export const useBookmarks = () => {
  const [bookmarks, setBookmarks] = useState<Bookmark[]>(read);
  const save = useCallback((next: Bookmark[]) => {
    try {
      localStorage.setItem(STORAGE_KEY, JSON.stringify(next));
      setBookmarks(next);
    } catch {
      notify.error('The bookmark could not be saved: the browser storage is full or blocked.');
    }
  }, []);
  const add = (region: string, name: string) =>
    save([...bookmarks, { id: `bookmark_${Date.now()}_${Math.random().toString(36).slice(2, 11)}`, region, name, timestamp: Date.now() }]);
  const remove = (id: string) => save(bookmarks.filter(b => b.id !== id));
  return { bookmarks, add, remove };
};
