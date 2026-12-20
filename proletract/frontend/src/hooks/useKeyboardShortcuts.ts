import { useEffect, useRef } from 'react';

export interface KeyboardShortcut {
  key: string;
  ctrl?: boolean;
  shift?: boolean;
  alt?: boolean;
  meta?: boolean;
  // return false to let the browser handle the key (e.g. Ctrl+F when there is nothing to focus)
  action: () => void | boolean;
  description: string;
}

export const useKeyboardShortcuts = (shortcuts: KeyboardShortcut[]) => {
  // Keep the latest shortcuts in a ref so the listener is registered once,
  // not on every render (callers rebuild the array each render).
  const shortcutsRef = useRef(shortcuts);
  shortcutsRef.current = shortcuts;

  useEffect(() => {
    const handleKeyDown = (event: KeyboardEvent) => {
      // Ignore if user is typing in an input, textarea, select or contenteditable
      const target = event.target as HTMLElement;
      if (
        target.tagName === 'INPUT' ||
        target.tagName === 'TEXTAREA' ||
        target.tagName === 'SELECT' ||
        target.isContentEditable
      ) {
        return;
      }

      for (const shortcut of shortcutsRef.current) {
        const ctrlMatch = shortcut.ctrl ? event.ctrlKey || event.metaKey : !event.ctrlKey && !event.metaKey;
        const shiftMatch = shortcut.shift ? event.shiftKey : !event.shiftKey;
        const altMatch = shortcut.alt ? event.altKey : !event.altKey;
        const keyMatch = event.key.toLowerCase() === shortcut.key.toLowerCase();

        if (ctrlMatch && shiftMatch && altMatch && keyMatch) {
          if (shortcut.action() !== false) {
            event.preventDefault();
          }
          break;
        }
      }
    };
    window.addEventListener('keydown', handleKeyDown);
    return () => window.removeEventListener('keydown', handleKeyDown);
  }, []);
};

// Common keyboard shortcuts for the app
export const createAppShortcuts = (handlers: {
  onSearch?: () => void | boolean;
  onExport?: () => void;
  onNextRegion?: () => void;
  onPrevRegion?: () => void;
  onHelp?: () => void;
}): KeyboardShortcut[] => {
  const shortcuts: KeyboardShortcut[] = [];

  if (handlers.onSearch) {
    shortcuts.push({
      key: 'f',
      ctrl: true,
      action: handlers.onSearch,
      description: 'Search regions',
    });
  }

  if (handlers.onExport) {
    shortcuts.push({
      key: 'e',
      ctrl: true,
      action: handlers.onExport,
      description: 'Export data',
    });
  }

  if (handlers.onNextRegion) {
    shortcuts.push({
      key: 'ArrowRight',
      action: handlers.onNextRegion,
      description: 'Next region',
    });
  }

  if (handlers.onPrevRegion) {
    shortcuts.push({
      key: 'ArrowLeft',
      action: handlers.onPrevRegion,
      description: 'Previous region',
    });
  }

  if (handlers.onHelp) {
    shortcuts.push({
      key: '?',
      shift: true,
      action: handlers.onHelp,
      description: 'Show help',
    });
  }

  return shortcuts;
};




