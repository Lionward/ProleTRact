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

/** How Ctrl is written on this computer */
export const MOD_KEY = /Mac|iPhone|iPad/.test(navigator.platform) ? '⌘' : 'Ctrl+';

export const useKeyboardShortcuts = (shortcuts: KeyboardShortcut[]) => {
  // Keep the latest shortcuts in a ref so the listener is registered once,
  // not on every render (callers rebuild the array each render).
  const shortcutsRef = useRef(shortcuts);
  shortcutsRef.current = shortcuts;

  useEffect(() => {
    const handleKeyDown = (event: KeyboardEvent) => {
      // An open dialog has its own keys
      if (document.querySelector('[aria-modal="true"]')) return;

      // Ignore if user is typing in an input, textarea, select or contenteditable
      const target = event.target as HTMLElement;
      if (
        target.tagName === 'INPUT' ||
        target.tagName === 'TEXTAREA' ||
        target.tagName === 'SELECT' ||
        target.isContentEditable
      ) {
        // ⌘K works from everywhere
        if (!((event.ctrlKey || event.metaKey) && event.key.toLowerCase() === 'k')) return;
      }

      for (const shortcut of shortcutsRef.current) {
        const ctrlMatch = shortcut.ctrl ? event.ctrlKey || event.metaKey : !event.ctrlKey && !event.metaKey;
        // which characters need Shift depends on the keyboard layout
        const shiftMatch = '?/'.includes(shortcut.key) || !!shortcut.shift === event.shiftKey;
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
  onSearch?: () => void;
  onNextRegion?: () => void;
  onPrevRegion?: () => void;
  onHelp?: () => void;
}): KeyboardShortcut[] => {
  const shortcuts: KeyboardShortcut[] = [];

  if (handlers.onSearch) {
    shortcuts.push(
      { key: 'k', ctrl: true, action: handlers.onSearch, description: 'Search genes, loci and pages' },
      { key: '/', action: handlers.onSearch, description: 'Search genes, loci and pages' },
    );
  }

  if (handlers.onNextRegion) {
    shortcuts.push({
      key: 'ArrowRight',
      action: handlers.onNextRegion,
      description: 'Next locus (Locus tab)',
    });
  }

  if (handlers.onPrevRegion) {
    shortcuts.push({
      key: 'ArrowLeft',
      action: handlers.onPrevRegion,
      description: 'Previous locus (Locus tab)',
    });
  }

  if (handlers.onHelp) {
    shortcuts.push({
      key: '?',
      action: handlers.onHelp,
      description: 'Show these shortcuts',
    });
  }

  return shortcuts;
};
