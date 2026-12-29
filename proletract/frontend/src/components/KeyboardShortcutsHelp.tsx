import React, { useEffect } from 'react';
import Icon from './Icon';
import './KeyboardShortcutsHelp.css';
import { KeyboardShortcut, MOD_KEY } from '../hooks/useKeyboardShortcuts';

interface KeyboardShortcutsHelpProps {
  shortcuts: KeyboardShortcut[];
  isOpen: boolean;
  onClose: () => void;
}

const KeyboardShortcutsHelp: React.FC<KeyboardShortcutsHelpProps> = ({
  shortcuts,
  isOpen,
  onClose,
}) => {
  useEffect(() => {
    if (isOpen) {
      const handleEscape = (e: KeyboardEvent) => {
        if (e.key === 'Escape') {
          onClose();
        }
      };
      window.addEventListener('keydown', handleEscape);
      return () => window.removeEventListener('keydown', handleEscape);
    }
  }, [isOpen, onClose]);

  if (!isOpen) return null;

  const formatKey = (s: KeyboardShortcut): string => {
    const key = ({ ArrowRight: '→', ArrowLeft: '←' } as Record<string, string>)[s.key] || s.key.toUpperCase();
    return `${s.ctrl ? MOD_KEY : ''}${s.shift ? 'Shift+' : ''}${s.alt ? 'Alt+' : ''}${key}`;
  };

  return (
    <div className="keyboard-shortcuts-overlay" onClick={onClose}>
      <div className="keyboard-shortcuts-modal" role="dialog" aria-modal="true" aria-label="Keyboard shortcuts" onClick={(e) => e.stopPropagation()}>
        <div className="keyboard-shortcuts-header">
          <h2>Keyboard shortcuts</h2>
          <button className="keyboard-shortcuts-close" onClick={onClose}>
            <Icon name="close" />
          </button>
        </div>
        <div className="keyboard-shortcuts-content">
          {shortcuts.length === 0 ? (
            <p className="keyboard-shortcuts-empty">No shortcuts available</p>
          ) : (
            <div className="keyboard-shortcuts-list">
              {shortcuts.map((shortcut, index) => (
                <div key={index} className="keyboard-shortcut-item">
                  <div className="keyboard-shortcut-keys">
                    {formatKey(shortcut)}
                  </div>
                  <div className="keyboard-shortcut-description">
                    {shortcut.description}
                  </div>
                </div>
              ))}
            </div>
          )}
        </div>
      </div>
    </div>
  );
};

export default KeyboardShortcutsHelp;
