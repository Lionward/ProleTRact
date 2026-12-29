import React from 'react';
import Icon from './Icon';
import HeaderMenu from './HeaderMenu';
import { Session, sessionData } from '../lib/sessions';
import { askConfirm } from '../lib/notify';
import './BookmarksPanel.css';

interface Props {
  sessions: Session[];
  /** Ask for a name and save; undefined while no data is loaded */
  onSave?: () => void;
  onOpen: (session: Session) => void;
  onRemove: (id: string) => void;
}

/** Saved sessions, opened from the header. */
const SessionsPanel: React.FC<Props> = ({ sessions, onSave, onOpen, onRemove }) => {
  const remove = async (s: Session) => {
    if (await askConfirm({ title: 'Delete this session?', message: s.name, confirm: 'Delete session', danger: true })) onRemove(s.id);
  };
  return (
    <HeaderMenu label="Sessions" icon="save" count={sessions.length} className="bookmarks-panel">
      {close => (
        <>
          <button type="button" className="ui-button bookmarks-add" onClick={() => { close(); onSave?.(); }} disabled={!onSave}>
            <Icon name="plus" /> Save as a session
          </button>
          {sessions.length === 0 && <p className="header-menu-note">{onSave ? 'A session remembers the open files and the locus.' : 'Load data to save a session.'}</p>}
          <ul>
            {sessions.map(s => (
              <li key={s.id}>
                <button type="button" className="bookmark-open" onClick={() => { close(); onOpen(s); }} title={`Saved ${new Date(s.timestamp).toLocaleString()}`}>
                  <span>{s.name}</span>
                  <code>{[sessionData(s), s.selectedRegion].filter(Boolean).join(' · ')}</code>
                </button>
                <button type="button" className="bookmark-delete" onClick={() => remove(s)} aria-label={`Delete session ${s.name}`} title="Delete session">
                  <Icon name="trash" />
                </button>
              </li>
            ))}
          </ul>
        </>
      )}
    </HeaderMenu>
  );
};

export default SessionsPanel;
