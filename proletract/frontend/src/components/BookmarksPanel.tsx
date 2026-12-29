import React from 'react';
import Icon from './Icon';
import HeaderMenu from './HeaderMenu';
import { Bookmark } from '../lib/bookmarks';
import { askConfirm, askText } from '../lib/notify';
import './BookmarksPanel.css';

interface Props {
  bookmarks: Bookmark[];
  currentRegion?: string;
  onAdd: (region: string, name: string) => void;
  onRemove: (id: string) => void;
  onSelect: (region: string) => void;
}

/** Bookmarked loci, opened from the header. */
const BookmarksPanel: React.FC<Props> = ({ bookmarks, currentRegion, onAdd, onRemove, onSelect }) => {
  const add = async () => {
    if (!currentRegion) return;
    const name = await askText({ title: 'Bookmark this locus', label: 'Name', value: currentRegion, confirm: 'Add bookmark' });
    if (name) onAdd(currentRegion, name);
  };
  const remove = async (b: Bookmark) => {
    if (await askConfirm({ title: 'Delete this bookmark?', message: b.name, confirm: 'Delete bookmark', danger: true })) onRemove(b.id);
  };
  const marked = bookmarks.some(b => b.region === currentRegion);
  const folders = Array.from(new Set(bookmarks.map(b => b.folder || ''))).sort();

  return (
    <HeaderMenu label="Bookmarks" icon="bookmark" count={bookmarks.length} className="bookmarks-panel">
      {close => (
        <>
          <button type="button" className="ui-button bookmarks-add" onClick={() => { close(); add(); }} disabled={!currentRegion}>
            <Icon name="plus" /> {marked ? 'Bookmark this locus again' : 'Bookmark this locus'}
          </button>
          {bookmarks.length === 0 && <p className="header-menu-note">{currentRegion ? 'No bookmarks yet.' : 'Open a locus to bookmark it.'}</p>}
          {folders.map(folder => (
            <React.Fragment key={folder}>
              {folder && <h4>{folder}</h4>}
              <ul>
                {bookmarks.filter(b => (b.folder || '') === folder).map(b => (
                  <li key={b.id} className={b.region === currentRegion ? 'current' : ''}>
                    <button type="button" className="bookmark-open" onClick={() => { close(); onSelect(b.region); }}>
                      <span>{b.name}</span>
                      {b.name !== b.region && <code>{b.region}</code>}
                    </button>
                    <button type="button" className="bookmark-delete" onClick={() => remove(b)} aria-label={`Delete bookmark ${b.name}`} title="Delete bookmark">
                      <Icon name="trash" />
                    </button>
                  </li>
                ))}
              </ul>
            </React.Fragment>
          ))}
        </>
      )}
    </HeaderMenu>
  );
};

export default BookmarksPanel;
