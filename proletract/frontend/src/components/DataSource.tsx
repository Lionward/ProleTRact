import React, { useEffect, useRef, useState } from 'react';
import { createPortal } from 'react-dom';
import Icon from './Icon';
import FileBrowser, { FileBrowserMode } from './FileBrowser';

interface Props {
  title: string;
  /** Path of what is loaded now ('' = nothing) */
  loaded: string;
  detail?: React.ReactNode;
  kind: FileBrowserMode;
  placeholder: string;
  hint: string;
  loadLabel: string;
  busy: boolean;
  /** Folded to one button until it is needed */
  optional?: string;
  /** Changes when another part of the app asks to choose a file */
  browseRequest?: number;
  onLoad: (path: string) => Promise<boolean>;
  onClear?: () => void;
}

/** One data input of the sidebar: the loaded file or folder, or the form to load one. */
const DataSource: React.FC<Props> = ({ title, loaded, detail, kind, placeholder, hint, loadLabel, busy, optional, browseRequest = 0, onLoad, onClear }) => {
  // The typed path becomes the active one only after it was loaded
  const [draft, setDraft] = useState(loaded);
  const [editing, setEditing] = useState(false);
  const [browsing, setBrowsing] = useState(false);
  useEffect(() => { setDraft(loaded); setEditing(false); }, [loaded]);
  const seen = useRef(0);
  useEffect(() => {
    if (browseRequest > seen.current) { setEditing(true); setBrowsing(true); }
    seen.current = browseRequest;
  }, [browseRequest]);

  const load = async (path: string) => {
    const p = path.trim();
    if (p && await onLoad(p)) setEditing(false);
  };
  const name = loaded.replace(/\/+$/, '').split('/').pop();

  return (
    <section className="data-source">
      {!(optional && !loaded && !editing) && <h2>{title}</h2>}
      {loaded && !editing ? (
        <>
          <div className="data-loaded" title={loaded}>
            <Icon name={kind === 'file' ? 'file' : 'folder'} />
            <div>
              <strong>{name}</strong>
              {detail && <span>{detail}</span>}
            </div>
          </div>
          <div className="data-actions">
            <button type="button" className="ui-button quiet" onClick={() => setEditing(true)}>Change</button>
            {onClear && <button type="button" className="ui-button quiet" onClick={onClear}>Remove</button>}
          </div>
        </>
      ) : optional && !editing ? (
        <button type="button" className="ui-button quiet data-optional" onClick={() => setEditing(true)}><Icon name="plus" /> {optional}</button>
      ) : (
        <form onSubmit={e => { e.preventDefault(); load(draft); }}>
          <div className="data-path">
            <input type="text" value={draft} onChange={e => setDraft(e.target.value)} placeholder={placeholder} aria-label={title} spellCheck={false} autoComplete="off" />
            <button type="button" className="ui-button" onClick={() => setBrowsing(true)}>Browse</button>
          </div>
          <p className="data-hint">{hint}</p>
          <div className="data-actions">
            <button type="submit" className="ui-button primary" disabled={busy || !draft.trim()}>{busy ? 'Loading…' : loadLabel}</button>
            {(loaded || optional) && <button type="button" className="ui-button quiet" onClick={() => { setDraft(loaded); setEditing(false); }}>Cancel</button>}
          </div>
        </form>
      )}
      {createPortal(<FileBrowser isOpen={browsing} onClose={() => setBrowsing(false)} mode={kind} title={loadLabel}
        initialPath={kind === 'file' ? (draft || loaded).replace(/\/[^/]+$/, '') : draft || loaded}
        onSelect={path => { setBrowsing(false); setDraft(path); load(path); }} />, document.body)}
    </section>
  );
};

export default DataSource;
