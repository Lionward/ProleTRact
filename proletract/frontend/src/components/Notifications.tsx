import React, { useEffect, useRef, useState, useSyncExternalStore } from 'react';
import Icon from './Icon';
import { Question, dismiss, getState, subscribe } from '../lib/notify';
import './Notifications.css';

const QuestionDialog: React.FC<{ question: Question }> = ({ question }) => {
  const [value, setValue] = useState(question.input?.value || '');
  const inputRef = useRef<HTMLInputElement>(null);
  const before = useRef(document.activeElement as HTMLElement | null);
  useEffect(() => {
    inputRef.current?.select();
    const previous = before.current;
    return () => previous?.focus?.();
  }, []);
  const ready = !question.input || !!value.trim();
  return (
    <div className="dialog-scrim" onMouseDown={e => { if (e.target === e.currentTarget) question.answer(null); }}>
      <form className="dialog" role="dialog" aria-modal="true" aria-label={question.title}
        onKeyDown={e => { if (e.key === 'Escape') { e.stopPropagation(); question.answer(null); } }}
        onSubmit={e => { e.preventDefault(); if (ready) question.answer(value.trim()); }}>
        <h2>{question.title}</h2>
        {question.message && <p>{question.message}</p>}
        {question.input && (
          <label>
            {question.input.label}
            <input ref={inputRef} autoFocus value={value} onChange={e => setValue(e.target.value)} />
          </label>
        )}
        <div className="dialog-actions">
          <button type="button" className="ui-button" onClick={() => question.answer(null)}>Cancel</button>
          <button type="submit" className={`ui-button primary ${question.danger ? 'danger' : ''}`} disabled={!ready} autoFocus={!question.input}>
            {question.confirm}
          </button>
        </div>
      </form>
    </div>
  );
};

/** Messages in the lower right corner, and the open question if there is one. */
const Notifications: React.FC = () => {
  const { notices, question } = useSyncExternalStore(subscribe, getState);
  return (
    <>
      <div className="notices" aria-live="polite">
        {notices.map(n => (
          <div key={n.id} className={`notice ${n.kind}`} role={n.kind === 'error' ? 'alert' : 'status'}>
            <Icon name={n.kind === 'error' ? 'warning' : n.kind === 'success' ? 'check' : 'info'} />
            <span>{n.text}</span>
            <button type="button" onClick={() => dismiss(n.id)} aria-label="Close message"><Icon name="close" /></button>
          </div>
        ))}
      </div>
      {question && <QuestionDialog key={question.title + (question.input?.value || '')} question={question} />}
    </>
  );
};

export default Notifications;
