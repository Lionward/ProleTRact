import React from 'react';
import { CALLERS } from '../lib/callers';
import './CallerList.css';

/** The genotypers that ProleTRact reads, with their logos where the licence allows it. */
const CallerList: React.FC<{ details?: boolean }> = ({ details }) => (
  <div className={`caller-list${details ? ' detailed' : ''}`}>
    {(['long', 'short'] as const).map(reads => (
      <div key={reads} className="caller-group">
        <h3>{reads === 'long' ? 'Long reads' : 'Short reads'}</h3>
        <ul>
          {CALLERS.filter(c => c.reads === reads).map(c => (
            <li key={c.name}>
              <a href={c.url} target="_blank" rel="noopener noreferrer" title={[`${c.name}: ${c.gives.toLowerCase()}`, c.credit].filter(Boolean).join('. ')}>
                {c.logo && <span className="caller-logo"><img src={c.logo} alt="" /></span>}
                <span className="caller-text">
                  <strong>{c.name}</strong>
                  {details && <span>{c.gives}</span>}
                </span>
              </a>
            </li>
          ))}
        </ul>
      </div>
    ))}
    {details && <p className="caller-credit">{CALLERS.map(c => c.credit && `${c.name}: ${c.credit}.`).filter(Boolean).join(' ')}</p>}
  </div>
);

export default CallerList;
