import React, { useEffect, useMemo, useState } from 'react';
import Icon from './Icon';
import { motifColorMap } from '../lib/motifColors';
import { CATEGORY_COLOR } from '../lib/interpretation';
import './RepeatAnimation.css';

const NORMAL = 17;
const EXPANDED = 44;
const SLOTS = 48;
/** HTT, as in the catalog: last copy number of each range */
const RANGES = [
  { to: 26, label: 'Normal', long: 'in the normal range', color: CATEGORY_COLOR.normal, text: 'var(--good-text)' },
  { to: 35, label: 'Intermediate', long: 'longer than normal', color: CATEGORY_COLOR.intermediate, text: 'var(--warn-text)' },
  { to: SLOTS, label: 'Pathogenic, 36 or more', long: 'can cause Huntington disease', color: CATEGORY_COLOR.pathogenic, text: 'var(--bad-text)' },
];

/** One allele that gains copies: the row of blocks lies on the scale it is read against. */
const RepeatAnimation: React.FC = () => {
  const still = useMemo(() => !!window.matchMedia?.('(prefers-reduced-motion: reduce)').matches, []);
  const [playing, setPlaying] = useState(!still);
  const [copies, setCopies] = useState(still ? EXPANDED : NORMAL);
  const [shrinking, setShrinking] = useState(false);

  useEffect(() => {
    if (!playing) return;
    const wait = shrinking ? 25 : copies === NORMAL ? 2500 : copies >= EXPANDED ? 4500 : 260;
    const timer = window.setTimeout(() => {
      if (shrinking) {
        if (copies - 1 <= NORMAL) setShrinking(false);
        setCopies(Math.max(NORMAL, copies - 1));
      } else if (copies >= EXPANDED) {
        setShrinking(true);
        setCopies(copies - 1);
      } else setCopies(copies + 1);
    }, wait);
    return () => window.clearTimeout(timer);
  }, [playing, copies, shrinking]);

  const color = useMemo(() => motifColorMap(['CAG'])[0], []);
  const range = RANGES.find(r => copies <= r.to)!;

  return (
    <figure className="repeat-animation">
      <figcaption>
        <span><strong>{copies} copies of CAG</strong> in the <i>HTT</i> gene: <b style={{ color: range.text }}>{range.long}</b></span>
        <button type="button" onClick={() => setPlaying(p => !p)}><Icon name={playing ? 'pause' : 'play'} /> {playing ? 'Pause' : 'Play'}</button>
      </figcaption>
      <div role="img" aria-label="Animation: a repeat gains copies of CAG one by one, from 17 in the normal range to 44 in the pathogenic range">
        <div className="repeat-row" style={{ gridTemplateColumns: `repeat(${SLOTS}, minmax(0, 1fr))` }}>
          {Array.from({ length: SLOTS }, (_, i) => (
            <span key={i} className={i < copies ? 'on' : ''} style={i < copies ? { background: color } : undefined}>CAG</span>
          ))}
        </div>
        <div className="repeat-ranges">
          {RANGES.map((r, i) => (
            <span key={r.label} className={r === range ? 'current' : ''} style={{ width: `${(100 * (r.to - (RANGES[i - 1]?.to ?? 0))) / SLOTS}%` }}>
              <i style={{ background: r.color }} />{r.label}
            </span>
          ))}
        </div>
      </div>
    </figure>
  );
};

export default RepeatAnimation;
