import React, { useState } from 'react';
import Icon, { IconName } from './Icon';
import RepeatAnimation from './RepeatAnimation';
import CallerList from './CallerList';
import TrackView, { Track, buildTrack } from './TrackView';
import { DataMode, RecentData, forgetData, recentData } from '../lib/recentData';
import './Welcome.css';

const CHOICES: Array<{ mode: DataMode; icon: IconName; label: string }> = [
  { mode: 'individual', icon: 'file', label: 'Open a VCF file' },
  { mode: 'cohort-read', icon: 'people', label: 'Open a cohort from reads' },
  { mode: 'cohort-assembly', icon: 'folder', label: 'Open a cohort from assemblies' },
];

const MOTIFS = ['CAG'];
const PATHOGENIC_MIN = 36; // HTT, as in the catalog

/** CAG copies as they are typical for HTT: the last but one is CAA. Units count it, as clinical sizing does. */
const example = (key: string, label: string, units: number, reference = false): Track => {
  const spans = Array.from({ length: units }, (_, i) => i).filter(i => i !== units - 2).map(i => `(${3 * i + 1}-${3 * i + 3})`);
  return buildTrack({ key, label, reference, cn: units }, 'present', `${'CAG'.repeat(units - 2)}CAACAG`, spans.join('_'), spans.map(() => '0'), MOTIFS, false);
};
const EXAMPLE = [example('ref', 'Reference', 19, true), example('h1', 'Allele 1', 17), example('h2', 'Allele 2', 44)];

interface Props {
  mode: DataMode;
  onOpen: (mode: DataMode) => void;
  onOpenRecent: (item: RecentData) => void;
  onTutorial: () => void;
}

/** Shown while no data is loaded: open something, or try the plot on an example. */
const Welcome: React.FC<Props> = ({ mode, onOpen, onOpenRecent, onTutorial }) => {
  const [recent, setRecent] = useState(recentData);
  return (
    <div className="welcome">
      <RepeatAnimation />
      <h1>Explore tandem repeats from TandemTwister and other genotypers</h1>
      <p className="welcome-lead">Open one sample or a whole cohort to see every allele, the motifs it is made of, and how its size compares with the published ranges.</p>
      <div className="welcome-actions">
        {CHOICES.map(c => (
          <button key={c.mode} type="button" className={`ui-button ${c.mode === mode ? 'primary' : ''}`} onClick={() => onOpen(c.mode)}>
            <Icon name={c.icon} /> {c.label}
          </button>
        ))}
        <button type="button" className="ui-button quiet" onClick={onTutorial}><Icon name="play" /> Take the tour</button>
      </div>

      <section aria-label="Supported tools">
        <h2>Works with the VCF files of</h2>
        <CallerList />
      </section>

      {recent.length > 0 && (
        <section aria-label="Opened last">
          <h2>Opened last</h2>
          <ul className="welcome-recent">
            {recent.map(r => (
              <li key={`${r.mode}:${r.path}`}>
                <button type="button" className="welcome-recent-open" onClick={() => onOpenRecent(r)}>
                  <Icon name={CHOICES.find(c => c.mode === r.mode)?.icon || 'file'} />
                  <strong>{r.path.replace(/\/+$/, '').split('/').pop()}</strong>
                  <span>{r.path}</span>
                </button>
                <button type="button" className="welcome-recent-remove" onClick={() => { forgetData(r); setRecent(recentData()); }}
                  aria-label={`Remove ${r.path} from this list`} title="Remove from this list"><Icon name="close" /></button>
              </li>
            ))}
          </ul>
        </section>
      )}

      <section>
        <h2>What you will see</h2>
        <p>An illustration with the repeat in the <i>HTT</i> gene. From {PATHOGENIC_MIN} CAG units it can cause Huntington disease. Zoom in to read the single bases.</p>
        <TrackView title="Example: HTT" tracks={EXAMPLE} motifs={MOTIFS} hasAnchor={false} resetKey="example"
          guide={{ bp: PATHOGENIC_MIN * 3, label: `Pathogenic from ${PATHOGENIC_MIN} units` }}
          message={() => ''}
          renderSide={t => (
            <>
              <span className="at-name">{t.label}</span>
              <span className="at-sub">{t.cn} units{t.reference ? '' : Number(t.cn) >= PATHOGENIC_MIN ? ' · pathogenic range' : ' · normal'}</span>
            </>
          )}
          renderMeta={t => <span className="at-name">{t.length} bp</span>} />
      </section>
    </div>
  );
};

export default Welcome;
