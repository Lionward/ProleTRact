import React from 'react';
import Icon from './Icon';
import HeaderMenu from './HeaderMenu';
import { useTheme } from '../contexts/ThemeContext';
import { MOD_KEY } from '../hooks/useKeyboardShortcuts';
import './AppHeader.css';

export type Page = 'main' | 'instructions' | 'features';

interface Props {
  page: Page;
  onPage: (page: Page) => void;
  /** Name of the loaded file or folder */
  dataset?: string;
  loading: boolean;
  onSearch: () => void;
  onTutorial: () => void;
  onShortcuts: () => void;
  /** Bookmarks and sessions */
  menus: React.ReactNode;
}

const AppHeader: React.FC<Props> = ({ page, onPage, dataset, loading, onSearch, onTutorial, onShortcuts, menus }) => {
  const { theme, toggleTheme } = useTheme();
  return (
    <header className="top-navbar">
      <div className="navbar-brand">
        <span className="navbar-icon"><Icon name="dna" /></span>
        <h1>ProleTRact</h1>
        <span className={`navbar-subtitle ${dataset ? '' : 'navbar-tagline'}`} title={dataset}>{dataset || 'TandemTwister visualization tool'}</span>
      </div>
      {page === 'main' ? (
        <button type="button" className="header-search" onClick={onSearch} aria-label="Search genes, loci and pages">
          <Icon name="search" /><span>Search gene or region</span><kbd>{MOD_KEY}K</kbd>
        </button>
      ) : (
        <button type="button" className="nav-link-btn header-back" onClick={() => onPage('main')}><Icon name="chevron-left" /> Back to the analysis</button>
      )}
      <div className="navbar-actions">
        {menus}
        <HeaderMenu label="Help" icon="help">
          {close => {
            const go = (f: () => void) => () => { close(); f(); };
            return (
              <div className="header-menu-list">
                <button type="button" onClick={go(() => onPage('instructions'))}><Icon name="book" /> Instructions</button>
                <button type="button" onClick={go(() => onPage('features'))}><Icon name="list" /> Features</button>
                <button type="button" onClick={go(onTutorial)}><Icon name="play" /> Tutorial</button>
                <button type="button" onClick={go(onShortcuts)}><Icon name="keyboard" /> Keyboard shortcuts <kbd>?</kbd></button>
              </div>
            );
          }}
        </HeaderMenu>
        <button type="button" className="theme-toggle-btn" onClick={toggleTheme} aria-label="Toggle theme"
          title={theme === 'dark' ? 'Switch to light mode' : 'Switch to dark mode'}>
          <Icon name={theme === 'dark' ? 'sun' : 'moon'} />
        </button>
      </div>
      {loading && <div className="header-progress" role="progressbar" aria-label="Loading" />}
    </header>
  );
};

export default AppHeader;
