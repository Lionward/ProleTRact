import React, { useEffect, useRef, useState } from 'react';
import Icon from './Icon';
import { MOD_KEY } from '../hooks/useKeyboardShortcuts';
import './Tutorial.css';

interface TutorialStep {
  id: string;
  title: string;
  content: string;
  target?: string; // CSS selector for element to highlight
  position?: 'bottom' | 'right';
}

const TUTORIAL_STEPS: TutorialStep[] = [
  {
    id: 'welcome',
    title: 'Welcome to ProleTRact',
    content: 'ProleTRact shows the tandem repeats of a VCF from TandemTwister, TRGT, LongTR or another genotyper: one sample, or a whole cohort. This tour takes a minute.',
  },
  {
    id: 'load',
    title: 'Load your data',
    content: 'Choose what you have at the top of the sidebar, then the VCF file or cohort folder below it. VCF files must be bgzipped and tabix-indexed.',
    target: '.sidebar-mode-selector',
    position: 'right',
  },
  {
    id: 'search',
    title: 'Search for anything',
    content: `Press ${MOD_KEY}K to find a gene or disease of the pathogenic catalog, a region by its coordinates, a bookmark, or any page.`,
    target: '.header-search',
    position: 'bottom',
  },
  {
    id: 'tabs',
    title: 'Start with the overview',
    content: 'For a sample, the Overview lists every known pathogenic locus, worst first. Locus shows the alleles of one repeat, and Sample QC tells whether the run can be trusted.',
    target: '.content-tabs',
    position: 'bottom',
  },
  {
    id: 'locus',
    title: 'Look at one locus',
    content: 'The reference and the alleles share one scale, coloured by motif. Zoom in until you see single bases. The bar above moves between loci and filters them.',
    target: '.locus-nav',
    position: 'bottom',
  },
  {
    id: 'bookmarks',
    title: 'Keep what matters',
    content: 'Bookmarks remember loci. Sessions remember the loaded files and the locus. The Help menu has the instructions, and this tour again.',
    target: '.bookmarks-panel',
    position: 'bottom',
  },
];

const Tutorial: React.FC<{ onClose: () => void }> = ({ onClose }) => {
  const [currentStep, setCurrentStep] = useState(0);
  const finish = () => {
    localStorage.setItem('proletract_tutorial_seen', 'true');
    onClose();
  };
  const finishRef = useRef(finish);
  finishRef.current = finish;
  useEffect(() => {
    const escape = (e: KeyboardEvent) => { if (e.key === 'Escape') finishRef.current(); };
    window.addEventListener('keydown', escape);
    return () => window.removeEventListener('keydown', escape);
  }, []);

  const handleNext = () => {
    if (currentStep < TUTORIAL_STEPS.length - 1) {
      setCurrentStep(currentStep + 1);
    } else {
      finish();
    }
  };

  const handlePrevious = () => {
    if (currentStep > 0) {
      setCurrentStep(currentStep - 1);
    }
  };

  const step = TUTORIAL_STEPS[currentStep];
  // an element that is not on this page has no size: the step is then shown in the middle
  const found = step.target ? document.querySelector(step.target)?.getBoundingClientRect() : null;
  const box = found && found.width > 0 ? found : null;
  const left = (x: number) => Math.max(16, Math.min(x, window.innerWidth - 420));

  return (
    <>
      <div className="tutorial-overlay" onClick={finish}>
        {box && <div className="tutorial-highlight" style={{ position: 'fixed', top: box.top - 4, left: box.left - 4, width: box.width + 8, height: box.height + 8 }} />}
        <div className="tutorial-modal" role="dialog" aria-modal="true" aria-label={step.title}
          onClick={(e) => e.stopPropagation()}
          style={box ? { position: 'fixed', top: step.position === 'right' ? box.top : box.bottom + 16, left: left(step.position === 'right' ? box.right + 20 : box.left) } : { position: 'fixed', top: '30vh', left: '50%', transform: 'translateX(-50%)' }}
        >
          <div className="tutorial-header">
            <div className="tutorial-progress">
              Step {currentStep + 1} of {TUTORIAL_STEPS.length}
            </div>
            <button className="tutorial-close" onClick={finish}>
              <Icon name="close" />
            </button>
          </div>
          <div className="tutorial-content">
            <h3>{step.title}</h3>
            <p>{step.content}</p>
          </div>
          <div className="tutorial-actions">
            <button
              className="tutorial-button tutorial-button-secondary"
              onClick={handlePrevious}
              disabled={currentStep === 0}
            >
              Previous
            </button>
            <button
              className="tutorial-button tutorial-button-skip"
              onClick={finish}
            >
              Skip
            </button>
            <button
              className="tutorial-button tutorial-button-primary"
              onClick={handleNext}
            >
              {currentStep === TUTORIAL_STEPS.length - 1 ? 'Finish' : 'Next'}
            </button>
          </div>
        </div>
      </div>
    </>
  );
};

export default Tutorial;
