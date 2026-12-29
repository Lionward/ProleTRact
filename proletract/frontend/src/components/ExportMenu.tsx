import React, { useState, useRef } from 'react';
import Icon from './Icon';
import { notify } from '../lib/notify';
import './ExportMenu.css';
import { exportElementAsPNG, exportElementAsSVG, generateFilename } from '../utils/exportUtils';

interface ExportMenuProps {
  elementRef?: React.RefObject<HTMLElement>;
  elementId?: string;
  filename?: string;
  onExportCSV?: () => void;
  onExportJSON?: () => void;
  onExportFASTA?: () => void;
  showImageExport?: boolean;
  showDataExport?: boolean;
}

const ExportMenu: React.FC<ExportMenuProps> = ({
  elementRef,
  elementId,
  filename = 'export',
  onExportCSV,
  onExportJSON,
  onExportFASTA,
  showImageExport = true,
  showDataExport = true,
}) => {
  const [isOpen, setIsOpen] = useState(false);
  const menuRef = useRef<HTMLDivElement>(null);

  const handleExportPNG = async () => {
    try {
      let element: HTMLElement | null = null;
      
      if (elementRef?.current) {
        element = elementRef.current;
      } else if (elementId) {
        element = document.getElementById(elementId);
      }
      
      if (!element) {
        console.error('Export: Element not found', { elementRef: elementRef?.current, elementId });
        notify.error('The plot is not loaded yet. Try again in a moment.');
        return;
      }
      
      await exportElementAsPNG(element, generateFilename(filename, 'png'));
      setIsOpen(false);
    } catch (error) {
      console.error('Error in handleExportPNG:', error);
      notify.error('The PNG file could not be exported.');
    }
  };

  const handleExportSVG = () => {
    try {
      let element: HTMLElement | null = null;
      
      if (elementRef?.current) {
        element = elementRef.current;
      } else if (elementId) {
        element = document.getElementById(elementId);
      }
      
      if (!element) {
        console.error('Export: Element not found', { elementRef: elementRef?.current, elementId });
        notify.error('The plot is not loaded yet. Try again in a moment.');
        return;
      }
      
      exportElementAsSVG(element, generateFilename(filename, 'svg'));
      setIsOpen(false);
    } catch (error) {
      console.error('Error in handleExportSVG:', error);
      notify.error('The SVG file could not be exported.');
    }
  };

  // Close menu when clicking outside
  React.useEffect(() => {
    const handleClickOutside = (event: MouseEvent) => {
      if (menuRef.current && !menuRef.current.contains(event.target as Node)) {
        setIsOpen(false);
      }
    };

    if (isOpen) {
      document.addEventListener('mousedown', handleClickOutside);
      return () => {
        document.removeEventListener('mousedown', handleClickOutside);
      };
    }
  }, [isOpen]);

  return (
    <div className="export-menu-container" ref={menuRef}>
      <button
        className="export-menu-button"
        onClick={() => setIsOpen(!isOpen)}
        title="Export options"
      >
        <span className="export-icon"><Icon name="download" /></span>
        <span className="export-label">Export</span>
        <span className={`export-arrow ${isOpen ? 'open' : ''}`}><Icon name="chevron-down" /></span>
      </button>
      
      {isOpen && (
        <div className="export-menu-dropdown">
          {showImageExport && (
            <>
              <button
                className="export-menu-item"
                onClick={handleExportPNG}
              >
                <span className="export-item-icon"><Icon name="image" /></span>
                <span>Export as PNG</span>
              </button>
              <button
                className="export-menu-item"
                onClick={handleExportSVG}
              >
                <span className="export-item-icon"><Icon name="image" /></span>
                <span>Export as SVG</span>
              </button>
              {showDataExport && <div className="export-menu-divider" />}
            </>
          )}
          
          {showDataExport && (
            <>
              {onExportCSV && (
                <button
                  className="export-menu-item"
                  onClick={() => {
                    try {
                      onExportCSV();
                      setIsOpen(false);
                    } catch (error) {
                      console.error('Error exporting CSV:', error);
                      notify.error('The CSV file could not be exported.');
                    }
                  }}
                >
                  <span className="export-item-icon"><Icon name="chart" /></span>
                  <span>Export as CSV</span>
                </button>
              )}
              {onExportJSON && (
                <button
                  className="export-menu-item"
                  onClick={() => {
                    try {
                      onExportJSON();
                      setIsOpen(false);
                    } catch (error) {
                      console.error('Error exporting JSON:', error);
                      notify.error('The JSON file could not be exported.');
                    }
                  }}
                >
                  <span className="export-item-icon"><Icon name="file" /></span>
                  <span>Export as JSON</span>
                </button>
              )}
              {onExportFASTA && (
                <button
                  className="export-menu-item"
                  onClick={() => {
                    try {
                      onExportFASTA();
                      setIsOpen(false);
                    } catch (error) {
                      console.error('Error exporting FASTA:', error);
                      notify.error('The FASTA file could not be exported.');
                    }
                  }}
                >
                  <span className="export-item-icon"><Icon name="dna" /></span>
                  <span>Export as FASTA</span>
                </button>
              )}
            </>
          )}
        </div>
      )}
    </div>
  );
};

export default ExportMenu;


