/**
 * Utility functions for exporting data and visualizations
 */
import { notify } from '../lib/notify';

/**
 * Export data to CSV format
 */
export const exportToCSV = (
  data: Array<Record<string, any>>,
  filename: string = 'export.csv'
): void => {
  if (data.length === 0) {
    notify.info('There is no data to export.');
    return;
  }

  const headers = Object.keys(data[0]);
  const csvContent = [
    headers.join(','),
    ...data.map(row =>
      headers.map(header => {
        const value = row[header];
        // Escape quotes and wrap in quotes if contains comma, newline, or quote
        if (value === null || value === undefined) return '""';
        const stringValue = String(value).replace(/"/g, '""');
        if (stringValue.includes(',') || stringValue.includes('\n') || stringValue.includes('"')) {
          return `"${stringValue}"`;
        }
        return stringValue;
      }).join(',')
    )
  ].join('\n');

  const blob = new Blob([csvContent], { type: 'text/csv;charset=utf-8;' });
  const link = document.createElement('a');
  const url = URL.createObjectURL(blob);
  link.setAttribute('href', url);
  link.setAttribute('download', filename);
  link.style.visibility = 'hidden';
  document.body.appendChild(link);
  link.click();
  document.body.removeChild(link);
  URL.revokeObjectURL(url);
};

/**
 * Export data to JSON format
 */
export const exportToJSON = (
  data: any,
  filename: string = 'export.json'
): void => {
  const jsonContent = JSON.stringify(data, null, 2);
  const blob = new Blob([jsonContent], { type: 'application/json;charset=utf-8;' });
  const link = document.createElement('a');
  const url = URL.createObjectURL(blob);
  link.setAttribute('href', url);
  link.setAttribute('download', filename);
  link.style.visibility = 'hidden';
  document.body.appendChild(link);
  link.click();
  document.body.removeChild(link);
  URL.revokeObjectURL(url);
};

/**
 * Export sequences to FASTA format
 */
export const exportToFASTA = (
  sequences: Array<{ name: string; sequence: string }>,
  filename: string = 'sequences.fasta'
): void => {
  if (sequences.length === 0) {
    notify.info('There are no sequences to export.');
    return;
  }

  const fastaContent = sequences
    .map(seq => `>${seq.name}\n${seq.sequence}`)
    .join('\n');

  const blob = new Blob([fastaContent], { type: 'text/plain;charset=utf-8;' });
  const link = document.createElement('a');
  const url = URL.createObjectURL(blob);
  link.setAttribute('href', url);
  link.setAttribute('download', filename);
  link.style.visibility = 'hidden';
  document.body.appendChild(link);
  link.click();
  document.body.removeChild(link);
  URL.revokeObjectURL(url);
};

/**
 * Type definition for html2canvas function
 */
type Html2Canvas = (element: HTMLElement, options?: any) => Promise<HTMLCanvasElement>;

/** Background of the current theme, so text stays readable in an exported image. */
const pageBackground = (): string =>
  window.getComputedStyle(document.documentElement).getPropertyValue('--bg').trim() || '#ffffff';

/**
 * Export element as PNG image
 */
export const exportElementAsPNG = async (
  element: HTMLElement,
  filename: string = 'export.png',
  options?: { backgroundColor?: string; scale?: number }
): Promise<void> => {
  try {
    // Dynamic import to avoid loading html2canvas if not needed
    // Using type assertion since html2canvas types are available but TypeScript may not resolve them correctly
    const html2canvasModule = await import('html2canvas' as any);
    const html2canvas: Html2Canvas = html2canvasModule.default || html2canvasModule;
    
    const canvas = await html2canvas(element, {
      backgroundColor: options?.backgroundColor || pageBackground(),
      scale: options?.scale || 2,
      logging: false,
      useCORS: true,
      ignoreElements: (el: Element) => el.classList.contains('export-menu-container'),
    });

    canvas.toBlob((blob: Blob | null) => {
      if (!blob) {
        notify.error('The image could not be exported.');
        return;
      }
      const url = URL.createObjectURL(blob);
      const link = document.createElement('a');
      link.setAttribute('href', url);
      link.setAttribute('download', filename);
      link.style.visibility = 'hidden';
      document.body.appendChild(link);
      link.click();
      document.body.removeChild(link);
      URL.revokeObjectURL(url);
    }, 'image/png');
  } catch (error) {
    console.error('Error exporting PNG:', error);
    notify.error('The image could not be exported.');
  }
};

/** CSS text of the rules that apply now: media queries must not depend on where the file is opened. */
const cssOf = (rules: CSSRuleList): string => Array.from(rules).map(rule => {
  if (!(rule instanceof CSSMediaRule)) return rule.cssText;
  return window.matchMedia(rule.conditionText).matches ? cssOf(rule.cssRules) : '';
}).join('\n');

/**
 * Export element as SVG
 */
export const exportElementAsSVG = (
  element: HTMLElement,
  filename: string = 'export.svg'
): void => {
  // Clone the element to avoid modifying the original
  const clonedElement = element.cloneNode(true) as HTMLElement;
  // A cloned canvas is empty: put its picture in place
  const canvases = Array.from(element.querySelectorAll('canvas'));
  clonedElement.querySelectorAll('canvas').forEach((copy, i) => {
    const image = document.createElement('img');
    image.src = canvases[i].toDataURL('image/png');
    image.className = copy.className;
    image.setAttribute('style', `display: block; ${copy.getAttribute('style') || ''}`);
    copy.replaceWith(image);
  });
  clonedElement.querySelectorAll('.export-menu-container').forEach(menu => menu.remove());
  clonedElement.style.background = pageBackground();
  clonedElement.style.lineHeight = '1.5'; // as on body, which is not part of the file
  clonedElement.style.fontFamily = window.getComputedStyle(element).fontFamily;

  // The file stands alone, so it carries the stylesheets of the page
  const style = document.createElement('style');
  style.textContent = Array.from(document.styleSheets).map(sheet => {
    try {
      return cssOf(sheet.cssRules);
    } catch {
      return ''; // stylesheet of another origin
    }
  }).join('\n');

  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  svg.setAttribute('data-theme', document.documentElement.getAttribute('data-theme') || 'light');
  svg.setAttribute('width', element.offsetWidth.toString());
  svg.setAttribute('height', element.offsetHeight.toString());
  
  const foreignObject = document.createElementNS('http://www.w3.org/2000/svg', 'foreignObject');
  foreignObject.setAttribute('width', '100%');
  foreignObject.setAttribute('height', '100%');
  
  foreignObject.appendChild(style);
  foreignObject.appendChild(clonedElement);
  svg.appendChild(foreignObject);
  
  const serializer = new XMLSerializer();
  const svgString = serializer.serializeToString(svg);
  const blob = new Blob([svgString], { type: 'image/svg+xml;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.setAttribute('href', url);
  link.setAttribute('download', filename);
  link.style.visibility = 'hidden';
  document.body.appendChild(link);
  link.click();
  document.body.removeChild(link);
  URL.revokeObjectURL(url);
};

/**
 * Generate filename with timestamp
 */
export const generateFilename = (
  baseName: string,
  extension: string,
  includeTimestamp: boolean = true
): string => {
  if (includeTimestamp) {
    const timestamp = new Date().toISOString().replace(/[:.]/g, '-').slice(0, -5);
    return `${baseName}_${timestamp}.${extension}`;
  }
  return `${baseName}.${extension}`;
};


