import React from 'react';

/** Line icons on a 24 px grid, drawn in the text colour at the text size. */
const PATHS = {
  dna: ['M7 3c0 6 10 6 10 12v6', 'M17 3c0 6-10 6-10 12v6', 'M8 5h8', 'M9.5 8h5', 'M9.5 16h5', 'M8 19h8'],
  overview: ['M4 6h10', 'M4 12h16', 'M4 18h7', 'M18 4.5v3', 'M15 16.5v3'],
  locus: ['M3 8h4v8H3z', 'M10 8h4v8h-4z', 'M17 8h4v8h-4z'],
  shield: ['M12 3l7 3v5c0 5-3 8-7 10-4-2-7-5-7-10V6z', 'M9 12l2 2 4-4'],
  compare: ['M4 8h15', 'M15 4l4 4-4 4', 'M20 16H5', 'M9 12l-4 4 4 4'],
  mosaic: ['M12 3l9 9-9 9-9-9z', 'M12 8l4 4-4 4-4-4z'],
  book: ['M4 5a2 2 0 0 1 2-2h14v15H6a2 2 0 0 0-2 2z', 'M4 20a2 2 0 0 0 2 1h14v-3'],
  list: ['M9 6h11', 'M9 12h11', 'M9 18h11', 'M4 6h.01', 'M4 12h.01', 'M4 18h.01'],
  sun: ['M12 8a4 4 0 1 0 0 8 4 4 0 0 0 0-8z', 'M12 2v2', 'M12 20v2', 'M2 12h2', 'M20 12h2', 'M4.9 4.9l1.4 1.4', 'M17.7 17.7l1.4 1.4', 'M4.9 19.1l1.4-1.4', 'M17.7 6.3l1.4-1.4'],
  moon: ['M20 14.5A8.5 8.5 0 0 1 9.5 4a8.5 8.5 0 1 0 10.5 10.5z'],
  person: ['M12 4a4 4 0 1 0 0 8 4 4 0 0 0 0-8z', 'M4.5 21a7.5 7.5 0 0 1 15 0'],
  people: ['M9 5a3.5 3.5 0 1 0 0 7 3.5 3.5 0 0 0 0-7z', 'M2.5 20a6.5 6.5 0 0 1 13 0', 'M16 5.3a3.5 3.5 0 0 1 0 6.4', 'M18 14.3a6.5 6.5 0 0 1 3.5 5.7'],
  save: ['M5 3h11l4 4v13a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V4a1 1 0 0 1 1-1z', 'M8 3v5h7V3', 'M7 21v-7h10v7'],
  bookmark: ['M6 3h12v18l-6-4.5L6 21z'],
  search: ['M11 4a7 7 0 1 0 0 14 7 7 0 0 0 0-14z', 'M20 20l-4-4'],
  file: ['M6 3h8l5 5v13H6z', 'M14 3v5h5'],
  folder: ['M3 6a1 1 0 0 1 1-1h5l2 3h9a1 1 0 0 1 1 1v9a1 1 0 0 1-1 1H4a1 1 0 0 1-1-1z'],
  image: ['M4 4h16v16H4z', 'M4 16l5-5 4 4 3-3 4 4', 'M15 8.5h.01'],
  chart: ['M4 20h16', 'M7 20v-7', 'M12 20V5', 'M17 20v-10'],
  globe: ['M12 3a9 9 0 1 0 0 18 9 9 0 0 0 0-18z', 'M3 12h18', 'M12 3c5 5 5 13 0 18', 'M12 3c-5 5-5 13 0 18'],
  map: ['M9 4L3 6.5v13L9 17l6 3 6-2.5v-13L15 7z', 'M9 4v13', 'M15 7v13'],
  link: ['M10 14a4 4 0 0 0 6 .4l3-3a4 4 0 0 0-5.7-5.7L12 7', 'M14 10a4 4 0 0 0-6-.4l-3 3a4 4 0 0 0 5.7 5.7L12 17'],
  note: ['M4 20l1-4L16 5l3 3L8 19z', 'M13.5 7.5l3 3'],
  trash: ['M4 7h16', 'M9 7V4h6v3', 'M6 7l1 14h10l1-14', 'M10 11v6', 'M14 11v6'],
  download: ['M12 4v11', 'M7 11l5 5 5-5', 'M4 20h16'],
  help: ['M12 3a9 9 0 1 0 0 18 9 9 0 0 0 0-18z', 'M9.5 9.5a2.5 2.5 0 1 1 3.6 2.2c-.8.4-1.1.9-1.1 1.8', 'M12 17h.01'],
  info: ['M12 3a9 9 0 1 0 0 18 9 9 0 0 0 0-18z', 'M12 11v6', 'M12 7.5h.01'],
  warning: ['M12 4l9.5 16h-19z', 'M12 10v4', 'M12 17h.01'],
  check: ['M5 12.5l4.5 4.5L19 7.5'],
  close: ['M6 6l12 12', 'M18 6L6 18'],
  play: ['M8 5l11 7-11 7z'],
  pause: ['M9 5v14', 'M15 5v14'],
  bulb: ['M9 18h6', 'M10 21h4', 'M9 15c-2-1.4-3-3-3-5a6 6 0 0 1 12 0c0 2-1 3.6-3 5z'],
  copy: ['M9 9h11v11H9z', 'M5 15H4V4h11v1'],
  'chevron-left': ['M15 5l-7 7 7 7'],
  'chevron-right': ['M9 5l7 7-7 7'],
  'chevron-down': ['M5 9l7 7 7-7'],
  plus: ['M12 5v14', 'M5 12h14'],
  keyboard: ['M3 6h18v12H3z', 'M7 10h.01', 'M12 10h.01', 'M17 10h.01', 'M8 14h8'],
  minus: ['M5 12h14'],
} as const;

export type IconName = keyof typeof PATHS;

const Icon: React.FC<{ name: IconName; size?: number | string; className?: string }> = ({ name, size = '1.1em', className }) => (
  <svg className={`icon ${className || ''}`} width={size} height={size} viewBox="0 0 24 24" fill="none" stroke="currentColor"
    strokeWidth={1.75} strokeLinecap="round" strokeLinejoin="round" aria-hidden="true" focusable="false">
    {PATHS[name].map(d => <path key={d} d={d} />)}
  </svg>
);

export default Icon;
