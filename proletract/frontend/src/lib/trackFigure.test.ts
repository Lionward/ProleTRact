import { FigureOptions, trackFigure, withDpi } from './trackFigure';
import { buildSegments, collapseRuns, trackParts } from './trackLayout';

const track = (key: string, units: number, tail = '') => {
  const sequence = 'CAG'.repeat(units) + tail;
  const spans = Array.from({ length: units }, (_, i) => `(${3 * i + 1}-${3 * i + 3})`).join('_');
  const ids = Array(units).fill('0');
  return {
    key, label: key, state: 'present' as const, sequence, length: sequence.length, copies: units, cn: units,
    parts: trackParts(sequence, spans, ids, ['CAG'], false),
    runs: collapseRuns(buildSegments(sequence.length, spans, ids)).flatMap(b => (b.kind === 'run' ? [b] : [])),
  };
};
const options = (extra: Partial<FigureOptions> = {}): FigureOptions => ({
  tracks: [track('A<1>', 200), track('A2', 20, 'TTTT')], motifs: ['CAG'], colors: { 0: '#56B4E9' }, hasAnchor: false, compact: false,
  legend: true, dark: false, transparent: false, widthMm: 85, textPt: 7, ...extra,
});
const parse = (svg: string) => new DOMParser().parseFromString(svg, 'image/svg+xml');
const texts = (svg: string) => Array.from(parse(svg).querySelectorAll('text')).map(t => t.textContent);

test('a figure is valid SVG of the requested width, with escaped labels', () => {
  const { svg } = trackFigure(options({ title: 'HTT & "more"' }));
  const doc = parse(svg);
  expect(doc.querySelector('parsererror')).toBeNull();
  expect(doc.documentElement.getAttribute('width')).toBe('85mm');
  expect(texts(svg)).toEqual(expect.arrayContaining(['HTT & "more"', 'A<1>', '200 copies', '600 bp', '×200', 'CAG', 'Interruption']));
});

test('nothing is drawn outside the figure', () => {
  [85, 174].forEach(widthMm => [null, [30, 90] as [number, number]].forEach(range => {
    const { svg, width, height } = trackFigure(options({ widthMm, range }));
    Array.from(parse(svg).querySelectorAll('rect[x]')).forEach(r => {
      const [x, y, w, h] = ['x', 'y', 'width', 'height'].map(a => Number(r.getAttribute(a)));
      expect(x).toBeGreaterThanOrEqual(0);
      expect(x + w).toBeLessThanOrEqual(width + 0.1);
      expect(y + h).toBeLessThanOrEqual(height);
    });
  }));
});

test('a narrow range shows the single bases', () => {
  const shown = texts(trackFigure(options({ range: [0, 11], legend: false })).svg);
  expect(shown.filter(t => t && /^[ACGT]$/.test(t)).join('')).toBe('CAGCAGCAGCAG'.repeat(2));
});

test('a transparent figure has no background', () => {
  expect(trackFigure(options({ transparent: true })).svg).not.toContain('width="100%"');
});

test('the PNG resolution is written after the header', () => {
  const png = withDpi(new Uint8Array(60), 300);
  expect(png.length).toBe(81);
  expect(String.fromCharCode(...Array.from(png.slice(37, 41)))).toBe('pHYs');
  expect(new DataView(png.buffer).getUint32(41)).toBe(11811);
  // known CRC of a 300 dpi pHYs chunk
  expect(new DataView(png.buffer).getUint32(50).toString(16)).toBe('78a53f76');
});
