import { LIGHT, PileupData, PileupRead, barShapes, packRows, panelReads, panelTitle, pileupFigure, pileupRange } from './pileup';

const read = (start: number, bases: string, more: Partial<PileupRead> = {}): PileupRead => ({
  read: 'r', strand: '+', mate: 1, copies: 2, start, bases, extra: [], low: [], kind: 'spans', ...more,
});
const data: PileupData = {
  unit: 'CAG', copies: [2, 2], crossing: [{ copies: 2, reads: 1 }],
  panels: [{ key: '1,2', copies: 2, total: 1, kinds: { spans: 1, left: 0, inside: 0, right: 0 },
    allele: { start: -3, bases: 'TTTCAGCAGAAA', changed: [] }, reads: [read(-3, 'TTTCAtCAGAAA')] }],
};
const scale = { xOf: (c: number) => (c + 3) * 10, ppb: 10, from: -3, to: 8 };

test('reads that do not touch share a row', () => {
  expect(packRows([read(0, 'A'.repeat(10)), read(5, 'A'.repeat(10)), read(30, 'A'.repeat(10))]).map(r => r.length)).toEqual([2, 1]);
});

test('copies, the sequence beside them and another base are drawn apart', () => {
  const colours = { ...LIGHT, motif: '#00ff00' };
  const rects = barShapes(data.panels[0].reads[0], 2, 3, scale, 0, 10, colours, 0);
  expect(rects.filter(s => s.fill === '#00ff00')).toHaveLength(2);
  expect(rects.filter(s => s.fill === LIGHT.flank)).toHaveLength(2);
  expect(rects.filter(s => s.fill === LIGHT.ink)).toEqual([expect.objectContaining({ x: 50, opacity: 1 })]);
  const poor = barShapes(read(-3, 'TTTCAtCAGAAA', { low: [2] }), 2, 3, scale, 0, 10, colours, 0);
  expect(poor.find(s => s.fill === LIGHT.ink)).toMatchObject({ opacity: 0.35 });
});

test('a missing copy is a thin line, not bases', () => {
  const shapes = barShapes(read(0, 'CAG==='), 2, 3, scale, 0, 10, { ...LIGHT, motif: '#00ff00' }, 9);
  expect(shapes).toContainEqual(expect.objectContaining({ kind: 'rect', h: 1, w: 30 }));
  expect(shapes.filter(s => s.kind === 'text')).toHaveLength(3);
});

test('titles, range and figure', () => {
  expect(panelTitle(data.panels[0])).toBe('Both alleles: 2 copies');
  expect(panelReads(data.panels[0])).toBe('1 read · 1 crosses the repeat');
  expect(panelReads({ ...data.panels[0], total: 0 })).toBe('No read fits only this allele');
  expect(pileupRange(data)).toEqual([-3, 8]);
  const { svg } = pileupFigure(data, { title: 'A <b> & c', legend: true, dark: false, transparent: false, widthMm: 174, textPt: 8, range: null, colour: '#00ff00' });
  expect(svg).toContain('A &lt;b&gt; &amp; c');
  expect(svg).not.toContain('NaN');
});
