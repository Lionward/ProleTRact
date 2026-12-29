import { buildSegments, repeatLength, trackParts } from './trackLayout';

test('spans past the end of the sequence are clipped', () => {
  const parts = buildSegments(5, '(1-3)_(4-6)_(7-9)', ['0', '0', '0']);
  expect(parts.map(p => [p.start, p.end])).toEqual([[0, 2], [3, 4]]);
});

test('the anchor base is not part of the repeat', () => {
  expect(trackParts('TCAGCAG', '(2-4)_(5-7)', ['0', '0'], ['CAG'], true).map(p => p.type)).toEqual(['anchor', 'motif', 'motif']);
  expect(repeatLength('TCAGCAG', ['0', '0'], true)).toBe(6);
  expect(repeatLength('CAGCAG', ['0', '0'], false)).toBe(6);
});

test('a single padding base is a deleted repeat, a one-base motif is not', () => {
  expect(repeatLength('A', [], false)).toBe(0);
  expect(repeatLength('A', ['.'], true)).toBe(0);
  expect(repeatLength('A', ['0'], false)).toBe(1);
});
