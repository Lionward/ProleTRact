import { canonicalMotif, motifColor, motifColorMap } from './motifColors';

test('CAG keeps its colour whatever else is at the locus', () => {
  expect(motifColorMap(['ATG', 'CTG'])[1]).toBe(motifColor('CAG'));
  expect(motifColorMap(['CAA', 'CCG', 'CAG'])[2]).toBe(motifColor('CAG'));
});

test('motifs of one locus get different colours, rotations and strands the same', () => {
  const map = motifColorMap(['ATG', 'CTG', 'AAAAG', 'AAGGG', 'CAG']);
  expect(map[1]).toBe(map[4]);
  expect(new Set([map[0], map[1], map[2], map[3]]).size).toBe(4);
});

test('18 motifs stay distinct', () => {
  const bases = 'ACGT'.split('');
  const motifs = bases.flatMap(a => bases.flatMap(b => bases.map(c => `A${a}${b}${c}T`)));
  // one per repeat: rotations and the other strand share a colour on purpose
  const some = Array.from(new Set(motifs.map(canonicalMotif))).slice(0, 18);
  expect(some).toHaveLength(18);
  expect(new Set(Object.values(motifColorMap(some))).size).toBe(18);
});
