import { safeName, uniqueNames } from './batchExport';
import { zipParts } from './zip';

jest.mock('axios', () => ({ __esModule: true, default: {} })); // published as a module that Jest does not read

test('file names are safe and used once', () => {
  expect(safeName('../HTT chr4:3074876-3074930')).toBe('HTT_chr4_3074876-3074930');
  const unique = uniqueNames();
  expect([unique('a/x.svg'), unique('a/X.svg'), unique('b/x.svg'), unique('a/x.svg')]).toEqual(['a/x.svg', 'a/X_2.svg', 'b/x.svg', 'a/x_3.svg']);
});

beforeAll(() => { global.TextEncoder = require('util').TextEncoder; }); // jsdom has none

test('a ZIP has the known checksum, sizes and offsets', () => {
  const parts = zipParts([{ name: 'a.txt', data: new Uint8Array([49, 50, 51, 52, 53, 54, 55, 56, 57]) }, { name: 'é.txt', data: new Uint8Array() }]);
  const view = (p: Uint8Array) => new DataView(p.buffer, p.byteOffset, p.byteLength);
  expect(view(parts[0]).getUint32(14, true)).toBe(0xcbf43926); // CRC-32 of "123456789"
  expect(view(parts[0]).getUint32(22, true)).toBe(9);
  const end = view(parts[parts.length - 1]);
  expect(end.getUint16(10, true)).toBe(2);
  const before = parts.slice(0, 4).reduce((n, p) => n + p.length, 0);
  expect(end.getUint32(16, true)).toBe(before);
  expect(view(parts[5]).getUint32(42, true)).toBe(parts[0].length + parts[1].length);
});
