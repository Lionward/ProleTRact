/** A ZIP file without compression: figures and reports are small, and no library is needed. */

const TABLE = Array.from({ length: 256 }, (_, n) => {
  let c = n;
  for (let k = 0; k < 8; k++) c = c & 1 ? (c >>> 1) ^ 0xedb88320 : c >>> 1;
  return c >>> 0;
});

const crc32 = (data: Uint8Array): number => {
  let crc = 0xffffffff;
  for (let i = 0; i < data.length; i++) crc = TABLE[(crc ^ data[i]) & 0xff] ^ (crc >>> 8);
  return (crc ^ 0xffffffff) >>> 0;
};

/** The parts of a ZIP file, to be joined in this order. */
export const zipParts = (files: Array<{ name: string; data: Uint8Array }>, date = new Date()): Uint8Array[] => {
  const encoder = new TextEncoder();
  const time = (date.getHours() << 11) | (date.getMinutes() << 5) | (date.getSeconds() >> 1);
  const day = ((date.getFullYear() - 1980) << 9) | ((date.getMonth() + 1) << 5) | date.getDate();
  const parts: Uint8Array[] = [];
  const directory: Uint8Array[] = [];
  let offset = 0;
  files.forEach(({ name, data }) => {
    const path = encoder.encode(name);
    // the fields that the header of a file and its entry in the directory have in common
    const common = new DataView(new ArrayBuffer(26));
    [20, 0x0800, 0, time, day].forEach((v, i) => common.setUint16(2 * i, v, true)); // 0x0800: names in UTF-8
    common.setUint32(10, crc32(data), true);
    common.setUint32(14, data.length, true);
    common.setUint32(18, data.length, true);
    common.setUint16(22, path.length, true);
    const shared = new Uint8Array(common.buffer);
    const local = new Uint8Array(30 + path.length);
    local.set([0x50, 0x4b, 3, 4]);
    local.set(shared, 4);
    local.set(path, 30);
    const entry = new Uint8Array(46 + path.length);
    entry.set([0x50, 0x4b, 1, 2, 20, 0]);
    entry.set(shared, 6);
    new DataView(entry.buffer).setUint32(42, offset, true);
    entry.set(path, 46);
    parts.push(local, data);
    directory.push(entry);
    offset += local.length + data.length;
  });
  const size = directory.reduce((n, d) => n + d.length, 0);
  const end = new DataView(new ArrayBuffer(22));
  end.setUint32(0, 0x06054b50, true);
  end.setUint16(8, files.length, true);
  end.setUint16(10, files.length, true);
  end.setUint32(12, size, true);
  end.setUint32(16, offset, true);
  return [...parts, ...directory, new Uint8Array(end.buffer)];
};
