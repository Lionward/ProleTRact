/** Region strings ("chr1:100-200"): parsing, genome order, and the position of a locus in a sorted list. */
export interface ParsedRegion { chr: string; start: number; end: number }

export const parseRegion = (region: string): ParsedRegion | null => {
  const m = /^([^:]+):(\d+)-(\d+)/.exec((region || '').replace(/,/g, ''));
  return m ? { chr: m[1], start: +m[2], end: +m[3] } : null;
};

/** chr1 … chr22, then X, Y, M and other contigs by name. */
const chromKey = (chr: string): [number, string] => {
  const name = chr.replace(/^chr/i, '');
  return [/^\d+$/.test(name) ? +name : Number.MAX_SAFE_INTEGER, name];
};

export const compareRegions = (a: string, b: string): number => {
  const x = parseRegion(a), y = parseRegion(b);
  if (!x || !y) return x ? -1 : y ? 1 : a.localeCompare(b);
  const [xn, xs] = chromKey(x.chr), [yn, ys] = chromKey(y.chr);
  return xn - yn || xs.localeCompare(ys) || x.start - y.start || x.end - y.end;
};

/**
 * Where `region` is in a sorted list: its index, or null when it is not listed,
 * and its neighbours either way, so stepping works from any position.
 */
export const locate = (sorted: string[], region: string): { index: number | null; previous: string | null; next: string | null } => {
  const index = sorted.indexOf(region);
  if (index >= 0) return { index, previous: sorted[index - 1] ?? null, next: sorted[index + 1] ?? null };
  if (!parseRegion(region)) return { index: null, previous: null, next: sorted[0] ?? null };
  let at = sorted.findIndex(r => compareRegions(r, region) > 0);
  if (at < 0) at = sorted.length;
  return { index: null, previous: sorted[at - 1] ?? null, next: sorted[at] ?? null };
};

/** The listed region that overlaps `region`, e.g. a catalog interval in the cohort's own coordinates. */
export const overlapping = (regions: string[], region: string): string | null => {
  const q = parseRegion(region);
  if (!q) return null;
  return regions.find(r => {
    const x = parseRegion(r);
    return !!x && x.chr === q.chr && x.start <= q.end && x.end >= q.start;
  }) ?? null;
};

/** Loci for typed coordinates: 'chr1:100-200', one position, or the beginning of either. */
export const searchCoordinates = (regions: string[], typed: string, limit: number): string[] => {
  const bare = (s: string) => s.toLowerCase().replace(/^chr/, '');
  const q = bare(typed.replace(/[,\s]/g, ''));
  if (!/\d/.test(q)) return [];
  const m = /^(\w+):(\d+)(?:-(\d+))?$/.exec(q);
  const covering = m ? regions.filter(r => {
    const x = parseRegion(r);
    return !!x && bare(x.chr) === m[1] && x.start <= +(m[3] ?? m[2]) && x.end >= +m[2];
  }) : [];
  const begins = m?.[3] ? [] : regions.filter(r => (m ? bare(r).startsWith(q) : bare(r).includes(q)));
  return Array.from(new Set([...covering, ...begins])).slice(0, limit);
};
