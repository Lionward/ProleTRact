import axios from 'axios';
import { API_BASE } from './api';
import { Interpretation, VERDICT_LABEL } from './interpretation';
import { motifColorMap } from './motifColors';
import { pileupFigure } from './pileup';
import { Read, ReadData, readTracks } from './reads';
import { recordTracks, startsWithAnchor } from './recordTracks';
import { SIZES, measure, toPng } from './saveFigure';
import { FigureOptions, FigureTrack, trackFigure } from './trackFigure';
import { TRRecord } from './trRecord';
import { zipParts } from './zip';
import { Track } from '../components/TrackView';

export interface BatchLocus { region: string; gene?: string }
export interface BatchSample { name: string; path: string }
export interface BatchOptions {
  samples: BatchSample[];
  loci: BatchLocus[];
  /** Figure of the alleles of each sample */
  alleles: boolean;
  /** One figure per locus with the alleles of all samples */
  cohort: boolean;
  /** Figure of the reads, where the VCF has a table of the reads */
  reads: boolean;
  report: boolean;
  table: boolean;
  /** Leave out loci where the sample is in the normal range or has no call */
  onlyNotable: boolean;
  format: 'svg' | 'png';
  size: typeof SIZES[number];
}

/** Rows in the figure of a cohort: more would not fit on a page */
export const COHORT_ROWS = 60;
/** Files that a browser can hold together without trouble */
export const MAX_FILES = 5000;
const AT_ONCE = 4;
const QUIET = new Set(['normal', 'no_call', 'not_genotyped']);

export const safeName = (s: string): string => s.replace(/[^\w.-]+/g, '_').replace(/^[._]+/, '') || 'file';

/** Names that are used once: a second "a.svg" becomes "a_2.svg". */
export const uniqueNames = () => {
  const used = new Set<string>();
  return (path: string): string => {
    const dot = path.lastIndexOf('.');
    let name = path;
    for (let i = 2; used.has(name.toLowerCase()); i++) name = `${path.slice(0, dot)}_${i}${path.slice(dot)}`;
    used.add(name.toLowerCase());
    return name;
  };
};

const csvCell = (v: unknown): string => {
  const s = v === null || v === undefined ? '' : String(v);
  return /[",\n\r]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
};
const COLUMNS = ['sample', 'gene', 'region', 'allele', 'genotype', 'filter', 'copies', 'length_bp', 'disease_motif', 'units', 'category', 'verdict', 'reads', 'methylation', 'motifs', 'sequence'];

const tableRows = (sample: string, locus: BatchLocus, record: TRRecord, it: Interpretation | null): string[] =>
  recordTracks(record, it).filter(t => !t.reference).map((t, i) => [
    sample, it?.gene || locus.gene, locus.region, i + 1, record.gt, (record.filter || []).join(';'),
    t.state === 'nocall' ? '' : t.cn, t.state === 'nocall' ? '' : t.length, t.interp?.disease_motif, t.interp?.units, t.interp?.category,
    it ? VERDICT_LABEL[it.verdict] || it.verdict : '', t.state === 'nocall' ? '' : t.reads, t.methylation?.mean_5mC, record.motifs.join('|'),
    (record.sequences ?? 'full') === 'full' ? t.sequence.slice(startsWithAnchor(record) ? 1 : 0) : '', // not the N of callers without bases
  ].map(csvCell).join(','));

/** Alleles of all samples at one locus, longest first, on the motifs of the first sample. */
export const cohortFigureTracks = (records: Array<{ sample: string; record: TRRecord; interpretation: Interpretation | null }>): { tracks: Track[]; motifs: string[]; left: number } => {
  const motifs: string[] = [];
  records.forEach(({ record }) => record.motifs.forEach(m => { if (!motifs.includes(m)) motifs.push(m); }));
  const rows: Track[] = [];
  let reference: Track | null = null;
  records.forEach(({ sample, record, interpretation }) => {
    const own = recordTracks(record, interpretation);
    const id = (i: number) => motifs.indexOf(record.motifs[i]);
    own.map(t => ({
      ...t,
      parts: t.parts.map(p => (p.motifId === undefined ? p : { ...p, motifId: id(p.motifId) })),
      runs: t.runs.map(r => ({ ...r, motifId: id(r.motifId) })),
    })).forEach((t, i) => {
      if (t.reference) { if (!reference && t.state === 'present') reference = t; return; }
      if (t.state === 'nocall') return;
      rows.push({ ...t, key: `${sample}:${t.key}`, label: own.length > 2 ? `${sample} H${i}` : sample });
    });
  });
  rows.sort((a, b) => b.length - a.length);
  return { tracks: [...(reference ? [reference] : []), ...rows.slice(0, COHORT_ROWS)], motifs, left: Math.max(0, rows.length - COHORT_ROWS) };
};

/**
 * Make all files and return them as one ZIP. A file that cannot be
 * made is listed in left_out.txt, the others are still made.
 */
export const runBatch = async (
  o: BatchOptions, onProgress: (done: number, total: number) => void, signal: AbortSignal,
): Promise<{ zip: Blob; files: number; problems: string[] }> => {
  const files: Array<{ name: string; data: Uint8Array }> = [];
  const problems: string[] = [];
  const encoder = new TextEncoder();
  const unique = uniqueNames();
  const add = (name: string, data: Uint8Array | string) => {
    if (files.length >= MAX_FILES) throw new Error(`More than ${MAX_FILES.toLocaleString('en-US')} files are too many for one ZIP. Choose fewer loci or samples.`);
    files.push({ name: unique(name), data: typeof data === 'string' ? encoder.encode(data) : data });
  };
  const many = o.samples.length > 1;
  const stem = (l: BatchLocus) => safeName([l.gene, l.region].filter(Boolean).join('_'));

  const figure = async (name: string, title: string, data: Pick<FigureOptions, 'motifs' | 'hasAnchor' | 'compact'> & { tracks: FigureTrack[] }) => {
    const drawn = trackFigure({
      ...data, colors: motifColorMap(data.motifs), title, legend: true, dark: false, transparent: false,
      widthMm: o.size.widthMm, textPt: o.size.textPt, measure,
    });
    await store(name, drawn);
  };
  const store = async (name: string, drawn: { svg: string; width: number; height: number }) => {
    if (o.format === 'svg') add(`${name}.svg`, drawn.svg);
    else add(`${name}.png`, new Uint8Array(await (await toPng(drawn)).blob.arrayBuffer()));
  };
  const reason = (e: any): string => {
    const detail = e?.response?.data?.detail;
    return typeof detail === 'string' ? detail : e?.message || 'failed';
  };

  const perLocus = o.alleles || o.cohort || o.reads || o.table;
  const jobs: Array<() => Promise<void>> = [];
  const rows: string[][] = [];
  const found = new Map<string, Array<{ sample: string; record: TRRecord; interpretation: Interpretation | null }>>();
  if (perLocus) {
    o.samples.forEach(sample => o.loci.forEach(locus => {
      const at = rows.push([]) - 1; // keeps the order of the table
      jobs.push(async () => {
        const where = `${sample.name}, ${locus.gene ? `${locus.gene} ` : ''}${locus.region}`;
        let record: TRRecord;
        let interpretation: Interpretation | null;
        try {
          const r = await axios.get(`${API_BASE}/api/vcf/region/${encodeURIComponent(locus.region)}`, { params: { vcf_path: sample.path }, signal });
          record = r.data.record;
          interpretation = r.data.interpretation || null;
        } catch (e: any) {
          if (signal.aborted) throw e;
          problems.push(`${where}: ${e?.response?.status === 404 ? 'not in this VCF' : reason(e)}`);
          return;
        }
        if (o.onlyNotable && (!interpretation || QUIET.has(interpretation.verdict))) return;
        if (interpretation?.verdict === 'no_call' || recordTracks(record).every(t => t.reference || t.state === 'nocall')) {
          if (o.table) rows[at] = tableRows(sample.name, locus, record, interpretation);
          if (o.alleles || o.reads) problems.push(`${where}: no call`);
          return;
        }
        if (o.cohort) found.set(locus.region, [...(found.get(locus.region) || []), { sample: sample.name, record, interpretation }]);
        if (o.table) rows[at] = tableRows(sample.name, locus, record, interpretation);
        const title = [interpretation?.gene || locus.gene, locus.region].filter(Boolean).join(' ');
        const folder = many ? `${safeName(sample.name)}/` : '';
        const base = { motifs: record.motifs, hasAnchor: startsWithAnchor(record) };
        if (o.alleles) await figure(`alleles/${folder}${stem(locus)}`, many ? `${sample.name}, ${title}` : title, { ...base, tracks: recordTracks(record, interpretation), compact: false });
        if (o.reads) {
          try {
            const reads: ReadData = (await axios.get(`${API_BASE}/api/vcf/reads`, { params: { vcf_path: sample.path, region: locus.region, per_group: 60 }, signal })).data;
            const total = reads.groups.reduce((n: number, g: { reads: Read[] }) => n + g.reads.length, 0);
            if (!reads.has_sequences) problems.push(`${where}: no file with the reads next to the VCF`);
            else if (reads.pileup?.panels.length) {
              await store(`reads/${folder}${stem(locus)}`, pileupFigure(reads.pileup, {
                title: many ? `${sample.name}, ${title}` : title, colour: motifColorMap([reads.pileup.unit])[0], range: null, legend: true,
                dark: false, transparent: false, widthMm: o.size.widthMm, textPt: o.size.textPt,
              }));
            } else if (!total) problems.push(`${where}: no read reaches into the repeat`);
            else await figure(`reads/${folder}${stem(locus)}`, many ? `${sample.name}, ${title}` : title, { ...base, tracks: readTracks(reads, record, interpretation, base.hasAnchor, 'length').tracks, compact: true });
          } catch (e: any) {
            if (signal.aborted) throw e;
            problems.push(`${where}, reads: ${reason(e)}`);
          }
        }
      });
    }));
  }
  if (o.report) {
    o.samples.forEach(sample => jobs.push(async () => {
      try {
        const r = await axios.get(`${API_BASE}/api/vcf/report`, { params: { vcf_path: sample.path }, signal, responseType: 'text' });
        add(`reports/${safeName(sample.name)}.html`, r.data);
      } catch (e: any) {
        if (signal.aborted) throw e;
        problems.push(`${sample.name}, report: ${reason(e)}`);
      }
    }));
  }

  const extra = o.cohort ? o.loci.length : 0;
  const total = jobs.length + extra;
  let next = 0;
  let done = 0;
  onProgress(0, total);
  await Promise.all(Array.from({ length: AT_ONCE }, async () => {
    while (next < jobs.length) {
      signal.throwIfAborted();
      const job = jobs[next++];
      await job();
      onProgress(++done, total);
    }
  }));
  if (o.cohort) {
    const place = new Map(o.samples.map((s, i) => [s.name, i]));
    for (const locus of o.loci) {
      signal.throwIfAborted();
      const records = (found.get(locus.region) || []).sort((a, b) => (place.get(a.sample) ?? 0) - (place.get(b.sample) ?? 0));
      const { tracks, motifs, left } = cohortFigureTracks(records);
      if (tracks.some(t => !t.reference)) {
        const title = [locus.gene, locus.region].filter(Boolean).join(' ') + (left ? `, the ${COHORT_ROWS} longest of ${COHORT_ROWS + left} alleles` : '');
        await figure(`cohort/${stem(locus)}`, title, { tracks, motifs, hasAnchor: startsWithAnchor(records[0].record), compact: true });
      }
      onProgress(++done, total);
      await new Promise(r => setTimeout(r)); // let the page draw the progress
    }
  }
  if (o.table && rows.some(r => r.length)) files.push({ name: 'alleles.csv', data: encoder.encode(`${COLUMNS.join(',')}\n${rows.flat().join('\n')}\n`) });
  const made = files.length;
  if (problems.length) files.push({ name: 'left_out.txt', data: encoder.encode(`${problems.sort().join('\n')}\n`) });
  files.sort((a, b) => a.name.localeCompare(b.name));
  return { zip: new Blob(zipParts(files) as BlobPart[], { type: 'application/zip' }), files: made, problems };
};
