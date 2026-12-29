import React, { useEffect, useMemo, useRef, useState } from 'react';
import { createPortal } from 'react-dom';
import axios from 'axios';
import Icon from './Icon';
import { API_BASE } from '../lib/api';
import { BatchLocus, BatchSample, COHORT_ROWS, MAX_FILES, runBatch, safeName } from '../lib/batchExport';
import { Bookmark } from '../lib/bookmarks';
import { overlapping } from '../lib/regions';
import { SIZES, save } from '../lib/saveFigure';
import './FigureExport.css';

interface Props {
  /** Single sample */
  vcfPath?: string;
  /** Cohort: its folder and its loci */
  folder?: string;
  cohortRegions?: string[];
  bookmarks: Bookmark[];
  currentRegion?: string;
  onClose: () => void;
}

type Choice = 'current' | 'notable' | 'catalog' | 'bookmarks' | 'list';
interface KnownLocus extends BatchLocus { verdict?: string }

const QUIET = ['normal', 'no_call', 'not_genotyped'];
const items = (text: string) => Array.from(new Set(text.split(/[\s;]+|,(?!\d{3}\b)/).map(s => s.trim()).filter(Boolean)));

/** Figures, tables and reports of many loci and samples in one ZIP file. */
const BatchExport: React.FC<Props> = ({ vcfPath, folder, cohortRegions, bookmarks, currentRegion, onClose }) => {
  const cohort = !!folder;
  const [known, setKnown] = useState<KnownLocus[] | null>(null);
  const [samples, setSamples] = useState<BatchSample[] | null>(null);
  const [hasReads, setHasReads] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [choice, setChoice] = useState<Choice>(cohort ? (currentRegion ? 'current' : 'catalog') : 'notable');
  const [list, setList] = useState('');
  /** Loci of the typed list, with the entries that were not found */
  const [typed, setTyped] = useState<{ loci: BatchLocus[]; missing: string[] }>({ loci: [], missing: [] });
  const [who, setWho] = useState('');
  const [files, setFiles] = useState({ cohort, alleles: !cohort, reads: false, report: false, table: true });
  const [onlyNotable, setOnlyNotable] = useState(false);
  const [format, setFormat] = useState<'svg' | 'png'>('svg');
  const [size, setSize] = useState(SIZES[1]);
  const [progress, setProgress] = useState<[number, number] | null>(null);
  const [result, setResult] = useState<{ files: number; problems: string[] } | null>(null);
  const running = useRef<AbortController | null>(null);

  const close = () => { running.current?.abort(); onClose(); };
  const closeRef = useRef(close);
  closeRef.current = close;
  useEffect(() => {
    const escape = (e: KeyboardEvent) => { if (e.key === 'Escape') closeRef.current(); };
    window.addEventListener('keydown', escape);
    return () => { window.removeEventListener('keydown', escape); running.current?.abort(); };
  }, []);

  // what there is to export
  useEffect(() => {
    const controller = new AbortController();
    const { signal } = controller;
    const load = async () => {
      if (folder) {
        const [catalog, files] = await Promise.all([
          axios.get(`${API_BASE}/api/pathogenic/search`, { params: { gene: '' }, signal }),
          axios.post(`${API_BASE}/api/population/load`, { folder_path: folder }, { signal }),
        ]);
        const loci = new Map<string, KnownLocus>();
        (catalog.data.regions || []).forEach((c: { gene: string; region: string }) => {
          const region = overlapping(cohortRegions || [], c.region);
          if (region && !loci.has(region)) loci.set(region, { region, gene: c.gene });
        });
        setKnown(Array.from(loci.values()));
        setSamples((files.data.sample_info || []).map((s: { sample_name: string; path: string }) => ({ name: s.sample_name, path: s.path })));
        return;
      }
      const [overview, status] = await Promise.all([
        axios.get(`${API_BASE}/api/vcf/pathogenic-overview`, { params: { vcf_path: vcfPath }, signal }),
        axios.get(`${API_BASE}/api/vcf/somatic/status`, { params: { vcf_path: vcfPath }, signal }).catch(() => null),
      ]);
      if (!overview.data.rows.some((r: KnownLocus) => r.verdict && !QUIET.includes(r.verdict))) setChoice('catalog');
      setKnown(overview.data.rows.filter((r: KnownLocus) => r.region).map((r: KnownLocus) => ({ region: r.region, gene: r.gene, verdict: r.verdict })));
      setHasReads(!!status?.data.has_molecules);
      setSamples([{ name: (vcfPath || '').split('/').pop()!.replace(/\.vcf(\.b?gz)?$/, ''), path: vcfPath || '' }]);
    };
    load().catch(e => { if (!axios.isCancel(e)) setError(e.response?.data?.detail || e.message); });
    return () => controller.abort();
  // cohortRegions are complete when the dialog can be opened
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [vcfPath, folder]);

  const geneOf = useMemo(() => new Map((known || []).map(l => [l.region, l.gene])), [known]);

  useEffect(() => {
    if (choice !== 'list' || !known) return;
    const controller = new AbortController();
    const timer = setTimeout(async () => {
      const loci = new Map<string, BatchLocus>();
      const missing: string[] = [];
      for (const item of items(list)) {
        const genes = known.filter(l => l.gene?.toLowerCase() === item.toLowerCase());
        genes.forEach(l => loci.set(l.region, l));
        if (genes.length) continue;
        let region: string | null | undefined;
        if (/:\d/.test(item)) {
          const text = item.replace(/,/g, '');
          const span = /-\d/.test(text) ? text : `${text}-${text.split(':')[1]}`;
          region = cohort ? overlapping(cohortRegions || [], span)
            : await axios.get(`${API_BASE}/api/vcf/search`, { params: { vcf_path: vcfPath, q: text }, signal: controller.signal }).then(r => r.data.regions[0]).catch(() => null);
        }
        if (controller.signal.aborted) return;
        if (region) loci.set(region, { region, gene: geneOf.get(region) }); else missing.push(item);
      }
      setTyped({ loci: Array.from(loci.values()), missing });
    }, 250);
    return () => { clearTimeout(timer); controller.abort(); };
  }, [choice, list, known, cohort, cohortRegions, vcfPath, geneOf]);

  const marked: BatchLocus[] = useMemo(() => Array.from(new Set(bookmarks.map(b => b.region))).map(region => ({ region, gene: geneOf.get(region) })), [bookmarks, geneOf]);
  const loci: Record<Choice, BatchLocus[]> = {
    current: currentRegion ? [{ region: currentRegion, gene: geneOf.get(currentRegion) }] : [],
    notable: (known || []).filter(l => l.verdict && !QUIET.includes(l.verdict)),
    catalog: known || [], bookmarks: marked, list: typed.loci,
  };
  const chosen = loci[choice];
  // what was saved before says nothing about the new choice
  useEffect(() => { setResult(null); setError(e => (known ? null : e)); }, [choice, list, who, files, onlyNotable, format, size, known]);
  const names = items(who);
  const picked = (samples || []).filter(s => !names.length || names.includes(s.name));
  const unknown = names.filter(n => !(samples || []).some(s => s.name === n));

  const most = (files.alleles ? picked.length * chosen.length : 0) + (files.reads ? picked.length * chosen.length : 0)
    + (files.cohort ? chosen.length : 0) + (files.report ? picked.length : 0) + (files.table ? 1 : 0);
  // how many findings there are is only known afterwards; runBatch stops at the limit
  const tooMany = most > MAX_FILES && !(cohort && onlyNotable);
  const needsLoci = files.alleles || files.reads || files.cohort || files.table;
  const ready = !!samples && !!known && most > 0 && !tooMany && picked.length > 0 && (!needsLoci || chosen.length > 0);

  const start = async () => {
    const controller = new AbortController();
    running.current = controller;
    setResult(null);
    setError(null);
    setProgress([0, 1]);
    try {
      const { zip, ...made } = await runBatch({ ...files, samples: picked, loci: chosen, onlyNotable: cohort && onlyNotable, format, size },
        (done, total) => setProgress([done, total]), controller.signal);
      if (made.files) save(zip, `${safeName((folder || vcfPath || '').replace(/\/+$/, '').split('/').pop()!.replace(/\.vcf(\.b?gz)?$/, ''))}_export.zip`);
      setResult(made);
    } catch (e: any) {
      if (!controller.signal.aborted) setError(e.message || 'The export failed.');
    } finally {
      running.current = null;
      setProgress(null);
    }
  };

  const busy = !!progress;
  const option = (id: Choice, label: string, note?: string) => (
    <label key={id} className="batch-line"><input type="radio" name="batch-loci" checked={choice === id} onChange={() => setChoice(id)} disabled={id !== 'list' && !loci[id].length} />
      {label}{id !== 'list' && <span className="muted">{note ?? loci[id].length.toLocaleString('en-US')}</span>}</label>
  );
  const file = (id: keyof typeof files, label: string, note: string, disabled = false) => (
    <label key={id} className="batch-line"><input type="checkbox" checked={files[id] && !disabled} disabled={disabled} onChange={e => setFiles({ ...files, [id]: e.target.checked })} />
      {label}<span className="muted">{note}</span></label>
  );
  const buttons = <T,>(label: string, all: Array<[T, string]>, value: T, set: (v: T) => void) => (
    <div><span>{label}</span><div className="figure-choices" role="group" aria-label={label}>
      {all.map(([v, text]) => <button key={text} type="button" aria-pressed={v === value} onClick={() => set(v)}>{text}</button>)}
    </div></div>
  );

  return createPortal(
    <div className="dialog-scrim figure-scrim" onMouseDown={e => { if (e.target === e.currentTarget && !busy) close(); }}>
      <div className="figure-dialog batch-dialog" role="dialog" aria-modal="true" aria-label="Export many figures and reports">
        <header>
          <h2>Export many figures and reports</h2>
          <button type="button" className="ui-button quiet" onClick={close} aria-label="Close"><Icon name="close" /></button>
        </header>
        <div className="batch-body"><fieldset disabled={busy}>
          {!known && !error && <p className="muted">Looking up the loci…</p>}
          {known && (
            <>
              <section>
                <h3>Loci</h3>
                {currentRegion && option('current', 'The locus on screen', geneOf.get(currentRegion) || currentRegion)}
                {!cohort && option('notable', 'Outside the normal range')}
                {option('catalog', 'All disease loci')}
                {option('bookmarks', 'Bookmarks')}
                {option('list', 'My list')}
                {choice === 'list' && (
                  <>
                    <textarea rows={3} value={list} onChange={e => setList(e.target.value)} autoFocus placeholder="HTT, FMR1, chr4:3074876-3074930" aria-label="Genes or positions" />
                    <p className="muted">{typed.loci.length} {typed.loci.length === 1 ? 'locus' : 'loci'} found{typed.missing.length > 0 && <strong>. Not in this data: {typed.missing.slice(0, 8).join(', ')}{typed.missing.length > 8 ? '…' : ''}</strong>}</p>
                  </>
                )}
              </section>
              {cohort && (
                <section>
                  <h3>Samples</h3>
                  <textarea rows={2} value={who} onChange={e => setWho(e.target.value)} placeholder={`All ${(samples || []).length.toLocaleString('en-US')} samples. Or type names, e.g. ${(samples || []).slice(0, 2).map(s => s.name).join(', ')}`} aria-label="Samples" />
                  {unknown.length > 0 && <p><strong>Not in this cohort: {unknown.slice(0, 8).join(', ')}{unknown.length > 8 ? '…' : ''}</strong></p>}
                  <label className="batch-line"><input type="checkbox" checked={onlyNotable} onChange={e => setOnlyNotable(e.target.checked)} /> Only samples outside the normal range at a locus</label>
                </section>
              )}
              <section>
                <h3>Files</h3>
                {cohort && file('cohort', 'One figure per locus', `all samples together, up to ${COHORT_ROWS} alleles`)}
                {file('alleles', cohort ? 'One figure per sample and locus' : 'Alleles', 'the allele structure')}
                {file('reads', 'Reads', !cohort && !hasReads ? 'needs a TandemTwister run with -rs true' : 'every read, by allele', !cohort && !hasReads)}
                {file('table', 'Table', 'sizes, categories and sequences as CSV')}
                {file('report', cohort ? 'Report of each sample' : 'Report', 'all disease loci, as a web page to print')}
              </section>
            </>
          )}
        </fieldset></div>
        {known && (files.alleles || files.cohort || files.reads) && (
          <div className="figure-options">
            {buttons('Format', [['svg', 'SVG'], ['png', 'PNG, 300 dpi']] as Array<['svg' | 'png', string]>, format, setFormat)}
            {buttons('Size', SIZES.map(s => [s, s.label] as [typeof s, string]), size, setSize)}
          </div>
        )}
        <footer>
          <span role="status">
            {error ? <strong>{error}</strong>
              : progress ? <progress value={progress[0]} max={progress[1]} aria-label="Progress" />
                : result ? (result.files ? <>{result.files.toLocaleString('en-US')} {result.files === 1 ? 'file' : 'files'} saved{result.problems.length ? `. ${result.problems.length.toLocaleString('en-US')} left out, see left_out.txt in the ZIP` : ''}</>
                  : <strong>Nothing to save{result.problems.length ? `: ${result.problems[0]}` : ': no sample fits this choice'}</strong>)
                  : tooMany ? <strong>{most.toLocaleString('en-US')} files are too many for one ZIP (at most {MAX_FILES.toLocaleString('en-US')}). Choose fewer loci or samples.</strong>
                    : ready ? <>{cohort && onlyNotable ? 'Up to ' : ''}{most.toLocaleString('en-US')} {most === 1 ? 'file' : 'files'} in one ZIP</> : ''}
          </span>
          {busy ? <button type="button" className="ui-button" onClick={() => running.current?.abort()}>Cancel</button>
            : <button type="button" className="ui-button primary" onClick={start} disabled={!ready}><Icon name="download" /> Export</button>}
        </footer>
      </div>
    </div>, document.body);
};

export default BatchExport;
