// Takes the screenshots of docs/getting-started.md, so they can be renewed when the interface changes.
//
//   1. Make the example data in one folder (see "Get example data" in the guide):
//      the files of test_vcfs/tt_v0.4.0 and test_vcfs/tt_v0.6.0/simulated, test_vcfs/tt_v0.8.1, and sim_cohort/
//   2. Start ProleTRact:   proletract --no-browser
//   3. Run:                node docs/take_screenshots.mjs /path/to/data [http://localhost:8502] [name ...]
//
// Needs Node.js 22+ and a Chromium browser; set BROWSER to its program if it is not found.
// The browser runs without a window and with an empty profile of its own.
import { spawn } from 'node:child_process';
import { existsSync, mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { basename, dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const [dataArg, base = 'http://localhost:8502', ...only] = process.argv.slice(2);
if (!dataArg) { console.error('usage: node docs/take_screenshots.mjs DATA_FOLDER [URL] [name ...]'); process.exit(1); }
const data = resolve(dataArg);
const out = join(dirname(fileURLToPath(import.meta.url)), 'images');
const browser = [process.env.BROWSER,
  '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', '/Applications/Chromium.app/Contents/MacOS/Chromium',
  '/Applications/Brave Browser.app/Contents/MacOS/Brave Browser', '/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge',
  '/usr/bin/google-chrome', '/usr/bin/chromium', '/usr/bin/chromium-browser', '/usr/bin/brave-browser',
].find(p => p && existsSync(p));
if (!browser) { console.error('No Chromium browser found. Set BROWSER to its program.'); process.exit(1); }

const WIDTH = 1280;
const HEIGHT = 800;
const sleep = ms => new Promise(r => setTimeout(r, ms));

const profile = mkdtempSync(join(tmpdir(), 'proletract-shots-'));
const proc = spawn(browser, ['--headless=new', '--remote-debugging-port=0', `--user-data-dir=${profile}`, '--no-first-run',
  '--no-default-browser-check', '--disable-extensions', '--disable-sync', '--hide-scrollbars', 'about:blank'], { stdio: ['ignore', 'ignore', 'pipe'] });
const port = await new Promise((done, fail) => {
  let log = '';
  proc.stderr.on('data', d => { log += d; const m = /DevTools listening on ws:\/\/[^:]+:(\d+)/.exec(log); if (m) done(m[1]); });
  setTimeout(() => fail(new Error(`The browser did not start: ${log}`)), 20000).unref();
});
const page = (await (await fetch(`http://127.0.0.1:${port}/json`)).json()).find(t => t.type === 'page');
const ws = new WebSocket(page.webSocketDebuggerUrl);
await new Promise(r => { ws.onopen = r; });
let id = 0;
const waiting = new Map();
ws.onmessage = e => {
  const m = JSON.parse(e.data);
  if (!waiting.has(m.id)) return;
  const { done, fail } = waiting.get(m.id);
  waiting.delete(m.id);
  if (m.error) fail(new Error(m.error.message)); else done(m.result);
};
const send = (method, params = {}) => new Promise((done, fail) => { waiting.set(++id, { done, fail }); ws.send(JSON.stringify({ id, method, params })); });
const run = async code => {
  const r = await send('Runtime.evaluate', { expression: `(async () => { ${code} })()`, awaitPromise: true, returnByValue: true });
  if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
  return r.result.value;
};
/** Wait until an expression is true. */
const until = async (expression, seconds = 30) => {
  for (let i = 0; i < seconds * 10; i++) { if (await run(`return !!(${expression})`)) return; await sleep(100); }
  throw new Error(`Waited too long for: ${expression}`);
};
const settle = async () => {
  await until(`!/loading|Checking coverage|reading loci|Analy[sz]ing/i.test(document.querySelector('.content-wrapper:not([hidden])')?.innerText.slice(0, 4000) + document.querySelector('.sidebar-data')?.innerText) && !document.querySelector('.header-progress')`);
  await sleep(700);
};
const click = async (selector, text = '') => {
  const find = `[...document.querySelectorAll(${JSON.stringify(selector)})].find(e => e.offsetParent !== null && e.innerText.trim().startsWith(${JSON.stringify(text)}))`;
  await until(find);
  await run(`${find}.click()`);
  await sleep(300);
};
const type = text => send('Input.insertText', { text });
const search = async text => { await click('.header-search'); await type(text); await sleep(700); };
const enter = async () => {
  for (const kind of ['keyDown', 'keyUp']) await send('Input.dispatchKeyEvent', { type: kind, key: 'Enter', code: 'Enter', windowsVirtualKeyCode: 13, text: kind === 'keyDown' ? '\r' : undefined });
  await sleep(500);
};
const size = (height = HEIGHT) => send('Emulation.setDeviceMetricsOverride', { width: WIDTH, height, deviceScaleFactor: 2, mobile: false });

/** Open the app with this data loaded. */
const open = async (state = {}, theme = 'light') => {
  await size();
  // set the state from a page without the app, which would save its own state when it closes
  const plain = `${base}/ProleTRact_logo.svg`;
  await send('Page.navigate', { url: plain });
  await until(`location.href === ${JSON.stringify(plain)} && document.readyState === 'complete'`);
  const last = { mode: 'individual', vcfPath: '', cohortFolder: '', publicVcfFolder: '', selectedRegion: '', selectedGenotypes: [], ...state };
  await run(`localStorage.clear(); localStorage.setItem('theme', '${theme}'); localStorage.setItem('proletract_tutorial_seen', 'true');
    ${state.vcfPath || state.cohortFolder ? `localStorage.setItem('proletract_last_state', ${JSON.stringify(JSON.stringify(last))});` : ''}`);
  await send('Page.navigate', { url: base });
  await until(`location.href !== ${JSON.stringify(plain)}`);
  await until(`document.querySelector('.top-navbar')`);
  const loaded = basename(state.vcfPath || state.cohortFolder || '');
  if (loaded) await until(`document.querySelector('.top-navbar').innerText.includes(${JSON.stringify(loaded.slice(0, 12))})`);
  await settle();
};
const sample = (file, population = '') => ({ vcfPath: join(data, file), publicVcfFolder: population && join(data, population) });
const cohort = { mode: 'cohort-read', cohortFolder: join(data, 'sim_cohort/reads'), publicVcfFolder: join(data, 'sim_cohort/reads') };
const locus = async gene => { await search(gene); await enter(); await settle(); };

/** Picture of the window, or of the elements that match (first to last). */
const shoot = async (name, selectors) => {
  let clip;
  if (selectors) {
    await size(2600);
    await sleep(500);
    clip = await run(`const boxes = ${JSON.stringify(selectors)}.map(s => [...document.querySelectorAll(s)].find(e => e.offsetParent !== null)?.getBoundingClientRect());
      if (boxes.some(b => !b)) throw new Error('not on the page: ${name}');
      const x = Math.min(...boxes.map(b => b.left)) - 12, y = Math.min(...boxes.map(b => b.top)) + scrollY - 12;
      return { x, y, width: Math.max(...boxes.map(b => b.right)) - x + 12, height: Math.max(...boxes.map(b => b.bottom)) + scrollY - y + 12, scale: 1 };`);
  }
  const { data: image } = await send('Page.captureScreenshot', { format: 'webp', quality: 88, ...(clip && { clip }) });
  writeFileSync(join(out, `${name}.webp`), Buffer.from(image, 'base64'));
  if (selectors) await size();
  console.log(`docs/images/${name}.webp`);
};

const HG002 = sample('HG002_pathogenic_v0.4.0_meth.vcf.gz');
const SIM = 'sim_cohort/reads/SIM0027.vcf.gz';
const shots = {
  async welcome() { await open(); await until(`document.querySelectorAll('.repeat-row .on').length === 30`); await shoot('welcome'); },
  async overview() { await open(sample(SIM)); await shoot('overview'); },
  async search() { await open(HG002); await search('ataxia'); await shoot('search'); },
  async locus() { await open(sample(SIM)); await locus('ATXN1'); await shoot('locus'); },
  async tracks() { await open(sample(SIM)); await locus('ATXN1'); await shoot('tracks', ['.allele-tracks']); },
  async bases() { await open(HG002); await locus('FMR1'); await click('.at-zoom button', 'Bases'); await shoot('bases', ['.allele-tracks']); },
  async interpretation() { await open(sample(SIM)); await locus('ATXN1'); await shoot('interpretation', ['.pathogenicity-panel']); },
  async qc() { await open(HG002); await click('.tab-button', 'Sample QC'); await settle(); await shoot('qc'); },
  async population() { await open(sample(SIM, 'sim_cohort/reads')); await locus('ATXN1'); await click('.view-tab-button', 'Population'); await settle(); await shoot('population'); },
  async cohort() { await open(cohort); await locus('ATXN1'); await shoot('cohort'); },
  async outliers() { await open(cohort); await click('.tab-button', 'Outlier scan'); await click('.cohort-run', 'Scan cohort'); await until(`[...document.querySelectorAll('.cohort-run')].some(b => b.innerText.startsWith('Re-scan'))`); await settle(); await shoot('outliers'); },
  async trios() { await open(cohort); await click('.tab-button', 'Trios'); await click('.cohort-run', 'Analyse trios'); await until(`[...document.querySelectorAll('.cohort-run')].some(b => b.innerText.startsWith('Reload'))`); await settle(); await shoot('trios'); },
  async somatic() { await open(sample('HG002_sim_v0.6.0.vcf.gz')); await click('.tab-button', 'Somatic'); await settle(); await shoot('somatic'); },
  async reads() { await open(sample('HG002_sim_v0.6.0.vcf.gz')); await locus('HTT'); await click('.view-tab-button', 'Somatic'); await settle(); await shoot('reads'); },
  async readview() { await open(sample('HG002_reads_v0.8.1.vcf.gz')); await locus('HTT'); await click('.view-tab-button', 'Reads'); await settle(); await shoot('readview'); },
  async export() { await open(cohort); await click('.top-navbar button', 'Export'); await until(`document.querySelector('.batch-line')`); await settle(); await shoot('export'); },
  async figure() { await open(sample(SIM)); await locus('ATXN1'); await click('.at-figure'); await sleep(300); await shoot('figure'); },
  async dark() { await open(sample(SIM), 'dark'); await locus('ATXN1'); await shoot('dark'); },
};

let failed = 0;
try {
  await send('Page.enable');
  for (const [name, take] of Object.entries(shots)) {
    if (only.length && !only.includes(name)) continue;
    try { await take(); } catch (e) { failed = 1; console.error(`${name}: ${e.message}`); }
  }
} finally {
  proc.kill();
  await new Promise(r => { proc.exitCode === null ? proc.once('exit', r) : r(); });
  rmSync(profile, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
}
process.exit(failed);
