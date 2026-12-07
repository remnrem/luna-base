import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { createReadStream, mkdtempSync, readFileSync, readdirSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { createServer } from 'node:http';
import { createRequire } from 'node:module';
import { tmpdir } from 'node:os';
import { basename, dirname, join, resolve } from 'node:path';
import { performance } from 'node:perf_hooks';
import { fileURLToPath } from 'node:url';
import { gzipSync, gunzipSync } from 'node:zlib';
import { makeAnnotations, makeEdf } from './fixtures.mjs';

const require = createRequire(import.meta.url);
const playwright = require(process.env.PLAYWRIGHT_MODULE || 'playwright');
const dist = resolve(process.env.WASM_DIR || 'dist');
const luna = resolve(process.env.LUNA_NATIVE || './luna');
const engines = (process.env.BROWSERS || 'chromium,firefox').split(',');
const work = mkdtempSync(join(tmpdir(), 'luna-browser-'));
const fixture = join(work, 'mixed rates.edf');
const annotations = [join(work, 'external events.annot'), join(work, 'extra events.tsv')];
const malformed = join(work, 'bad.edf');
const benchRuns = Number(process.env.BENCHMARK_RUNS || 0);
const real = process.env.REAL_EDF && resolve(process.env.REAL_EDF);
const realSig = process.env.REAL_SIG || 'EEG';
const popsDir = process.env.POPS_MODEL_DIR && resolve(process.env.POPS_MODEL_DIR);
const popsLib = process.env.POPS_LIB || 's2';
const absTol = 1e-7;
const relTol = 1e-5;
const eventTimeTol = 1e-6;
const spindleAmplitudeRelTol = 2e-5;

const tests = [
  { name: 'metadata', script: 'DESC\nHEADERS', required: ['HEADERS.txt', 'HEADERS_CH.txt'] },
  { name: 'statistics', script: 'STATS sig=C3,C4', required: ['STATS_CH.txt'] },
  { name: 'spectra', script: 'PSD sig=C3,C4 spectrum', required: ['PSD_B_CH.txt'] },
  { name: 'filter', script: 'FILTER sig=C3 bandpass=2,22 order=128\n&\nSTATS sig=C3', required: ['STATS_CH.txt'] },
  { name: 'resample', script: 'RESAMPLE sig=C3 sr=64\nHEADERS\nSTATS sig=C3', required: ['HEADERS_CH.txt', 'STATS_CH.txt'] },
  { name: 'mask/restructure', script: 'MASK ifnot=N2\n&\nRE\n&\nPSD sig=C3',
    annots: true, required: ['MASK_EMASK.txt', 'PSD_B_CH.txt'] },
  { name: 'spindles', script: 'SPINDLES sig=C3 fc=13.5 per-spindle',
    required: ['SPINDLES_CH_F.txt', 'SPINDLES_CH_F_SPINDLE.txt'] },
  { name: 'slow oscillations', script: 'SO sig=C3 mag=1.3 per-so', required: ['SO_CH_N.txt'] },
  { name: 'external and EDF+ annotations', script: 'ANNOTS', annots: true, required: ['ANNOTS_ANNOT_INST_T.txt'] }
];
if (real) tests.push({ name: 'real EDF PSD', file: real, script: 'DESC\nHEADERS\nPSD sig=' + realSig,
  required: ['HEADERS_CH.txt', 'PSD_B_CH.txt'] });
if (popsDir) {
  assert.ok(real, 'POPS_MODEL_DIR requires REAL_EDF');
  tests.push({ name: 'real EDF LightGBM inference', file: real,
    models: readdirSync(popsDir, { withFileTypes: true })
      .filter(entry => entry.isFile() && entry.name.startsWith(popsLib + '.'))
      .map(entry => join(popsDir, entry.name)),
    script: 'RUN-POPS sig=' + realSig + ' lib=' + popsLib + ' path=/models edger=F',
    required: ['RUN-POPS_E.txt'] });
}

const types = { 'index.html': 'text/html', 'app.js': 'text/javascript', 'worker.js': 'text/javascript',
  'classic.html': 'text/html', 'files.js': 'text/javascript', 'inputs.js': 'text/javascript', 'models.js': 'text/javascript', 'sql.js': 'text/javascript',
  'duckdb/duckdb.mjs': 'text/javascript', 'duckdb/duckdb-browser-eh.worker.js': 'text/javascript',
  'duckdb/duckdb-eh.wasm': 'application/wasm',
  'luna.js': 'text/javascript', 'luna.wasm': 'application/wasm', 'style.css': 'text/css', 'version.txt': 'text/plain' };
const server = createServer((req, res) => {
  const path = req.url.split('?')[0];
  const name = path === '/' ? 'index.html' : path.slice(1);
  if (!Object.hasOwn(types, name) || req.method !== 'GET') {
    res.writeHead(404).end();
    return;
  }
  res.setHeader('Content-Type', types[name]);
  res.setHeader('Cache-Control', 'public, max-age=60');
  const stream = createReadStream(join(dist, name));
  stream.on('error', () => res.destroy());
  stream.pipe(res);
});

function scanFiles(directory) {
  return readdirSync(directory, { withFileTypes: true }).flatMap(entry => {
    const path = join(directory, entry.name);
    return entry.isDirectory() ? scanFiles(path) : [[entry.name, readFileSync(path)]];
  });
}

let nativeCount = 0;
function nativeRun({ script, file = fixture, annots = false, models }, profile = false) {
  const output = join(work, 'native-' + ++nativeCount);
  const args = [basename(file), '-t', output];
  if (annots) args.push('annot-file=' + annotations.join(','));
  args.push('-s', (models ? script.replace('path=/models', 'path="' + dirname(models[0]) + '"') : script) + '\n');
  const start = performance.now();
  const result = spawnSync(luna, args, {
    cwd: dirname(file), encoding: 'utf8',
    env: { ...process.env, TZ: 'UTC', ...(profile && { LUNA_PROFILE_EDF: '1' }) },
    maxBuffer: 32 * 1024 * 1024
  });
  const analysisMs = performance.now() - start;
  assert.ifError(result.error);
  assert.equal(result.status, 0, result.stderr);
  return { files: new Map(scanFiles(output)), analysisMs, openMs: openTime(result.stderr) };
}

function openTime(log) {
  const match = log.match(/LUNA_EDF_OPEN_MS=(\d+(?:\.\d+)?(?:e[-+]\d+)?)/i);
  return match ? Number(match[1]) : null;
}

function splitTable(name, bytes) {
  const tsv = name.endsWith('.gz') ? gunzipSync(bytes).toString('utf8') : bytes.toString('utf8');
  return tsv.replace(/\r?\n$/, '').split(/\r?\n/).map(line => line.split('\t'));
}

function requireTable(expected, name) {
  const table = [...expected.keys()].find(file => file === name || file === name + '.gz');
  assert.ok(table,
    'Missing ' + name + ' in ' + [...expected.keys()].join(', '));
  assert.ok(splitTable(table, expected.get(table)).length > 1, name + ': reference has no rows');
}

function compare(expected, actual) {
  const report = { tables: expected.size, rows: 0, eventRows: {}, numericDifferences: 0,
    maxAbsDifference: 0, maxRelDifference: 0, numericExamples: [],
    spindleAmplitudeDifferences: [], discrepancies: [] };
  assert.deepEqual([...actual.keys()].sort(), [...expected.keys()].sort(), 'table filenames');
  for (const [name, bytes] of expected) {
    const [columns, ...rows] = splitTable(name, bytes);
    const [wasmColumns, ...wasmRows] = splitTable(name, actual.get(name));
    assert.deepEqual(wasmColumns, columns, name + ': columns');
    assert.equal(wasmRows.length, rows.length, name + ': row count');
    report.rows += rows.length;
    if (name.startsWith('ANNOTS_ANNOT_INST_T.') || name.startsWith('SPINDLES_CH_F_SPINDLE.') ||
        name.startsWith('SO_CH_N.')) report.eventRows[name] = rows.length;
    for (const [r, row] of rows.entries()) {
      assert.equal(wasmRows[r].length, row.length, name + ': row width at ' + (r + 1));
      for (const [c, a] of row.entries()) {
        const b = wasmRows[r][c];
        if (a === b) continue;
        const column = columns[c];
        const difference = { table: name, row: r + 1, column, native: a, wasm: b };
        const identity = /^(ID|EDF_ID|CH|B|A|ANN|ANNOT|INST|T|E|F|SPINDLE|N|NE|COUNT|POS|NS|NS_ALL|NR|SR|.+_IDX|.+_SP)$/i.test(column);
        const timing = /^(START|STOP|DUR|.*_(START|STOP|SEC))$/i.test(column);
        const x = Number(a);
        const y = Number(b);
        const numeric = a !== '' && b !== '' && Number.isFinite(x) && Number.isFinite(y);
        if (identity || !numeric) {
          report.discrepancies.push(difference);
          continue;
        }
        const abs = Math.abs(x - y);
        const scale = Math.max(Math.abs(x), Math.abs(y));
        report.numericDifferences++;
        if (report.numericExamples.length < 10) report.numericExamples.push(difference);
        report.maxAbsDifference = Math.max(report.maxAbsDifference, abs);
        report.maxRelDifference = Math.max(report.maxRelDifference, scale ? abs / scale : 0);
        const tolerance = timing ? eventTimeTol : absTol + relTol * scale;
        if (abs > tolerance && name.startsWith('SPINDLES_') && column === 'AMP' &&
            abs <= absTol + spindleAmplitudeRelTol * scale) {
          report.spindleAmplitudeDifferences.push(difference);
        } else if (abs > tolerance) {
          report.discrepancies.push(difference);
        }
      }
    }
  }
  return report;
}

async function select(page, { file = fixture, annots = false, models = [], script }) {
  await page.locator('#recording').setInputFiles(file);
  await page.locator('#annotations').setInputFiles(annots ? annotations : []);
  await page.locator('#models').setInputFiles(models);
  await page.locator('#script').fill(script);
}

async function browserRun(page, test, profile = false) {
  await select(page, test);
  const result = await page.evaluate(({ script, profile }) => new Promise((resolve, reject) => {
    const task = new Worker('./worker.js', { type: 'module' });
    const started = performance.now();
    let tick = started;
    let maxTickGapMs = 0;
    let ticks = 0;
    const heartbeat = setInterval(() => {
      const now = performance.now();
      maxTickGapMs = Math.max(maxTickGapMs, now - tick);
      tick = now;
      ticks++;
    }, 16);
    const cleanup = () => { task.terminate(); clearInterval(heartbeat); clearTimeout(timeout); };
    const timeout = setTimeout(() => { cleanup(); reject(new Error('Luna worker timed out')); }, 120_000);
    const log = [];
    task.onerror = event => { cleanup(); reject(new Error(event.message || 'Worker failed to load')); };
    task.onmessage = ({ data }) => {
      if (data.type === 'log') {
        log.push(...data.lines.map(line => line.text));
      } else if (data.type === 'done' || data.type === 'error') {
        cleanup();
        const finished = performance.now();
        resolve({ ...data, wallMs: finished - started, maxTickGapMs: Math.max(maxTickGapMs, finished - tick), ticks,
          files: (data.files || []).map(file => [file.name.split('/').at(-1), Array.from(file.bytes)]),
          log: log.join('\n') });
      }
    };
    task.postMessage({ recording: document.querySelector('#recording').files[0],
      annotations: [...document.querySelector('#annotations').files],
      models: [...document.querySelector('#models').files], script, profile });
  }), { script: test.script, profile });
  result.files = new Map(result.files.map(([name, bytes]) => [name, Buffer.from(bytes)]));
  result.openMs = openTime(result.log);
  return result;
}

async function appRun(page, { file = fixture, signal = 'C3', annots = false } = {}) {
  await select(page, { file, annots, script: 'HEADERS\nPSD sig=' + signal });
  await page.getByRole('button', { name: 'Run', exact: true }).click();
  await page.locator('#status').filter({ hasText: /^Finished/ }).waitFor();
  await page.locator('#tables').selectOption({ label: basename(file).slice(0, -4) + '/PSD_B_CH.txt' });
  await page.locator('#preview th', { hasText: 'PSD' }).first().waitFor();
  const download = page.waitForEvent('download');
  await page.getByRole('button', { name: 'Download result' }).click();
  const saved = await download;
  assert.equal(saved.suggestedFilename(), 'PSD_B_CH.txt');
  assert.ok(readFileSync(await saved.path(), 'utf8').includes('\t' + signal + '\t'));
  if (file === fixture) assert.match(await page.locator('#metadata').textContent(), /EDF\+C.*3 header channels/);
  return page.evaluate(() => performance.getEntriesByName('luna-preview').at(-1)?.duration ?? null);
}

async function appRegressions(page) {
  await select(page, { annots: true, script: 'HEADERS\nPSD sig=C3\nANNOTS' });
  await page.evaluate(() => {
    const edf = document.querySelector('#recording');
    const annots = document.querySelector('#annotations');
    const transfer = new DataTransfer();
    for (const file of [...edf.files, ...annots.files]) transfer.items.add(file);
    edf.value = annots.value = '';
    document.querySelector('#file-drop').dispatchEvent(new DragEvent('drop', {
      dataTransfer: transfer, bubbles: true, cancelable: true
    }));
  });
  assert.match(await page.locator('#file-message').textContent(), /external events\.annot.*extra events\.tsv/);
  await page.getByRole('button', { name: 'Run', exact: true }).click();
  await page.locator('#status').filter({ hasText: /^Finished/ }).waitFor();
  await page.locator('#tables').selectOption({ label: 'mixed rates/ANNOTS_ANNOT_INST_T.txt' });
  await page.locator('#preview td', { hasText: 'SecondFile' }).waitFor();
  if (await page.locator('#sql-section').isVisible()) {
    await page.locator('#load-sql').click();
    await page.waitForFunction(() => !document.querySelector('#sql-form').hidden ||
      !document.querySelector('#load-sql').disabled);
    assert.equal(await page.locator('#sql-form').isVisible(), true, await page.locator('#sql-status').textContent());
    await page.locator('#query').fill('SELECT count(*) AS bands, max(PSD) AS peak FROM "PSD_B_CH" WHERE CH = \'C3\'');
    await page.locator('#run-sql').click();
    await page.locator('#sql-status').filter({ hasText: '1 row' }).waitFor();
    assert.ok(Number(await page.locator('#sql-preview tbody td').first().textContent()) >= 5);
    assert.ok(Number(await page.locator('#sql-preview tbody td').last().textContent()) > 0);
    const download = page.waitForEvent('download');
    await page.locator('#download-query').click();
    const saved = await download;
    assert.equal(saved.suggestedFilename(), 'luna-query.csv');
    assert.match(readFileSync(await saved.path(), 'utf8'), /^bands,peak\r?\n\d+,\d/);
    await page.locator('#query').fill("SELECT * FROM read_csv('unregistered.csv')");
    await page.locator('#run-sql').click();
    await page.locator('#sql-status').filter({ hasText: /disabled|not allowed|permission/i }).waitFor();
  }
  const renderMs = await appRun(page, { annots: true });
  await select(page, { script: Array(80).fill('PSD sig=C3,C4 spectrum epoch').join('\n') });
  await page.getByRole('button', { name: 'Run', exact: true }).click();
  await page.locator('#status').filter({ hasText: 'Analyzing' }).waitFor();
  await page.getByRole('button', { name: 'Cancel' }).click();
  assert.equal(await page.locator('#status').textContent(), 'Cancelled');
  assert.equal(await page.locator('#download').isDisabled(), true);
  await select(page, { file: malformed, script: 'HEADERS' });
  await page.getByRole('button', { name: 'Run', exact: true }).click();
  await page.locator('#status').filter({ hasText: /Failed \(exit 1\)/ }).waitFor();
  await appRun(page);
  return renderMs;
}

async function lightgbmRegression(page) {
  const models = ['mod', 'ftr', 'cls'].map(ext => fileURLToPath(new URL('./models/ct-smoke.' + ext, import.meta.url)));
  await select(page, { models, script: 'REPORT ensure cmd=CTYPES fac=CH,CTYPE vars=PP\n' +
    'CTYPES path=/models lib=ct-smoke sig=C3 ignore-staging=T num-epoch=2' });
  await page.getByRole('button', { name: 'Run', exact: true }).click();
  await page.locator('#status').filter({ hasText: /^Finished/ }).waitFor();
  await page.locator('#tables').selectOption({ label: 'mixed rates/CTYPES_CH_CTYPE.txt' });
  await page.locator('#preview tr').filter({ hasText: 'LOW0.549834' }).waitFor();
  await page.locator('#preview tr').filter({ hasText: 'HIGH0.450166' }).waitFor();
}

function benchmarkTests() {
  const mono = join(work, 'overnight-128hz.edf');
  const multi = join(work, 'overnight-8-channel.edf');
  makeEdf(mono, { seconds: 28800, rates: [128], plus: false });
  makeEdf(multi, { seconds: 28800, rates: [128, 256, 128, 128, 128, 64, 64, 64], plus: false });
  return [
    { name: 'small synthetic EDF+', script: 'PSD sig=C3' },
    ...(real ? [{ name: 'overnight PSG', file: real, script: 'PSD sig=' + realSig }] : []),
    { name: '8 h single EEG 128 Hz', file: mono, script: 'PSD sig=C3' },
    { name: '8 h eight EEG channels', file: multi, script: 'PSD' },
    { name: '8 h spindle detection', file: mono, script: 'SPINDLES sig=C3 fc=13.5' }
  ];
}

function median(values) {
  const sorted = values.toSorted((a, b) => a - b);
  const middle = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
}

async function benchmark(page, cases) {
  const rows = [];
  for (const test of cases) {
    const native = [];
    const browser = [];
    for (let i = 0; i < benchRuns; i++) {
      const reference = nativeRun(test, true);
      const result = await browserRun(page, test, true);
      assert.equal(result.exitCode, 0, [result.log, result.stack || result.message].filter(Boolean).join('\n'));
      assert.ok(Number.isFinite(reference.openMs) && Number.isFinite(result.openMs),
        'Missing EDF open timing for ' + test.name);
      native.push(reference);
      browser.push(result);
    }
    const values = (runs, column) => runs.some(run => run[column] === null) ? null : median(runs.map(run => run[column]));
    const nativeMs = values(native, 'analysisMs');
    const analysisMs = values(browser, 'analysisMs');
    const row = { name: test.name, bytes: statSync(test.file || fixture).size, repetitions: benchRuns,
      nativeMs, analysisMs, ratio: analysisMs / nativeMs, nativeOpenMs: values(native, 'openMs'),
      wasmOpenMs: values(browser, 'openMs'), initMs: values(browser, 'initMs'), mountMs: values(browser, 'mountMs'),
      firstInitMs: browser[0].initMs, firstAnalysisMs: browser[0].analysisMs,
      wallMs: values(browser, 'wallMs'), initialMemory: values(browser, 'initialMemory'),
      peakMemory: Math.max(...browser.map(run => run.finalMemory)),
      growthBytes: Math.max(...browser.map(run => run.finalMemory - run.initialMemory)),
      maxTickGapMs: Math.max(...browser.map(run => run.maxTickGapMs)), ticks: browser.map(run => run.ticks) };
    console.log(JSON.stringify(row));
    rows.push(row);
  }
  return rows;
}

const record = { browsers: {}, portability: [], reports: {}, benchmarks: {}, builds: {} };
const failures = [];
try {
  makeEdf(fixture);
  makeAnnotations(annotations[0]);
  writeFileSync(annotations[1], 'SecondFile\t.\t.\t22.25\t23\t.\n');
  writeFileSync(malformed, 'This is not EDF.');
  if (process.env.LARGE_SEEK) {
    const file = join(work, 'large sparse.edf');
    makeEdf(file, { seconds: 33030, rates: [128, 32768], plus: false, sparse: true });
    tests.push({ name: 'seek above 2 GiB', file, script: 'MASK epoch=1101\nPSD sig=C3 epoch',
      required: ['PSD_B_CH_E.txt'] });
  }
  const wasm = readFileSync(join(dist, 'luna.wasm'));
  record.builds = { wasmBytes: wasm.length, gzipBytes: gzipSync(wasm).length,
    version: readFileSync(join(dist, 'version.txt'), 'utf8').trim() };
  if (process.env.REAL_ONLY) assert.ok(real, 'REAL_ONLY requires REAL_EDF');
  const cases = process.env.BENCHMARK_ONLY ? [] :
    process.env.REAL_ONLY ? tests.filter(test => test.file === real) : tests;
  const native = cases.map(test => {
    const expected = nativeRun(test).files;
    for (const name of test.required) requireTable(expected, name);
    return expected;
  });
  const bench = benchRuns ? benchmarkTests() : [];

  await new Promise((resolve, reject) => server.once('error', reject).listen(0, '127.0.0.1', resolve));
  const url = 'http://127.0.0.1:' + server.address().port + '/';
  for (const name of engines) {
    const browser = await playwright[name].launch();
    try {
      record.browsers[name] = browser.version();
      const page = await browser.newPage({ timezoneId: 'UTC' });
      page.setDefaultTimeout(15_000);
      const unexpected = [];
      page.context().on('request', req => {
        // WebKit reports FileReaderSync reads and downloads of local blobs.
        if (req.method() === 'GET' && req.url().startsWith('blob:' + url)) return;
        if (req.method() !== 'GET' || !req.url().startsWith(url) || !Object.hasOwn(types, req.url().slice(url.length).split('?')[0] || 'index.html')) {
          unexpected.push(req.method() + ' ' + req.url());
        }
      });
      await page.goto(url + 'classic.html');
      record.reports[name] = [];
      for (const [index, test] of cases.entries()) {
        try {
          const result = await browserRun(page, test);
          assert.equal(result.exitCode, 0, [result.log, result.stack || result.message].filter(Boolean).join('\n'));
          const report = { test: test.name, peakLinearBytes: result.finalMemory,
            ...compare(native[index], result.files) };
          record.reports[name].push(report);
          assert.equal(report.discrepancies.length, 0, JSON.stringify(report.discrepancies.slice(0, 10)));
          console.log(name + ' ' + test.name + ': ' + report.tables + ' tables, ' + report.rows + ' rows');
        } catch (error) {
          failures.push(name + ' ' + test.name + ': ' + error.message);
          console.error(failures.at(-1));
        }
      }
      if (real && cases.length) await appRun(page, { file: real, signal: realSig });
      if (cases.length && !process.env.REAL_ONLY) {
        const errors = [
          { script: 'NONEXISTENT-COMMAND', reason: /did not recognize command/i },
          { script: 'HEADERS', file: malformed, reason: /corrupt EDF/i },
          { script: 'CTYPES', reason: /lightgbm/i.test(record.builds.version)
            ? /ct1\.mod can not be opened/i : /requires LightGBM/i },
          { script: 'WRITE-LSF file=out.lsf', reason: /LSF support requires/i },
          { script: 'ORT', reason: /ORT support was not compiled/i }
        ];
        for (const test of errors) {
          const result = await browserRun(page, test);
          assert.equal(result.exitCode, 1, [result.log, result.stack || result.message].filter(Boolean).join('\n'));
          assert.match(result.log, test.reason);
          assert.equal(result.files.size, 0);
        }
        const renderMs = await appRegressions(page);
        if (/lightgbm/i.test(record.builds.version)) await lightgbmRegression(page);
        record.portability.push({ browser: name, version: browser.version(),
          invalidInputs: errors.length, cancellation: true, repeatedRuns: true, download: true,
          dragAndDrop: true, duckdb: record.builds.version.includes('DuckDB-Wasm'),
          lightgbm: /lightgbm/i.test(record.builds.version), renderMs });
      }
      if (name === engines[0] && benchRuns) record.benchmarks[name] = await benchmark(page, bench);
      assert.deepEqual(unexpected, [], 'unexpected browser network requests');
    } finally {
      await browser.close();
    }
  }
  assert.deepEqual(failures, []);
} finally {
  server.close();
  rmSync(work, { recursive: true, force: true });
  const reportPath = process.env.VALIDATION_REPORT;
  if (reportPath) writeFileSync(reportPath, JSON.stringify({ ...record, failures }, null, 2) + '\n');
}
