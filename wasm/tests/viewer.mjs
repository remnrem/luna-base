import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { appendFileSync, createReadStream, mkdirSync, mkdtempSync, readFileSync, readdirSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { createServer } from 'node:http';
import { createRequire } from 'node:module';
import { basename, join, resolve } from 'node:path';
import { tmpdir } from 'node:os';
import { makeEdf, makeAnnotations } from './fixtures.mjs';

const require = createRequire(import.meta.url);
const playwright = require(process.env.PLAYWRIGHT_MODULE || 'playwright');
const dist = resolve(process.env.WASM_DIR || 'dist');
const native = resolve(process.env.LUNA_NATIVE || 'luna');
const work = mkdtempSync(join(tmpdir(), 'luna-viewer-'));
const edf = join(work, 'mixed rates.edf');
const annot = join(work, 'sleep stages.annot');
const malformed = join(work, 'bad.edf');
const gapped = join(work, 'gapped.edf');
const engines = (process.env.BROWSERS || 'chromium,firefox').split(',');
const screenshotDir = process.env.SCREENSHOT_DIR && resolve(process.env.SCREENSHOT_DIR);
const report = {};
const files = new Set(['index.html', 'viewer.js', 'viewer.css', 'plot.js', 'session-client.js',
  'session-worker.js', 'moonbeam.js', 'files.js', 'inputs.js', 'models.js', 'luna.js', 'luna.wasm', 'version.txt',
  'examples/learn-nsrr02.edf', 'examples/learn-nsrr02-profusion.xml', 'sql.js', 'duckdb/duckdb.mjs',
  'duckdb/duckdb-browser-eh.worker.js', 'duckdb/duckdb-eh.wasm']);
const mime = { html: 'text/html', js: 'text/javascript', mjs: 'text/javascript',
  css: 'text/css', wasm: 'application/wasm', txt: 'text/plain' };
const bundled = process.env.VIEWER_BUNDLED_POPS === '1';
if (bundled) {
  for (const name of readdirSync(join(dist, 'models')).filter(name => /^(s2a\.|hdstats-pc-core\.)/.test(name)))
    files.add('models/' + name);
}

const server = createServer((request, response) => {
  const path = request.url.split('?')[0];
  const name = path === '/' ? 'index.html' : path.slice(1);
  if (request.method !== 'GET' || !files.has(name)) return response.writeHead(404).end();
  response.setHeader('Content-Type', mime[name.split('.').at(-1)] || 'application/octet-stream');
  const input = createReadStream(join(dist, name));
  input.on('error', () => response.destroy());
  input.pipe(response);
});

function runNative(script) {
  const result = spawnSync(native, [basename(edf), '-t', 'native', 'annot-file=' + annot, '-s', script],
    { cwd: work, encoding: 'utf8', maxBuffer: 8e6 });
  assert.ifError(result.error);
  assert.equal(result.status, 0, result.stderr);
}

function tsv(path) {
  return readFileSync(path, 'utf8').trimEnd().split('\n').map(line => line.split('\t'));
}

async function attach(page, file, annotations = [], drop = false) {
  await page.locator('#edf-file').setInputFiles(file);
  await page.locator('#annotations').setInputFiles(annotations);
  if (drop) {
    await page.evaluate(() => {
      const edf = document.querySelector('#edf-file'), ann = document.querySelector('#annotations');
      const dataTransfer = new DataTransfer();
      for (const file of [...edf.files, ...ann.files]) dataTransfer.items.add(file);
      edf.value = ann.value = '';
      document.querySelector('#open-form').dispatchEvent(new DragEvent('drop', { dataTransfer, bubbles: true }));
    });
  } else await page.getByRole('button', { name: 'Open recording' }).click();
}

async function ready(page) {
  await page.waitForFunction(() => {
    const label = document.querySelector('#recording-info').textContent;
    const signal = document.querySelector('#trace-status').textContent;
    return label.includes(' · Start ') && !signal;
  });
}

async function command(page, script) {
  await page.locator('#script').fill(script);
  await page.locator('#run').click();
  await page.locator('#command-status').filter({ hasText: /^Finished/ }).waitFor();
}

async function stage(page, timeout = 90000) {
  await page.getByRole('button', { name: 'RUN-POPS', exact: true }).click();
  const status = page.locator('#command-status');
  await page.waitForFunction(() => !document.querySelector('#command-status').textContent.startsWith('Running'), null, { timeout });
  assert.match(await status.textContent(), /^Finished/, (await page.locator('#log').textContent()).slice(-6000));
}

async function probe(page, gap = false) {
  return page.evaluate(async ({ gap }) => {
    const { RecordingSession } = await import('./session-client.js');
    const probe = new RecordingSession(() => {});
    const recordings = { recording: document.querySelector('#edf-file').files[0],
      annotations: [...document.querySelector('#annotations').files] };
    try {
      const opened = await probe.request('open', recordings);
      const start = gap ? 25 : 1.013;
      const stop = gap ? 65 : 4.927;
      const signal = await probe.request('signal', { start, stop, pixels: 1200, channels: ['C3', 'C4'] });
      if (gap) return { info: opened.value, values: [...signal.value[0].data] };
      const rawLimit = await probe.request('signal', { start: 0, stop: 120, pixels: 100, channels: ['C3'] });
      const envelope = await probe.request('signal', { start: 0, stop: 150, pixels: 100, channels: ['C3'] });
      // Display-only quick filters: C4 at 64 Hz cannot take a 60 Hz notch and stays raw.
      const quick = await probe.request('signal', { start, stop, pixels: 1200, channels: ['C3', 'C4'],
        filters: { C3: 'sigma', C4: 'notch60' } });
      const none = await probe.request('signal', { start, stop, pixels: 1200, channels: ['C3'], filters: { C3: 'none' } });
      const unknown = await probe.request('signal', { start, stop, pixels: 1200, channels: ['C3'], filters: { C3: 'bogus' } })
        .then(() => '', error => error.message);
      assertNoError(rawLimit);
      assertNoError(envelope);
      const analysis = await probe.request('run', { script: 'PSD spectrum sig=C3' });
      assertNoError(analysis);
      const spectrum = analysis.value.tables.find(table => table.command === 'PSD' &&
        table.columns.includes('F') && table.columns.includes('PSD'));
      const rows = await probe.request('table', { id: analysis.value.id, command: 'PSD', strata: spectrum.strata });
      const detected = await probe.request('run', { script: 'SPINDLES sig=C3 fc=13.5 per-spindle annot=Spindle' });
      assertNoError(detected);
      assertNoError(await probe.request('run', { script: 'FILTER sig=C3 lowpass=6 order=128' }));
      const filtered = await probe.request('signal', { start, stop, pixels: 1200, channels: ['C3'] });
      return { info: opened.value, values: signal.value.map(trace => [...trace.data]),
        filtered: [...filtered.value[0].data],
        quick: quick.value.map(trace => [...trace.data]), none: [...none.value[0].data], unknown,
        detections: detected.value.info.events.filter(event => event[0] === 'Spindle'),
        rawLimit: { envelope: rawLimit.value[0].envelope, length: rawLimit.value[0].data.length },
        compressed: envelope.value[0].envelope,
        envelope: [...envelope.value[0].data], rows: rows.value, columns: spectrum.columns,
        initMs: opened.initMs, openMs: opened.ms, signalMs: signal.ms, peak: analysis.memory,
        openHeap: opened.heap, analysisHeap: analysis.heap };
    } finally {
      probe.close();
    }
    function assertNoError(response) {
      if (response.value.error) throw new Error(response.value.error);
    }
  }, { gap });
}

function checkQuickFilters(probe) {
  const [c3, c4] = probe.info.channels;
  assert.deepEqual(probe.info.quickFilters.map(preset => preset.id),
    ['none', 'eeg', 'delta', 'sigma', 'notch50', 'notch60', 'emg', 'ecg', 'resp']);
  assert.deepEqual(c3.filters, ['eeg', 'delta', 'sigma', 'notch50', 'notch60', 'resp']);
  assert.deepEqual(c4.filters, ['delta', 'sigma', 'resp']);
  assert.match(probe.unknown, /Unknown quick filter/);
  assert.deepEqual(probe.none, probe.values[0], 'None is the raw path');
  assert.deepEqual(probe.quick[1], probe.values[1], 'unsupported rate stays raw');
  const [raw, quick] = [probe.values[0], probe.quick[0]];
  assert.equal(quick.length, raw.length);
  for (let i = 0; i < raw.length; i += 2) assert.equal(quick[i], raw[i], 'filtered samples keep their timestamps');
  // The fixture's 12-15 Hz content is a 13.5 Hz carrier under a spindle envelope.
  const expected = [], filtered = [], unfiltered = [];
  for (let i = 0; i < raw.length; i += 2) {
    const t = raw[i];
    expected.push((4 + 90 * Math.exp(-((((t % 15) - 4.2) / 0.38) ** 2))) * Math.sin(2 * Math.PI * 13.5 * t));
    filtered.push(quick[i + 1]);
    unfiltered.push(raw[i + 1]);
  }
  const corr = (a, b) => {
    let ab = 0, aa = 0, bb = 0;
    a.forEach((v, i) => { ab += v * b[i]; aa += v * v; bb += b[i] * b[i]; });
    return ab / Math.sqrt(aa * bb);
  };
  assert.ok(corr(filtered, expected) > 0.99, 'sigma preset isolates the spindle band');
  assert.ok(corr(unfiltered, expected) < 0.95, 'raw signal carries other bands');
}

function checkSignals(probe, matrix) {
  assert.deepEqual(probe.rawLimit, { envelope: false, length: 30 * 512 * 2 });
  assert.equal(probe.compressed, true);
  for (const [index, label] of ['C3', 'C4'].entries()) {
    const channel = probe.info.channels.find(c => c.label === label);
    assert.equal(channel.unit, 'uV');
    assert.equal(channel.rate, index ? 64 : 128);
    const expected = matrix[index].filter(row => +row[4] >= 1.013 && +row[4] < 4.927);
    assert.equal(probe.values[index].length, expected.length * 2);
    expected.forEach((row, i) => {
      assert.ok(Math.abs(probe.values[index][i * 2] - +row[4]) < 5.1e-6, 'native time index');
      assert.equal(probe.values[index][i * 2 + 1], +row[5], 'native calibrated signal');
    });
  }
  checkQuickFilters(probe);
  for (let i = 0; i < probe.envelope.length; i += 4) {
    const [first, last, low, high] = probe.envelope.slice(i, i + 4);
    const rate = 128;
    const samples = matrix[0].slice(Math.round(first * rate), Math.round(last * rate) + 1).map(row => +row[5]);
    assert.equal(low, Math.min(...samples));
    assert.equal(high, Math.max(...samples));
  }
  const annotations = probe.info.events;
  assert.ok(annotations.some(event => event[1] === 45 && event[2] === 45.5 && event[3] === 'Embedded'));
  assert.ok(annotations.some(event => event[0] === 'External' && event[1] === 82.125 && event[2] === 84.75));
  assert.ok(annotations.some(event => event[0] === 'N2' && event[1] === 0 && Math.abs(event[2] - 120) < 1e-7 && event[6] === 3), JSON.stringify(annotations));
}

try {
  makeEdf(edf);
  makeAnnotations(annot);
  appendFileSync(annot, 'Long_annotation_with_underscores_for_tablet_display\t.\t.\t62\t67\t.\n');
  writeFileSync(malformed, 'bad header');
  runNative('MATRIX sig=C3 file=c3.tsv head=5 & MATRIX sig=C4 file=c4.tsv head=5 & PSD spectrum sig=C3');
  runNative('FILTER sig=C3 lowpass=6 order=128 & MATRIX sig=C3 file=filtered.tsv head=2');
  runNative('SPINDLES sig=C3 fc=13.5 per-spindle annot=Spindle & ANNOTS annot=Spindle');
  runNative('MASK epoch=1,3 & RE & WRITE edf=gapped');
  const matrix = [tsv(join(work, 'c3.tsv')).slice(1), tsv(join(work, 'c4.tsv')).slice(1)];
  const [columns, ...nativePsd] = tsv(join(work, 'native', 'mixed rates', 'PSD_CH_F.txt'));
  const nativeFiltered = tsv(join(work, 'filtered.tsv')).slice(1).filter(row => +row[4] >= 1.013 && +row[4] < 4.927);
  const [annotColumns, ...nativeEvents] = tsv(join(work, 'native', 'mixed rates', 'ANNOTS_ANNOT_INST_T.txt'));
  if (screenshotDir) mkdirSync(screenshotDir, { recursive: true });
  await new Promise((accept, reject) => server.once('error', reject).listen(0, '127.0.0.1', accept));
  const url = 'http://127.0.0.1:' + server.address().port + '/';
  for (const name of engines) {
    const browser = await playwright[name].launch();
    try {
      const page = await browser.newPage({ viewport: { width: 1440, height: 1050 }, colorScheme: 'dark' });
      page.setDefaultTimeout(25_000);
      const unexpected = [];
      const modelRequests = [];
      page.context().on('request', request => {
        if (request.url().startsWith(url + 'models/')) modelRequests.push(request.url());
        if (request.method() === 'GET' && request.url().startsWith('blob:' + url)) return;
        if (request.method() !== 'GET' || !request.url().startsWith(url) ||
            !files.has(request.url().slice(url.length).split('?')[0] || 'index.html'))
          unexpected.push(request.method() + ' ' + request.url());
      });
      page.on('pageerror', error => console.error(name + ' page error: ' + error.message));
      await page.goto(url);
      await page.locator('html[data-theme="light"]').waitFor();
      assert.match(await page.locator('#memory').textContent(), /No active recording/);
      await page.locator('#special-variables summary').click();
      await page.locator('#variables').fill('test_channel=C3');
      await attach(page, edf, [annot], true);
      await ready(page);
      const lightTrace = await page.locator('#traces').evaluate(canvas => canvas.toDataURL());
      await page.getByRole('checkbox', { name: 'Dark theme' }).check();
      await page.locator('html[data-theme="dark"]').waitFor();
      assert.notEqual(await page.locator('#traces').evaluate(canvas => canvas.toDataURL()), lightTrace);
      await page.getByRole('checkbox', { name: 'Dark theme' }).uncheck();
      await page.locator('html[data-theme="light"]').waitFor();
      assert.equal(await page.locator('#traces').evaluate(canvas => canvas.toDataURL()), lightTrace);
      await page.getByRole('checkbox', { name: 'Dark theme' }).check();
      await page.locator('#memory').filter({ hasText: /used \/ .* available · 4 GiB limit/ }).waitFor();
      // Per-channel quick filters redraw the waveform; None restores the raw trace exactly.
      const rawTrace = await page.locator('#traces').evaluate(canvas => canvas.toDataURL());
      const c3Filter = page.getByRole('combobox', { name: 'C3 display filter' });
      assert.equal(await c3Filter.inputValue(), 'none');
      assert.equal(await page.getByRole('combobox', { name: 'C4 display filter' }).inputValue(), 'none');
      assert.equal(await page.getByRole('combobox', { name: 'C4 display filter' })
        .locator('option[value="eeg"]').evaluate(option => option.disabled), true);
      await c3Filter.selectOption('sigma');
      await page.waitForFunction(raw => document.querySelector('#traces').toDataURL() !== raw, rawTrace);
      await c3Filter.selectOption('none');
      await page.waitForFunction(raw => document.querySelector('#traces').toDataURL() === raw, rawTrace);
      const data = await probe(page);
      for (const heap of [data.openHeap, data.analysisHeap]) {
        assert.equal(heap.limit, 2 ** 32 - 65536);
        assert.ok(heap.used > 0 && heap.used <= heap.capacity);
        assert.ok(heap.available > 0 && heap.available <= heap.limit - heap.used);
      }
      checkSignals(data, matrix);
      assert.equal(data.filtered.length, nativeFiltered.length * 2);
      assert.notEqual(data.filtered[11], data.values[0][11]);
      nativeFiltered.forEach((row, i) => {
        assert.ok(Math.abs(data.filtered[i * 2] - +row[4]) < 5.1e-6);
        assert.ok(Math.abs(data.filtered[i * 2 + 1] - +row[5]) < 1e-5 + 1e-5 * Math.abs(+row[5]));
      });
      assert.equal(data.detections.length, nativeEvents.length);
      nativeEvents.forEach((row, i) => {
        const [start, stop] = row[annotColumns.indexOf('T')].split('-').map(time => +time / 1e9);
        assert.ok(Math.abs(data.detections[i][1] - start) < 1e-7);
        assert.ok(Math.abs(data.detections[i][2] - stop) < 1e-7);
      });
      const nativePower = new Map(nativePsd.map(row => [+row[columns.indexOf('F')], +row[columns.indexOf('PSD')]]));
      assert.equal(data.rows.length, nativePower.size);
      for (const row of data.rows) {
        const expected = nativePower.get(row[data.columns.indexOf('F')]);
        assert.ok(Number.isFinite(expected));
        assert.ok(Math.abs(row[data.columns.indexOf('PSD')] - expected) <= 1e-7 + 1e-5 * expected);
      }

      await page.locator('#next').click();
      assert.equal(await page.locator('#epoch').inputValue(), '2');
      await page.locator('#window').selectOption('10');
      await page.locator('#traces').focus();
      const beforePan = Number(await page.locator('#position').inputValue());
      await page.keyboard.press('ArrowRight');
      assert.equal(Number(await page.locator('#position').inputValue()), beforePan + 5);
      await page.keyboard.press('ArrowUp');
      assert.equal(await page.locator('#window').inputValue(), '5');
      await page.keyboard.press('ArrowDown');
      assert.equal(await page.locator('#window').inputValue(), '10');
      await page.keyboard.press('Shift+ArrowRight');
      assert.equal(await page.locator('#epoch').inputValue(), '3');
      await page.locator('#annotation-controls summary').click();
      const visible = page.locator('#annotation-list').getByRole('checkbox', { name: 'N2', exact: true });
      await visible.check();
      await page.setViewportSize({ width: 768, height: 1024 });
      const longAnnotation = page.getByRole('checkbox', { name: 'Long_annotation_with_underscores_for_tablet_display' });
      await longAnnotation.check();
      assert.match(await page.locator('#events').textContent(), /Long_annotation_with_underscores/);
      await page.setViewportSize({ width: 1440, height: 1050 });
      assert.match(await page.locator('#events').textContent(), /N2/);

      await command(page, 'MASK ifnot=N2');
      const masked = await page.locator('#recording-info').textContent();
      assert.match(masked, /4 masked epochs/);
      await page.locator('#scope').selectOption('window');
      await page.locator('#spectra').click();
      await page.locator('#command-status').filter({ hasText: /^Finished/ }).waitFor();
      await page.locator('#spectrum').waitFor();
      assert.equal(await page.locator('#recording-info').textContent(), masked);
      assert.match(await page.locator('#script').inputValue(), /MASK sec=.*\nPSD spectrum dB/);
      const download = page.waitForEvent('download');
      await page.locator('#download-table').click();
      const result = await download;
      assert.match(readFileSync(await result.path(), 'utf8'), /\tPSD(?:\t|\r?\n)/);
      if (await page.locator('#sql-section').isVisible()) {
        await page.locator('#sql-section summary').click();
        await page.locator('#load-sql').click();
        await page.waitForFunction(() => !document.querySelector('#sql-form').hidden ||
          !document.querySelector('#load-sql').disabled);
        assert.equal(await page.locator('#sql-form').isVisible(), true, await page.locator('#sql-status').textContent());
        await page.locator('#query').fill('SELECT count(*) FROM "PSD_CH_F"');
        await page.locator('#run-sql').click();
        await page.locator('#sql-status').filter({ hasText: /^1 row$/ }).waitFor();
        assert.ok(Number(await page.locator('#sql-preview tbody td').textContent()) > 0);
      }
      await command(page, 'MASK clear\nSPINDLES sig=${test_channel} fc=13.5 per-spindle annot=Spindle');
      await page.locator('#spectrogram').click();
      await page.locator('#command-status').filter({ hasText: /^Finished/ }).waitFor();
      await page.locator('#spectrogram-plot').waitFor();
      assert.match(await page.locator('#spectrogram-label').textContent(), /C3/);
      assert.match(await page.locator('#log').textContent(), /────────/);
      assert.ok(await page.locator('#annotation-list').getByRole('checkbox', { name: 'Spindle', exact: true }).count());
      await command(page, 'COPY sig=C3 new=C3_copy\nFILTER sig=C3_copy lowpass=6 order=128');
      assert.ok(await page.locator('#channel-list').getByRole('checkbox', { name: 'C3_copy', exact: true }).count());
      await page.locator('#script').fill('INVALID-VIEWER-COMMAND');
      await page.locator('#run').click();
      await page.locator('#command-status').filter({ hasText: /did not recognize|error/i }).waitFor();
      await command(page, 'HEADERS');
      assert.ok(await page.locator('#result-run option').count() >= 2);
      await page.locator('#reset').click();
      await ready(page);
      assert.equal(await page.locator('#channel-list').getByRole('checkbox', { name: 'C3_copy', exact: true }).count(), 0);
      await page.locator('#script').fill(Array(100).fill('PSD spectrum sig=C3,C4').join('\n'));
      await page.locator('#run').click();
      await page.locator('#cancel').click();
      await ready(page);
      assert.match(await page.locator('#log').textContent(), /Cancelled/);

      await page.locator('#window').selectOption('30');
      await page.locator('#position').fill('0');
      await ready(page);
      await command(page, 'EPOCH dur=30\nMASK epoch=3');
      assert.equal(Number(await page.locator('#position').inputValue()), 0);
      const slider = page.locator('#position');
      const maskedBounds = await slider.boundingBox();
      await slider.fill('60');
      assert.deepEqual(await slider.boundingBox(), maskedBounds, 'Mask status must not move the slider under the pointer');
      await page.locator('#position').fill('120');
      await ready(page);
      assert.equal(Number(await page.locator('#position').inputValue()), 120);
      assert.match(await page.locator('#epoch-total').textContent(), /masked/);
      await command(page, 'RE');
      await ready(page);
      assert.match(await page.locator('#recording-info').textContent(), /00:01:30 working duration · 00:06:00 original duration/);
      assert.equal(Number(await page.locator('#position').inputValue()), 60);
      assert.equal(await page.locator('#position').getAttribute('min'), '60');
      assert.equal(await page.locator('#position').getAttribute('max'), '60');
      await page.locator('#overview').click({ position: { x: 36, y: 20 } });
      await ready(page);
      assert.equal(Number(await page.locator('#position').inputValue()), 60);

      await page.locator('#models').setInputFiles(annot);
      await page.locator('#close').click();
      for (const id of ['edf-file', 'annotations', 'models'])
        assert.equal(await page.locator('#' + id).evaluate(input => input.files.length), 0);
      await page.locator('#edf-file').setInputFiles(gapped);
      await page.getByRole('button', { name: 'Open recording' }).click();
      await ready(page);
      assert.equal(await page.locator('#annotation-list').getByRole('checkbox', { name: 'External', exact: true }).count(), 0);

      await attach(page, malformed);
      await page.locator('#command-status').filter({ hasText: 'Could not open recording' }).waitFor();
      await attach(page, gapped);
      await ready(page);
      const gap = await probe(page, true);
      assert.equal(gap.info.continuous, false);
      assert.equal(gap.info.segments.length, 2);
      assert.ok(gap.values.filter((_, i) => i % 2 === 0).every(time => time < 30 || time >= 60));
      assert.ok(gap.values.some((value, i) => i % 2 === 0 && value >= 60));
      await page.locator('#window').selectOption('30');
      await page.locator('#position').fill('0');
      await page.locator('#traces').focus();
      await page.keyboard.press('Shift+ArrowRight');
      assert.equal(Number(await page.locator('#position').inputValue()), 30);
      await page.keyboard.press('ArrowRight');
      assert.equal(Number(await page.locator('#position').inputValue()), 45);
      await page.reload();
      await page.locator('html[data-theme="dark"]').waitFor();
      assert.equal(await page.getByRole('checkbox', { name: 'Dark theme' }).isChecked(), true);
      await page.locator('#special-variables summary').click();
      await page.locator('#variables').fill('skip-annots=T');
      await page.locator('#example').click();
      await ready(page);
      assert.match(await page.locator('#recording-info').textContent(), /0 annotations · No stages/);
      assert.equal(await page.locator('#overview-label').textContent(), 'Recording timeline');
      await page.locator('#variables').fill('');
      await page.locator('#example').click();
      await ready(page);
      assert.match(await page.locator('#recording-info').textContent(), /learn-nsrr02/);
      await page.locator('#window').selectOption('1');
      await page.locator('#position').fill('10.25');
      await ready(page);
      assert.match(await page.locator('#selection-summary').textContent(), /00:00:10\.25–00:00:11\.25/);
      await page.locator('#window').selectOption('600');
      await page.locator('#position').fill('0');
      await ready(page);
      assert.match(await page.locator('#selection-summary').textContent(), /00:00:00–00:10:00/);
      await page.locator('#window').selectOption('30');
      await page.locator('#overview-label').filter({ hasText: 'Hypnogram' }).waitFor();
      assert.equal(await page.locator('#script').inputValue(), 'HYPNO epoch');
      await page.getByRole('button', { name: 'HYPNO', exact: true }).click();
      await page.locator('#command-status').filter({ hasText: /^Finished/ }).waitFor();
      assert.match(await page.locator('#result-table').textContent(), /HYPNO/);
      assert.equal(modelRequests.length, 0);
      if (bundled) {
        await page.locator('#staging-summary').click();
        const staging = page.locator('#staging-channel');
        assert.equal(await staging.getByRole('checkbox', { name: 'EEG', exact: true }).isChecked(), true);
        await staging.getByRole('checkbox', { name: 'EEG_sec', exact: true }).check();
        await page.locator('#staging-summary').click();
        await command(page, 'MASK epoch=1');
        await page.locator('#pops-coda').uncheck();
        await stage(page);
        assert.equal(await page.locator('#script').inputValue(), 'MASK clear\nRUN-POPS sig="EEG_sec,EEG" lib=s2a path=/models resolution=30');
        assert.match(await page.locator('#result-table').textContent(), /RUN_POPS/);
        assert.ok(modelRequests.some(url => url.endsWith('/s2a.mod')));
        const density = page.locator('#density-plot');
        await density.waitFor();
        assert.match(await page.locator('#density-label').textContent(), /30 s/);
        await density.click({ position: { x: 250, y: 50 } });
        assert.ok(Number(await page.locator('#position').inputValue()) > 0);
        assert.equal(await page.locator('#channel-list').getByText('PP_N1', { exact: true }).count(), 0);
        if (name === engines[0]) {
          await page.locator('#staging-summary').click();
          await staging.getByRole('checkbox', { name: 'EEG_sec', exact: true }).uncheck();
          await page.locator('#staging-summary').click();
          await page.locator('#pops-resolution').selectOption('5');
          await page.locator('#pops-coda').check();
          await stage(page, 180000);
          assert.match(await page.locator('#script').inputValue(), /resolution=5 coda emit-pp/);
          assert.match(await page.locator('#log').textContent(), /using CODA rescoring model/);
          assert.match(await page.locator('#density-label').textContent(), /5 s/);
          const posterior = page.locator('#channel-list .channel').filter({ hasText: /PP_N1/ });
          assert.match(await posterior.textContent(), /0\.2 Hz/);
          assert.equal(await posterior.locator('input').isChecked(), true);
          assert.equal(await posterior.locator('label').evaluate(label => getComputedStyle(label).color), 'rgb(0, 190, 250)');
          await command(page, 'HDSTATS pc-proj=/models/hdstats-pc-core.model.json');
          assert.ok(modelRequests.some(url => url.endsWith('/hdstats-pc-core.model.json')));
          assert.match(await page.locator('#result-table').textContent(), /HDSTATS \/ PC/);
          await page.locator('#reset').click();
          await ready(page);
          assert.equal(await page.locator('#hypnodensity').isHidden(), true);
        }
      }
      await page.locator('#position').fill('420');
      await page.waitForFunction(() => !document.querySelector('#trace-status').textContent);
      if (screenshotDir && name === engines[0])
        await page.screenshot({ path: join(screenshotDir, 'luna-online-viewer.png'), fullPage: true });
      await page.locator('#spectra').click();
      await page.locator('#command-status').filter({ hasText: /^Finished/ }).waitFor();
      await page.locator('#spectrum').waitFor();
      if (screenshotDir && name === engines[0])
        await page.screenshot({ path: join(screenshotDir, 'luna-online-spectra.png'), fullPage: true });

      const perf = { fixturePeakBytes: data.peak, fixtureInitMs: data.initMs, fixtureOpenMs: data.openMs };
      if (process.env.OVERNIGHT_EDF && name === engines[0]) {
        await page.evaluate(() => performance.clearMeasures());
        await attach(page, resolve(process.env.OVERNIGHT_EDF));
        await ready(page);
        await page.locator('#overview').click({ position: { x: 570, y: 40 } });
        await page.waitForFunction(() => !document.querySelector('#trace-status').textContent);
        await page.locator('#zoom-out').click();
        await page.waitForFunction(() => !document.querySelector('#trace-status').textContent);
        await command(page, 'PSD spectrum sig="' + (process.env.OVERNIGHT_SIG || 'EEG') + '"');
        perf.overnightMemory = await page.evaluate(async (label) => {
          const { RecordingSession } = await import('./session-client.js');
          const worker = new RecordingSession(() => {});
          try {
            const { memory: open } = await worker.request('open', {
              recording: document.querySelector('#edf-file').files[0]
            });
            const { memory: view } = await worker.request('signal', { start: 1800, stop: 1860, channels: [label], pixels: 1200 });
            const analysis = await worker.request('run', { script: 'PSD spectrum sig="' + label + '"' });
            if (analysis.value.error) throw new Error(analysis.value.error);
            return { open, view, afterAnalysis: analysis.memory };
          } finally { worker.close(); }
        }, process.env.OVERNIGHT_SIG || 'EEG');
        perf.overnightBytes = statSync(process.env.OVERNIGHT_EDF).size;
        perf.measures = await page.evaluate(() => [...performance.getEntriesByType('measure')].map(
          entry => ({ name: entry.name, ms: entry.duration })));
        perf.initialApplicationMs = await page.evaluate(() => performance.getEntriesByType('navigation')[0].loadEventEnd);
      }
      assert.deepEqual(unexpected, [], 'Only static assets may leave the browser context');
      report[name] = { version: browser.version(), ...perf, comparativeChecks: ['samples', 'filter', 'PSD', 'spindle timing'],
        unexpectedNetworkRequests: unexpected.length };
      console.log(name, report[name]);
    } finally {
      await browser.close();
    }
  }
} finally {
  server.close();
  rmSync(work, { recursive: true, force: true });
  if (process.env.VIEWER_REPORT) writeFileSync(process.env.VIEWER_REPORT, JSON.stringify(report, null, 2) + '\n');
}
