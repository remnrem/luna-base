import { RecordingSession } from './session-client.js';
import { resultDatabase } from './sql.js';
import { annotationSuffix, edfSuffix } from './inputs.js';
import { bundledModels } from './models.js';
import { metaFile } from './files.js';
import { channelColor, clock, clockOffset, drawHypnodensity, drawOverview, drawSpectrum, drawSpectrogram, drawTimeScale, drawTraces, makeSpectrogram,
  isPosterior, overviewFraction, posteriorChannels, setPlotTheme } from './plot.js';

const $ = id => document.getElementById(id);
const recordingFileInputs = ['edf-file', 'annotations', 'models'].map($);
const commandStatus = $('command-status');
const log = $('log');
const traceCanvas = $('traces');
const timeScale = $('time-scale');
const overview = $('overview');
const densityPlot = $('density-plot');
const spectrogramPlot = $('spectrogram-plot');
let spectrogram;
const exampleChannels = ['EEG', 'EEG_sec', 'EOG_L'];
const sizes = [1, 5, 10, 30, 60, 300, 600];
const pageSize = 100;
let session, source, info, busy;
let start = 0, length = 30, traces = [], navigation = 0, fetching = false, pending = false;
let requestVersion = 0;
let selections = new Map(), visibleEvents = new Map(), cache = new Map();
const history = [];
let currentRun, currentTable, offset = 0, previewRows = [], spectrum = [];
let density = [];
let tableVersion = 0;
// Sample list: rows from Luna's build(), plus meta.tsv columns read through vars=.
let samples = { rows: [], columns: [], values: {} }, activeSample, samplesOpen = false, sampleNotice;

function writeLog(message) {
  if (message) log.textContent = (log.textContent + message.trimEnd() + '\n').slice(-180000);
}

function status(text) { commandStatus.textContent = text; }

function formatMemory(bytes) {
  const mib = bytes / 2 ** 20;
  return mib < 1024 ? Math.round(mib) + ' MiB' : +(mib / 1024).toFixed(2) + ' GiB';
}

function updateMemory(heap, idle = 'No active recording') {
  const output = $('memory');
  const details = 'Estimated headroom in the analysis worker. Updated after opening a recording or running a command.';
  output.textContent = 'WASM RAM · ' + (heap
    ? formatMemory(heap.used) + ' used / ' + formatMemory(heap.available) + ' available · ' +
      formatMemory(heap.limit) + ' limit'
    : idle);
  output.title = heap
    ? formatMemory(heap.capacity) + ' current linear memory. ' + details
    : details;
}

function controls() {
  const loaded = !!info;
  $('example').disabled = !!busy;
  $('reset').disabled = !source || !!busy;
  $('close').disabled = !!busy || (!source && !recordingFileInputs.some(input => input.files.length));
  $('cancel').disabled = busy !== 'command';
  for (const input of $('open-form').elements) input.disabled = !!busy;
  for (const id of ['run', 'summary', 'spectra', 'hypno', 'run-pops', 'spectrogram', 'spectrogram-channel']) $(id).disabled = !loaded || !!busy;
  const localModels = source?.models?.map(file => file.name) || [];
  const models = localModels.includes('s2a.mod') ? localModels : [...localModels, ...bundledModels];
  $('pops-coda').disabled = !loaded || !!busy || !models.includes('s2a.coda30.mod');
  $('variables').disabled = !!busy;
  $('pops-resolution').disabled = !loaded || !!busy;
  for (const button of document.querySelectorAll('[data-visibility]'))
    button.disabled = !loaded || !$(button.dataset.visibility).querySelector('input');
  const selected = selectedChannels();
  $('spectra').disabled ||= !selected.length;
  $('run-pops').disabled ||= !$('staging-channel').querySelector(':checked');
  $('spectrogram').disabled ||= !$('spectrogram-channel').value;
  for (const input of $('staging-channel').querySelectorAll('input')) input.disabled = !loaded || !!busy;
  const hasModel = models.includes('s2a.mod');
  $('model-status').textContent = hasModel ? '' : 'Select s2a model files to run POPS.';
  for (const id of ['previous', 'next', 'position', 'epoch', 'window', 'zoom-in', 'zoom-out'])
    $(id).disabled = !loaded;
  $('build-folder').disabled = !!busy;
  $('clear-samples').disabled = !!busy;
  $('sample-filter').disabled = !samples.rows.length;
}

function setBusy(value) {
  busy = value;
  controls();
}

function selectedChannels() {
  return info?.channels.filter(channel => selections.get(channel.label)?.show).map((channel) => ({
    ...channel, ...selections.get(channel.label)
  })) || [];
}

function assignInput(input, files) {
  const transfer = new DataTransfer();
  for (const file of files) transfer.items.add(file);
  input.files = transfer.files;
}

async function openRecording(files, reset = false, openingStatus = 'Opening recording…') {
  const variables = Object.create(null);
  for (const line of $('variables').value.split('\n')) {
    if (!line.trim() || line.trimStart().startsWith('#')) continue;
    const setting = /^\s*([\w.-]+)\s*=\s*(.*?)\s*$/.exec(line);
    if (!setting) {
      status('Use one key=value pair per line in Special variables.');
      $('special-variables').open = true;
      setBusy(undefined);
      if (openingStatus === 'Opening recording…' && !info) $('recording-info').textContent = 'Check Special variables before opening.';
      return;
    }
    variables[setting[1]] = setting[2];
  }
  session?.close();
  updateMemory(undefined, 'Initializing…');
  const next = session = new RecordingSession(writeLog, heap => {
    if (session === next) updateMemory(heap);
  }, message => {
    if (session !== next || busy === 'open') return;
    session = info = undefined;
    requestVersion++;
    tableVersion++;
    cache.clear();
    traces = [];
    density = [];
    spectrogram = undefined;
    for (const entry of history) entry.id = undefined;
    updateRuns();
    rebuildSidebar();
    paint();
    updateMemory();
    setBusy(undefined);
    $('recording-info').textContent = 'Luna stopped. Reset recording to reopen the source.';
    $('trace-status').textContent = '';
    status('Luna stopped. Reset recording to continue.');
    writeLog(message);
  });
  source = files;
  info = undefined;
  requestVersion++;
  tableVersion++;
  for (const entry of history) entry.id = undefined;
  updateRuns();
  setBusy('open');
  cache.clear();
  traces = [];
  density = [];
  spectrogram = undefined;
  $('hypnodensity').hidden = true;
  $('spectrogram-panel').hidden = true;
  start = 0; length = 30;
  syncWindow();
  $('recording-info').textContent = openingStatus;
  $('example-credit').hidden = !files.example;
  if (!reset) {
    selections = new Map();
    visibleEvents = new Map();
  }
  $('trace-status').textContent = 'Opening recording…';
  drawOverview(overview, undefined);
  drawTimeScale(timeScale, 0);
  drawTraces(traceCanvas, [], [], [], 0, 0);
  try {
    const response = await next.request('open', { ...files, variables });
    if (session !== next) return;
    performance.measure('luna-open', { start: performance.now() - response.ms, end: performance.now() });
    applyInfo(response.value);
    if (!reset) {
      if (files.sampleIndex !== undefined) activeSample = files.sampleIndex;
      else setSamples({ rows: [{ id: info.id, edf: files.recording.name,
        annotations: files.annotations.map(file => file.name), files }], columns: [], values: {}, single: true }, 0, false);
    }
    status(reset ? 'Original recording restored' : 'Ready');
  } catch (error) {
    if (session !== next) return;
    next.close();
    session = undefined;
    source = undefined;
    updateMemory();
    $('recording-info').textContent = error.message;
    if (files.sampleIndex !== undefined) {
      activeSample = undefined;
      renderSamples();
      sampleStatus('Could not open ' + files.id + ': ' + error.message);
    }
    $('trace-status').textContent = 'Open an EDF to display signals.';
    status('Could not open recording');
    rebuildSidebar();
  } finally {
    if (session === next || !session) {
      setBusy(undefined);
      if (info) navigate(0);
    }
  }
}

$('open-form').addEventListener('submit', event => {
  event.preventDefault();
  if (!busy && $('edf-file').files[0]) void openRecording({
    recording: $('edf-file').files[0], annotations: [...$('annotations').files], models: [...$('models').files]
  });
});
$('open-form').addEventListener('change', controls);

for (const eventName of ['dragover', 'drop']) {
  document.addEventListener(eventName, event => {
    if (event.dataTransfer?.types.includes('Files')) event.preventDefault();
  });
}
// The whole Recording panel takes drops: a folder builds a sample list,
// files open as a single recording (one EDF plus annotations).
const drop = document.querySelector('.recording');
drop.addEventListener('dragover', event => {
  if (!event.dataTransfer?.types.includes('Files')) return;
  event.preventDefault();
  drop.classList.toggle('dragging', !busy);
});
drop.addEventListener('dragleave', event => {
  if (!drop.contains(event.relatedTarget)) drop.classList.remove('dragging');
});
drop.addEventListener('drop', event => {
  event.preventDefault();
  drop.classList.remove('dragging');
  if (busy) return;
  const entries = droppedEntries(event);
  if (entries.some(entry => entry.isDirectory)) return void buildFromEntries(entries);
  const files = [...(event.dataTransfer?.files || [])];
  const edfs = files.filter(file => edfSuffix.test(file.name));
  const annotations = files.filter(file => annotationSuffix.test(file.name));
  if (edfs.length > 1 || edfs.length + annotations.length !== files.length || !files.length) {
    $('recording-info').textContent = 'Drop one EDF and supported annotation files.';
    return;
  }
  assignInput($('annotations'), annotations);
  if (edfs.length) {
    assignInput($('edf-file'), edfs);
    $('open-form').requestSubmit();
  } else {
    controls();
    status('Annotations selected. Open the recording to attach them.');
  }
});

$('example').addEventListener('click', async () => {
  if (busy) return;
  setBusy('example');
  $('recording-info').textContent = 'Loading the scored EEG example…';
  try {
    const names = ['learn-nsrr02.edf', 'learn-nsrr02-profusion.xml'];
    const [recording, annotation] = await Promise.all(names.map(async name => {
      const response = await fetch('./examples/' + name);
      if (!response.ok) throw new Error('The bundled example is unavailable.');
      return new File([await response.blob()], name);
    }));
    assignInput($('edf-file'), [recording]);
    assignInput($('annotations'), [annotation]);
    void openRecording({ recording, annotations: [annotation], models: [...$('models').files], example: true });
  } catch (error) {
    $('recording-info').textContent = error.message;
    setBusy(undefined);
  }
});
// ---------------------------------------------------------------------------
// Sample list

const relative = path => path.replace(/^\/input\//, '');
const baseName = path => path.split('/').at(-1);
const empties = rows => rows.filter(sample => sample.files?.recording?.size === 0).length;
// 0-byte annotations (cloud placeholders) are left out when a sample opens: Luna would reject them.
const emptyAnnotations = sample => (sample?.files?.annotations ?? []).filter(file => file.size === 0);

// Before a list exists its line is hidden: report under Recording (or in the
// console status, so an open recording's summary is kept) instead.
function sampleStatus(text) {
  if ($('samples').hidden) {
    if (text) info ? status(text) : $('recording-info').textContent = text;
    sampleNotice = text;
    return;
  }
  const output = $('sample-status');
  output.textContent = output.title = text;
}

function showSampleTable(open) {
  samplesOpen = open;
  $('samples').hidden = !samples.rows.length;
  $('samples').classList.toggle('single', samples.rows.length === 1);
  $('samples-toggle').setAttribute('aria-expanded', String(open && !!samples.rows.length));
  $('sample-table').hidden = !open || !samples.rows.length;
}

// open: expand after a build, collapse for a single recording; otherwise keep the user's choice.
function setSamples(next, active, open = samplesOpen) {
  samples = next;
  activeSample = active;
  $('sample-filter').value = '';
  showSampleTable(open);
  renderSamples();
  controls();
}

function renderSamples() {
  const { rows, columns, values } = samples;
  if (!rows.length) {
    $('sample-table').replaceChildren();
    sampleStatus('');
    return;
  }
  const terms = $('sample-filter').value.split(',').map(term => term.trim().toLowerCase()).filter(Boolean);
  const table = document.createElement('table');
  const head = table.createTHead().insertRow();
  for (const name of ['ID', 'EDF', 'Annotations', ...columns]) {
    const cell = document.createElement('th');
    cell.textContent = name; cell.scope = 'col'; head.append(cell);
  }
  const body = table.createTBody();
  let shown = 0;
  for (const [index, sample] of rows.entries()) {
    const meta = values[sample.id] ?? columns.map(() => null);
    const skipped = new Set(emptyAnnotations(sample).map(file => file.name));
    const cells = [sample.id, sample.edf,
      sample.annotations.map(path => baseName(path) + (skipped.has(baseName(path)) ? ' (0 bytes)' : '')).join(', ') || '.',
      ...meta.map(value => value ?? 'NA')];
    if (terms.length && !terms.some(term => cells.some(value => String(value).toLowerCase().includes(term)))) continue;
    shown++;
    const row = body.insertRow();
    row.tabIndex = 0;
    row.dataset.index = index;
    row.setAttribute('aria-selected', String(index === activeSample));
    // Cloud-only placeholders (e.g. Dropbox files not available offline) appear as empty files.
    const empty = sample.files?.recording?.size === 0;
    if (empty) row.classList.add('unavailable');
    for (const [column, value] of cells.entries()) {
      const cell = row.insertCell();
      cell.textContent = column === 1 && empty ? value + ' (0 bytes, not downloaded)' : value;
      if (column === 1 || column === 2) {
        cell.className = 'path';
        cell.title = column === 1 ? sample.edf : sample.annotations.join('\n');
      }
    }
  }
  $('sample-table').replaceChildren(table);
  const matched = Object.keys(values).length;
  sampleStatus([
    rows.length === 1 ? '1 individual' : rows.length + ' individuals',
    samples.label,
    empties(rows) ? empties(rows) + ' with 0-byte EDFs' : '',
    columns.length ? 'meta.tsv: ' + columns.length + ' variables, ' + matched + ' of ' + rows.length + ' IDs matched' : '',
    terms.length ? shown + ' shown' : '',
    rows[activeSample] && !samples.single ? 'current: ' + rows[activeSample].id + ' (' + (activeSample + 1) + ' of ' + rows.length + ')' : '',
    emptyAnnotations(rows[activeSample]).length ? 'skipped 0-byte annotation ' +
      emptyAnnotations(rows[activeSample]).map(file => file.name).join(', ') : '',
    samples.single || rows[activeSample] ? '' : 'Select a row to open it.'
  ].filter(Boolean).join(' · '));
  $('sample-table').querySelector('[aria-selected=true]')?.scrollIntoView({ block: 'nearest' });
}

function openSample(index) {
  const sample = samples.rows[index];
  if (busy || !sample?.files) return;
  const { recording } = sample.files;
  const annotations = sample.files.annotations.filter(file => file.size > 0);
  if (!recording) return sampleStatus('The EDF for ' + sample.id + ' is not in the chosen folder.');
  if (!recording.size) return sampleStatus(sample.id + ': ' + sample.edf + ' is 0 bytes, probably a cloud placeholder' +
    ' that is not stored on this computer. Make it available offline, then build the list again.');
  assignInput($('edf-file'), [recording]);
  assignInput($('annotations'), annotations);
  activeSample = index;
  renderSamples();
  void openRecording({ recording, annotations, models: [...$('models').files], meta: samples.meta,
    id: sample.id, sampleIndex: index });
}

// Luna's own build() scans the mounted folder; this only maps its paths back to Files.
async function buildSamples(entries, label) {
  if (busy) return;
  // Skip hidden files and folders, such as .DS_Store and macOS ._name.edf copies.
  entries = entries.filter(({ path }) => !path.split('/').some(part => part.startsWith('.')));
  if (!entries.length) return sampleStatus('The chosen folder has no files.');
  setBusy('build');
  sampleStatus('Scanning ' + entries.length + ' files…');
  const builder = new RecordingSession(writeLog);
  try {
    const { value } = await builder.request('build', { files: entries });
    const byPath = new Map(entries.map(({ path, file }) => ['/input/' + path, file]));
    const rows = value.rows.map(row => ({
      id: row.id, edf: relative(row.edf), annotations: row.annotations.map(relative),
      files: { recording: byPath.get(row.edf),
        annotations: row.annotations.map(path => byPath.get(path)).filter(Boolean) }
    }));
    setSamples({ rows, columns: value.columns, values: value.values, label,
      meta: entries.find(({ path }) => metaFile.test(path))?.file }, undefined, true);
    // Clear the progress note shown while the list line was still hidden.
    if (info) { if (commandStatus.textContent === sampleNotice) status('Ready'); }
    else if ($('recording-info').textContent === sampleNotice) $('recording-info').textContent = 'Open a recording or load the scored EEG example.';
  } catch (error) {
    sampleStatus('Could not build a sample list: ' + error.message);
  } finally {
    builder.close();
    setBusy(undefined);
  }
}

// Folder drops arrive as FileSystemEntry trees; read them recursively.
function droppedEntries(event) {
  return [...(event.dataTransfer?.items || [])]
    .filter(item => item.kind === 'file').map(item => item.webkitGetAsEntry?.()).filter(Boolean);
}

async function entryFiles(entry, prefix = '') {
  const path = prefix + entry.name;
  if (entry.isFile) return [{ path, file: await new Promise((resolve, reject) => entry.file(resolve, reject)) }];
  const reader = entry.createReader(), files = [];
  for (;;) {
    const batch = await new Promise((resolve, reject) => reader.readEntries(resolve, reject));
    if (!batch.length) return files;
    for (const child of batch) files.push(...await entryFiles(child, path + '/'));
  }
}

async function buildFromEntries(entries) {
  if (busy || !entries.length) return;
  try {
    const files = (await Promise.all(entries.map(entry => entryFiles(entry)))).flat();
    await buildSamples(files, entries.length === 1 && entries[0].isDirectory ? entries[0].name : 'dropped files');
  } catch (error) {
    sampleStatus('Could not read the dropped folder: ' + error.message);
  }
}

$('build-folder').addEventListener('click', () => $('sample-folder').click());
$('sample-folder').addEventListener('change', () => {
  const files = [...$('sample-folder').files];
  $('sample-folder').value = '';
  if (files.length) void buildSamples(files.map(file => ({ path: file.webkitRelativePath || file.name, file })),
    files[0].webkitRelativePath?.split('/')[0]);
});
$('clear-samples').addEventListener('click', () => { if (!busy) setSamples({ rows: [], columns: [], values: {} }, undefined, false); });
$('samples-toggle').addEventListener('click', () => showSampleTable(!samplesOpen));
$('sample-filter').addEventListener('input', () => { renderSamples(); controls(); });
$('sample-table').addEventListener('click', event => {
  const row = event.target.closest('tbody tr');
  if (row) openSample(+row.dataset.index);
});
$('sample-table').addEventListener('keydown', event => {
  const row = event.target.closest('tbody tr');
  if (!row) return;
  if (event.key === 'Enter' || event.key === ' ') {
    event.preventDefault();
    openSample(+row.dataset.index);
  } else if (event.key === 'ArrowDown' || event.key === 'ArrowUp') {
    event.preventDefault();
    (event.key === 'ArrowDown' ? row.nextElementSibling : row.previousElementSibling)?.focus();
  }
});
$('reset').addEventListener('click', () => { if (source && !busy) void openRecording(source, true); });
$('close').addEventListener('click', () => {
  session?.close();
  session = source = info = undefined;
  for (const input of recordingFileInputs) input.value = '';
  updateMemory();
  requestVersion++; tableVersion++;
  traces = []; cache.clear();
  density = [];
  spectrogram = undefined;
  for (const entry of history) entry.id = undefined;
  updateRuns();
  rebuildSidebar();
  $('recording-info').textContent = 'Open a recording or load the scored EEG example.';
  $('overview-label').textContent = 'Recording timeline';
  $('trace-status').textContent = 'Signal traces appear here.';
  $('selection-summary').textContent = '';
  $('epoch-readout').textContent = '';
  delete $('epoch-total').dataset.widthLabel;
  $('example-credit').hidden = true;
  if (samples.single) setSamples({ rows: [], columns: [], values: {} }, undefined, false);
  else { activeSample = undefined; renderSamples(); }
  paint();
  setBusy(undefined);
  status('Closed');
});

function applyInfo(value) {
  const old = info;
  info = {
    ...value,
    originalDuration: old?.originalDuration ?? value.duration,
    overviewDuration: Math.max(value.duration, old?.overviewDuration ?? 0),
    events: value.events.filter(([name]) => name !== 'SleepStage' && name !== 'SleepStages')
  };
  const staged = new Map();
  const categories = new Set();
  for (const event of info.events) {
    categories.add(event[0]);
    if (event[6] >= 0) staged.set(event[0], event[6]);
  }
  const masked = info.epochs.filter(e => e[3]).length;
  // MASK changes analysis eligibility. Only removal of samples changes navigation bounds.
  info.navigationStart = info.segments[0]?.[0] ?? 0;
  info.navigationEnd = info.segments.at(-1)?.[1] ?? info.duration;
  const durationChanged = info.duration !== info.originalDuration;
  $('recording-info').textContent = [
    info.id, clock(info.duration) + (durationChanged ? ' working duration' : ' duration'),
    durationChanged ? clock(info.originalDuration) + ' original duration' : '',
    'Start ' + info.startDate + ' ' + info.startTime.replaceAll('.', ':'),
    info.channels.length + ' channels', info.events.length + ' annotations',
    staged.size ? 'Stages available' : 'No stages', info.continuous ? '' : 'Discontinuous · ' + clock(info.sampleDuration) + ' recorded',
    masked ? masked + ' masked epochs' : ''
  ].filter(Boolean).join(' · ');
  $('overview-label').textContent = staged.size ? 'Hypnogram' : 'Recording timeline';
  const scope = $('scope'), last = scope.value;
  while (scope.options.length > 2) scope.remove(2);
  for (const [name, lane] of [...staged].sort((a, b) => a[1] - b[1]))
    scope.add(new Option('Stage ' + name, 'stage:' + name));
  if ([...scope.options].some(option => option.value === last)) scope.value = last;
  let selected = 0;
  for (const [index, channel] of info.channels.entries()) {
    if (!selections.has(channel.label)) selections.set(channel.label, {
      show: posteriorChannels.includes(channel.label) ||
        (!old && !isPosterior(channel.label) && (source.example ? exampleChannels.includes(channel.label) : selected++ < 3)),
      gain: 1, filter: 'none', color: channelColor(index, channel.label)
    });
    // A command can change a channel's rate; drop a quick filter it no longer supports.
    const state = selections.get(channel.label);
    if (state.filter !== 'none' && !channel.filters?.includes(state.filter)) state.filter = 'none';
  }
  for (const name of categories) if (!visibleEvents.has(name)) visibleEvents.set(name, !staged.has(name));
  rebuildSidebar(categories);
}

for (const button of document.querySelectorAll('[data-visibility]')) {
  button.onclick = () => {
    const list = button.dataset.visibility;
    const show = button.dataset.show === 'true';
    if (list === 'channel-list') {
      for (const channel of info.channels) selections.get(channel.label).show = show;
      schedule();
    } else {
      for (const [name] of info.events) visibleEvents.set(name, show);
      paint();
    }
    for (const checkbox of $(list).querySelectorAll('input')) checkbox.checked = show;
    controls();
  };
}

function updateStagingSummary() {
  const count = $('staging-channel').querySelectorAll(':checked').length;
  $('staging-summary').textContent = 'Staging channels' + (count ? ' (' + count + ')' : '');
}

function rebuildSidebar(categories = new Set()) {
  $('channel-list').replaceChildren();
  $('annotation-list').replaceChildren();
  const stagingChannel = $('staging-channel');
  const previous = new Set([...stagingChannel.querySelectorAll(':checked')].map(input => input.value));
  const sameRecording = stagingChannel.dataset.recording === info?.id;
  stagingChannel.dataset.recording = info?.id ?? '';
  stagingChannel.replaceChildren();
  const spectralChannel = $('spectrogram-channel');
  const oldSpectral = spectralChannel.value;
  spectralChannel.replaceChildren();
  const channels = (info?.channels || []).filter(channel => !isPosterior(channel.label)).map(channel => channel.label);
  const preferred = channels.find(label => /^EEG$/i.test(label)) ??
    channels.find(label => /^EEG(?:\b|_)/i.test(label)) ??
    channels.find(label => /^C[34](?:$|[-_])/i.test(label)) ?? channels[0];
  for (const name of channels) {
    const input = document.createElement('input');
    input.type = 'checkbox';
    input.value = name;
    input.checked = sameRecording ? previous.has(name) : name === preferred;
    input.onchange = () => { updateStagingSummary(); controls(); };
    const label = document.createElement('label');
    const text = document.createElement('span');
    text.textContent = name;
    label.append(input, text);
    stagingChannel.append(label);
    spectralChannel.add(new Option(name, name));
  }
  spectralChannel.value = channels.includes(oldSpectral) && sameRecording ? oldSpectral : preferred ?? '';
  updateStagingSummary();
  for (const channel of info?.channels || []) {
    const state = selections.get(channel.label);
    const item = document.createElement('div');
    item.className = 'channel';
    const label = document.createElement('label');
    const checkbox = document.createElement('input');
    checkbox.type = 'checkbox'; checkbox.checked = state.show;
    checkbox.addEventListener('change', () => {
      state.show = checkbox.checked;
      controls();
      schedule();
    });
    label.style.color = state.color;
    label.append(checkbox, ' ', channel.label);
    const gain = document.createElement('select');
    gain.setAttribute('aria-label', channel.label + ' amplitude');
    for (const value of [.25, .5, 1, 2, 4, 8]) gain.add(new Option(value + '×', value));
    gain.value = state.gain;
    gain.addEventListener('change', () => { state.gain = +gain.value; paint(); });
    // Display-only quick filter: redraws this channel's waveform, never the recording.
    const filter = document.createElement('select');
    filter.className = 'quick-filter';
    filter.setAttribute('aria-label', channel.label + ' display filter');
    filter.title = 'Display filter (view only; commands use the unfiltered recording)';
    for (const preset of info?.quickFilters || []) {
      const option = new Option(preset.label, preset.id);
      option.disabled = preset.id !== 'none' && !channel.filters?.includes(preset.id);
      filter.add(option);
    }
    filter.value = state.filter;
    filter.addEventListener('change', () => { state.filter = filter.value; schedule(); });
    const small = document.createElement('small');
    small.textContent = channel.rate + ' Hz' + (channel.unit ? ' · ' + channel.unit : '');
    item.append(label);
    if (!isPosterior(channel.label)) {
      item.classList.add('filterable');
      item.append(gain, small, filter);
    } else item.append(small);
    $('channel-list').append(item);
  }
  for (const name of [...categories].sort()) {
    const label = document.createElement('label');
    const input = document.createElement('input');
    input.type = 'checkbox';
    input.checked = visibleEvents.get(name);
    input.addEventListener('change', () => { visibleEvents.set(name, input.checked); paint(); });
    const text = document.createElement('span');
    text.textContent = name;
    label.append(input, text);
    $('annotation-list').append(label);
  }
}

const end = () => Math.min(info?.navigationEnd ?? 0, start + length);

function windowStartAt(time) {
  return Math.max(info.navigationStart, Math.min(time, info.navigationEnd - length));
}

function epochStep() {
  const [first, second] = info.epochs;
  if (second && second[0] === first[0] + 1 && second[1] > first[1]) return second[1] - first[1];
  return first ? first[2] - first[1] : 30;
}

function navigate(time) {
  if (!info || !Number.isFinite(time)) return;
  start = windowStartAt(time);
  $('position').min = info.navigationStart;
  $('position').max = windowStartAt(info.navigationEnd);
  $('position').value = start;
  const epoch = info.epochs.find(([, a, b]) => a <= start && start < b);
  const [firstNumber, firstStart] = info.epochs[0] ?? [1, 0];
  $('epoch').value = epoch?.[0] ?? Math.max(1, firstNumber + Math.floor((start - firstStart) / epochStep()));
  const total = 'of ' + (info.epochs.at(-1)?.[0] ?? Math.ceil(info.duration / 30));
  $('epoch-total').dataset.widthLabel = total + (info.epochs.length ? ' · masked' : ' · 30 s grid');
  $('epoch-readout').textContent = total +
    (epoch?.[3] ? ' · masked' : info.epochs.length ? '' : ' · 30 s grid');
  const offset = clockOffset(info.startTime);
  const precision = end() - start <= 5 ? 2 : 0;
  const timeLabel = time => clock(time, false, precision);
  let absolute = '';
  if (offset !== undefined)
    absolute = ' · Clock ' + timeLabel((offset + start) % 86400) + '–' + timeLabel((offset + end()) % 86400);
  $('selection-summary').textContent = 'Elapsed ' + timeLabel(start) + '–' + timeLabel(end()) + absolute;
  // The current axes can move while the prior request is still queued.
  traces = [];
  paintOverview();
  schedule();
}

function goEpoch(delta) {
  if (!info) return;
  navigate(start + delta * epochStep());
}

$('previous').onclick = () => goEpoch(-1);
$('next').onclick = () => goEpoch(1);
$('epoch').onchange = () => {
  if (!info) return;
  const wanted = +$('epoch').value;
  const interval = info.epochs.find(epoch => epoch[0] === wanted);
  const [firstNumber, firstStart] = info.epochs[0] ?? [1, 0];
  navigate(interval?.[1] ?? firstStart + (wanted - firstNumber) * epochStep());
};
$('position').oninput = () => navigate(+$('position').value);
$('window').onchange = () => { length = +$('window').value; navigate(start); };
function syncWindow() {
  const picker = $('window');
  const custom = $('custom-window');
  custom.value = length;
  custom.textContent = Number(length.toFixed(2)) + ' s';
  custom.hidden = sizes.includes(length);
  picker.value = length;
}

function zoomTo(seconds, from = .5, to = from) {
  if (!info?.duration) return;
  const anchor = start + (end() - start) * from;
  length = Math.max(sizes[0], Math.min(sizes.at(-1), Math.round(seconds * 1000) / 1000));
  syncWindow();
  navigate(anchor - Math.min(length, info.duration) * to);
}

function zoom(step) {
  const target = step < 0 ? sizes.findLast(size => size < length) : sizes.find(size => size > length);
  if (target !== undefined) zoomTo(target);
}

$('zoom-in').onclick = () => zoom(-1);
$('zoom-out').onclick = () => zoom(1);
for (const canvas of [overview, densityPlot, spectrogramPlot])
  canvas.onclick = event => {
    if (!info) return;
    navigate(overviewFraction(canvas, event) * info.overviewDuration - length / 2);
  };

document.addEventListener('keydown', event => {
  if (!info || event.defaultPrevented || event.altKey || event.ctrlKey || event.metaKey ||
      event.target.closest?.('input, textarea, select, button, summary, a, [contenteditable], #result-preview, #sample-table')) return;
  const directions = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: -1, ArrowDown: 1 };
  const direction = directions[event.key];
  if (direction === undefined) return;
  event.preventDefault();
  if (event.key === 'ArrowUp' || event.key === 'ArrowDown') zoom(direction);
  else if (event.shiftKey) goEpoch(direction);
  else navigate(start + direction * (end() - start) / 2);
});

let gestureScale;
traceCanvas.addEventListener('wheel', event => {
  if (!info || !event.cancelable || event.metaKey || event.altKey) return;
  if (gestureScale !== undefined && event.ctrlKey) {
    event.preventDefault();
    return;
  }
  const bounds = traceCanvas.getBoundingClientRect();
  const scale = event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? bounds.width : 1;
  const x = event.deltaX * scale, y = event.deltaY * scale;
  if (event.shiftKey || (!event.ctrlKey && Math.abs(x) > Math.abs(y))) {
    event.preventDefault();
    navigate(start + (x || y) * (end() - start) / bounds.width);
  } else if (event.ctrlKey || document.activeElement === traceCanvas) {
    event.preventDefault();
    const fraction = traceFraction(bounds, event.clientX);
    zoomTo(length * Math.exp(Math.max(-.65, Math.min(.65, y * .003))), fraction);
  }
}, { passive: false });

function traceFraction(bounds, x) {
  return Math.max(0, Math.min(1, (x - bounds.left - 12) / Math.max(1, bounds.width - 19)));
}

const touches = new Map();
// Safari can deliver desktop trackpad pinches as GestureEvents.
traceCanvas.addEventListener('gesturestart', event => {
  if (!info || touches.size) return;
  event.preventDefault();
  gestureScale = 1;
}, { passive: false });

traceCanvas.addEventListener('gesturechange', event => {
  if (gestureScale === undefined || !info || !(event.scale > 0)) return;
  event.preventDefault();
  const fraction = Number.isFinite(event.clientX)
    ? traceFraction(traceCanvas.getBoundingClientRect(), event.clientX) : .5;
  zoomTo(length * gestureScale / event.scale, fraction);
  gestureScale = event.scale;
}, { passive: false });

document.addEventListener('gestureend', () => { gestureScale = undefined; });

traceCanvas.addEventListener('pointerdown', event => {
  if (!info) return;
  if (event.pointerType !== 'touch') {
    traceCanvas.focus({ preventScroll: true });
    return;
  }
  if (touches.size >= 2) return;
  touches.set(event.pointerId, { x: event.clientX, y: event.clientY });
  traceCanvas.setPointerCapture(event.pointerId);
});

traceCanvas.addEventListener('pointermove', event => {
  if (!info || !touches.has(event.pointerId)) return;
  const previous = touches.get(event.pointerId);
  const current = { x: event.clientX, y: event.clientY };
  const other = [...touches.entries()].find(([id]) => id !== event.pointerId)?.[1];
  const bounds = traceCanvas.getBoundingClientRect();
  if (other) {
    const before = Math.hypot(previous.x - other.x, previous.y - other.y);
    const after = Math.hypot(current.x - other.x, current.y - other.y);
    touches.set(event.pointerId, current);
    if (before < 8 || after < 8) return;
    zoomTo(length * before / after, traceFraction(bounds, (previous.x + other.x) / 2),
      traceFraction(bounds, (current.x + other.x) / 2));
  } else {
    const dx = previous.x - current.x;
    if (!previous.panning && (Math.abs(dx) < 6 || Math.abs(dx) < Math.abs(previous.y - current.y))) return;
    touches.set(event.pointerId, { ...current, panning: true });
    navigate(start + dx * (end() - start) / Math.max(1, bounds.width - 19));
  }
});

for (const type of ['pointerup', 'pointercancel', 'lostpointercapture'])
  traceCanvas.addEventListener(type, event => touches.delete(event.pointerId));

function paintOverview() {
  drawOverview(overview, info, start, end());
  $('spectrogram-panel').hidden = !spectrogram;
  if (spectrogram) drawSpectrogram(spectrogramPlot, spectrogram, info.overviewDuration, start, end());
  $('hypnodensity').hidden = !density.length;
  if (density.length) drawHypnodensity(densityPlot, density, info.overviewDuration, start, end());
}

function paint() {
  paintOverview();
  paintSignals();
}

function paintSignals() {
  const events = (info?.events || []).filter(event =>
    visibleEvents.get(event[0]) && event[1] < end() && (event[2] > start ||
     (event[1] === event[2] && event[2] >= start)));
  drawTimeScale(timeScale, end() - start);
  drawTraces(traceCanvas, traces, selectedChannels(), events, start, end(), info?.epochs,
    $('annotation-display').value, info && !info.continuous ? info.segments : undefined);
  $('events-title').textContent = 'Annotations in view' + (info ? ' (' + events.length + ')' : '');
  $('events').replaceChildren(...events.slice(0, 250).map(([name, a, b, id, channel, meta]) => {
    const item = document.createElement('li');
    item.textContent = [name, a.toFixed(3) + (a === b ? ' s' : '–' + b.toFixed(3) + ' s'),
      channel !== '.' && channel, id !== '.' && id, meta !== '.' && meta].filter(Boolean).join(' · ');
    return item;
  }));
}

$('annotation-display').addEventListener('change', paint);

function schedule() {
  navigation++;
  pending = true;
  if (!fetching) void fetchSignals();
}

async function fetchSignals() {
  if (!info || !session || busy) return;
  fetching = true;
  try {
    while (pending && info && session && !busy) {
      pending = false;
      const active = session, version = requestVersion, request = navigation;
      const channels = selectedChannels().map(channel => channel.label);
      const pixels = Math.max(100, Math.ceil(traceCanvas.clientWidth / 128) * 128);
      const windowStart = start, windowEnd = end();
      const presets = channels.map(label => selections.get(label)?.filter ?? 'none');
      const filters = Object.fromEntries(channels.map((label, i) => [label, presets[i]]).filter(([, id]) => id !== 'none'));
      const key = JSON.stringify([windowStart, windowEnd, channels, pixels, presets]);
      let data = cache.get(key);
      if (!data && channels.length && windowEnd > windowStart) {
        $('trace-status').textContent = 'Reading signal window…';
        const t0 = performance.now();
        try {
          const response = await active.request('signal', { channels, start: windowStart, stop: windowEnd, pixels,
            ...(Object.keys(filters).length && { filters }) });
          if (session !== active || requestVersion !== version) continue;
          data = response.value;
          cache.set(key, data);
          if (cache.size > 6) cache.delete(cache.keys().next().value);
          performance.measure('luna-signal', { start: t0, end: performance.now() });
        } catch (error) {
          if (session === active && request === navigation) {
            traces = [];
            paintSignals();
            $('trace-status').textContent = error.message;
          }
          continue;
        }
      }
      if (session !== active || request !== navigation) continue;
      traces = data || [];
      $('trace-status').textContent = channels.length ? '' : 'Select a channel to display.';
      const t0 = performance.now();
      paintSignals();
      performance.measure('luna-draw', { start: t0, end: performance.now() });
    }
  } finally {
    fetching = false;
    if (pending && info && session && !busy) void fetchSignals();
  }
}

const resize = new ResizeObserver(entries => {
  const width = entries[0]?.contentRect.width;
  if (!width || !info || fetching) return;
  paint();
  if (currentTable && spectrum.length) drawSpectrum($('spectrum'), currentTable.columns, spectrum, selections, psdInDecibels(currentRun.script));
});
resize.observe(traceCanvas.parentElement);

function updateRuns() {
  const picker = $('result-run');
  picker.replaceChildren();
  for (const [i, entry] of history.entries()) {
    if (entry.id !== undefined && entry.tables?.length) picker.add(new Option(entry.label, i));
  }
  picker.disabled = !picker.options.length;
  if (picker.options.length) picker.selectedIndex = picker.options.length - 1;
  updateTables();
}

function updateTables() {
  const picker = $('result-table');
  currentRun = $('result-run').disabled ? undefined : history[+$('result-run').value];
  const active = session, run = currentRun;
  resultDatabase.setTables(run?.tables.map(table => ({
    table, name: table.command + (table.strata === 'BL' ? '' : '_' + table.strata) + '.txt', quoted: true
  })) || [], async ({ table }) => new Uint8Array(await new Blob(await exportParts(active, run, table)).arrayBuffer()));
  picker.replaceChildren();
  for (const [index, table] of (currentRun?.tables || []).entries())
    picker.add(new Option(table.command + (table.strata === 'BL' ? '' : ' / ' + table.strata), index));
  picker.disabled = !picker.options.length;
  const peak = currentRun?.tables.findIndex(table => table.command === 'PSD' &&
    table.columns.includes('F') && table.columns.includes('PSD') && !table.columns.includes('E'));
  if (peak >= 0) picker.value = peak;
  updateTable();
}

function updateTable() {
  currentTable = $('result-table').disabled ? undefined : currentRun?.tables[+$('result-table').value];
  offset = 0;
  $('row-filter').value = '';
  spectrum = [];
  $('spectrum').hidden = true;
  void getPage(true);
}

async function tableRows(active, run, table, from, limit) {
  const { command, strata } = table;
  return (await active.request('table', { id: run.id, command, strata, offset: from, limit })).value;
}

function psdInDecibels(script) {
  const command = script.split(/[&\n]/).findLast(text => /^\s*PSD(?:\s|$)/i.test(text));
  return /(?:^|\s)dB(?:\s|[=]|$)/i.test(command ?? '');
}

async function updateSpectrogram(active, run) {
  if (run.label !== 'Spectrogram') return;
  const table = run.tables.find(({ command, columns }) => command === 'PSD' &&
    ['E', 'F', 'PSD'].every(col => columns.includes(col)));
  if (!table) throw new Error('No spectrogram data for that channel.');
  const indices = ['E', 'F', 'PSD'].map(name => table.columns.indexOf(name));
  const epochs = new Map(info.epochs.map(([epoch, start, stop]) => [Number(epoch), [start, stop]]));
  const points = [];
  for (let from = 0; from < table.rowCount; from += 4096) {
    const rows = await tableRows(active, run, table, from, 4096);
    if (active !== session) return;
    for (const row of rows) {
      const [epoch, frequency, db] = indices.map(index => row[index]);
      const interval = epochs.get(Number(epoch));
      if (interval && Number.isFinite(frequency) && Number.isFinite(db)) points.push([...interval, frequency, db]);
    }
  }
  if (!points.length) throw new Error('No spectrogram data for that channel.');
  spectrogram = makeSpectrogram(points, info.duration);
  $('spectrogram-label').textContent = 'Spectrogram · ' + $('spectrogram-channel').value;
}

async function updateDensity(active, run) {
  const staging = run.script.split(/[&\n]/).findLast(command => /^\s*(RUN-POPS|POPS)\b/i.test(command));
  if (!staging) return;
  const resolution = /\bresolution=["']?5(?:["'\s]|$)/i.test(staging) ? 5 : 30;
  const table = run.tables.find(({ command, strata, columns }) =>
    /^(RUN_POPS|POPS)$/.test(command) && strata === 'E' &&
    posteriorChannels.every(label => columns.includes(label)));
  density = [];
  if (!table) return;
  const epochColumn = table.columns.indexOf('E');
  const ppColumns = posteriorChannels.map(label => table.columns.indexOf(label));
  const { epochs, duration } = info;
  const series = [];
  for (let offset = 0; offset < table.rowCount; offset += 4096) {
    const rows = await tableRows(active, run, table, offset, 4096);
    if (session !== active) return;
    for (const row of rows) {
      const index = Number(row[epochColumn]) - 1;
      const probabilities = ppColumns.map(column => row[column]);
      if (index < 0 || !Number.isInteger(index) || !probabilities.every(Number.isFinite)) continue;
      const epoch = resolution === 30 ? epochs[index] : undefined;
      const start = epoch?.[1] ?? index * resolution;
      const stop = Math.min(epoch?.[2] ?? start + resolution, duration);
      if (stop > start) series.push({ start, stop, probabilities });
    }
  }
  density = series.sort((a, b) => a.start - b.start);
  $('density-label').textContent = 'Hypnodensity · ' + resolution + ' s';
}

async function getPage(plot = false) {
  const version = ++tableVersion;
  const active = session, run = currentRun, table = currentTable;
  $('row-filter').disabled = $('copy-table').disabled = $('download-table').disabled = !table;
  $('page-prev').disabled = !table || offset === 0;
  $('page-next').disabled = !table || offset + pageSize >= table.rowCount;
  previewRows = [];
  $('result-preview').replaceChildren();
  if (!table || !active) {
    $('page-count').textContent = 'Run a command to see tables.';
    return;
  }
  try {
    const rows = await tableRows(active, run, table, offset, pageSize);
    if (tableVersion !== version) return;
    previewRows = rows;
    showRows();
    if (plot && table.command === 'PSD' && table.columns.includes('F') && !table.columns.includes('E')) {
      const points = [];
      for (let from = 0; from < table.rowCount; from += 4096) {
        const rows = await tableRows(active, run, table, from, 4096);
        if (tableVersion !== version) return;
        points.push(...rows);
      }
      if (tableVersion === version) {
        spectrum = points;
        drawSpectrum($('spectrum'), table.columns, points, selections, psdInDecibels(run.script));
      }
    }
  } catch (error) {
    if (tableVersion === version) $('page-count').textContent = error.message;
  }
}

function previewValue(value) {
  if (typeof value !== 'number' || !Number.isFinite(value) || Number.isInteger(value)) return value ?? 'NA';
  const rounded = Number(value.toFixed(3));
  return rounded || value.toExponential(3);
}

function filteredRows() {
  const text = $('row-filter').value.toLowerCase();
  return previewRows.filter(row => !text || row.some(cell =>
    String(previewValue(cell)).toLowerCase().includes(text) ||
    String(cell ?? '').toLowerCase().includes(text)));
}

function showRows() {
  if (!currentTable) return;
  const table = document.createElement('table');
  const head = table.createTHead().insertRow();
  for (const name of currentTable.columns) {
    const cell = document.createElement('th');
    cell.textContent = name; cell.scope = 'col'; head.append(cell);
  }
  const body = table.createTBody();
  for (const cells of filteredRows()) {
    const row = body.insertRow();
    for (const value of cells) {
      const cell = row.insertCell();
      const display = previewValue(value);
      cell.textContent = display;
      if (typeof value === 'number' && display !== value) cell.title = String(value);
    }
  }
  $('result-preview').replaceChildren(table);
  $('page-count').textContent = currentTable.rowCount
    ? (offset + 1) + '–' + (offset + previewRows.length) + ' of ' + currentTable.rowCount + ' rows'
    : '0 rows';
}

const quote = text => {
  const value = String(text ?? 'NA');
  return /["\t\r\n]/.test(value) ? '"' + value.replaceAll('"', '""') + '"' : value;
};
const tsv = rows => rows.map(row => row.map(quote).join('\t')).join('\n') + '\n';

async function exportParts(active, run, table) {
  const parts = [tsv([table.columns])];
  for (let i = 0; i < table.rowCount; i += 4096)
    parts.push(tsv(await tableRows(active, run, table, i, 4096)));
  return parts;
}

$('result-run').onchange = updateTables;
$('result-table').onchange = updateTable;
$('row-filter').oninput = showRows;
$('page-prev').onclick = () => { offset = Math.max(0, offset - pageSize); void getPage(); };
$('page-next').onclick = () => { offset += pageSize; void getPage(); };
$('copy-table').onclick = () => {
  void navigator.clipboard.writeText(tsv([currentTable.columns, ...filteredRows()])).catch(error => status(error.message));
};
$('download-table').onclick = async () => {
  const active = session, run = currentRun, table = currentTable;
  if (!active || !table) return;
  $('download-table').disabled = true;
  try {
    const parts = await exportParts(active, run, table);
    const url = URL.createObjectURL(new Blob(parts, { type: 'text/tab-separated-values' }));
    const link = document.createElement('a');
    link.href = url;
    link.download = table.command + '_' + table.strata + '.tsv';
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  } catch (error) {
    status(error.message);
  } finally {
    $('download-table').disabled = !currentTable;
  }
};

async function execute(script, scoped = false, label) {
  if (!session || !info || busy || !script.trim()) return;
  const active = session;
  $('script').value = script;
  const entry = { script, label: label || script.split('\n')[0].slice(0, 75) };
  history.push(entry);
  $('history').add(new Option(entry.label, history.length - 1));
  $('history').value = history.length - 1;
  setBusy('command');
  status('Running ' + entry.label + '…');
  writeLog('\n────────────────────────────────────────\n\n> ' + script);
  const t0 = performance.now();
  try {
    const response = await active.request('run', { script, scoped });
    if (session !== active) return;
    const result = response.value;
    performance.measure('luna-command', { start: t0, end: performance.now() });
    writeLog(result.log);
    applyInfo(result.info);
    if (result.error) {
      status('Error: ' + result.error);
      writeLog('Error: ' + result.error);
    } else {
      entry.id = result.id;
      entry.tables = result.tables;
      const saved = history.filter(item => item.id !== undefined);
      if (saved.length > 10) saved[0].id = undefined;
      updateRuns();
      await updateDensity(active, entry);
      if (session === active) await updateSpectrogram(active, entry);
      if (session !== active) return;
      status('Finished in ' + (response.ms / 1000).toFixed(2) + ' s');
    }
  } catch (error) {
    if (session === active) { status(error.message); writeLog(error.message); }
  } finally {
    if (session === active) {
      requestVersion++; cache.clear();
      traces = [];
      setBusy(undefined);
      navigate(start);
    }
  }
}

$('command-form').onsubmit = event => { event.preventDefault(); void execute($('script').value); };
$('cancel').onclick = () => {
  if (busy !== 'command' || !source) return;
  writeLog('Cancelled. Reopening the original recording cleared working changes and results.');
  void openRecording(source, true, 'Cancelled. Reopening the original recording…');
};
$('history').onchange = () => {
  const entry = history[+$('history').value];
  if (entry) $('script').value = entry.script;
};
$('copy-command').onclick = () => {
  void navigator.clipboard.writeText($('script').value).catch(error => status(error.message));
};

const signals = labels => 'sig="' + labels.filter(label => !/["\r\n]/.test(label)).join(',') + '"';
$('summary').onclick = () => void execute('HEADERS\nSTATS', false, 'Recording summary');
$('spectra').onclick = () => {
  const scope = $('scope').value;
  const commands = ['MASK clear'];
  if (scope === 'window') commands.push('MASK sec=' + start.toFixed(3) + '-' + end().toFixed(3));
  else if (scope.startsWith('stage:')) commands.push('MASK ifnot="' + scope.slice(6).replaceAll('"', '') + '"');
  commands.push('PSD spectrum dB ' + signals(selectedChannels().map(channel => channel.label)));
  void execute(commands.join('\n'), true, 'Spectra');
};
$('spectrogram').onclick = () => {
  const label = $('spectrogram-channel').value;
  const channel = info.channels.find(channel => channel.label === label);
  const maxFrequency = Math.min(30, channel.rate / 2);
  const epochLength = info.epochs.reduce((shortest, [, start, stop]) => Math.min(shortest, stop - start), 30);
  const segment = channel.rate < 4 || epochLength < 8
    ? ' segment-sec=' + epochLength + ' segment-inc=' + epochLength : '';
  const script = (info.epochs.length ? '' : 'EPOCH dur=30\n') + 'PSD epoch-spectrum dB min-sr=0 min=0 max=' +
    maxFrequency + segment + ' ' + signals([label]);
  void execute(script, false, 'Spectrogram');
};
$('hypno').onclick = () => void execute('HYPNO epoch', false, 'HYPNO');
$('run-pops').onclick = () => {
  const resolution = +$('pops-resolution').value;
  const emit = resolution === 5;
  const coda = $('pops-coda').checked && !$('pops-coda').disabled;
  const commands = ['MASK clear'];
  if (emit) {
    const output = [...posteriorChannels, 'PP_INVALID'];
    const existing = info.channels.map(channel => channel.label).filter(label => output.includes(label));
    if (existing.length) commands.push('SIGNALS drop=' + existing.join(','));
  }
  const recordDuration = info.recordDuration;
  if (resolution === 5 && Math.abs(recordDuration / 5 - Math.round(recordDuration / 5)) > 1e-6)
    commands.push('RECORD-SIZE dur=5 continue', 'EPOCH align');
  commands.push('RUN-POPS ' + signals([...$('staging-channel').querySelectorAll(':checked')].map(input => input.value)) + ' lib=s2a path=/models resolution=' +
    resolution + (coda ? ' coda' : '') + (emit ? ' emit-pp' : ''));
  void execute(commands.join('\n'), false, 'RUN-POPS');
};

const themeControl = $('dark-theme');
let themePreference;
try { themePreference = localStorage.getItem('luna-theme'); } catch {}

function applyTheme(theme) {
  document.documentElement.dataset.theme = theme;
  themeControl.checked = theme === 'dark';
  setPlotTheme(theme);
  if (info) {
    for (const [index, channel] of info.channels.entries())
      selections.get(channel.label).color = channelColor(index, channel.label);
    rebuildSidebar(new Set(info.events.map(event => event[0])));
  }
  paint();
  if (currentTable && spectrum.length) drawSpectrum($('spectrum'), currentTable.columns, spectrum, selections, psdInDecibels(currentRun.script));
}

themeControl.onchange = () => {
  themePreference = themeControl.checked ? 'dark' : 'light';
  try { localStorage.setItem('luna-theme', themePreference); } catch {}
  applyTheme(themePreference);
};
applyTheme(themePreference === 'dark' ? 'dark' : 'light');
updateMemory();
controls();

fetch('./version.txt').then(response => response.ok && response.text()).then(text => {
  if (text) {
    $('version').textContent = text;
    $('sql-section').hidden = !text.includes('DuckDB-Wasm');
  }
}).catch(() => {});
controls();
