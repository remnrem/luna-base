import { RecordingSession } from './session-client.js';
import { resultDatabase } from './sql.js';
import { annotationSuffix, edfSuffix } from './inputs.js';
import { channelColor, clock, drawOverview, drawSpectrum, drawTraces, overviewFraction, setPlotTheme } from './plot.js';

const $ = id => document.getElementById(id);
const commandStatus = $('command-status');
const log = $('log');
const traceCanvas = $('traces');
const overview = $('overview');
const sizes = [5, 10, 30, 60, 300];
const pageSize = 100;
let session, source, info, busy;
let start = 0, length = 30, traces = [], navigation = 0, fetching = false, pending = false;
let requestVersion = 0;
let selections = new Map(), visibleEvents = new Map(), cache = new Map();
const history = [];
let currentRun, currentTable, offset = 0, previewRows = [], spectrum = [];
let tableVersion = 0;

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
  $('close').disabled = !source || !!busy;
  $('cancel').disabled = busy !== 'command';
  for (const input of $('open-form').elements) input.disabled = !!busy;
  for (const id of ['run', 'summary', 'spectra', 'hypno', 'run-pops', 'staging-channel']) $(id).disabled = !loaded || !!busy;
  const selected = selectedChannels();
  $('spectra').disabled ||= !selected.length;
  $('run-pops').disabled ||= !$('staging-channel').value;
  for (const id of ['previous', 'next', 'position', 'epoch', 'window', 'zoom-in', 'zoom-out'])
    $(id).disabled = !loaded;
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
  session?.close();
  updateMemory(undefined, 'Initializing…');
  const next = session = new RecordingSession(writeLog, heap => {
    if (session === next) updateMemory(heap);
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
  start = 0; length = 30;
  $('window').value = length;
  $('recording-info').textContent = openingStatus;
  $('example-credit').hidden = !files.example;
  if (!reset) {
    selections = new Map();
    visibleEvents = new Map();
  }
  $('trace-status').textContent = 'Opening recording…';
  drawOverview(overview, undefined);
  drawTraces(traceCanvas, [], [], [], 0, 0);
  try {
    const response = await next.request('open', files);
    if (session !== next) return;
    performance.measure('luna-open', { start: performance.now() - response.ms, end: performance.now() });
    applyInfo(response.value);
    status(reset ? 'Original recording restored' : 'Ready');
  } catch (error) {
    if (session !== next) return;
    next.close();
    session = undefined;
    source = undefined;
    updateMemory();
    $('recording-info').textContent = error.message;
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

for (const eventName of ['dragover', 'drop']) {
  document.addEventListener(eventName, event => {
    if (event.dataTransfer?.types.includes('Files')) event.preventDefault();
  });
}
const drop = $('open-form');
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
    drop.requestSubmit();
  } else {
    status('Annotations selected. Open the recording to attach them.');
  }
});

$('example').addEventListener('click', async () => {
  if (busy) return;
  setBusy('example');
  $('recording-info').textContent = 'Loading the scored EEG example…';
  try {
    const names = ['sleep-example.edf', 'sleep-example.annot'];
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
$('reset').addEventListener('click', () => { if (source && !busy) void openRecording(source, true); });
$('close').addEventListener('click', () => {
  session?.close();
  session = source = info = undefined;
  updateMemory();
  requestVersion++; tableVersion++;
  traces = []; cache.clear();
  for (const entry of history) entry.id = undefined;
  updateRuns();
  rebuildSidebar();
  $('recording-info').textContent = 'Open a recording or load the scored EEG example.';
  $('trace-status').textContent = 'Signal traces appear here.';
  $('selection-summary').textContent = '';
  $('epoch-total').textContent = '';
  $('example-credit').hidden = true;
  paint();
  setBusy(undefined);
  status('Closed');
});

function applyInfo(value) {
  const old = info;
  info = value;
  const staged = new Map();
  const categories = new Set();
  for (const event of info.events) {
    categories.add(event[0]);
    if (event[6] >= 0) staged.set(event[0], event[6]);
  }
  const masked = info.epochs.filter(e => e[3]).length;
  $('recording-info').textContent = [
    info.id, clock(info.duration) + ' duration', 'Start ' + info.startDate + ' ' + info.startTime.replaceAll('.', ':'),
    info.channels.length + ' channels', info.events.length + ' annotations',
    staged.size ? 'Stages available' : 'No stages', info.continuous ? '' : 'Discontinuous · ' + clock(info.sampleDuration) + ' recorded',
    masked ? masked + ' masked epochs' : '', 'Working recording'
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
      show: !old && selected++ < 3, gain: 1, color: channelColor(index)
    });
  }
  for (const name of categories) if (!visibleEvents.has(name)) visibleEvents.set(name, !staged.has(name));
  rebuildSidebar(categories);
}

function rebuildSidebar(categories = new Set()) {
  $('channel-list').replaceChildren();
  $('annotation-list').replaceChildren();
  const stagingChannel = $('staging-channel'), previousStagingChannel = stagingChannel.value;
  stagingChannel.replaceChildren();
  for (const channel of info?.channels || []) {
    stagingChannel.add(new Option(channel.label, channel.label));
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
    const small = document.createElement('small');
    small.textContent = channel.rate + ' Hz' + (channel.unit ? ' · ' + channel.unit : '');
    item.append(label, gain, small);
    $('channel-list').append(item);
  }
  const channels = [...stagingChannel.options].map(option => option.value);
  const preferred = channels.includes(previousStagingChannel) ? previousStagingChannel
    : channels.find(label => /^EEG(?:\b|_)/i.test(label)) ??
      channels.find(label => /^C[34](?:$|[-_])/i.test(label)) ?? channels[0];
  if (preferred) stagingChannel.value = preferred;
  for (const name of [...categories].sort()) {
    const label = document.createElement('label');
    const input = document.createElement('input');
    input.type = 'checkbox';
    input.checked = visibleEvents.get(name);
    input.addEventListener('change', () => { visibleEvents.set(name, input.checked); paint(); });
    label.append(input, ' ', name);
    $('annotation-list').append(label);
  }
}

const end = () => Math.min(info?.duration || 0, start + length);

function epochAt(time) {
  if (!info.epochs.length) return Math.floor(time / 30);
  const containing = info.epochs.findIndex(epoch => epoch[1] <= time && time < epoch[2]);
  if (containing >= 0) return containing;
  const next = info.epochs.findIndex(epoch => epoch[1] > time);
  return next < 0 ? info.epochs.length - 1 : next;
}

function navigate(time) {
  if (!info || !Number.isFinite(time)) return;
  start = Math.max(0, Math.min(time, Math.max(0, info.duration - length)));
  $('position').max = Math.max(0, info.duration - length);
  $('position').value = start;
  const index = epochAt(start);
  const epochs = info.epochs.length || Math.ceil(info.duration / 30);
  $('epoch').value = info.epochs[index]?.[0] ?? index + 1;
  $('epoch-total').textContent = 'of ' + (info.epochs.at(-1)?.[0] ?? epochs) +
    (info.epochs.length ? (info.epochs[index]?.[3] ? ' · masked' : '') : ' · 30 s grid');
  const date = info.startTime.split(/[.:]/).map(Number);
  let absolute = '';
  if (date.length >= 3 && date.every(Number.isFinite)) {
    const midnight = date[0] * 3600 + date[1] * 60 + date[2];
    absolute = ' · Clock ' + clock((midnight + start) % 86400) + '–' + clock((midnight + end()) % 86400);
  }
  $('selection-summary').textContent = 'Elapsed ' + clock(start) + '–' + clock(end()) + absolute;
  // The current axes can move while the prior request is still queued.
  traces = [];
  drawOverview(overview, info, start, end());
  schedule();
}

function goEpoch(delta) {
  if (!info) return;
  const index = Math.max(0, Math.min((info.epochs.length || Math.ceil(info.duration / 30)) - 1, epochAt(start) + delta));
  navigate(info.epochs[index]?.[1] ?? index * 30);
}

$('previous').onclick = () => goEpoch(-1);
$('next').onclick = () => goEpoch(1);
$('epoch').onchange = () => {
  if (!info) return;
  const wanted = +$('epoch').value;
  const interval = info.epochs.find(epoch => epoch[0] === wanted);
  if (interval || !info.epochs.length) navigate(interval?.[1] ?? Math.max(0, (wanted - 1) * 30));
  else navigate(start);
};
$('position').oninput = () => navigate(+$('position').value);
$('window').onchange = () => { length = +$('window').value; navigate(start); };
function zoom(step) {
  const old = length;
  length = sizes[Math.max(0, Math.min(sizes.length - 1, sizes.indexOf(length) + step))];
  $('window').value = length;
  navigate(start + (old - length) / 2);
}
$('zoom-in').onclick = () => zoom(-1);
$('zoom-out').onclick = () => zoom(1);
overview.onclick = event => { if (info) navigate(overviewFraction(overview, event) * info.duration - length / 2); };
document.addEventListener('keydown', event => {
  if (!info || event.altKey || event.ctrlKey || event.metaKey ||
      event.target.matches?.('input, textarea, select, [contenteditable]')) return;
  if (event.key !== 'ArrowLeft' && event.key !== 'ArrowRight') return;
  event.preventDefault();
  goEpoch(event.key === 'ArrowLeft' ? -1 : 1);
});

function paint() {
  const events = (info?.events || []).filter(event =>
    visibleEvents.get(event[0]) && event[1] < end() && (event[2] > start ||
     (event[1] === event[2] && event[2] >= start)));
  drawOverview(overview, info, start, end());
  drawTraces(traceCanvas, traces, selectedChannels(), events, start, end(), info?.epochs);
  document.querySelector('.viewer-grid aside').style.maxHeight = 'min(34rem, ' + traceCanvas.style.height + ')';
  $('events-title').textContent = 'Annotations in view' + (info ? ' (' + events.length + ')' : '');
  $('events').replaceChildren(...events.slice(0, 250).map(([name, a, b, id, channel, meta]) => {
    const item = document.createElement('li');
    item.textContent = [name, a.toFixed(3) + (a === b ? ' s' : '–' + b.toFixed(3) + ' s'),
      channel !== '.' && channel, id !== '.' && id, meta !== '.' && meta].filter(Boolean).join(' · ');
    return item;
  }));
}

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
      const key = JSON.stringify([windowStart, windowEnd, channels, pixels]);
      let data = cache.get(key);
      if (!data && channels.length && windowEnd > windowStart) {
        $('trace-status').textContent = 'Reading signal window…';
        const t0 = performance.now();
        try {
          const response = await active.request('signal', { channels, start: windowStart, stop: windowEnd, pixels });
          if (session !== active || requestVersion !== version) continue;
          data = response.value;
          cache.set(key, data);
          if (cache.size > 6) cache.delete(cache.keys().next().value);
          performance.measure('luna-signal', { start: t0, end: performance.now() });
        } catch (error) {
          if (session === active) $('trace-status').textContent = error.message;
          continue;
        }
      }
      if (session !== active || request !== navigation) continue;
      traces = data || [];
      $('trace-status').textContent = channels.length ? '' : 'Select a channel to display.';
      const t0 = performance.now();
      paint();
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
  if (currentTable && spectrum.length) drawSpectrum($('spectrum'), currentTable.columns, spectrum);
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
    if (plot && table.command === 'PSD' && table.columns.includes('F')) {
      const points = await tableRows(active, run, table, 0, 4096);
      if (tableVersion === version) {
        spectrum = points;
        drawSpectrum($('spectrum'), table.columns, points);
      }
    }
  } catch (error) {
    if (tableVersion === version) $('page-count').textContent = error.message;
  }
}

function filteredRows() {
  const text = $('row-filter').value.toLowerCase();
  return previewRows.filter(row => !text || row.some(cell => String(cell ?? '').toLowerCase().includes(text)));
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
    for (const cell of cells) row.insertCell().textContent = cell ?? 'NA';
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
  $('recall').disabled = false;
  setBusy('command');
  status('Running ' + entry.label + '…');
  writeLog('> ' + script);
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
$('recall').onclick = $('history').onchange;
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
  commands.push('PSD spectrum ' + signals(selectedChannels().map(channel => channel.label)));
  void execute(commands.join('\n'), true, 'Spectra');
};
$('hypno').onclick = () => void execute('HYPNO epoch', false, 'HYPNO');
$('run-pops').onclick = () => void execute(
  'RUN-POPS ' + signals([$('staging-channel').value]) + ' lib=s2a path=/models', false, 'RUN-POPS');

const themeControl = $('dark-theme');
const systemTheme = matchMedia('(prefers-color-scheme: dark)');
let themePreference;
try { themePreference = localStorage.getItem('luna-theme'); } catch {}

function applyTheme(theme) {
  document.documentElement.dataset.theme = theme;
  themeControl.checked = theme === 'dark';
  setPlotTheme(theme);
  if (info) {
    for (const [index, channel] of info.channels.entries())
      selections.get(channel.label).color = channelColor(index);
    rebuildSidebar(new Set(info.events.map(event => event[0])));
  }
  paint();
  if (currentTable && spectrum.length) drawSpectrum($('spectrum'), currentTable.columns, spectrum);
}

const syncTheme = () => applyTheme(themePreference === 'light' || themePreference === 'dark'
  ? themePreference : systemTheme.matches ? 'dark' : 'light');
themeControl.onchange = () => {
  themePreference = themeControl.checked ? 'dark' : 'light';
  try { localStorage.setItem('luna-theme', themePreference); } catch {}
  applyTheme(themePreference);
};
systemTheme.addEventListener('change', syncTheme);
syncTheme();
updateMemory();

fetch('./version.txt').then(response => response.ok && response.text()).then(text => {
  if (text) {
    $('version').textContent = text;
    $('sql-section').hidden = !text.includes('DuckDB-Wasm');
  }
}).catch(() => {});
controls();
