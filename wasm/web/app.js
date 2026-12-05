import { annotationSuffix, edfSuffix } from './inputs.js';
import { resultDatabase } from './sql.js';

const get = id => document.getElementById(id);
const recording = get('recording');
const annotations = get('annotations');
const models = get('models');
const script = get('script');
const status = get('status');
const log = get('log');
const tables = get('tables');
const preview = get('preview');
const previewNote = get('preview-note');
const decoder = new TextDecoder();
const headerDecoder = new TextDecoder('iso-8859-1');
const previewBytes = 512 * 1024;
const previewRows = 200;

let worker;
let results = [];
let previewRequest = 0;

fetch('./version.txt').then(response => {
  if (!response.ok) throw new Error('Build information unavailable.');
  return response.text();
}).then(version => {
  get('version').textContent = version;
  get('sql-section').hidden = !version.includes('DuckDB-Wasm');
}).catch(error => {
  get('version').textContent = error.message;
});

const dropZone = get('file-drop');
const fileMessage = get('file-message');
const hasFiles = event => event.dataTransfer?.types.includes('Files');

for (const eventName of ['dragover', 'drop']) {
  document.addEventListener(eventName, event => {
    if (hasFiles(event)) event.preventDefault();
  });
}
dropZone.addEventListener('dragover', event => {
  if (!hasFiles(event)) return;
  event.preventDefault();
  event.dataTransfer.dropEffect = worker ? 'none' : 'copy';
  dropZone.classList.toggle('dragging', !worker);
});
dropZone.addEventListener('dragleave', event => {
  if (!dropZone.contains(event.relatedTarget)) dropZone.classList.remove('dragging');
});
dropZone.addEventListener('drop', event => {
  if (!hasFiles(event)) return;
  event.preventDefault();
  dropZone.classList.remove('dragging');
  if (worker) return;
  const files = [...event.dataTransfer.files];
  const edfs = files.filter(file => edfSuffix.test(file.name));
  const annots = files.filter(file => annotationSuffix.test(file.name));
  if (edfs.length > 1 || edfs.length + annots.length !== files.length || files.length === 0) {
    fileMessage.textContent = 'Drop one EDF and supported annotation files.';
    return;
  }
  const select = (input, chosen) => {
    const transfer = new DataTransfer();
    chosen.forEach(file => transfer.items.add(file));
    input.files = transfer.files;
  };
  if (edfs.length) select(recording, edfs);
  select(annotations, annots);
  if (edfs.length) recording.dispatchEvent(new Event('change'));
  fileMessage.textContent = annots.length ? annots.map(file => file.name).join(', ') : '';
});

annotations.addEventListener('change', () => { fileMessage.textContent = ''; });

recording.addEventListener('change', async () => {
  const file = recording.files[0];
  const metadata = get('metadata');
  metadata.textContent = '';
  if (!file) return;
  try {
    const header = headerDecoder.decode(await file.slice(0, 256).arrayBuffer());
    if (recording.files[0] !== file) return;
    const field = (offset, width) => header.slice(offset, offset + width).trim();
    const channels = Number(field(252, 4));
    const records = Number(field(236, 8));
    const seconds = Number(field(244, 8));
    const size = (file.size / 2 ** 20).toFixed(2) + ' MiB';
    if (header.length < 256 || !Number.isInteger(channels) || channels < 1 ||
        !Number.isInteger(records) || records < -1 || !Number.isFinite(seconds) || seconds <= 0) {
      metadata.textContent = size + ' · EDF header unavailable';
      return;
    }
    const format = field(192, 44).slice(0, 5);
    const duration = records >= 0 ? (records * seconds).toLocaleString() + ' s of samples' : 'Duration unknown';
    metadata.textContent = [format.startsWith('EDF+') ? format : 'EDF', size,
      channels + ' header channels', duration].join(' · ');
  } catch {
    if (recording.files[0] === file) metadata.textContent = 'Could not read the EDF header.';
  }
});

function setRunning(active) {
  for (const input of [recording, annotations, models, script, get('run')]) input.disabled = active;
  get('cancel').disabled = !active;
}

function stop(message) {
  worker?.terminate();
  worker = undefined;
  setRunning(false);
  status.textContent = message;
}

function appendLog(lines) {
  const extra = lines.map(({ stream, text }) => (stream === 'stderr' ? '[stderr] ' : '') + text).join('\n');
  const combined = log.textContent + extra + '\n';
  log.textContent = combined.length > 150000 ? '… earlier output omitted …\n' + combined.slice(-150000) : combined;
  log.scrollTop = log.scrollHeight;
}

function displayFiles(files) {
  results = files;
  tables.replaceChildren(...files.map((file, index) => new Option(file.name.replace(/^tables\//, ''), index)));
  tables.disabled = get('download').disabled = files.length === 0;
  resultDatabase.setFiles(files);
  showPreview();
}

async function readPreview(file) {
  if (!file.name.endsWith('.gz')) {
    return { text: decoder.decode(file.bytes.subarray(0, previewBytes)), clipped: file.bytes.length > previewBytes };
  }
  const reader = new Blob([file.bytes]).stream().pipeThrough(new DecompressionStream('gzip')).getReader();
  const textDecoder = new TextDecoder();
  let text = '';
  let left = previewBytes;
  try {
    while (left > 0) {
      const { value, done } = await reader.read();
      if (done) return { text: text + textDecoder.decode(), clipped: false };
      const fragment = value.subarray(0, left);
      text += textDecoder.decode(fragment, { stream: true });
      left -= fragment.length;
    }
    return { text, clipped: true };
  } finally {
    await reader.cancel();
  }
}

async function showPreview() {
  const start = performance.now();
  const request = ++previewRequest;
  preview.replaceChildren();
  previewNote.textContent = '';
  const file = results[tables.value];
  if (!file) return;
  if (!/\.(txt|tsv)(\.gz)?$/i.test(file.name)) {
    previewNote.textContent = 'Download this file to open it.';
    return;
  }
  try {
    const { text, clipped } = await readPreview(file);
    if (request !== previewRequest) return;
    const lines = text.split(/\r?\n/);
    if (clipped || lines.at(-1) === '') lines.pop();
    const table = document.createElement('table');
    lines.slice(0, previewRows + 1).forEach((line, index) => {
      const row = table.insertRow();
      for (const value of line.split('\t')) {
        const cell = document.createElement(index === 0 ? 'th' : 'td');
        if (index === 0) cell.scope = 'col';
        cell.textContent = value;
        row.append(cell);
      }
    });
    preview.append(table);
    performance.clearMeasures('luna-preview');
    performance.measure('luna-preview', { start, end: performance.now() });
    if (clipped || lines.length > previewRows + 1) {
      previewNote.textContent = 'Showing up to ' + previewRows + ' rows. Download the file for full results.';
    }
  } catch (error) {
    if (request === previewRequest) previewNote.textContent = 'Preview unavailable. Download the file to open it.';
  }
}

tables.addEventListener('change', showPreview);
get('download').addEventListener('click', () => {
  const file = results[tables.value];
  if (!file) return;
  const url = URL.createObjectURL(new Blob([file.bytes], { type: 'application/octet-stream' }));
  const link = document.createElement('a');
  link.href = url;
  link.download = file.name.split('/').at(-1);
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});

get('analysis').addEventListener('submit', event => {
  event.preventDefault();
  if (worker || !recording.files[0]) return;
  displayFiles([]);
  log.textContent = '';
  setRunning(true);
  status.textContent = 'Loading Luna…';
  const started = performance.now();
  try {
    const run = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
    worker = run;
    run.addEventListener('message', ({ data }) => {
      if (worker !== run) return;
      if (data.type === 'log') appendLog(data.lines);
      if (data.type === 'running') status.textContent = 'Analyzing…';
      if (data.type === 'error') stop('Error: ' + data.message);
      if (data.type === 'done') {
        const elapsed = ((performance.now() - started) / 1000).toFixed(2) + ' s';
        if (data.exitCode === 0) {
          displayFiles(data.files);
          stop((data.files.length ? 'Finished' : 'Finished · No result files') + ' · ' + elapsed);
        } else {
          stop('Failed (exit ' + data.exitCode + ') · ' + elapsed);
        }
      }
    });
    run.addEventListener('error', event => {
      if (worker === run) stop('Error: ' + (event.message || 'Could not start the Luna worker.'));
    });
    run.postMessage({
      recording: recording.files[0], annotations: [...annotations.files], models: [...models.files], script: script.value
    });
  } catch (error) {
    stop('Error: ' + error.message);
  }
});

get('cancel').addEventListener('click', () => stop('Cancelled'));
