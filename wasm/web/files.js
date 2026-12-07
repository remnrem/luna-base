import { annotationSuffix, edfSuffix } from './inputs.js';
import { bundledModels } from './models.js';

function annotationName(file, index) {
  const suffix = file.name.match(annotationSuffix)?.[0];
  if (!suffix) throw new Error('Unsupported annotation format: ' + file.name);
  return 'annotations-' + (index + 1) + suffix.toLowerCase();
}

function bufferRecording(fs, path) {
  const { node } = fs.lookupPath(path);
  const operations = node.stream_ops;
  const block = new Uint8Array(256 * 1024);
  let blockStart = -1;
  let blockLength = 0;

  // An EDF may contain tens of thousands of short records. Read a block from
  // WORKERFS once, then reuse it for successive stdio reads in that block.
  node.stream_ops = {
    ...operations,
    read(stream, target, offset, length, position) {
      const start = position - position % block.length;
      const from = position - start;
      if (from + length > block.length) return operations.read(stream, target, offset, length, position);
      if (blockStart !== start) {
        blockLength = operations.read(stream, block, 0, block.length, start);
        blockStart = start;
      }
      const available = Math.max(0, Math.min(length, blockLength - from));
      target.set(block.subarray(from, from + available), offset);
      return available;
    }
  };
}

export function mountRecording(luna, { recording, annotations = [], models = [] }) {
  if (!recording || !edfSuffix.test(recording.name)) throw new Error('Select an .edf recording.');
  const { FS, WORKERFS } = luna;
  FS.mkdir('/input');
  FS.mkdir('/models');
  FS.mkdir('/output');
  FS.mkdir('/output/tables');
  FS.mkdir('/output/files');

  // Keep the recording's basename for Luna's individual ID. WORKERFS uses
  // the File backing store and reads slices as the CLI requests records.
  const name = recording.name.replace(/[/\\\t\r\n]/g, '_');
  const annotationBlobs = annotations.map((file, index) => ({
    name: annotationName(file, index),
    data: file
  }));
  FS.mount(WORKERFS, {
    blobs: [{ name, data: recording }, ...annotationBlobs]
  }, '/input');
  const modelNames = new Set();
  const modelBlobs = models.map(file => {
    if (!file.name || /^\.{1,2}$|[/\\\x00-\x1f]/.test(file.name) || modelNames.has(file.name)) {
      throw new Error('Invalid or duplicate model filename: ' + file.name);
    }
    modelNames.add(file.name);
    return { name: file.name, data: file };
  });
  if (modelBlobs.length) FS.mount(WORKERFS, { blobs: modelBlobs }, '/models');
  bufferRecording(FS, '/input/' + name);
  FS.chdir('/output/files');
  async function prepareModels(script, onLoading) {
    const usesS2a = !modelNames.has('s2a.mod') && script.split(/[&\n]/).some(command => {
      const parts = command.trim().match(/^(RUN-POPS|POPS)(?=\s|$)(.*)$/i);
      if (!parts) return false;
      const lib = parts[2].match(/(?:^|\s)lib=(?:"([^"]*)"|'([^']*)'|([^\s]+))/i);
      return lib ? (lib[1] ?? lib[2] ?? lib[3]) === 's2a' : parts[1].toUpperCase() === 'RUN-POPS';
    });
    const needed = bundledModels.filter(name => !modelNames.has(name) &&
      (name.startsWith('s2a.') ? usesS2a : script.includes('/models/' + name)));
    if (!needed.length) return;
    onLoading?.();
    const blobs = await Promise.all(needed.map(async name => {
      const response = await fetch('./models/' + encodeURIComponent(name));
      if (!response.ok) throw new Error('Could not load bundled model ' + name + ' (HTTP ' + response.status + ').');
      return { name, data: await response.blob() };
    }));
    if (modelBlobs.length) FS.unmount('/models');
    FS.mount(WORKERFS, { blobs: [...modelBlobs, ...blobs] }, '/models');
    modelBlobs.push(...blobs);
    for (const { name } of blobs) modelNames.add(name);
  }
  return { name, path: '/input/' + name, annotations: annotationBlobs.map(blob => '/input/' + blob.name),
    prepareModels };
}
