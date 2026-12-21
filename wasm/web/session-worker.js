import createLuna from './luna.js';
import { mountFolder, mountRecording } from './files.js';
import { edfSuffix } from './inputs.js';

let luna;
let recordingFiles;
let queue = Promise.resolve();
let failed = false;

function heapStats(capacity) {
  const pointer = luna.ccall('luna_session_heap_stats', 'number', [], []) >>> 0;
  const stats = new DataView(luna.HEAPU8.buffer, pointer, 12);
  const used = stats.getUint32(0, true);
  const free = stats.getUint32(4, true);
  const limit = stats.getUint32(8, true);
  return { used, capacity, limit, available: Math.max(0, limit - capacity + free) };
}

self.addEventListener('message', ({ data: { requestId, ...request } }) => {
  queue = queue.then(async () => {
    if (failed) return;
    let invokingRuntime = false;
    try {
      const started = performance.now();
      let initMs;
      if (request.op === 'open' || request.op === 'build') {
        if (luna) throw new Error('Close the current recording before opening another.');
        luna = await createLuna({
          noInitialRun: true,
          print: text => self.postMessage({ log: text }),
          printErr: text => self.postMessage({ log: text })
        });
        initMs = performance.now() - started;
      }
      if (request.op === 'build') {
        const mounted = mountFolder(luna, request.files);
        request = { op: 'build', root: mounted.root, meta: mounted.meta };
      } else if (request.op === 'open') {
        const mounted = recordingFiles = mountRecording(luna, request);
        const variables = { ...request.variables };
        if (mounted.meta) variables.vars = [variables.vars, mounted.meta].filter(Boolean).join(',');
        request = { op: 'open', id: request.id || mounted.name.replace(edfSuffix, ''), path: mounted.path,
          annotations: mounted.annotations, variables };
      }
      if (!luna) throw new Error('Open a recording first.');
      if (request.op === 'run')
        await recordingFiles.prepareModels(request.script,
          () => self.postMessage({ log: 'Loading bundled model files…' }));
      invokingRuntime = true;
      const response = JSON.parse(luna.ccall('luna_session_request', 'string', ['string'], [JSON.stringify(request)]));
      const transfers = [];
      if (request.op === 'signal' && response.value) {
        for (const trace of response.value) {
          trace.data = luna.HEAPF64.slice(trace.pointer / 8, trace.pointer / 8 + trace.length);
          transfers.push(trace.data.buffer);
          delete trace.pointer;
          delete trace.length;
        }
      }
      const ms = performance.now() - started;
      const memory = luna.HEAPU8.buffer.byteLength;
      const heap = request.op === 'open' || request.op === 'run' ? heapStats(memory) : undefined;
      self.postMessage({ requestId, ...response, ms, initMs, memory, heap }, transfers);
    } catch (error) {
      failed = invokingRuntime;
      self.postMessage({ requestId, error: error.message || String(error), fatal: failed });
    }
  });
});
