import createLuna from './luna.js';
import { mountRecording } from './files.js';

let luna;
let queue = Promise.resolve();

self.addEventListener('message', ({ data: { requestId, ...request } }) => {
  queue = queue.then(async () => {
    try {
      const started = performance.now();
      let initMs;
      if (request.op === 'open') {
        if (luna) throw new Error('Close the current recording before opening another.');
        luna = await createLuna({
          noInitialRun: true,
          print: text => self.postMessage({ log: text }),
          printErr: text => self.postMessage({ log: text })
        });
        initMs = performance.now() - started;
        const mounted = mountRecording(luna, request);
        request = { op: 'open', id: mounted.name.slice(0, -4), path: mounted.path, annotations: mounted.annotations };
      }
      if (!luna) throw new Error('Open a recording first.');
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
      self.postMessage({ requestId, ...response, ms: performance.now() - started,
        initMs, memory: luna.HEAPU8.buffer.byteLength }, transfers);
    } catch (error) {
      self.postMessage({ requestId, error: error.message || String(error) });
    }
  });
});
