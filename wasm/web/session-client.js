export class RecordingSession {
  constructor(onLog, onHeap, onFatal) {
    this.worker = new Worker(new URL('./session-worker.js', import.meta.url), { type: 'module' });
    this.pending = new Map();
    this.serial = 0;
    const fail = message => {
      this.close(message);
      onFatal?.(message);
    };
    this.worker.onmessage = ({ data }) => {
      if (data.fatal) return fail(data.error);
      if (data.log) onLog(data.log);
      if (data.heap) onHeap?.(data.heap);
      const task = this.pending.get(data.requestId);
      if (!task) return;
      this.pending.delete(data.requestId);
      if (data.error) task.reject(new Error(data.error));
      else task.resolve(data);
    };
    this.worker.onerror = event => fail(event.message || 'Luna worker stopped.');
  }

  request(op, params = {}) {
    if (!this.worker) return Promise.reject(new Error('Recording session is closed.'));
    const id = ++this.serial;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.worker.postMessage({ ...params, requestId: id, op });
    });
  }

  close(message = 'Recording session was reset.') {
    this.worker?.terminate();
    this.worker = undefined;
    for (const task of this.pending.values()) task.reject(new Error(message));
    this.pending.clear();
  }
}
