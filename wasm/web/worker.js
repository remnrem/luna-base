import createLuna from './luna.js';
import { mountRecording } from './files.js';

function collectFiles(fs, directory, root = directory) {
  return fs.readdir(directory).filter(name => name !== '.' && name !== '..').sort()
    .flatMap(name => {
      const path = directory + '/' + name;
      const { mode } = fs.lstat(path);
      if (fs.isDir(mode)) return collectFiles(fs, path, root);
      if (!fs.isFile(mode)) return [];
      return [{ name: path.slice(root.length + 1), bytes: fs.readFile(path) }];
    });
}

self.addEventListener('message', async ({ data: { recording, annotations = [], models = [], script, profile = false } }) => {
  let lines = [];
  function flushLog() {
    if (lines.length) self.postMessage({ type: 'log', lines });
    lines = [];
  }
  function log(stream, text) {
    lines.push({ stream, text });
    if (lines.length >= 16) flushLog();
  }

  try {
    if (!script?.trim() || script.includes('\0')) throw new Error('Enter a Luna command.');

    const start = performance.now();
    const luna = await createLuna({
      noInitialRun: true,
      thisProgram: 'luna',
      preRun: profile ? [module => { module.ENV.LUNA_PROFILE_EDF = '1'; }] : [],
      print: text => log('stdout', text),
      printErr: text => log('stderr', text)
    });
    const initMs = performance.now() - start;
    const initialMemory = luna.HEAPU8.buffer.byteLength;
    const mountStart = performance.now();
    const { FS } = luna;
    const mounted = mountRecording(luna, { recording, annotations, models });
    FS.symlink(mounted.path, mounted.name);
    await mounted.prepareModels(script, () => {
      log('stdout', 'Loading the bundled s2a model files…');
      flushLog();
    });

    const mountMs = performance.now() - mountStart;
    const args = [mounted.name, '-t', '/output/tables'];
    if (mounted.annotations.length) {
      args.push('annot-file=' + mounted.annotations.join(','));
    }
    args.push('-s', script + '\n');

    self.postMessage({ type: 'running' });
    const analysisStart = performance.now();
    const exitCode = luna.callMain(args);
    const analysisMs = performance.now() - analysisStart;
    flushLog();
    const files = exitCode === 0 ? collectFiles(FS, '/output') : [];
    const finalMemory = luna.HEAPU8.buffer.byteLength;
    self.postMessage({
      type: 'done', exitCode, files, initMs, mountMs, analysisMs, initialMemory, finalMemory
    }, files.map(file => file.bytes.buffer));
  } catch (error) {
    flushLog();
    self.postMessage({ type: 'error', message: error.message ?? String(error), stack: error.stack });
  }
}, { once: true });
