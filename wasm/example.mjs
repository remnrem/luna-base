// Build-time preparation for the two checksum-pinned Sleep-EDF files.
import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const [cache, output] = process.argv.slice(2);
const source = readFileSync(join(cache, 'SC4001E0-PSG.edf'));
const marks = readFileSync(join(cache, 'SC4001EC-Hypnogram.edf'));
const first = 30300;
const last = 33000;
const secondsPerRecord = 30;
const headerBytes = 2048;
const recordBytes = 18240;
const header = Buffer.from(source.subarray(0, headerBytes));
const put = (offset, width, value) => header.write(String(value).padEnd(width), offset, width, 'ascii');
put(168, 8, '25.04.89');
put(176, 8, '00.38.00');
put(236, 8, (last - first) / secondsPerRecord);
writeFileSync(join(output, 'sleep-example.edf'), Buffer.concat([
  header, source.subarray(headerBytes + first / secondsPerRecord * recordBytes,
    headerBytes + last / secondsPerRecord * recordBytes)
]));

const stage = { W: 'W', R: 'R', 1: 'N1', 2: 'N2', 3: 'N3', 4: 'N4', M: 'Movement', '?': 'Unscored' };
const annotations = [];
for (const tal of marks.subarray(512).toString('ascii').split('\0')) {
  const [times, ...labels] = tal.split('\x14');
  const [onset, duration] = times.split('\x15').map(Number);
  if (!Number.isFinite(onset) || !Number.isFinite(duration) || duration <= 0) continue;
  const start = Math.max(first, onset);
  const stop = Math.min(last, onset + duration);
  if (stop <= start) continue;
  for (const label of labels.filter(Boolean)) {
    annotations.push([stage[label.replace(/^Sleep stage /, '')] || label, '.', '.', start - first, stop - first, '.'].join('\t'));
  }
}
writeFileSync(join(output, 'sleep-example.annot'), annotations.join('\n') + '\n');
