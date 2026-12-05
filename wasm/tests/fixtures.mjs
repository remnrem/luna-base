import { writeFileSync, closeSync, openSync, writeSync } from 'node:fs';

const TAU = 2 * Math.PI;

export function makeEdf(path, { seconds = 360, rates = [128, 64], plus = true, sparse = false } = {}) {
  const samples = plus ? [...rates, 64] : rates;
  const count = samples.length;
  const text = (value, width) => String(value).padEnd(width);
  const groups = (fn, width) => samples.map((rate, channel) => text(fn(rate, channel), width)).join('');
  const annotation = channel => plus && channel === count - 1;
  const base = [
    [0, 8], ['X X X X', 80], ['Startdate 01-JAN-2024 X X X', 80],
    ['01.01.24', 8], ['22.00.00', 8], [256 + count * 256, 8],
    [plus ? 'EDF+C' : '', 44], [seconds, 8], [1, 8], [count, 4]
  ];
  const header = Buffer.from(base.map(([value, width]) => text(value, width)).join('') +
    groups((rate, ch) => annotation(ch) ? 'EDF Annotations' : ['C3', 'C4'][ch] ?? 'EEG' + (ch + 1), 16) +
    groups(() => '', 80) + groups((rate, ch) => annotation(ch) ? '' : 'uV', 8) +
    groups(() => -32768, 8) + groups(() => 32767, 8) +
    groups(() => -32768, 8) + groups(() => 32767, 8) +
    groups(() => '', 80) + groups(rate => rate, 8) + groups(() => '', 32));
  const recordSize = 2 * samples.reduce((sum, rate) => sum + rate, 0);
  const pattern = Array.from({ length: sparse ? 1 : 60 }, (_, second) => {
    const record = Buffer.alloc(recordSize);
    let offset = 0;
    for (const [channel, rate] of rates.entries()) {
      for (let i = 0; i < rate; i++) {
        const t = second + i / rate;
        const spindle = 90 * Math.exp(-((((t % 15) - 4.2) / 0.38) ** 2));
        const slow = 105 * Math.exp(-((((t % 12) - 8) / 1.5) ** 2));
        const signal = (10 + slow) * Math.sin(TAU * t) +
          (4 + spindle) * Math.sin(TAU * 13.5 * t) +
          13 * Math.sin(TAU * (8 + channel) * t) + 2 * Math.sin(TAU * 19.17 * t);
        record.writeInt16LE(Math.round(signal), offset);
        offset += 2;
      }
    }
    return record;
  });
  const fd = openSync(path, 'w');
  try {
    writeSync(fd, header);
    if (sparse) {
      for (let second = seconds - 30; second < seconds; second++) {
        writeSync(fd, pattern[0], 0, recordSize, header.length + second * recordSize);
      }
      return;
    }
    const block = Buffer.alloc(60 * recordSize);
    for (let second = 0; second < seconds; second += 60) {
      const records = Math.min(60, seconds - second);
      for (let index = 0; index < records; index++) {
        pattern[index].copy(block, index * recordSize);
        if (plus) {
          const time = second + index;
          const event = time === 45 ? '+45\x150.5\x14Embedded\x14\0' : '';
          block.write('+' + time + '\x14\x14\0' + event,
            (index + 1) * recordSize - 128, 128, 'ascii');
        }
      }
      writeSync(fd, block.subarray(0, records * recordSize));
    }
  } finally {
    closeSync(fd);
  }
}

export function makeAnnotations(path) {
  writeFileSync(path, [
    'N2\t.\t.\t0\t120\t.',
    'N3\t.\t.\t120\t180\t.',
    'N2\t.\t.\t180\t300\t.',
    'W\t.\t.\t300\t360\t.',
    'External\t.\tC3\t82.125\t84.75\t.',
    ''
  ].join('\n'));
}
