const palettes = {
  light: {
    traces: ['#106477', '#8d3d56', '#355ca0', '#187451', '#854b16', '#653c85'],
    grid: '#dce5eb', label: '#4b6070', connector: '#b5c5d3', timeline: '#bccbd5',
    segments: ['#386685', '#81a6be'], segmentEdge: '#24475d',
    event: '#126b74', eventLabel: '#78520a', eventFill: '#b78c3340',
    mask: '#6b778a', selection: '#2d839832', selectionLine: '#106476'
  },
  dark: {
    traces: ['#7cd5df', '#f2a1af', '#a2bdff', '#86d6ac', '#efbd82', '#d4a8f1'],
    grid: '#304354', label: '#aabfcf', connector: '#687e91', timeline: '#688296',
    segments: ['#7ca8c7', '#afcada'], segmentEdge: '#243c4d',
    event: '#7cd5df', eventLabel: '#f1c77c', eventFill: '#e5ba6837',
    mask: '#a3b1cc', selection: '#7cd5df26', selectionLine: '#83d6e1'
  }
};
let colors = palettes.light;
const stageNames = ['W', 'R', 'N1', 'N2', 'N3', 'L', '?'];
const stageColors = {
  W: '#31AD52', R: '#FA1432', N1: '#00BEFA', N2: '#0050C8', N3: '#000050',
  L: '#F6F32A', '?': '#64646464'
};
export const posteriorStages = ['N1', 'N2', 'N3', 'R', 'W'];
export const posteriorChannels = posteriorStages.map(stage => 'PP_' + stage);
export const isPosterior = label => label.startsWith('PP_');
export function setPlotTheme(theme) { colors = palettes[theme]; }
export function channelColor(index, label = '') {
  if (isPosterior(label)) {
    const stage = label.split('_').at(-1);
    if (stage === 'INVALID') return colors === palettes.dark ? '#ffffff' : '#4b6070';
    if (Object.hasOwn(stageColors, stage)) return stageColors[stage];
  }
  return colors.traces[index % colors.traces.length];
}

export function clock(seconds, compact = false, precision = 0) {
  const scale = 10 ** precision;
  const ticks = Math.max(0, precision ? Math.round(seconds * scale) : Math.floor(seconds));
  const value = Math.floor(ticks / scale);
  const fraction = precision ? '.' + String(ticks % scale).padStart(precision, '0') : '';
  const part = n => String(n).padStart(2, '0');
  return (compact && value < 3600 ? '' : part(Math.floor(value / 3600)) + ':') +
    part(Math.floor(value / 60) % 60) + ':' + part(value % 60) + fraction;
}

export function clockOffset(time) {
  const parts = time?.split(/[.:]/).map(Number);
  if (parts?.length !== 3 || !parts.every(Number.isFinite)) return;
  const [hours, minutes, seconds] = parts;
  return hours * 3600 + minutes * 60 + seconds;
}

function context(canvas, height) {
  const width = Math.max(1, canvas.clientWidth);
  const ratio = window.devicePixelRatio || 1;
  if (height !== undefined) canvas.style.height = height + 'px';
  height = Math.max(1, height ?? canvas.clientHeight);
  const pw = Math.round(width * ratio), ph = Math.round(height * ratio);
  if (canvas.width !== pw || canvas.height !== ph) {
    canvas.width = pw;
    canvas.height = ph;
  }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  ctx.clearRect(0, 0, width, height);
  ctx.font = '11px system-ui';
  ctx.textBaseline = 'middle';
  return { ctx, width, height };
}

function grid(ctx, left, top, width, height, start, stop, offset) {
  ctx.strokeStyle = colors.grid;
  ctx.fillStyle = colors.label;
  const precision = stop - start <= 5 ? 2 : 0;
  const steps = width < (precision ? 480 : 395) ? 4 : 6;
  for (let i = 0; i <= steps; i++) {
    const x = left + width * i / steps;
    ctx.beginPath();
    ctx.moveTo(x, top);
    ctx.lineTo(x, top + height);
    ctx.stroke();
    ctx.textAlign = i === 0 ? 'left' : i === steps ? 'right' : 'center';
    const elapsed = start + (stop - start) * i / steps;
    const time = offset === undefined ? elapsed : (offset + elapsed) % 86400;
    ctx.fillText(clock(time, false, precision), x, top + height + 13);
  }
}

const overviewLeft = 36;
const overviewRight = 6;

function drawSelection(ctx, left, right, top, bottom) {
  const width = right - left;
  if (width < 4) {
    ctx.fillStyle = colors.selectionLine;
    ctx.fillRect((left + right) / 2 - .5, top, 1, bottom - top);
    return;
  }
  ctx.fillStyle = colors.selection;
  ctx.strokeStyle = colors.selectionLine;
  ctx.fillRect(left, top, width, bottom - top);
  ctx.strokeRect(left, top, width, bottom - top);
}

export function overviewFraction(canvas, event) {
  const bounds = canvas.getBoundingClientRect();
  return Math.max(0, Math.min(1, (event.clientX - bounds.left - overviewLeft) /
    Math.max(1, bounds.width - overviewLeft - overviewRight)));
}

export function drawOverview(canvas, info, start, stop) {
  const duration = info?.overviewDuration ?? info?.duration;
  const showSegments = info && (!info.continuous || info.segments.length > 1 || duration > info.duration);
  const coverageHeight = showSegments ? 22 : 0;
  const { ctx, width, height } = context(canvas, 77 + coverageHeight);
  if (!duration || width < 70) return;
  const plotWidth = width - overviewLeft - overviewRight;
  const x = time => overviewLeft + plotWidth * Math.max(0, Math.min(1, time / duration));
  const bottom = height - 22;
  const annotationBottom = bottom - coverageHeight;
  const stages = info.events.filter(event => event[6] >= 0).sort((a, b) => a[1] - b[1]);
  grid(ctx, overviewLeft, 5, plotWidth, bottom - 5, 0, duration, stages.length ? clockOffset(info.startTime) : undefined);
  if (stages.length) {
    const lanes = stageNames.map((name, index) => [name, index])
      .filter(([, index]) => index < 5 || stages.some(event => event[6] === index));
    const pitch = (annotationBottom - 8) / lanes.length;
    const yAt = lane => 5 + pitch * (lanes.findIndex(([, index]) => index === lane) + .5);
    ctx.fillStyle = colors.label;
    ctx.textAlign = 'left';
    lanes.forEach(([name, index]) => ctx.fillText(name, 1, yAt(index)));
    let previous;
    for (const event of stages) {
      const lane = event[6];
      const y = yAt(lane);
      if (previous && Math.abs(previous[2] - event[1]) < .001) {
        ctx.strokeStyle = colors.connector;
        ctx.beginPath();
        ctx.moveTo(x(event[1]), yAt(previous[6]));
        ctx.lineTo(x(event[1]), y);
        ctx.stroke();
      }
      ctx.fillStyle = colors.connector;
      ctx.fillRect(x(event[1]), y - 3, Math.max(1, x(event[2]) - x(event[1])), 6);
      ctx.fillStyle = stageColors[stageNames[lane]];
      ctx.fillRect(x(event[1]), y - 2, Math.max(1, x(event[2]) - x(event[1])), 4);
      previous = event;
    }
  } else {
    ctx.fillStyle = colors.timeline;
    if (!showSegments) ctx.fillRect(overviewLeft, annotationBottom / 2, plotWidth, 2);
    ctx.fillStyle = colors.event;
    for (const event of info.events)
      ctx.fillRect(x(event[1]), annotationBottom / 2 - 5, Math.max(2, x(event[2]) - x(event[1])), 12);
  }
  ctx.fillStyle = colors.mask + '38';
  for (const [, a, b, masked] of info.epochs) {
    if (masked) ctx.fillRect(x(a), 5, Math.max(1, x(b) - x(a)), bottom - 5);
  }
  drawSelection(ctx, x(start), x(stop), 5, bottom);
  if (showSegments) {
    const top = annotationBottom + 5;
    ctx.fillStyle = colors.label;
    ctx.textAlign = 'left';
    ctx.fillText('Data', 1, top + 6);
    const segments = info.continuous && !info.segments.length ? [[0, info.duration]] : info.segments;
    for (const [index, [a, b]] of segments.entries()) {
      const left = x(a), right = x(b);
      const span = right - left;
      if (span <= 0) continue;
      ctx.fillStyle = colors.segments[index % colors.segments.length];
      ctx.fillRect(left, top, span, 12);
      ctx.fillStyle = colors.segmentEdge;
      const capWidth = Math.min(1, span / 2);
      ctx.fillRect(left, top, capWidth, 12);
      ctx.fillRect(right - capWidth, top, capWidth, 12);
    }
  }
}

const timeScaleSteps = [.001, .002, .005, .01, .02, .05, .1, .2, .5, 1, 2, 5, 10, 15, 20, 30, 60, 120];

export function drawTimeScale(canvas, duration) {
  const { ctx, width } = context(canvas);
  if (duration <= 0 || width < 80) return;
  const left = 12;
  const target = duration / 6;
  const seconds = timeScaleSteps.filter(step => step <= duration).reduce((nearest, step) =>
    Math.abs(step - target) < Math.abs(nearest - target) ? step : nearest, timeScaleSteps[0]);
  if (seconds > duration) return;
  const span = seconds / duration * (width - left - 7);
  const label = seconds < 1 ? Math.round(seconds * 1000) + ' ms' :
    seconds >= 60 ? seconds / 60 + ' min' : seconds + ' s';
  ctx.fillStyle = ctx.strokeStyle = colors.label;
  ctx.textAlign = 'left';
  ctx.fillText(label, left, 7);
  ctx.beginPath();
  ctx.moveTo(left, 14.5);
  ctx.lineTo(left, 19.5);
  ctx.lineTo(left + span, 19.5);
  ctx.lineTo(left + span, 14.5);
  ctx.stroke();
}

function drawOverlayLabels(ctx, events, x, start, right, top) {
  const rowHeight = 13;
  const rowEnds = [0, 0];
  const widths = new Map();
  ctx.fillStyle = colors.eventLabel;
  ctx.textAlign = 'left';
  for (const [name, time] of [...events].sort((a, b) => a[1] - b[1])) {
    const left = x(Math.max(time, start)) + 3;
    const row = rowEnds.findIndex(end => end <= left);
    if (row < 0) continue;
    if (!widths.has(name)) widths.set(name, ctx.measureText(name).width);
    const end = left + widths.get(name);
    if (end > right) continue;
    ctx.fillText(name, left, top + (rowEnds.length - row - .5) * rowHeight);
    rowEnds[row] = end + 6;
  }
}

function traceCoverageMarks(epochs, segments, start, stop) {
  const marks = [];
  for (const [, a, b, masked] of epochs) {
    if (a >= stop) break;
    if (!masked || b <= start) continue;
    const from = Math.max(start, a), to = Math.min(stop, b);
    const previous = marks.at(-1);
    if (previous && from <= previous[1]) previous[1] = Math.max(previous[1], to);
    else marks.push([from, to, 'Masked', colors.mask]);
  }
  if (segments) {
    let coveredUntil = start;
    for (const [a, b] of segments) {
      if (b <= start) continue;
      if (a >= stop) break;
      if (a > coveredUntil) marks.push([coveredUntil, a, 'Excluded', colors.label]);
      coveredUntil = Math.max(coveredUntil, b);
    }
    if (coveredUntil < stop) marks.push([coveredUntil, stop, 'Excluded', colors.label]);
  }
  return marks;
}

const coveragePatterns = new Map();

function coveragePattern(ctx, label, color) {
  const key = label + color;
  if (!coveragePatterns.has(key)) {
    const tile = document.createElement('canvas');
    const size = label === 'Masked' ? 8 : 12;
    tile.width = tile.height = size;
    const pen = tile.getContext('2d');
    pen.strokeStyle = color + (label === 'Masked' ? '58' : '22');
    pen.beginPath();
    pen.moveTo(0, 0);
    pen.lineTo(size, size);
    if (label === 'Excluded') {
      pen.moveTo(0, size);
      pen.lineTo(size, 0);
    }
    pen.stroke();
    coveragePatterns.set(key, ctx.createPattern(tile, 'repeat'));
  }
  return coveragePatterns.get(key) ?? color + '0d';
}

export function drawTraces(canvas, traces, channels, events, start, stop, epochs = [], annotationMode = 'overlay', segments) {
  const lane = 94;
  const bodyHeight = channels.length * lane;
  const annotationNames = annotationMode === 'tracks' ? [...new Set(events.map(event => event[0]))].sort() : [];
  const trackHeight = 29;
  const left = 12;
  const trackTop = channels.length ? bodyHeight + 8 : 18;
  const axisBottom = annotationNames.length ? trackTop + annotationNames.length * trackHeight : bodyHeight;
  const axisFooter = 21;
  const canvasHeight = Math.max(channels.length ? 2 * lane + axisFooter : 70, axisBottom + axisFooter);
  const labelHeight = stop > start && channels.length && annotationMode === 'overlay' ? 26 : 0;
  const { ctx, width } = context(canvas, canvasHeight + labelHeight);
  if (stop <= start || width < 80) return;
  const plotWidth = width - left - 7;
  if (!channels.length && annotationMode !== 'tracks') return;
  const x = t => left + (t - start) / (stop - start) * plotWidth;
  if (labelHeight) drawOverlayLabels(ctx, events, x, start, left + plotWidth, 0);
  ctx.translate(0, labelHeight);
  if (channels.length) grid(ctx, left, 0, plotWidth, bodyHeight, start, stop);
  else grid(ctx, left, trackTop, plotWidth, annotationNames.length * trackHeight, start, stop);
  ctx.save();
  ctx.beginPath();
  ctx.rect(left, 0, plotWidth, bodyHeight);
  ctx.clip();
  const coverageMarks = channels.length ? traceCoverageMarks(epochs, segments, start, stop) : [];
  for (const [a, b, label, color] of coverageMarks) {
    ctx.fillStyle = coveragePattern(ctx, label, color);
    ctx.fillRect(x(a), 0, x(b) - x(a), bodyHeight);
  }
  if (annotationMode === 'overlay') for (const [, a, b, , channel, , stage] of events) {
    const from = x(Math.max(a, start)), to = x(Math.min(b, stop));
    ctx.fillStyle = stage >= 0 ? stageColors[stageNames[stage]].slice(0, 7) + '24' : colors.eventFill;
    for (const [index, item] of channels.entries()) {
      if (channel === '.' || channel === item.label)
        ctx.fillRect(from, lane * index, Math.max(2, to - from), lane);
    }
  }
  for (const [index, channel] of channels.entries()) {
    const top = index * lane;
    const middle = top + lane / 2;
    ctx.strokeStyle = colors.grid;
    ctx.beginPath();
    ctx.moveTo(left, top + lane);
    ctx.lineTo(width, top + lane);
    ctx.stroke();
    const trace = traces.find(item => item.label === channel.label);
    if (!trace?.data.length) continue;
    const values = trace.data;
    if (isPosterior(channel.label) && !trace.envelope) {
      drawPosteriorTrace(ctx, trace, channel, x, left, plotWidth, top, lane, stop);
      continue;
    }
    let low = Infinity, high = -Infinity;
    const stride = trace.envelope ? 4 : 2;
    for (let i = 0; i < values.length; i += stride) {
      low = Math.min(low, values[i + (trace.envelope ? 2 : 1)]);
      high = Math.max(high, values[i + (trace.envelope ? 3 : 1)]);
    }
    const half = (high - low) / 2 || 1;
    const center = (high + low) / 2;
    const scale = half / channel.gain;
    const y = value => middle - (value - center) / scale * (lane / 2 - 10);
    ctx.save();
    ctx.beginPath();
    ctx.rect(left, top + 1, plotWidth, lane - 2);
    ctx.clip();
    ctx.strokeStyle = channel.color;
    ctx.beginPath();
    if (trace.envelope) {
      for (let i = 0; i < values.length; i += 4) {
        const time = (values[i] + values[i + 1]) / 2;
        ctx.moveTo(x(time), y(values[i + 2]));
        ctx.lineTo(x(time), y(values[i + 3]) + .5);
      }
    } else if (values.length === 2) {
      ctx.moveTo(x(values[0]) - 1, y(values[1]));
      ctx.lineTo(x(values[0]) + 1, y(values[1]));
    } else {
      for (let i = 0; i < values.length; i += 2) {
        if (!i || values[i] - values[i - 2] > 1.5 / trace.rate) ctx.moveTo(x(values[i]), y(values[i + 1]));
        else ctx.lineTo(x(values[i]), y(values[i + 1]));
      }
    }
    ctx.stroke();
    ctx.fillStyle = channel.color;
    ctx.textAlign = 'left';
    ctx.fillText(channel.label + (channel.unit ? ' · ' + channel.unit : ''), left + 4, top + 9);
    ctx.textAlign = 'right';
    ctx.fillText('±' + Number(scale.toPrecision(3)) + ' ' + channel.unit, width - 12, top + 9);
    ctx.restore();
  }
  ctx.textAlign = 'center';
  for (const [a, b, label, color] of coverageMarks) {
    const from = x(a), to = x(b);
    ctx.fillStyle = color;
    if (to - from >= 60) ctx.fillText(label, (from + to) / 2, lane - 10);
  }
  ctx.restore();

  if (annotationNames.length) {
    const colorFor = name => {
      let hash = 0;
      for (const char of name) hash = (hash * 31 + char.charCodeAt(0)) | 0;
      return colors.traces[Math.abs(hash) % colors.traces.length];
    };
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';
    for (const [index, name] of annotationNames.entries()) {
      const y = trackTop + index * trackHeight;
      ctx.fillStyle = colors.grid;
      ctx.fillRect(left, y, plotWidth, trackHeight - 1);
      ctx.strokeStyle = colors.grid;
      ctx.beginPath();
      ctx.moveTo(left, y + trackHeight - .5);
      ctx.lineTo(width - 7, y + trackHeight - .5);
      ctx.stroke();
      ctx.fillStyle = colors.label;
      ctx.fillText(name, left + 4, y + 8, Math.max(20, plotWidth - 8));
      ctx.fillStyle = colorFor(name);
      for (const event of events) {
        if (event[0] !== name) continue;
        const from = x(Math.max(event[1], start));
        const to = x(Math.min(event[2], stop));
        if (event[1] === event[2]) ctx.fillRect(from - 1, y + 15, 2, trackHeight - 18);
        else ctx.fillRect(from, y + 16, Math.max(1, to - from), trackHeight - 19);
      }
    }
    ctx.textBaseline = 'alphabetic';
  }
}

function drawPosteriorTrace(ctx, trace, channel, x, left, width, top, lane, stop) {
  const { data, rate } = trace;
  const bottom = top + lane - 6;
  const y = p => bottom - Math.max(0, Math.min(1, p)) * (lane - 23);
  ctx.save();
  ctx.beginPath();
  ctx.rect(left, top, width, lane);
  ctx.clip();
  ctx.strokeStyle = channel.color;
  ctx.fillStyle = channel.color.slice(0, 7) + '60';
  // The 30-second exporter uses -9 for unavailable samples.
  const valid = i => Number.isFinite(data[i + 1]) && data[i + 1] > -.5;
  for (let first = 0; first < data.length;) {
    if (!valid(first)) {
      first += 2;
      continue;
    }
    let next = first + 2;
    while (next < data.length && valid(next) && data[next] - data[next - 2] <= 1.5 / rate) next += 2;
    const last = next - 2;
    const end = x(data[last] < stop ? Math.min(stop, data[last] + 1 / rate) : data[last]);
    ctx.beginPath();
    ctx.moveTo(x(data[first]), y(data[first + 1]));
    for (let i = first + 2; i < next; i += 2) ctx.lineTo(x(data[i]), y(data[i + 1]));
    ctx.lineTo(end, y(data[last + 1]));
    ctx.stroke();
    ctx.lineTo(end, bottom);
    ctx.lineTo(x(data[first]), bottom);
    ctx.fill();
    first = next;
  }
  ctx.fillStyle = colors.label;
  ctx.textAlign = 'left';
  ctx.fillText(channel.label, left + 4, top + 9);
  ctx.textAlign = 'right';
  ctx.fillText('0–1', left + width - 5, top + 9);
  ctx.restore();
}

export function drawHypnodensity(canvas, series, duration, start, stop) {
  const { ctx, width, height } = context(canvas);
  if (!duration || width < 80) return;
  const plotWidth = width - overviewLeft - overviewRight;
  const top = 19, bottom = height - 22;
  const x = time => overviewLeft + plotWidth * time / duration;
  const y = probability => bottom - Math.min(1, probability) * (bottom - top);
  grid(ctx, overviewLeft, top, plotWidth, bottom - top, 0, duration);
  ctx.textAlign = 'left';
  ctx.fillText('1', 8, top);
  ctx.fillText('0', 8, bottom);
  for (const [index, stage] of posteriorStages.entries()) {
    const legendX = overviewLeft + index * 35;
    ctx.fillStyle = stageColors[stage];
    ctx.fillRect(legendX, 4, 9, 9);
    ctx.fillStyle = colors.label;
    ctx.fillText(stage, legendX + 12, 9);
  }
  for (let first = 0; first < series.length;) {
    let next = first + 1;
    while (next < series.length && Math.abs(series[next].start - series[next - 1].stop) < 1e-6) next++;
    // Match the epoch-centered interpolation in LunaScope and leave gaps unfilled.
    const run = series.slice(first, next);
    const layers = run.map(({ start, stop, probabilities }) => {
      let sum = 0;
      return { x: x((start + stop) / 2), y: [bottom, ...probabilities.map(p => y(sum += p))] };
    });
    layers.unshift({ ...layers[0], x: x(run[0].start) });
    layers.push({ ...layers.at(-1), x: x(run.at(-1).stop) });
    for (const [index, stage] of posteriorStages.entries()) {
      ctx.beginPath();
      ctx.moveTo(layers[0].x, layers[0].y[index + 1]);
      for (const point of layers) ctx.lineTo(point.x, point.y[index + 1]);
      for (let i = layers.length - 1; i >= 0; i--) ctx.lineTo(layers[i].x, layers[i].y[index]);
      ctx.fillStyle = stageColors[stage];
      ctx.fill();
    }
    first = next;
  }
  drawSelection(ctx, x(start), x(stop), top, bottom);
}

// Sample the Turbo palette used by LunaScope for the whole-night heatmap.
const heatColors = ['#30123b', '#4666e7', '#28bbed', '#32f298', '#a4fc3b',
  '#ecd02d', '#fb8022', '#e03409', '#7a0403'];

export function makeSpectrogram(points, duration) {
  const frequencies = [...new Set(points.map(point => point[2]))].sort((a, b) => a - b);
  const frequencyIndex = new Map(frequencies.map((frequency, index) => [frequency, index]));
  const power = points.map(point => point[3]).sort((a, b) => a - b);
  const low = power[Math.floor((power.length - 1) * .02)];
  const high = Math.max(low + 1, power[Math.floor((power.length - 1) * .98)]);
  const image = document.createElement('canvas');
  const shortest = points.reduce((min, [start, stop]) => Math.min(min, stop - start), duration);
  image.width = Math.max(1, Math.min(4096, Math.ceil(duration / shortest)));
  image.height = frequencies.length;
  const ctx = image.getContext('2d');
  for (const [start, stop, frequency, db] of points) {
    const x0 = Math.round(start / duration * image.width);
    const x1 = Math.round(stop / duration * image.width);
    const fraction = Math.max(0, Math.min(1, (db - low) / (high - low)));
    ctx.fillStyle = heatColors[Math.round(fraction * (heatColors.length - 1))];
    ctx.fillRect(x0, image.height - frequencyIndex.get(frequency) - 1, Math.max(1, x1 - x0), 1);
  }
  return { image, frequencies, low, high, duration };
}

export function drawSpectrogram(canvas, data, duration, start, stop) {
  const { ctx, width, height } = context(canvas);
  if (!duration || width < 100) return;
  const plotWidth = width - overviewLeft - overviewRight;
  const top = 17, bottom = height - 22;
  const x = time => overviewLeft + plotWidth * time / duration;
  grid(ctx, overviewLeft, top, plotWidth, bottom - top, 0, duration);
  ctx.imageSmoothingEnabled = false;
  ctx.save();
  ctx.beginPath();
  ctx.rect(overviewLeft, top, plotWidth, bottom - top);
  ctx.clip();
  ctx.drawImage(data.image, overviewLeft, top, plotWidth * data.duration / duration, bottom - top);
  drawSelection(ctx, x(start), x(stop), top, bottom);
  ctx.restore();
  ctx.fillStyle = colors.label;
  ctx.textAlign = 'left';
  ctx.fillText(data.frequencies.at(-1) + ' Hz', 0, top + 7);
  ctx.fillText(data.frequencies[0], 0, bottom - 5);
  ctx.fillText(Math.round(data.low) + ' dB', overviewLeft, 7);
  const barX = overviewLeft + 49;
  heatColors.forEach((color, index) => {
    ctx.fillStyle = color;
    ctx.fillRect(barX + index * 8, 3, 8, 8);
  });
  ctx.fillStyle = colors.label;
  ctx.fillText(Math.round(data.high) + ' dB', barX + heatColors.length * 8 + 5, 7);
}

export function drawSpectrum(canvas, columns, rows, selections, alreadyDb) {
  const fi = columns.indexOf('F'), pi = columns.indexOf('PSD'), ci = columns.indexOf('CH');
  const points = rows.filter(row => Number.isFinite(row[fi]) && Number.isFinite(row[pi]) &&
    (alreadyDb || row[pi] > 0));
  const db = row => alreadyDb ? row[pi] : 10 * Math.log10(row[pi]);
  canvas.hidden = !points.length;
  if (canvas.hidden) return;
  const { ctx, width, height } = context(canvas);
  const left = 62, right = width - 15, top = 22, bottom = height - 30;
  const maxF = points.reduce((max, row) => Math.max(max, row[fi]), 1);
  const minP = Math.min(0, points.reduce((min, row) => Math.min(min, db(row)), Infinity));
  const maxP = Math.max(minP + 1, points.reduce((max, row) => Math.max(max, db(row)), -Infinity));
  const x = f => left + f / maxF * (right - left);
  const y = p => bottom - (p - minP) / (maxP - minP) * (bottom - top);
  ctx.fillStyle = colors.label;
  ctx.fillText('PSD (dB)', 7, 12);
  ctx.fillText('Frequency (Hz)', (right + left) / 2 - 38, height - 8);
  for (let i = 0; i <= 4; i++) {
    const fraction = i / 4;
    const power = minP + fraction * (maxP - minP);
    ctx.strokeStyle = colors.grid;
    ctx.beginPath(); ctx.moveTo(left, y(power)); ctx.lineTo(right, y(power)); ctx.stroke();
    ctx.fillStyle = colors.label;
    ctx.fillText(Number(power.toPrecision(3)), 7, y(power));
    ctx.fillText((fraction * maxF).toFixed(1), x(fraction * maxF) - 8, bottom + 11);
  }
  const groups = Map.groupBy ? Map.groupBy(points, row => row[ci]) : groupChannels(points, ci);
  let index = 0;
  for (const [channel, series] of groups) {
    ctx.strokeStyle = ctx.fillStyle = selections.get(channel)?.color ?? channelColor(index, channel);
    ctx.fillText(channel || '', left + index * 100, 10);
    ctx.beginPath();
    series.sort((a, b) => a[fi] - b[fi]).forEach((row, i) => {
      if (!i) ctx.moveTo(x(row[fi]), y(db(row)));
      else ctx.lineTo(x(row[fi]), y(db(row)));
    });
    ctx.stroke(); index++;
  }
}

function groupChannels(points, column) {
  const result = new Map();
  for (const row of points) {
    if (!result.has(row[column])) result.set(row[column], []);
    result.get(row[column]).push(row);
  }
  return result;
}
