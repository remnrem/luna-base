const palettes = {
  light: {
    traces: ['#106477', '#8d3d56', '#355ca0', '#187451', '#854b16', '#653c85'],
    stages: ['#9a6715', '#963a67', '#357b80', '#37699a', '#374682'],
    grid: '#dce5eb', label: '#4b6070', connector: '#b5c5d3', timeline: '#bccbd5',
    event: '#126b74', eventLabel: '#78520a', eventFill: '#b78c3340',
    mask: '#6b778a', selection: '#2d839832', selectionLine: '#106476'
  },
  dark: {
    traces: ['#7cd5df', '#f2a1af', '#a2bdff', '#86d6ac', '#efbd82', '#d4a8f1'],
    stages: ['#e5ba68', '#e692b7', '#7bc3bd', '#749fda', '#a49df0'],
    grid: '#304354', label: '#aabfcf', connector: '#687e91', timeline: '#688296',
    event: '#7cd5df', eventLabel: '#f1c77c', eventFill: '#e5ba6837',
    mask: '#a3b1cc', selection: '#7cd5df26', selectionLine: '#83d6e1'
  }
};
let colors = palettes.light;
const stageNames = ['W', 'REM', 'N1', 'N2', 'N3'];
export function setPlotTheme(theme) { colors = palettes[theme]; }
export const channelColor = index => colors.traces[index % colors.traces.length];

export function clock(seconds, compact = false) {
  const value = Math.max(0, Math.floor(seconds));
  const part = n => String(n).padStart(2, '0');
  return (compact && value < 3600 ? '' : part(Math.floor(value / 3600)) + ':') +
    part(Math.floor(value / 60) % 60) + ':' + part(value % 60);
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

function grid(ctx, left, top, width, height, start, stop) {
  ctx.strokeStyle = colors.grid;
  ctx.fillStyle = colors.label;
  const steps = width < 395 ? 4 : 6;
  for (let i = 0; i <= steps; i++) {
    const x = left + width * i / steps;
    ctx.beginPath();
    ctx.moveTo(x, top);
    ctx.lineTo(x, top + height);
    ctx.stroke();
    ctx.textAlign = i === 0 ? 'left' : i === steps ? 'right' : 'center';
    ctx.fillText(clock(start + (stop - start) * i / steps), x, top + height + 13);
  }
}

const overviewLeft = 36;
const overviewRight = 6;
export function overviewFraction(canvas, event) {
  const bounds = canvas.getBoundingClientRect();
  return Math.max(0, Math.min(1, (event.clientX - bounds.left - overviewLeft) /
    Math.max(1, bounds.width - overviewLeft - overviewRight)));
}

export function drawOverview(canvas, info, start, stop) {
  const { ctx, width, height } = context(canvas);
  if (!info || !info.duration || width < 70) return;
  const plotWidth = width - overviewLeft - overviewRight;
  const x = time => overviewLeft + plotWidth * Math.max(0, Math.min(1, time / info.duration));
  const bottom = height - 22;
  grid(ctx, overviewLeft, 5, plotWidth, bottom - 5, 0, info.duration);
  const stages = info.events.filter(event => event[6] >= 0).sort((a, b) => a[1] - b[1]);
  if (stages.length) {
    const pitch = (bottom - 8) / 5;
    ctx.fillStyle = colors.label;
    ctx.textAlign = 'left';
    stageNames.forEach((name, index) => ctx.fillText(name, 1, 5 + pitch * (index + .5)));
    let previous;
    for (const event of stages) {
      const lane = event[6];
      const y = 5 + pitch * (lane + .5);
      if (previous && Math.abs(previous[2] - event[1]) < .001) {
        ctx.strokeStyle = colors.connector;
        ctx.beginPath();
        ctx.moveTo(x(event[1]), 5 + pitch * (previous[6] + .5));
        ctx.lineTo(x(event[1]), y);
        ctx.stroke();
      }
      ctx.fillStyle = colors.stages[lane];
      ctx.fillRect(x(event[1]), y - 2, Math.max(1, x(event[2]) - x(event[1])), 4);
      previous = event;
    }
  } else {
    ctx.fillStyle = colors.timeline;
    if (info.continuous) ctx.fillRect(overviewLeft, bottom / 2, plotWidth, 2);
    else for (const [a, b] of info.segments) ctx.fillRect(x(a), bottom / 2, Math.max(1, x(b) - x(a)), 2);
    ctx.fillStyle = colors.event;
    for (const event of info.events) ctx.fillRect(x(event[1]), bottom / 2 - 5, Math.max(2, x(event[2]) - x(event[1])), 12);
  }
  ctx.fillStyle = colors.mask + '38';
  for (const [, a, b, masked] of info.epochs) {
    if (masked) ctx.fillRect(x(a), 5, Math.max(1, x(b) - x(a)), bottom - 5);
  }
  ctx.fillStyle = colors.selection;
  ctx.strokeStyle = colors.selectionLine;
  ctx.fillRect(x(start), 5, Math.max(2, x(stop) - x(start)), bottom - 5);
  ctx.strokeRect(x(start), 5, Math.max(2, x(stop) - x(start)), bottom - 5);
}

export function drawTraces(canvas, traces, channels, events, start, stop, epochs = []) {
  const lane = 94;
  const bodyHeight = Math.max(2, channels.length) * lane;
  const { ctx, width } = context(canvas, bodyHeight + 28);
  if (!channels.length || stop <= start || width < 80) return;
  const left = 12, plotWidth = width - left - 7;
  const x = t => left + (t - start) / (stop - start) * plotWidth;
  grid(ctx, left, 0, plotWidth, bodyHeight, start, stop);
  ctx.save();
  ctx.beginPath();
  ctx.rect(left, 0, plotWidth, bodyHeight);
  ctx.clip();
  ctx.fillStyle = colors.mask + '16';
  for (const [, a, b, masked] of epochs) {
    if (masked && a < stop && b > start) ctx.fillRect(x(a), 0, x(b) - x(a), bodyHeight);
  }
  for (const [name, a, b, , channel, , stage] of events) {
    const from = x(Math.max(a, start)), to = x(Math.min(b, stop));
    ctx.fillStyle = stage >= 0 ? colors.stages[stage] + '24' : colors.eventFill;
    for (const [index, item] of channels.entries()) {
      if (channel === '.' || channel === item.label)
        ctx.fillRect(from, lane * index, Math.max(2, to - from), lane);
    }
    ctx.fillStyle = colors.eventLabel;
    ctx.textAlign = 'left';
    ctx.fillText(name, from + 3, 8);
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
  ctx.restore();
}

export function drawSpectrum(canvas, columns, rows) {
  const fi = columns.indexOf('F'), pi = columns.indexOf('PSD'), ci = columns.indexOf('CH');
  const points = rows.filter(row => typeof row[fi] === 'number' && typeof row[pi] === 'number');
  canvas.hidden = !points.length;
  if (canvas.hidden) return;
  const { ctx, width, height } = context(canvas);
  const left = 62, right = width - 15, top = 22, bottom = height - 30;
  const maxF = points.reduce((max, row) => Math.max(max, row[fi]), 1);
  const maxP = points.reduce((max, row) => Math.max(max, row[pi]), 0) || 1;
  const x = f => left + f / maxF * (right - left);
  const y = p => bottom - p / maxP * (bottom - top);
  ctx.fillStyle = colors.label;
  ctx.fillText('PSD', 7, 12);
  ctx.fillText('Frequency (Hz)', (right + left) / 2 - 38, height - 8);
  for (let i = 0; i <= 4; i++) {
    const fraction = i / 4;
    ctx.strokeStyle = colors.grid;
    ctx.beginPath(); ctx.moveTo(left, y(fraction * maxP)); ctx.lineTo(right, y(fraction * maxP)); ctx.stroke();
    ctx.fillStyle = colors.label;
    ctx.fillText(Number((fraction * maxP).toPrecision(3)), 7, y(fraction * maxP));
    ctx.fillText((fraction * maxF).toFixed(1), x(fraction * maxF) - 8, bottom + 11);
  }
  const groups = Map.groupBy ? Map.groupBy(points, row => row[ci]) : groupChannels(points, ci);
  let index = 0;
  for (const [channel, series] of groups) {
    ctx.strokeStyle = ctx.fillStyle = channelColor(index);
    ctx.fillText(channel || '', left + index * 100, 10);
    ctx.beginPath();
    series.sort((a, b) => a[fi] - b[fi]).forEach((row, i) => {
      if (!i) ctx.moveTo(x(row[fi]), y(row[pi]));
      else ctx.lineTo(x(row[fi]), y(row[pi]));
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
