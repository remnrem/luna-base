const byId = id => document.getElementById(id);
const load = byId('load-sql');
const download = byId('download-query');
const form = byId('sql-form');
const run = byId('run-sql');
const query = byId('query');
const status = byId('sql-status');
const tableList = byId('sql-tables');
const preview = byId('sql-preview');
const transpose = byId('sql-transpose');
const previewLimit = 200;
let session;

const identifier = name => '"' + name.replaceAll('"', '""') + '"';

async function tableBytes(file) {
  if (!file.name.endsWith('.gz')) return file.bytes.slice();
  const stream = new Blob([file.bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}

// Arrow result -> { names, rows } of display strings (null kept as null), capped at the preview limit.
function readResult(result) {
  const names = result.schema.fields.map(field => field.name);
  const columns = names.map((_, index) => result.getChildAt(index));
  const rows = [];
  for (let index = 0; index < Math.min(result.numRows, previewLimit); index++) {
    rows.push(columns.map(column => { const value = column.get(index); return value === null ? null : String(value); }));
  }
  return { names, rows };
}

const headerCell = (text, scope) => {
  const cell = document.createElement('th');
  cell.scope = scope;
  cell.textContent = text;
  return cell;
};

// Transposed is a view only: one row per column, one column per result row.
function renderTable({ names, rows }) {
  const table = document.createElement('table');
  const header = table.createTHead().insertRow();
  const body = table.createTBody();
  const text = value => value === null ? 'NULL' : value;
  if (transpose?.checked) {
    table.className = 'transposed';
    header.append(headerCell('column', 'col'), ...rows.map((_, index) => headerCell(String(index + 1), 'col')));
    for (const [column, name] of names.entries()) {
      const row = body.insertRow();
      row.append(headerCell(name, 'row'));
      for (const values of rows) row.insertCell().textContent = text(values[column]);
    }
  } else {
    header.append(...names.map(name => headerCell(name, 'col')));
    for (const values of rows) {
      const row = body.insertRow();
      for (const value of values) row.insertCell().textContent = text(value);
    }
  }
  preview.replaceChildren(table);
}

function toCsv({ names, rows }) {
  const escaped = value => /[",\r\n]/.test(value) ? '"' + value.replaceAll('"', '""') + '"' : value;
  return [names, ...rows.map(row => row.map(value => value ?? ''))]
    .map(row => row.map(escaped).join(',')).join('\r\n') + '\r\n';
}

function setSource(files, read) {
  const previous = session;
  session = { files, read };
  if (previous?.db) void previous.db.terminate();
  load.disabled = files.length === 0;
  download.disabled = true;
  form.hidden = true;
  run.disabled = false;
  tableList.textContent = preview.textContent = status.textContent = '';
}

transpose?.addEventListener('change', () => { if (session?.result) renderTable(session.result); });

export const resultDatabase = {
  setFiles(files) {
    setSource(files.filter(file => /^tables\/.+\.txt(?:\.gz)?$/.test(file.name)), tableBytes);
  },
  setTables: setSource
};

load.addEventListener('click', async () => {
  const active = session;
  if (!active?.files.length) return;
  load.disabled = true;
  status.textContent = 'Loading result tables…';
  try {
    const { AsyncDuckDB, DuckDBAccessMode, VoidLogger } = await import('./duckdb/duckdb.mjs');
    if (session !== active) return;
    const worker = new Worker(new URL('./duckdb/duckdb-browser-eh.worker.js', import.meta.url));
    const db = active.db = new AsyncDuckDB(new VoidLogger(), worker);
    await db.instantiate(new URL('./duckdb/duckdb-eh.wasm', import.meta.url).href);
    await db.open({ accessMode: DuckDBAccessMode.READ_WRITE, maximumThreads: 1 });
    const connection = active.connection = await db.connect();
    await connection.query('SET autoload_known_extensions = false');
    await connection.query('SET autoinstall_known_extensions = false');

    const names = [];
    for (const file of active.files) {
      const stem = file.name.split('/').at(-1).replace(/\.txt(?:\.gz)?$/, '');
      let name = stem;
      for (let suffix = 2; names.some(used => used.toLowerCase() === name.toLowerCase()); suffix++) {
        name = stem + '_' + suffix;
      }
      const registered = 'result-' + names.length + '.tsv';
      await db.registerFileBuffer(registered, await active.read(file));
      await connection.query(
        "CREATE TABLE " + identifier(name) + " AS SELECT * FROM read_csv('" + registered +
        "', header=true, delim='\t', nullstr='NA', sample_size=-1, types={'ID':'VARCHAR'}" +
        (file.quoted ? ')' : ", quote='', escape='')")
      );
      await db.dropFile(registered);
      names.push(name);
    }

    await connection.query('SET enable_external_access = false');
    if (session !== active) return;
    const defaultTable = names.find(name => name.startsWith('PSD_B_')) || names[0];
    query.value = 'SELECT * FROM ' + identifier(defaultTable);
    tableList.textContent = 'Tables: ' + names.map(identifier).join(', ');
    status.textContent = 'Ready';
    form.hidden = false;
  } catch (error) {
    if (session !== active) return;
    if (active.db) void active.db.terminate();
    status.textContent = error.message || String(error) || 'DuckDB could not load or export the result tables.';
    load.disabled = false;
  }
});

form.addEventListener('submit', async event => {
  event.preventDefault();
  const active = session;
  run.disabled = true;
  download.disabled = true;
  preview.replaceChildren();
  active.result = undefined;
  status.textContent = 'Running query…';
  try {
    const sql = query.value.trim().replace(/;$/, '');
    const statement = await active.connection.prepare('SELECT * FROM (' + sql + '\n) AS result LIMIT ' + (previewLimit + 1));
    try {
      const result = await statement.query();
      if (session !== active) return;
      active.result = readResult(result);
      active.csv = toCsv(active.result);
      renderTable(active.result);
      download.disabled = false;
      status.textContent = result.numRows > previewLimit ? 'Showing first ' + previewLimit + ' rows'
        : result.numRows + (result.numRows === 1 ? ' row' : ' rows');
    } finally {
      await statement.close();
    }
  } catch (error) {
    if (session === active) status.textContent = error.message || String(error);
  } finally {
    if (session === active) run.disabled = false;
  }
});

download.addEventListener('click', () => {
  if (!session?.csv) return;
  const url = URL.createObjectURL(new Blob([session.csv], { type: 'text/csv;charset=utf-8' }));
  const link = document.createElement('a');
  link.href = url;
  link.download = 'luna-query.csv';
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});
