export function setupMoonbeam(openRecording, setBusy) {
  const $ = id => document.getElementById(id);
  const token = $('moonbeam-token');
  const dataset = $('moonbeam-dataset');
  const query = $('moonbeam-query');
  const listing = $('moonbeam-files');
  const form = $('moonbeam-form');
  const status = $('moonbeam-status');
  const unavailable = ['127.0.0.1', 'localhost'].includes(location.hostname)
    ? 'Start the viewer with python3 wasm/serve.py to use Moonbeam.'
    : 'Moonbeam is unavailable on this server. You can open EDFs and annotations using the file pickers above.';
  const details = $('moonbeam');
  details.addEventListener('toggle', async () => {
    if (!details.open || !form.hidden) return;
    status.textContent = 'Checking Moonbeam availability…';
    try {
      const response = await fetch('./moonbeam/status', { cache: 'no-store' });
      if (!response.ok || (await response.json()).moonbeam !== true) throw new Error(unavailable);
      form.hidden = false;
      status.textContent = '';
    } catch {
      status.textContent = unavailable;
    }
  });
  let page = 0;

  async function request(action, data) {
    const response = await fetch('./moonbeam/' + action, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(data)
    });
    const json = response.headers.get('Content-Type')?.includes('application/json');
    if (!response.ok) {
      if (json) throw new Error((await response.json()).error || unavailable);
      throw new Error(response.status === 429 ? 'Too many Moonbeam requests. Try again shortly.' : unavailable);
    }
    return action === 'file' ? response.blob() : response.json();
  }

  async function act(work) {
    for (const field of form.elements) field.disabled = true;
    try {
      await work();
    } catch (error) {
      status.textContent = error.message;
    } finally {
      for (const field of form.elements) field.disabled = false;
    }
  }

  async function list() {
    status.textContent = 'Listing recordings…';
    listing.replaceChildren();
    const { rows, total, size } = await request('list', { dataset: dataset.value, query: query.value.trim(), page });
    for (const [index, visit, id, files] of rows) {
      const item = document.createElement('li');
      const button = document.createElement('button');
      button.type = 'button';
      button.textContent = id + (visit === dataset.value ? '' : ' · ' + visit);
      button.onclick = () => {
        if (!setBusy(true)) return;
        for (const child of listing.querySelectorAll('button')) child.disabled = true;
        void act(async () => {
          try {
            const selectedDataset = dataset.value;
            const filesOnDisk = [];
            for (const [file, name] of files.entries()) {
              status.textContent = 'Downloading ' + name + '…';
              const blob = await request('file', { token: token.value.trim(), dataset: selectedDataset, index, file });
              filesOnDisk.push(new File([blob], name));
            }
            const [recording, ...annotations] = filesOnDisk;
            await openRecording(recording, annotations);
            status.textContent = 'Downloaded ' + id + '.';
          } finally {
            setBusy(false);
            for (const child of listing.querySelectorAll('button')) child.disabled = false;
          }
        });
      };
      item.append(button);
      const names = document.createElement('small');
      names.textContent = files.join(' · ');
      item.append(names);
      listing.append(item);
    }
    status.textContent = total ? (page * size + 1) + '–' + (page * size + rows.length) + ' of ' + total : 'No matching recordings.';
    $('moonbeam-prev').hidden = page === 0;
    $('moonbeam-next').hidden = (page + 1) * size >= total;
  }

  form.onsubmit = event => {
    event.preventDefault();
    void act(async () => {
      page = 0;
      if (event.submitter?.id === 'moonbeam-connect' || !dataset.options.length) {
        listing.replaceChildren();
        $('moonbeam-directory').hidden = true;
        status.textContent = 'Connecting to NSRR…';
        const { datasets } = await request('connect', { token: token.value.trim() });
        dataset.replaceChildren(...datasets.map(name => new Option(name, name)));
        if (!datasets.length) {
          status.textContent = 'No datasets from the Moonbeam manifest are available to this token.';
          return;
        }
        $('moonbeam-directory').hidden = false;
      }
      await list();
    });
  };
  query.onkeydown = event => {
    if (event.key !== 'Enter') return;
    event.preventDefault();
    form.requestSubmit($('moonbeam-search'));
  };
  dataset.onchange = () => { page = 0; void act(list); };
  $('moonbeam-prev').onclick = () => { page--; void act(list); };
  $('moonbeam-next').onclick = () => { page++; void act(list); };
  token.oninput = () => {
    dataset.replaceChildren();
    listing.replaceChildren();
    $('moonbeam-directory').hidden = true;
    status.textContent = '';
  };
}
