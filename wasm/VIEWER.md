# Luna Online signal viewer

## Open and explore

Serve `dist/` using the same static build and HTTPS requirements in the [build guide](README.md). Open the default page and choose **Load example**, or drop a local EDF and its annotations on **Recording**. The file pickers also accept model and configuration files. Select them before opening the recording, then refer to their basenames under `/models/` in Luna commands.

The viewer starts in light theme. Use **Dark theme** in the header to switch the viewer and plots to dark. The browser remembers your choice.

The header reports memory used by Luna's WASM allocator, estimated available heap space, and the per-worker build limit. The 32-bit WASM heap grows on demand up to just under 4 GiB. Hover over the readout to see the current linear memory size. Readings update after opening a recording and after each command. Available heap space includes free space in the current heap and potential growth up to the build limit. Browser memory pressure and fragmentation can still cause allocation failures. The reading covers the Luna worker's WASM heap. Browser, operating system, and DuckDB memory are outside that measurement.

The overview follows elapsed recording time. Click it or use the time slider to jump through the recording. Left and Right Arrow pan by half the current window. Shift+Left and Shift+Right move by one epoch increment in elapsed time, as do **Previous** and **Next**. Up and Down Arrow zoom. Click the waveforms to use the mouse wheel for pointer-centered zoom, or pinch on a trackpad or touch screen. Horizontal touch drag pans while vertical drag scrolls the channel stack. Before Luna defines analytical epochs, the viewer uses a 30-second navigation grid. The window selector and zoom controls change the visible duration. Channel checkboxes and amplitude controls affect the display. Each channel also has a display filter beneath its amplitude control: None, EEG / EOG 0.3–35 Hz, slow / delta 0.5–4 Hz, sigma 12–15 Hz, 50 or 60 Hz notch, EMG 10–100 Hz, ECG 0.3–70 Hz, or respiratory effort / thermal airflow 0.1–15 Hz. A band is available when its upper cutoff is below 0.45 times the channel's sample rate; a notch, when its center plus 2 Hz is below half the sample rate. Filters change only the drawn waveform; commands, analyses, and exports read the unfiltered working recording. Bands are 2nd-order Butterworth bandpasses and notches are 2 Hz wide, applied forward and backward on a temporary copy with real context from either side of the window, without crossing EDF+D gaps. Annotation classes can be turned on individually. **Annotation display** keeps the existing **Overlay** rendering as the default, or switches to **Tracks**, with a separate colored row for each visible annotation class. Track mode preserves the signal time axis; uncheck all channels to show annotations on their own. **Annotations in view** shows intervals, point times, channels, instance identifiers, and available metadata.

For EDF+D, the overview shows a **Data** row beneath the hypnogram or annotation timeline. Filled blocks show where samples are present, with blank spans for gaps. Alternating fills and end marks distinguish segment boundaries, including segments with touching endpoints when the session reports them separately. After `RE`, the overview plots keep the original elapsed span so exclusions at both ends remain visible. The waveform window and slider are bounded by the first and last samples. Masked samples remain navigable until removed by `RE`. Diagonal hatching marks masked epochs, and cross-hatching marks gaps in the samples.

The built-in example is the full learn-02 tutorial recording (`learn-nsrr02.edf`) with its Profusion XML annotations. Both are packaged with the app. [Luna Resources v0.0.1](https://github.com/remnrem/luna-resources/releases/tag/v0.0.1)

## Moonbeam

From the repository root, run `python3 wasm/serve.py` and open [127.0.0.1:8766](http://127.0.0.1:8766/). Expand **Moonbeam**, paste your [NSRR token](https://sleepdata.org/token), and click **Connect**. Choose a dataset, search by recording ID or visit, and select a recording to open its EDF and associated annotations. The directory uses LunAPI’s Moonbeam manifest.

On macOS and Windows, the relay uses the same native TLS trust as LunaScope when `truststore` is installed. Install it in the relay’s Python environment with `python3 -m pip install 'truststore>=0.10'`.

The optional Python server binds to loopback and relays requests to NSRR because its API does not expose cross-origin browser access. The token stays in the page’s password field and is sent per authenticated request. The relay streams files without caching them on disk. The browser still runs Luna locally. Ordinary static hosting supports local files and the bundled example.

### Host Moonbeam behind nginx

Deploy the updated `dist/` to `/var/www/html/online/` and copy `wasm/serve.py` to `/opt/luna-moonbeam/serve.py` on the server. Add `/etc/systemd/system/luna-moonbeam.service`.

```ini
[Unit]
Description=Luna Online Moonbeam relay
After=network.target

[Service]
ExecStart=/usr/bin/python3 /opt/luna-moonbeam/serve.py --port 8766 --viewer-origin https://zzz-luna.org
DynamicUser=yes
NoNewPrivileges=yes
Restart=on-failure

[Install]
WantedBy=multi-user.target
```

Inside nginx's `http` block, add these zones, for example in a file under `/etc/nginx/conf.d/`.

```nginx
limit_req_zone $binary_remote_addr zone=luna_moonbeam_requests:10m rate=3r/s;
limit_conn_zone $binary_remote_addr zone=luna_moonbeam_connections:10m;
```

Inside the HTTPS `server` block for `zzz-luna.org`, add:

```nginx
location ^~ /online/moonbeam/ {
    proxy_pass http://127.0.0.1:8766/moonbeam/;
    proxy_buffering off;
    proxy_read_timeout 150s;
    client_max_body_size 8k;
    limit_req zone=luna_moonbeam_requests burst=10 nodelay;
    limit_req_status 429;
    limit_conn luna_moonbeam_connections 4;
    limit_conn_status 429;
    access_log off;
}
```

Run `systemctl daemon-reload`, `systemctl enable --now luna-moonbeam`, and `nginx -t && systemctl reload nginx`. Confirm that `curl -fsS https://zzz-luna.org/online/moonbeam/status` returns `{"moonbeam": true}`, then connect with an authorized NSRR token. The status endpoint checks the relay route. The token flow also requires the host's Python to trust the upstream TLS chain. On Linux, the relay uses Python's configured CA store. If NSRR omits its issuing certificate, pass the verified issuer PEM with `--tls-intermediate /opt/luna-moonbeam/moonbeam-sectigo.pem`. The relay still requires a chain to a trusted root. NSRR tokens and streamed downloads pass through the HTTPS host.

## Analyze the working recording

The command console executes ordinary Luna scripts on the current in-memory recording. For example, a `FILTER` changes subsequent waveform windows, and a `MASK` changes the analytical epoch state shown in the overview. The current command and previous commands remain visible and copyable.

- **Recording summary** runs `HEADERS` and `STATS` and shows their tables and logs.
- **PSD** runs `PSD spectrum dB` for the checked channels and displays power in decibels. The whole-recording option uses all working epochs. The visible-interval option selects the analysis epochs that overlap the displayed interval. A stage option selects epochs by the named stage annotation. The console shows the exact `MASK` and `PSD` script. The quick action restores the previous epoch mask afterward. Running that same script directly from the editor applies the commands to the working recording.
- **HYPNO** runs `HYPNO epoch` to summarize existing sleep-stage annotations.
- **Spectrogram** shows epoch-level PSD in decibels for the selected channel, up to 30 Hz or its Nyquist limit. Click the heatmap to move the waveform window. Masked epochs appear as gaps.
- **RUN-POPS** clears the active mask and uses the checked staging channels and bundled `s2a` model. Choose **30 s** or **5 s** posterior resolution and toggle **CODA** rescoring. The clickable hypnodensity plot shows the stage probabilities on the recording timeline. The **5 s** option also adds stage-colored `PP_*` traces on a fixed 0–1 scale. When necessary, the quick action changes the working EDF record duration and epoch grid before staging. This can trim an incomplete final record. **Reset recording** restores the source EDF.

**Special variables** under Recording accepts one `key=value` setting per line. Open or reset a recording to apply the settings before Luna attaches EDF and annotation files. The **Command history** dropdown loads a previous script into the editor.

The console also accepts `SPINDLES`, including `annot=Spindle` to show detected events on the recording.

Result tables support pagination, a page filter, clipboard copies and complete TSV downloads. The newest ten successful runs remain in the current session. Use **DuckDB query** to load the selected run's tables into the local SQL worker. **CLI & DuckDB** opens the original processing page, including its file-output downloads. Its CLI jobs start from the selected EDF on each run.

**Reset recording** restores the source EDF and annotations. **Cancel** terminates the analytical worker and reopens the source. Reset, close, and cancellation clear working changes and result tables while retaining command history and logs. A failed script can leave changes made by earlier commands in that script. Use Reset to restore the original recording.

## Session implementation

The desktop reference was Lunascope's synchronized channel and annotation viewer, its hypnogram, and its Python calls into lunapi. Lunascope's simple viewer retrieves `p.slice(p.s2i(...))`, and its rendered viewer also uses `segsrv_t` and cached data. Luna Online uses the same Luna record and slice infrastructure and extracts only the requested window at a channel's own sample rate. The browser waveform code draws Luna data with Canvas.

The `RecordingSession` client provides asynchronous `open`, `signal`, `run`, and `table` operations and an explicit `close`. The worker mounts the original files read-only with WORKERFS and calls a small C++ bridge in the same Luna module as the CLI. Metadata, annotations, epoch intervals and table pages are structured responses. Signal windows use transferred Float64 arrays. Up to 15,360 samples per channel (30 seconds at 512 Hz), the viewer receives every time/value pair. Larger windows return time-bounded minima and maxima from Luna's calibrated samples. The browser caches six recently visited windows and ignores stale replies. EDF+D windows retain their real elapsed timestamps and show discontinuities as gaps.

The browser samples rendered signal windows, runs analyses and queries results locally. Service workers, accounts, uploads and backend processing are outside the application. A static host serves the JavaScript, WASM and sample recording.

## Validation

```sh
PLAYWRIGHT_MODULE="$test_tools/node_modules/playwright" \
  BROWSERS=chromium,firefox,webkit \
  VIEWER_BUNDLED_POPS=1 \
  OVERNIGHT_EDF=/absolute/path/to/overnight.edf OVERNIGHT_SIG=EEG \
  SCREENSHOT_DIR="$PWD/wasm/build/screenshots" \
  VIEWER_REPORT="$PWD/wasm/build/reports/viewer.json" \
  node wasm/tests/viewer.mjs
```

The display filters also have a native unit test, run from the source root:

```sh
c++ -std=c++17 -O2 -I. wasm/tests/quick_filter.cpp -o /tmp/quick_filter && /tmp/quick_filter
```

Use the native and Playwright setup in the [build guide](README.md). `OVERNIGHT_EDF` is optional and adds performance measurements. With `VIEWER_BUNDLED_POPS=1`, the runner checks the staged example, both posterior resolutions, CODA, emitted traces, and HDPC projection. The runner compares Luna's native `MATRIX` sample times and calibrated values at mixed sample rates, filtered data, PSD values, and spindle annotation counts and timings. It also checks the min/max values from native samples, embedded and external annotations, fractional windows, the hypnogram, a discontinuous EDF+ file, command history, working-state changes, reset, recovery after invalid input, and cancellation. The network check allows same-origin app assets and browser-local Blob reads and downloads. It reports unexpected requests while opening and analyzing local files.

Chromium 143.0.7499.4, Firefox 144.0.2, and WebKit 26.0 passed the local suite. The native fixture's 128 Hz and 64 Hz signals matched the calibrated browser values exactly over a fractional-second window. Time comparisons allow 5.1 µs for native MATRIX text rounding. The FIR comparison used 1e-5 absolute plus 1e-5 relative tolerance, and PSD used 1e-7 absolute plus 1e-5 relative tolerance. The fixture's 24 spindle intervals matched the native annotation time-points within 0.1 µs. The UI and working-state checks ran through the same browser app. The preserved CLI passed its 11 native comparisons in each browser.

### Overnight measurements

The primary test used the 39.39 MiB, 9-hour SHHS PSG on an Apple M1 Max with 32 GiB, macOS 15.2, and headless Chromium 143. The page and assets were served over localhost. The application-shell time is from a reload, and the recording-open time includes a new WASM instance.

| Measurement | Local result |
| --- | ---: |
| Application shell loaded | 11 ms |
| WASM initialization and recording open | 222.3 ms |
| First waveform retrieval and Canvas drawing | 3.4 ms + 1.4 ms |
| Navigation retrieval and redraw | 6.9 ms + 1.0 ms |
| Zoom retrieval and redraw | 7.2 ms + 0.5 ms |
| Whole-recording PSD on one EEG channel | 437 ms |
| WASM linear capacity after open and a signal window | 20.4 MiB |
| WASM linear capacity after whole-recording PSD | 73.5 MiB |

These are single-run observations. Linear memory measurements exclude JavaScript, browser file storage, and Canvas memory. Local screenshots and measurement JSON are produced under the configured output paths. The GitHub Actions workflow also captures them in its validation artifact.

## Limits and next steps

The viewer supports the original single-recording scope and uncompressed EDF/EDF+. Manual annotation editing, multirecording projects and session save and restore remain desktop workflows. CLI options and command-generated file export remain available through the original CLI page. The browser has the same LightGBM model inputs as the earlier build. The initial UI has no dedicated automated staging dialog.

Waveform windows range from one second to ten minutes. Wider views can require more sample decoding before downsampling. A long analysis can still use substantial memory because Luna retains decoded and derived records in its working dataset. Optimizing the decoded-record cache and adding finer-grained command cancellation are useful next steps. A subsequent staging dialog can build on the existing command console and Luna annotations after checking the selected model and native predictions.
