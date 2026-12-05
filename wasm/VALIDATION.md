# Luna Online validation and benchmarks

The tests and timings below describe the initial build. The extended distribution has a separate validation section at the end of this report.

## Scientific validation

Native Luna passed all 276 integrated checks with optional LightGBM, DuckDB, and ONNX Runtime support disabled. The native and browser builds used the same C++ revision on macOS 15.2 with an Apple M1 Max and 32 GiB of RAM. The native compiler was Apple Clang 16.0.0. The browser build used Emscripten 6.0.6. Both used FFTW 3.3.10.

Chromium 143.0.7499.4, Firefox 144.0.2, and WebKit 26.0 each passed 11 scalar native-versus-WASM comparisons covering 36 tables and 480 data rows. All three browsers also passed the file picker, table preview and download, invalid-command and malformed-file handling, cancellation during analysis, and repeated runs. The automated browser runs observed same-origin static assets and local Blob reads and downloads.

| Comparison | Command or dataset | Tables | Data rows |
| --- | --- | ---: | ---: |
| EDF header and summary | `DESC`, `HEADERS` | 3 | 3 |
| Signal statistics | `STATS sig=C3,C4` | 1 | 2 |
| Spectra at two sampling rates | `PSD sig=C3,C4 spectrum` | 3 | 210 |
| FIR filtering | `FILTER sig=C3 bandpass=2,22 order=128` then `STATS` | 1 | 1 |
| Sinc resampling | `RESAMPLE sig=C3 sr=64` then `HEADERS` and `STATS` | 3 | 4 |
| Epoch selection and restructuring | `MASK ifnot=N2`, `RE`, `PSD sig=C3` | 5 | 13 |
| Spindle detection | `SPINDLES sig=C3 fc=13.5 per-spindle` | 4 | 25 |
| Slow oscillation detection | `SO sig=C3 mag=1.3 per-so` | 3 | 163 |
| Annotation intervals | `ANNOTS` with embedded EDF+ and two external files | 3 | 19 |
| Public Sleep-EDF recording | `DESC`, `HEADERS`, `PSD sig=EEG_Fpz_Cz` on SC4001E0-PSG | 5 | 19 |
| Random access above 2 GiB | Masked PSD on the last epoch of a sparse EDF | 5 | 21 |

The harness matches table names, columns, row counts, identifiers and categorical values. It uses an absolute tolerance of 1e-7 plus a relative tolerance of 1e-5 for general numeric fields. Event timings use a 1 µs absolute tolerance and integer sample indices match exactly. Counts and timings matched for all 24 spindles, 150 slow oscillations, and 7 listed annotation intervals. The public recording's output matched native cell for cell. The 2.02 GiB sparse file matched native while the WASM instance stayed at its initial 20.2 MiB linear memory. [PhysioNet Sleep-EDF Expanded](https://physionet.org/content/sleep-edfx/1.0.0/)

The scalar build produced two differences in the emitted spindle tables across all three browsers. Aggregate `FVAR2` was 0.000825880 native and 0.000825875 WASM, an absolute difference of 5e-9. The 12th spindle's peak-to-peak `AMP` was 172.507 µV native and 172.510 µV WASM, an absolute difference of 0.003 µV and a relative difference of 1.74e-5. The harness records this case separately and permits a relative tolerance of 2e-5 for spindle amplitude. Event identities, counts, timings, and sample indices retain their original checks.

The SIMD build passed the 10 comparisons through the public EDF case in Chromium and reproduced the same two spindle differences. Browser errors for CTYPES, WRITE-LSF, and ORT named the unavailable dependency and returned exit status 1.

## Performance

Three fresh Chromium workers and three native processes were timed per workload and variant on the same M1 Max. Times are medians in milliseconds. The overnight PSG was a local 9-hour SHHS recording, and the other workloads used generated data. The first four workloads ran PSD. The spindle workload ran `SPINDLES sig=C3 fc=13.5` on the 128 Hz recording.

| Workload | Input MiB | Native, scalar comparison | Scalar WASM | Scalar ratio | Native, SIMD comparison | SIMD WASM | SIMD ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small synthetic EDF+ | 0.18 | 27.8 | 161.5 | 5.81× | 27.7 | 163.0 | 5.89× |
| Overnight PSG | 39.39 | 157.7 | 525.2 | 3.33× | 153.4 | 518.6 | 3.38× |
| 8 h single EEG at 128 Hz | 7.03 | 86.1 | 324.9 | 3.77× | 91.0 | 320.0 | 3.52× |
| 8 h eight-channel EEG | 52.74 | 356.1 | 968.0 | 2.72× | 358.8 | 945.7 | 2.64× |
| 8 h spindle detection | 7.03 | 2,821.8 | 4,504.8 | 1.60× | 2,779.8 | 4,448.6 | 1.60× |

Native CLI times include process startup and shutdown. WASM CLI times start after module initialization and virtual file mounting, and end before extraction and transfer of the results. EDF open is a subset of CLI time. Worker response includes module setup, CLI time, and result delivery.

| Scalar workload | Module init ms | Mount ms | Native EDF open ms | WASM EDF open ms | Worker response ms | Peak linear MiB | Linear growth MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small synthetic EDF+ | 60.9 | 0.3 | 0.143 | 4.3 | 227.6 | 20.2 | 0.0 |
| Overnight PSG | 56.7 | 0.3 | 5.028 | 16.0 | 595.3 | 72.7 | 52.5 |
| 8 h single EEG at 128 Hz | 58.3 | 0.3 | 4.318 | 13.9 | 392.7 | 24.3 | 4.1 |
| 8 h eight-channel EEG | 58.0 | 0.3 | 4.503 | 14.4 | 1,032.5 | 72.7 | 52.5 |
| 8 h spindle detection | 61.1 | 0.2 | 4.251 | 13.9 | 4,575.7 | 1,642.3 | 1,622.1 |

The first module initialization was 71.4 ms for scalar and 78.3 ms for SIMD over localhost. Browser initialization medians were 56–61 ms across both variants. All recorded runs used a fresh worker. The longest observed 16 ms main-thread heartbeat interval was 17.9 ms across the final workloads. Rendering the small PSD preview took less than 1 ms on this host. Both variants used the same linear memory capacity for every workload. The memory measurements exclude JavaScript and browser File storage.

| Module | WASM bytes | Gzip bytes |
| --- | ---: | ---: |
| Scalar | 25,120,634 | 6,147,837 |
| SIMD | 25,172,236 | 6,188,982 |

The overnight PSG initially took 16.2 seconds with a separate synchronous Blob read for each small request. Adding the 256 KiB WORKERFS read-ahead cache brought the median to 0.525 seconds with the same peak linear memory. Compiler SIMD ranged from 0.9% slower to 2.3% faster than scalar in these runs. Both variants used the same portable FFTW.

## Limits and next steps

An analysis can exhaust browser memory even when the input stays in WORKERFS. The 8-hour spindle run reached 1.60 GiB of linear memory for a 7.03 MiB recording. In a separate test, converting the 2.02 GiB plain EDF with `RE` exhausted the WASM heap because the EDF-to-EDF+ path loaded the recording before applying the mask. The masked PSD test exercised the same late records with bounded memory.

Keep the scalar distribution as the default. Profile spindle working buffers and the EDF-to-EDF+ conversion path before expanding large-recording support. The GitHub Actions workflow is ready to build, validate and upload a versioned static artifact. Its first hosted run is pending.

## LightGBM, DuckDB, and file drop

The extended build links LightGBM 4.6.0 directly into the Luna WASM module. On a local 9-hour SHHS recording, `RUN-POPS sig=EEG lib=s2 edger=F` produced identical labels and timing for all 1,084 epochs in Chromium and native Luna using LightGBM 4.6.0. Of those epochs, 80 had at least one posterior difference above the original generic tolerance. The largest difference was 0.006 in N2 probability and in confidence. Aggregate `PRF` differed by up to 0.0038 in its reported units. Running the same comparison with native LightGBM 4.2.0 reproduced the differences. The strict native comparison continues to report these differences.

To repeat that comparison, set `POPS_MODEL_DIR` to the directory containing the model files and `POPS_LIB` to the model basename (default `s2`). Set `REAL_EDF`, `REAL_SIG`, and `LUNA_NATIVE` to point to the recording, channel, and a LightGBM-enabled native build. The browser mounts the selected model files at `/models`. The optional strict comparison reports probabilities separately from categorical output and exits nonzero when values exceed tolerance.

The default Chromium, Firefox, and WebKit suites each passed all 11 native comparisons, a mixed EDF and two-annotation drop, a DuckDB aggregation and CSV download, and the test that blocks SQL access to external files. Each browser also loaded a tiny synthetic LightGBM model through the file picker and returned the native CTYPES probabilities `0.549834` and `0.450166`. The fixture uses one feature and one iteration, trained on 32 values `i/32` with class labels `i >= 16`. It tests inference and model-file mounting.

The extended Luna WASM module is 31,225,126 bytes or 7,331,069 bytes gzipped. The separate DuckDB-Wasm module is 34,242,586 bytes before compression and loads on demand. [DuckDB-Wasm query and export documentation](https://duckdb.org/docs/current/clients/wasm/query)
