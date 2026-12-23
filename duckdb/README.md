# DuckDB output

Typed DuckDB output for Luna, and `destrat`, a reader for both DuckDB and
SQLite result files. In a DuckDB build `-o` writes DuckDB by default;
`--sqlite` keeps the older SQLite format, and existing SQLite files remain
readable (and can be appended to with `-a`).

When a DuckDB SDK is available, `destrat` is the DuckDB-enabled reader and the
original SQLite-only reader (`utils/reader2.cpp`) is also built as
`destrat-sqlite`. Without an SDK, `destrat` is the original reader and no
`destrat-sqlite` is built. `destrat -v` (alone) or `destrat --version` reports
which reader it is. `make destrat-duckdb` remains available as a compatibility
target for the DuckDB-enabled reader. `DUCKDB=1` enables DuckDB output in Luna;
it is not required to build the DuckDB-enabled reader. A `./duckdb-sdk`
directory is used automatically (and enables `DUCKDB=1`) when `DUCKDB_PATH` is
not given; `DUCKDB=1` with no SDK found stops with an error.

```sh
make -j8 DUCKDB=1 DUCKDB_PATH=/tmp/duckdb-2.0.1 luna destrat
./luna sample.lst -o results.db -s 'STATS epoch'
./destrat results.db +STATS -r CH E > stats.tsv
./destrat results.db +STATS -r CH E --behead
./destrat results.db +STATS -r CH E --parquet stats.parquet
```

`DUCKDB_LINK=static` is the default. Set `DUCKDB_PATH` to a native SDK with
`lib/libduckdb_static.a` and `include/duckdb.h` (a flat SDK layout also works).
The archive must include the extensions you need; the build script below
bundles core functions, Parquet and JSON, with an explicit extension registry.
There is no fallback to shared linking if the static archive is missing.
For Windows builds use MSYS2 UCRT64 (`ARCH=WINDOWS` is detected) and a matching GCC/MinGW-w64 SDK, not MSVC libraries. `MINGW_PREFIX` follows the active MSYS2 environment (default `/ucrt64`).

For an existing shared-library SDK, opt in explicitly:

```sh
make DUCKDB=1 DUCKDB_LINK=shared DUCKDB_PATH=/path/to/sdk luna destrat
```

Shared Windows builds require `duckdb.dll` alongside the executables. Static
builds do not. `make luna` without `DUCKDB=1` builds Luna without DuckDB output.
`make destrat-sqlite` never needs a DuckDB SDK.

## Download an SDK for local builds

From the Luna checkout, run:

```sh
python3 scripts/download_duckdb.py
make -j8 FFTW=/opt/homebrew              # ./duckdb-sdk is picked up automatically
```

The installer puts `duckdb-sdk/` in **your current working directory**, regardless
of where the script itself lives. `--prefix` selects another location. It caches
verified downloads in `.duckdb-downloads/2.0.1/` beside the SDK and does not install
anything under your home directory or system library directories.

On Intel macOS, x86-64 Linux (glibc or musl), and Windows in MSYS2 UCRT64,
the installer builds pinned DuckDB 2.0.1 with the baseline x86-64 instruction
set. It needs Python 3, Git, CMake, Make and a C/C++ compiler. Use `--jobs`
to set the number of compile jobs. Intel macOS builds default to a macOS
10.15 deployment target, which `MACOSX_DEPLOYMENT_TARGET` can override.

To skip the source build on a compatible x86-64 machine, use the pinned
upstream archive:

```sh
python3 scripts/download_duckdb.py --upstream-prebuilt --prefix duckdb-sdk-upstream
make DUCKDB=1 DUCKDB_PATH=duckdb-sdk-upstream
```

Upstream Linux x86-64 archives require **x86-64-v3**. The Intel macOS and
MSYS2 UCRT64 archives use their upstream platform targets. The separate
prefix lets you keep the baseline SDK alongside the upstream SDK.

On ARM64 macOS and Linux, the installer uses curl to download official
SHA-256-pinned archives and builds the C registration shim. Both install
paths include core_functions, Parquet and JSON and verify a native link
and JSON/Parquet round trip. The installer reuses verified SDKs and requires
a different `--prefix` if the existing directory contains an older SDK.

### Hosts with a virtual-memory limit (`ulimit -v`)

On Linux, glibc gives threads their own malloc arenas (up to 8 per core), and each
extra arena reserves up to 64 MB of address space. On hosts that cap virtual
memory, as many HPC login nodes do, DuckDB's threads can exhaust the cap and fail
with `Out of Memory Error: Allocation failure` even though little real memory is
in use. When such a cap is set, `luna`, `destrat`, lunapi and the installer's
check limit the process to 8 arenas (at most about 512 MB reserved;
`duckdb/malloc_arena.h`). Without a cap they change nothing. A `MALLOC_ARENA_MAX`
environment variable, if set, takes precedence; set it yourself (e.g.
`export MALLOC_ARENA_MAX=8`) for other programs that link DuckDB.

## Native dependency build and CI

`scripts/ci/build_duckdb.py` builds DuckDB 2.0.1 at the pinned commit
`8d78114e90a53823803660bf821f6073ac87da8c`. It uses CMake for the dependency
only; the normal Luna build continues to use Make. Git, Python, CMake and a
native C/C++ toolchain are needed for this dependency-build step:

```sh
python3 scripts/ci/build_duckdb.py --prefix .ci-deps/duckdb --source .ci-deps/duckdb-source --build-dir .ci-deps/duckdb-build
make DUCKDB=1 DUCKDB_PATH=.ci-deps/duckdb luna destrat destrat-sqlite
```

Make detects the platform (`ARCH=MAC` on macOS, `ARCH=WINDOWS` on Windows).
With MSYS2 UCRT64 use `--generator "MinGW Makefiles"` for the dependency, then
`mingw32-make ...` for Luna. The dependency build is PIC-enabled for future
Python-extension reuse; it does not require Luna's unrelated `STATIC=1` option.

The SDK includes a combined static archive, headers, license and provenance
manifest. No shared library is built: tests query DuckDB through `destrat --sql`.
The engine has no external-extension loader or HTTP client: core functions,
Parquet and JSON work offline, without extension downloads.

GitHub CI builds and tests on Linux x86-64, macOS Intel/ARM64 and Windows
UCRT64. SDK caches are keyed by platform, architecture, compiler identity and
dependency-script revision. Development pushes to `luna-1.9-dev` run CI too.
Every job verifies the embedded version, checks the executables have no
DuckDB shared-library dependency, runs parity tests, packages both readers,
and repeats checks on the extracted archive with a fresh home directory.
macOS and Linux CI explicitly link static LightGBM built with OpenMP disabled
and PIC enabled. They also build static FFTW. This removes the LightGBM,
OpenMP and FFTW runtime-library requirements from those downloads; the normal
OS C/C++ runtime remains required. Native cache keys distinguish this setup
from older shared-library builds. Windows retains its existing DLL packaging,
but now builds with MSYS2 UCRT64 and `mingw-w64-ucrt-x86_64-*` packages.
LightGBM/FFTW caches live in `.ci-deps/windows-native` and include UCRT64 and
compiler identity in their keys; DuckDB's cache also records the MSYS2 environment.
The first migrated CI run rebuilds the dependencies rather than reusing MINGW64
artifacts. The CMake generator is still named `MinGW Makefiles`, as required by
the GCC toolchain; this does not select the deprecated MINGW64 environment.
This Windows GCC migration does not change luna-api's separate MSVC build.

For local macOS/Linux builds, `LGBM_LINK=shared` remains the default so existing
Homebrew installations work. To use a static LightGBM SDK, pass
`LGBM_LINK=static LGBM_PATH=/path/to/LightGBM`; the archive must be at
`lib/lib_lightgbm.a` or `lib_lightgbm.a`. The archive is linked explicitly even
if a shared library is present alongside it; a missing archive is an error.
Link-mode changes force relinking. CI builds the archive with
`BUILD_STATIC_LIB=ON`, `USE_OPENMP=OFF`, and
`CMAKE_POSITION_INDEPENDENT_CODE=ON`, and tests the native LightGBM wrapper.
`check_duckdb.py --static-lightgbm` rejects unexpected shared LightGBM/OpenMP
or FFTW dependencies before testing binaries or extracted archives.

### Portable Linux downloads

Building from source on Linux is still recommended, particularly on managed HPC
systems. The downloadable x86-64 binaries are built entirely inside
`quay.io/pypa/manylinux_2_28_x86_64`, including DuckDB, LightGBM and FFTW.
The Ubuntu GitHub runner only hosts Docker and the checkout/cache/upload actions.
The container image is resolved to an immutable digest for each run, recorded
in `LINUX-BUILD.json`, and included in the dependency cache identity. Old
Ubuntu-built dependency caches are not reused.

`PORTABLE_LINUX=1` statically links the GCC/C++ runtimes while leaving glibc
dynamic and omitting build-directory FFTW runtime paths. It does not, by
itself, lower the glibc baseline: all compilation must occur in the baseline
container. Source dependencies and Luna use generic x86-64 compiler flags.
Before packaging and after extraction, `check_linux_abi.py` verifies every
executable requires glibc no newer than 2.28, has no external C++ runtime
requirements, no build-directory runtime paths, and only allowed system shared
libraries. Functional parity tests also run in that container. This targets
glibc-based Linux distributions with glibc 2.28 or newer; it is not an Alpine/
musl or Linux ARM build. End users do not need Docker or Apptainer.

The Linux artifact uses `actions/upload-artifact@v7` with `archive: false`, so
new browser downloads are the tarball itself, rather than `tar.gz.zip`. Older
artifacts retain their ZIP wrapper. Existing release publication continues to
use `actions/download-artifact@v8`, which supports the direct-file format.

macOS archives bundle non-system dylibs (including shared LightGBM and OpenMP
when needed) in `lib/`, rewrite references relative to each binary, and ad-hoc
sign the edited Mach-O files. Archive checks reject external runtime dependencies
before launching, so libraries installed on the runner cannot hide omissions.
A relocation regression test exercises a transitive dylib chain after its build
directory has been moved out of reach.

Archives are uploaded on development builds as well as releases. The
`check_duckdb.py` helper can also be run locally:

```sh
python3 scripts/ci/check_duckdb.py
```

`DUCKDB=1` also enables the native `libluna` result backends and `lunapi_t`
import/export methods; see [native API documentation](../lunapi/RESULTS-IO.md).
Python bindings and wheel integration remain separate.

## Output options

In a DuckDB build (`DUCKDB=1`):

| option | file absent | existing SQLite | existing DuckDB |
|---|---|---|---|
| `-o FILE` | create DuckDB | replace with DuckDB | replace |
| `-o FILE --sqlite` | create SQLite | replace | replace with SQLite |
| `-a FILE` | create DuckDB | append | append |
| `-a FILE --sqlite` | create SQLite | append | append |
| `-o FILE --append` | create DuckDB | error | append |

`-d FILE` is an explicit alias for DuckDB `-o FILE` (`-d FILE --append`
likewise); `--sqlite` cannot be combined with `-d`. Without DuckDB, `-o` and
`-a` write SQLite, `--sqlite` is accepted and changes nothing, and `-a` on a
DuckDB file is an error. `destrat-sqlite` reads SQLite files only, and names
the DuckDB-enabled `destrat` when given a DuckDB file.

Formats are detected from the file header, not the extension, so `.db` suits
both. Conflicting output options are rejected before any file is touched.

## Parallel CLI runs

Use `workers=N` for commands that process sample-list records independently.

```sh
luna study.lst workers=4 -o results.db -s 'STATS epoch'
destrat results-*.db +STATS -r E CH
```

Luna applies the usual row and ID filters, then launches up to one process per
selected record, capped by `N`. Each process handles a contiguous chunk. The
example writes `results-0001.db` through `results-0004.db` and a corresponding
`.log` file for each process. `-o results` uses the same shard names as
`-o results.db`. `-d` and `-o --sqlite` also work. With
`-t TABLES`, Luna writes text results under directories such as
`TABLES/worker-0001/ID/` with logs such as `TABLES/worker-0001.log`. Specify `workers=1` to use the normal serial
output layout.

Workers write directly to their numbered outputs. Each worker replaces its
database and log from a previous run. If you rerun with fewer workers, use a
different prefix to keep older, higher-numbered shards out of your `destrat`
glob. For `-t`, use a fresh output directory.
Luna reports how many selected records have been processed and names any
output that may be incomplete. Set `worker-progress=F` on the command line or
`worker-progress<TAB>F` in an `@param-file` to hide the record counts.
Workers read the original command-line variables, parameter files, and
per-record `vars=` files. Ctrl-C stops the workers and exits
with status `130`. A worker failure makes the run exit nonzero. Both leave
output files and logs in place. After an unsuccessful run, check the worker
statuses and logs before passing the output files to `destrat`.

With `fail-list=`, each worker writes its own `*.fail-list.txt` next to its
log. Commands read from stdin are replayed from a temporary file in the
system temporary directory. Append mode and per-individual database templates
are unavailable in parallel mode. Use individual-specific paths for files
written by analysis commands.
Each worker limits DuckDB, LightGBM, OpenMP, and SleepFM to one compute thread.
If you set `srand`, Luna derives a different seed for each worker. Use the
same worker count and selection to reproduce a randomized parallel run.

## Schema (version 1)

One table per command and factor set, as in `-t` text tables: factors and
variables are columns, factor levels are row values. Table names are `CMD` for
baseline output and `CMD__F1_F2` otherwise (factors sorted; tags included).

* bookkeeping columns: `_seq` (global emission order, continued on append),
  `_indiv`, `_exec` (refs into the catalog)
* factor columns: typed from Luna's factor declarations (`writer_t::set_types`):
  `E` and other integer factors BIGINT, real factors DOUBLE, labels VARCHAR;
  `T` is stored as `T_START`/`T_STOP` UBIGINT (time-points)
* variable columns: types from cmddefs (integer BIGINT, real DOUBLE, text
  VARCHAR, boolean BOOLEAN); a missing value or a variable not emitted is NULL

The catalog makes the file self-describing:

| table | contents |
|---|---|
| `luna_schema` | format `luna-typed-results`, version, Luna version, creation time |
| `luna_builds` | each Luna build that wrote the file: version, git commit, release and build dates, platform, library versions, first use |
| `luna_individuals` | `indiv_ref`, ID, source file; repeated IDs on append get new refs |
| `luna_executions` | `exec_ref`, individual, command, number, parameters, time |
| `luna_factors` | factor names in declaration order, with types |
| `luna_tables` | SQL name, command, factor set, cmddefs table identity |
| `luna_columns` | each column's SQL name, logical name, role and type |

`destrat out.db` lists the builds in its header. `luna_builds` is absent from
older files: `destrat` then shows only the version and creation time from
`luna_schema`, and the table is added when the file is next appended to.

The commit is that of the source tree Luna was compiled from. A suffix such as
`-dirty.8f3a1c2b` means the sources had uncommitted changes (the suffix is their
hash). It is left out if Luna was compiled without git.

There are no uniqueness constraints or indexes. A cell written twice for the
same row keeps the last value. New cmddefs variables are added to existing
tables on append; a changed type is an error. Undefined variables, unparseable
numeric levels, conversion failures and SQL name clashes (case-insensitive) halt
Luna, since they need fixes in cmddefs or the emitting command.

The earlier experimental DuckDB schema (SQLite-shaped `datapoints` tables) is
recognised and rejected with a request to regenerate it with `-d`.

## Reader

`destrat` takes the same options as the legacy `destrat-sqlite`, except the
long one-line-per-value dump `-l`, the variable dictionary `-d` (variable
descriptions come from Luna's command definitions instead) and the unused
`-n` (all still in `destrat-sqlite`), and accepts any mix of SQLite and DuckDB inputs. It shares
one front end (strata selection, wide merging, `-t`, summaries) between two
adapters:

* SQLite: the stored strata and datapoints, read as `destrat` reads them
* DuckDB: strata synthesised from each table's level combinations, numbered in
  order of first emission; only the requested columns, individuals, commands
  and level combinations are read

Values print as `destrat-sqlite` prints them from SQLite: whole-number reals as
integers, other reals with 15 significant digits. Wide and `-t` output match
`destrat-sqlite`.
Summary timestamps use DuckDB's timestamp format.

`--behead` displays each selected table row as an aligned list of column names
and values, with a blank line between rows. It produces the same display as
piping the table through plain `behead` and works with DuckDB and SQLite inputs.
It applies to tabular stdout output and can be combined with `-z` to gzip the
display. Use a table selection such as `+STATS -r CH E` to extract the rows.

Wide extraction of stored tables reads them directly. When a request selects
exactly one typed DuckDB table in each input (`-r`/`-c` naming that table's
factors, with `-s`/`+CMD`, `-v`, `-i`, `-p`, `-a` and level filters on
non-time factors), the inputs hold different individuals (as
`proc_parallel`'s per-worker results do), and the request is not `-x`,
`destrat` does not stream values through the adapter. This covers wide
output (text or `--parquet`), `-e`, the summaries (`--mean`, `--median`,
`--sd`, `--range`, `--tabulate`, `--tabulate-all`, `--metrics-rows/-cols`) and
`-t`. One pre-pass reads the
table's level combinations (the adapter's strata and their order) with value
counts, which fixes the output variables, columns and types; rows are then
read in batches of individuals and ordered and merged in memory exactly as the
general path does (individuals by ID; within one, rows in first-encounter
order over stratum then emission order; later values replace earlier ones),
and printed with the same formatters, so output is byte-for-byte the same.
Batches are independent, so worker threads each read, order and lay out
whole batches on their own DuckDB connection while the main thread writes
finished batches strictly in order: output is the same for any number of
threads. `--threads N` sets the number of threads (for DuckDB's queries too);
the default is all cores. At most threads + 1 batches are in memory at once.

`--parquet` does not stage the table in memory: each batch is laid out as
typed columns and written by DuckDB's `COPY` from a table function; with
several batches, each goes to its own file in a private temporary directory
(the system temp directory, `TMPDIR`), and DuckDB then copies the parts in
order into the output file and removes them. Columns are nullable (the staged
writer marks a column not-null when it happens to hold no missing values).

For a 144M-row PSD table (`+PSD -r F CH E`, 10 cores):

| | text | `--parquet` |
|---|---|---|
| general path | 90 s, 17.6 GB | 80 s, 21 GB |
| direct read, `--threads 1` | 20 s, 4.2 GB | 22 s, 4.3 GB |
| direct read, `--threads 4` | 6.4 s, 4.5 GB | |
| direct read, all cores | 5.5 s, 6.3 GB | 6.2 s, 6.6 GB |

Three files holding that table's individuals between them read in 4.3 s and
2.6 GB (general path: 81 s, 18 GB), with the same output as the single file.

`-e` and the summaries need every output row in the general path's order (first
encounter as it streams values: input by input, then by stratum, then emission
order). One grouped query per input gives each row's first (stratum, `_seq`);
`-e` then prints, for each individual, every row in that order. Summaries are
computed per batch and merged in batch order, so each cell's values are in
individual order as `display_aggregate` collects them; values are read as the
general path reads them (the printed text, parsed back), so results are
identical. On the PSD table:

| | general path | direct read |
|---|---|---|
| `-r CH E -c F -v PSD --mean --median` | 73 s, 18 GB | 9.6 s, 7.8 GB |
| `-r CH F E -v PSD --sd --range` | 66 s, 20 GB | 13.5 s, 8.3 GB |
| `-r CH F E --tabulate --tabulate-all` | 45 s, 22 GB | 6.0 s, 4.9 GB |
| `-r CH E -c F -v PSD -e` | 51 s, 19 GB | 3.5 s, 5.4 GB |

`-t` writes each stored table (command and factor set) through the same path,
with all factors as rows and `T` labelled `start-stop`; a table whose rows
include values without a timepoint, or whose individuals overlap between
inputs, is written by the general path, table by table. Dumping all 15 tables
of the PSD file (13 GB of text) took 10.5 s and 9.9 GB (general path: 141 s,
18 GB), with identical files.

Each input is planned in turn (catalog, level combinations, row counts); if
any input cannot be read directly, or an individual appears in more than one
input, nothing has been written and every input is scanned again by the
general path, which merges the rows (a shared individual is reported on
stderr: `destrat: individual X appears in several inputs; using the general
reader (slower)`). Any other request takes the general path. `DESTRAT_NO_FAST=1` forces
the general path; `DESTRAT_FAST_VERBOSE=1` reports when the direct read is used,
with timings. `tests/destrat_fast_check.py` compares the two paths query by
query (with random databases from `tests/destrat_gen_dbs.py`, and sets split by
individual from `tests/destrat_gen_split.py`); `tests/destrat_dump_check.py`
compares `-t` directories.

`-x` (a summary of the selected table: factor levels, individuals, commands
and variables holding values) counts each table's values with one grouped
query, rather than one filtered query per level combination: 0.8 s for the
PSD table (25 s before).

Reals print through `luna_reader::sqlite_real_text` (`duckdb/real_text.h`), a
port of SQLite 3.41's `%!.15g` conversion, which is not correctly rounded and
so cannot be replaced by a standard formatter; `tests/real_text_test.cc`
checks it against `sqlite3_mprintf`.

`-p N` (or `-pN`) formats only floating-point values to N decimal places; integer,
boolean and text values (including dates and times) are unchanged. DuckDB
uses the declared column types; SQLite uses each value's stored type, so
whole-number reals stored as integers remain integers there.

`--parquet FILE` writes wide output with native types: `ID` VARCHAR, row
factors typed as declared (`T` as its `start_stop` label), and variable columns
typed from their values (BIGINT, DOUBLE, BOOLEAN or VARCHAR). Values are not
rounded by `-p`. SQLite files do not record integer vs real, so numeric
factors and variables whose values are all whole numbers become BIGINT there.
`--parquet` cannot be combined with `-t`, summaries or `-z`.

## Tests

```sh
make -j8 DUCKDB=1 DUCKDB_PATH=.ci-deps/duckdb luna destrat destrat-sqlite
python3 duckdb/test_parity.py
```

This checks the catalog against the physical tables, cell-by-cell parity with
the SQLite writer, reader output against `destrat-sqlite` for both formats, Parquet
types and values, append, and output option conflicts. Its direct SQL checks
run through `destrat --sql "SELECT ..." file.duckdb`, a developer option that
opens a DuckDB result database read-only and prints the rows as JSON, so no
DuckDB Python package or shared library is needed.
