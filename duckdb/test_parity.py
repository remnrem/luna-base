"""Typed DuckDB output and reader checks. Run against a DUCKDB=1 build with
destrat and destrat-sqlite also built:

    python3 duckdb/test_parity.py

Binaries are taken from the checkout, or from LUNA_TEST_BIN_DIR. Direct SQL
checks use 'destrat --sql' (the same embedded DuckDB as Luna), so no DuckDB
Python package or shared library is needed.

Checks:
  * -o writes DuckDB by default, --sqlite selects SQLite, -a keeps a file's format
  * the catalog (luna_schema/tables/columns/factors) describes the physical tables
  * every non-missing SQLite datapoint appears exactly once as a typed cell
  * destrat gives destrat-sqlite's wide output for SQLite and DuckDB inputs
    (-l, the long dump, is only in destrat-sqlite)
  * --parquet is typed and matches the TSV
  * -d --append continues refs and _seq; -a detects DuckDB by its header
  * conflicting output options leave existing files untouched
"""
import csv
import gzip
import json
import math
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import struct
import subprocess
import sys
import tempfile
import time
from collections import Counter
from contextlib import closing

ROOT = Path(os.environ.get("LUNA_TEST_BIN_DIR", Path(__file__).resolve().parents[1])).resolve()
COMMANDS = "HEADERS & STATS epoch & ANNOTS & HYPNO"


def run(cwd, exe, *args, ok=True):
    binary = ROOT / (exe + (".exe" if os.name == "nt" else ""))
    proc = subprocess.run([binary, *map(str, args)], cwd=cwd,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if ok and proc.returncode:
        raise RuntimeError(f"{exe} {args}: {proc.stderr.decode()[-400:]}")
    return proc


def make_edf(path, epochs=6):
    # One channel; fixed dates and samples keep both runs comparable.
    def field(value, width):
        return str(value).encode("ascii").ljust(width)

    n = 100 * 30 * epochs
    header = [(0, 8), ("test", 80), ("test", 80), ("01.01.23", 8), ("00.00.00", 8),
              (512, 8), ("", 44), (30 * epochs, 8), (1, 8), (1, 4)]
    channel = [("EEG", 16), ("", 80), ("uV", 8), (-100, 8), (100, 8),
               (-32768, 8), (32767, 8), ("", 80), (100, 8), ("", 32)]
    samples = [int(12000 * math.sin(i / 13.0) + 3000 * math.sin(i / 3.1)) for i in range(n)]
    path.write_bytes(b"".join(field(*f) for f in header + channel)
                     + struct.pack(f"<{n}h", *samples))


class Duck:
    """Read-only SQL on a DuckDB result file via 'destrat --sql' (rows as dicts)."""
    def __init__(self, path):
        self.path = Path(path)

    def rows(self, query, tmp):
        return json.loads(run(tmp, "destrat", "--sql", query, self.path).stdout)


def number(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def same_value(a, b):
    x, y = number(a), number(b)
    if x is not None and y is not None:
        return math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-12)
    return str(a) == str(b)


def sqlite_cells(path):
    """(id, cmd, var, levels) -> Counter of values for non-missing datapoints."""
    db = sqlite3.connect(path)
    levels = {}
    for sid, fac, lvl in db.execute(
            "SELECT s.strata_id, f.factor_name, l.level_name FROM strata s "
            "JOIN levels l ON l.level_id = s.level_id JOIN factors f ON f.factor_id = l.factor_id"):
        if not fac.startswith("_") and fac not in ("E", "T"):
            levels.setdefault(sid, {})[fac] = lvl
    out = Counter()
    for ind, cmd, var, sid, epoch, start, stop, value in db.execute(
            "SELECT i.indiv_name, c.cmd_name, v.variable_name, d.strata_id, t.epoch, t.start, t.stop, d.value "
            "FROM datapoints d JOIN individuals i USING (indiv_id) JOIN commands c USING (cmd_id) "
            "JOIN variables v ON v.variable_id = d.variable_id LEFT JOIN timepoints t USING (timepoint_id) "
            "WHERE d.value IS NOT NULL"):
        key = dict(levels.get(sid, {}))
        if epoch is not None:
            key["E"] = str(epoch)
        if start is not None:
            key["T"] = f"{start}_{stop}"
        out[(ind, cmd, var, tuple(sorted(key.items())), str(value))] += 1
    db.close()
    return out


def typed_cells(duck, tmp):
    out = Counter()
    tables = duck.rows("SELECT table_ref, sql_name, command FROM luna_tables", tmp)
    for t in tables:
        cols = duck.rows(f"SELECT sql_name, name, role FROM luna_columns WHERE table_ref = {t['table_ref']} ORDER BY ordinal", tmp)
        rows = duck.rows(f"SELECT i.indiv_id AS _id, t.* FROM \"{t['sql_name']}\" t "
                         "JOIN luna_individuals i ON i.indiv_ref = t._indiv", tmp)
        for r in rows:
            key = {}
            for col in cols:
                v = r[col["sql_name"]]
                if col["role"] == "factor" and v is not None:
                    key[col["name"]] = str(v)
                elif col["role"] == "interval_start" and v is not None:
                    key[col["name"]] = f"{v}_{r[col['name'] + '_STOP']}"
            key = tuple(sorted(key.items()))
            for col in cols:
                if col["role"] == "variable" and r[col["sql_name"]] is not None:
                    out[(r["_id"], t["command"], col["name"], key, r[col["sql_name"]])] += 1
    return out


def match_cells(expected, actual):
    """Compare value multisets, numbers by value (SQLite stores whole reals as integers)."""
    def group(cells):
        g = {}
        for (ind, cmd, var, key, value), n in cells.items():
            g.setdefault((ind, cmd, var, key), []).extend([value] * n)
        return g
    e, a = group(expected), group(actual)
    assert e.keys() == a.keys(), sorted(set(e) ^ set(a))[:5]
    for k in e:
        ev = sorted(e[k], key=str)
        av = sorted(a[k], key=str)
        assert len(ev) == len(av), (k, ev, av)
        remaining = av.copy()
        for x in ev:
            for i, y in enumerate(remaining):
                if same_value(x, y):
                    remaining.pop(i)
                    break
            else:
                raise AssertionError((k, ev, av))


def test(tmp):
    make_edf(tmp / "sample.edf")
    (tmp / "events.annot").write_text("Event\tx\t.\t1.5\t2.75\t.\nArousal\tx\t.\t40\t43.5\t.\n")
    (tmp / "stages.annot").write_text("".join(f"{s}\t.\t.\t{30*i}\t{30*(i+1)}\t.\n"
                                              for i, s in enumerate(["W", "N1", "N2", "N2", "R", "W"])))
    (tmp / "inputs.lst").write_text("".join(
        f"{subject}\t{tmp/'sample.edf'}\t{tmp/'events.annot'},{tmp/'stages.annot'}\n" for subject in ("s1", "s2")))
    run(tmp, "luna", tmp / "inputs.lst", "-o", "out.db", "--sqlite", "-s", COMMANDS)
    run(tmp, "luna", tmp / "inputs.lst", "-d", "out.duckdb", "-s", COMMANDS)

    # -o writes DuckDB by default (-d is an alias); --sqlite selects SQLite;
    # a new -a file gets the default; the format is read from the header
    def file_format(name):
        head = (tmp / name).read_bytes()[:16]
        return "sqlite" if head.startswith(b"SQLite format 3\0") else "duckdb" if head[8:12] == b"DUCK" else "other"
    assert file_format("out.db") == "sqlite" and file_format("out.duckdb") == "duckdb"
    run(tmp, "luna", tmp / "inputs.lst", "-o", "default.db", "-s", "HEADERS")
    run(tmp, "luna", tmp / "inputs.lst", "-a", "new.db", "-s", "HEADERS")
    run(tmp, "luna", tmp / "inputs.lst", "-a", "new-sqlite.db", "--sqlite", "-s", "HEADERS")
    assert [file_format(n) for n in ("default.db", "new.db", "new-sqlite.db")] == ["duckdb", "duckdb", "sqlite"]
    assert run(tmp, "destrat", "default.db", "+HEADERS").stdout == run(tmp, "destrat", "new-sqlite.db", "+HEADERS").stdout
    assert b"DuckDB results file" in run(tmp, "destrat-sqlite", "default.db", "+HEADERS", ok=False).stderr
    assert run(tmp, "luna", tmp / "inputs.lst", "-d", "x.db", "--sqlite", "-s", "HEADERS", ok=False).returncode

    # catalog describes the physical tables
    duck = Duck(tmp / "out.duckdb")
    schema = {r["key"]: r["value"] for r in duck.rows("SELECT * FROM luna_schema", tmp)}
    assert schema["format"] == "luna-typed-results" and schema["version"] == "1", schema
    # the Luna build is recorded, and shown by destrat (not for SQLite)
    [build] = duck.rows("SELECT * FROM luna_builds", tmp)
    assert build["luna_version"] == schema["luna_version"] and build["added"], build
    version = run(tmp, "luna", "--version")
    assert build["build_date"] in (version.stdout + version.stderr).decode(), build
    if os.environ.get("LUNA_GIT_COMMIT"):   # set by CI
        assert build["git_commit"] == os.environ["LUNA_GIT_COMMIT"][:10], build
    assert build["platform"] and build["libraries"].startswith("DuckDB v"), build
    shown = run(tmp, "destrat", "out.duckdb").stderr.decode()
    assert all(str(build[k]) in shown for k in ("luna_version", "release_date")), shown
    month, day, year, clock = build["build_date"].split()
    assert f"built {int(day):02d}-{month}-{year} {clock}" in shown, shown
    assert not build["git_commit"] or build["git_commit"] in shown, shown
    assert "created by luna" not in run(tmp, "destrat", "out.db").stderr.decode()

    described = duck.rows("SELECT t.sql_name AS t, c.sql_name AS c, c.sql_type AS ty FROM luna_columns c "
                          "JOIN luna_tables t USING (table_ref) ORDER BY t.sql_name, c.ordinal", tmp)
    physical = duck.rows("SELECT table_name AS t, column_name AS c, data_type AS ty FROM duckdb_columns() "
                         "WHERE schema_name = 'main' AND NOT internal AND table_name NOT LIKE 'luna_%' "
                         "ORDER BY table_name, column_index", tmp)
    assert described == physical
    assert {r["name"] for r in duck.rows("SELECT name FROM luna_factors", tmp)} >= {"E", "CH", "T"}

    # every SQLite value is a typed cell, and nothing else is
    match_cells(sqlite_cells(tmp / "out.db"), typed_cells(duck, tmp))

    # Precision only formats floating-point values; dates/times and integer
    # counts retain their values. SQLite uses its stored per-value types.
    def header_row(filename, *options):
        rows = list(csv.DictReader(run(tmp, "destrat", filename, "+HEADERS", *options).stdout.decode().splitlines(),
                                   delimiter="\t", quoting=csv.QUOTE_NONE))
        return rows[0]
    for filename in ("out.db", "out.duckdb"):
        original = header_row(filename)
        formatted = header_row(filename, "-p", "4")
        assert header_row(filename, "-p4") == formatted
        for name in ("NR", "NS", "NS_ALL", "REC_DUR_HMS", "START_DATE", "START_TIME",
                     "STOP_DATE", "STOP_TIME", "TOT_DUR_HMS"):
            assert formatted[name] == original[name], (filename, name, formatted[name], original[name])
        if filename == "out.duckdb":
            for name in ("REC_DUR", "REC_DUR_SEC", "TOT_DUR_SEC"):
                assert formatted[name] == f"{float(original[name]):.4f}", (name, formatted[name])

    # reader: destrat-sqlite on SQLite == destrat on SQLite and DuckDB
    wide = [["+HEADERS"], ["+STATS", "-r", "E", "CH"], ["+STATS", "-r", "E", "-c", "CH"],
            ["+ANNOTS", "-r", "ANNOT"], ["+ANNOTS", "-r", "T", "INST", "ANNOT"], ["+HYPNO", "-r", "SS"],
            ["+STATS", "-r", "CH", "E", "-i", "s2"]]
    for args in wide:
        legacy = run(tmp, "destrat-sqlite", "out.db", *args).stdout
        assert legacy, args
        assert run(tmp, "destrat", "out.db", *args).stdout == legacy, ("sqlite", args)
        assert run(tmp, "destrat", "out.duckdb", *args).stdout == legacy, ("duckdb", args)

    # Behead displays each column and value in the underlying TSV order.
    args = ["+STATS", "-r", "E", "CH"]
    header, *rows = run(tmp, "destrat", "out.duckdb", *args).stdout.splitlines()
    labels = header.split(b"\t")
    expected = b"".join(
        b"".join((label or b".").rjust(25) + b"   " + (value or b".").ljust(20) + b"\n"
                 for label, value in zip(labels, row.split(b"\t"))) + b"\n"
        for row in rows
    )
    for filename in ("out.duckdb", "out.db"):
        result = run(tmp, "destrat", filename, "--behead", *args).stdout
        assert result.replace(b"\r\n", b"\n") == expected, filename
    compressed = run(tmp, "destrat", "out.duckdb", *args, "--behead", "-z").stdout
    assert gzip.decompress(compressed) == expected
    assert not run(tmp, "destrat", "out.duckdb", *args, "-i", "absent", "--behead").stdout
    for conflict in (["-x"], ["-t", tmp / "dump"], ["--parquet", tmp / "x.parquet"]):
        result = run(tmp, "destrat", "out.duckdb", "+STATS", "--behead", *conflict, ok=False)
        assert result.returncode and b"--behead" in result.stderr and not result.stdout

    # -l (long dump) is only in destrat-sqlite; destrat rejects it
    assert run(tmp, "destrat-sqlite", "out.db", "+STATS", "-r", "E", "CH", "-l").stdout
    assert run(tmp, "destrat", "out.duckdb", "+STATS", "-r", "E", "CH", "-l", ok=False).returncode
    legacy = run(tmp, "destrat-sqlite", "out.db", "out.db", "+STATS", "-r", "E", "CH").stdout
    assert run(tmp, "destrat", "out.db", "out.duckdb", "+STATS", "-r", "E", "CH").stdout == legacy

    # typed parquet == TSV (Parquet files are read through the result database)
    reader = Duck(tmp / "out.duckdb")
    for args, types in [(["+STATS", "-r", "E", "CH"], {"ID": "VARCHAR", "E": "BIGINT", "CH": "VARCHAR", "MEAN": "DOUBLE"}),
                        (["+ANNOTS", "-r", "T", "INST", "ANNOT"], {"T": "VARCHAR", "START": "DOUBLE"})]:
        tsv = list(csv.reader(run(tmp, "destrat", "out.duckdb", *args).stdout.decode().splitlines(),
                              delimiter="\t", quoting=csv.QUOTE_NONE))
        pq = tmp / "extract.parquet"
        run(tmp, "destrat", "out.duckdb", *args, "--parquet", pq)
        where = str(pq).replace("'", "''")
        got = {r["column_name"]: r["column_type"] for r in reader.rows(f"DESCRIBE SELECT * FROM '{where}'", tmp)}
        assert all(got[k] == v for k, v in types.items()), got
        rows = reader.rows(f"SELECT * FROM '{where}'", tmp)
        assert tsv.pop(0) == list(rows[0])
        assert len(rows) == len(tsv)
        for row, line in zip(rows, tsv):
            assert all(same_value("NA" if v is None else v, t) for v, t in zip(row.values(), line)), (row, line)
    assert run(tmp, "destrat", "out.duckdb", "+STATS", "-t", tmp / "dump", "--parquet", tmp / "x.parquet", ok=False).returncode

    # append: -d --append continues refs and _seq; -a detects DuckDB by its header
    shutil.copy(tmp / "out.duckdb", tmp / "app.db")
    run(tmp, "luna", tmp / "inputs.lst", "-d", "app.db", "--append", "-s", COMMANDS)
    run(tmp, "luna", tmp / "inputs.lst", "-a", "app.db", "-s", COMMANDS)
    duck = Duck(tmp / "app.db")
    assert duck.rows("SELECT count(*) AS n, count(DISTINCT indiv_ref) AS r FROM luna_individuals", tmp)[0] == {"n": 6, "r": 6}
    seq = duck.rows("SELECT count(*) AS n, count(DISTINCT _seq) AS d FROM STATS__CH_E", tmp)[0]
    assert seq["n"] == seq["d"]
    assert run(tmp, "luna", tmp / "inputs.lst", "-d", "out.db", "--append", "-s", "HEADERS", ok=False).returncode

    # Command errors close DuckDB before process shutdown, rolling back the
    # current individual even when earlier commands have buffered results.
    for args in [("-d", "failed.duckdb"), ("-a", "app.db")]:
        proc = run(tmp, "luna", tmp / "inputs.lst", *args, "-s", "STATS & ACF", ok=False)
        assert proc.returncode == 1, (proc.returncode, proc.stderr)
        assert proc.stderr.splitlines()[-1:] == [b"error : command requires parameter lag"], proc.stderr
        assert b"finishing" not in proc.stderr
        duck = Duck(tmp / args[1])
        expected = 0 if args[0] == "-d" else 6
        assert duck.rows("SELECT count(*) AS n FROM luna_individuals", tmp)[0]["n"] == expected

    # conflicting output options never touch existing files
    for flag in ["-o", "-a", "-t"]:
        for pair in [("-d", "sentinel", flag, "other"), (flag, "other", "-d", "sentinel")]:
            protected = tmp / "sentinel"
            protected.write_text("keep")
            proc = run(tmp, "luna", tmp / "inputs.lst", *pair, "-s", "HEADERS", ok=False)
            assert proc.returncode and protected.read_text() == "keep"
    # -o/-a with -t (either order), or one option twice, is also rejected up front
    for pair in [("-o", "c1.db", "-t", "c1"), ("-t", "c2", "-o", "c2.db"), ("-a", "c3.db", "-t", "c3"),
                 ("-o", "c4.db", "-o", "c5.db"), ("-t", "c6", "-t", "c7")]:
        proc = run(tmp, "luna", tmp / "inputs.lst", *pair, "-s", "HEADERS", ok=False)
        assert proc.returncode and b"single output mode" in proc.stderr, (pair, proc.stderr)
        assert not any((tmp / p).exists() for p in pair[1::2]), pair
    print("catalog, cell parity, reader parity (SQLite and DuckDB), typed Parquet, append and option conflicts passed.")


def test_workers(tmp):
    make_edf(tmp / "a b.edf")
    (tmp / "workers.lst").write_text(
        'outside	missing.edf\nraw	"a b.edf"\n\n'
        'skipped	missing.edf\nlast	"a b.edf"'
    )
    (tmp / "ids.txt").write_text("raw\tmapped\n")
    (tmp / "include.txt").write_text("mapped\nlast\n")
    (tmp / "workers.param").write_text("workers\t10\nanalysis_command\tSTATS\n")
    (tmp / "worker-vars.txt").write_text("ID\trecord_channel\nmapped\tEEG\nlast\tEEG\n")
    args = ("workers.lst", "2", "4", "ids=ids.txt", "include=include.txt",
            "vars=worker-vars.txt", "analysis_resolution=epoch")
    run(tmp, "luna", *args, "-o", "serial.db", "-s", "STATS epoch")
    binary = ROOT / "luna.exe" if os.name == "nt" else "luna"
    temp_input = tmp / "system temp"
    temp_input.mkdir()
    env = dict(os.environ, TMPDIR=str(temp_input), TMP=str(temp_input), TEMP=str(temp_input))
    if os.name != "nt":
        # Child PATH lookup must skip a candidate without trying to create the
        # worker log again for that candidate.
        env["PATH"] = os.pathsep.join((str(tmp / "missing-bin"), str(ROOT), env["PATH"]))
    old_staging = tmp / ".parallel data.db.luna-workers"
    old_staging.mkdir()
    (old_staging / "keep").write_text("old run")
    stdin_run = subprocess.run(
        [binary, *args, "@workers.param", "srand=123", "-o", "parallel data.db"],
        cwd=tmp,
        input=b"% comment\n${analysis_command} sig=${record_channel} ${analysis_resolution}\n",
        capture_output=True,
        timeout=30, env=env,
    )
    assert stdin_run.returncode == 0, stdin_run.stderr.decode()
    assert not list(temp_input.iterdir())
    assert b"2 selected records with 2 workers" in stdin_run.stderr
    assert b"Processing:" not in stdin_run.stderr
    assert b"luna: progress 2/2 records (100%)" in stdin_run.stderr
    shards = sorted(tmp.glob("parallel data-*.db"))
    assert [p.name for p in shards] == ["parallel data-0001.db", "parallel data-0002.db"]
    expected = run(tmp, "destrat", "serial.db", "+STATS", "-r", "E", "CH").stdout
    assert expected == run(tmp, "destrat", *shards, "+STATS", "-r", "E", "CH").stdout
    nested = tmp / "nested output"
    nested.mkdir()
    quiet = run(tmp, "luna", *args, "workers=8", "worker-progress=F",
                "-o", nested / "parallel data", "-s", "STATS epoch")
    assert b"luna: progress" not in quiet.stderr
    assert b" completed: " in quiet.stderr
    assert sorted(path.name for path in nested.iterdir()) == [
        "parallel data-0001.db", "parallel data-0001.log", "parallel data-0002.db", "parallel data-0002.log"
    ]
    assert expected == run(tmp, "destrat", *sorted(nested.glob("*.db")), "+STATS",
                           "-r", "E", "CH").stdout
    seeds = set()
    for index, subject in enumerate(("mapped", "last"), 1):
        log = (tmp / f"parallel data-{index:04d}.log").read_text()
        assert f"Processing: {subject}" in log
        seeds.update(line for line in log.splitlines() if "setting RNG seed to" in line)
    assert len(seeds) == 2, seeds
    assert (old_staging / "keep").read_text() == "old run"

    run(tmp, "luna", *args, "skip=mapped", "workers=10", "--sqlite",
        "-o", "one.db", "-s", "HEADERS")
    assert sorted(p.name for p in tmp.glob("one*.db")) == ["one-0001.db"]
    # The SQLite transaction context leaves the connection open and locks the file on Windows.
    with closing(sqlite3.connect(tmp / "one-0001.db")) as db:
        assert db.execute("SELECT indiv_name FROM individuals").fetchall() == [("last",)]
    run(tmp, "luna", *args, "id=absent", "workers=10", "-o", "empty.db", "-s", "HEADERS")
    assert not list(tmp.glob("empty*"))

    run(tmp, "luna", *args, "workers=2", "-t", "text tables", "-s", "STATS")
    for index, subject in enumerate(("mapped", "last"), 1):
        assert list((tmp / "text tables" / f"worker-{index:04d}" / subject).glob("STATS*.txt*"))
        assert (tmp / "text tables" / f"worker-{index:04d}.log").exists()

    (tmp / "broken.lst").write_text('bad\tmissing.edf\nlast\t"a b.edf"\n')
    (tmp / "protected.fail").write_text("keep")
    failed = run(tmp, "luna", "broken.lst", "workers=2", "fail-list=protected.fail",
                 "-o", "broken.db", "-s", "HEADERS", ok=False)
    assert failed.returncode == 1, failed.stderr
    assert (tmp / "broken-0001.db").exists()
    assert (tmp / "broken-0002.db").exists()
    assert b"output may be incomplete" in failed.stderr and b"broken-0001.db" in failed.stderr
    assert "missing.edf" in (tmp / "broken-0001.log").read_text()
    assert (tmp / "protected.fail").read_text() == "keep"
    assert len(list(tmp.glob("broken-*.fail-list.txt"))) == 2
    assert not (tmp / ".broken.db.luna-workers").exists()

    for value in ("", "0", "abc", "-2", "1=2"):
        invalid = run(tmp, "luna", *args, f"workers={value}", "-o", "invalid.db",
                      "-s", "HEADERS", ok=False)
        assert invalid.returncode == 1 and b"positive integer" in invalid.stderr
    assert not list(tmp.glob("invalid*"))

    journal = tmp / "journal-0001.db.wal"
    journal.write_text("keep")
    collision = run(tmp, "luna", *args, "workers=2", "-o", "journal.db",
                    "-s", "HEADERS", ok=False)
    assert collision.returncode == 1 and journal.name.encode() in collision.stderr
    assert journal.read_text() == "keep"
    assert not list(tmp.glob("journal-*.db"))

    extra = tmp / "parallel data-0003.db"
    extra.write_text("an older shard")
    run(tmp, "luna", *args, "workers=8", "-o", "parallel data", "-s", "HEADERS")
    for shard in shards:
        sql = "SELECT count(*) AS n FROM duckdb_tables() WHERE table_name LIKE 'STATS%'"
        assert Duck(shard).rows(sql, tmp) == [{"n": 0}]
        assert Duck(shard).rows("SELECT count(*) AS n FROM luna_individuals", tmp) == [{"n": 1}]
    assert extra.read_text() == "an older shard"
    log = tmp / "retry-0001.log"
    log.write_text("stale log contents")
    run(tmp, "luna", *args, "workers=2", "-o", "retry.db", "-s", "HEADERS")
    assert (tmp / "retry-0001.db").exists()
    assert "stale log contents" not in log.read_text()

    blocked = tmp / "blocked-0001.log"
    blocked.mkdir()
    collision = run(tmp, "luna", *args, "workers=2", "-o", "blocked.db",
                    "-s", "HEADERS", ok=False)
    assert collision.returncode == 1, collision.stderr
    assert "worker 1: opening worker log" in collision.stderr.decode()
    assert blocked.name in collision.stderr.decode()

    print("worker filters, piped commands, DuckDB / SQLite / text output, and failures passed.")

    if os.name == "nt":
        import ctypes
        if not ctypes.windll.kernel32.GetConsoleCP():
            print("Skipping Ctrl-C check because the test has no Windows console.")
            return
    test_worker_interrupt(tmp)


def test_worker_interrupt(tmp):
    # Keep the workers busy long enough to verify progress before Ctrl-C.
    (tmp / "cancel.lst").write_text("".join(f'i{i}\t"a b.edf"\n' for i in range(20000)))
    windows = os.name == "nt"
    binary = ROOT / ("luna.exe" if windows else "luna")
    flags = subprocess.CREATE_NEW_PROCESS_GROUP if windows else 0
    interrupt = signal.CTRL_BREAK_EVENT if windows else signal.SIGINT
    console = tmp / "cancel-console.log"
    with console.open("wb") as stderr, subprocess.Popen(
        [binary, "cancel.lst", "workers=2", "-o", "cancel.db", "-s", "STATS epoch"],
        cwd=tmp, stdout=subprocess.DEVNULL, stderr=stderr, creationflags=flags,
    ) as proc:
        try:
            deadline = time.monotonic() + 15
            logs = [tmp / f"cancel-{index:04d}.log" for index in (1, 2)]
            outputs = [tmp / f"cancel-{index:04d}.db" for index in (1, 2)]
            while (not all(path.exists() and path.stat().st_size for path in logs + outputs)
                   or b"luna: progress" not in console.read_bytes()):
                assert proc.poll() is None, console.read_bytes()
                assert time.monotonic() < deadline, "no live progress from workers"
                time.sleep(0.02)
            proc.send_signal(interrupt)
            proc.wait(timeout=10)
            errors = console.read_bytes()
            assert proc.returncode == 130, errors
            assert b"interrupting workers" in errors
            assert errors.count(b" interrupted (exit ") == 2, errors
            assert all(path.exists() for path in outputs)
            assert errors.count(b"output may be incomplete: ") == 2, errors
            assert not (tmp / ".cancel.db.luna-workers").exists()
        finally:
            if proc.poll() is None:
                if windows:
                    proc.kill()
                else:
                    proc.send_signal(signal.SIGTERM)
                proc.wait(timeout=5)
    print("Ctrl-C stopped both workers and left their logs available.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print("note: a DuckDB library argument is no longer needed; ignoring it", file=sys.stderr)
    with tempfile.TemporaryDirectory() as directory:
        test(Path(directory))
        test_workers(Path(directory))
