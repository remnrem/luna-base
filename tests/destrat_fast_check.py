"""Differential check: destrat's typed DuckDB fast path vs its general engine.

For every stored table of each input, runs a matrix of queries (all factors as
rows; each split into row and column factors; level filters on rows and
columns; -v, -i, -p, -a; reversed factor order; -e and the summary options on
each layout) through destrat twice, with
and without DESTRAT_NO_FAST=1, and requires identical exit codes and stdout.
With --parquet, also compares --parquet output (column names, types and
values; the general writer's not-null flags are not compared: the fast path
streams rows, so Parquet columns are nullable).

usage: python3 tests/destrat_fast_check.py ./destrat DB [DB ...] [--max-per-table N] [--parquet]

Each DB argument may be a comma-separated set of inputs, given to destrat
together (e.g. results split by individual: tests/destrat_gen_split.py).

Needs lunapi (for the table catalog) and, with --parquet, pyarrow. Random
typed databases: python3 tests/destrat_gen_dbs.py OUTDIR N. Exits 1 if any
query differs.
"""
import os, sys, random, subprocess, tempfile, itertools
from lunapi import lunapi0

args = sys.argv[1:]
destrat = args.pop(0)
maxq = 40
parquet = False
if "--max-per-table" in args:
    i = args.index("--max-per-table"); maxq = int(args[i + 1]); del args[i:i + 2]
if "--parquet" in args:
    args.remove("--parquet"); parquet = True
dbs = args
rng = random.Random(1)
tmp = tempfile.mkdtemp()


def run(cmd, fast):
    env = dict(os.environ)
    if not fast:
        env["DESTRAT_NO_FAST"] = "1"
    else:
        env["DESTRAT_FAST_VERBOSE"] = "1"
    p = subprocess.run(cmd, capture_output=True, env=env)
    return p.returncode, p.stdout, p.stderr


def levels_of(db, cmd, facs, fac):
    rc, out, _ = run([destrat, *db.split(","), "+" + cmd, "-r", *facs], False)
    lines = out.decode().splitlines()
    if rc or not lines:
        return []
    hdr = lines[0].split("\t")
    if fac not in hdr:
        return []
    j = hdr.index(fac)
    return sorted({l.split("\t")[j] for l in lines[1:]})


def ids_of(db):
    return lunapi0.result_tables(db)["ids"]


nq = nbad = nfast = 0
def catalog(db):
    """An input, or a comma-separated set of inputs given together."""
    ids, tables, seen = [], [], set()
    for f in db.split(","):
        c = lunapi0.result_tables(f)
        ids += [i for i in c["ids"] if i not in ids]
        for t in c["tables"]:
            if (t[0], t[1]) not in seen:
                seen.add((t[0], t[1])); tables.append(t)
    return {"ids": ids, "tables": tables}


for db in dbs:
    cat = catalog(db)
    ids = cat["ids"]
    for (cmd, strata, facs, variables, rows, values) in cat["tables"]:
        facs = ["T" if f in ("T1", "T2") else f for f in facs]
        facs = list(dict.fromkeys(facs))
        plain = [f for f in facs if f not in ("E", "T")]
        queries = [["-r", *facs]]
        for k in range(1, len(plain) + 1):
            for cset in itertools.combinations(plain, k):
                rset = [f for f in facs if f not in cset]
                queries.append(["-r", *rset, "-c", *cset] if rset else ["-c", *cset])
        for f in plain:
            lv = levels_of(db, cmd, facs, f)
            if lv:
                pick = rng.sample(lv, min(len(lv), rng.randint(1, 3)))
                queries.append(["-r", *[x if x != f else f + "/" + ",".join(pick) for x in facs]])
                others = [x for x in facs if x != f]
                queries.append((["-r", *others] if others else []) + ["-c", f + "/" + ",".join(pick)])
        if variables:
            queries.append(["-r", *facs, "-v", rng.choice(variables)])
            queries.append(["-r", *facs, "-v", *rng.sample(variables, min(2, len(variables)))])
        if ids:
            queries.append(["-r", *facs, "-i", rng.choice(ids)])
            queries.append(["-r", *facs, "-i", *rng.sample(ids, min(3, len(ids)))])
            queries.append(["-r", *facs, "-i", "nobody-here"])
        # -e and summaries, on the full and the split layouts
        base = list(queries)
        for q in base:
            queries.append(q + ["-e"])
            summ = rng.choice([["--mean"], ["--median"], ["--sd"], ["--range"],
                               ["--mean", "--median", "--sd", "--range"],
                               ["--mean", "--sd", "--metrics-rows"], ["--median", "-p", "3"],
                               ["--tabulate"], ["--tabulate", "--tabulate-all"]])
            queries.append(q + summ)
            if variables:
                queries.append(q + ["--tabulate", "--tabulate-all", "-v", rng.choice(variables)])
                queries.append(q + ["--mean", "--range", "-v", rng.choice(variables)])
        queries.append(["-r", *facs, "-p", "2"])
        queries.append(["-r", *facs, "-a", "pre_"])
        queries.append(["-r", *list(reversed(facs))])
        rng.shuffle(queries[1:])
        for q in queries[:maxq]:
            cmdline = [destrat, *db.split(","), "+" + cmd, *q]
            a = run(cmdline, True)
            b = run(cmdline, False)
            nq += 1
            nfast += b"fast path" in a[2]
            same = a[0] == b[0] and a[1] == b[1]
            if parquet and a[0] == 0 and b[0] == 0 and "-p" not in q:
                import pyarrow.parquet as pq
                pa_, pb_ = os.path.join(tmp, "a.parquet"), os.path.join(tmp, "b.parquet")
                ra = run(cmdline + ["--parquet", pa_], True)
                rb = run(cmdline + ["--parquet", pb_], False)
                if ra[0] != rb[0]:
                    same = False
                elif ra[0] == 0:
                    ta, tb = pq.read_table(pa_), pq.read_table(pb_)
                    # names, types and values; not the not-null flags (see notes)
                    same_cols = [(f.name, f.type) for f in ta.schema] == [(f.name, f.type) for f in tb.schema]
                    if not (same_cols and ta.cast(tb.schema.remove_metadata()).equals(tb) if same_cols else False):
                        same = False
                        print("  parquet differs:", ta.schema, tb.schema, sep="\n")
                for f in (pa_, pb_):
                    if os.path.exists(f):
                        os.remove(f)
            if not same:
                nbad += 1
                print("DIFF:", " ".join(cmdline[1:]))
                print("  rc fast/general:", a[0], b[0])
                la, lb = a[1].decode().splitlines(), b[1].decode().splitlines()
                print("  lines fast/general:", len(la), len(lb))
                for i, (x, y) in enumerate(zip(la, lb)):
                    if x != y:
                        print(f"  first diff line {i}:\n    fast:    {x[:200]}\n    general: {y[:200]}")
                        break
                if a[2].replace(b"destrat: fast path", b"") != b[2]:
                    print("  stderr fast:", a[2].decode()[-300:])
                    print("  stderr general:", b[2].decode()[-300:])

print(f"{nq} queries ({nfast} took the fast path), {nbad} differ")
import shutil
shutil.rmtree(tmp, ignore_errors=True)
sys.exit(1 if nbad else 0)
