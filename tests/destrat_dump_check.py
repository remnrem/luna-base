"""Differential check of destrat -t: the dump directory written by the direct
read of typed DuckDB tables vs by the general engine (DESTRAT_NO_FAST=1), with
no options, -z, -e, -i and -v. Exits 1 if any dump differs.

usage: python3 tests/destrat_dump_check.py ./destrat DB[,DB...] [DB[,DB...] ...]   (needs lunapi)
"""
import os, sys, random, subprocess, tempfile, filecmp, gzip
destrat = sys.argv[1]; sets = sys.argv[2:]
from lunapi import lunapi0
rng = random.Random(3); tmp = tempfile.mkdtemp()
n = bad = fast = 0
def run(args, d, general):
    env = dict(os.environ); env.pop("DESTRAT_NO_FAST", None); env["DESTRAT_FAST_VERBOSE"] = "1"
    if general: env["DESTRAT_NO_FAST"] = "1"
    p = subprocess.run([destrat, *args, "-t", d], capture_output=True, env=env)
    return p.returncode, p.stderr
def read(d, f):
    b = open(os.path.join(d, f), "rb").read()
    return gzip.decompress(b) if f.endswith(".gz") else b
for s in sets:
    files = s.split(",")
    ids = sorted({i for f in files for i in lunapi0.result_tables(f)["ids"]})
    variables = sorted({v for f in files for t in lunapi0.result_tables(f)["tables"] for v in t[3]})
    extra = [[], ["-z"], ["-e"]]
    if ids: extra.append(["-i", *rng.sample(ids, min(2, len(ids)))])
    if variables: extra.append(["-v", rng.choice(variables)])
    for e in extra:
        a, b = os.path.join(tmp, f"a{n}"), os.path.join(tmp, f"b{n}")
        ra, ea = run(files + e, a, False); rb, eb = run(files + e, b, True)
        n += 1; fast += b"fast path" in ea
        fa = sorted(os.listdir(a)) if os.path.isdir(a) else []
        fb = sorted(os.listdir(b)) if os.path.isdir(b) else []
        ok = ra == rb and fa == fb and all(read(a, f) == read(b, f) for f in fa)
        if not ok:
            bad += 1; print("DIFF:", " ".join(files + e), ra, rb, fa == fb, [f for f in fa if f in fb and read(a, f) != read(b, f)][:5])
print(f"{n} dumps ({fast} used the direct read), {bad} differ")
import shutil
shutil.rmtree(tmp, ignore_errors=True)
sys.exit(1 if bad else 0)
