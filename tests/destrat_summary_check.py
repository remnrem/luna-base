"""Differential check of destrat -x: counting each table in one grouped query
vs per level combination (DESTRAT_NO_FAST=1), comparing exit codes, stdout
and stderr.

usage: python3 tests/destrat_summary_check.py ./destrat DB[,DB...] ...   (needs lunapi)
"""
import os, sys, random, subprocess, itertools
from lunapi import lunapi0
destrat = sys.argv[1]; sets = sys.argv[2:]; rng = random.Random(5)
n = bad = 0
def run(args, general):
    env = dict(os.environ); env.pop("DESTRAT_NO_FAST", None)
    if general: env["DESTRAT_NO_FAST"] = "1"
    p = subprocess.run([destrat, *args], capture_output=True, env=env)
    return p.returncode, p.stdout, p.stderr
for s in sets:
    files = s.split(",")
    tabs = {(t[0], t[1]): t for f in files for t in lunapi0.result_tables(f)["tables"]}
    ids = sorted({i for f in files for i in lunapi0.result_tables(f)["ids"]})
    qs = [["-x"]]
    for (cmd, strata), t in tabs.items():
        facs = list(dict.fromkeys("T" if f in ("T1", "T2") else f for f in t[2]))
        qs.append(["+" + cmd, "-x"] + (["-r", *facs] if facs else []))
        if facs and ids: qs.append(["+" + cmd, "-x", "-r", *facs, "-i", rng.choice(ids)])
    for q in qs:
        a = run(files + q, False); b = run(files + q, True); n += 1
        if a != b:
            bad += 1; print("DIFF:", " ".join(files + q), a[0], b[0]); print(a[2].decode()[:300]); print(b[2].decode()[:300])
print(f"{n} -x queries, {bad} differ")
sys.exit(1 if bad else 0)
