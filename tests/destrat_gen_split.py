"""Random typed result databases, each split by individual across 2-3 files
(m<i>_<j>.duckdb), for tests/destrat_fast_check.py with several inputs. Every
fourth set also repeats one individual in two files, which destrat must merge
on its general path.

usage: python3 tests/destrat_gen_split.py OUTDIR N     (needs lunapi)
Then pass each set together, e.g.
  python3 tests/destrat_fast_check.py ./destrat OUTDIR/m0_0.duckdb,OUTDIR/m0_1.duckdb ...
"""
import sys, random
import numpy as np, pandas as pd
import lunapi as lp

out = sys.argv[1]; n = int(sys.argv[2])
p = lp.proj(); p.silence(True)
for it in range(n):
    r = random.Random(it)
    tables = {}
    for t in range(r.randint(1, 3)):
        nid = r.randint(1, 6)
        ids = list(dict.fromkeys(f"id{r.randint(0, 30):02d}" for _ in range(nid)))
        r.shuffle(ids)
        facs = r.sample(["CH", "F", "SS", "N"], r.randint(0, 3))
        tp = r.choice([None, None, "E", "T"])
        lv = {"CH": r.choice([["C3", "C4", "FZ"], ["a b", "x/y", "NA"]]),
              "F": r.choice([[0.5, 1.0, 10.25], [0.1, 1 / 3, 2.0], [1e-7, 123456.789]]),
              "SS": ["N1", "N2", "W"], "N": [1, 2, 10, -3]}
        rows = []
        for i in ids:
            combos = [{}]
            for f in facs:
                combos = [dict(c, **{f: v}) for c in combos for v in lv[f]]
            r.shuffle(combos)
            combos = combos[: r.randint(1, len(combos))]
            for c in combos:
                for k in range(r.randint(1, 4) if tp else 1):
                    row = dict(ID=i, **c)
                    if tp == "E":
                        row["E"] = r.randint(1, 6)
                    if tp == "T":
                        s0 = r.randint(0, 5) * 30 * 10**9
                        row["T1"] = s0; row["T2"] = s0 + 30 * 10**9
                    rows.append(row)
                    if r.random() < 0.15:          # repeated levels: later value wins
                        rows.append(dict(row))
        df = pd.DataFrame(rows)
        nn = len(df)
        for k in range(r.randint(1, 3)):
            kind = r.choice("fisb")
            miss = np.array([r.random() < r.choice([0, .3]) for _ in range(nn)])
            if kind == "f":
                v = pd.Series([r.choice([r.uniform(-9, 9), 2.0, 1e20, 1 / 3]) for _ in range(nn)]); v[miss] = np.nan
            elif kind == "i":
                v = pd.array([r.randint(-5, 2**40) for _ in range(nn)], dtype="Int64"); v[miss] = pd.NA
            elif kind == "s":
                v = pd.Series([r.choice(["x", "NA", ".", "a b"]) for _ in range(nn)], dtype=object); v[miss] = None
            else:
                v = pd.Series([r.random() < .5 for _ in range(nn)], dtype=object); v[miss] = None
            df[f"V{t}{k}"] = v
        key = "_".join(sorted(facs + (["E"] if tp == "E" else []) + (["T1", "T2"] if tp == "T" else []))) or "BL"
        tables[(f"C{t}", key)] = df
    # split individuals across 2-3 files (interleaved by name); every 4th set
    # also repeats one individual in two files (the general path must merge)
    allids = sorted({i for df in tables.values() for i in df["ID"]})
    k = r.randint(2, 3)
    part = {i: r.randrange(k) for i in allids}
    shared = allids[0] if (it % 4 == 3 and len(allids) > 1) else None
    for j in range(k):
        sub = {}
        for key, df in tables.items():
            keep = df["ID"].map(lambda i: part[i] == j or (i == shared and j < 2))
            if keep.any():
                sub[key] = df[keep].reset_index(drop=True)
        if sub:
            try:
                p.write_db(f"{out}/m{it}_{j}.duckdb", sub)
            except Exception as e:
                print("skip", it, j, e)
