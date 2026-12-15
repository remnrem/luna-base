#!/usr/bin/env python3
"""LSF integration checks. Requires an LSF-enabled luna; Python stdlib only.

Run: python3 tests/lsf_roundtrip.py --luna ./luna
Fixtures and outputs are isolated in a temporary directory.
"""
import argparse
from decimal import Decimal
import math
from pathlib import Path
import re
import shutil
import sqlite3
import struct
import subprocess
import tempfile


def fixture(path, kind="EDF", fractional=False, inverted=False, records=None):
    duration = Decimal("0.75") if fractional else Decimal("2")
    nr = 80 if fractional else 40
    if records is not None:
        nr = records
    counts = [7, 7, 1] if fractional else [128, 128, 1]
    labels = ["C3", "C4", "SLOW"]
    plus = kind != "EDF"
    ns = len(labels) + plus

    def field(value, width):
        value = str(value).encode("ascii")
        assert len(value) <= width
        return value.ljust(width, b" ")

    header = b"".join(field(v, w) for v, w in [
        ("0", 8), ("test patient", 80), ("test recording", 80),
        ("27.11.26", 8), ("22.30.00", 8), (256 + ns * 256, 8),
        (kind if plus else "", 44), (nr, 8), (duration, 8), (ns, 4)])
    all_labels = labels + (["EDF Annotations"] if plus else [])
    all_counts = counts + ([32] if plus else [])
    for values, width in [
        (all_labels, 16), (["AgAgCl"] * 3 + ([""] if plus else []), 80),
        (["uV", "uV", "V"] + ([""] if plus else []), 8),
        (["-123.45", "234.56" if inverted else "-123.45", "-123.45"] + (["0"] if plus else []), 8),
        (["234.56", "-123.45" if inverted else "234.56", "234.56"] + (["1"] if plus else []), 8),
        ([-32768] * ns, 8), ([32767] * ns, 8),
        (["HP:0.3"] * 3 + ([""] if plus else []), 80),
        (all_counts, 8), ([""] * ns, 32)]:
        header += b"".join(field(v, width) for v in values)
    onsets = []
    with path.open("wb") as out:
        out.write(header)
        for r in range(nr):
            onset = r * duration
            if kind == "EDF+D":
                onset += Decimal("0.125") + (Decimal("4.5") if r >= nr // 2 else 0)
            onsets.append(onset)
            for s, n in enumerate(counts):
                values = [((r * n + k) * (37 + 2 * s) % 65536) - 32768 for k in range(n)]
                out.write(struct.pack("<" + "h" * n, *values))
            if plus:
                out.write((f"+{onset}".encode() + b"\x14\x14\0").ljust(64, b"\0"))
    return onsets


def read_edf(path):
    data = path.read_bytes()
    ns = int(data[252:256])
    nr = int(data[236:244])
    duration = Decimal(data[244:252].decode().strip())
    pos = 256
    columns = []
    for width in [16, 80, 8, 8, 8, 8, 8, 80, 8, 32]:
        columns.append([data[pos + i * width:pos + (i + 1) * width].decode().strip() for i in range(ns)])
        pos += ns * width
    counts = list(map(int, columns[8]))
    signals = {columns[0][s]: [] for s in range(ns) if not columns[0][s].startswith("EDF Annotation")}
    timing = []
    for r in range(nr):
        for s, n in enumerate(counts):
            raw = data[pos:pos + n * 2]
            pos += n * 2
            if columns[0][s] in signals:
                signals[columns[0][s]].extend(struct.unpack("<" + "h" * n, raw))
            elif s == next((i for i, l in enumerate(columns[0]) if l.startswith("EDF Annotation")), -1):
                timing.append(Decimal(raw.split(b"\x14")[0].decode()))
    assert pos == len(data)
    if not timing:
        timing = [r * duration for r in range(nr)]
    metadata = {columns[0][s]: tuple(col[s] for col in columns[1:]) for s in range(ns) if columns[0][s] in signals}
    return signals, timing, metadata, data[168:184]


def run(luna, path, script, *options, fail=False, error=None):
    p = subprocess.run([str(luna), str(path), *options, "-s", script], capture_output=True, text=True)
    if fail:
        assert p.returncode != 0, (script, "unexpected success", p.stdout, p.stderr)
        if error:
            assert error in p.stdout + p.stderr, (error, p.stdout, p.stderr)
    elif p.returncode:
        raise AssertionError(f"{script}\n{p.stdout}\n{p.stderr}")
    return p


def results(luna, path, db, *options, script="EPOCH len=3 & STATS sig=C3,C4,SLOW epoch"):
    proc = run(luna, path, script, *options, "-o", str(db), "--sqlite")
    if "sample-store=dense" in options:
        assert "in the dense sample store" in proc.stderr
    with sqlite3.connect(db) as conn:
        # Compare numerical result rows, ignoring recording IDs and log text.
        rows = conn.execute("SELECT cmd_id,variable_id,strata_id,timepoint_id,value FROM datapoints ORDER BY 1,2,3,4").fetchall()
        assert rows
        return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--luna", type=Path, default=Path("./luna"))
    parser.add_argument("--disabled", action="store_true", help="Check a default (LSF=0) build: EDF works and WRITE-LSF is hidden")
    args = parser.parse_args()
    luna = args.luna.resolve()
    with tempfile.TemporaryDirectory(prefix="luna-lsf-") as tmp:
        root = Path(tmp)
        weights = root / "adjust-weights.txt"
        weights.write_text("C4 DIFF 0.25\n")
        signal_ops = ("READ & EPOCH len=2 & MASK mask-epoch=3 & RE & "
                      "EMPTY sig=ZERO sr=64 & REFERENCE sig=C3 ref=C4 new=DIFF & "
                      "DEREFERENCE sig=DIFF ref=C4 & COMBINE sig=C3,C4,DIFF median=MED & "
                      f"ADJUST sig=DIFF adj=C4 A={weights} & "
                      "CHEP bad-channels=C3 & INTERPOLATE sig=C3,C4 & "
                      "STATS sig=C3,C4,DIFF,MED,ZERO epoch")
        for kind in ("EDF", "EDF+D"):
            source = root / f"signal-ops-{kind}.edf"
            fixture(source, kind)
            standard = run(luna, source, signal_ops)
            dense = run(luna, source, signal_ops, "sample-store=dense", "dense-quantize-updates=T")
            assert "\tSTATS\t" in standard.stdout
            assert standard.stdout == dense.stdout, kind
            resample = ("READ & EPOCH len=2 & MASK mask-epoch=3 & RE & "
                        "RESAMPLE sig=C3 sr=32 & RESAMPLE sig=C4 sr=128 & "
                        "STATS sig=C3,C4 epoch")
            standard = run(luna, source, resample)
            dense = run(luna, source, resample, "sample-store=dense", "dense-quantize-updates=T")
            assert "\tSTATS\t" in standard.stdout
            assert standard.stdout == dense.stdout, kind
        print("PASS dense signal operations and partial writes after RE on EDF and EDF+D")

        if args.disabled:
            source = root / "plain.edf"
            fixture(source)
            target = root / "plain-copy"
            run(luna, source, f"STATS sig=C3 & WRITE edf={target}")
            assert read_edf(source) == read_edf(target.with_suffix(".edf"))
            run(luna, source, f"WRITE-LSF out={root / 'disabled.lsf'}", fail=True, error="did not recognize command")
            assert not (root / "disabled.lsf").exists()
            print("PASS EDF-only build: analysis/EDF round trip; WRITE-LSF hidden")
            return
        for kind, fractional in [("EDF", False), ("EDF+C", False), ("EDF+D", True)]:
            source = root / (kind.replace("+", "") + ".edf")
            expected_onsets = fixture(source, kind, fractional)
            bundle = source.with_suffix(".lsf")
            run(luna, source, f"WRITE-LSF out={bundle}")
            assert (bundle / "manifest.txt").is_file()
            assert (bundle / "manifest.txt").read_text().startswith("LUNA_LSF 1\n")
            assert len(list(bundle.glob("*.parquet"))) == 2
            for parquet in bundle.glob("*.parquet"):
                raw = parquet.read_bytes()
                assert raw[:4] == raw[-4:] == b"PAR1"

            output = root / (source.stem + "-roundtrip")
            run(luna, bundle, f"WRITE edf={output}" + (" EDF+D" if kind == "EDF+D" else ""))
            original, actual = read_edf(source), read_edf(output.with_suffix(".edf"))
            assert original == actual, (kind, "round-trip mismatch")
            assert actual[1] == expected_onsets
            baseline = results(luna, source, root / (source.stem + "-edf.db"))
            for mode in ("record", "dense"):
                assert results(luna, bundle, root / f"{source.stem}-{mode}.db", f"sample-store={mode}") == baseline
            projected_baseline = results(luna, bundle, root / f"{source.stem}-record-projected.db", "sig=C4")
            assert results(luna, bundle, root / f"{source.stem}-dense-projected.db", "sample-store=dense",
                           "sig=C4") == projected_baseline

            # Matrix slicing covers epochs, gap boundaries and exact sample times.
            matrices = []
            for label, path in [("edf", source), ("lsf", bundle)]:
                matrix = root / (source.stem + "-" + label + ".txt")
                run(luna, path, f"EPOCH len=3 & MATRIX sig=C3,C4 file={matrix}")
                matrices.append(matrix.read_bytes())
            assert matrices[0] == matrices[1]

            # Matching processing chains must retain the established quantization.
            for label, path in [("original", source), ("lsf", bundle)]:
                target = root / (source.stem + "-" + label + "-processed")
                run(luna, path, f"FREEZE tag=base & FLIP sig=C3 & THAW tag=base & FLIP sig=C4 & WRITE edf={target}"
                    + (" EDF+D" if kind == "EDF+D" else ""))
            assert read_edf(root / (source.stem + "-original-processed.edf")) == read_edf(root / (source.stem + "-lsf-processed.edf"))

            # Attach-time projection also works on EDF+D-backed LSF.
            projected = root / (source.stem + "-projected")
            run(luna, bundle, f"WRITE edf={projected}" + (" EDF+D" if kind == "EDF+D" else ""), "sig=C4")
            selected = read_edf(projected.with_suffix(".edf"))
            assert list(selected[0]) == ["C4"]
            assert selected[0]["C4"] == original[0]["C4"]
            assert selected[1] == expected_onsets

            # Preserve output ordering and support a second LSF generation.
            second = root / (source.stem + "-second.lsf")
            run(luna, bundle, f"WRITE-LSF out={second} channels=C4,C3")
            target = root / (source.stem + "-second")
            run(luna, second, f"WRITE edf={target}" + (" EDF+D" if kind == "EDF+D" else ""))
            second_data = read_edf(target.with_suffix(".edf"))
            assert list(second_data[0]) == ["C4", "C3"]
            assert second_data[0] == {c: original[0][c] for c in ["C4", "C3"]}
            assert second_data[1] == expected_onsets

            # Shared update_signal() paths, including changed rates and ranges.
            processed = []
            for label, path in [("edf", source), ("lsf", bundle)]:
                target = root / (source.stem + "-" + label + "-reference")
                run(luna, path, f"REFERENCE sig=C3 ref=C4 & RESAMPLE sig=C3 sr=8 & WRITE edf={target}"
                    + (" EDF+D" if kind == "EDF+D" else ""))
                processed.append(read_edf(target.with_suffix(".edf")))
            assert processed[0] == processed[1]

            run(luna, source, f"WRITE-LSF out={bundle}", fail=True, error="output already exists")
            print(f"PASS {kind}: digital/timing/header round trip, both sample stores, projection, mutation, freeze/thaw, rewrite")

        # Physical row order must survive both row-group and chunk boundaries.
        source = root / "multi-group.edf"
        fixture(source, "EDF+D", records=2200)
        multi = root / "multi-group.lsf"
        run(luna, source, f"WRITE-LSF out={multi}")
        run(luna, multi, f"WRITE edf={root / 'multi-group-roundtrip'} EDF+D")
        assert read_edf(source) == read_edf(root / "multi-group-roundtrip.edf")
        script = ("READ & EPOCH len=10 & MASK mask-epoch=3 & RE & FLIP sig=C3 & "
                  "STATS sig=C3,C4,SLOW epoch & PSD sig=C3,C4")
        assert results(luna, multi, root / "multi-dense.db", "sample-store=dense", "dense-quantize-updates=T",
                       script=script) == results(luna, multi, root / "multi-record.db", script=script)
        print("PASS row-group and chunk boundaries, mask/restructure, quantized update, and PSD in both stores")

        # Sample-list input, references to external annotations and masking.
        annot = root / "external.annot"
        annot.write_text("event\t.\t.\t10\t12\t.\n")
        sample_list = root / "input.lst"
        sample_list.write_text(f"subject\t{root / 'EDF.edf'}\t{annot}\n")
        bundle = root / "annotated.lsf"
        output_list = root / "output.lst"
        run(luna, sample_list, f"WRITE-LSF out={bundle} sample-list={output_list} with-annots")
        assert output_list.read_text().strip() == f"subject\t{bundle}\t{annot}"
        run(luna, output_list, "STATS sig=C3")
        script = "EPOCH len=10 & MASK if=event & RE & STATS sig=C3"
        assert results(luna, output_list, root / "annotations-dense.db", "sample-store=dense", script=script) == \
            results(luna, output_list, root / "annotations-record.db", script=script)
        for label, path in [("edf", root / "EDF.edf"), ("lsf", bundle)]:
            target = root / ("masked-" + label)
            run(luna, path, f"EPOCH len=10 & MASK mask-epoch=3 & WRITE edf={target} EDF+D")
        assert read_edf(root / "masked-edf.edf") == read_edf(root / "masked-lsf.edf")
        masked_bundle = root / "masked.lsf"
        run(luna, root / "EDF.edf", f"EPOCH len=10 & MASK mask-epoch=3 & WRITE-LSF out={masked_bundle}")
        run(luna, masked_bundle, f"WRITE edf={root / 'masked-roundtrip'} EDF+D")
        assert read_edf(root / "masked-edf.edf") == read_edf(root / "masked-roundtrip.edf")
        print("PASS external annotation/sample-list and mask/restructure equivalence")

        filters = {"blocked": "lowpass=12 order=20 fft-block=128",
                   "whole": "lowpass=12 order=20 fft-block=0",
                   "direct": "lowpass=12 order=20 fft=F",
                   "butterworth": "lowpass=12 butterworth=4",
                   "chebyshev": "lowpass=12 chebyshev=4,0.5",
                   "gaussian": "ngaus=12,2"}
        for name, options in filters.items():
            script = ("READ & EPOCH len=10 & MASK mask-epoch=3 & RE & "
                      f"FILTER sig=C3 {options} & STATS sig=C3,C4 epoch")
            record = results(luna, root / "EDF.edf", root / f"filter-{name}-record.db", script=script)
            dense = results(luna, bundle, root / f"filter-{name}-dense.db", "sample-store=dense",
                            "dense-quantize-updates=T", script=script)
            assert dense == record, name
        print("PASS FILTER variants after RE with both sample stores")

        # Exercise default Kaiser settings and independent edges through the CLI.
        raw = root / "EDF.edf"
        bandpass = "FILTER sig=C3,C4 bandpass=0.3,25"
        explicit = results(luna, raw, root / "kaiser-explicit.db",
                           script=bandpass + " tw=0.15,5 ripple=0.01,0.01 & STATS sig=C3,C4")
        for name, options in [("default", ""), ("kaiser", " kaiser"),
                              ("tw-only", " tw=0.15,5"), ("ripple-only", " ripple=0.01"),
                              ("broadcast", " tw=0.15,5 ripple=0.01")]:
            assert results(luna, raw, root / f"kaiser-{name}.db",
                           script=bandpass + options + " & STATS sig=C3,C4") == explicit, name
        log = run(luna, raw, bandpass).stderr
        summary = r"^  Kaiser FIR band-pass, zero phase, order \d+, fs (\d+) Hz, -3 dB at ([0-9.]+)(?: and ([0-9.]+))? Hz$"
        edges = re.findall(summary, log, re.MULTILINE)
        assert len(edges) == 1, log
        rate, low, high = map(float, edges[0])
        assert rate == 64 and 0.3 < low < 0.4 and 23 < high < 25, edges
        assert "Kaiser FIR band-pass" not in run(luna, raw, bandpass + " silent").stderr
        log = run(luna, raw, "RESAMPLE sig=C4 sr=32 & " + bandpass).stderr
        edges = re.findall(summary, log, re.MULTILINE)
        assert sorted(rate for rate, _, _ in edges) == ["32", "64"], log

        # [1/4, 1/2, 1/4] has gain (1 + cos(2*pi*f/fs))/2.
        taps = root / "taps.txt"
        taps.write_text("0.25\n0.5\n0.25\n")
        log = run(luna, raw, f"FILTER sig=C3 file={taps}").stderr
        half_power = re.search(r"^  External FIR, zero phase, order 2, fs 64 Hz, -3 dB at ([0-9.]+) Hz$",
                               log, re.MULTILINE)
        assert half_power, log
        assert math.isclose(float(half_power[1]), 64 * math.acos(math.sqrt(2) - 1) / (2 * math.pi), abs_tol=0.006)
        log = run(luna, raw, "FILTER sig=C3 lowpass=12 butterworth=4").stderr
        assert "Butterworth IIR low-pass, order 4, fs 64 Hz, -3 dB at 12 Hz" in log
        log = run(luna, raw, "FILTER sig=C3 lowpass=12 chebyshev=4,0.5").stderr
        assert "Chebyshev IIR low-pass, order 4, fs 64 Hz, design edge 12 Hz, epsilon 0.5" in log
        run(luna, raw, "FILTER sig=C3 bandstop=12,20 tw=1,2 ripple=0.01")
        run(luna, raw, bandpass + " tw=0", fail=True, error="Kaiser transition width")
        print("PASS Kaiser defaults, split edges, and console filter summaries")

        # Omitted fft-block sizes the transform from the kernel and trace length.
        for path, order, override, fft_length, block in [
                (raw, 20, "", 8192, 5120),
                (multi, 20, "", 65536, 65496),
                (multi, 10000, "", 131072, 111072),
                (raw, 20, " fft-block=128", 256, 128),
                (multi, 20, " fft-block=0", 524288, 281600)]:
            log = run(luna, path, f"FILTER sig=C3 lowpass=12 order={order} timing{override}").stderr
            assert f"FIR FFT length {fft_length}, block {block} output samples" in log, log
        print("PASS automatic FIR FFT sizing and explicit block overrides")

        discovery = root / "discovery"
        discovery.mkdir()
        shutil.copytree(bundle, discovery / "sleep.lsf")
        found = subprocess.run([str(luna), "--build", str(discovery)], capture_output=True, text=True, check=True)
        assert found.stdout.strip().split("\t")[:2] == ["sleep", str(discovery / "sleep.lsf")]

        # Exercise SQL/path quoting and EDF's valid negative calibration slope.
        source = root / "inverted.edf"
        fixture(source, inverted=True)
        spaced = root / "recording space.lsf"
        quoted = root / "recording's space.lsf"
        run(luna, source, f'WRITE-LSF out="{spaced}"')
        # The shared command parser treats nested single/double quotes specially;
        # rename to exercise literal apostrophes in the reader's SQL path too.
        spaced.rename(quoted)
        run(luna, quoted, f"WRITE edf={root / 'inverted-roundtrip'}")
        assert read_edf(source) == read_edf(root / "inverted-roundtrip.edf")
        assert results(luna, quoted, root / "inverted-dense.db", "sample-store=dense") == \
            results(luna, quoted, root / "inverted-record.db")
        print("PASS sample-list discovery, quoted paths and descending physical calibration")

        # LSF timing itself must never pass through double, even above 2**53.
        large = root / "large-time.lsf"
        shutil.copytree(root / "EDFD.lsf", large)
        manifest = large / "manifest.txt"
        lines = manifest.read_text().splitlines()
        fields = lines[1].split()
        onset_start = 9 + int(fields[6])
        nr = int(fields[1])
        expected = [int(t) + 9007199254740993 for t in lines[onset_start:onset_start + nr]]
        lines[onset_start:onset_start + nr] = list(map(str, expected))
        manifest.write_text("\n".join(lines) + "\n")
        rewritten = root / "large-time-rewritten.lsf"
        run(luna, large, f"WRITE-LSF out={rewritten}")
        actual = (rewritten / "manifest.txt").read_text().splitlines()
        assert list(map(int, actual[onset_start:onset_start + nr])) == expected
        print("PASS exact uint64 timing above 2**53")

        # Version, count, schema/file and onset validation; no partial success.
        for name, mutate, error in [
            ("prerelease-version", lambda s: s.replace("LUNA_LSF 1", "LUNA_LSF 2", 1), "unsupported LSF version"),
            ("unknown-version", lambda s: s.replace("LUNA_LSF 1", "LUNA_LSF 99", 1), "unsupported LSF version"),
            ("truncated", lambda s: s[:50], "LSF"),
            ("onset", lambda s: s.rsplit("\n", 4)[0] + "\n0\n0\nEND\n", "record onsets"),
        ]:
            damaged = root / (name + ".lsf")
            shutil.copytree(bundle, damaged)
            manifest = damaged / "manifest.txt"
            manifest.write_text(mutate(manifest.read_text()))
            run(luna, damaged, "HEADERS", fail=True, error=error)
        damaged = root / "missing.lsf"
        shutil.copytree(bundle, damaged)
        next(damaged.glob("*.parquet")).unlink()
        run(luna, damaged, "HEADERS", fail=True, error="could not read LSF")
        damaged = root / "wrong-schema.lsf"
        shutil.copytree(bundle, damaged)
        shutil.copyfile(damaged / "grid-1.parquet", damaged / "grid-128.parquet")
        run(luna, damaged, "HEADERS", fail=True, error="schema")
        damaged = root / "wrong-count.lsf"
        shutil.copytree(bundle, damaged)
        manifest = damaged / "manifest.txt"
        lines = manifest.read_text().splitlines()
        fields = lines[1].split()
        fields[1] = str(int(fields[1]) + 1)
        lines[1] = " ".join(fields)
        lines.insert(-1, "80000000000")
        manifest.write_text("\n".join(lines) + "\n")
        for mode in ("record", "dense"):
            run(luna, damaged, "STATS", f"sample-store={mode}", fail=True, error="sample count mismatch")
        run(luna, bundle, "STATS", "sample-store=dense", "digital=T", fail=True, error="requires physical samples")
        print("PASS malformed/incomplete bundle rejection and overwrite protection")
    print("All LSF integration checks passed")


if __name__ == "__main__":
    main()
