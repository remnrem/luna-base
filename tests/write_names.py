#!/usr/bin/env python3
"""Exercise WRITE filename resolution and read back the resulting EDF/EDFZ files."""
import argparse
from pathlib import Path
import tempfile

from lsf_roundtrip import fixture, read_edf, run


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--luna", type=Path, default=Path("./luna"))
    luna = parser.parse_args().luna.resolve()
    with tempfile.TemporaryDirectory(prefix="luna-write-names-") as tmp:
        root = Path(tmp)
        source = root / "source.edf"
        fixture(source)
        expected = read_edf(source)
        cases = [
            ("shorthand", f"edfz={root / 'x1'}", root / "x1.edfz"),
            ("bare flag", f"edf={root / 'x2'} edfz", root / "x2.edfz"),
            ("true flag", f"edf={root / 'x3'} edfz=T", root / "x3.edfz"),
            ("false flag", f"edf={root / 'plain'} edfz=F", root / "plain.edf"),
            ("directory", f"edf-dir={root / 'dir'} edfz", root / "dir/source.edfz"),
            ("directory shorthand", f"edf-dir={root / 'short'} edfz=x6", root / "short/x6.edfz"),
            ("directory explicit", f"edf-dir={root / 'explicit'} edf=x7 edfz", root / "explicit/x7.edfz"),
            ("directory tagged", f"edf-dir={root / 'tagged'} edf-tag=test edfz", root / "tagged/source-test.edfz"),
            ("explicit path override", f"edf={root / 'unused/x9'} edf-dir={root / 'override'} edfz", root / "override/x9.edfz"),
            ("shorthand path override", f"edfz={root / 'unused/x10'} edf-dir={root / 'override2'}", root / "override2/x10.edfz"),
            ("edf suffix", f"edf={root / 'x11.edf'} edfz", root / "x11.edfz"),
            ("edfz suffix", f"edfz={root / 'x12.edfz'}", root / "x12.edfz"),
            ("name starting false", f"edfz={root / 'false-signal'}", root / "false-signal.edfz"),
            ("ordinary directory", f"edf-dir={root / 'plain-dir'}", root / "plain-dir/source.edf"),
            ("ordinary tag", f"edf-tag=copy", root / "source-copy.edf"),
            ("compressed tag", f"edf-tag=compressed edfz", root / "source-compressed.edfz"),
        ]
        for i, (label, options, target) in enumerate(cases):
            sample_list = root / f"case-{i}.lst"
            run(luna, source, f"WRITE {options} sample-list={sample_list}")
            assert target.is_file(), (label, target)
            assert sample_list.read_text().strip().split("\t")[1] == str(target)
            if target.suffix == ".edfz":
                converted = root / f"converted-{i}"
                run(luna, target, f"WRITE edf={converted}")
                actual = read_edf(converted.with_suffix(".edf"))
            else:
                actual = read_edf(target)
            assert actual == expected, (label, "EDF payload/header round trip mismatch")
            print(f"PASS {label}: {target.name}")
        run(luna, source, "WRITE edf=a edfz=b", fail=True, error="either edf= or edfz=")
        assert not list(root.rglob("*.edf.edfz"))
    print("All WRITE naming checks passed")


if __name__ == "__main__":
    main()
