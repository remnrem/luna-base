#!/usr/bin/env python3
"""Check that macOS binaries run on MACOSX_DEPLOYMENT_TARGET.

Fails if any binary records a newer minimum macOS (LC_BUILD_VERSION minos, or
LC_VERSION_MIN_MACOSX) than the target, or if the build log contains linker
warnings that an object or library was built for a newer macOS (a dependency
not built with the target, which would fail at run time on older releases).

  python3 scripts/ci/check_macos_minos.py luna destrat [--log build.log]
"""

import argparse
import os
import re
import subprocess
import sys


def version(text):
    return tuple(int(x) for x in text.split("."))


def minimum_macos(path):
    lines = subprocess.check_output(["otool", "-l", path], text=True).splitlines()
    found = []
    for i, line in enumerate(lines):
        cmd = line.strip()
        if cmd in ("cmd LC_BUILD_VERSION", "cmd LC_VERSION_MIN_MACOSX"):
            field = "minos" if cmd.endswith("LC_BUILD_VERSION") else "version"
            for following in lines[i + 1:i + 8]:
                parts = following.split()
                if len(parts) == 2 and parts[0] == field:
                    found.append(parts[1])
                    break
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binaries", nargs="+")
    parser.add_argument("--log", help="build log to scan for 'built for newer macOS' warnings")
    parser.add_argument("--target", default=os.environ.get("MACOSX_DEPLOYMENT_TARGET"))
    args = parser.parse_args()
    if not args.target:
        sys.exit("MACOSX_DEPLOYMENT_TARGET is not set")
    target = version(args.target)
    failed = False
    for path in args.binaries:
        found = minimum_macos(path)
        if not found:
            print(f"{path}: no minimum macOS version recorded")
            failed = True
            continue
        newest = max(found, key=version)
        ok = version(newest) <= target
        print(f"{path}: minimum macOS {newest} ({'ok' if ok else 'NEWER THAN ' + args.target})")
        failed |= not ok
    if args.log:
        with open(args.log, encoding="utf-8", errors="replace") as f:
            # ld wordings: "built for newer macOS version", "built for newer
            # 'macOS' version (15.0)", "which was built for newer version 15.0"
            newer = [l.rstrip() for l in f if re.search(r"built for newer\b", l)]
        for line in newer[:20]:
            print("linker:", line)
        if newer:
            print(f"{len(newer)} object(s) or librar(ies) built for a newer macOS than {args.target}")
            failed = True
    if failed:
        sys.exit(1)
    print(f"all binaries run on macOS {args.target} or later")


if __name__ == "__main__":
    main()
