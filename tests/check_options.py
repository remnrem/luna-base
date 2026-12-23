#!/usr/bin/env python3
"""Check that the global options listed by 'luna -h options' (optdefs.cpp) are the
ones Luna handles: every option in cmd_t::parse_special() (eval.cpp) must be
listed, and nothing else may be, other than those in ELSEWHERE.

    python3 tests/check_options.py [--luna ./luna]
"""
import argparse
from collections import Counter
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

# Handled outside parse_special(): option -> file, and the text that shows it
ELSEWHERE = {
    "workers": ("main.cpp", 'vars.find("workers")'),
    "start-file": ("main.cpp", 'vars.find( "start-file" )'),
    "detect-times": ("main.cpp", 'vars.find( "detect-times" )'),
    "add": ("helper/helper.cpp", 'vars.find( "add" )'),
}

# Reserved names (cmd_t::register_specials) that Luna currently ignores
IGNORED = {"annots", "annots-file", "annots-files", "annot-files",
           "annot-folder", "annots-folder", "no-epoch-check"}


def read(name):
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--luna", help="also check that this binary lists every option")
    args = parser.parse_args()

    source = re.sub(r"^\s*//.*$", "", read("eval.cpp"), flags=re.M)
    start = source.index("void cmd_t::parse_special(")
    body = source[start:source.index("\n}\n", start)]
    handled = set(re.findall(r'iequals\(\s*tok0\s*,\s*"([^"]+)"', body))
    specials = set(re.findall(r'specials\.insert\(\s*"([^"]+)"', source))
    names = re.findall(r'^\s*add\(\s*"[^"]*"\s*,\s*"([^"]+)"', read("optdefs.cpp"), flags=re.M)
    listed = set(names)
    assert len(handled) > 100 and len(listed) > 100, "could not parse the sources"

    problems = []
    def report(what, options):
        if options:
            problems.append(f"{what}: {', '.join(sorted(options))}")
    report("handled in parse_special() but not in optdefs.cpp", handled - listed)
    report("in optdefs.cpp but not handled", listed - handled - set(ELSEWHERE))
    report("reserved in register_specials() but not in optdefs.cpp", specials - listed - IGNORED)
    report("in optdefs.cpp more than once", {n for n, count in Counter(names).items() if count > 1})
    report("no longer handled where ELSEWHERE says",
           {o for o, (name, text) in ELSEWHERE.items() if text not in read(name)})
    report("now handled, so remove from IGNORED", handled & IGNORED)
    if args.luna:
        shown = subprocess.run([args.luna, "-h", "options"], stdout=subprocess.PIPE, check=True).stdout.decode()
        report("not shown by 'luna -h options'", listed - set(re.findall(r"^  (\S+) ", shown, flags=re.M)))
    if problems:
        sys.exit("option list is out of date:\n  " + "\n  ".join(problems))
    print(f"all {len(listed)} global options are listed.")


if __name__ == "__main__":
    main()
