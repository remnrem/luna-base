"""Time Luna FFT workloads on one EDF, alternating build order between runs."""

import argparse
import os
from pathlib import Path
from statistics import median
import subprocess
import time


DEFAULT_COMMANDS = (
    "PSD spectrum", "MTM", "COH", "PSI",
    "FILTER bandpass=1,25 tw=1 ripple=0.01", "SPINDLES fc=12,13.5",
)


def elapsed_ms(binary, threads, edf, sig, command):
    args = [str(binary.resolve()), str(edf)]
    if sig:
        args.append("sig=" + sig)
    args.extend(["-s", command])
    env = dict(os.environ, LUNA_FFT_THREADS=str(threads))
    start = time.perf_counter()
    result = subprocess.run(args, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    elapsed = 1000 * (time.perf_counter() - start)
    if result.returncode or b"all of which passed" not in result.stderr:
        raise SystemExit(f"{binary} failed running {command}\n" +
                         result.stderr.decode(errors="replace")[-2000:])
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edf", type=Path)
    parser.add_argument("binaries", type=Path, nargs="+")
    parser.add_argument("--sig", help="comma-separated channel labels")
    parser.add_argument("--threads", type=int, nargs="+", default=[1],
                        help="thread limits to try for each binary (PocketFFT only)")
    parser.add_argument("--runs", type=int, default=5, help="timed runs after one warmup")
    parser.add_argument("--command", action="append", help="override default commands, repeatable")
    args = parser.parse_args()
    if args.runs < 1 or min(args.threads) < 1:
        parser.error("runs and thread limits must be positive")

    variants = [(exe, n) for exe in args.binaries for n in args.threads]
    print("command\tbinary\tthread_limit\tmedian_ms\tmin_ms\tmax_ms")
    for command in args.command or DEFAULT_COMMANDS:
        samples = {variant: [] for variant in variants}
        for trial in range(args.runs + 1):
            for exe, n in (variants if trial % 2 == 0 else reversed(variants)):
                ms = elapsed_ms(exe, n, args.edf, args.sig, command)
                if trial:
                    samples[exe, n].append(ms)
        for (exe, n), times in samples.items():
            print(command, exe, n, f"{median(times):.2f}", f"{min(times):.2f}",
                  f"{max(times):.2f}", sep="\t", flush=True)


if __name__ == "__main__":
    main()
