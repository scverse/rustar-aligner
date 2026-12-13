#!/usr/bin/env python3
"""Time the parity comparison against a git revision on generated text.

    python3 test/bench_parity_compare.py origin/main
    python3 test/bench_parity_compare.py origin/main --case dual

The stand-in for samtools just copies the input, so this measures the comparison
including process startup and pipe I/O, without any decoding. Linux and macOS.
"""
import argparse
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile
import time


def write_rows(path, order, change_every=0, flip_flags=False):
    with path.open("w") as out:
        for i in order:
            key = i // 2
            flag = (i % 4) * 64
            if flip_flags and i % 5 == 0:
                flag |= 0x100
            value = "X" if change_every and i % change_every == 0 else "Y"
            out.write(f"key-{key:09d}\t{flag}\t{value}\t{key % 128}\t"
                      + "item0001\t" * 20 + "end\n")


def inputs(root, n, case):
    for folder in (root / "a", root / "b"):
        folder.mkdir()
        (folder / "Log.final.out").touch()
    name = "Aligned.toTranscriptome.out.bam" if case == "dual" else "Aligned.out.sam"
    order = list(range(n))
    write_rows(root / "a" / name, order)
    rng = random.Random(42)
    if case in ("mixed", "dual"):
        # Local reordering plus missing, extra and changed rows.
        for start in range(0, n, 4096):
            block = order[start:start + 4096]
            order[start:start + 4096] = rng.sample(block, len(block))
        del order[::197]
        order.extend(range(n, n + n // 250))
        write_rows(root / "b" / name, order, change_every=101, flip_flags=case == "dual")
    elif case == "shuffled":
        rng.shuffle(order)
        write_rows(root / "b" / name, order)
    else:
        write_rows(root / "b" / name, order, change_every=1)


def measure(root, script):
    # A fresh interpreter per run gives each comparison its own peak RSS.
    code = """import resource, runpy, sys
sys.argv = [sys.argv[1], 'align', 'a', 'b', 'bench']
runpy.run_path(sys.argv[0], run_name='__main__')
print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
"""
    start = time.perf_counter()
    output = subprocess.check_output([sys.executable, "-B", "-c", code, script],
                                     cwd=root, text=True)
    elapsed = time.perf_counter() - start
    report, rss = output.rstrip("\n").rsplit("\n", 1)
    return report, elapsed, int(rss) / (1024**2 if sys.platform == "darwin" else 1024)


def main(root):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", help="git revision to compare against")
    parser.add_argument("--case", choices=("mixed", "dual", "shuffled", "disjoint"), default="mixed")
    parser.add_argument("--rows", type=int, default=500_000)
    args = parser.parse_args()
    if args.rows < 1:
        parser.error("--rows must be positive")

    current = Path(__file__).resolve().with_name("parity_compare.py")
    base = root / "base.py"
    base.write_bytes(subprocess.check_output(
        ["git", "show", f"{args.base}:test/parity_compare.py"], cwd=current.parent.parent))
    tool = root / "samtools"
    tool.write_text('#!/bin/sh\n[ "$1" = view ] || exit 2\nexec cat "$2"\n')
    tool.chmod(0o755)
    os.environ["PATH"] = str(root) + os.pathsep + os.environ["PATH"]
    inputs(root, args.rows, args.case)

    reports = set()
    samples = {base: [], current: []}
    for i in range(6):
        os.environ["PYTHONHASHSEED"] = str(i + 1)
        for script in ((current, base) if i % 2 else (base, current)):
            report, elapsed, rss = measure(root, script)
            if report.count(": records ") != (2 if args.case == "dual" else 1):
                sys.exit(f"Unexpected report: {report}")
            reports.add(report)
            if len(reports) != 1:
                sys.exit(f"Reports differ: {reports}")
            samples[script].append((elapsed, rss))
    print(reports.pop())
    for script, values in samples.items():
        seconds, memory = map(statistics.median, zip(*values))
        print(f"{script.name} (6 runs, medians): {seconds:.3f} s, {memory:.1f} MiB peak Python RSS")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        main(Path(tmp))
