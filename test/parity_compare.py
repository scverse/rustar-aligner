#!/usr/bin/env python3
"""Compare a STAR output directory with a rustar-aligner one (used by parity_suite.sh).

  parity_compare.py index STAR_DIR RUSTAR_DIR NAME   genome index files, byte for byte
  parity_compare.py align STAR_DIR RUSTAR_DIR NAME   every alignment output

Alignment records are compared as a multiset per read (samtools view), because with more
than one thread STAR writes reads in a thread-dependent order. Tables are compared line by
line: IDENTICAL (same bytes), SAME-SET (same lines, different order) or DIFFER.
"""
import collections
from contextlib import closing
import filecmp
import gzip
import heapq
from itertools import zip_longest
import os
import subprocess
import sys
import tempfile

# Differ by design: command line, version strings, paths.
INDEX_SKIP = {"Log.out", "genomeParameters.txt"}
LOG_SKIP = ("Started job on", "Started mapping on", "Finished on", "Mapping speed")
BAMS = ["Aligned.out.sam", "Aligned.out.bam", "Aligned.sortedByCoord.out.bam",
        "Aligned.toTranscriptome.out.bam"]
TABLES = ["SJ.out.tab", "ReadsPerGene.out.tab", "Chimeric.out.junction"]


def timing(path):
    try:
        wall, rss = open(path).read().split()[-2:]
        return f"{float(wall):.1f} s, {int(rss) / 1024:.0f} MB"
    except (OSError, ValueError):
        return "n/a"


def records(path):
    cmd = ["samtools", "view", path]
    # Keep stderr out of the pipe so a noisy child cannot block stdout.
    with tempfile.TemporaryFile(mode="w+") as err, subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=err, text=True) as proc:
        try:
            # Finish the last line of each block before splitting it.
            while chunk := proc.stdout.read(64 * 1024):
                yield from (chunk + proc.stdout.readline()).splitlines()
        except BaseException:
            # Stop the child if either stream fails or the caller stops early.
            proc.kill()
            raise
        if proc.wait():
            err.seek(0)
            raise subprocess.CalledProcessError(proc.returncode, cmd, stderr=err.read())


def adjust(delta, line, step):
    count = delta.get(line, 0) + step
    if count:
        delta[line] = count
    else:
        del delta[line]


def record_summary(n_a, n_b, reads_a, delta):
    # Each match consumes two lines. Names unique to b are all in delta.
    same = (n_a + n_b - sum(map(abs, delta.values()))) // 2
    differ = {line.partition("\t")[0] for line in delta}
    n_reads = len(reads_a) + len(differ - reads_a)
    examples = heapq.nsmallest(3, differ)
    return (f"records {n_a}/{n_b}, identical {same}; reads {n_reads}, "
            f"differing {len(differ)}" + (f" (e.g. {', '.join(examples)})" if differ else ""))


def record_reports(a, b, include_masked=False):
    # Each line includes its read name. Keep only unmatched copies:
    # positive counts for a, negative for b. Order does not affect the result.
    delta = {}
    reads_a = set()
    flags = set()
    n_a = n_b = 0
    with closing(records(a)) as left, closing(records(b)) as right:
        for x, y in zip_longest(left, right):
            if x is not None:
                n_a += 1
                if include_masked:
                    fields = x.split("\t", 2)
                    reads_a.add(fields[0])
                    # Every exact match occurs on the left. Check its flag
                    # even though the row won't be in delta.
                    flags.add(fields[1] if len(fields) > 1 else "")
                else:
                    reads_a.add(x.partition("\t")[0])
            if y is not None:
                n_b += 1
            if x == y:
                continue
            if x is not None:
                adjust(delta, x, 1)
            if y is not None:
                adjust(delta, y, -1)

    yield record_summary(n_a, n_b, reads_a, delta)
    if include_masked:
        # Every exact match is still a match after masking. Only unmatched
        # rows can cancel further.
        for flag in flags:
            int(flag)
        masked = {}
        while delta:
            line, count = delta.popitem()
            fields = line.split("\t", 2)
            fields[1] = str(int(fields[1]) & ~0x100)
            adjust(masked, "\t".join(fields), count)
        yield record_summary(n_a, n_b, reads_a, masked)


def lines(path):
    with (gzip.open if path.endswith(".gz") else open)(path, "rt") as f:
        return f.read().splitlines()


def compare_lines(a, b):
    la, lb = lines(a), lines(b)
    if la == lb:
        verdict = "IDENTICAL"
    elif collections.Counter(la) == collections.Counter(lb):
        verdict = "SAME-SET"
    else:
        verdict = "DIFFER"
    same = sum((collections.Counter(la) & collections.Counter(lb)).values())
    return f"{verdict} (lines {len(la)}/{len(lb)}, shared {same})"


def walk(d):
    return {os.path.relpath(os.path.join(r, f), d)
            for r, _, fs in os.walk(d) for f in fs}


def index(a, b, name):
    files = sorted(f for f in walk(a) if f not in INDEX_SKIP)
    differ = [f for f in files
              if not os.path.exists(os.path.join(b, f))
              or not filecmp.cmp(os.path.join(a, f), os.path.join(b, f), shallow=False)]
    print(f"== index {name}: {len(files) - len(differ)}/{len(files)} files identical"
          + (f", differ: {' '.join(differ)}" if differ else ""))
    print(f"   STAR {timing(a + '.time')}; rustar-aligner {timing(b + '.time')}")


def align(a, b, name):
    print(f"== {name}")
    print(f"   STAR {timing(os.path.join(a, 'time.txt'))}; "
          f"rustar-aligner {timing(os.path.join(b, 'time.txt'))}")
    for f in BAMS:
        pa, pb = os.path.join(a, f), os.path.join(b, f)
        if not os.path.exists(pa):
            continue
        if not os.path.exists(pb):
            print(f"   {f}: missing from rustar-aligner")
            continue
        # Also compare without the primary assignment (DIVERGENCE.md 1.1).
        include_masked = f == "Aligned.toTranscriptome.out.bam"
        for i, report in enumerate(record_reports(pa, pb, include_masked)):
            label = " ignoring the 0x100 flag" if i else ""
            print(f"   {f}{label}: {report}")
    for f in TABLES:
        pa, pb = os.path.join(a, f), os.path.join(b, f)
        if os.path.exists(pa):
            print(f"   {f}: {compare_lines(pa, pb) if os.path.exists(pb) else 'missing'}")
    la = [x for x in lines(os.path.join(a, "Log.final.out")) if not x.strip().startswith(LOG_SKIP)]
    lb = [x for x in lines(os.path.join(b, "Log.final.out")) if not x.strip().startswith(LOG_SKIP)]
    diff = [f"{x.split('|')[0].strip()}: {x.split('|')[1].strip()} vs {y.split('|')[1].strip()}"
            for x, y in zip(la, lb) if x != y and "|" in x and "|" in y]
    print("   Log.final.out: " + ("identical" if la == lb else "; ".join(diff) or "differs"))
    for tool, log in (("STAR", la), ("rustar-aligner", lb)):
        n = next((x.split("|")[1].strip() for x in log if "Number of input reads" in x), "")
        if n == "0":  # a --readFilesCommand that read nothing still exits 0
            print(f"   WARNING: {tool} read 0 reads; check --readFilesCommand ({name})")
    sa = os.path.join(a, "Solo.out")
    if os.path.isdir(sa):
        sb = os.path.join(b, "Solo.out")
        fa, fb = walk(sa), walk(sb) if os.path.isdir(sb) else set()
        differ = sorted(f for f in fa & fb if not filecmp.cmp(
            os.path.join(sa, f), os.path.join(sb, f), shallow=False))
        same = len(fa & fb) - len(differ)
        print(f"   Solo.out: {same}/{len(fa)} files identical"
              + (f"; differ: {' '.join(differ)}" if differ else "")
              + (f"; only STAR: {' '.join(sorted(fa - fb))}" if fa - fb else "")
              + (f"; only rustar-aligner: {' '.join(sorted(fb - fa))}" if fb - fa else ""))


if __name__ == "__main__":
    if len(sys.argv) != 5 or sys.argv[1] not in ("index", "align"):
        sys.exit(__doc__)
    {"index": index, "align": align}[sys.argv[1]](*sys.argv[2:])
