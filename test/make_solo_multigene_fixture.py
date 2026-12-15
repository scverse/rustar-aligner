#!/usr/bin/env python3
"""Tiny STARsolo fixture for `--soloMultiMappers` multi-gene UMIs.

One 9 kb contig with single-exon + strand genes: A-D overlapping in a chain,
G inside A∩B, and E/F a paralog pair (F is a copy of E). Cell 0 holds the
hand-made cases (UMIs whose reads hit {A,B} and {B,C}, {A,B} and {C,D}, a UMI
shared with unique-gene reads, one that only 1MM_CR folds into another);
cells 1-3 are seeded random mixtures. The expected rows for cell 0 are in
`multi_gene_umis_match_star_on_the_fixture` (src/solo/count.rs).

    python3 test/make_solo_multigene_fixture.py OUTDIR

Writes genome.fa, genes.gtf, wl.txt, R1.fq (CB16+UMI10) and R2.fq (cDNA 90 bp).
Index with --genomeSAindexNbases 5 --sjdbOverhang 89 and run with
--soloType CB_UMI_Simple --soloCBwhitelist wl.txt --soloUMIlen 10
--soloBarcodeReadLength 0 --soloFeatures Gene GeneFull
--soloMultiMappers Uniform PropUnique EM Rescue, plus the --soloUMIdedup and
--soloUMIfiltering under test.
"""
import random, sys, os

out = sys.argv[1]
rng = random.Random(7)
L = 9000
g = [rng.choice("ACGT") for _ in range(L)]
para = g[7000:7400]
g[8000:8400] = para  # F is a copy of E
genome = "".join(g)

# name, start, end (1-based inclusive), all + strand single exon
genes = [("A", 1001, 2000), ("B", 1501, 4000), ("C", 3501, 5000), ("D", 4501, 6000),
         ("E", 7001, 7400), ("F", 8001, 8400), ("G", 1601, 1900)]
regions = {"A": (1001, 1500), "AB": (1501, 1600), "ABG": (1601, 1900), "B": (2001, 3500), "BC": (3501, 4000),
           "C": (4001, 4500), "CD": (4501, 5000), "D": (5001, 6000), "EF": (7001, 7400)}
RL = 90

def read_in(region):
    s, e = regions[region]
    p = rng.randint(s, e - RL + 1)
    return genome[p - 1:p - 1 + RL]

def umi(i):
    return "".join("ACGT"[(i >> (2 * k)) & 3] for k in range(10))

def mm1(u):
    return u[:-1] + ("A" if u[-1] != "A" else "C")

cbs = ["AAACCTGAGAAACCAT", "AAACCTGAGAAACCGC", "AAACCTGAGAAACCTA", "AAACCTGAGAAACGAG"]
reads = []  # (cb, umi, region)

# Cell 0: the hand-made cases.
c = cbs[0]
reads += [(c, umi(1), "AB"), (c, umi(1), "BC")]                    # {A,B}&{B,C} -> {B}
reads += [(c, umi(2), "AB"), (c, umi(2), "CD")]                    # no common gene
reads += [(c, umi(3), "A"), (c, umi(3), "AB")]                     # UMI also unique-gene
reads += [(c, umi(4), "AB"), (c, umi(4), "AB")]                    # same set twice
reads += [(c, umi(5), "EF")]                                       # paralogs
reads += [(c, umi(6), "B"), (c, umi(6), "B"), (c, mm1(umi(6)), "B")]   # 1MM_CR folds umi6' into umi6
reads += [(c, mm1(umi(6)), "BC")]                                  # skipped raw, kept after CR
reads += [(c, umi(7), "BC"), (c, umi(7), "BC"), (c, umi(7), "CD")]  # {B,C}&{C,D} -> {C}
reads += [(c, umi(8), "ABG"), (c, umi(8), "ABG")]                 # three genes
for i in range(20, 30):
    reads.append((c, umi(i), rng.choice(["A", "B", "C", "D"])))

# Cells 1-3: random mixtures.
for ci, c in enumerate(cbs[1:]):
    for i in range(100 + 100 * ci, 160 + 100 * ci):
        n = rng.choice([1, 1, 2, 2, 3])
        for _ in range(n):
            reads.append((c, umi(i), rng.choice(list(regions))))
    # some UMIs shared between unique and ambiguous reads
    for i in range(100 + 100 * ci, 110 + 100 * ci):
        reads.append((c, umi(i), rng.choice(["AB", "ABG", "BC", "CD", "EF"])))

rng.shuffle(reads)
os.makedirs(out, exist_ok=True)
with open(f"{out}/genome.fa", "w") as f:
    f.write(">chrT\n")
    for i in range(0, L, 60):
        f.write(genome[i:i + 60] + "\n")
with open(f"{out}/genes.gtf", "w") as f:
    for n, s, e in genes:
        attr = f'gene_id "g{n}"; transcript_id "t{n}"; gene_name "{n}";'
        for feat in ("gene", "transcript", "exon"):
            a = attr if feat != "gene" else f'gene_id "g{n}"; gene_name "{n}";'
            f.write(f"chrT\tfx\t{feat}\t{s}\t{e}\t.\t+\t.\t{a}\n")
with open(f"{out}/wl.txt", "w") as f:
    f.write("\n".join(cbs) + "\n")
with open(f"{out}/R1.fq", "w") as f1, open(f"{out}/R2.fq", "w") as f2:
    for k, (c, u, r) in enumerate(reads):
        s = read_in(r)
        f1.write(f"@r{k}\n{c}{u}\n+\n{'I' * 26}\n")
        f2.write(f"@r{k}\n{s}\n+\n{'I' * RL}\n")
print(len(reads), "reads")
