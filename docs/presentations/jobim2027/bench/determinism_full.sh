#!/bin/bash
# Is each tool's output the same at 1, 4, 8, 16 threads, and across two 16-thread runs? Full human genome,
# first 2 M pairs of ERR188021, --quantMode TranscriptomeSAM, SAM output. Every run is compared with that tool's 1-thread run.
F=${WORK:?set WORK to the benchmark work directory}/full; O=$F/det; mkdir -p $O; CSV=$F/res/determinism.csv
echo "tool,threads,rep,file,byte_identical,same_records,records,primary_differs" > $CSV
for t in star rustar; do
  b=/opt/homebrew/bin/STAR; [ $t = rustar ] && b=${WORK:?set WORK to the benchmark work directory}/main-target/release/rustar-aligner
  for run in 1:1 4:1 8:1 16:1 16:2; do
    th=${run%:*} rep=${run#*:}; d=$O/${t}_${th}_${rep}; rm -rf $d; mkdir -p $d
    $b --runThreadN $th --genomeDir $F/idx/$t --readFilesIn $F/reads/ERR188021_2M_1.fq $F/reads/ERR188021_2M_2.fq \
      --outFileNamePrefix $d/ --quantMode TranscriptomeSAM --outSAMtype SAM > $d/stdout.txt 2>&1 || echo "FAIL $t $th $rep"
    grep -v '^@' $d/Aligned.out.sam > $d/genome.txt; samtools view $d/Aligned.toTranscriptome.out.bam > $d/tx.txt
    rm -f $d/Aligned.out.sam
  done
  for run in 1:1 4:1 8:1 16:1 16:2; do
    th=${run%:*} rep=${run#*:}; d=$O/${t}_${th}_${rep}; r=$O/${t}_1_1
    for f in genome tx; do
      python3 -I - $r/$f.txt $d/$f.txt "$t,$th,$rep,$f" >> $CSV <<'PY'
import sys, collections
a = open(sys.argv[1]).read().splitlines(); b = open(sys.argv[2]).read().splitlines()
bi = a == b; sr = bi or collections.Counter(a) == collections.Counter(b)
def noflag(L):
    c = collections.Counter()
    for l in L:
        x = l.split("\t", 2); c[x[0] + "\t" + str(int(x[1]) & ~0x100) + "\t" + x[2]] += 1
    return c
exact = sum((collections.Counter(a) & collections.Counter(b)).values())
pd = sum((noflag(a) & noflag(b)).values()) - exact
print(f"{sys.argv[3]},{str(bi).upper()},{str(sr).upper()},{len(b)},{pd}")
PY
    done
  done
done
cat $CSV
