#!/bin/bash
# Cell Ranger 10.0.0 (Docker, amd64 emulation) on the parity suite's 10x v2 test set: mkref then count.
set -euo pipefail
S=${WORK:?set WORK to the benchmark work directory}; P=$S/testdata/parity/solo; cd $S/cr
cr() { docker run --rm --cpus 6 --platform linux/amd64 -v /private:/private -w "$S/cr" -u "$(id -u):$(id -g)" cumulusprod/cellranger:10.0.0 cellranger "$@"; }
date +"start %s"
[ -d mm19 ] || cr mkref --genome=mm19 --fasta=$P/genome.fa --genes=$P/genes.gtf --nthreads=6 --memgb=6 > mkref.log 2>&1
date +"mkref done %s"
rm -rf S10
cr count --id=S10 --transcriptome=$S/cr/mm19 --fastqs=$S/cr/fq --sample=S10 --chemistry=SC3Pv2 --create-bam=false --localcores=6 --localmem=6 > count.log 2>&1
date +"count done %s"
