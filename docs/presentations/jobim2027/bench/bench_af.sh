#!/bin/bash
# alevin-fry 0.19.0 via simpleaf 0.27.0 + piscem 0.25.0, pbmc_1k_v3, macOS native 16 threads. spliceu reference (USA mode).
F=${WORK:?set WORK to the benchmark work directory}/full; R=$F/ref/refdata-gex-GRCh38-2024-A; O=$F/sc_af; mkdir -p $O; CSV=$F/res/sc.csv
export ALEVIN_FRY_HOME=$F/afhome PATH=$HOME/.cargo/bin:$PATH
simpleaf set-paths > $O/setpaths.log 2>&1
t() { local n=$1; shift; /usr/bin/time -l "$@" > $O/$n.log 2> $O/$n.time; local e=$?
  echo "$n,$(awk '/ real /{print $1}' $O/$n.time),$(awk '/maximum resident/{print int($1/1048576)}' $O/$n.time),$e" | tee -a $CSV; }
t af_index simpleaf index --fasta $R/fasta/genome.fa --gtf $R/genes/genes.gtf --rlen 91 --threads 16 --output $O/index
t af_quant simpleaf quant --index $O/index/index --t2g-map $O/index/index/t2g_3col.tsv -1 $F/reads/pbmc_R1.fq -2 $F/reads/pbmc_R2.fq \
  --chemistry 10xv3 --resolution cr-like --unfiltered-pl $F/ref/3M-february-2018.txt --threads 16 --output $O/quant
