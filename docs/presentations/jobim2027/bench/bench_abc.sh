#!/bin/bash
# STAR 2.7.11b vs three rustar-aligner builds, macOS native, 16 threads, ERR188021 (32.5 M pairs) and pbmc_1k_v3, runs interleaved.
#   A = origin/main a41c6ff · B = A + PR #419 (perf) · C = B + parity PRs that merge cleanly. rustar builds share the index built by A.
S=${WORK:?set WORK to the benchmark work directory}; F=$S/full; O=$F/bulk_abc; mkdir -p $O; CSV=$F/res/bulk_abc.csv
echo "tool,mode,rep,wall_s,rss_kb,cpu_pct,exit" > $CSV
bin() { case $1 in star) echo /opt/homebrew/bin/STAR;; A) echo $S/tgt_bA/release/rustar-aligner;; B) echo $S/tgt_bB/release/rustar-aligner;; C) echo $S/tgt_integ/release/rustar-aligner;; esac; }
run() { local t=$1 m=$2 r=$3; shift 3; local d=$O/${t}_${m}_$r; rm -rf $d; mkdir -p $d
  local idx=$F/idx/rustarA; [ $t = star ] && idx=$F/idx/star
  (cd $d && /usr/bin/time -l $(bin $t) --runThreadN 16 --genomeDir $idx --outFileNamePrefix $d/ "$@" > $d/stdout.txt 2> $d/time.txt); local e=$?
  echo "$t,$m,$r,$(awk '/ real /{print $1}' $d/time.txt),$(awk '/maximum resident/{print int($1/1024)}' $d/time.txt),$(awk '/ real /{printf "%d", 100*($3+$5)/$1}' $d/time.txt),$e" | tee -a $CSV; }
B="--readFilesIn $F/reads/ERR188021_1.fq $F/reads/ERR188021_2.fq"; U="--outSAMtype BAM Unsorted"
T="star A B C"
for r in 1 2 3; do for t in $T; do run $t align $r $B $U; done; done
for t in $T; do run $t quant 1 $B $U --quantMode TranscriptomeSAM GeneCounts; done
for t in $T; do run $t wasp 1 $B $U --waspOutputMode SAMtag --varVCFfile $F/vcf/NA20508.het.vcf --outSAMattributes NH HI AS nM vA vG vW; done
for t in $T; do run $t chim 1 $B $U --chimSegmentMin 12 --chimOutType Junctions; done
for t in $T; do run $t sorted 1 $B --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 30000000000; done
SOLO="--readFilesIn $F/reads/pbmc_R2.fq $F/reads/pbmc_R1.fq --soloType CB_UMI_Simple --soloCBwhitelist $F/ref/3M-february-2018.txt --soloUMIlen 12 --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR --clipAdapterType CellRanger4 --outFilterScoreMin 30 --soloCellFilter EmptyDrops_CR --soloFeatures Gene GeneFull --outSAMtype None"
for t in $T; do run $t solo 1 $SOLO; done
