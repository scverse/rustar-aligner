#!/bin/bash
# Bulk benchmark (macOS native: Homebrew STAR, pthreads only; rustar main build), GEUVADIS ERR188021 (32.5 M pairs, 2x75 bp), STAR 2.7.11b vs rustar-aligner,
# 16 threads, decompressed FASTQ. 'align' runs 3 times per tool, alternating; the other modes once.
F=${WORK:?set WORK to the benchmark work directory}/full; O=$F/bulk_mac; mkdir -p $O; CSV=$F/res/bulk_mac.csv
[ -f $CSV ] || echo "tool,mode,rep,wall_s,rss_kb,cpu_pct,exit" > $CSV
run() { # tool mode rep extra-args...
  local t=$1 m=$2 r=$3; shift 3; local d=$O/${t}_${m}_$r; rm -rf $d; mkdir -p $d
  local B=$([ $t = star ] && echo /opt/homebrew/bin/STAR || echo ${WORK:?set WORK to the benchmark work directory}/main-target/release/rustar-aligner)
  (cd $d && /usr/bin/time -l $B --runThreadN 16 --genomeDir $F/idx/$t --readFilesIn $F/reads/ERR188021_1.fq $F/reads/ERR188021_2.fq \
    --outFileNamePrefix $d/ "$@" > $d/stdout.txt 2> $d/time.txt); local e=$?
  local w=$(awk '/ real /{print $1}' $d/time.txt); local k=$(awk '/maximum resident/{print int($1/1024)}' $d/time.txt)
  local c=$(awk '/ real /{printf "%d", 100*($3+$5)/$1}' $d/time.txt)
  echo "$t,$m,$r,$w,$k,$c,$e" | tee -a $CSV
}
U="--outSAMtype BAM Unsorted"
for r in 1 2 3; do for t in star rustar; do run $t align $r $U; done; done
for t in star rustar; do run $t quant 1 $U --quantMode TranscriptomeSAM GeneCounts; done
for t in star rustar; do run $t wasp 1 $U --waspOutputMode SAMtag --varVCFfile $F/vcf/NA20508.het.vcf --outSAMattributes NH HI AS nM vA vG vW; done
for t in star rustar; do run $t chim 1 $U --chimSegmentMin 12 --chimOutType Junctions; done
for t in star rustar; do run $t sorted 1 --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 30000000000; done
