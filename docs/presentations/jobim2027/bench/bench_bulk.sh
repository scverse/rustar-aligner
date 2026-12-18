#!/bin/bash
# Bulk benchmark, GEUVADIS ERR188021 (32.5 M pairs, 2x75 bp), STAR 2.7.11b vs rustar-aligner, same Linux arm64 container,
# 16 threads, decompressed FASTQ. 'align' runs 3 times per tool, alternating; the other modes once.
F=${WORK:?set WORK to the benchmark work directory}/full; O=$F/bulk; mkdir -p $O; CSV=$F/res/bulk.csv
[ -f $CSV ] || echo "tool,mode,rep,wall_s,rss_kb,cpu_pct,exit" > $CSV
run() { # tool mode rep extra-args...
  local t=$1 m=$2 r=$3; shift 3; local d=$O/${t}_${m}_$r; rm -rf $d; mkdir -p $d
  local B=$([ $t = star ] && echo /b/STAR || echo /b/rustar-aligner)
  docker run --rm --platform linux/arm64 -v /private:/private -v $F/linux:/b -u "$(id -u):$(id -g)" -w $d rustar-bench:1 \
    /usr/bin/time -v $B --runThreadN 16 --genomeDir $F/idx_linux/$t --readFilesIn $F/reads/ERR188021_1.fq $F/reads/ERR188021_2.fq \
    --outFileNamePrefix $d/ "$@" > $d/stdout.txt 2> $d/time.txt; local e=$?
  local w=$(awk -F': ' '/Elapsed/{n=split($2,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}' $d/time.txt)
  local k=$(awk -F': ' '/Maximum resident/{print $2}' $d/time.txt); local c=$(awk -F': ' '/Percent of CPU/{print $2}' $d/time.txt | tr -d %)
  echo "$t,$m,$r,$w,$k,$c,$e" | tee -a $CSV
}
U="--outSAMtype BAM Unsorted"
for r in 1 2 3; do for t in star rustar; do run $t align $r $U; done; done
for t in star rustar; do run $t quant 1 $U --quantMode TranscriptomeSAM GeneCounts; done
for t in star rustar; do run $t wasp 1 $U --waspOutputMode SAMtag --varVCFfile $F/vcf/NA20508.het.vcf --outSAMattributes NH HI AS nM vA vG vW; done
for t in star rustar; do run $t chim 1 $U --chimSegmentMin 12 --chimOutType Junctions; done
for t in star rustar; do run $t sorted 1 --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 30000000000; done
