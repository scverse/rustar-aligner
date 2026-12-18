#!/bin/bash
# salmon 2.13.0 (macOS native, 16 threads) on ERR188021: mapping mode from FASTQ, then alignment mode on each aligner's transcriptome BAM.
F=${WORK:?set WORK to the benchmark work directory}/full; O=$F/salmon; mkdir -p $O; CSV=$F/res/salmon.csv
echo "step,wall_s,rss_mb,exit" > $CSV
t() { local n=$1; shift; /usr/bin/time -l "$@" > $O/$n.log 2> $O/$n.time; local e=$?
  echo "$n,$(awk '/ real /{print $1}' $O/$n.time),$(awk '/maximum resident/{print int($1/1048576)}' $O/$n.time),$e" | tee -a $CSV; }
t index salmon index -t $F/ref/transcripts.fa -i $O/idx -k 31 -p 16
t map salmon quant -i $O/idx -l A -1 $F/reads/ERR188021_1.fq -2 $F/reads/ERR188021_2.fq -p 16 --validateMappings -o $O/map
for a in star rustar; do t aln_$a salmon quant -t $F/ref/transcripts.fa -l A -a $F/bulk_mac/${a}_quant_1/Aligned.toTranscriptome.out.bam -p 16 -o $O/aln_$a; done
