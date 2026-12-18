#!/bin/bash
# Build C: (1) read-1 primary records differing from STAR on full ERR188021; (2) byte identity at 1 vs 16 threads on 2M pairs.
S=${WORK:?set WORK to the benchmark work directory}; F=$S/full; O=$F/bulk_abc; V=$F/verifyC; mkdir -p $V
ex() { samtools view -@8 -F 0x904 -f 0x40 $1 | awk '{nh=""; for(i=12;i<=NF;i++) if($i~/^NH:i:/) nh=substr($i,6); print $1"\t"nh"\t"$3"\t"$4"\t"$6}' | LC_ALL=C sort -S 8G --parallel=8 > $2; }
ex $O/star_align_1/Aligned.out.bam $V/star.tsv & ex $O/C_align_1/Aligned.out.bam $V/C.tsv & wait
LC_ALL=C join -t$'\t' -a1 -a2 -e NA -o 0,1.2,1.3,1.4,1.5,2.2,2.3,2.4,2.5 $V/star.tsv $V/C.tsv | awk -F'\t' '$2!=$6||$3!=$7||$4!=$8||$5!=$9' > $V/diff.tsv
echo "differ: $(wc -l < $V/diff.tsv) of $(wc -l < $V/star.tsv); chrM: $(awk -F'\t' '$3=="chrM"||$7=="chrM"' $V/diff.tsv | wc -l)"
for t in 1 16; do d=$V/t$t; rm -rf $d; mkdir -p $d
  $S/tgt_integ/release/rustar-aligner --runThreadN $t --genomeDir $F/idx/rustarA --readFilesIn $F/reads/ERR188021_2M_1.fq $F/reads/ERR188021_2M_2.fq --quantMode TranscriptomeSAM GeneCounts --outSAMtype BAM Unsorted --outFileNamePrefix $d/ > /dev/null 2>&1; done
for f in Aligned.out.bam Aligned.toTranscriptome.out.bam ReadsPerGene.out.tab SJ.out.tab; do cmp -s $V/t1/$f $V/t16/$f && echo "$f identical 1 vs 16 threads" || echo "$f DIFFERS 1 vs 16 threads"; done
