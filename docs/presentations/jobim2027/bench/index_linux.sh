#!/bin/bash
# Full human indexes with STAR 2.7.11b (gcc + OpenMP) and rustar-aligner, both Linux arm64 in the same container.
F=${WORK:?set WORK to the benchmark work directory}/full; R=$F/ref/refdata-gex-GRCh38-2024-A
rm -rf $F/idx_linux && mkdir -p $F/idx_linux/star $F/idx_linux/rustar
for t in star rustar; do
  B=$([ $t = star ] && echo /b/STAR || echo /b/rustar-aligner)
  echo "$t start $(date +%H:%M) load $(sysctl -n vm.loadavg)"
  docker run --rm --platform linux/arm64 -v /private:/private -v $F/linux:/b -u "$(id -u):$(id -g)" rustar-bench:1 \
    /usr/bin/time -v $B --runMode genomeGenerate --runThreadN 16 --genomeDir $F/idx_linux/$t --genomeFastaFiles $R/fasta/genome.fa \
    --sjdbGTFfile $R/genes/genes.gtf --sjdbOverhang 100 --outFileNamePrefix $F/idx_linux/${t}_ > $F/idx_linux/$t.log 2> $F/res/index_linux_$t.time
  echo "$t exit $? $(grep -E 'Elapsed|Maximum resident' $F/res/index_linux_$t.time | tr -s ' ' | tr '\n' ' ')"
done
cd $F/idx_linux && for f in Genome SA SAindex; do cmp -s star/$f rustar/$f && echo "$f identical" || echo "$f differs: $(cmp -l star/$f rustar/$f | wc -l) bytes"; done
