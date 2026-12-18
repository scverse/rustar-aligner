#!/bin/bash
# Full human indexes, built one after the other on an otherwise idle machine. Waits for the VCF stream to end.
F=${WORK:?set WORK to the benchmark work directory}/full; R=$F/ref/refdata-gex-GRCh38-2024-A
RU=${WORK:?set WORK to the benchmark work directory}/main-target/release/rustar-aligner
while pgrep -q bcftools; do sleep 30; done
echo "start $(date +%H:%M) load $(sysctl -n vm.loadavg)"
rm -rf $F/idx && mkdir -p $F/idx/star $F/idx/rustar $F/res
for t in star rustar; do
  B=$([ $t = star ] && echo /opt/homebrew/bin/STAR || echo $RU)
  /usr/bin/time -l $B --runMode genomeGenerate --runThreadN 16 --genomeDir $F/idx/$t --genomeFastaFiles $R/fasta/genome.fa \
    --sjdbGTFfile $R/genes/genes.gtf --sjdbOverhang 100 --outFileNamePrefix $F/idx/${t}_ > $F/idx/$t.log 2> $F/res/index_$t.time
  echo "$t exit $? $(grep -E 'real|maximum resident' $F/res/index_$t.time | tr -s ' ' | tr '\n' ' ')"
done
