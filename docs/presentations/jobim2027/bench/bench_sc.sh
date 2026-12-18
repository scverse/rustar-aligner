#!/bin/bash
# Single-cell benchmark, 10x pbmc_1k_v3 (66.6 M reads, both lanes), macOS native 16 threads except Cell Ranger (Docker, amd64 emulation).
F=${WORK:?set WORK to the benchmark work directory}/full; R=$F/ref/refdata-gex-GRCh38-2024-A; O=$F/sc; mkdir -p $O; CSV=$F/res/sc.csv
echo "step,wall_s,rss_mb,exit" > $CSV
t() { local n=$1; shift; mkdir -p $O/$n; (cd $O/$n && /usr/bin/time -l "$@" > $O/$n.log 2> $O/$n.time); local e=$?
  echo "$n,$(awk '/ real /{print $1}' $O/$n.time),$(awk '/maximum resident/{print int($1/1048576)}' $O/$n.time),$e" | tee -a $CSV; }
SOLO="--soloType CB_UMI_Simple --soloCBwhitelist $F/ref/3M-february-2018.txt --soloUMIlen 12 --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts
 --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR --clipAdapterType CellRanger4 --outFilterScoreMin 30 --soloCellFilter EmptyDrops_CR
 --soloFeatures Gene GeneFull --outSAMtype None --readFilesIn $F/reads/pbmc_R2.fq $F/reads/pbmc_R1.fq --runThreadN 16"
t starsolo /opt/homebrew/bin/STAR --genomeDir $F/idx/star $SOLO --outFileNamePrefix $O/starsolo/
t rustarsolo ${WORK:?set WORK to the benchmark work directory}/main-target/release/rustar-aligner --genomeDir $F/idx/rustar $SOLO --outFileNamePrefix $O/rustarsolo/
t af_map salmon alevin -i $F/salmon/idx -l ISR -1 $F/reads/pbmc_R1.fq -2 $F/reads/pbmc_R2.fq --chromiumV3 --sketch -p 16 -o $O/af_map/out
t af_gpl alevin-fry generate-permit-list -i $O/af_map/out -d fw -u $F/ref/3M-february-2018.txt -o $O/af_gpl/out
t af_collate alevin-fry collate -i $O/af_gpl/out -r $O/af_map/out -t 16
t af_quant alevin-fry quant -i $O/af_gpl/out -m $F/ref/t2g.tsv -r cr-like -t 16 -o $O/af_quant/out
t cellranger docker run --rm --platform linux/amd64 -v /private:/private -w $O/cellranger -u "$(id -u):$(id -g)" cumulusprod/cellranger:10.0.0 \
  cellranger count --id=pbmc --transcriptome=$R --fastqs=$F/pbmc/pbmc_1k_v3_fastqs --sample=pbmc_1k_v3 --create-bam=false --localcores=16 --localmem=90
