#!/bin/bash
# NA20508 (GEUVADIS ERR188021) heterozygous biallelic SNVs from the 1kGP 30x panel, streamed per chromosome.
B=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
c=$1; o=chr$c.het.vcf.gz
for t in 1 2 3; do
  bcftools view -s NA20508 -v snps -m2 -M2 -g het $B/1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz 2>chr$c.err \
    | bcftools annotate -x INFO,^FORMAT/GT -Oz -o $o.part 2>>chr$c.err && mv $o.part $o && exit 0
done; echo "FAIL chr$c"
