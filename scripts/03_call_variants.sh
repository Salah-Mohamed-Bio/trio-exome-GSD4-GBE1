#!/usr/bin/env bash
# GATK HaplotypeCaller (GVCF) -> joint genotyping -> hard filtering -> normalisation.
# BQSR/VQSR are NOT used (see README, limitations).
set -euo pipefail
mkdir -p vcf tmp
REF=ref/hg38.analysisSet.fa
BED=ref/coding_targets.bed

gatk --java-options "-Xmx8g" HaplotypeCaller -R $REF -I bam/SRR27997292.dedup.bam -O vcf/SRR27997292.g.vcf.gz -ERC GVCF -L $BED --native-pair-hmm-threads 4
gatk --java-options "-Xmx8g" HaplotypeCaller -R $REF -I bam/SRR27997290.dedup.bam -O vcf/SRR27997290.g.vcf.gz -ERC GVCF -L $BED --native-pair-hmm-threads 4
gatk --java-options "-Xmx8g" HaplotypeCaller -R $REF -I bam/SRR27997291.dedup.bam -O vcf/SRR27997291.g.vcf.gz -ERC GVCF -L $BED --native-pair-hmm-threads 4

gatk --java-options "-Xmx8g" CombineGVCFs -R $REF -V vcf/SRR27997292.g.vcf.gz -V vcf/SRR27997290.g.vcf.gz -V vcf/SRR27997291.g.vcf.gz -O vcf/trio.g.vcf.gz -L $BED
gatk --java-options "-Xmx8g" GenotypeGVCFs -R $REF -V vcf/trio.g.vcf.gz -O vcf/trio.raw.vcf.gz -L $BED

# ---- hard filters: GATK best-practice thresholds (CONFIRM they match what you ran) ----
gatk SelectVariants -R $REF -V vcf/trio.raw.vcf.gz --select-type-to-include SNP -O vcf/trio.snps.vcf.gz
gatk SelectVariants -R $REF -V vcf/trio.raw.vcf.gz --select-type-to-include INDEL -O vcf/trio.indels.vcf.gz

gatk VariantFiltration -R $REF -V vcf/trio.snps.vcf.gz -O vcf/trio.snps.filt.vcf.gz \
  --filter-expression "QD < 2.0" --filter-name "QD2" \
  --filter-expression "FS > 60.0" --filter-name "FS60" \
  --filter-expression "MQ < 40.0" --filter-name "MQ40" \
  --filter-expression "MQRankSum < -12.5" --filter-name "MQRS-12.5" \
  --filter-expression "ReadPosRankSum < -8.0" --filter-name "RPRS-8" \
  --filter-expression "SOR > 3.0" --filter-name "SOR3"
gatk VariantFiltration -R $REF -V vcf/trio.indels.vcf.gz -O vcf/trio.indels.filt.vcf.gz \
  --filter-expression "QD < 2.0" --filter-name "QD2" \
  --filter-expression "FS > 200.0" --filter-name "FS200" \
  --filter-expression "ReadPosRankSum < -20.0" --filter-name "RPRS-20" \
  --filter-expression "SOR > 10.0" --filter-name "SOR10"

gatk MergeVcfs -I vcf/trio.snps.filt.vcf.gz -I vcf/trio.indels.filt.vcf.gz -O vcf/trio.filtered.vcf.gz

# ---- keep PASS, split multiallelics, left-normalise ----
bcftools view -f PASS vcf/trio.filtered.vcf.gz | bcftools norm -m -any -f $REF -Oz -o vcf/trio.pass.norm.vcf.gz
bcftools index -t vcf/trio.pass.norm.vcf.gz
bcftools stats vcf/trio.pass.norm.vcf.gz > qc/trio.bcftools_stats.txt
