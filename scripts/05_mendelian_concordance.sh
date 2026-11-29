#!/usr/bin/env bash
# Mendelian-consistency check on PASS autosomal sites (a QC of the trio genotypes).
# A site is consistent if one proband allele comes from the father's genotype and the other from the mother's.
# Samples are read by name (not by column position), so VCF sample order does not matter.
set -euo pipefail
mkdir -p results

bcftools query -i 'FILTER="PASS" && CHROM!="chrX" && CHROM!="chrY"' -f '%CHROM\t[%SAMPLE=%GT:%DP\t]\n' vcf/trio.filtered.vcf.gz \
| awk -F'\t' -v T=10 -f scripts/concordance.awk | tee results/mendelian_concordance_DP10.txt

bcftools query -i 'FILTER="PASS" && CHROM!="chrX" && CHROM!="chrY"' -f '%CHROM\t[%SAMPLE=%GT:%DP\t]\n' vcf/trio.filtered.vcf.gz \
| awk -F'\t' -v T=20 -f scripts/concordance.awk | tee results/mendelian_concordance_DP20.txt
