#!/usr/bin/env bash
# Reference genome (UCSC hg38 analysis set), RefSeq annotation, exome-target BED,
# slivar resources and ClinVar. Run from the project root.
set -euo pipefail
mkdir -p ref/slivar ref/clinvar tmp

# --- genome (chr-prefixed, no ALT/decoy confusion) ---
wget -P ref https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/hg38.analysisSet.fa.gz
gunzip ref/hg38.analysisSet.fa.gz
bwa index ref/hg38.analysisSet.fa
samtools faidx ref/hg38.analysisSet.fa
gatk CreateSequenceDictionary -R ref/hg38.analysisSet.fa

# --- RefSeq annotation ---
wget -P ref https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.ncbiRefSeq.gtf.gz

# --- approximate exome targets: RefSeq NM_ CDS +/- 100 bp (the capture BED was not available) ---
zcat ref/hg38.ncbiRefSeq.gtf.gz \
  | awk '$3=="CDS" && $0 ~ /transcript_id "NM_/ {print $1"\t"$4-1"\t"$5}' \
  | awk 'NR==FNR{a[$1];next} $1 in a' ref/hg38.analysisSet.fa.fai - \
  | sort -k1,1 -k2,2n | bedtools merge -i - \
  | bedtools slop -b 100 -g ref/hg38.analysisSet.fa.fai -i - \
  | sort -k1,1 -k2,2n | bedtools merge -i - > ref/coding_targets.bed

# --- slivar resources (check the URLs are still current) ---
wget -P ref/slivar https://slivar.s3.amazonaws.com/gnomad.hg38.genomes.v3.fix.zip
wget -P ref/slivar https://raw.githubusercontent.com/brentp/slivar/master/js/slivar-functions.js

# --- ClinVar (GRCh38); contigs are renamed to chr-style to match the reference ---
wget -c -P ref/clinvar https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
gzip -t ref/clinvar/clinvar.vcf.gz
printf '%s\n' {1..22} X Y | awk '{print $1"\tchr"$1}' > ref/clinvar/chr_map.txt
bcftools annotate --rename-chrs ref/clinvar/chr_map.txt ref/clinvar/clinvar.vcf.gz -Oz -o ref/clinvar/clinvar.chr.vcf.gz
bcftools index -t ref/clinvar/clinvar.chr.vcf.gz
