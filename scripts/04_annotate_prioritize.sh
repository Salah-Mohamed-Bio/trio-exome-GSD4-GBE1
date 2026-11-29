#!/usr/bin/env bash
# SnpEff (MANE) annotation -> slivar inheritance filters -> compound hets -> ClinVar.
set -euo pipefail
REF=ref/hg38.analysisSet.fa

# ---- SnpEff ----
snpEff -Xmx8g -stats qc/snpeff_summary.html GRCh38.mane.1.5.ensembl vcf/trio.pass.norm.vcf.gz > vcf/trio.ann.vcf
bgzip -c vcf/trio.ann.vcf > vcf/trio.ann.vcf.gz
bcftools index -t vcf/trio.ann.vcf.gz

# ---- slivar: de novo, recessive, comphet sides (autosomes, gnomAD popmax AF < 1%, DP >= 10 in all) ----
slivar expr --vcf vcf/trio.ann.vcf.gz --ped ref/trio.ped --pass-only \
  -g ref/slivar/gnomad.hg38.genomes.v3.fix.zip --js ref/slivar/slivar-functions.js \
  --info 'variant.FILTER == "PASS" && variant.CHROM != "chrX" && variant.CHROM != "chrY" && (!INFO.gnomad_popmax_af || INFO.gnomad_popmax_af < 0.01)' \
  --trio 'denovo:denovo(kid, mom, dad) && kid.DP >= 10 && mom.DP >= 10 && dad.DP >= 10' \
  --trio 'recessive:recessive(kid, mom, dad) && kid.DP >= 10 && mom.DP >= 10 && dad.DP >= 10' \
  --trio 'comphet_side:comphet_side(kid, mom, dad) && kid.DP >= 10 && mom.DP >= 10 && dad.DP >= 10' \
  --out-vcf vcf/trio.slivar.vcf

# ---- strict de novo set (gnomAD popmax AF < 0.001, DP >= 20, parents have no alt reads, balanced kid allele fraction) ----
slivar expr --vcf vcf/trio.ann.vcf.gz --ped ref/trio.ped --pass-only \
  -g ref/slivar/gnomad.hg38.genomes.v3.fix.zip --js ref/slivar/slivar-functions.js \
  --info 'variant.FILTER == "PASS" && variant.CHROM != "chrX" && variant.CHROM != "chrY" && (!INFO.gnomad_popmax_af || INFO.gnomad_popmax_af < 0.001)' \
  --trio 'denovo_strict:denovo(kid, mom, dad) && kid.DP >= 20 && mom.DP >= 20 && dad.DP >= 20 && kid.GQ >= 30 && mom.AD[1] == 0 && dad.AD[1] == 0 && kid.AD[1] / (kid.AD[0] + kid.AD[1]) >= 0.3 && kid.AD[1] / (kid.AD[0] + kid.AD[1]) <= 0.7' \
  --out-vcf vcf/trio.denovo_strict.vcf

# ---- compound heterozygous pairs ----
slivar compound-hets -v vcf/trio.slivar.vcf -p ref/trio.ped --sample-field comphet_side --sample-field denovo > vcf/trio.comphet.vcf

# ---- ClinVar annotation of the candidate set ----
bgzip -c vcf/trio.slivar.vcf > vcf/trio.slivar.vcf.gz
bcftools index -t vcf/trio.slivar.vcf.gz
bcftools annotate -a ref/clinvar/clinvar.chr.vcf.gz -c INFO/CLNSIG,INFO/CLNDN,INFO/CLNREVSTAT vcf/trio.slivar.vcf.gz -Oz -o vcf/trio.slivar.clinvar.vcf.gz
bcftools index -t vcf/trio.slivar.clinvar.vcf.gz

# ---- result tables ----
mkdir -p results
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/gnomad_popmax_af\t%INFO/CLNSIG\t%INFO/CLNDN\t%INFO/ANN\t%INFO/recessive\n' vcf/trio.slivar.clinvar.vcf.gz \
  | awk -F'\t' '$9!="."{split($8,b,","); split(b[1],a,"|"); print $1"\t"$2"\t"$3">"$4"\tAF="$5"\t"$6"\t"$7"\t"a[4]"\t"a[2]"\t"a[11]}' > results/recessive_candidates.tsv
bcftools query -r chr3:81648954 -f '[%SAMPLE=%GT ]\n' vcf/trio.slivar.clinvar.vcf.gz > results/GBE1_genotypes.txt
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CLNSIG\t%INFO/CLNDN\n' vcf/trio.slivar.clinvar.vcf.gz | awk -F'\t' '$5 ~ /^(Pathogenic|Likely_pathogenic)/' > results/clinvar_pathogenic_hits.tsv
