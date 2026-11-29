#!/usr/bin/env bash
# fastp trimming -> BWA-MEM alignment -> Picard MarkDuplicates -> mosdepth coverage.
set -euo pipefail
mkdir -p trimmed bam qc/fastp qc/multiqc_fastp qc/mosdepth tmp

# ---- fastp ----
fastp -i fastq/SRR27997292_1.fastq.gz -I fastq/SRR27997292_2.fastq.gz -o trimmed/SRR27997292_1.trim.fastq.gz -O trimmed/SRR27997292_2.trim.fastq.gz --detect_adapter_for_pe --length_required 50 --thread 8 --html qc/fastp/SRR27997292.html --json qc/fastp/SRR27997292.json
fastp -i fastq/SRR27997290_1.fastq.gz -I fastq/SRR27997290_2.fastq.gz -o trimmed/SRR27997290_1.trim.fastq.gz -O trimmed/SRR27997290_2.trim.fastq.gz --detect_adapter_for_pe --length_required 50 --thread 8 --html qc/fastp/SRR27997290.html --json qc/fastp/SRR27997290.json
fastp -i fastq/SRR27997291_1.fastq.gz -I fastq/SRR27997291_2.fastq.gz -o trimmed/SRR27997291_1.trim.fastq.gz -O trimmed/SRR27997291_2.trim.fastq.gz --detect_adapter_for_pe --length_required 50 --thread 8 --html qc/fastp/SRR27997291.html --json qc/fastp/SRR27997291.json
multiqc qc/fastp -o qc/multiqc_fastp

# ---- BWA-MEM + sort ----
bwa mem -t 8 -R "@RG\tID:SRR27997292\tSM:SRR27997292\tPL:DNBSEQ\tLB:lib1" ref/hg38.analysisSet.fa trimmed/SRR27997292_1.trim.fastq.gz trimmed/SRR27997292_2.trim.fastq.gz | samtools sort -@ 4 -o bam/SRR27997292.sorted.bam -
bwa mem -t 8 -R "@RG\tID:SRR27997290\tSM:SRR27997290\tPL:DNBSEQ\tLB:lib1" ref/hg38.analysisSet.fa trimmed/SRR27997290_1.trim.fastq.gz trimmed/SRR27997290_2.trim.fastq.gz | samtools sort -@ 4 -o bam/SRR27997290.sorted.bam -
bwa mem -t 8 -R "@RG\tID:SRR27997291\tSM:SRR27997291\tPL:DNBSEQ\tLB:lib1" ref/hg38.analysisSet.fa trimmed/SRR27997291_1.trim.fastq.gz trimmed/SRR27997291_2.trim.fastq.gz | samtools sort -@ 4 -o bam/SRR27997291.sorted.bam -

# ---- duplicates ----
picard -Xmx8g MarkDuplicates I=bam/SRR27997292.sorted.bam O=bam/SRR27997292.dedup.bam M=qc/SRR27997292.dup_metrics.txt CREATE_INDEX=true TMP_DIR=tmp
picard -Xmx8g MarkDuplicates I=bam/SRR27997290.sorted.bam O=bam/SRR27997290.dedup.bam M=qc/SRR27997290.dup_metrics.txt CREATE_INDEX=true TMP_DIR=tmp
picard -Xmx8g MarkDuplicates I=bam/SRR27997291.sorted.bam O=bam/SRR27997291.dedup.bam M=qc/SRR27997291.dup_metrics.txt CREATE_INDEX=true TMP_DIR=tmp

# ---- mapping stats and coverage on the coding targets ----
samtools flagstat bam/SRR27997292.dedup.bam > qc/SRR27997292.flagstat.txt
samtools flagstat bam/SRR27997290.dedup.bam > qc/SRR27997290.flagstat.txt
samtools flagstat bam/SRR27997291.dedup.bam > qc/SRR27997291.flagstat.txt
mosdepth -t 4 --by ref/coding_targets.bed qc/mosdepth/SRR27997292 bam/SRR27997292.dedup.bam
mosdepth -t 4 --by ref/coding_targets.bed qc/mosdepth/SRR27997290 bam/SRR27997290.dedup.bam
mosdepth -t 4 --by ref/coding_targets.bed qc/mosdepth/SRR27997291 bam/SRR27997291.dedup.bam
