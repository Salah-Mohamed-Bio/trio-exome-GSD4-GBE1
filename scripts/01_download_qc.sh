#!/usr/bin/env bash
# Download the three exomes (BioProject PRJNA1077459) with SRA Toolkit and run raw QC.
# SRR27997292 = proband, SRR27997290 = father, SRR27997291 = mother.
set -euo pipefail
mkdir -p fastq qc/fastqc qc/multiqc_raw tmp

prefetch SRR27997292 --output-directory tmp
prefetch SRR27997290 --output-directory tmp
prefetch SRR27997291 --output-directory tmp

fasterq-dump tmp/SRR27997292 --split-files --threads 8 -O fastq
fasterq-dump tmp/SRR27997290 --split-files --threads 8 -O fastq
fasterq-dump tmp/SRR27997291 --split-files --threads 8 -O fastq

gzip fastq/SRR27997292_1.fastq fastq/SRR27997292_2.fastq
gzip fastq/SRR27997290_1.fastq fastq/SRR27997290_2.fastq
gzip fastq/SRR27997291_1.fastq fastq/SRR27997291_2.fastq

fastqc -t 8 -o qc/fastqc fastq/SRR27997292_1.fastq.gz fastq/SRR27997292_2.fastq.gz
fastqc -t 8 -o qc/fastqc fastq/SRR27997290_1.fastq.gz fastq/SRR27997290_2.fastq.gz
fastqc -t 8 -o qc/fastqc fastq/SRR27997291_1.fastq.gz fastq/SRR27997291_2.fastq.gz
multiqc qc/fastqc -o qc/multiqc_raw
