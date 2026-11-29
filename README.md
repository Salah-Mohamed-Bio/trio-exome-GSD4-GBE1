# Trio Exome Analysis of a Glycogen Storage Disease Type IV Family (GBE1)

**Germline trio whole-exome pipeline on a laptop: SRA Toolkit → fastp → BWA-MEM → Picard → GATK HaplotypeCaller → hard filtering → SnpEff → slivar (de novo / recessive / compound-het) → ClinVar**

A reproducible command-line reanalysis of public exome data from an Indonesian family with a child clinically diagnosed with glycogen storage disease type IV (GSD IV, a *GBE1* disease). The goal is to go from raw reads to a short, annotated list of candidate variants, check the quality of the trio data along the way, and be explicit about how strong the evidence is.

---

## Key findings

- **Top candidate: *GBE1* p.Arg198Thr (`chr3:81648954 C>G`, GRCh38).** The child is **homozygous (1/1)** and both parents are **heterozygous carriers (0/1)**, which fits autosomal recessive inheritance for GSD IV.
- **ClinVar classifies this variant as "Uncertain significance" (VUS)**, from a single submitter with criteria provided, with the condition listed as *Glycogen storage disease type IV*. It is therefore reported here as a **strong candidate, not a confirmed diagnosis**.
- **No other recessive-model variant is classified Pathogenic or Likely pathogenic.** Of the 1,768 variants that passed the inheritance and frequency filters, the only Pathogenic/Likely-pathogenic ClinVar hit is `chr2:43828041 G>GC` (*Sitosterolemia 2*), where the child is **heterozygous (inherited from the father)**. This is an **incidental carrier finding unrelated to the phenotype** and is not reported as a cause.
- **De novo analysis:** 100 candidates with standard filters, reduced to **2** with strict filters (depth ≥ 20 in all three, no alternate reads in either parent, allele balance 0.3–0.7); neither lies in a coding sequence.
- **Compound heterozygous analysis:** 46 variants in 19 genes; none of the genes is linked to GSD IV.

---

## Dataset and study design

| | |
|---|---|
| Source | BioProject [PRJNA1077459](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1077459), *Homo sapiens*, paired-end whole-exome sequencing (DNBSEQ) |
| Family | One trio: affected child + both unaffected parents |
| Phenotype | Glycogen storage disease type IV (suspected *GBE1*) |
| Ancestry | Indonesian |

| Role | Run |
|---|---|
| Proband (affected) | SRR27997292 |
| Father | SRR27997290 |
| Mother | SRR27997291 |

Pedigree used by slivar: [`ref/trio.ped`](ref/trio.ped).

---

## Pipeline

```
SRR27997290 / 291 / 292
  → prefetch + fasterq-dump (SRA Toolkit)
  → FastQC + MultiQC (raw QC)
  → fastp (adapter detection, length ≥ 50)
  → BWA-MEM (GRCh38 analysis set) piped into samtools sort
  → Picard MarkDuplicates
  → mosdepth (coverage on coding targets)
  → GATK HaplotypeCaller (GVCF, per sample)
  → CombineGVCFs → GenotypeGVCFs (joint calling)
  → hard filtering (SNPs and indels separately) → PASS only
  → bcftools norm (split multiallelics, left-align)
  → SnpEff (MANE transcripts)
  → slivar (de novo, recessive, compound-het) with gnomAD frequency filter
  → ClinVar annotation of the candidate set
```

| Step | Tool | Key settings |
|---|---|---|
| Download | SRA Toolkit | `prefetch` + `fasterq-dump --split-files` |
| Trimming | fastp | `--detect_adapter_for_pe --length_required 50` |
| Alignment | BWA-MEM + samtools | UCSC hg38 analysis set (chr-prefixed), read group per sample, piped into `samtools sort` |
| Duplicates | Picard MarkDuplicates | duplicates marked, not removed |
| Coverage | mosdepth | on approximate coding targets (see below) |
| Calling | GATK HaplotypeCaller | `-ERC GVCF`, restricted to coding targets |
| Joint calling | CombineGVCFs, GenotypeGVCFs | three samples genotyped together |
| Filtering | GATK VariantFiltration | hard filters (SNPs and indels separately); PASS sites kept |
| Annotation | SnpEff | `GRCh38.mane.1.5.ensembl` |
| Prioritisation | slivar | autosomes only; gnomAD popmax AF < 1% (< 0.1% for the strict de novo set); DP ≥ 10 in all three |
| Clinical evidence | ClinVar (GRCh38 VCF) | `CLNSIG`, `CLNDN`, `CLNREVSTAT` added with `bcftools annotate` |

**Target regions.** The exome capture kit BED was not available, so the target set was approximated as **RefSeq (NM_) coding exons ± 100 bp: 176,643 regions, 72.5 Mb**. Calling and coverage statistics refer to these regions.

---

## Quality control

| Metric | Result |
|---|---|
| Mapped reads | 99.97–99.98% in all three samples |
| Duplicate reads | 6–8% |
| Mean depth on coding targets | ~45–60× |
| PASS variants after hard filtering | 91,977 |
| Mendelian concordance, sites with DP ≥ 10 in all three | **98.95%** (79,367 of 80,212 autosomal PASS sites) |
| Mendelian concordance, sites with DP ≥ 20 in all three | **99.46%** (66,355 of 66,718 autosomal PASS sites) |

Mendelian concordance is the fraction of sites where the child's two alleles can be explained by one allele from each parent. A high value is evidence that the three samples are a true trio and that genotyping is accurate; the remaining violations are mostly true de novo events plus genotyping errors in low-complexity regions.

The transition/transversion ratio of the called variants is **2.41**, lower than the ~2.8–3.3 typical of exome SNVs. It is reported as observed. Likely contributors are the padded targets (±100 bp includes non-coding sequence), the absence of BQSR/VQSR, and a limited number of variants; it was not investigated further.

---

## Results

### Variant prioritisation funnel

| Stage | Variants |
|---|---|
| PASS after hard filtering | 91,977 |
| Passing slivar frequency/quality filters and at least one inheritance model | 1,768 |
| – de novo | 100 |
| – recessive (homozygous in child, heterozygous in both parents) | 15 |
| – compound-het "sides" | 1,653 |
| Strict de novo set | 2 (neither coding) |
| Compound-het pairs | 46 variants in 19 genes (none GSD IV-related) |

### Top candidate

| Gene | Variant (GRCh38) | Child | Father | Mother | ClinVar |
|---|---|---|---|---|---|
| *GBE1* | `chr3:81648954 C>G`, p.Arg198Thr (missense) | 1/1 | 0/1 | 0/1 | Uncertain significance, 1 submitter, GSD IV |

Genotypes: [`results/GBE1_genotypes.txt`](results/GBE1_genotypes.txt).

### ClinVar check of the whole candidate set

Every variant in the 1,768-variant set was annotated with ClinVar. Only one is Pathogenic/Likely pathogenic ([`results/clinvar_pathogenic_hits.tsv`](results/clinvar_pathogenic_hits.tsv)): the heterozygous *ABCG8*-region variant `chr2:43828041 G>GC` (Sitosterolemia 2, autosomal recessive), carried by the child and inherited from the father. A single copy of a recessive-disease allele does not cause the disease, so this is an incidental carrier status.

Result tables: `results/recessive_candidates.tsv` (the 15 recessive variants with gene, effect, gnomAD frequency and ClinVar), `results/mendelian_concordance_DP10.txt`, `results/mendelian_concordance_DP20.txt`.

---

## Interpretation and limitations

- **A candidate, not a diagnosis.** The *GBE1* variant fits the clinical picture and the inheritance pattern, but its ClinVar classification is VUS from one submitter. Confirmation would need functional evidence (GBE1 enzyme activity or tissue studies), additional families, or orthogonal confirmation (e.g. Sanger sequencing).
- **Population representation.** Indonesian ancestry is poorly represented in gnomAD, so "rare in gnomAD" is weaker evidence than it would be for a well-represented population. A variant can look rare only because the population is under-sampled.
- **No BQSR or VQSR.** Base-quality recalibration and variant-score recalibration were skipped; hard filters were used instead. This can slightly increase false positives and false negatives.
- **Approximate target regions.** The vendor BED was not available (RefSeq coding exons ± 100 bp were used), so coverage and calling statistics are approximate and variants in non-coding or untargeted exons are not examined.
- **Sex chromosomes excluded.** chrX and chrY were removed from the prioritisation steps (the inheritance functions assume autosomal logic), so X-linked disease is not covered.
- **Unplaced contigs.** 22 SnpEff records fell on unplaced or alternate contigs and were not interpreted.
- **A keratin gene cluster on chr12** showed clustered variants; this may reflect mismapping in a repetitive region or a shared haplotype, and it was not interpreted.
- **Variant types.** Only SNVs and small indels were analysed. Structural variants, copy-number changes, repeat expansions and deep-intronic variants are not detectable with this design.
- This is an independent reanalysis for learning and demonstration, not a clinical report.

---

## Repository structure

```
.
├── README.md
├── environment.yml                  # conda environment (command-line tools)
├── ref/
│   └── trio.ped                     # pedigree used by slivar
├── scripts/
│   ├── 00_reference.sh              # genome, RefSeq GTF, target BED, slivar resources, ClinVar
│   ├── 01_download_qc.sh            # SRA download + FastQC/MultiQC
│   ├── 02_trim_align.sh             # fastp, BWA-MEM, Picard, flagstat, mosdepth
│   ├── 03_call_variants.sh          # HaplotypeCaller, joint calling, hard filters, normalisation
│   ├── 04_annotate_prioritize.sh    # SnpEff, slivar, compound-hets, ClinVar, result tables
│   ├── 05_mendelian_concordance.sh  # trio genotype QC
│   └── concordance.awk              # helper for script 05
└── results/                         # small result tables
```

Large files (FASTQ, BAM, VCF, reference genome, ClinVar, gnomAD) are not stored in the repository (see `.gitignore`).

---

## Reproducing the analysis

Run everything from the project root.

```bash
conda env create -f environment.yml
conda activate trio_env

bash scripts/00_reference.sh
bash scripts/01_download_qc.sh
bash scripts/02_trim_align.sh
bash scripts/03_call_variants.sh
bash scripts/04_annotate_prioritize.sh
bash scripts/05_mendelian_concordance.sh
```

The scripts list one explicit command per sample (no loops), so every step is visible and any sample can be rerun individually. It was run on a laptop with 12 threads and 14 GB of RAM.

---

## Data and credits

- Data: BioProject PRJNA1077459 (SRR27997290–SRR27997292), public.
- Data descriptor: Harsono IW, Ariani Y, Benyamin B, Fadilah F, Pujianto DA, Hafifah CN, Prawitasari T. *Clinical phenotype and trio whole exome sequencing data from a patient with glycogen storage disease IV in Indonesia.* Data in Brief 2025;58:111231. doi:[10.1016/j.dib.2024.111231](https://doi.org/10.1016/j.dib.2024.111231)
- Reference: UCSC hg38 analysis set; RefSeq annotation (UCSC `ncbiRefSeq`); MANE-based SnpEff database.
- Resources: gnomAD v3 (via slivar's packaged annotation zip), ClinVar (GRCh38 VCF, downloaded November 2026).
- Tools: SRA Toolkit, FastQC, MultiQC, fastp, BWA, samtools, bcftools, Picard, mosdepth, bedtools, GATK4, SnpEff, slivar.

## License

MIT, see [`LICENSE`](LICENSE).

## Author

**Salah Mohamed**: bioinformatics · GitHub: [Salah-Mohamed-Bio](https://github.com/Salah-Mohamed-Bio)
