# Identification of Strand-Specific Promoter Regions from Human Gene Annotations

## Project Goal

This project focuses on constructing strand-aware promoter regions located 500 base pairs upstream of the Transcription Start Site (TSS) using human genome annotation data and the `bedtools` software suite.

---

# Included Files

| File Name             | Purpose                                                     |
| --------------------- | ----------------------------------------------------------- |
| `genes_tss_final.bed` | Processed BED file containing TSS positions                 |
| `promoters_500bp.bed` | Strand-sensitive promoter regions extending 500 bp upstream |

---

# Environment Configuration

A Conda/Mamba environment was prepared with the following commands:

```bash
mamba create -n go_enrichment python=3.12
mamba activate go_enrichment
```

The required bioinformatics packages were installed using:

```bash
mamba install -c bioconda bedtools samtools emboss
```

---

# Source Data

## Reference Genome

The human reference genome assembly (`hg38.fa`) was obtained from the UCSC Genome Browser:

https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/

## Annotation Dataset

```text
human_gene_annotation.tsv.gz
```

---

# Step 1 — Preparing the Genome Index

Index the genome FASTA file using:

```bash
samtools faidx hg38.fa
```

Create the chromosome size file required by `bedtools`:

```bash
cut -f1,2 hg38.fa.fai > hg38.genome
```

---

# Step 2 — Construction of the TSS BED File

The annotation dataset was transformed into BED format through an AWK-based parsing step.

BED file structure:

| Column | Meaning                              |        |
| ------ | ------------------------------------ | ------ |
| 1      | Chromosome identifier                |        |
| 2      | TSS starting coordinate              |        |
| 3      | TSS ending coordinate (`TSS + 1`)    |        |
| 4      | Unique feature label (`chr@start-end | gene`) |
| 5      | Placeholder value (`.`)              |        |
| 6      | Strand orientation (`+` or `-`)      |        |

Command executed:

```bash
zcat human_gene_annotation.tsv.gz | \
awk 'BEGIN{OFS="\t"}
NR>1{

    if($8==-1 || $8=="" || $7=="")
        next

    chrom="chr"$5

    if(chrom=="chrMT")
        chrom="chrM"

    tss=$8 + 0

    strand="+"
    if($6==-1)
        strand="-"

    print chrom, tss, tss+1, chrom"@"tss"-"(tss+1)"|"$7, ".", strand
}' > genes_tss_clean.bed
```

Chromosomes not present in the genome index were filtered out:

```bash
grep -Fwf <(cut -f1 hg38.genome) genes_tss_clean.bed > genes_tss_final.bed
```

---

# Step 3 — Creation of 500 bp Promoter Coordinates

Promoter regions were generated using strand-aware upstream extension with `bedtools slop`.

```bash
bedtools slop \
-i genes_tss_final.bed \
-g hg38.genome \
-l 500 \
-r 0 \
-s \
> promoters_500bp.bed
```

---

# Strand-Oriented Extension

The `-s` argument allows promoter expansion relative to gene orientation:

* Positive (`+`) strand genes are extended toward lower genomic coordinates
* Negative (`-`) strand genes are extended toward higher genomic coordinates

Example entry:

```text
chrM    4400    4901    chrM@4400-4401|MT-TQ    .    -
```

For genes located on the negative strand, the upstream promoter region is correctly extended in the increasing coordinate direction.

---

# Generated Output

The resulting file:

```text
promoters_500bp.bed
```

stores strand-aware promoter intervals that can be further utilized for downstream analyses such as motif discovery and Gene Ontology (GO) enrichment studies.
