
# Genome-Wide Association Analysis of Alzheimer's Disease

BIOM5350 – Final Project

## Project Overview

The aim of this project is to identify genetic variants associated with Alzheimer's disease (AD) using publicly available GWAS summary statistics. The analysis investigates the distribution of genome-wide significant variants, their genomic locations, candidate genes and associated biological pathways.

The original hypothesis was that the strongest genetic association would be observed within the APOE region on chromosome 19, with additional associations at established AD susceptibility loci elsewhere in the genome.

## Repository Contents

- `GWAS_Analysis_Code.R` – R script containing the complete analysis pipeline.
- `README.md` – Project description, data sources and instructions for reproducing the analysis.
- `outputs/` – Directory created by the script to store figures, tables and association results.
- `AI_Chat_History_BIOM5350.pdf` – PDF displaying AI Chat history for this project.

## Data Sources

### GWAS Summary Statistics

The GWAS summary statistics were obtained from Bellenguez et al. (2022), through the NHGRI-EBI GWAS Catalog.

- Study accession: GCST90027158
- Reference genome: GRCh38
- Total variants: 21,101,114
- Input file: `GCST90027158_buildGRCh38.tsv.gz`

Publication:
https://doi.org/10.1038/s41588-022-01024-z

GWAS Catalog:
https://www.ebi.ac.uk/gwas/studies/GCST90027158

Direct data download:
https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027158/GCST90027158_buildGRCh38.tsv.gz

The input dataset is not included in this repository due to its size.

### Gene Annotation

Positional gene annotation was performed using Ensembl release 113 (GRCh38). Variants were mapped to overlapping or nearest protein-coding genes.

https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/

### Biological Pathway Annotation

Biological pathway annotations were obtained from human Reactome gene sets available through the Molecular Signatures Database (MSigDB), using the msigdbr R package.

- Reactome: https://reactome.org/
- MSigDB: https://www.gsea-msigdb.org/gsea/msigdb/



## How to Run the Code

The analysis is implemented in R and is designed to run sequentially from start to finish in RStudio or CoCalc.

### Step 1: Download the R Script

Download the complete analysis script:

[GWAS_Analysis_Code.R](GWAS_Analysis_Code.R)

### Step 2: Install Required R Packages

Run the following command in R to install the required packages:

```r
install.packages(
  c("data.table", "R.utils", "flextable",
    "officer", "msigdbr", "png"),
  repos = "https://cloud.r-project.org"
)
```

### Step 3: Prepare the Input Data

Download the publicly available GWAS summary statistics:

[GCST90027158_buildGRCh38.tsv.gz](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027158/GCST90027158_buildGRCh38.tsv.gz)

Place the compressed dataset in the designated course data directory:

```
~/P00_Final_Project_Data/
```

The script reads the compressed dataset directly from this directory. Manual decompression is not required.

### Step 4: Execute the Analysis

Set the R working directory to the folder containing the analysis script.

Run the following command in the R console:

```r
source("GWAS_Analysis_Code.R")
```

Alternatively, the script can be executed from the CoCalc terminal:

```bash
Rscript GWAS_Analysis_Code.R
```

The script performs all data processing, quality control, statistical analysis, gene annotation, pathway annotation, visualization and table generation sequentially. No individual sections need to be executed manually.

An internet connection is required to retrieve Ensembl gene annotations and Reactome pathway data if they are not already available locally.

### Step 5: Access the Results

The script automatically creates an `outputs/` directory within the current working directory and generates the following files:

- `AD_Manhattan_Annotated.png` – Figure 1: Annotated Manhattan plot.
- `Top10_SNPs_with_Genes.docx` – Table 1: Top 10 associated variants, genes and biological pathways.
- `GWAS_Results_Summary.docx` – Table 2: Summary of GWAS results.
- `Significant_Variants.tsv` – All genome-wide significant association results.

The annotated Manhattan plot is displayed at the end of the analysis in an interactive R session, after all results have been generated and saved.

The primary display item of merit is:

`outputs/AD_Manhattan_Annotated.png`

This corresponds to Figure 1 in the final project write-up.

## Software Requirements

The analysis was implemented in R using the following packages:

- data.table
- R.utils
- flextable
- officer
- msigdbr

Install the required packages before running the analysis:

```r
install.packages(
  c("data.table", "R.utils", "flextable",
    "officer", "msigdbr", "png"),
  repos = "https://cloud.r-project.org"
)
```


## Analysis Pipeline

The R script follows the following workflow:

1. Import GWAS summary statistics.
2. Perform data cleaning and quality control.
3. Recover extremely small P-values affected by numerical underflow.
4. Identify and rank genome-wide significant variants using a threshold of P < 5 × 10^-8.
5. Annotate selected variants to overlapping or nearest protein-coding genes.
6. Generate a Manhattan plot with five chromosome-level lead variants and their associated gene symbols.
7. Calculate the genomic inflation factor.
8. Annotate candidate genes using Reactome pathways.
9. Generate a formatted table of the ten most significant variants.
10. Display a summary of the analysis results.

All statistical calculations were performed using the full quality-controlled dataset. Subsampling was implemented only for Manhattan plot visualization, using a fixed random seed of 42.

## Display Item of Merit

The primary display item of merit is the annotated Manhattan plot presented as Figure 1 in the final write-up.

The figure is generated in Section 5 of `analysis.R` and saved to:

```
outputs/AD_Manhattan_Annotated.png
```

The Manhattan plot displays genome-wide genetic associations, the genome-wide significance threshold and five chromosome-level lead variants with their positionally annotated genes.

Displayed -log10(P) values are capped at 60 to improve visualization. This does not affect the original association statistics or variant rankings.


## Analysis Outputs

All generated files are saved in the `outputs/` directory, which is automatically created when the script is executed.

| Output file | Description |
|---|---|
| `outputs/AD_Manhattan_Annotated.png` | Figure 1. Manhattan plot with five chromosome-level lead variants and their positionally annotated genes. |
| `outputs/Top10_SNPs_with_Genes.docx` | Table 1. The ten most statistically significant variants, positional gene annotations, Reactome pathways, odds ratios, confidence intervals and P-values. |
| `outputs/GWAS_Results_Summary.docx` | Table 2. Summary of GWAS results, including variant counts, quality control results, percentage of significant variants, genomic inflation factor and the strongest association. |
| `outputs/Significant_Variants.tsv` | All genome-wide significant variants and their association statistics, including gene annotations for selected variants. |

The Manhattan plot is the primary display item of merit and corresponds to Figure 1 in the final write-up. It is also displayed when the script is run in an interactive R session.

Both tables are exported as editable Word documents and correspond to Tables 1 and 2 in the final write-up.


## Summary of Results

| Metric | Value |
|---|---:|
| Total variants | 21,101,114 |
| Variants retained after QC | 21,101,114 |
| Variants excluded after QC | 0 |
| Genome-wide significant variants | 5,637 |
| Significant variants (%) | 0.03% |
| Genomic inflation factor | 1.08 |
| Lead variant | rs747519137 |
| Lead positional gene | APOE |
| Lead P-value | 5.75E-659 |

The strongest association was observed within the APOE region on chromosome 19. Additional significant associations were identified elsewhere in the genome, including the established BIN1 susceptibility locus on chromosome 2.

## Limitations

This analysis uses published GWAS summary statistics rather than individual-level genotype and phenotype data. LD-based clumping, statistical fine-mapping and functional validation were not performed.

Positional gene annotation identifies candidate genes but does not establish causality. Similarly, Reactome pathway membership provides biological context rather than evidence of statistically significant pathway enrichment.


## Generative AI Usage

ChatGPT was used to support the development of this project, including methodological guidance, R package selection, code development, troubleshooting and interpretation of GWAS results.

A retrospective discussion covering the analytical methodology is available in the following document:

- [AI_Chat_History_BIOM5350.pdf](AI_Chat_History_BIOM5350.pdf) – AI-assisted methodology discussion.


## References

1. Bellenguez, C., et al. (2022). New insights into the genetic etiology of Alzheimer's disease and related dementias. Nature Genetics, 54, 412–436. https://doi.org/10.1038/s41588-022-01024-z

2. Ensembl. Release 113, Homo sapiens GRCh38 gene annotation.

3. Milacic, M., et al. (2024). The Reactome Pathway Knowledgebase 2024. Nucleic Acids Research, 52(D1), D672–D678. https://doi.org/10.1093/nar/gkad1025

4. Liberzon, A., et al. (2011). Molecular signatures database (MSigDB) 3.0. Bioinformatics, 27(12), 1739–1740. https://doi.org/10.1093/bioinformatics/btr260
