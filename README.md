# RNAseq-Drug-Response-Analysis
RNA-seq analysis of olaparib responses in ovarian cancer cell lines using DESeq2 and functional enrichment analysis


## Overview

This project presents an independent bioinformatics reanalysis of RNA-seq data to investigate transcriptional responses to Olaparib in two ovarian cancer cell lines: UWB1.289 and OVCAR3.



## Dataset

- **GEO accession:** GSE237361
- **Cell lines:** UWB1.289 and OVCAR3
- **Treatment:** Olaparib and DMSO control
- **Replicates:** 4 per experimental group
- **Total samples:** 16

## Analysis Workflow

1. Count matrix preparation and filtering
2. Sample normalization and quality assessment
3. Principal Component Analysis (PCA)
4. Differential Gene Expression Analysis using DESeq2
5. Volcano plot visualization
6. Gene Ontology (GO) enrichment analysis
7. KEGG pathway enrichment analysis
8. Comparative analysis of treatment responses

## Tools and Packages

- R
- DESeq2
- ggplot2
- EnhancedVolcano
- clusterProfiler
- org.Hs.eg.db

- ## References

1. Gronauer R, Madersbacher L, Monfort-Lanzas P, et al. (2024). [Integrated immunogenomic analyses of high-grade serous ovarian cancer reveal vulnerability to combination immunotherapy](https://doi.org/10.3389/fimmu.2024.1489235). *Frontiers in Immunology*. DOI: 10.3389/fimmu.2024.1489235.

2. [GEO Dataset: GSE237361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237361).
