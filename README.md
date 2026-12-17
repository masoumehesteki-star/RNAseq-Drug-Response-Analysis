# RNAseq-Drug-Response-Analysis
RNA-seq analysis of olaparib responses in ovarian cancer cell lines using DESeq2 and functional enrichment analysis
# RNA-seq Drug Response Analysis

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
