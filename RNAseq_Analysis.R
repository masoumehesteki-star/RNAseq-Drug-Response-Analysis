# ==========================================
# RNA-seq Analysis
# Dataset: GSE237361
# ==========================================

# 1. Set working directory

setwd("~/Desktop/Transcriptomics_Project")


# 2. Load required packages

library(DESeq2)
library(ggplot2)
library(dplyr)
library(tidyr)


# 3. Read count data

counts_file <- file.path(
  getwd(),
  "data",
  "GSE237361_featureCounts_for_DESeq2_annotated.txt.gz"
)

counts_raw <- read.delim(
  counts_file,
  header = TRUE,
  check.names = FALSE
)


# 4. Create count matrix

gene_ids <- counts_raw$Geneid

count_matrix <- as.matrix(counts_raw[, -1])

rownames(count_matrix) <- gene_ids

storage.mode(count_matrix) <- "integer"

dim(count_matrix)


# 5. Create sample information

sample_info <- data.frame(
  sample = colnames(count_matrix),
  
  cell_line = ifelse(
    grepl("UWB", colnames(count_matrix)),
    "UWB1.289",
    "OVCAR3"
  ),
  
  treatment = ifelse(
    grepl("olaparib", colnames(count_matrix)),
    "Olaparib",
    "DMSO"
  )
)

rownames(sample_info) <- sample_info$sample

sample_info$cell_line <- factor(sample_info$cell_line)

sample_info$treatment <- factor(
  sample_info$treatment,
  levels = c("DMSO", "Olaparib")
)


# 6. Filter low-expression genes

keep <- rowSums(count_matrix >= 10) >= 4

count_filtered <- count_matrix[keep, ]

dim(count_filtered)


# 7. Save filtered data

write.csv(
  count_filtered,
  "results/Filtered_Count_Matrix.csv"
)


# 8. Quality Control: Count Distribution

plot_data <- as.data.frame(
  log2(count_filtered + 1)
) %>%
  mutate(Gene = row_number()) %>%
  pivot_longer(
    cols = -Gene,
    names_to = "Sample",
    values_to = "Expression"
  )


# 9. Create boxplot

p_boxplot <- ggplot(
  plot_data,
  aes(x = Sample, y = Expression)
) +
  
  geom_boxplot(
    fill = "#8DB6D9",
    color = "#263B50",
    width = 0.65,
    outlier.size = 0.25,
    outlier.alpha = 0.25
  ) +
  
  labs(
    title = "Gene Expression Distribution",
    x = NULL,
    y = "log2(Count + 1)"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 15
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black"
    ),
    
    axis.text.y = element_text(color = "black"),
    
    axis.title.y = element_text(face = "bold"),
    
    axis.line = element_line(linewidth = 0.6)
  )


# 10. Save figure

ggsave(
  filename = "figures/Count_Distribution.png",
  plot = p_boxplot,
  width = 10,
  height = 6,
  dpi = 300
)


# 11. Display figure

print(p_boxplot)


# ==========================================
# End of Day 2
# ==========================================
# ==========================================
# 12. DESeq2: Normalization
# ==========================================

dds <- DESeqDataSetFromMatrix(
  countData = count_filtered,
  colData = sample_info,
  design = ~ cell_line + treatment + cell_line:treatment
)

dds <- estimateSizeFactors(dds)

# Variance stabilizing transformation
vsd <- vst(dds, blind = FALSE)


# ==========================================
# 13. PCA Plot
# ==========================================

pca_data <- plotPCA(
  vsd,
  intgroup = c("cell_line", "treatment"),
  returnData = TRUE
)

percentVar <- round(
  100 * attr(pca_data, "percentVar")
)

p_pca <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = cell_line,
    shape = treatment
  )
) +
  geom_point(size = 4) +
  labs(
    title = "PCA of RNA-seq Samples",
    x = paste0("PC1: ", percentVar[1], "%"),
    y = paste0("PC2: ", percentVar[2], "%"),
    color = "Cell line",
    shape = "Treatment"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

ggsave(
  "figures/PCA_Plot.png",
  p_pca,
  width = 8,
  height = 6,
  dpi = 300
)

print(p_pca)
# ==========================================
# 14. Differential Expression Analysis
# ==========================================

# Run DESeq2

dds <- DESeq(dds)


# ------------------------------------------
# 14.1 OVCAR3: Olaparib vs DMSO
# ------------------------------------------

res_OVC <- results(
  dds,
  name = "treatment_Olaparib_vs_DMSO",
  alpha = 0.05
)


# ------------------------------------------
# 14.2 UWB1.289: Olaparib vs DMSO
# ------------------------------------------

res_UWB <- results(
  dds,
  contrast = list(
    c(
      "treatment_Olaparib_vs_DMSO",
      "cell_lineUWB1.289.treatmentOlaparib"
    )
  ),
  alpha = 0.05
)


# ------------------------------------------
# 14.3 Save Differential Expression Results
# ------------------------------------------

write.csv(
  as.data.frame(res_UWB),
  "results/DEG_UWB.csv"
)

write.csv(
  as.data.frame(res_OVC),
  "results/DEG_OVCAR3.csv"
)


# ------------------------------------------
# 14.4 Summary of Differentially Expressed Genes
# ------------------------------------------

summary(res_UWB)

summary(res_OVC)


# ------------------------------------------
# 14.5 Count Significant Genes
# ------------------------------------------

sig_UWB <- subset(
  as.data.frame(res_UWB),
  padj < 0.05 & !is.na(padj)
)

sig_OVC <- subset(
  as.data.frame(res_OVC),
  padj < 0.05 & !is.na(padj)
)

cat("Significant genes in UWB1.289:", nrow(sig_UWB), "\n")

cat("Significant genes in OVCAR3:", nrow(sig_OVC), "\n")


# ------------------------------------------
# 14.6 Save Significant Genes
# ------------------------------------------

write.csv(
  sig_UWB,
  "results/Significant_DEG_UWB.csv"
)

write.csv(
  sig_OVC,
  "results/Significant_DEG_OVCAR3.csv"
)

# ==========================================
# End of Differential Expression Analysis
# ==========================================
library(EnhancedVolcano)
library(ggplot2)

make_volcano <- function(res, title, outfile) {
  
  df <- as.data.frame(res)
  df <- df[!is.na(df$padj) & !is.na(df$log2FoldChange), ]
  
  # ژن‌های معنی‌دار برای برچسب‌گذاری: ۱۵ ژن با کمترین padj
  sig <- df[df$padj < 0.05 & abs(df$log2FoldChange) > 1, ]
  top_genes <- rownames(sig[order(sig$padj), ])[1:min(15, nrow(sig))]
  
  p <- EnhancedVolcano(
    df,
    lab = rownames(df),
    x = "log2FoldChange",
    y = "padj",
    title = title,
    subtitle = NULL,
    pCutoff = 0.05,
    FCcutoff = 1,
    pointSize = 1.5,
    labSize = 3.5,
    selectLab = top_genes,
    drawConnectors = TRUE,
    widthConnectors = 0.4,
    max.overlaps = Inf,
    col = c("grey70", "grey70", "royalblue", "firebrick"),
    colAlpha = 0.7,
    legendPosition = "bottom",
    caption = paste0("Total genes = ", nrow(df))
  )
  
  ggsave(paste0("figures/", outfile, ".png"), p,
         width = 9, height = 8, dpi = 300)
  ggsave(paste0("figures/", outfile, ".pdf"), p,
         width = 9, height = 8)
  
  return(p)
}

p_volcano_UWB <- make_volcano(res_UWB, "Olaparib Response in UWB1.289", "Volcano_UWB")
p_volcano_OVC <- make_volcano(res_OVC, "Olaparib Response in OVCAR3", "Volcano_OVCAR3")

print(p_volcano_UWB)
print(p_volcano_OVC)
# ==========================================
# 16. GO and KEGG Enrichment Analysis
# ==========================================

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

# ------------------------------------------
# 16.1 Prepare gene lists
# ------------------------------------------

prepare_genes <- function(res) {
  
  df <- as.data.frame(res)
  
  df <- df[
    !is.na(df$padj) &
      !is.na(df$log2FoldChange),
  ]
  
  significant <- df[
    df$padj < 0.05 &
      abs(df$log2FoldChange) > 1,
  ]
  
  list(
    significant = rownames(significant),
    universe = rownames(df)
  )
}

genes_UWB <- prepare_genes(res_UWB)
genes_OVC <- prepare_genes(res_OVC)


# ------------------------------------------
# 16.2 Convert gene symbols to Entrez IDs
# ------------------------------------------

convert_genes <- function(genes) {
  
  mapped <- bitr(
    unique(genes),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  
  unique(mapped$ENTREZID)
}


# ------------------------------------------
# 16.3 Enrichment function
# ------------------------------------------

run_enrichment <- function(gene_data, cell_name) {
  
  gene_ids <- convert_genes(gene_data$significant)
  universe_ids <- convert_genes(gene_data$universe)
  
  cat(
    cell_name,
    "- mapped significant genes:",
    length(gene_ids),
    "\n"
  )
  
  # GO Biological Process
  
  go_result <- enrichGO(
    gene = gene_ids,
    universe = universe_ids,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )
  
  # KEGG Pathways
  
  kegg_result <- enrichKEGG(
    gene = gene_ids,
    universe = universe_ids,
    organism = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05
  )
  
  # Save results
  
  write.csv(
    as.data.frame(go_result),
    paste0("results/GO_", cell_name, ".csv"),
    row.names = FALSE
  )
  
  write.csv(
    as.data.frame(kegg_result),
    paste0("results/KEGG_", cell_name, ".csv"),
    row.names = FALSE
  )
  
  # Save GO plot
  
  if (nrow(as.data.frame(go_result)) > 0) {
    
    p_go <- dotplot(
      go_result,
      showCategory = 15
    ) +
      ggtitle(paste("GO Biological Process -", cell_name)) +
      theme_classic(base_size = 12)
    
    ggsave(
      paste0("figures/GO_", cell_name, ".png"),
      p_go,
      width = 10,
      height = 8,
      dpi = 300
    )
  }
  
  # Save KEGG plot
  
  if (nrow(as.data.frame(kegg_result)) > 0) {
    
    p_kegg <- dotplot(
      kegg_result,
      showCategory = 15
    ) +
      ggtitle(paste("KEGG Pathways -", cell_name)) +
      theme_classic(base_size = 12)
    
    ggsave(
      paste0("figures/KEGG_", cell_name, ".png"),
      p_kegg,
      width = 10,
      height = 8,
      dpi = 300
    )
  }
  
  return(list(
    GO = go_result,
    KEGG = kegg_result
  ))
}


# ------------------------------------------
# 16.4 Run enrichment for both cell lines
# ------------------------------------------

enrich_UWB <- run_enrichment(
  genes_UWB,
  "UWB"
)

enrich_OVC <- run_enrichment(
  genes_OVC,
  "OVCAR3"
)

# ==========================================
# End of Enrichment Analysis
# ==========================================
nrow(as.data.frame(enrich_UWB$GO))
nrow(as.data.frame(enrich_UWB$KEGG))
nrow(as.data.frame(enrich_OVC$GO))
nrow(as.data.frame(enrich_OVC$KEGG))
c(
  UWB_GO = sum(enrich_UWB$GO@result$p.adjust < 0.05, na.rm=TRUE),
  UWB_KEGG = sum(enrich_UWB$KEGG@result$p.adjust < 0.05, na.rm=TRUE),
  OVC_GO = sum(enrich_OVC$GO@result$p.adjust < 0.05, na.rm=TRUE),
  OVC_KEGG = sum(enrich_OVC$KEGG@result$p.adjust < 0.05, na.rm=TRUE)
)
head(as.data.frame(enrich_UWB$GO)[, c("Description", "p.adjust", "Count")], 15)
head(
  as.data.frame(enrich_UWB$KEGG)[
    , c("Description", "p.adjust", "Count")
  ],
  15
)
head(
  as.data.frame(enrich_OVC$KEGG)[
    , c("Description", "p.adjust", "Count")
  ],
  15
)
head(
  as.data.frame(enrich_OVC$GO)[
    , c("Description", "p.adjust", "Count")
  ],
  15
)
