############################################################
### DESeq2 DEI by Cell Subtype (isoform level)

# Load required libraries
library(Seurat)
library(DESeq2)
library(tidyverse)
library(patchwork)
library(EnhancedVolcano)

# Load Seurat object
all_samples_integrated <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/all_samples_integrated.rds")

# Output directory
output_dir <- "/data/gpfs/projects/punim1901/new_results_GenBio"


############################################################
# Define cell subtypes and plot colours

cell_types <- c("Pre-Unciliated", "Unciliated", "Ciliated",
                "Secretory", "Pre-Ciliated", "Proliferative")

subtype_colors <- c(
  "Pre-Unciliated" = "#F8766D",
  "Unciliated"     = "#ABA300",
  "Ciliated"       = "#0CB702",
  "Secretory"      = "#00BFC4",
  "Pre-Ciliated"   = "#849AFF",
  "Proliferative"  = "#FF61CC")

# Store results in lists (robust if a subtype is skipped)
res_list     <- list()
sig_res_list <- list()


############################################################
# Loop through each cell subtype

for (cell in cell_types) {
  message(paste0("\nRunning analysis for: ", cell))
  
  # Subset Seurat object
  subset_obj <- subset(all_samples_integrated, subset = cell_type == cell)
  
  # Aggregate pseudobulk counts
  pseudobulk_counts <- AggregateExpression(subset_obj,
                                           group.by = c("orig.ident", "batch", "fertility"),
                                           assays = "iso", slot = "counts")$iso
  
  # Create metadata for the pseudobulk groups
  group_metadata <- data.frame(group_id = colnames(pseudobulk_counts)) %>%
    separate(group_id, into = c("orig.ident", "batch", "fertility"), sep = "_") %>%
    left_join(subset_obj@meta.data %>%
                select(orig.ident, batch, fertility) %>%
                distinct(),
              by = "orig.ident") %>%
    mutate(group_id = colnames(pseudobulk_counts)) %>%
    rename(batch = batch.x, fertility = fertility.x) %>%
    select(-batch.y, -fertility.y) %>%
    drop_na(batch, fertility)
  
  
  ##########################################################
  # Check whether batch and fertility are confounded (this subtype only)
  
  sample_metadata <- group_metadata %>%
    select(orig.ident, batch, fertility) %>%
    distinct()
  
  batch_table <- table(
    sample_metadata$batch,
    sample_metadata$fertility)
  
  print(batch_table)
  
  sample_metadata$batch     <- factor(sample_metadata$batch)
  sample_metadata$fertility <- factor(sample_metadata$fertility)
  
  design_matrix <- model.matrix(
    ~ batch + fertility,
    data = sample_metadata)
  
  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    warning(
      cell, ": Batch and fertility are confounded. ",
      "Their effects cannot be independently estimated.")
  } else {
    message(
      cell, ": Batch and fertility are not fully confounded. ",
      "Their effects can be independently estimated.")
  }
  
  # Skip subtypes without replicates in both groups
  if (any(table(sample_metadata$fertility) < 2)) {
    warning(cell, ": fewer than 2 samples in a fertility group. Skipping.")
    next
  }
  
  
  ##########################################################
  # Create DESeq2 dataset
  
  dds <- DESeqDataSetFromMatrix(round(pseudobulk_counts),
                                colData = group_metadata,
                                design = ~ batch + fertility)
  
  # Filter lowly expressed isoforms
  keep <- rowSums(counts(dds) >= 10) >= 2
  dds <- dds[keep, ]
  
  # Run DESeq2
  dds <- DESeq(dds)
  
  # Get DESeq2 results for Infertile vs Fertile
  # Positive log2FC / stat = higher in Infertile
  res <- results(dds, contrast = c("fertility", "Infertile", "Fertile"))
  
  # Save full results (all isoforms) in environment
  assign(paste0("res_", gsub("-", "_", cell)), res, envir = .GlobalEnv)
  res_list[[cell]] <- res
  
  # Add transcript column
  res <- res %>%
    as.data.frame() %>%
    rownames_to_column("transcript")
  
  # Export full results to CSV
  write.csv(res,
            file.path(output_dir,
                      paste0("DEI_analysis_noBEC_", gsub("-", "_", cell), ".csv")),
            row.names = FALSE)
  
  # Extract significant DEIs
  sig_res <- res %>%
    filter(padj < 0.05, abs(log2FoldChange) > 0.585)
  
  # Save significant DEIs in environment
  assign(paste0("sig_res_", gsub("-", "_", cell)), sig_res, envir = .GlobalEnv)
  sig_res_list[[cell]] <- sig_res
  
  # Export significant DEIs to CSV
  write.csv(sig_res,
            file.path(output_dir,
                      paste0("sig_DEIs_noBEC_", gsub("-", "_", cell), ".csv")),
            row.names = FALSE)
  
  # Volcano plot for all isoforms
  plot <- EnhancedVolcano(res, lab = res$transcript,
                          x = 'log2FoldChange', y = 'padj',
                          pCutoff = 0.05, FCcutoff = 0.585,
                          pointSize = 3, titleLabSize = 20,
                          title = paste0("DEIs - ", cell, " (Infertile vs Fertile)"),
                          subtitle = NULL,
                          legendPosition = 'bottom')
  print(plot)
}


############################################################
# Combined volcano plots (default colours)

volcano_plots <- list()

for (cell in names(res_list)) {
  res_data <- res_list[[cell]]
  
  volcano_plots[[cell]] <- EnhancedVolcano(
    res_data, lab = rownames(res_data),
    x = 'log2FoldChange', y = 'padj',
    pCutoff = 0.05, FCcutoff = 0.585,
    pointSize = 3, axisLabSize = 14, labSize = 5,
    title = paste0(cell, " DEIs - Infertile vs Fertile"),
    titleLabSize = 18, subtitle = NULL,
    legendPosition = 'none',
    caption = NULL)
}

combined_plot <- wrap_plots(volcano_plots, ncol = 3) +
  plot_annotation(theme = theme(plot.title = element_text(size = 18, hjust = 0.5))) +
  plot_layout(guides = "collect")

print(combined_plot)


############################################################
# Combine significant DEIs into one dataframe

merged_DEIs <- bind_rows(lapply(
  names(sig_res_list),
  function(cell) sig_res_list[[cell]] %>% mutate(source = cell)))

unique_transcript_count <- merged_DEIs %>%
  summarise(unique_transcripts = n_distinct(transcript))
print(unique_transcript_count)

write.csv(merged_DEIs,
          file.path(output_dir, "merged_DEIs_noBEC.csv"),
          row.names = FALSE)


###Volcano plots per cell subtype
pu <- EnhancedVolcano(res_Pre_Unciliated, lab = rownames(res_Pre_Unciliated),
                      x = 'log2FoldChange', y = 'padj',
                      pCutoff = 0.05, FCcutoff = 0.585,
                      pointSize = 2, labSize = 4, axisLabSize = 14,  
                      title = "Pre-Unciliated DETs - Infertile vs Fertile", titleLabSize = 18,
                      subtitle = NULL,
                      col = c("#717171","#717171","#717171","#F8766D"),
                      legendPosition = 'none', caption = NULL)
u <- EnhancedVolcano(res_Unciliated, lab = rownames(res_Unciliated),
                     x = 'log2FoldChange', y = 'padj',
                     pCutoff = 0.05, FCcutoff = 0.585,
                     pointSize = 2, labSize = 4, axisLabSize = 14,  
                     title = "Unciliated DETs - Infertile vs Fertile", titleLabSize = 18,
                     subtitle = NULL,
                     col = c("#717171","#717171","#717171","#ABA300"),
                     legendPosition = 'none', caption = NULL)
c <- EnhancedVolcano(res_Ciliated, lab = rownames(res_Ciliated),
                     x = 'log2FoldChange', y = 'padj',
                     pCutoff = 0.05, FCcutoff = 0.585,
                     pointSize = 2, labSize = 4, axisLabSize = 14,  
                     title = "Ciliated DETs - Infertile vs Fertile", titleLabSize = 18,
                     subtitle = NULL,
                     col = c("#717171","#717171","#717171","#0CB702"),
                     legendPosition = 'none', caption = NULL)
s <- EnhancedVolcano(res_Secretory, lab = rownames(res_Secretory),
                     x = 'log2FoldChange', y = 'padj',
                     pCutoff = 0.05, FCcutoff = 0.585,
                     pointSize = 2, labSize = 4, axisLabSize = 14,  
                     title = "Secretory DETs - Infertile vs Fertile", titleLabSize = 18,
                     subtitle = NULL,
                     col = c("#717171","#717171","#717171","#00BFC4"),
                     legendPosition = 'none', caption = NULL)
pc <- EnhancedVolcano(res_Pre_Ciliated, lab = rownames(res_Pre_Ciliated),
                      x = 'log2FoldChange', y = 'padj',
                      pCutoff = 0.05, FCcutoff = 0.585,
                      pointSize = 2, labSize = 4, axisLabSize = 14, 
                      title = "Pre-Ciliated DETs - Infertile vs Fertile", titleLabSize = 18,
                      subtitle = NULL,
                      col = c("#717171","#717171","#717171","#849AFF"),
                      legendPosition = 'none', caption = NULL)
p <- EnhancedVolcano(res_Proliferative, lab = rownames(res_Proliferative),
                     x = 'log2FoldChange', y = 'padj',
                     pCutoff = 0.05, FCcutoff = 0.585,
                     pointSize = 2, labSize = 4, axisLabSize = 14,  
                     title = "Proliferative DETs - Infertile vs Fertile", titleLabSize = 18,
                     subtitle = NULL,
                     col = c("#717171","#717171","#717171","#FF61CC"),
                     legendPosition = 'none', caption = NULL)  

combined_plot_2 <- (wrap_plots(pu, u, c, s, pc, p, ncol = 3)) +
  plot_annotation(theme = theme(plot.title = element_text(size = 18, hjust = 0.5)))
print(combined_plot_2)


###Generate legend
# Dummy data for legend
legend_data <- data.frame(Group = factor(c("Pre-Unciliated DET", "Unciliated DET", "Ciliated DET",
                                           "Secretory DET", "Pre-Ciliated DET", "Proliferative DET", "Not Significant"),
                                         levels = c("Pre-Unciliated DET", "Unciliated DET", "Ciliated DET",
                                                    "Secretory DET", "Pre-Ciliated DET", "Proliferative DET", "Not Significant")),
                          x = 1:7, y = 1)

# Define matching colors
legend_colors <- c( "Pre-Unciliated DET" = "#F8766D",
                    "Unciliated DET" = "#ABA300",
                    "Ciliated DET" = "#0CB702",
                    "Secretory DET" = "#00BFC4",
                    "Pre-Ciliated DET" = "#849AFF",
                    "Proliferative DET" = "#FF61CC",
                    "Not Significant" = "#717171")

# Generate the plot
ggplot(legend_data, aes(x = x, y = y, color = Group)) +
  geom_point(size = 5) +
  scale_color_manual(values = legend_colors) +
  guides(color = guide_legend(override.aes = list(size = 5), nrow = 7)) +  # <-- force single row
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 12))
