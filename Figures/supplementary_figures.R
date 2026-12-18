### ====================================================================================================================
### Supplementary Figures script
### ====================================================================================================================

# Load required libraries
library(Seurat)
library(ggplot2)
library(CellChat)
library(biomaRt)
library(clustree)
library(cowplot)
library(curl)
library(dittoSeq)
library(dorothea)
library(dplyr)
library(EnhancedVolcano)
library(fgsea)
library(forcats)
library(ggh4x)
library(ggraph)
library(ggrepel)
library(ggpattern)
library(grid)
library(gridExtra)
library(igraph)
library(IsoformSwitchAnalyzeR)
library(msigdbr)
library(patchwork)
library(pfamAnalyzeR)
library(pheatmap)
library(presto)
library(RColorBrewer)
library(readr)
library(readxl)
library(reshape2)
library(rlang)
library(scales)
library(stringr)
library(tibble)
library(tidygraph)
library(tidyr)
library(UpSetR)
library(VennDiagram)
library(viridis)


### ====================================================================================================================   
# Load seurat object RDS (RNA + iso assays of all 6 samples)
  all_samples_integrated <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/all_samples_integrated.rds")


### ====================================================================================================================   
### Supplementary Figure 1

# A - Epithelial cell marker genes
  FeaturePlot(all_samples_integrated, reduction="umap", features=c("EPCAM","CDH1","KRT8"), ncol=3)


# B - Stem cell marker genes
  FeaturePlot(all_samples_integrated, reduction="umap", features=c("SOX9","AXIN2","CDH2","FUT4"), ncol=4)


# C -  Clustree plot
  all_samples_clustree <- FindClusters(all_samples_integrated, reduction = "umap", resolution = seq(0.05, 0.6, 0.05), dims = 1:10)
  clustree <- clustree(all_samples_clustree, prefix = "RNA_snn_res.", node_size_range = c(5, 15))
  clustree + theme(axis.text = element_text(size = 0), axis.title = element_text(size = 0),    
                   legend.text = element_text(size = 12),
                   legend.title = element_text(size = 13)) +
    labs(edge_alpha = "Proportion", colour = "Resolution", size = "Node Size")



### ====================================================================================================================
### Supplementary Figure 2
  
# A - David Analysis of clusters
  # Import all cell DAVID analysis datasets
  file_path <- "/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/david_analysis/cluster_pathways.xlsx"
  
  # Get the names of all sheets
  sheet_names <- excel_sheets(file_path)
  sheets_list <- lapply(sheet_names, function(sheet) {
    read_excel(path = file_path, sheet = sheet)})
  names(sheets_list) <- sheet_names
  
  # Define 6 upregulated cell subtypes only
  subtypes <- list("Pre-Unciliated" = sheets_list[["pre_unciliated_up"]],
                   "Unciliated"     = sheets_list[["unciliated_up"]],
                   "Ciliated"       = sheets_list[["ciliated_up"]],
                   "Secretory"      = sheets_list[["secretory_up"]],
                   "Pre-Ciliated"   = sheets_list[["pre_ciliated_up"]],
                   "Proliferative"  = sheets_list[["proliferative_up"]])
  
  # Loop over subtypes and plot
  for (i in seq_along(subtypes)) {cell_type <- names(subtypes)[i]
  up_df <- subtypes[[i]]
  if (nrow(up_df) == 0) next  # Skip if empty
  up_df$Direction <- "Up"
  
  combined_df <- up_df %>%
    filter(Pvalue < 0.05)
  
  combined_df$log10P <- -log10(combined_df$Pvalue)
  
  combined_df <- combined_df %>%
    group_by(Term, Direction) %>%
    slice(1) %>%
    ungroup()
  
  # Order terms
  combined_df <- combined_df %>%
    arrange(Category, desc(log10P))
  combined_df$Term <- factor(combined_df$Term, levels = rev(unique(combined_df$Term)))
  
  # Define the desired order for categories
  category_levels <- c("Biological Process", "Cellular Component", "Molecular Function", "KEGG Pathway")
  
  # Recode and set as factor
  combined_df$Category <- recode(combined_df$Category,
                                 "GOTERM_BP_DIRECT" = "Biological Process",
                                 "GOTERM_CC_DIRECT" = "Cellular Component",
                                 "GOTERM_MF_DIRECT" = "Molecular Function",
                                 "KEGG_PATHWAY"     = "KEGG Pathway")
  combined_df$Category <- factor(combined_df$Category, levels = category_levels)
  custom_colors <- c("Biological Process" = "#849AFF", "Cellular Component" = "#CBD2FF",
                     "Molecular Function" = "#00C094", "KEGG Pathway"     = "#53B400")
  
  p <- ggplot(combined_df, aes(x = log10P, y = Term, fill = Category)) +
    geom_col(width = 0.6) +
    geom_point(aes(size = Count), shape = 21, color = "black", stroke = 0.3) +
    scale_size_continuous(range = c(5, 10)) +
    geom_text(aes(label = Count), size = 3, color = "black", vjust = 0.5, fontface = "bold") +
    scale_x_continuous(name = expression(-log[10](P[adj]))) +
    scale_fill_manual(values = custom_colors) +
    labs(title = paste(cell_type, "Cluster"),
         y = NULL, fill = "Category", size = "Gene Count") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 12),
          axis.text.x = element_text(size = 10),
          plot.title = element_text(size = 16, face = "bold"),
          legend.text = element_text(size = 11),
          legend.title = element_text(size = 11, face = "bold"))
  
  # Save plot
  assign(paste0("plot_", i), p)}
  
  # Combine and display all 6 plots with shared legend
  legend <- get_legend(plot_2 + theme(legend.position = "right"))
  combined_plot <- plot_grid(plot_1 + theme(legend.position = "none"),
                             plot_2 + theme(legend.position = "none"),
                             plot_3 + theme(legend.position = "none"),
                             plot_4 + theme(legend.position = "none"),
                             plot_5 + theme(legend.position = "none"),
                             plot_6 + theme(legend.position = "none"), ncol = 3)
  plot_grid(combined_plot, legend, ncol = 2, rel_widths = c(0.85, 0.15))
  

# B - Glandular and Luminal Marker Gene Expression
  # Switch back to gene-level assay
  DefaultAssay(all_samples_integrated) <- "RNA"
  # Luminal and glandular marker gene sets
  luminal_genes   <- c("PTGS1","VTCN1","CLDN22","IL6","LEFTY1","LGR5","CRISP3","PAX2","SULT1E1")
  glandular_genes <- c("FOXA2","MUC1","PAEP","CXCL14","DPP4","GPX3","SCGB2A2","ABCG1","IER3","MUC16","SLPI")
  
  # Compute receptivity score using AddModuleScore
  all_samples_integrated <- AddModuleScore(all_samples_integrated, 
                                           features = list(luminal_genes), name = "Luminal")
  all_samples_integrated <- AddModuleScore(all_samples_integrated, 
                                           features = list(glandular_genes), name = "Glandular")
  
  # Extract UMAP coordinates and receptivity scores
  umap_data <- as.data.frame(Embeddings(all_samples_integrated, reduction = "umap"))
  umap_data$Luminal <- all_samples_integrated$Luminal1  # Extract the score from metadata
  umap_data$Glandular <- all_samples_integrated$Glandular1
  umap_data$cell_type <- all_samples_integrated$cell_type
  
  # Calculate common limits for color scale
  score_range <- range(c(umap_data$Luminal, umap_data$Glandular), na.rm = TRUE)
  
  # UMAP of glandular and luminal marker genes with consistent color scale
  LE <- ggplot(umap_data, aes(x = umap_1, y = umap_2, color = Luminal)) +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_viridis(option = "plasma", limits = score_range) +
    labs(color = "Expression", x = "UMAP 1", y = "UMAP 2", title = "Luminal Marker Gene Expression") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face="bold", size=20),
          legend.position = "none")
  GE <- ggplot(umap_data, aes(x = umap_1, y = umap_2, color = Glandular)) +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_viridis(option = "plasma", limits = score_range) +
    labs(color = "Expression", x = "UMAP 1", y = "UMAP 2", title = "Glandular Marker Gene Expression") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face="bold", size=20))
  LE + GE


# C - Cell Cycle Phase
  seurat_obj <- all_samples_integrated
  s.genes <- Seurat::cc.genes$s.genes
  g2m.genes <- Seurat::cc.genes$g2m.genes
  seurat_obj <- CellCycleScoring(seurat_obj, s.features = s.genes, g2m.features = g2m.genes,
                                 set.ident = TRUE)
  colours <- c("G1" = "#849AFF", "S" = "#0CB702", "G2M" = "#FF61CC")
  DimPlot(seurat_obj, group.by = "Phase", reduction = "umap", cols = colours) + ggtitle("Cell Cycle Phase")


# D - Spatial mapping of endometrial epithelial cell subtypes (Created in BioRender)



### ====================================================================================================================
### Supplementary Figure 3

# A - Total gene and isoform count by fertility
  counts <- AggregateExpression(all_samples_integrated, assays = "iso", 
                                return.seurat = FALSE, group.by="fertility")
  as.data.frame(counts) -> df
  row.names(df) -> df$gene
  
  # Split transcript ids into gene and transcript id
  pseudobulk_data <- df %>% separate(gene, into = c("transcript_id", "gene_id"), sep = "-",  extra = "merge") 
  
  # Select cell type columns and gather into long format
  long_data <- pseudobulk_data %>%
    pivot_longer(cols = starts_with("iso."),
                 names_to = "fertility", values_to = "expression")
  
  # Filter for non-zero expression to identify genes and isoforms expressed in each cell type
  filtered_data <- long_data %>%
    filter(expression > 0) %>%
    dplyr::select(fertility, transcript_id, gene_id) %>%
    distinct()
  
  # Calculate unique gene and isoform counts for each cell type
  cell_type_summary <- filtered_data %>%
    group_by(fertility) %>%
    summarise(num_genes = n_distinct(gene_id),
              num_isoforms = n_distinct(transcript_id)) %>%
    pivot_longer(cols = c(num_genes, num_isoforms), 
                 names_to = "Category", values_to = "Count")
  
  # Plot gene and isoform count
  p1 <- ggplot(cell_type_summary, aes(x = fertility, y = Count, fill = Category)) +
    geom_bar(stat = "identity",
             position = position_dodge(width = 0.7), width = 0.6) +
    geom_text(aes(label = scales::comma(Count)),
              position = position_dodge(width = 0.7),
              vjust = -0.3, size = 3.5) +
    scale_x_discrete(labels = c("iso.Fertile" = "Fertile", "iso.Infertile" = "Infertile")) +
    scale_fill_manual(values = c("num_genes" = "#849AFF", "num_isoforms" = "#CBD2FF"),
                      labels = c("num_genes" = "Genes", "num_isoforms" = "Isoforms")) +
    labs(title = "Total Number of\n Genes and Isoforms", y = "Count") +
    theme_minimal() +
    theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.title.x = element_text(size = 0),
          axis.title.y = element_text(size = 12),
          axis.text.x = element_text(size = 12, face = "bold"),
          axis.text.y = element_text(size = 10),
          legend.title = element_blank(),
          legend.text = element_text(size = 10),
          legend.position = "right")


# B - Plot of coding vs non-coding genes
  # Import SQANTI dataset
  SQANTI <- read.csv("/data/gpfs/projects/punim1901/flames_v2/flames_output/remove_unknownstrand_classification.txt", sep ='\t')
  
  # Aggregate the expression data by cell type 
  counts <- AggregateExpression(all_samples_integrated, assays = "iso", 
                                return.seurat = FALSE, group.by="fertility")
  as.data.frame(counts) -> df
  row.names(df) -> df$gene
  
  # Split transcript ids into gene and transcript id
  pseudobulk_data <- df %>%
    mutate(transcript_id = sub("-.*", "", gene),
           gene_id = sub("^[^-]+-", "", gene))
  
  # Plot the structural category across fertility
  merged_data <- merge(pseudobulk_data, SQANTI, 
                       by.x = "transcript_id", by.y = "isoform", all.x = TRUE)
  
  # Pivot pseudobulk data to long format
  long_data <- merged_data %>%
    pivot_longer(cols = starts_with("iso."),
                 names_to = "fertility", values_to = "expression")
  
  # Generate new df that we can use for plotting attributes defined by fertility
  filtered_data <- long_data %>%
    filter(expression > 0) %>%
    distinct()
  
  # Calculate unique counts of genes and isoforms per structural category and fertility
  category_summary <- filtered_data %>%
    filter(!is.na(structural_category)) %>%
    group_by(fertility, structural_category, subcategory, coding) %>%
    summarise(num_genes = n_distinct(gene_id),
              num_isoforms = n_distinct(transcript_id),
              .groups = "drop")
  
  # Extract data frame
  if (is.data.frame(merged_data)) {
    merged_df <- merged_data
    
  } else if (is.list(merged_data)) {
    
    dfs <- merged_data[sapply(merged_data, is.data.frame)]
    
    if (length(dfs) == 0) {
      stop("No data frame found in merged_data.")
    }
    
    merged_df <- dfs[[1]]
    
  } else {
    stop("merged_data is not a data frame or list.")}
  
  # Force columns to plain vectors
  gene_id_vec <- as.character(unlist(merged_df$gene_id))
  coding_vec  <- as.character(unlist(merged_df$coding))
  
  # Clean coding labels
  coding_vec <- tolower(coding_vec)
  
  coding_vec[is.na(coding_vec)] <- "non_coding"
  coding_vec[coding_vec != "coding"] <- "non_coding"
  
  # Build clean data frame
  clean_df <- data.frame(gene_id = gene_id_vec,
                         coding  = coding_vec,
                         stringsAsFactors = FALSE)
  
  # Remove duplicate genes
  clean_df <- clean_df[!duplicated(clean_df$gene_id), ]
  
  # Manual count
  tab <- table(clean_df$coding)
  
  summary <- data.frame(coding = names(tab),
                        num_genes = as.numeric(tab),
                        stringsAsFactors = FALSE)
  
  p2 <- ggplot(summary, aes(x = coding, y = num_genes, fill = coding)) +
    geom_bar(stat = "identity", width = 0.7) +
    geom_text(aes(label = num_genes),
              vjust = -0.4, size = 4) +
    scale_fill_manual(
      values = c("coding" = "#00BFC4",
                 "non_coding" = "#A1E6E8"),
      labels = c("coding" = "Coding Genes",
                 "non_coding" = "Non-Coding Genes")) +
    scale_x_discrete(labels = c("coding" = "Coding\nGenes",
                                "non_coding" = "Non-Coding\nGenes")) +
    labs(title = "Number of Coding\nvs Non-Coding Genes",
         x = NULL, y = "Number of Genes", fill = "Coding Status") +
    theme_minimal() +
    theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
          axis.text.x = element_text(size = 12, face = "bold"),
          axis.text.y = element_text(size = 12),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.position = "none")


# C - Proportion of coding isoforms
  category_summary_collapsed <- category_summary %>%
    filter(!is.na(coding)) %>%
    group_by(fertility, coding) %>%
    summarise(num_isoforms = sum(num_isoforms),
              .groups = "drop") %>%
    group_by(fertility) %>%
    mutate(prop = num_isoforms / sum(num_isoforms),
           label = scales::percent(prop, accuracy = 0.1))
  
  p3 <- ggplot(category_summary_collapsed,
               aes(x = fertility, y = num_isoforms, fill = coding)) +
    geom_bar(stat = "identity", position = "fill", width = 0.8) +
    geom_text(aes(label = label),
              position = position_fill(vjust = 0.5), size = 4) +
    scale_fill_manual(values = c("coding" = "#00BFC4", "non_coding" = "#A1E6E8"),
                      labels = c("coding" = "Coding", "non_coding" = "Non-Coding")) +
    labs(title = "Proportion of Coding Isoforms", y = "Percentage of Isoforms", fill = "Coding Status") +
    scale_y_continuous(labels = scales::percent) +
    scale_x_discrete(labels = c("iso.Fertile" = "Fertile",
                                "iso.Infertile" = "Infertile")) +
    theme_minimal() +
    theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.text.x = element_text(size = 11, face = "bold"),
          axis.text.y = element_text(size = 12),
          legend.title = element_text(size = 12, face = "bold"),
          legend.text = element_text(size = 11),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  
# Plotting of figure A, B, C
  p1 + p2 + p3


# # D - Transcript biotypes of all isoforms
#   # Aggregate the expression data by fertility
#   counts <- AggregateExpression(all_samples_integrated, assays = "iso",
#                                 return.seurat = FALSE, group.by="fertility")
#   
#   as.data.frame(counts) -> df
#   row.names(df) -> df$gene
#   
#   # Split transcript ids into gene and transcript id
#   pseudobulk_data <- df %>% separate(gene, into = c("transcript_id", "gene_id"), sep = "-",  extra = "merge")
#   pseudobulk_data$transcript_id <- sub("\\..*", "", pseudobulk_data$transcript_id)
#   
#   # Select fertility columns and gather into long format
#   long_data <- pseudobulk_data %>%
#     pivot_longer(cols = starts_with("iso."), names_to = "fertility", values_to = "expression")
#   
#   # Filter for non-zero expression
#   filtered_data <- long_data %>%
#     filter(expression > 0) %>%
#     dplyr::select(fertility, transcript_id, gene_id) %>%
#     distinct()
#   
#   # Retrieve gene biotype from Ensembl
#   mart <- useEnsembl(biomart = "ENSEMBL_MART_ENSEMBL",
#                      dataset = "hsapiens_gene_ensembl",
#                      host = "https://jan2020.archive.ensembl.org")
#   biotype_info_transcript <- getBM(attributes = c("ensembl_transcript_id","transcript_biotype","transcript_length"),
#                                    filters = 'ensembl_transcript_id',
#                                    values = filtered_data$transcript_id, mart = mart)
#   
#   # Merge BioMart data into filtered expression data
#   merged_biomart_data <- merge(filtered_data, biotype_info_transcript,
#                                by.x = "transcript_id", by.y = "ensembl_transcript_id", all.x = TRUE)
#   
#   
#   # Reassign transcript_biotype to "BambuTx" if transcript_id starts with "BambuTx"
#   merged_biomart_data$transcript_id <- trimws(as.character(merged_biomart_data$transcript_id))
#   merged_biomart_data <- merged_biomart_data %>%
#     mutate(transcript_biotype = ifelse(grepl("^BambuTx", transcript_id), "BambuTx", transcript_biotype))
#   
#   # Prepare the summary data
#   category_summary <- merged_biomart_data %>%
#     group_by(fertility, transcript_biotype) %>%
#     summarise(num_isoforms = n(), .groups = "drop") %>%
#     group_by(fertility) %>%
#     mutate(proportion = num_isoforms / sum(num_isoforms)) %>%
#     ungroup()
#   
#   # Group transcript_biotypes with proportion < 0.5% into "Other"
#   category_summary <- category_summary %>%
#     mutate(transcript_biotype = ifelse(proportion < 0.005, "Other", as.character(transcript_biotype))) %>%
#     group_by(fertility, transcript_biotype) %>%
#     summarise(num_isoforms = sum(num_isoforms), .groups = "drop") %>%
#     group_by(fertility) %>%
#     mutate(proportion = num_isoforms / sum(num_isoforms)) %>%
#     ungroup()
#   
#   # Ensure consistent factor order for fertility and transcript_biotype
#   category_summary <- category_summary %>%
#     mutate(fertility = factor(fertility, levels = unique(fertility)),
#            transcript_biotype = factor(transcript_biotype, levels = c(
#              "protein_coding", "lncRNA", "retained_intron", "processed_transcript",
#              "nonsense_mediated_decay", "BambuTx", "processed_pseudogene", "TEC", "Other")))
#    
#   # Create pie chart of transcript subtypes
#   ggplot(category_summary, aes(x = "", y = proportion, fill = transcript_biotype)) +
#     geom_bar(stat = "identity", width = 1, colour="black", size=0.2) +
#     coord_polar(theta = "y", start = pi / 6) +
#     facet_wrap(~fertility, labeller = as_labeller(c("iso.Fertile" = "Fertile", "iso.Infertile" = "Infertile"))) +
#     scale_fill_discrete(
#       labels = c("protein_coding" = "Protein Coding", "lncRNA" = "lncRNA",
#                  "retained_intron" = "Retained Intron", "processed_transcript" = "Processed Transcript",
#                  "nonsense_mediated_decay" = "NMD","BambuTx" = "BambuTx",
#                  "processed_pseudogene" = "Processed Pseudogene", "TEC" = "TEC", "Other" = "Other")) +
#     labs(title = "Transcript Biotypes by Fertility", fill = "Transcript Biotypes") +
#     theme_void() +
#     theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5, margin = margin(b = 10)),
#           plot.margin = margin(10, 100, 10, 10),
#           axis.title = element_blank(),
#           axis.text = element_blank(),
#           axis.ticks = element_blank(),
#           legend.title = element_text(size = 13, face = "bold"),
#           legend.text = element_text(size = 12),
#           strip.text = element_text(size = 14, face = "bold", margin = margin(b = 0)),
#           panel.grid = element_blank())



### ====================================================================================================================
### Supplementary Figure 4

# A - Cell subtype DEI volcano plots
  # Load in DETs
  pre_unciliated_DE_iso <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Pre_Unciliated.csv")
  unciliated_DE_iso     <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Unciliated.csv")
  ciliated_DE_iso       <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Ciliated.csv")
  secretory_DE_iso      <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Secretory.csv")
  pre_ciliated_DE_iso   <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Pre_Ciliated.csv")
  proliferative_DE_iso  <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Proliferative.csv")
  
  # Define volcano plot colours
  generate_keyvals <- function(df, lfc_col = "log2FoldChange", padj_col = "padj", 
                               lfc_thresh = 0.585, padj_thresh = 0.05,
                               col_up = "palegreen3", col_down = "#F8766D", col_ns = "#717171") {
    keyvals <- ifelse(df[[lfc_col]] < -lfc_thresh & df[[padj_col]] < padj_thresh, col_down,
                      ifelse(df[[lfc_col]] >  lfc_thresh & df[[padj_col]] < padj_thresh, col_up,
                             col_ns))
    keyvals[is.na(keyvals)] <- col_ns
    names(keyvals)[keyvals == col_up] <- "Up in Infertile"
    names(keyvals)[keyvals == col_down] <- "Down in Infertile"
    names(keyvals)[keyvals == col_ns] <- "Not Significant"
    return(keyvals)}
  
  keyvals_pu <- generate_keyvals(pre_unciliated_DE_iso)
  keyvals_u  <- generate_keyvals(unciliated_DE_iso)
  keyvals_c  <- generate_keyvals(ciliated_DE_iso)
  keyvals_s  <- generate_keyvals(secretory_DE_iso)
  keyvals_pc <- generate_keyvals(pre_ciliated_DE_iso)
  keyvals_p  <- generate_keyvals(proliferative_DE_iso)
  
  # Volcano plots per cell subtype
  pu_iso <- EnhancedVolcano(pre_unciliated_DE_iso, lab = pre_unciliated_DE_iso$transcript,
                            x = 'log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 0.585,
                            pointSize = 4, labSize = 4, axisLabSize = 14, 
                            title = "Pre-Unciliated DEIs (n = 15)", titleLabSize = 18,
                            subtitle = NULL,  colCustom = keyvals_pu,
                            legendPosition = 'none', caption = NULL,
                            drawConnectors = TRUE, arrowheads = FALSE,
                            max.overlaps = 5) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  u_iso <- EnhancedVolcano(unciliated_DE_iso, lab = unciliated_DE_iso$transcript,
                           x = 'log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 0.585,
                           pointSize = 4, labSize = 4, axisLabSize = 14,   
                           title = "Unciliated DEIs (n = 12)", titleLabSize = 18,
                           subtitle = NULL,  colCustom = keyvals_u,
                           legendPosition = 'none', caption = NULL,
                           drawConnectors = TRUE, arrowheads = FALSE,
                           max.overlaps = 5) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  c_iso <- EnhancedVolcano(ciliated_DE_iso, lab = ciliated_DE_iso$transcript,
                           x = 'log2FoldChange', y = 'padj',
                           pCutoff = 0.05, FCcutoff = 0.585,
                           pointSize = 4, labSize = 4, axisLabSize = 14,  
                           title = "Ciliated DEIs (n = 32)", titleLabSize = 18,
                           subtitle = NULL, colCustom = keyvals_c,
                           legendPosition = 'none', caption = NULL,
                           drawConnectors = TRUE, arrowheads = FALSE,
                           max.overlaps = 5) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  s_iso <- EnhancedVolcano(secretory_DE_iso, lab = secretory_DE_iso$transcript,
                           x = 'log2FoldChange', y = 'padj',
                           pCutoff = 0.05, FCcutoff = 0.585,
                           pointSize = 4, labSize = 4, axisLabSize = 14,  
                           title = "Secretory DEIs (n = 12)", titleLabSize = 18,
                           subtitle = NULL, colCustom = keyvals_s,
                           legendPosition = 'none', caption = NULL,
                           drawConnectors = TRUE, arrowheads = FALSE,
                           max.overlaps = 5) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  pc_iso <- EnhancedVolcano(pre_ciliated_DE_iso, lab = pre_ciliated_DE_iso$transcript,
                            x = 'log2FoldChange', y = 'padj',
                            pCutoff = 0.05, FCcutoff = 0.585,
                            pointSize = 4, labSize = 4, axisLabSize = 14, 
                            title = "Pre-Ciliated DEIs (n = 7)", titleLabSize = 18,
                            subtitle = NULL, colCustom = keyvals_pc,
                            legendPosition = 'none', caption = NULL,
                            drawConnectors = TRUE, arrowheads = FALSE,
                            max.overlaps = 5) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  p_iso <- EnhancedVolcano(proliferative_DE_iso, lab = proliferative_DE_iso$transcript,
                           x = 'log2FoldChange', y = 'padj',
                           pCutoff = 0.05, FCcutoff = 0.585,
                           pointSize = 4, labSize = 4, axisLabSize = 14, 
                           title = "Proliferative DEIs (n = 1)", titleLabSize = 18,
                           subtitle = NULL, colCustom = keyvals_p,
                           legendPosition = 'none', caption = NULL,
                           drawConnectors = TRUE, arrowheads = FALSE,
                           max.overlaps = 5) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  pu_iso + u_iso + c_iso + s_iso + pc_iso + p_iso


# B - DEG-DEI overlap venn diagrams
  # Function to extract gene symbol from transcript ID (everything after first hyphen)
  extract_gene_from_transcript <- function(transcript) {
    sub("^[^-]*-", "", transcript)}
  
  # Cell subtypes and nice names
  subtypes <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")
  display_names <- gsub("-", " ", subtypes)
  
  # File paths for DEG and DEI csvs
  deg_paths <- paste0("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_", gsub("-", "_", subtypes), ".csv")
  det_paths <- paste0("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_", gsub("-", "_", subtypes), ".csv")
  
  # Colors for venns: one for DEGs, one for DEIs
  venn_colors_DEGs <- c("#F8766D", "#ABA300", "#0CB702", "#00BFC4", "#849AFF", "#FF61CC")
  venn_colors_DEIs <- c("#FBBEB5","#E1DC85","#A8E7A3","#A1E6E8","#CBD2FF","#FFB3E9")
  
  # Lists to hold all genes and transcripts for overall venn
  all_deg_genes <- list()
  all_dei_transcripts <- list()
  all_dei_genes <- list()
  
  # Store venn grobs for layout
  venn_plots <- list()
  
  for (i in seq_along(subtypes)) {
    
  # Load DEG gene data
  deg_df <- read.csv(deg_paths[i])
  deg_genes <- unique(deg_df$gene)
    
  # Load DEI transcript data
  det_df <- read.csv(det_paths[i])
  # Extract gene from transcript ID
  det_df$gene <- extract_gene_from_transcript(det_df$transcript)
  
  # Filter significant DEIs if needed
  det_df_filtered <- det_df[det_df$padj < 0.05 & !is.na(det_df$padj), ]
  dei_transcripts <- unique(det_df_filtered$transcript)
  dei_genes <- det_df_filtered$gene
  
  # Calculate counts for venn
  num_deg <- length(deg_genes)
  num_dei <- length(dei_transcripts)
  overlap <- sum(dei_genes %in% deg_genes)
  
  # Save for overall venn
  all_deg_genes[[subtypes[i]]] <- deg_genes
  all_dei_transcripts[[subtypes[i]]] <- dei_transcripts
  all_dei_genes[[subtypes[i]]] <- dei_genes
  
  # Create Venn diagram grob
  venn_grob <- draw.pairwise.venn(
    area1 = num_deg,  area2 = num_dei,
    cross.area = overlap,
    category = c("DEGs", "DEIs"),
    fill = c(venn_colors_DEGs[i], venn_colors_DEIs[i]),
    alpha = 0.5,  cex = 1.8,
    cat.cex = 1.3, cat.pos = c(-20, 20), cat.dist = c(0.05, 0.05),
    fontfamily = "Arial", cat.fontfamily = "Arial",
    scaled = FALSE, margin = 0.1)
  
  # Combine Venn and label
  label_grob <- textGrob(display_names[i], y = unit(0.95, "npc"),
                         gp = gpar(fontsize = 14, fontface = "bold", fontfamily = "Arial"))
  
  venn_plots[[i]] <- grobTree(gList(venn_grob, label_grob))}
      grid.newpage()
  grid.arrange(grobs = venn_plots, ncol = 6,
               top = textGrob("", gp = gpar(fontsize = 18, fontface = "bold", fontfamily = "Arial")))
  
  

### ====================================================================================================================
### Supplementary Figure 5

# A - Bar plot of DTU genes and transcripts comparison
  # Read in the combined dataset from Excel
  combined_data <- read_excel("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/DTU_final.xlsx")  # Update path
  
  # Clean transcript IDs (remove version numbers from ENST/Bambu/etc.)
  combined_data$Transcript <- gsub("\\.\\d+$", "", combined_data$Transcript)
  
  # Rename columns for consistency
  combined_data <- combined_data %>%
    rename(cell_type     = `Cell Subtype`,
           transcript_id = Transcript,
           gene_name     = Gene,
           dataset       = Dataset)
  
  # Define the desired cell type order
  desired_order <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")
  combined_data$cell_type <- factor(combined_data$cell_type, levels = desired_order)
  
  # Gene and transcript count summary
  summary_df <- combined_data %>%
    group_by(cell_type, dataset) %>%
    summarise(gene_count = n_distinct(gene_name),
              transcript_count = n_distinct(transcript_id), .groups = "drop") %>%
    pivot_longer(cols = c(gene_count, transcript_count), names_to = "type", values_to = "count") %>%
    mutate(type = recode(type, gene_count = "Genes", transcript_count = "Transcripts"),
           dataset_type = paste(dataset, type, sep = "_"))
  
  summary_df$cell_type <- factor(summary_df$cell_type, levels = desired_order)
  
  # Custom fill colors
  custom_colors <- c("ISA_Genes"           = "#F8766D",
                     "ISA_Transcripts"     = "#ABA300",
                     "DTUrtle_Genes"       = "#0CB702",
                     "DTUrtle_Transcripts" = "#00BFC4",
                     "Isopod_Genes"        = "#849AFF",
                     "Isopod_Transcripts"  = "#FF61CC")
  
  ggplot(summary_df, aes(x = cell_type, y = count, fill = dataset_type)) +
    geom_bar(stat = "identity", width = 0.8, position = position_dodge(width = 0.8), color = "black") +
    geom_text(aes(label = count), position = position_dodge(width = 0.8),
              vjust = -0.5, size = 3) +
    scale_fill_manual(values = custom_colors) +
    labs(title = "DTU by Cell Subtype - Analysis Comparison", y = "Count", fill = "Dataset") +
    theme_minimal() +
    theme(plot.title = element_text(size = 14, face = "bold"),
          axis.text.x = element_text(size = 10, hjust = 0.5, face = "bold"),
          axis.title.x = element_text(size = 0),
          legend.position = "bottom")


# B - DTU upset plot
  strip_version <- function(id) sub("\\.\\d+$", "", id)
  
  # Load DTU results from three methods
  file_path <- "/data/gpfs/projects/punim1901/SC_paper/DTU_comparison_new.xlsx"
  
  # ISA
  ISA <- read_excel(file_path, sheet = "ISA") %>%
    select(cell_type, transcript_id, gene_name, isoform_q_value) %>%
    distinct() %>%
    rename(q_value = isoform_q_value) %>%       # standardize column name
    mutate(dataset = "ISA",
           transcript_id = strip_version(transcript_id),
           q_value = as.numeric(q_value)) %>%
    filter(!is.na(q_value) & q_value < 0.05)
  
  # DTUrtle
  DTUrtle <- read_excel(file_path, sheet = "DTUrtle") %>%
    select(cell_type, transcript_id, gene_name, iso_qvalue) %>%
    distinct() %>%
    rename(q_value = iso_qvalue) %>%           # standardize column name
    mutate(dataset = "DTUrtle",
           transcript_id = strip_version(transcript_id),
           q_value = as.numeric(q_value)) %>%
    filter(!is.na(q_value) & q_value < 0.05)
  
  # IsoPod
  isopod <- read_excel(file_path, sheet = "IsoPod") %>%
    select(cell_type, transcript_id, gene_name, isoform_q_value) %>%
    distinct() %>%
    rename(q_value = isoform_q_value) %>%      # standardize column name
    mutate(dataset = "IsoPod",
           transcript_id = strip_version(transcript_id),
           q_value = as.numeric(q_value)) %>%
    filter(!is.na(q_value) & q_value < 0.05)
  
  # Combine all DTUs
  dtu_combined <- bind_rows(ISA, DTUrtle, isopod)
  
  # Define method order and colors
  method_order <- c("ISA", "DTUrtle", "IsoPod")
  
  # Function to prepare upset list for a single cell type
  prepare_upset_list <- function(cell_type_name, data) {
    ct_data <- data %>%
      filter(cell_type == cell_type_name) %>%
      select(transcript_id, dataset) %>%
      distinct()
    
    # Add dummy transcripts for missing methods
    missing_methods <- setdiff(method_order, unique(ct_data$dataset))
    if(length(missing_methods) > 0) {
      ct_data <- bind_rows(
        ct_data,
        tibble(transcript_id = paste0("dummy_", seq_along(missing_methods)),
               dataset = missing_methods))}
    
    # Convert to list and reorder
    upset_list <- split(ct_data$transcript_id, ct_data$dataset)
    upset_list <- upset_list[method_order]
    
    return(upset_list)}
  
  # Pre-Unciliated
  upset_list <- prepare_upset_list("Pre-Unciliated", dtu_combined)
  upset(fromList(upset_list), nsets = length(upset_list),
        keep.order = TRUE, order.by = "freq",
        sets.bar.color = c("#FF61CC","#00BFC4","#ABA300"), main.bar.color = "#849AFF",
        mainbar.y.label = "DTU Isoform Overlap", sets.x.label = "Total DTUs per Method",
        text.scale = c(2, 1.5, 1.5, 1.5, 2, 2),
        point.size = 5, line.size = 2)
  
  # Unciliated
  upset_list <- prepare_upset_list("Unciliated", dtu_combined)
  upset(fromList(upset_list), nsets = length(upset_list),
        keep.order = TRUE, order.by = "freq",
        sets.bar.color = c("#FF61CC","#00BFC4","#ABA300"), main.bar.color = "#849AFF",
        mainbar.y.label = "DTU Isoform Overlap", sets.x.label = "Total DTUs per Method",
        text.scale = c(2, 1.5, 1.5, 1.5, 2, 2),
        point.size = 5, line.size = 2)
  
  # Ciliated
  upset_list <- prepare_upset_list("Ciliated", dtu_combined)
  upset(fromList(upset_list), nsets = length(upset_list),
        keep.order = TRUE, order.by = "freq",
        sets.bar.color = c("#FF61CC","#00BFC4","#ABA300"), main.bar.color = "#849AFF",
        mainbar.y.label = "DTU Isoform Overlap", sets.x.label = "Total DTUs per Method",
        text.scale = c(2, 1.5, 1.5, 1.5, 2, 2),
        point.size = 5, line.size = 2)
  
  # Secretory
  upset_list <- prepare_upset_list("Secretory", dtu_combined)
  upset(fromList(upset_list), nsets = length(upset_list),
        keep.order = TRUE, order.by = "freq",
        sets.bar.color = c("#FF61CC","#00BFC4","#ABA300"), main.bar.color = "#849AFF",
        mainbar.y.label = "DTU Isoform Overlap", sets.x.label = "Total DTUs per Method",
        text.scale = c(2, 1.5, 1.5, 1.5, 2, 2),
        point.size = 5, line.size = 2)
  
  # Pre-ciliated
  upset_list <- prepare_upset_list("Pre-Ciliated", dtu_combined)
  upset(fromList(upset_list), nsets = length(upset_list),
        keep.order = TRUE, order.by = "freq",
        sets.bar.color = c("#FF61CC","#00BFC4","#ABA300"), main.bar.color = "#849AFF",
        mainbar.y.label = "DTU Isoform Overlap", sets.x.label = "Total DTUs per Method",
        text.scale = c(2, 1.5, 1.5, 1.5, 2, 2),
        point.size = 5, line.size = 2)
  
  # Proliferative
  upset_list <- prepare_upset_list("Proliferative", dtu_combined)
  upset(fromList(upset_list), nsets = length(upset_list),
        keep.order = TRUE, order.by = "freq",
        sets.bar.color = c("#FF61CC","#00BFC4","#ABA300"), main.bar.color = "#849AFF",
        mainbar.y.label = "DTU Isoform Overlap", sets.x.label = "Total DTUs per Method",
        text.scale = c(2, 1.5, 1.5, 1.5, 2, 2),
        point.size = 5, line.size = 2)
  


###====================================================================================================================
### Supplementary Figure 6 - RBCK1
  
# A - RBCK1 isoform switch analyzer
  # Load cell subtype IsoformSwitchAnalyzeR rds
  secretory_DTU <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/IsoformSwitchAnalyzeR/SwitchListAnalyzed_Secretory.rds")

  # Define custom colors
  custom_colors <- c("Fertile" = "palegreen3", "Infertile" = "#F8766D")
  
  # Select the isoforms of interest (SECRETORY)
  iso_subset <- secretory_DTU$isoformFeatures[
    secretory_DTU$isoformFeatures$isoform_id %in%
      c("ENST00000356286.9", "ENST00000475269.5"),]
  
  # Create a new switchAnalyzeRlist with only those isoforms
  subset_switch <- secretory_DTU
  subset_switch$isoformFeatures <- iso_subset
  
  # Filter all other slots to match
  subset_switch$isoformSwitchAnalysis <- subset_switch$isoformSwitchAnalysis[
    subset_switch$isoformSwitchAnalysis$isoform_id %in% iso_subset$isoform_id, ]
  
  subset_switch$isoformRepExpression <- subset_switch$isoformRepExpression[
    subset_switch$isoformRepExpression$isoform_id %in% iso_subset$isoform_id, ]
  
  subset_switch$isoformCountMatrix <- subset_switch$isoformCountMatrix[
    rownames(subset_switch$isoformCountMatrix) %in% iso_subset$isoform_id, ]
  
  subset_switch$isoformRepCountMatrix <- subset_switch$isoformRepCountMatrix[
    rownames(subset_switch$isoformRepCountMatrix) %in% iso_subset$isoform_id, ]
  
  # Generate plots
  p_gene <- switchPlotGeneExp(subset_switch, gene = "RBCK1",
                              condition1 = "Fertile", condition2 = "Infertile",
                              addErrorbars = FALSE,
                              localTheme = theme_bw(base_size = 13)) + 
    scale_fill_manual(values = custom_colors)
  
  p_isoexp <- switchPlotIsoExp(subset_switch, gene = "RBCK1",
                               condition1 = "Fertile", condition2 = "Infertile",
                               addErrorbars = FALSE,
                               localTheme = theme_bw(base_size = 13)) + 
    scale_fill_manual(values = custom_colors)
  
  p_isousage <- switchPlotIsoUsage(subset_switch, gene = "RBCK1",
                                   condition1 = "Fertile", condition2 = "Infertile",
                                   addErrorbars = FALSE,
                                   localTheme = theme_bw(base_size = 13)) + 
    scale_fill_manual(values = custom_colors)
  
  # Rebuild gene expression plot manually
  df_gene <- p_gene$data
  p_gene_fixed <- ggplot(df_gene,
                         aes(x = Condition, y = gene_expression, fill = Condition)) +
    geom_bar(stat = "identity", position = "dodge") +
    scale_fill_manual(values = custom_colors) +
    theme_bw(base_size = 13) +
    theme(legend.position = "none",
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_blank(),
          plot.margin = margin(5, 30, 5, 5))
  
  plots_cleaned <- lapply(
    list(p_gene_fixed, p_isoexp, p_isousage),
    function(p) {
      p + theme(legend.position = "none",
                plot.title = element_blank(),
                axis.title.x = element_blank(),
                axis.title.y = element_blank(),
                plot.margin = margin(5, 30, 5, 5),
                axis.text.x = element_text(angle = 45, hjust = 1, size = 11))})
  
  wrap_plots(plots_cleaned, nrow = 1,
             widths = c(1.4, 1.5, 1.5)) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right")
  

# B - RBCK1 IsoVis
# C - RBCK1 AlphaFold


# D - RBCK1 ubiquitination GSEA
  # Load pathway collections
  msigdb_hallmark <- msigdbr(species = "Homo sapiens", category = "H")
  pathways_hallmark <- split(msigdb_hallmark$gene_symbol, msigdb_hallmark$gs_name)
  
  msigdb_go_bp <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP")
  pathways_go_bp <- split(msigdb_go_bp$gene_symbol, msigdb_go_bp$gs_name)
  
  all_pathways <- list(Hallmark = pathways_hallmark, GO_BP = pathways_go_bp)
  
  # Load "all_substrates" sheet
  substrate_file <- "/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/ubiquitination_assessment.xlsx"  # Change if needed
  df <- read_excel(substrate_file, sheet = "all_substrates")
  
  # Clean and prepare gene list
  df <- df %>%
    filter(!is.na(`Confidence Score`)) %>%
    rename(Gene = `Gene Symbol(Substrate)`) %>%
    mutate(Gene = toupper(Gene)) %>%
    distinct(Gene, .keep_all = TRUE)
  
  # Create named score vector
  ranks <- df$`Confidence Score`
  names(ranks) <- df$Gene
  ranks <- sort(ranks, decreasing = TRUE)
  
  # Run fgsea
  fgsea_combined_results <- list()
  
  for (category_name in names(all_pathways)) {
    pathways <- all_pathways[[category_name]]
    
    fgsea_res <- fgseaMultilevel(pathways = pathways, stats = ranks, minSize = 5, maxSize = 500)
    
    if (nrow(fgsea_res) > 0) {
      fgsea_res$Category <- category_name
      fgsea_combined_results[[category_name]] <- fgsea_res}}
  
  # Combine all
  fgsea_all <- bind_rows(fgsea_combined_results)
  
  if (nrow(fgsea_all) == 0) stop("No significant fgsea results.")
  
  #Clean and select top results
  fgsea_filtered <- fgsea_all %>%
    filter(pval < 0.05) %>%
    mutate(pathway = sub("^HALLMARK_|^GOBP_", "", pathway))
  
  top_fgsea <- fgsea_filtered %>%
    filter(NES > 0) %>%
    group_by(Category) %>%
    slice_min(order_by = pval, n = 15) %>%
    ungroup()
  
  ggplot(top_fgsea, aes(x = NES, y = fct_reorder(pathway, NES), color = pval, size = size)) +
    geom_point() +
    scale_color_gradient(low = "red", high = "blue", name = "P-Value") +
    scale_size_continuous(name = "Genes", labels = scales::number_format(accuracy = 1)) +
    scale_y_discrete(position = "right") +  # Move y-axis text to the right
    facet_grid(rows = vars(Category), scales = "free_y", space = "free", switch = "y") +
    labs(title = "Pathway Enrichment of RBCK1 Ubiquitination Targets",
         x = "Normalized Enrichment Score (NES)", y = "Pathway") +
    theme_bw(base_size = 12) +
    theme(legend.position = "left",
          legend.justification = "center",
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0),
          axis.text.y.right = element_text(size = 11),  # Add this line
          axis.title.y = element_blank(),
          plot.title = element_text(face = "bold"))
  

  
### ====================================================================================================================
### Supplementary Figure 7 - Cell chat (NOTCH signalling)
  # Load CellChat object of each dataset and merge them together
  cellchat.fer <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/cellchat/cellchat_fertile.rds")
  cellchat.inf <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/cellchat/cellchat_infertile.rds")
  object.list <- list(Fertile = cellchat.fer, Infertile = cellchat.inf)
  cellchat <- mergeCellChat(object.list, add.names = names(object.list))
  ptm = Sys.time()
  execution.time = Sys.time() - ptm
  
  # Define custom colours
  colours.celltype <- c("Pre-Unciliated" = "#F8766D", "Unciliated"    = "#ABA300", 
                        "Ciliated"       = "#0CB702", "Secretory"     = "#00BFC4", 
                        "Pre-Ciliated"   = "#849AFF", "Proliferative" = "#FF61CC")
  colours.fertility <- c("Fertile" = "palegreen3", "Infertile" = "#F8766D")
  
  par(mfrow = c(1,1), xpd=TRUE)
  
# A - Compare overall information flow of each signaling pathway or ligand-receptor pair
  gg1 <- rankNet(cellchat, mode = "comparison", measure = "weight", 
                 sources.use = NULL, targets.use = NULL, 
                 stacked = TRUE, do.stat = TRUE, color.use = colours.fertility) +
    theme(legend.position = "none",  # Remove legend from gg1
          axis.text.x = element_text(size = 9),
          axis.text.y = element_text(size = 9),
          axis.title.x = element_text(size = 11))
  gg2 <- rankNet(cellchat, mode = "comparison", measure = "weight", 
                 sources.use = NULL, targets.use = NULL, 
                 stacked = FALSE, do.stat = TRUE, color.use = colours.fertility) +
    theme(legend.text = element_text(size = 11),
          axis.text.x = element_text(size = 9),
          axis.text.y = element_text(size = 9),
          axis.title.x = element_text(size = 11),
          legend.position = "bottom")
  gg1 + gg2
  
  
# B - Identify the signaling changes of specific cell populations
  gg0 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Pre-Unciliated",
                                              color.use = c("black", "palegreen3","#F8766D"))
  gg1 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Unciliated",
                                              color.use = c("black", "palegreen3","#F8766D"))
  gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Ciliated",
                                              color.use = c("black", "palegreen3","#F8766D"))
  gg3 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Secretory",
                                              color.use = c("black", "palegreen3","#F8766D"))
  gg4 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Pre-Ciliated",
                                              color.use = c("black", "palegreen3","#F8766D"))
  gg5 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Proliferative",
                                              color.use = c("black", "palegreen3","#F8766D"))
  
  gg0 <- gg0 + theme(legend.position = "none",plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
                     axis.title = element_text(size = 11),
                     axis.text = element_text(size = 10)) + labs(title = "Signalling Changes in Pre-Unciliated")
  gg1 <- gg1 + theme(legend.position = "none",plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
                     axis.title = element_text(size = 11),
                     axis.text = element_text(size = 10)) + labs(title = "Signalling Changes in Unciliated")
  gg2 <- gg2 + theme(legend.position = "none",plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
                     axis.title = element_text(size = 11),
                     axis.text = element_text(size = 10)) + labs(title = "Signalling Changes in Ciliated")
  gg3 <- gg3 + theme(legend.position = "none",plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
                     axis.title = element_text(size = 11),
                     axis.text = element_text(size = 10)) + labs(title = "Signalling Changes in Secretory")
  gg4 <- gg4 + theme(legend.position = "none",plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
                     axis.title = element_text(size = 11),
                     axis.text = element_text(size = 10)) + labs(title = "Signalling Changes in Pre-Ciliated")
  gg5 <- gg5 + theme(legend.position = "none",plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
                     axis.title = element_text(size = 11),
                     axis.text = element_text(size = 10)) + labs(title = "Signalling Changes in Proliferative")
  
  # Visualizing differential outgoing and incoming signaling changes from fertile to infertile
  patchwork::wrap_plots(list(gg0, gg1, gg2, gg3, gg4, gg5), ncol = 2) +
    theme(legend.position = "none")
  
  
# C - NOTCH L-R CellChat
  # Load CellChat object of each dataset and merge them together
  cellchat.fer.short <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/cellchat_fertil_short.rds")
  cellchat.inf.short <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/cellchat_infertile_short.rds")
  object.list <- list(Fertile = cellchat.fer.short, Infertile = cellchat.inf.short)
  cellchat_short <- mergeCellChat(object.list, add.names = c("F", "I"))
  ptm = Sys.time()
  execution.time = Sys.time() - ptm
  
  # Define colours
  colours.fertility <- c("F" = "palegreen3", "I" = "#F8766D")
  
  netVisual_bubble(cellchat_short,
                   sources.use = c(1:6), targets.use = c(1:6),
                   signaling = c("NOTCH"), comparison = c(1, 2),
                   angle.x = 45, font.size = 8,
                   color.text = colours.fertility,
                   title.name = "NOTCH Signalling Pathways L-R Interactions between Cell Subtypes Divided by Fertility", 
                   font.size.title = 20) +
    theme(axis.text.x = element_text(size = 11.5),  # Increase x-axis text size
          axis.text.y = element_text(size = 12),
          legend.text = element_text(size = 12),  # Increase legend text size
          legend.title = element_text(size = 12, face = "bold"), # Increase legend title size
          legend.key.size = unit(1, "cm"),
          legend.position = "bottom",
          plot.title = element_text(margin = margin(b = 30), hjust = 0.5, face = "bold")) +
    guides(color = guide_colorbar(title = "Communication Prob", barwidth = 9, barheight = 0.7,
                                  title.vjust = 1.5),
           size = guide_legend(title = "P-value", 
                               override.aes = list(shape = 21, fill ="black", color ="black"),
                               label.position = "right", title.vjust = 1.5))
  


### ====================================================================================================================
### Supplementary Figure 8 - HLA-C at patient resolution
  # Set colours  
  cluster_colours <- c("#F8766D","#ABA300","#0CB702","#00BFC4","#849AFF","#FF61CC")  # Customize for cluster_names
  
# A - Check for patient bias - HLA-C isoform
  VlnPlot(all_samples_integrated, features = "ENST00000383329.7-HLA-C",
          split.by="cell_type", group.by="sample",
          cols=cluster_colours) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
    ggtitle("ENST00000383329.9-HLA-C Isoform Expression by Sample")

  
  
### ====================================================================================================================
### Supplementary Figure 9 - HLA-C Mapping
# A + B - Generated using IGV
  
  
  
### ====================================================================================================================
### Supplementary Figure 10 - HLA-C in vivo
# A - ENST00000383329 protein coding sequence
# B - HLA database probe search



### ====================================================================================================================
### Supplementary Figure 11
  
  # Define cell subtype order
  cell_order <- c("Pre-Unciliated", "Unciliated", "Ciliated",
                  "Secretory", "Pre-Ciliated", "Proliferative")
  
  # Define cell subtype colours
  cell_colors <- c(
    "Pre-Unciliated" = "#F8766D",
    "Unciliated" = "#ABA300",
    "Ciliated" = "#0CB702",
    "Secretory" = "#00BFC4",
    "Pre-Ciliated" = "#849AFF",
    "Proliferative" = "#FF61CC")
  
  # Prepare metadata
  meta <- as.data.frame(all_samples_integrated@meta.data) %>%
    mutate(sample = as.character(sample),
      cell_type = factor(
        as.character(cell_type),
        levels = cell_order))
  
  # Count cells and calculate percentages
  counts <- meta %>%
    group_by(sample, cell_type) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(sample) %>%
    mutate(percentage = n / sum(n)) %>%
    ungroup()
  
  # Generate horizontal stacked bar plot
  ggplot(counts,
    aes(x = sample, y = percentage, fill = cell_type)) +
    geom_col(position = position_stack(reverse = TRUE), width = 0.8) +
    geom_text(
      aes(label = paste0(round(percentage * 100, 1), "%")),
      position = position_stack(vjust = 0.5, reverse = TRUE),
      size = 3.5, color = "black") +
    scale_y_continuous(
      labels = percent_format(accuracy = 1),
      limits = c(0, 1)) +
    scale_fill_manual(values = cell_colors, breaks = cell_order) +
    scale_x_discrete(limits = rev) +
    coord_flip() +
    labs(title = "Cell Subtype Percentages by Sample",
         x = NULL, y = "Cell Percentage",
         fill = "Cell Subtypes") +
    theme_classic() +
    theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          legend.text = element_text(size = 10),
          legend.title = element_text(size = 10, face = "bold"))
  
  

# B - Cell subtype DEG volcano plots
  # Load in DE analysis
  pre_unciliated_DE <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEG_analysis_noBEC_Pre_Unciliated.csv")
  unciliated_DE     <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEG_analysis_noBEC_Unciliated.csv")
  ciliated_DE       <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEG_analysis_noBEC_Ciliated.csv")
  secretory_DE      <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEG_analysis_noBEC_Secretory.csv")
  pre_ciliated_DE   <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEG_analysis_noBEC_Pre_Ciliated.csv")
  proliferative_DE  <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEG_analysis_noBEC_Proliferative.csv")
  
  # Define volcano plot colours
  generate_keyvals <- function(df, lfc_col = "log2FoldChange", padj_col = "padj", 
                               lfc_thresh = 0.585, padj_thresh = 0.05,
                               col_up = "palegreen3", col_down = "#F8766D", col_ns = "#717171") {
    keyvals <- ifelse(df[[lfc_col]] < -lfc_thresh & df[[padj_col]] < padj_thresh, col_down,
                      ifelse(df[[lfc_col]] >  lfc_thresh & df[[padj_col]] < padj_thresh, col_up,
                             col_ns))
    keyvals[is.na(keyvals)] <- col_ns
    names(keyvals)[keyvals == col_up] <- "Up in Infertile"
    names(keyvals)[keyvals == col_down] <- "Down in Infertile"
    names(keyvals)[keyvals == col_ns] <- "Not Significant"
    return(keyvals)}
  
  keyvals_pu <- generate_keyvals(pre_unciliated_DE)
  keyvals_u  <- generate_keyvals(unciliated_DE)
  keyvals_c  <- generate_keyvals(ciliated_DE)
  keyvals_s  <- generate_keyvals(secretory_DE)
  keyvals_pc <- generate_keyvals(pre_ciliated_DE)
  keyvals_p  <- generate_keyvals(proliferative_DE)
  
  # Volcano plots per cell subtype
  pu <- EnhancedVolcano(pre_unciliated_DE, lab = pre_unciliated_DE$gene,
                        x = 'log2FoldChange', y = 'padj',
                        pCutoff = 0.05, FCcutoff = 0.585, pointSize = 4, labSize = 4, axisLabSize = 14,  
                        title = "Pre-Unciliated DEGs (n = 65)", titleLabSize = 18,
                        subtitle = NULL,  colCustom = keyvals_pu,
                        legendPosition = 'none', caption = NULL,
                        drawConnectors = TRUE, arrowheads = FALSE,
                        max.overlaps = 10) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())
  u <- EnhancedVolcano(unciliated_DE, lab = unciliated_DE$gene,
                       x = 'log2FoldChange', y = 'padj',
                       pCutoff = 0.05, FCcutoff = 0.585, pointSize = 4, labSize = 4, axisLabSize = 14,  
                       title = "Unciliated DEGs (n = 52)", titleLabSize = 18,
                       subtitle = NULL,  colCustom = keyvals_u,
                       legendPosition = 'none', caption = NULL,
                       drawConnectors = TRUE, arrowheads = FALSE,
                       max.overlaps = 15) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())
  c <- EnhancedVolcano(ciliated_DE, lab = ciliated_DE$gene,
                       x = 'log2FoldChange', y = 'padj', 
                       pCutoff = 0.05, FCcutoff = 0.585, pointSize = 4, labSize = 4, axisLabSize = 14,  
                       title = "Ciliated DEGs (n = 86)", titleLabSize = 18,
                       subtitle = NULL, colCustom = keyvals_c,
                       legendPosition = 'none', caption = NULL,
                       drawConnectors = TRUE, arrowheads = FALSE,
                       max.overlaps = 15) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())
  s <- EnhancedVolcano(secretory_DE, lab = secretory_DE$gene,
                       x = 'log2FoldChange', y = 'padj',
                       pCutoff = 0.05, FCcutoff = 0.585, pointSize = 4, labSize = 4, axisLabSize = 14,  
                       title = "Secretory DEGs (n = 45)", titleLabSize = 18,
                       subtitle = NULL, colCustom = keyvals_s,
                       legendPosition = 'none', caption = NULL,
                       drawConnectors = TRUE, arrowheads = FALSE,
                       max.overlaps = 15) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())
  pc <- EnhancedVolcano(pre_ciliated_DE, lab = pre_ciliated_DE$gene,
                        x = 'log2FoldChange', y = 'padj',
                        pCutoff = 0.05, FCcutoff = 0.585, pointSize = 4, labSize = 4, axisLabSize = 14, 
                        title = "Pre-Ciliated DEGs (n = 35)", titleLabSize = 18,
                        subtitle = NULL, colCustom = keyvals_pc,
                        legendPosition = 'none', caption = NULL,
                        drawConnectors = TRUE, arrowheads = FALSE,
                        max.overlaps = 15) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())
  p <- EnhancedVolcano(proliferative_DE, lab = proliferative_DE$gene,
                       x = 'log2FoldChange', y = 'padj',
                       pCutoff = 0.05, FCcutoff = 0.585, pointSize = 4, labSize = 4, axisLabSize = 14,  
                       title = "Proliferative DEGs (n = 14)", titleLabSize = 18,
                       subtitle = NULL, colCustom = keyvals_p,
                       legendPosition = 'none', caption = NULL,
                       drawConnectors = TRUE, arrowheads = FALSE,
                       max.overlaps = 15) +
    theme(plot.title = element_text(hjust = 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())
  pu + u + c + s + pc + p


  
### ====================================================================================================================
### Supplementary Figure 12
  
# A - ZNF880 ISA Plotting
  # Load cell subtype IsoformSwitchAnalyzeR rds
  ciliated_DTU <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/IsoformSwitchAnalyzeR/SwitchListAnalyzed_Ciliated.rds")
  
  # Custom colors for Fertile and Infertile
  custom_colors <- c("Fertile" = "palegreen3", "Infertile" = "#F8766D")
  
  # Generate isoform expression plot
  IE <- switchPlotIsoExp(ciliated_DTU, gene = "ZNF880",
                         condition1 = "Fertile", condition2 = "Infertile",
                         addErrorbars = FALSE, alphas = c(0.05, 0.05),
                         localTheme = theme_bw(base_size = 13)) +
    scale_fill_manual(values = custom_colors) +
    theme(plot.margin = margin(10, 10, 10, 10))
  
  # Generate isoform usage plot
  IU <- switchPlotIsoUsage(ciliated_DTU, gene = "ZNF880",
                           condition1 = "Fertile", condition2 = "Infertile",
                           localTheme = theme_bw(base_size = 13)) +
    scale_fill_manual(values = custom_colors) +
    theme(plot.margin = margin(10, 10, 10, 10))
  
  # Combine plots side by side with shared legend on the right
  (IE | IU) + plot_layout(guides = "collect") & theme(legend.position = "right")
  
  
# B - ZNF880 IsoVis
# C - ZNF880 AlphaFold
  
