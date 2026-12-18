### ====================================================================================================================   
# Endo Organoid Long-Read scRNA-seq Figures - GenBio (Updated 21Nov2026)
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
library(ggtext)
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
### Figure 1 - General SC Data

# A - Method Outline (Created in BioRender)


# B - Endo organoid UMAP
  DimPlot(all_samples_integrated, reduction = "umap", group.by = "cell_type") +
    ggtitle("Endometrial Epithelial Organoid UMAP\n (n = 8,077)") +
    theme(legend.text = element_text(size = 14),
          plot.title = element_text(size = 16, face = "bold", hjust = 0.5)) 
  

# C - UMAP split by fertility  
  fertile   <- subset(all_samples_integrated, subset = fertility == "Fertile")
  infertile <- subset(all_samples_integrated, subset = fertility == "Infertile")
  fer <- DimPlot(fertile, reduction = "umap", group.by = "fertility", cols = "palegreen3") +
    ggtitle("Fertile\n (n = 3,995)") +
    theme(legend.position = "none", 
          plot.title = element_text(size = 16, hjust = 0.5, face = "plain"),  
          axis.line = element_blank(),  
          axis.text = element_blank(), 
          axis.ticks = element_blank(),  
          axis.title = element_blank())  
  inf <- DimPlot(fertile, reduction = "umap", group.by = "fertility", cols = "#F8766D") +
    ggtitle("Infertile\n (n = 4,082)") +
    theme(legend.position = "none", 
          plot.title = element_text(size = 16, hjust = 0.5, face = "plain"),
          axis.line = element_blank(), 
          axis.text = element_blank(),  
          axis.ticks = element_blank(),  
          axis.title = element_blank())  
  fer + inf


# D - Combination dot plot of all marker genes
  DotPlot(all_samples_integrated, group.by = "cell_type",
          features = c("MKI67","PCNA","PCLAF",       # Proliferative
                       "PAEP","DPP4","GADD45A",      # Secretory
                       "FOXJ1","TPPP3","PIFO",       # Ciliated
                       "CCNO","CDC20B","MUC12",      # Pre-Ciliated
                       "CXCL2","TIMP2","SDC4",       # Unciliated
                       "ABCG1","PTGS1","SULT1E1")) + # Pre-Unciliated
    scale_y_discrete(limits = c("Pre-Unciliated","Unciliated","Pre-Ciliated","Ciliated","Secretory","Proliferative")) +
    coord_flip()


# E - Total number of genes and isoforms
  # Analyze isoforms by all samples
  # Aggregate the expression data by cell type 
  counts <- AggregateExpression(all_samples_integrated, 
                                assays = "iso", 
                                return.seurat = FALSE,
                                group.by="group")
  as.data.frame(counts) -> df
  row.names(df) -> df$gene
  
  # Split transcript ids into gene and transcript id
  pseudobulk_data <- df %>% separate(gene, into = c("transcript_id", "gene_id"), sep = "-",  extra = "merge") 
  
  # Use the pseudobulk_data counts calculated previously 
  # Select cell type columns and gather into long format
  long_data <- pseudobulk_data %>%
    pivot_longer(cols = starts_with("iso"),
                 names_to = "all_cells",
                 values_to = "expression")
  
  # Filter for non-zero expression to identify genes and isoforms expressed in each cell type
  filtered_data <- long_data %>%
    filter(expression > 0) %>%
    dplyr::select(all_cells, transcript_id, gene_id) %>%
    distinct()
  
  # Calculate unique gene and isoform counts for each cell type
  cell_type_summary <- filtered_data %>%
    group_by(all_cells) %>%
    summarise(num_genes = n_distinct(gene_id),
              num_isoforms = n_distinct(transcript_id)) %>%
    pivot_longer(cols = c(num_genes, num_isoforms), 
                 names_to = "Category", 
                 values_to = "Count")
  
  # Gene and isoform count plot
  ggplot(cell_type_summary, aes(x = Category, y = Count, fill = Category)) +
    geom_bar(stat = "identity", color = "black", width = 0.8) +
    geom_text(aes(label = comma(Count)),       
              vjust = -0.3, size = 5) +              
    theme_minimal() +
    labs(title = "Number of Genes and Isoforms", x = NULL, y = "Count") +
    scale_x_discrete(labels = c("num_genes" = "Total Gene\nCount", "num_isoforms" = "Total Isoform\nCount")) +
    scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.05))) + 
    scale_fill_manual(values = c("num_genes" = "#CBD2FF", "num_isoforms" = "#849AFF")) +
    theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = 14, face = "bold"),
          axis.text.x = element_text(size = 14, vjust = 1, hjust = 0.5, face = "bold"),
          axis.text.y = element_text(size = 12),
          legend.position = "none")


# F - Number of isoforms per gene
  # Aggregate isoform expression by cell_type and fertility
  counts <- AggregateExpression(all_samples_integrated, 
                                assays = "iso", return.seurat = FALSE,
                                group.by = "cell_type")
  
  as.data.frame(counts) -> df
  row.names(df) -> df$gene
  
  # Split transcript ids into gene and transcript id
  pseudobulk_data <- df %>% separate(gene, into = c("transcript_id", "gene_id"), sep = "-",  extra = "merge") 
  
  # Count the number of isoforms per gene
  isoform_count_per_gene <- pseudobulk_data %>%
    group_by(gene_id) %>%
    summarise(n_isoforms = n_distinct(transcript_id))
  
  # Count isforms per category 
  isoform_count_per_gene <- isoform_count_per_gene %>%
    mutate(isoform_category = case_when(
      n_isoforms == 1 ~ "1",
      n_isoforms >= 2 & n_isoforms <= 3 ~ "2-3",
      n_isoforms >= 4 & n_isoforms <= 5 ~ "4-5",
      n_isoforms >= 6 & n_isoforms <= 9 ~ "6-9",
      n_isoforms >= 10 ~ "10+")) %>%
    dplyr::ungroup() %>%
    as_tibble()
  
  # Calculate the percentage of genes in each bin
  isoform_count_summary <- isoform_count_per_gene %>%
    dplyr::count(isoform_category) %>%
    mutate(percent = (n / sum(n)) * 100)
  
  # Ensure consistent order for x-axis
  isoform_count_summary$isoform_category <- factor(
    isoform_count_summary$isoform_category,
    levels = c("1", "2-3", "4-5", "6-9", "10+"))
  
  ggplot(isoform_count_summary, aes(x = isoform_category, y = percent)) +
    geom_bar(stat = "identity", fill = "#00BFC4", color = "black") +
    geom_text(aes(label = paste0(round(percent, 1), "%")),
              vjust = -0.4, size = 4) +
    labs(title = "Number of Isoforms per Gene", 
         x = "Isoforms per Gene", y = "Gene Percentage") +
    theme_minimal() +
    theme(legend.position = "none", 
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.y = element_text(size = 11),
          axis.text.x = element_text(size = 11),
          axis.title.y = element_text(size = 12),
          axis.title.x = element_text(size = 12, face = "bold")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))



### ===================================================================================================================
### Figure 2 - Isoform classification, expression and usage

# A - Isoform classes (Created in BioRender)

  
# B - Isoform percentage by isoform classes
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
  
  # Calculate the total number of isoforms across all categories for each fertility level
  category_summary_percent <- category_summary %>%
    group_by(fertility, structural_category) %>%
    summarise(num_isoforms = sum(num_isoforms)) %>%
    ungroup() %>%
    group_by(fertility) %>%
    mutate(percentage = num_isoforms / sum(num_isoforms)) %>%
    ungroup()
  
  # Define the labeller function for fertility levels
  fertility_labeller <- c("iso.Fertile" = "Fertile", "iso.Infertile" = "Infertile")
  desired_order <- c("full-splice_match", "novel_in_catalog", "novel_not_in_catalog",
                     "antisense", "fusion", "genic", "genic_intron", "intergenic")
  category_summary_percent$structural_category <- factor(category_summary_percent$structural_category, 
                                                         levels = desired_order)
  levels(category_summary_percent$structural_category) <- c("FSM", "NIC", "NNC", "Antisense",
                                                            "Fusion","Genic", "Genic Intron", "Intergenic")
  
  ggplot(category_summary_percent, aes(x = fertility, y = percentage, fill = structural_category)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    theme_minimal() +
    scale_x_discrete(labels = c("iso.Fertile" = "Fertile", "iso.Infertile" = "Infertile")) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = "Isoform Structural Category", y = "Percentage of Isoforms", fill = "Structural Category") +
    theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
          axis.title.x = element_text(size = 0),
          axis.title.y = element_text(size = 16),
          axis.text.x = element_text(size = 14, angle = 0, hjust = 0.5, face = "bold"),
          axis.text.y = element_text(size = 14),
          legend.title = element_text(size = 14, face = "bold"),
          legend.text = element_text(size = 12))
  

# C - Up and downregulated TRANSCRIPTS of each cell subtype
  # Load DETs with full data (assuming 'gene' and 'log2FoldChange' columns exist)
  pre_unciliated_df <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Pre_Unciliated.csv")
  unciliated_df     <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Unciliated.csv")
  ciliated_df       <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Ciliated.csv")
  secretory_df      <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Secretory.csv")
  pre_ciliated_df   <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Pre_Ciliated.csv")
  proliferative_df  <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Proliferative.csv")
  
  # Count up- and downregulated genes
  count_regulation <- function(df) {
    up <- sum(df$log2FoldChange > 0, na.rm = TRUE)
    down <- sum(df$log2FoldChange < 0, na.rm = TRUE)
    return(data.frame(Direction = c("Upregulated", "Downregulated"), Count = c(up, down)))}
  
  # Combine all counts
  det_counts <- bind_rows(
    count_regulation(pre_unciliated_df) %>% mutate(CellSubtype = "Pre-Unciliated"),
    count_regulation(unciliated_df)     %>% mutate(CellSubtype = "Unciliated"),
    count_regulation(pre_ciliated_df)   %>% mutate(CellSubtype = "Pre-Ciliated"),
    count_regulation(ciliated_df)       %>% mutate(CellSubtype = "Ciliated"),
    count_regulation(secretory_df)      %>% mutate(CellSubtype = "Secretory"),
    count_regulation(proliferative_df)  %>% mutate(CellSubtype = "Proliferative"))
  
  # Set plotting order
  det_counts$CellSubtype <- factor(det_counts$CellSubtype, levels = c(
    "Pre-Unciliated", "Unciliated", "Pre-Ciliated", "Ciliated", "Secretory", "Proliferative"))
  
  # Ensure "Upregulated" comes first in bar grouping
  det_counts$Direction <- factor(det_counts$Direction, levels = c("Upregulated", "Downregulated"))
  
  # Define the custom color scheme for each combination of subtype and gene type
  fill_colors <- c("Pre-Unciliated.Upregulated"="#F8766D", "Pre-Unciliated.Downregulated"="#FBBEB5",
                   "Unciliated.Upregulated"    ="#ABA300", "Unciliated.Downregulated"    ="#E1DC85",
                   "Pre-Ciliated.Upregulated"  ="#849AFF", "Pre-Ciliated.Downregulated"  ="#CBD2FF",
                   "Ciliated.Upregulated"      ="#0CB702", "Ciliated.Downregulated"      ="#A8E7A3",
                   "Secretory.Upregulated"     ="#00BFC4", "Secretory.Downregulated"     ="#A1E6E8",
                   "Proliferative.Upregulated" ="#FF61CC", "Proliferative.Downregulated" ="#FFB3E9")
  
  # Add a combined key for color mapping
  det_counts$fill_key <- interaction(det_counts$CellSubtype, det_counts$Direction)
  
  ggplot(det_counts, aes(x = CellSubtype, y = Count, fill = fill_key, pattern = Direction)) +
    geom_bar_pattern(stat = "identity", 
                     position = position_dodge(width = 0.7), width = 0.6, color = "grey",  # bar outline
                     pattern_angle = 45, pattern_density = 0.1, pattern_spacing = 0.03,
                     pattern_colour = "grey", pattern_fill = "grey") +
    geom_text(aes(label = Count), 
              position = position_dodge(width = 0.7), vjust = -0.3, size = 4) +
    scale_fill_manual(values = fill_colors) +
    scale_pattern_manual(values = c("Upregulated" = "none", "Downregulated" = "stripe")) +
    theme_minimal(base_size = 14) +
    labs(title = "DEIs per Cell Subtype", y = "Number of DEIs", fill = NULL) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold"),
          axis.title.x = element_text(size = 0),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none",
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank())


#  - Upset plot of overlapping DETs
  grid.newpage()
  # Load DETs as character vectors
  pre_unciliated_DETs <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Pre_Unciliated.csv")$transcript)
  unciliated_DETs     <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Unciliated.csv")$transcript)
  ciliated_DETs       <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Ciliated.csv")$transcript)
  secretory_DETs      <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Secretory.csv")$transcript)
  pre_ciliated_DETs   <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Pre_Ciliated.csv")$transcript)
  proliferative_DETs  <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_Proliferative.csv")$transcript)
  
  # Clean list with valid names (no hyphens)
  subtype_lists <- list(Pre_Unciliated = pre_unciliated_DETs,
                        Unciliated     = unciliated_DETs,
                        Ciliated       = ciliated_DETs,
                        Secretory      = secretory_DETs,
                        Pre_Ciliated   = pre_ciliated_DETs,
                        Proliferative  = proliferative_DETs)
  
  # Create full gene list (no bulk)
  all_transcripts <- unique(unlist(subtype_lists))
  
  # Create presence matrix
  presence_matrix <- data.frame(Transcript = all_transcripts,
                                Pre_Unciliated = all_transcripts %in% subtype_lists$Pre_Unciliated,
                                Unciliated     = all_transcripts %in% subtype_lists$Unciliated,
                                Ciliated       = all_transcripts %in% subtype_lists$Ciliated,
                                Secretory      = all_transcripts %in% subtype_lists$Secretory,
                                Pre_Ciliated   = all_transcripts %in% subtype_lists$Pre_Ciliated,
                                Proliferative  = all_transcripts %in% subtype_lists$Proliferative)
  
  # Prepare matrix for UpSetR
  rownames(presence_matrix) <- presence_matrix$Transcript
  presence_matrix <- presence_matrix[, -1]
  numeric_df <- as.data.frame(lapply(presence_matrix, as.integer))
  rownames(numeric_df) <- rownames(presence_matrix)
  original_names <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")
  colnames(numeric_df) <- original_names
  
  # Upset Plot
  upset(numeric_df, sets = original_names, nsets = length(original_names),
        nintersects = NA, order.by = "freq",
        mainbar.y.label = "DEI Cross-section", sets.x.label = "Total DEIs in Each Cell Subtype", 
        sets.bar.color = "#849AFF", main.bar.color = "#FF61CC", matrix.color = "#00BFC4",
        text.scale = c(2.5, 2.5, 1.5, 2, 2, 2), point.size = 4, line.size = 1)


# E - DEI unique vs DEG overlap
  # Function to extract gene symbol from transcript ID
  extract_gene_from_transcript <- function(transcript) {
    sub("^[^-]*-", "", transcript)}
  
  # Cell subtypes
  subtypes <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")
  
  # File paths for DEG and DEI CSVs
  deg_paths <- paste0("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_", gsub("-", "_", subtypes), ".csv")
  det_paths <- paste0("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEIs_noBEC_", gsub("-", "_", subtypes), ".csv")
  
  # Initialize counters
  total_dei <- 0
  total_overlap <- 0
  
  # Loop through each subtype and count DEIs / overlaps (count repeated isoforms)
  for (i in seq_along(subtypes)) {
    
    deg_df <- read.csv(deg_paths[i])
    deg_genes <- unique(deg_df$gene)
    
    det_df <- read.csv(det_paths[i])
    det_df <- det_df %>% filter(!is.na(padj) & padj < 0.05)
    det_df$gene <- extract_gene_from_transcript(det_df$transcript)
    
    dei_count <- nrow(det_df)
    overlap_count <- sum(det_df$gene %in% deg_genes)
    
    total_dei <- total_dei + dei_count
    total_overlap <- total_overlap + overlap_count}
  
  # Counts and percentages
  count_overlap <- total_overlap
  count_unique <- total_dei - total_overlap
  percent_overlap <- (count_overlap / total_dei) * 100
  percent_unique <- 100 - percent_overlap
  
  # Prepare data frame for plotting
  summary_df <- data.frame(Category = c("Unique DEIs", "DEIs overlapping DEGs"),
                           Count = c(count_unique, count_overlap),
                           Percent = c(percent_unique, percent_overlap))
  
  # Labels for counts + percentages
  summary_df$Label <- paste0(summary_df$Count, " (", round(summary_df$Percent, 1), "%)")
  
  # Plot horizontal stacked bar
  ggplot(summary_df, aes(x = 1, y = Percent, fill = Category)) +
    geom_bar(stat = "identity", width = 0.5) +
    geom_text(aes(label = Label), position = position_stack(vjust = 0.5), size = 5, color = "black") +
    scale_fill_manual(values = c("Unique DEIs" = "#849AFF", "DEIs overlapping DEGs" = "#CBD2FF")) +
    coord_flip() +
    theme_minimal(base_size = 14) +
    labs(title = "Percentage of DEIs Unique vs Overlapping with DEGs",
         x = "", y = "Percent of DEIs",
         fill = "DEI Category") +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          legend.title = element_text(size = 12, face = "bold"),
          legend.position = "bottom")


# F - Bar plot of DTU overlap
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
  
  # Count methods per (cell type × isoform)
  dtu_freq <- dtu_combined %>%
    distinct(cell_type, transcript_id, dataset) %>%
    group_by(cell_type, transcript_id) %>%
    summarise(n_methods = n_distinct(dataset), .groups = "drop") %>%
    mutate(n_methods = as.integer(n_methods))
  
  method_counts_all <- dtu_freq %>%
    dplyr::count(n_methods) %>%
    mutate(method_category = factor(n_methods,
                                    levels = c(1, 2, 3),
                                    labels = c("1 Method", "2 Methods", "3 Methods")))
  
  ggplot(method_counts_all, aes(x = method_category, y = n)) +
    geom_bar(stat = "identity", fill = "#849AFF", color = "black") +
    geom_text(aes(label = n), vjust = -0.5, size = 5) +
    labs(title = "DTU Support Across\nThree Methods",
         x = "Number of Supporting Methods", y = "DTU Count (Cell type × Isoform)") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 12),
          axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 10)),
          axis.title.y = element_text(size = 14),
          plot.title = element_text(size = 15, face = "bold", hjust = 0.5, margin = margin(b = 12)))


# G - Heatmap of DTUs found in ≥2 methods
  DTU_DET <- dtu_freq %>% filter(n_methods >= 2)
  
  # Load DE results for all cell types
  DE_results <- bind_rows(
    read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Pre_Unciliated.csv") %>% mutate(source = "Pre-Unciliated"),
    read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Unciliated.csv") %>% mutate(source = "Unciliated"),
    read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Ciliated.csv") %>% mutate(source = "Ciliated"),
    read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Secretory.csv") %>% mutate(source = "Secretory"),
    read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Pre_Ciliated.csv") %>% mutate(source = "Pre-Ciliated"),
    read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/DEI_analysis_noBEC_Proliferative.csv") %>% mutate(source = "Proliferative"))
  
  # Split transcript_id and gene_id, keep full transcript name
  DE_results_iso <- DE_results %>%
    mutate(full_transcript = transcript) %>%
    separate(transcript, into = c("transcript_id", "gene_id"), sep = "-", extra = "merge") %>%
    mutate(transcript_id = strip_version(transcript_id))
  
  # Keep only DTUs supported by ≥2 methods
  filtered_DE <- DE_results_iso %>%
    inner_join(DTU_DET, by = c("transcript_id", "source" = "cell_type"))
  
  # Prepare heatmap matrix
  logFC_mat_df <- filtered_DE %>%
    group_by(full_transcript, source) %>%
    summarise(log2FoldChange = mean(log2FoldChange, na.rm = TRUE), .groups = "drop") %>%
    ungroup()
  
  logFC_wide <- logFC_mat_df %>%
    pivot_wider(names_from = source, values_from = log2FoldChange, values_fill = 0) %>%
    column_to_rownames(var = "full_transcript")
  
  # Reorder columns
  desired_order <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")
  logFC_wide <- logFC_wide[, intersect(desired_order, colnames(logFC_wide))]
  
  # Custom transcript ordering
  custom_order <- c("ENST00000383329.7-HLA-C", "ENST00000376228.9-HLA-C",
                    "BambuTx1337-PSORS1C3", "BambuTx1338-PSORS1C3",
                    "ENST00000356286.9-RBCK1", "ENST00000475269.5-RBCK1",
                    "ENST00000422689.3-ZNF880")
  
  avg_log2FC <- rowMeans(logFC_wide, na.rm = TRUE)
  gene_names <- str_extract(rownames(logFC_wide), "(?<=-).+$")
  
  ordering_df <- data.frame(
    transcript = rownames(logFC_wide),
    gene = gene_names,
    avg_log2FC = avg_log2FC)
  
  custom_df <- ordering_df %>% filter(transcript %in% custom_order) %>%
    mutate(order = match(transcript, custom_order)) %>%
    arrange(order)
  
  remaining_df <- ordering_df %>% filter(!transcript %in% custom_order) %>%
    arrange(gene, avg_log2FC)
  
  final_order <- c(custom_df$transcript, remaining_df$transcript)
  logFC_wide <- logFC_wide[final_order, ]
  
  # Plot heatmap
  my_breaks <- seq(-8, 8, length.out = 100)
  legend_ticks <- seq(-8, 8, by = 2)
  
  pheatmap::pheatmap(logFC_wide, show_rownames = TRUE,
                     cluster_rows = FALSE, cluster_cols = FALSE,
                     treeheight_col = 0, treeheight_row = 0, angle_col = 0,
                     breaks = my_breaks, legend_breaks = legend_ticks,
                     main = "Isoform Expression of DTUs Found in ≥2 Methods")


# H - DTU-DEG overlap bar plot
  # Helper function
  strip_version <- function(id) sub("\\.\\d+$", "", id)
  
  # Load DEGs per cell subtype
  load_DEGs <- function(path) {
    read.csv(path) %>% 
      mutate(gene = strip_version(gene))}
  
  deg_list <- list(
    "Pre-Unciliated" = load_DEGs("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Pre_Unciliated.csv"),
    "Unciliated"     = load_DEGs("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Unciliated.csv"),
    "Ciliated"       = load_DEGs("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Ciliated.csv"),
    "Secretory"      = load_DEGs("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Secretory.csv"),
    "Pre-Ciliated"   = load_DEGs("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Pre_Ciliated.csv"),
    "Proliferative"  = load_DEGs("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Proliferative.csv"))
  
  # Load DTUs (≥2 methods)
  file_path <- "/data/gpfs/projects/punim1901/SC_paper/DTU_comparison_new.xlsx"
  
  read_DTU <- function(sheet){
    readxl::read_excel(file_path, sheet = sheet) %>%
      select(cell_type, transcript_id, gene_name) %>%
      distinct() %>%
      mutate(dataset = sheet,
             transcript_id = strip_version(transcript_id),
             gene_id = strip_version(gene_name))}
  
  ISA <- read_DTU("ISA")
  DTUrtle <- read_DTU("DTUrtle")
  isopod <- read_DTU("IsoPod")
  
  dtu_combined <- bind_rows(ISA, DTUrtle, isopod)
  
  # Count methods per transcript, keep ≥2
  dtu_freq <- dtu_combined %>%
    group_by(cell_type, transcript_id, gene_id) %>%
    summarise(n_methods = n_distinct(dataset), .groups = "drop") %>%
    filter(n_methods >= 2)
  
  # DE status per cell type
  dtu_freq <- dtu_freq %>%
    rowwise() %>%
    mutate(DE_status = ifelse(gene_id %in% deg_list[[cell_type]]$gene, "DE_gene", "Unique_DTUs")) %>%
    ungroup()
  
  # Summarize counts and calculate percentages
  summary_df <- dtu_freq %>%
    group_by(DE_status) %>%
    summarise(Count = n(), .groups = "drop") %>%
    mutate(Percent = Count / sum(Count) * 100,
           Label = paste0(Count, " (", round(Percent, 1), "%)"))
  
  # Plot horizontal stacked bar with percentages
  ggplot(summary_df, aes(x = 1, y = Percent, fill = DE_status)) +
    geom_bar(stat = "identity", width = 0.5) +
    geom_text(aes(label = Label),
              position = position_stack(vjust = 0.5),
              size = 5, color = "black") +
    scale_fill_manual(
      values = c("Unique_DTUs" = "#00BFC4", "DE_gene" = "#A1E6E8"),
      labels = c("Unique_DTUs" = "Unique DTUs", "DE_gene" = "DTUs overlapping DEGs")) +
    coord_flip() +
    theme_minimal(base_size = 14) +
    labs(title = "Percentage of DTUs Unique vs Overlapping with DEGs",
         x = "", y = "Percent of DTUs", fill = "DTU Category") +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          legend.title = element_text(size = 12, face = "bold"),
          legend.position = "bottom")



### ====================================================================================================================
### Figure 3 - HLA-C
  # Set colours  
  cluster_colours <- c("#F8766D","#ABA300","#0CB702","#00BFC4","#849AFF","#FF61CC")  # Customize for cluster_names

  
# A - Isoform expression split by fertility
  # Expression of a specific isoform split by fertility
  split_plot <- FeaturePlot(all_samples_integrated, reduction = "umap",
                            features = "ENST00000383329.7-HLA-C", split.by = "fertility") &
    theme(plot.title = element_text(hjust = 0.4, face = "bold", size = 16))
  
  # Create a dummy plot to extract legend
  legend_plot <- FeaturePlot(all_samples_integrated, reduction = "umap", features = "ENST00000383329.7-HLA-C") +
    labs(color = "Log-normalized\nisoform expression")
  legend_only <- get_legend(legend_plot)
  
  # Combine
  wrap_plots(split_plot, wrap_elements(legend_only), ncol = 2, widths = c(3, 0.6)) +
    plot_annotation(title = "ENST00000383329.7-HLA-C") &
    theme(plot.title = element_text(hjust = 0.4, face = "bold", size = 16))
  
  # Vln plot of isoform split by fertility
  VlnPlot(all_samples_integrated, features = "ENST00000383329.7-HLA-C",
          split.by = "cell_type", group.by = "fertility", split.plot = TRUE,
          cols = cluster_colours, assay = "iso") +
    ggtitle("ENST00000383329.7-HLA-C") +
    xlab(NULL) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold"))


# B - Gene expression split by fertility
  # Switch back to gene-level assay
  DefaultAssay(all_samples_integrated) <- "RNA"
  # Expression of a gene split by fertility
  split_plot <- FeaturePlot(all_samples_integrated, reduction = "umap",
                            features = "HLA-C", split.by = "fertility") &
    theme(plot.title = element_text(hjust = 0.45, face = "bold", size = 16))
  
  # Create a dummy plot to extract legend
  legend_plot <- FeaturePlot(all_samples_integrated, reduction = "umap", features = "HLA-C") +
    labs(color = "Log-normalized\ngene expression")
  legend_only <- get_legend(legend_plot)
  
  # Combine
  wrap_plots(split_plot, wrap_elements(legend_only), ncol = 2, widths = c(3, 0.6)) +
    plot_annotation(title = "HLA-C") &
    theme(plot.title = element_text(hjust = 0.45, face = "bold", size = 16))
  
  # VlnPlot of gene split by fertility
  VlnPlot(all_samples_integrated, features = "HLA-C",
          split.by = "cell_type", group.by = "fertility", split.plot = TRUE,
          cols = cluster_colours) +
    ggtitle("HLA-C") +
    xlab(NULL) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold"))


# C - Isoform expression percentages
  # HLA-C isoforms
  gene_isoforms <- c("iso_ENST00000376228.9-HLA-C", "iso_ENST00000383329.7-HLA-C", 
                     "iso_ENST00000487245.5-HLA-C", "iso_ENST00000376237.8-HLA-C", 
                     "iso_ENST00000470363.5-HLA-C", "iso_ENST00000466892.5-HLA-C", 
                     "iso_ENST00000484378.1-HLA-C", "iso_ENST00000495835.1-HLA-C", 
                     "iso_ENST00000640219.1-HLA-C")
  
  # Extract expression levels of each isoform along with fertility metadata
  isoform_counts <- FetchData(all_samples_integrated, vars = c(gene_isoforms, "fertility"))
  
  # Sum across cells separately for Fertile and Infertile samples
  isoform_sums <- isoform_counts %>%
    group_by(fertility) %>%
    summarise(across(all_of(gene_isoforms), sum, na.rm = TRUE))
  
  # Compute isoform percentages separately for each fertility group
  isoform_percentages <- isoform_sums %>%
    pivot_longer(cols = -fertility, names_to = "isoform", values_to = "count") %>%
    group_by(fertility) %>%
    mutate(percentage = count / sum(count) * 100) %>%
    ungroup()
  
  # Remove "iso_" prefix from isoform names in both the data and the levels list
  isoform_percentages$isoform <- gsub("^iso_", "", isoform_percentages$isoform)
  gene_isoforms_clean <- gsub("^iso_", "", gene_isoforms)
  
  # Make sure isoform is a factor with correct levels
  isoform_percentages$isoform <- factor(isoform_percentages$isoform, levels = gene_isoforms_clean)
  
  # Recalculate average isoform percentages across both fertility groups
  isoform_means <- isoform_percentages %>%
    group_by(isoform) %>%
    summarise(mean_pct = mean(percentage), .groups = "drop")
  
  # Define which isoforms to group as "Other"
  low_abundance_isoforms <- isoform_means %>%
    filter(mean_pct < 0.5) %>%
    pull(isoform)
  
  # Replace those isoforms with "Other" and re-aggregate
  isoform_percentages_grouped <- isoform_percentages %>%
    mutate(isoform = ifelse(isoform %in% low_abundance_isoforms, "Other Isoforms", as.character(isoform))) %>%
    group_by(fertility, isoform) %>%
    summarise(percentage = sum(percentage), .groups = "drop")
  
  # Ensure factor levels reflect only what's in the final dataset (important for fill color mapping)
  isoform_percentages_grouped$isoform <- factor(isoform_percentages_grouped$isoform,
                                                levels = unique(c(
                                                  setdiff(gene_isoforms_clean, low_abundance_isoforms),
                                                  "Other Isoforms")))
  
  ggplot(isoform_percentages_grouped, aes(x = "", y = percentage, fill = isoform)) +
    geom_bar(stat = "identity", width = 1, colour = "black", size = 0.1) +
    coord_polar(theta = "y", start = pi / 6) +
    facet_wrap(~fertility) +
    theme_void() +
    labs(title = "HLA-C Isoform Expression", fill = "HLA-C Isoforms") +
    theme(plot.title = element_text(hjust = 0.5, size = 20, face = "bold", margin = margin(b = 2)),
          strip.text = element_text(size = 15, margin = margin(b = 0, t = 10)),  #Reduce vertical space in facet strip
          strip.placement = "outside",
          strip.background = element_blank(),  # Removes grey background padding
          plot.margin = margin(t = 5, r = 10, b = 10, l = 10),
          legend.title = element_text(size = 12, face = "bold"),
          legend.text = element_text(size = 11))
  

# D - Isoform switch analysis
  # Load cell subtype IsoformSwitchAnalyzeR rds
  unciliated_DTU <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/IsoformSwitchAnalyzeR/SwitchListAnalyzed_Unciliated.rds")
  ciliated_DTU <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/IsoformSwitchAnalyzeR/SwitchListAnalyzed_Ciliated.rds")
  pre_ciliated_DTU <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/IsoformSwitchAnalyzeR/SwitchListAnalyzed_Pre-Ciliated.rds")
  secretory_DTU <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/IsoformSwitchAnalyzeR/SwitchListAnalyzed_Secretory.rds")
  proliferative_DTU <- readRDS("/data/gpfs/projects/punim1901/flames_v2/seurat_workspace/IsoformSwitchAnalyzeR/SwitchListAnalyzed_Proliferative.rds")
  
  # Custom bar colors
  custom_colors <- c("Fertile" = "palegreen3", "Infertile" = "#F8766D")
  
  # Generate isoform usage plots
  p6 <- switchPlotIsoUsage(unciliated_DTU, gene = "HLA-C",
                           condition1 = "Fertile", condition2 = "Infertile",
                           localTheme = theme_bw(base_size = 13))
  p7 <- switchPlotIsoUsage(ciliated_DTU, gene = "HLA-C",
                           condition1 = "Fertile", condition2 = "Infertile",
                           localTheme = theme_bw(base_size = 13))
  p8 <- switchPlotIsoUsage(pre_ciliated_DTU, gene = "HLA-C",
                           condition1 = "Fertile", condition2 = "Infertile",
                           localTheme = theme_bw(base_size = 13))
  p9 <- switchPlotIsoUsage(secretory_DTU, gene = "HLA-C",
                           condition1 = "Fertile", condition2 = "Infertile",
                           localTheme = theme_bw(base_size = 13))
  p10 <- switchPlotIsoUsage(proliferative_DTU, gene = "HLA-C",
                            condition1 = "Fertile", condition2 = "Infertile",
                            localTheme = theme_bw(base_size = 13))
  
  # Combine plots into a list for cleaning
  plot_list <- list(p6, p7, p8, p9, p10)
  
  # Apply styling and custom colors
  plots_cleaned <- lapply(plot_list, function(p) {
    p + scale_fill_manual(values = custom_colors) +
      theme(legend.position = "none",
            plot.title = element_blank(),
            axis.title.y = element_blank(),
            axis.title.x = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1),
            plot.margin = margin(t = 5, r = 5, b = 25, l = 5))})
  
  # Reassign cleaned plots
  p6 <- plots_cleaned[[1]]; p7 <- plots_cleaned[[2]]; p8 <- plots_cleaned[[3]]
  p9 <- plots_cleaned[[4]]; p10 <- plots_cleaned[[5]]
  
  # Combine into a single row
  p6 | p7 | p8 | p9 | p10 + 
    plot_layout(guides = "collect") & theme(legend.position = "right")

# E - HLA-C IsoVis
# F - HLA-C AlphaFold
# G - Endometrial organoid qPCR (PRISM)
# H - Endometrial tissue qPCR (PRISM)

  

### ====================================================================================================================
### Figure 4 - HLA-C confirmation studies
  
# A/B - Cell culture schematic (created in BioRender)
# C - ASO KD qPCR - HLA-C (PRISM)
# D - Spheroid adhesion assay (PRISM)
# E - ASO KD qPCR - LIF (PRISM)
# F - Representative images of HLA-C IHC
# G - HLA-C staining intensity (PRISM)
# H - HLA-C staining percentage (PRISM)
  
  
  
### ====================================================================================================================
### Figure 5 - Cell subtype and DEG analysis

# A - Barplot of cell subtype percentages by fertility
  # Desired cell type order
  cell_order <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")
  
  # Prepare metadata
  meta <- as.data.frame(all_samples_integrated@meta.data) %>%
    mutate(fertility = as.character(fertility),
           cell_type = factor(as.character(cell_type), levels = cell_order))
  
  # Count cells and calculate percentages
  counts <- meta %>%
    group_by(fertility, cell_type) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(fertility) %>%
    mutate(percentage = n / sum(n)) %>%
    ungroup()
  
  ggplot(counts, aes(x = fertility, y = percentage, fill = cell_type)) +
    geom_bar(stat = "identity", position = "stack", width = 0.8) +
    geom_text(aes(label = paste0(round(percentage * 100, 1), "%")),
              position = position_stack(vjust = 0.5),
              size = 5, color = "black") +
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
    scale_fill_manual(values = c("#F8766D", "#ABA300", "#0CB702", "#00BFC4", "#849AFF", "#FF61CC"),
                      breaks = cell_order) +
    labs(title = "Cell Subtype Percentages\nby Fertility", x = NULL, y = "Cell Percentage", fill = "Cell Subtypes") +
    theme_classic() +
    theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
          axis.text = element_text(size = 14),
          axis.title = element_text(size = 16),
          axis.text.x = element_text(face = "bold"),
          legend.text = element_text(size = 14),
          legend.title = element_text(size = 14, face = "bold"))
  

# B - Up and downregulated genes of each cell subtype
  # Load DEGs
  pre_unciliated_df <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Pre_Unciliated.csv")
  unciliated_df     <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Unciliated.csv")
  ciliated_df       <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Ciliated.csv")
  secretory_df      <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Secretory.csv")
  pre_ciliated_df   <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Pre_Ciliated.csv")
  proliferative_df  <- read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Proliferative.csv")
  
  # Count up- and downregulated genes
  count_regulation <- function(df) {
    up <- sum(df$log2FoldChange > 0, na.rm = TRUE)
    down <- sum(df$log2FoldChange < 0, na.rm = TRUE)
    return(data.frame(Direction = c("Upregulated", "Downregulated"), Count = c(up, down)))}
  
  # Combine all counts
  deg_counts <- bind_rows(
    count_regulation(pre_unciliated_df) %>% mutate(CellSubtype = "Pre-Unciliated"),
    count_regulation(unciliated_df)     %>% mutate(CellSubtype = "Unciliated"),
    count_regulation(pre_ciliated_df)   %>% mutate(CellSubtype = "Pre-Ciliated"),
    count_regulation(ciliated_df)       %>% mutate(CellSubtype = "Ciliated"),
    count_regulation(secretory_df)      %>% mutate(CellSubtype = "Secretory"),
    count_regulation(proliferative_df)  %>% mutate(CellSubtype = "Proliferative"))
  
  # Set plotting order
  deg_counts$CellSubtype <- factor(deg_counts$CellSubtype, levels = c(
    "Pre-Unciliated", "Unciliated", "Pre-Ciliated", "Ciliated", "Secretory", "Proliferative"))
  
  # Ensure "Upregulated" comes first in bar grouping
  deg_counts$Direction <- factor(deg_counts$Direction, levels = c("Upregulated", "Downregulated"))
  
  # Define the custom color scheme for each combination of subtype and gene type
  fill_colors <- c("Pre-Unciliated.Upregulated"="#F8766D", "Pre-Unciliated.Downregulated"="#FBBEB5",
                   "Unciliated.Upregulated"    ="#ABA300", "Unciliated.Downregulated"    ="#E1DC85",
                   "Pre-Ciliated.Upregulated"  ="#849AFF", "Pre-Ciliated.Downregulated"  ="#CBD2FF",
                   "Ciliated.Upregulated"      ="#0CB702", "Ciliated.Downregulated"      ="#A8E7A3",
                   "Secretory.Upregulated"     ="#00BFC4", "Secretory.Downregulated"     ="#A1E6E8",
                   "Proliferative.Upregulated" ="#FF61CC", "Proliferative.Downregulated" ="#FFB3E9")
  
  # Add a combined key for color mapping
  deg_counts$fill_key <- interaction(deg_counts$CellSubtype, deg_counts$Direction)
  
  ggplot(deg_counts, aes(x = CellSubtype, y = Count, fill = fill_key, pattern = Direction)) +
    geom_bar_pattern(stat = "identity", 
                     position = position_dodge(width = 0.7), width = 0.6, color = "grey",  # bar outline
                     pattern_angle = 45, pattern_density = 0.1, pattern_spacing = 0.03,
                     pattern_colour = "grey", pattern_fill = "grey") +
    geom_text(aes(label = Count), 
              position = position_dodge(width = 0.7), vjust = -0.3, size = 4) +
    scale_fill_manual(values = fill_colors) +
    scale_pattern_manual(values = c("Upregulated" = "none", "Downregulated" = "stripe")) +
    theme_minimal(base_size = 14) +
    labs(title = "DEGs per Cell Subtype", y = "Number of DEGs", fill = NULL) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold"),
          axis.title.x = element_text(size = 0),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none",
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank())


# C - Upset plot of overlapping DEGs
  # Load DEGs as character vectors
  pre_unciliated_DEGs <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Pre_Unciliated.csv")$gene)
  unciliated_DEGs     <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Unciliated.csv")$gene)
  ciliated_DEGs       <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Ciliated.csv")$gene)
  secretory_DEGs      <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Secretory.csv")$gene)
  pre_ciliated_DEGs   <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Pre_Ciliated.csv")$gene)
  proliferative_DEGs  <- as.character(read.csv("/data/gpfs/projects/punim1901/new_results_GenBio/sig_DEGs_noBEC_Proliferative.csv")$gene)
  
  # Clean list with valid names (no hyphens)
  subtype_lists <- list(Pre_Unciliated = pre_unciliated_DEGs,
                        Unciliated     = unciliated_DEGs,
                        Ciliated       = ciliated_DEGs,
                        Secretory      = secretory_DEGs,
                        Pre_Ciliated   = pre_ciliated_DEGs,
                        Proliferative  = proliferative_DEGs)
  # Create full gene list (no bulk)
  all_genes <- unique(unlist(subtype_lists))
  
  # Create presence matrix
  presence_matrix <- data.frame(Gene = all_genes,
                                Pre_Unciliated = all_genes %in% subtype_lists$Pre_Unciliated,
                                Unciliated     = all_genes %in% subtype_lists$Unciliated,
                                Ciliated       = all_genes %in% subtype_lists$Ciliated,
                                Secretory      = all_genes %in% subtype_lists$Secretory,
                                Pre_Ciliated   = all_genes %in% subtype_lists$Pre_Ciliated,
                                Proliferative  = all_genes %in% subtype_lists$Proliferative)
  # Prepare matrix for UpSetR
  rownames(presence_matrix) <- presence_matrix$Gene
  presence_matrix <- presence_matrix[, -1]
  numeric_df <- as.data.frame(lapply(presence_matrix, as.integer))
  rownames(numeric_df) <- rownames(presence_matrix)
  
  # Original subtype names with hyphens
  original_names <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")
  colnames(numeric_df) <- original_names
  
  # Upset Plot
  upset(numeric_df, sets = original_names, nsets = length(original_names),
        nintersects = NA, order.by = "freq",
        mainbar.y.label = "DEG Cross-section", sets.x.label = "Total DEGs in Each Cell Subtype", 
        sets.bar.color = "#849AFF", main.bar.color = "#FF61CC", matrix.color = "#00BFC4",
        text.scale = c(2.5, 2, 1.5, 1.75, 1.75, 2), point.size = 4, line.size = 1)

  
# D - GSEA of DGE
  # Define GSEA directory
  gsea_dir <- "/data/gpfs/projects/punim1901/new_results_GenBio/GSEA_results/"
  
  # Define cell subtypes and colours
  cell_subtypes <- c("Pre-Unciliated", "Unciliated", "Pre-Ciliated",
                     "Ciliated", "Secretory", "Proliferative")
  
  subtype_colors <- c("Pre-Unciliated" = "#F8766D",
                      "Unciliated"     = "#ABA300",
                      "Pre-Ciliated"   = "#849AFF",
                      "Ciliated"       = "#0CB702",
                      "Secretory"      = "#00BFC4",
                      "Proliferative"  = "#FF61CC")
  
  
  # Define manually selected pathways
  selected_pathways <- c(
    "ANTIGEN_PROCESSING_AND_PRESENTATION",
    "CELL_ADHESION_MOLECULES_CAMS",
    "CILIUM_MOVEMENT",
    "CILIUM_ORGANIZATION",
    "ESTROGEN_RESPONSE_EARLY",
    "ESTROGEN_RESPONSE_LATE",
    "LEUKOCYTE_MEDIATED_IMMUNITY",
    "MTORC1_SIGNALING",
    "MYC_TARGETS_V1",
    "MYELOID_LEUKOCYTE_ACTIVATION",
    "UBIQUITIN_MEDIATED_PROTEOLYSIS")
  
  
  # Locate and import GSEA CSV files
  gsea_files <- list.files(
    path = gsea_dir,
    pattern = "^GSEA_.*\\.csv$",
    full.names = TRUE)
  
  if (length(gsea_files) == 0) {
    stop("No GSEA CSV files found.")
  }
  
  fgsea_list <- lapply(gsea_files, function(file) {
    df <- read_csv(file, show_col_types = FALSE)
    if (nrow(df) == 0) return(NULL)
    return(df)
  })
  
  fgsea_all <- bind_rows(fgsea_list)
  
  
  # Set subtype and category order
  # Clean pathway names and define direction of enrichment
  fgsea_all <- fgsea_all %>%
    mutate(Subtype = factor(Subtype,
                            levels = cell_subtypes),
      
      Category = factor(Category,
                        levels = c("GO_BP", "Hallmark", "KEGG")),
      
      pathway = str_remove(pathway,
                "^GOBP_|^GO_BP_|^HALLMARK_|^KEGG_"),
      
      pathway = recode(pathway,
        "POSITIVE_REGULATION_OF_VASCULAR_ENDOTHELIAL_GROWTH_FACTOR_PRODUCTION" =
          "POSITIVE_REGULATION_OF_VEGF_PRODUCTION"),
      
      Regulation = case_when(
        NES > 0 ~ "Upregulated",
        NES < 0 ~ "Downregulated",
        TRUE ~ NA_character_))
  
  # Identify all additional pathways containing "antigen"
  antigen_pathways <- fgsea_all %>%
    filter(str_detect(pathway,
                      regex("antigen", ignore_case = TRUE))) %>%
      pull(pathway) %>%
      unique()
  
  # Combine original manually selected pathways with antigen pathways
  selected_pathways <- unique(c(selected_pathways, antigen_pathways))
  
  # Filter significant pathways in both directions
  fgsea_sig <- fgsea_all %>%
    filter(!is.na(padj),
           !is.na(NES),
           !is.na(Regulation),
      padj < 0.05) %>%
    distinct(Subtype, Category, pathway,
      .keep_all = TRUE)
  
  # Select top 3 upregulated and downregulated significant pathways per subtype and category
  top_fgsea <- fgsea_sig %>%
    group_by(Subtype, Category, Regulation) %>%
    slice_min(order_by = padj, n = 3,
      with_ties = FALSE) %>%
    ungroup()
  
  # Extract manually selected and antigen-related pathways
  # Only include statistically significant pathways
  manual_fgsea <- fgsea_sig %>%
    filter(pathway %in% selected_pathways)
  
  # Combine top pathways and manually selected pathways
  # Remove duplicate entries
  top_fgsea <- bind_rows(
    top_fgsea,
    manual_fgsea) %>%
    distinct(
      Subtype,
      Category,
      pathway,
      .keep_all = TRUE) %>%
    filter(padj < 0.05)
  
  
  # Identify manually selected pathways
  top_fgsea <- top_fgsea %>%
    mutate(
      Selected = pathway %in% selected_pathways)
  
  
  # Identify manually selected pathways not found
  # in the original GSEA results
  missing_pathways <- setdiff(
    selected_pathways,
    unique(fgsea_all$pathway))
  
  
  # Identify manually selected pathways that are not
  # significant in any cell subtype
  non_significant_pathways <- setdiff(
    intersect(selected_pathways, unique(fgsea_all$pathway)),
    unique(manual_fgsea$pathway))
  
  
  # Group biologically similar pathways
  top_fgsea <- top_fgsea %>%
    mutate(
      Pathway_Group = case_when(
        
        str_detect(pathway, regex(
          "antigen|mhc|hla",
          ignore_case = TRUE)) ~
          "Antigen processing and presentation",
        
        str_detect(pathway, regex(
          "immune|immunity|leukocyte|lymphocyte|cytokine|interferon|inflammatory",
          ignore_case = TRUE)) ~
          "Immune response",
        
        str_detect(pathway, regex(
          "cilium|cilia|axoneme|microtubule",
          ignore_case = TRUE)) ~
          "Cilia and microtubules",
        
        str_detect(pathway, regex(
          "adhesion|junction|extracellular_matrix|integrin",
          ignore_case = TRUE)) ~
          "Cell adhesion and extracellular matrix",
        
        str_detect(pathway, regex(
          "estrogen|progesterone|hormone",
          ignore_case = TRUE)) ~
          "Hormone response",
        
        str_detect(pathway, regex(
          "myc|mtor|cell_cycle|proliferation|signaling|signalling",
          ignore_case = TRUE)) ~
          "Cell proliferation and signalling",
        
        str_detect(pathway, regex(
          "ubiquitin|proteasome|proteolysis",
          ignore_case = TRUE)) ~
          "Protein processing and degradation",
        
        TRUE ~ "Other pathways"))
  
  
  # Define biological pathway group order
  pathway_group_order <- c(
    "Antigen processing and presentation",
    "Immune response",
    "Cilia and microtubules",
    "Cell adhesion and extracellular matrix",
    "Hormone response",
    "Cell proliferation and signalling",
    "Protein processing and degradation",
    "Other pathways")
  
  
  # Set pathway group order
  top_fgsea <- top_fgsea %>%
    mutate(
      Pathway_Group = factor(
        Pathway_Group,
        levels = pathway_group_order))
  
  
  # Order pathways by biological group and then NES
  # Shared pathway ordering across subtypes
  pathway_levels <- top_fgsea %>%
    arrange(Pathway_Group, desc(NES)) %>%
    pull(pathway) %>%
    unique()
  
  
  # Apply pathway ordering for plotting
  top_fgsea <- top_fgsea %>%
    mutate(
      pathway_ordered = factor(
        pathway,
        levels = rev(pathway_levels)))
  
  
  # Generate GSEA dot plot
  ggplot(
    top_fgsea,
    aes(
      x = NES,
      y = pathway_ordered,
      color = padj,
      size = size)) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.4) +
    
    geom_point() +
    
    scale_color_gradient(
      low = "red",
      high = "blue",
      name = "Adjusted P-Value",
      labels = label_number(accuracy = 0.001),
      guide = guide_colorbar(
        barwidth = 9,
        barheight = 0.5)) +
    
    scale_size_continuous(
      name = "Genes",
      labels = number_format(accuracy = 1)) +
    
    # Bold manually selected and antigen-related pathway labels
    scale_y_discrete(
      position = "right",
      labels = function(x) {
        ifelse(
          x %in% selected_pathways |
            str_detect(
              x,
              regex("antigen", ignore_case = TRUE)),
          paste0("<b>", x, "</b>"),
          x)
      }) +
    
    facet_grid2(
      rows = vars(Category),
      cols = vars(Subtype),
      scales = "free_y",
      space = "free_y",
      switch = "y",
      strip = strip_themed(
        background_x = elem_list_rect(
          fill = subtype_colors[cell_subtypes],
          color = "black"))) +
    
    labs(
      title = "Top Enriched and Depleted Gene Sets per Cell Subtype - GSEA",
      x = "Normalized Enrichment Score (NES)",
      y = "Pathway") +
    
    theme_bw(base_size = 8) +
    
    theme(
      legend.position = "bottom",
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0),
      axis.text.y = ggtext::element_markdown(size = 8),
      axis.text.y.right = ggtext::element_markdown(size = 8),
      axis.title.y = element_blank(),
      panel.grid.major = element_line(
        color = "grey80",
        linewidth = 0.3),
      panel.grid.minor = element_blank(),
      strip.text.x = element_text(
        size = 8,
        face = "bold"),
      plot.title = element_text(
        size = 10,
        face = "bold"))
