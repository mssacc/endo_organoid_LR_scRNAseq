############################################################
# CELL SUBTYPE GSEA
# Fertile vs Infertile Endometrial Epithelial Cells
#
# Input: Full (unfiltered) DESeq2 results per cell subtype
############################################################


############################################################
# 1. Load required libraries

library(fgsea)
library(msigdbr)
library(dplyr)
library(readr)
library(tibble)
library(ggplot2)
library(forcats)


############################################################
# 2. Define directories and parameters

input_dir <- "/data/gpfs/projects/punim1901/new_results_GenBio"
output_dir <- file.path(input_dir, "GSEA_results")

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE)

# GSEA parameters
min_size <- 10
max_size <- 500
seed <- 42

# Significance threshold
padj_cutoff <- 0.05

# TRUE assumes positive DESeq2 stat = higher in Infertile
positive_is_infertile <- TRUE

# Cell subtype order
cell_subtypes <- c("Pre-Unciliated", "Unciliated", "Ciliated", "Secretory", "Pre-Ciliated", "Proliferative")

# Number of top pathways per subtype and category
top_n <- 5


############################################################
# 3. Define DESeq2 input files

deg_files <- list(
  "Pre-Unciliated" = file.path(input_dir, "DEG_analysis_noBEC_Pre_Unciliated.csv"),
  "Unciliated" = file.path(input_dir, "DEG_analysis_noBEC_Unciliated.csv"),
  "Ciliated" = file.path(input_dir, "DEG_analysis_noBEC_Ciliated.csv"),
  "Secretory" = file.path(input_dir, "DEG_analysis_noBEC_Secretory.csv"),
  "Pre-Ciliated" = file.path(input_dir, "DEG_analysis_noBEC_Pre_Ciliated.csv"),
  "Proliferative" = file.path(input_dir, "DEG_analysis_noBEC_Proliferative.csv"))

# Check that all input files exist
missing_files <- unlist(deg_files)[
  !file.exists(unlist(deg_files))
]

if (length(missing_files) > 0) {
  stop(
    "Missing DESeq2 input files:\n",
    paste(missing_files, collapse = "\n"))
}


############################################################
# 4. Load MSigDB pathway collections

# Compatible with older and newer msigdbr versions
new_msigdbr <- "collection" %in% names(formals(msigdbr))

get_pathways <- function(collection, subcollection = NULL) {
  
  if (new_msigdbr) {
    
    df <- msigdbr(
      species = "Homo sapiens",
      collection = collection,
      subcollection = subcollection)
    
  } else {
    
    df <- msigdbr(
      species = "Homo sapiens",
      category = collection,
      subcategory = subcollection)
  }
  
  pathways <- split(df$gene_symbol, df$gs_name)
  
  lapply(
    pathways,
    function(genes) unique(toupper(genes))
  )
}

# KEGG collection name depends on msigdbr version
kegg_sub <- if (new_msigdbr) {
  "CP:KEGG_LEGACY"
} else {
  "CP:KEGG"
}

# Load pathway collections
all_pathways <- list(
  Hallmark = get_pathways("H"),
  GO_BP = get_pathways("C5", "GO:BP"),
  KEGG = get_pathways("C2", kegg_sub))


############################################################
# 5. Helper: Read DESeq2 files

read_de_file <- function(path) {
  
  first_line <- readLines(path, n = 1)
  
  delim <- if (grepl("\t", first_line)) "\t" else ","
  
  read_delim(path, delim = delim, show_col_types = FALSE)
}


############################################################
# 6. Helper: Build ranked gene list

make_ranks <- function(deg_file) {
  
  deg <- read_de_file(deg_file)
  
  if (!all(c("gene", "stat") %in% colnames(deg))) {
    stop(
      "Missing 'gene' or 'stat' column in: ",
      deg_file)
  }
  
  deg <- deg %>%
    mutate(
      gene = toupper(trimws(gene))) %>%
    filter(
      !is.na(gene),
      gene != "",
      !is.na(stat),
      is.finite(stat)) %>%
    arrange(desc(abs(stat))) %>%
    distinct(gene, .keep_all = TRUE)
  
  ranks <- setNames(deg$stat, deg$gene)
  
  sort(ranks, decreasing = TRUE)
}


############################################################
# 7. Helper: Run fgsea

run_fgsea <- function(
    ranks, pathways,
    subtype_name, category_name
) {
  
  overlap <- length(
    intersect(
      names(ranks),
      unique(unlist(pathways))))
  
  if (overlap < min_size) {
    warning(
      "Insufficient gene overlap: ",
      subtype_name,
      " | ",
      category_name)
    
    return(tibble())
  }
  
  # Reproducible results
  set.seed(seed)
  
  res <- fgseaMultilevel(
    pathways = pathways,
    stats = ranks,
    minSize = min_size, maxSize = max_size)
  
  if (nrow(res) == 0) {
    warning(
      "No GSEA results: ",
      subtype_name,
      " | ",
      category_name)
    
    return(tibble())
  }
  
  res %>%
    as_tibble() %>%
    mutate(Subtype = subtype_name,
           Category = category_name,
      
      Direction = case_when(
        NES > 0 & positive_is_infertile ~ "Infertile",
        NES < 0 & positive_is_infertile ~ "Fertile",
        NES > 0 & !positive_is_infertile ~ "Fertile",
        NES < 0 & !positive_is_infertile ~ "Infertile",
        TRUE ~ NA_character_),
      
      leadingEdge_size = lengths(leadingEdge),
      
      leadingEdge = vapply(
        leadingEdge,
        function(x) paste(x, collapse = "; "),
        character(1)))
}


############################################################
# 8. Run GSEA for each cell subtype

fgsea_results <- list()

for (subtype in cell_subtypes) {
  
  # Build ranked gene list
  ranks <- make_ranks(
    deg_files[[subtype]])
  
  # Run all pathway collections
  subtype_res <- bind_rows(
    lapply(
      names(all_pathways),
      
      function(category_name) {
        
        run_fgsea(
          ranks = ranks,
          pathways = all_pathways[[category_name]],
          subtype_name = subtype, category_name = category_name
        )
      }
    )
  )
  
  if (nrow(subtype_res) == 0) {
    warning("No results for subtype: ", subtype)
    next
  }
  
  # Organize results
  subtype_res <- subtype_res %>%
    select(Subtype, Category, pathway, Direction,
           NES, ES,
           pval, padj, log2err,
           size, leadingEdge_size, leadingEdge) %>%
    arrange(Category, padj, pval)
  
  # Save individual subtype CSV
  out_file <- file.path(
    output_dir,
    paste0("GSEA_",
      gsub("-", "_", subtype),
      ".csv"))
  
  write_csv(subtype_res, out_file)
  
  # Store results for merging
  fgsea_results[[subtype]] <- subtype_res
}


############################################################
# 9. Merge all cell subtype GSEA results

# Merge all results (unfiltered)
GSEA_merged <- bind_rows(
  fgsea_results) %>%
  mutate(
    Subtype = factor(Subtype,
                     levels = cell_subtypes),
    Category = factor(Category,
                      levels = names(all_pathways))) %>%
  arrange(Subtype, Category, padj)


############################################################
# 10. Filter merged GSEA results for significance

GSEA_merged_sig <- GSEA_merged %>%
  filter(
    !is.na(padj),
    padj < padj_cutoff) %>%
  arrange(Subtype, Category, padj)

# Save merged significant results
write_csv(
  GSEA_merged_sig,
  file.path(output_dir, "GSEA_All_Subtypes_Significant.csv"))

# Summary of significant GSEA pathways
GSEA_sig_summary <- GSEA_merged_sig %>%
  dplyr::group_by(Subtype, Category, Direction) %>%
  dplyr::summarise(
    n_significant = dplyr::n(),
    .groups = "drop")

############################################################
# 11. Prepare combined GSEA dot plot

fgsea_all <- GSEA_merged

fgsea_sig <- GSEA_merged_sig %>%
  filter(!is.na(NES))

# Prefer significant pathways
if (nrow(fgsea_sig) > 0) {
  
  plot_data <- fgsea_sig
  
  plot_label <- paste0(
    "Significant pathways (padj < ",
    padj_cutoff,")")
  
} else {
  
  plot_data <- fgsea_all %>%
    filter(
      !is.na(pval),
      !is.na(NES))
  
  plot_label <- "Exploratory pathways (not significant)"
}

# Select top pathways
top_fgsea <- plot_data %>%
  group_by(Subtype, Category) %>%
  slice_min(
    order_by = pval,
    n = top_n,
    with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    pathway_label = gsub(
      "^GOBP_|^HALLMARK_|^KEGG_",
      "",
      pathway),
    pathway_label = gsub(
      "_",
      " ",
      pathway_label))


############################################################
# 12. Generate combined GSEA dot plot

if (nrow(top_fgsea) > 0) {
  
  p_combined <- ggplot(
    top_fgsea,
    aes(x = NES, y = fct_reorder(pathway_label, NES),
        color = padj, size = size)) +
    geom_point() +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    scale_color_gradient(low = "red", high = "blue", name = "Adj. P-Value") +
    scale_size_continuous(
      name = "Pathway Size",
      labels = scales::number_format(
        accuracy = 1)) +
    scale_y_discrete(position = "right") +
    facet_grid(
      rows = vars(Category), cols = vars(Subtype),
      scales = "free_y", space = "free", switch = "y") +
    labs(title = "GSEA: Fertile vs Infertile",
         subtitle = paste0(
           plot_label,
           " | NES > 0 = Infertile, NES < 0 = Fertile"),
           x = "Normalized Enrichment Score (NES)") +
    theme_bw(base_size = 12) +
    theme(legend.position = "left",
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0),
          axis.text.y = element_text(size = 9),
          axis.title.y = element_blank(),
          panel.grid.minor = element_blank())
  
  print(p_combined)
}
