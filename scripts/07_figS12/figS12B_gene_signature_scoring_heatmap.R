library(monocle3) 
library(dplyr)  
library(ggplot2)

# Helper functions
source("/helper_functions/calculate_aggreg_expression.R")
source("/helper_functions/cell_cycle.R")
cc.genes = readRDS("/helper_functions/cc.genes.RDS")
cc.genes.mouse = readRDS("/helper_functions/cc.genes.mouse.RDS")

cds <- readRDS("cds_tls_annotated.RDS")

gene_set_score_diff_test_results <- read.csv("gene_set_score_diff_test_results.csv")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Heatmap all betas with stars for significance
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Filtering
beta_cutoff <- 0.25
q_cutoff <- 0.1

# Keep signatures/cell types where beta is above cutoff
treatment_sig_gene_sets <- gene_set_score_diff_test_results %>%
  filter(grepl("^Condition", term), abs(beta) >= beta_cutoff) %>%
  pull(Signature) %>%
  unique()

# Build beta matrix
gene_set_score_diff_test_results_treatment_matrix <- gene_set_score_diff_test_results %>%
  filter(Signature %in% treatment_sig_gene_sets, grepl("^Condition", term), abs(beta) >= beta_cutoff) %>%
  mutate(condition_id = paste0(Cell_type, "_", term)) %>%
  dplyr::select(Signature, condition_id, beta) %>%
  tidyr::pivot_wider(names_from = condition_id, values_from = beta) %>%
  as.data.frame()

rownames(gene_set_score_diff_test_results_treatment_matrix) <- gene_set_score_diff_test_results_treatment_matrix$Signature
gene_set_score_diff_test_results_treatment_matrix$Signature <- NULL

mat <- gene_set_score_diff_test_results_treatment_matrix
mat[mat >  2] <-  2
mat[mat < -2] <- -2
mat[is.na(mat)] <- 0
mat_t <- t(mat)

rownames(mat_t) <- sub("_Condition.*$", "", rownames(mat_t))

# Add stars for significant betas 
star_matrix <- gene_set_score_diff_test_results %>%
  filter(Signature %in% treatment_sig_gene_sets, grepl("^Condition", term), abs(beta) >= beta_cutoff) %>%
  mutate(condition_id = paste0(Cell_type, "_", term),
         sig = case_when(q_value < 0.001 ~ "***", q_value < 0.01 ~ "**", q_value < q_cutoff ~ "*", TRUE ~ "")) %>%
  dplyr::select(Signature, condition_id, sig) %>%
  tidyr::pivot_wider(names_from = condition_id, values_from = sig) %>%
  as.data.frame()

rownames(star_matrix) <- star_matrix$Signature
star_matrix$Signature <- NULL
star_matrix[is.na(star_matrix)] <- ""

star_t_raw <- t(as.matrix(star_matrix))
rownames(star_t_raw) <- sub("_Condition.*$", "", rownames(star_t_raw))

# Drop same cell types
drop_ct <- c("Erythrocytes", "Epithelial cells")
mat_t <- mat_t[!rownames(mat_t) %in% drop_ct, , drop = FALSE]
star_t_raw <- star_t_raw[!rownames(star_t_raw) %in% drop_ct, , drop = FALSE]

# Make final star matrix exactly match mat_t
star_t <- matrix("", nrow = nrow(mat_t), ncol = ncol(mat_t),
                 dimnames = list(rownames(mat_t), colnames(mat_t)))

common_rows <- intersect(rownames(mat_t), rownames(star_t_raw))
common_cols <- intersect(colnames(mat_t), colnames(star_t_raw))

star_t[common_rows, common_cols] <- star_t_raw[common_rows, common_cols]

# Rename signature columns
colnames(mat_t) <- dplyr::recode(colnames(mat_t),
                                 motility = "Motility",
                                 tls_induction = "TLS induction",
                                 tls_neogenesis_cytokines = "TLS induction cytokines",
                                 lymphoid_migration_signature = "Lymphoid migration",
                                 lymphoid_homing = "Lymphoid homing",
                                 proliferation = "Cell proliferation",
                                 antigen_presentation = "Antigen presentation",
                                 germinal_center = "Germinal center function")

# Order cell types 
celltype_order <- levels(gene_set_scores$Cell_type)
celltype_order <- celltype_order[celltype_order %in% rownames(mat_t)]

# Reorder heatmap and star matrix
mat_t <- mat_t[celltype_order, , drop = FALSE]
star_t <- star_t[celltype_order, , drop = FALSE]

# Annotation 
ann_df <- data.frame(cell_type = rownames(mat_t))
rownames(ann_df) <- rownames(mat_t)

# Color
max_abs <- max(abs(mat_t), na.rm = TRUE)
hmcols <- colorRampPalette(c("#2166AC","white","#B2182B"))(101)
brks <- seq(-max_abs, max_abs, length.out = 102)

celltype_colors <- c("Macrophages" = "#FB9E45",
                     "Neutrophils" = "#F34B50",
                     "NK cells/ILCs" = "#8DBB8F",
                     "T cells" = "#A7CFEA",
                     "B cells" = "#FFF044",
                     "cDCs" = "#8659A9",
                     "Eosinophils" = "#A07C2C",
                     "Erythrocytes" = "#666666",
                     "Epithelial cells" = "#F2B2CD",
                     "pDCs" = "#BFA4D2", 
                     "Stromal cells" = "#E878A6", 
                     "gd T cells" = "#659CC2")
ann_colors <- list(cell_type = celltype_colors)

# Plot
pheatmap::pheatmap(
  mat_t,
  color = hmcols,
  breaks = brks,
  fontsize = 10,
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = "white",
  annotation_row = ann_df,
  display_numbers = star_t,
  number_color = "black",
  fontsize_number = 10,
  cellwidth = 28,
  cellheight = 18,
  angle_col = 45,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  legend = TRUE,
  legend_breaks = c(-2, 0, 2),
  legend_labels = c("-2", "GLM beta\n0", "2"),
  annotation_legend = FALSE,
  annotation_colors = ann_colors
)

