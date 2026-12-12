suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(reshape2)
  library(stringr)
  library(monocle3)
  library(patchwork)
  library(writexl)
  library(tidyr)
  library(batchelor)
  library(cluster)
  library(pheatmap)
  library(grid)
  library(Matrix)
  library(ggrepel)
  library(fgsea)
  library(msigdbr)
  library(SummarizedExperiment)
  library(scico)
  library(matrixStats)
  library(purrr)
  library(tibble)
  library(fgsea)
  library(msigdbr)
  library(tidyverse)
  library(Rtsne)
  library(SoupX)
  library(Seurat)
  library(biomaRt)
  library(SingleCellExperiment)
  library(nichenetr)
  library(multinichenetr)
  library(BiocStyle)
  library(parallel)
  library(magrittr)
  library(RColorBrewer)
})

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# CDS
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

cds <- readRDS("/Analysis/cds_annotated.RDS")

# Subset to only conditions of interest
cds <- cds[, colData(cds)$Condition %in% c("C12D7", "C18D7")]

# Fix CDS structure
rownames(cds) <- rowData(cds)$gene_short_name
colData(cds)$Condition <- droplevels(colData(cds)$Condition)
colData(cds)$Sample_gelpool <- droplevels(colData(cds)$Sample_gelpool)

# Remove spaces from Cell_type annotation
colData(cds)$Cell_type <- as.character(colData(cds)$Cell_type)
colData(cds)$Cell_type[colData(cds)$Cell_type == "B cells"] <- "B_cells"
colData(cds)$Cell_type[colData(cds)$Cell_type == "T cells"] <- "T_cells"
colData(cds)$Cell_type[colData(cds)$Cell_type == "gd T cells"] <- "gdT_cells"
colData(cds)$Cell_type[colData(cds)$Cell_type == "Epithelial cells"] <- "Epithelial_cells"
colData(cds)$Cell_type[colData(cds)$Cell_type == "Stromal cells"] <- "Stromal_cells"
colData(cds)$Cell_type[colData(cds)$Cell_type == "NK cells/ILCs"] <- "NK_cells_ILCs"

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# MultiNicheNet tables
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Load NicheNet's ligand-receptor network and ligand-target matrix
organism = "mouse" 

lr_network_all = readRDS(url("https://zenodo.org/record/10229222/files/lr_network_mouse_allInfo_30112033.rds")) %>% 
  mutate(ligand = convert_alias_to_symbols(ligand, organism = organism), receptor = convert_alias_to_symbols(receptor, organism = organism))

lr_network_all = lr_network_all  %>% mutate(ligand = make.names(ligand), receptor = make.names(receptor)) 

lr_network = lr_network_all %>% distinct(ligand, receptor)

ligand_target_matrix = readRDS('/Users/orianamarrone/Library/CloudStorage/GoogleDrive-om2423@columbia.edu/My Drive/Oriana Marrone Data Folder/TLS/2026.06.21 - TLS-1.5 10x C18 vs. C12 Replicates/Analysis/ligand_target_matrix_nsga2r_final_mouse.RDS')

colnames(ligand_target_matrix) = colnames(ligand_target_matrix) %>% convert_alias_to_symbols(organism = organism) %>% make.names()
rownames(ligand_target_matrix) = rownames(ligand_target_matrix) %>% convert_alias_to_symbols(organism = organism) %>% make.names()

lr_network = lr_network %>% filter(ligand %in% colnames(ligand_target_matrix))
ligand_target_matrix = ligand_target_matrix[, lr_network$ligand %>% unique()]

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Convert CDS to SingleCellExperiment Object
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Make SingleCellExperiment Object
sce <- as.Seurat(cds, counts = "counts", data = NULL)
sce <- NormalizeData(sce, assay = "originalexp", normalization.method = "LogNormalize", scale.factor = 10000, margin = 1, verbose = TRUE)
sce <- as.SingleCellExperiment(sce)

# Convert genes to their official gene symbols 
sce <- alias_to_symbol_SCE(sce, "mouse") %>% makenames_SCE()

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Prepare the settings of the MultiNicheNet cell-cell communication analysis
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Define in which metadata columns 
sample_id = "Sample_gelpool"
group_id = "Condition"
celltype_id = "Cell_type"
covariates = NA
batches = "Experiment"

# Define the contrasts of interest
contrasts_oi = c("'C12D7-C18D7','C18D7-C12D7'")

contrast_tbl = tibble(contrast = c("C12D7-C18D7","C18D7-C12D7"), 
                      group = c("C12D7","C18D7"))

# Define the sender and receiver cell types of interest
senders_oi = SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()
senders_oi = senders_oi[!senders_oi %in% c("Erythrocytes","Epithelial_cells","Eosinophils")]

receivers_oi = SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()
receivers_oi = receivers_oi[!receivers_oi %in% c("Erythrocytes","Epithelial_cells","Eosinophils")]

sce = sce[, SummarizedExperiment::colData(sce)[,celltype_id] %in% 
            c(senders_oi, receivers_oi)]

# Keep only conditions of interest
conditions_keep = c("C12D7","C18D7")
sce = sce[, SummarizedExperiment::colData(sce)[,group_id] %in% 
            conditions_keep]

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Filter cell types 
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Define parameters 
min_cells = 10

# Cell abundance 
abundance_info = get_abundance_info(sce = sce, 
                                    sample_id = sample_id, group_id = group_id, celltype_id = celltype_id, 
                                    min_cells = min_cells, 
                                    senders_oi = senders_oi, receivers_oi = receivers_oi, 
                                    batches = batches)
abundance_info$abund_plot_sample

abundance_df_summarized = abundance_info$abundance_data %>% 
  mutate(keep = as.logical(keep)) %>% 
  group_by(group_id, celltype_id) %>% 
  summarise(samples_present = sum((keep)))

# Find cell types that are absent in 2 or more samples in a condition
celltypes_absent_one_condition = abundance_df_summarized %>% 
  filter(samples_present <= 1) %>% pull(celltype_id) %>% unique() 

# Find cells that are present in 2 or more samples in a condition
celltypes_present_one_condition = abundance_df_summarized %>% 
  filter(samples_present >= 2) %>% pull(celltype_id) %>% unique() 

condition_specific_celltypes = intersect(celltypes_absent_one_condition, celltypes_present_one_condition)

total_nr_conditions = SummarizedExperiment::colData(sce)[,group_id] %>% unique() %>% length() 

# Find absent cell types 
absent_celltypes = abundance_df_summarized %>% 
  filter(samples_present < 2) %>% 
  group_by(celltype_id) %>% 
  dplyr::count() %>% 
  filter(n == total_nr_conditions) %>% 
  pull(celltype_id)

# Filter out absent cell types
analyse_condition_specific_celltypes = FALSE
if(analyse_condition_specific_celltypes == TRUE){
  senders_oi = senders_oi %>% setdiff(absent_celltypes)
  receivers_oi = receivers_oi %>% setdiff(absent_celltypes)
} else {
  senders_oi = senders_oi %>% setdiff(union(absent_celltypes, condition_specific_celltypes))
  receivers_oi = receivers_oi %>% setdiff(union(absent_celltypes, condition_specific_celltypes))
}

# Filter sce to remove absent cell types
sce = sce[, SummarizedExperiment::colData(sce)[,celltype_id] %in% c(senders_oi, receivers_oi)]

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Run the MultiNicheNet core analysis
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Define analysis parameters 
min_sample_prop = 0.50
fraction_cutoff = 0.05
empirical_pval = FALSE

frq_list = get_frac_exprs(
  sce = sce, 
  sample_id = sample_id, celltype_id =  celltype_id, group_id = group_id, 
  batches = batches, 
  min_cells = min_cells, 
  fraction_cutoff = fraction_cutoff, min_sample_prop = min_sample_prop)

genes_oi = frq_list$expressed_df %>% filter(expressed == TRUE) %>% pull(gene) %>% unique() 
sce = sce[genes_oi, ]

# Ligand-receptor Analysis
options(error = NULL)
abundance_expression_info = process_abundance_expression_info(
  sce = sce, 
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id, 
  min_cells = min_cells, 
  senders_oi = senders_oi, receivers_oi = receivers_oi, 
  lr_network = lr_network, 
  batches = batches, 
  frq_list = frq_list, 
  abundance_info = abundance_info)

abundance_expression_info$celltype_info$pb_df %>% head()
abundance_expression_info$sender_receiver_info$pb_df %>% head()

# DE analysis
DE_info = get_DE_info(
  sce = sce, 
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id, 
  batches = batches, covariates = covariates, 
  contrasts_oi = contrasts_oi, 
  min_cells = min_cells, 
  expressed_df = frq_list$expressed_df)

DE_info$celltype_de$de_output_tidy %>% head()
DE_info$hist_pvals

empirical_pval = FALSE
if(empirical_pval == TRUE){
  DE_info_emp = get_empirical_pvals(DE_info$celltype_de$de_output_tidy)
  celltype_de = DE_info_emp$de_output_tidy_emp %>% select(-p_val, -p_adj) %>% 
    rename(p_val = p_emp, p_adj = p_adj_emp)
} else {
  celltype_de = DE_info$celltype_de$de_output_tidy
} 

# Combine DE information for ligand-senders and receptor-receivers
sender_receiver_de = combine_sender_receiver_de(
  sender_de = celltype_de,
  receiver_de = celltype_de,
  senders_oi = senders_oi,
  receivers_oi = receivers_oi,
  lr_network = lr_network
)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Ligand Activity Prediction
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Parameters 
logFC_threshold = 0.75
p_val_threshold = 0.05
p_val_adj = FALSE 

geneset_assessment = contrast_tbl$contrast %>% 
  lapply(process_geneset_data, celltype_de, logFC_threshold, p_val_adj, p_val_threshold) %>% 
  bind_rows() 
geneset_assessment

# Ligand activity inference
verbose = TRUE
top_n_target = 250
cores_system <- parallel::detectCores()
n.cores = min(cores_system, celltype_de$cluster_id %>% unique() %>% length()) 

ligand_activities_targets_DEgenes = suppressMessages(suppressWarnings(
  get_ligand_activities_targets_DEgenes(
    receiver_de = celltype_de,
    receivers_oi = intersect(receivers_oi, celltype_de$cluster_id %>% unique()),
    ligand_target_matrix = ligand_target_matrix,
    logFC_threshold = logFC_threshold,
    p_val_threshold = p_val_threshold,
    p_val_adj = p_val_adj,
    top_n_target = top_n_target,
    verbose = verbose, 
    n.cores = n.cores
  )
))

ligand_activities_targets_DEgenes$ligand_activities %>% head(20)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Prioritization: rank cell-cell communication patterns
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

scenario = "regular"
ligand_activity_down = FALSE
sender_receiver_tbl = sender_receiver_de %>% distinct(sender, receiver)
metadata_combined = SummarizedExperiment::colData(sce) %>% tibble::as_tibble()

if(!is.na(batches)){
  grouping_tbl = metadata_combined[,c(sample_id, group_id, batches)] %>% 
    tibble::as_tibble() %>% distinct()
  colnames(grouping_tbl) = c("sample","group",batches)
} else {
  grouping_tbl = metadata_combined[,c(sample_id, group_id)] %>% 
    tibble::as_tibble() %>% distinct()
  colnames(grouping_tbl) = c("sample","group")
}

prioritization_tables = suppressMessages(generate_prioritization_tables(
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de = sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  contrast_tbl = contrast_tbl,
  sender_receiver_tbl = sender_receiver_tbl,
  grouping_tbl = grouping_tbl,
  scenario = "regular", # all prioritization criteria will be weighted equally
  fraction_cutoff = fraction_cutoff, 
  abundance_data_receiver = abundance_expression_info$abundance_data_receiver,
  abundance_data_sender = abundance_expression_info$abundance_data_sender,
  ligand_activity_down = ligand_activity_down
))


# Calculate the across-samples expression correlation between ligand-receptor pairs and target genes
lr_target_prior_cor = lr_target_prior_cor_inference(
  receivers_oi = prioritization_tables$group_prioritization_tbl$receiver %>% unique(), 
  abundance_expression_info = abundance_expression_info, 
  celltype_de = celltype_de, 
  grouping_tbl = grouping_tbl, 
  prioritization_tables = prioritization_tables, 
  ligand_target_matrix = ligand_target_matrix, 
  logFC_threshold = logFC_threshold, 
  p_val_threshold = p_val_threshold, 
  p_val_adj = p_val_adj
)

# Save all output
multinichenet_output = list(
  celltype_info = abundance_expression_info$celltype_info,
  celltype_de = celltype_de,
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de =  sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  prioritization_tables = prioritization_tables,
  grouping_tbl = grouping_tbl,
  lr_target_prior_cor = lr_target_prior_cor
) 
multinichenet_output = make_lite_output(multinichenet_output)

# Prioritization table 
group_prioritization_table_source <- multinichenet_output[["prioritization_tables"]][["group_prioritization_table_source"]]
group_prioritization_tbl <- multinichenet_output[["prioritization_tables"]][["group_prioritization_tbl"]]

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Visualization: Bubble plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Keep interactions with curation effort >= 1
lr_network_filtered <- lr_network_all %>%
  dplyr::filter(!is.na(curation_effort), curation_effort > 1, !grepl("Ptprc", ligand)) 

supported_pairs <- lr_network_filtered %>%
  dplyr::distinct(ligand, receptor)

# Copy the prioritization tables and filter before selecting the top 50
prioritization_filtered <- lapply(
  multinichenet_output$prioritization_tables,
  function(tbl) {
    if (is.data.frame(tbl) && all(c("ligand", "receptor") %in% colnames(tbl))) {
      tbl <- dplyr::semi_join(tbl, supported_pairs, by = c("ligand", "receptor"))
    }
    return(tbl)
  }
)

# Only plot senders and receivers of interest
senders_oi = c("Macrophages", "Neutrophils", "cDCs", "NK_cells_ILCs")
receivers_oi = receivers_oi[!receivers_oi == "Stromal_cells"]

# Select top 50 for C12D7 and C18D7
prioritized_tbl_oi_C12D7 <- get_top_n_lr_pairs(
  prioritization_filtered,
  senders_oi = senders_oi,
  receivers_oi = receivers_oi,
  top_n = 400,
  groups_oi = "C12D7",
  rank_per_group = TRUE)
write_xlsx(prioritized_tbl_oi_C12D7, "top50_prioritized_C12D7.xlsx")

prioritized_tbl_oi_C18D7 <- get_top_n_lr_pairs(
  prioritization_filtered,
  senders_oi = senders_oi,
  receivers_oi = receivers_oi,
  top_n = 36,
  groups_oi = "C18D7",
  rank_per_group = TRUE)
write_xlsx(prioritized_tbl_oi_C18D7, "top50_prioritized_C18D7.xlsx")

# Remove ligand-receptor pairs with less established canonical interactions
pairs_to_remove <- tibble::tribble(
  ~ligand,  ~receptor,
  "Ccl12", "Ccr5",
  "Il1b", "Adrb2",
  "Ccl12", "Ccr1",
  "Il1b", "Il12rb2",
  "Il15", "Il2ra",
  "H2.DMa", "Cd74",
  "Cxcl1", "Xcr1", 
  "Cd9", "Kit",
  "Cd9", "Cd36",
  "Ccl5", "Cxcr3",
  "H2.DMb1", "Cd74"
)

# Make filtered plotting tables
prioritized_tbl_oi_C12D7_filtered <- prioritized_tbl_oi_C12D7 %>%
  anti_join(pairs_to_remove, by = c("ligand", "receptor"))
length(prioritized_tbl_oi_C12D7_filtered$id)

prioritized_tbl_oi_C18D7_filtered <- prioritized_tbl_oi_C18D7 %>%
  anti_join(pairs_to_remove, by = c("ligand", "receptor"))
length(prioritized_tbl_oi_C18D7_filtered$id)

# Plot C18D7-selected interactions
plot_oi <- make_sample_lr_prod_activity_plots_Omnipath(prioritization_filtered,
                                                       prioritized_tbl_oi_C18D7_filtered %>% 
                                                         dplyr::inner_join(lr_network_filtered, by = c("ligand", "receptor")))
ggsave("C18D7_bubble_plot.pdf", plot = plot_oi[[1]], width = 6.60, height = 6, units = "in")

# Plot C12D7-selected interactions
plot_oi <- make_sample_lr_prod_activity_plots_Omnipath(prioritization_filtered,
                                                       prioritized_tbl_oi_C12D7_filtered %>% 
                                                         dplyr::inner_join(lr_network_filtered, by = c("ligand", "receptor")))
ggsave("C12D7_bubble_plot.pdf", plot = plot_oi[[1]], width = 6.60, height = 6, units = "in")

