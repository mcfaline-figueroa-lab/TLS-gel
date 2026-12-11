library(monocle3)
library(dplyr)
library(ggplot2)
library(tibble)

# Helper functions
source("/helper_functions/dispersions_functions.R")

# Load CDS
cds <- readRDS("/Analysis/cds.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Highly variable genes for UMAP
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
clustering_genes.list <- list()
for(cond in unique(colData(cds)$Condition)) {
  
  disp_table <- estimateDispersionsForCellDataSet(cds[,colData(cds)$Condition == cond], min_cells_detected = 100, removeOutliers = FALSE)
  disp_table <- dispersionTable(disp_table) %>% mutate(excess_disp = (dispersion_empirical - dispersion_fit) / dispersion_fit)
  disp_table <- tibble(gene_id = disp_table$gene_id,
                       mean_expression = disp_table$mean_expression,
                       excess_disp = disp_table$excess_disp)
  
  unsup_clustering_genes =
    disp_table %>%
    dplyr::arrange(desc(excess_disp)) %>%
    dplyr::slice(1:850) %>%
    ungroup() %>%
    pull(gene_id) %>%
    unique()
  
  clustering_genes.list[[cond]] <- unsup_clustering_genes
}
clustering_genes <- do.call("cbind", clustering_genes.list)
unique_clustering_genes <- unname(unique(na.omit(as.vector(as.matrix(clustering_genes)))))

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# All cells processing
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
set.seed(50)
cds <- estimate_size_factors(cds)
cds <- preprocess_cds(cds, num_dim = 35, use_genes = unique_clustering_genes)
cds <- align_cds(cds, alignment_group = "Experiment")
cds <- reduce_dimension(cds, preprocess_method = 'Aligned', umap.min_dist = 0.1, umap.n_neighbors = 30)
cds <- monocle3::cluster_cells(cds, resolution = 1.9e-4, reduction_method = "Aligned") 
colData(cds)$Cluster <- monocle3::clusters(cds, reduction_method = "Aligned") 

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# UMAPs
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cluster_colors <- c("#FB9E45", "#F34B50", "#FBB875", "#FF7F00", "#FFD3A8", "#8DBB8F", "#B92E34", "#F99194", "#A7CFEA", "#8659A9", "#666666", "#BFA4D2", "#C9AE70", "#F2B2CD", "#E878A6", "#FFF044", "#659CC2")

# Not faceted
plot_cells(cds, color_cells_by = "Cluster", label_cell_groups = FALSE, group_label_size = 4, cell_size = 0.15) +
  theme(legend.position = "right") +
  scale_color_manual(values = cluster_colors)

# Faceted by sample
plot_cells(cds, color_cells_by = "Cluster", label_cell_groups = FALSE, group_label_size = 4, cell_size = 0.2) +
  theme(legend.position = "right") +
  scale_color_manual(values = cluster_colors) +
  coord_fixed() +
  facet_wrap(~Sample_gelpool)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Proportions
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Annotation
colData(cds)$Cell_type <- NA
colData(cds)$Cell_type[colData(cds)$Cluster == "1"] <- "Macrophages" 
colData(cds)$Cell_type[colData(cds)$Cluster == "2"] <- "Neutrophils"
colData(cds)$Cell_type[colData(cds)$Cluster == "3"] <- "Macrophages"
colData(cds)$Cell_type[colData(cds)$Cluster == "4"] <- "Macrophages"
colData(cds)$Cell_type[colData(cds)$Cluster == "5"] <- "Macrophages"
colData(cds)$Cell_type[colData(cds)$Cluster == "6"] <- "NK cells/ILCs"
colData(cds)$Cell_type[colData(cds)$Cluster == "7"] <- "Neutrophils"
colData(cds)$Cell_type[colData(cds)$Cluster == "8"] <- "Neutrophils"
colData(cds)$Cell_type[colData(cds)$Cluster == "9"] <- "T cells"
colData(cds)$Cell_type[colData(cds)$Cluster == "10"] <- "cDCs"
colData(cds)$Cell_type[colData(cds)$Cluster == "11"] <- "Erythrocytes"
colData(cds)$Cell_type[colData(cds)$Cluster == "12"] <- "pDCs"
colData(cds)$Cell_type[colData(cds)$Cluster == "13"] <- "Eosinophils"
colData(cds)$Cell_type[colData(cds)$Cluster == "14"] <- "Epithelial cells"
colData(cds)$Cell_type[colData(cds)$Cluster == "15"] <- "Stromal cells"
colData(cds)$Cell_type[colData(cds)$Cluster == "16"] <- "B cells"
colData(cds)$Cell_type[colData(cds)$Cluster == "17"] <- "gd T cells"

colData(cds)$Cell_type <- factor(colData(cds)$Cell_type, levels = c("B cells", "T cells", "gd T cells", "NK cells/ILCs", "Eosinophils", "pDCs", "cDCs", 
                                                                    "Macrophages", "Neutrophils", "Stromal cells", "Epithelial cells", "Erythrocytes"))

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

# Mean proportion of replicates
cds_subset <- cds[, !colData(cds)$Cell_type %in% c("Erythrocytes")]

n_cells <- as.data.frame(table(Cell_type = colData(cds_subset)$Cell_type, Sample = colData(cds_subset)$Sample_gelpool))

proportion <- n_cells %>%
  dplyr::group_by(Sample) %>%
  dplyr::mutate(Proportion = Freq / sum(Freq)) %>%
  dplyr::ungroup()

proportion$Condition <- ifelse(grepl("^C12D7", proportion$Sample), "C12D7",
                               ifelse(grepl("^C18D7", proportion$Sample), "C18D7",
                                      ifelse(grepl("^C12D14", proportion$Sample), "C12D14", "C18D14")))
proportion$Condition <- factor(proportion$Condition, levels = c("C12D7", "C18D7", "C12D14", "C18D14"))

proportion_summary <- proportion %>%
  dplyr::group_by(Condition, Cell_type) %>%
  dplyr::summarise(Mean = mean(Proportion, na.rm = TRUE), SEM = sd(Proportion, na.rm = TRUE) / sqrt(dplyr::n()), .groups = "drop") %>%
  mutate(Mean_percent = Mean * 100, SEM_percent = SEM * 100)

# Stacked bar plot with aggregated proportions
ggplot(proportion_summary, aes(x = Condition, y = Mean, fill = Cell_type)) +
  geom_bar(stat = "identity", position = "fill") +
  theme_minimal() +
  theme(text = element_text(size = 16), axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = celltype_colors) 

# Mean ± SEM across samples
ggplot(proportion_summary, aes(x = Condition, y = Mean, fill = Cell_type)) +
  geom_col(position = position_dodge(0.9)) +
  geom_point(data = proportion, aes(x = Condition, y = Proportion, group = Cell_type), position = position_dodge(width = 0.9), inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = pmax(0, Mean-SEM), ymax = Mean+SEM), position = position_dodge(0.9), width = 0.2) +
  theme_minimal() +
  theme(text = element_text(size = 16), axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = celltype_colors)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Save CDS 
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
saveRDS(cds,"/Analysis/cds_annotated.RDS")


