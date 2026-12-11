library(monocle3)
library(dplyr)
library(ggplot2)
library(grid)

cds <- readRDS("/Analysis/cds.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Quality control
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
plot_cells(cds, color_cells_by = "percent.mt", label_cell_groups = FALSE, group_label_size = 4, cell_size = 0.15) +
  theme(legend.position = "right") 

plot_cells(cds, color_cells_by = "log10.n.umi", label_cell_groups = FALSE, group_label_size = 4, cell_size = 0.15) +
  theme(legend.position = "right") 

plot_cells(cds, color_cells_by = "num_genes_expressed", label_cell_groups = FALSE, group_label_size = 4, cell_size = 0.15) +
  theme(legend.position = "right") 

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Annotation
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Top specific markers per cluster
top_genes <- monocle3::top_markers(cds, group_cells_by = "Cluster", reference_cells = 1000, speedglm.maxiter = 100, cores = 1)
top_genes <- top_genes %>%
  filter(fraction_expressing >= 0.1, specificity >= 0.1, marker_test_q_value < 0.05) %>%
  group_by(cell_group) %>%
  arrange(desc(specificity)) 

# Plot top marker expression by cluster
top_genes_names <- top_genes %>% top_n(4, specificity) %>% pull(gene_short_name)
plot_genes_by_group(cds, top_genes_names, group_cells_by = "Cluster", ordering_type = "maximal_on_diag", max.size = 5) +
  ggplot2::scale_color_gradient(low = "white", high = "darkgreen", oob = scales::squish) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14), text = element_text(size = 11), legend.position = "right", legend.key.width = unit(0.5,"line"),legend.key.height = unit(0.5,"line")) +
  coord_flip() +
  guides(fill = guide_legend(override.aes = list(size = 2))) 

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

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Save annotated CDS
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
saveRDS(cds,"cds_annotated.RDS")

