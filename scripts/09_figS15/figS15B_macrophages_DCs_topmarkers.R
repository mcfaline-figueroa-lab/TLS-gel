library(monocle3)
library(dplyr)
library(ggplot2)
library(grid)

cds_m <- readRDS("/Analysis/cds_myeloid.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Top specific markers per cluster
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
top_genes_m <- top_markers(cds_m, group_cells_by = "Cluster", reference_cells = 1000)
top_genes_m <- top_genes_m %>%
  filter(fraction_expressing >= 0.1, specificity >= 0.1, marker_test_q_value < 0.05) %>%
  group_by(cell_group) %>%
  arrange(desc(cell_group))

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
top_genes_names_m <- top_genes_m %>% top_n(5, specificity) %>% pull(gene_short_name)
plot_genes_by_group(cds_m, top_genes_names_m, group_cells_by = "Cluster", ordering_type = "maximal_on_diag", max.size = 5) +
  ggplot2::scale_color_gradient(low = "white", high = "darkgreen", oob = scales::squish) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14), text = element_text(size = 11), legend.position = "right", legend.key.width = unit(0.5,"line"),legend.key.height = unit(0.5,"line")) +
  coord_flip() +
  guides(fill = guide_legend(override.aes = list(size = 2))) 
ggsave("dotplot_myeloid_cluster_topgenes.pdf", plot = get_last_plot(), width = 10, height = 2.7)
