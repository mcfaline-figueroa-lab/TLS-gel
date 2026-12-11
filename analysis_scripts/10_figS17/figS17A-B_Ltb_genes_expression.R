library(monocle3)
library(dplyr)
library(ggplot2)
library(grid)

cds <- readRDS("cds_tls_annotated.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Expression of genes
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Keep cell types of interest
cds <- cds[, !colData(cds)$Cell_type %in% c("Epithelial cells", "Erythrocytes")]

# Define genes to plot
genes = c("Ltbr", "Tnfrsf14")
genes = c("Tnfsf14", "Ltb")

plot_list = list()
for (gene in genes) {
  gene_id = rownames(rowData(cds))[rowData(cds)$gene_short_name == gene]
  expr = as.numeric(normalized_counts(cds)[gene_id, ])
  df = data.frame(gene = gene,
                  expression = log10(expr + 1),
                  Cell_type = colData(cds)$Cell_type,
                  Condition = colData(cds)$Condition)
  avg_df = aggregate(expression ~ gene + Cell_type + Condition, data = df, FUN = mean)
  plot_list[[gene]] = avg_df
}

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
plot_df = do.call(rbind, plot_list)
ggplot(plot_df, aes(x = Condition, y = Cell_type, fill = expression)) +
  geom_tile() +
  facet_wrap(~ gene, ncol = length(genes)) +
  theme_classic() +
  labs(x = "Condition", y = "Cell type", fill = "log10 (Expression + 1)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_gradient(low = "white", high = "black")
