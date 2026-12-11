library(monocle3)
library(dplyr)
library(ggplot2)
library(grid)

cds_m <- readRDS("/Analysis/cds_myeloid.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Expression of genes
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Keep clusters of interest
cds_subset <- cds_m[, !colData(cds_m)$Cluster %in% c("5", "7")]

# Define genes of interest
genes = c("Ifnb1")

gene_id = rownames(rowData(cds_subset))[rowData(cds_subset)$gene_short_name == genes]
expr = as.numeric(normalized_counts(cds_subset)[gene_id, ])
df = data.frame(gene = genes,
                expression = log10(expr + 1),
                Cluster = colData(cds_subset)$Cluster,
                Condition = colData(cds_subset)$Condition)
avg_df = aggregate(expression ~ gene + Cluster + Condition, data = df, FUN = mean)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
ggplot(avg_df, aes(x = Condition, y = Cluster, fill = expression)) +
  geom_tile() +
  facet_wrap(~ gene, ncol = length(genes)) +
  theme_classic() +
  labs(x = "Condition", y = "Cluster", fill = "log10 (Expression + 1)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_gradient(low = "white", high = "black")
