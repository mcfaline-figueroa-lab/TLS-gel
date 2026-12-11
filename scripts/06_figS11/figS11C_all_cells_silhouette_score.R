library(monocle3)
library(dplyr)
library(ggplot2)
library(cluster) 

cds <- readRDS("/Analysis/cds.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Silhouette score
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
aligned_PCA <- reducedDim(cds, "Aligned")
col_data_sil <- as.data.frame(aligned_PCA)
col_data_sil$Cluster <- colData(cds)$Cluster

dist.matrix <- dist(x = col_data_sil[,1:35])
sil <- cluster::silhouette(x = as.numeric(x = as.factor(x = col_data_sil$Cluster)), dist = dist.matrix)
col_data_sil$sil <- sil[,3]

# Mean score
mean_silhouette_score <- mean(col_data_sil$sil)

# Summary by cluster
sil_df <- as.data.frame(sil[, 1:3])
colnames(sil_df) <- c("Cluster", "neighbor", "sil_width")

sil_summary <- sil_df %>%
  dplyr::group_by(Cluster) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_silhouette = mean(sil_width),
    median_silhouette = median(sil_width),
    percent_negative = mean(sil_width < 0) * 100) %>%
  arrange(mean_silhouette)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cluster_colors <- c("#FB9E45", "#F34B50", "#FBB875", "#FF7F00", "#FFD3A8", "#8DBB8F", "#B92E34", "#F99194", "#A7CFEA", "#8659A9","#666666", "#BFA4D2", "#C9AE70", "#F2B2CD", "#E878A6", "#FFF044", "#659CC2")

col_data_sil %>%
  mutate(barcode = rownames(.)) %>%
  arrange(Cluster,-sil) %>%
  mutate(barcode = factor(barcode, levels = barcode)) %>%
  ggplot() +
  geom_col(aes(barcode, sil, fill = Cluster), width = 1, show.legend = TRUE) +
  geom_hline(yintercept = mean_silhouette_score, color = 'red', linetype = 'dashed') +
  annotate(geom = "text", x = 100, y = -0.25, size = 2,
           label = paste0("mean = ",round(mean_silhouette_score, 3))) +
  scale_x_discrete(name = 'Cells') +
  scale_y_continuous(name = 'Silhouette score') +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()) +
  scale_fill_manual(values = cluster_colors)

