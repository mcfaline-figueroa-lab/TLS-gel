library(monocle3)
library(dplyr)
library(ggplot2)
library(cluster) 

cds_neu <- readRDS("/Analysis/cds_neutrophils.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Silhouette score
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
aligned_PCA <- reducedDim(cds_neu, "Aligned")
col_data_sil <- as.data.frame(aligned_PCA)
col_data_sil$Cluster <- colData(cds_neu)$Cluster

dist.matrix <- dist(x = col_data_sil[,1:35])
sil <- cluster::silhouette(x = as.numeric(x = as.factor(x = col_data_sil$Cluster)), dist = dist.matrix)
col_data_sil$sil <- sil[,3]
mean_silhouette_score <- mean(col_data_sil$sil)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cluster_colors_neutrophils <- c("#FFD1D3", "#FA9498", "#F34B50", "#D92F35", "#A9181D")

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
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  scale_fill_manual(values = cluster_colors_neutrophils)