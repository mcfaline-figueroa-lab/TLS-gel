cc.genes = readRDS("~/Documents/GitHub/sci-Plex-SHP2/helper_functions/cc.genes.RDS")

cc.genes.mouse <- list(
  s.genes  = paste0(
    toupper(substr(cc.genes$s.genes, 1, 1)),
    tolower(substr(cc.genes$s.genes, 2, nchar(cc.genes$s.genes)))),
  g2m.genes = paste0(
    toupper(substr(cc.genes$g2m.genes, 1, 1)),
    tolower(substr(cc.genes$g2m.genes, 2, nchar(cc.genes$g2m.genes))))
)

saveRDS(cc.genes.mouse, file = "~/Documents/R functions/cc.genes.mouse.RDS")