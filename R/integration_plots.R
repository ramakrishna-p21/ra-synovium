# R/integration_plots.R
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

plot_umap_integrated <- function(seu, group_by, out_path, label = FALSE) {
  p <- DimPlot(seu, reduction = "umap", group.by = group_by, label = label) +
    ggtitle(paste0("Integrated UMAP colored by ", group_by)) +
    theme_bw()

  ggsave(out_path, p, width = 10, height = 7, dpi = 200)
  out_path
}
