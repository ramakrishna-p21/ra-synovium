# R/qc_plots.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(rlang)
})

#' Save QC violin plots stratified by donor and ct_qc
#' @param seu Seurat object with donor_id, ct_qc, nCount_RNA, nFeature_RNA, percent.mt
#' @param out_dir figures directory
#' @param tag string appended to filenames (e.g., "pre", "post")
#' @return named character vector of file paths
plot_qc_violins <- function(seu, out_dir, tag = "pre") {
  md <- seu[[]]
  required <- c("donor_id", "ct_qc", "nCount_RNA", "nFeature_RNA", "percent.mt")
  missing <- setdiff(required, colnames(md))
  if (length(missing) > 0) stop("Missing required columns for plots: ", paste(missing, collapse = ", "))

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  df <- as_tibble(md) %>%
    mutate(
      donor_id = factor(as.character(.data$donor_id)),
      ct_qc = factor(.data$ct_qc, levels = c("Fibroblast", "Myeloid", "Other", "Unknown"))
    )

  make_violin <- function(y, ylab) {
    df_plot <- df %>% mutate(yval = .data[[y]])
    ggplot(df_plot, aes(x = .data$donor_id, y = .data$yval, fill = .data$ct_qc)) +
      geom_violin(scale = "width", trim = TRUE) +
      geom_boxplot(width = 0.12, outlier.size = 0.2, alpha = 0.5) +
      labs(x = "Donor", y = ylab, fill = "ct_qc") +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right"
      )
  }

  p1 <- make_violin("nCount_RNA", "nCount_RNA")
  p2 <- make_violin("nFeature_RNA", "nFeature_RNA")
  p3 <- make_violin("percent.mt", "Percent mitochondrial (percent.mt)")

  f1 <- file.path(out_dir, paste0("qc_violin_nCount_by_donor_", tag, ".png"))
  f2 <- file.path(out_dir, paste0("qc_violin_nFeature_by_donor_", tag, ".png"))
  f3 <- file.path(out_dir, paste0("qc_violin_percent_mt_by_donor_", tag, ".png"))

  ggsave(f1, p1, width = 12, height = 5, dpi = 200)
  ggsave(f2, p2, width = 12, height = 5, dpi = 200)
  ggsave(f3, p3, width = 12, height = 5, dpi = 200)

  c(nCount = f1, nFeature = f2, percent_mt = f3)
}

#' Save QC scatter plot (downsampled) nCount vs nFeature, colored by ct_qc and faceted by donor
#' @param seu Seurat object
#' @param out_dir figures directory
#' @param downsample_n maximum cells to plot
#' @param seed random seed for reproducibility
#' @param tag string appended to filename (e.g., "pre", "post")
#' @return file path
plot_qc_scatter <- function(seu, out_dir, downsample_n = 5000, seed = 1, tag = "pre") {
  md <- seu[[]]
  required <- c("donor_id", "ct_qc", "nCount_RNA", "nFeature_RNA")
  missing <- setdiff(required, colnames(md))
  if (length(missing) > 0) stop("Missing required columns for scatter: ", paste(missing, collapse = ", "))

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  set.seed(seed)
  n <- nrow(md)
  idx <- if (n > downsample_n) sample.int(n, downsample_n) else seq_len(n)

  df <- as_tibble(md[idx, , drop = FALSE]) %>%
    mutate(
      donor_id = factor(as.character(.data$donor_id)),
      ct_qc = factor(.data$ct_qc, levels = c("Fibroblast", "Myeloid", "Other", "Unknown")),
      x_nCount = .data$nCount_RNA,
      y_nFeature = .data$nFeature_RNA
    )

  p <- ggplot(df, aes(x = .data$x_nCount, y = .data$y_nFeature, color = .data$ct_qc)) +
    geom_point(size = 0.35, alpha = 0.6) +
    facet_wrap(vars(.data$donor_id), scales = "free") +
    labs(x = "nCount_RNA", y = "nFeature_RNA", color = "ct_qc") +
    theme_bw() +
    theme(legend.position = "right")

  f <- file.path(out_dir, paste0("qc_scatter_nCount_vs_nFeature_downsampled_", tag, ".png"))
  ggsave(f, p, width = 12, height = 8, dpi = 200)
  f
}
