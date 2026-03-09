# R/qc_tables.R
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  # rlang is used for .data where helpful
  library(rlang)
})

#' Summarize QC metrics by donor (and optionally by a grouping column)
#' @param seu Seurat object with donor_id, nCount_RNA, nFeature_RNA, percent.mt
#' @param group_col optional grouping column (e.g., "ct_qc" or "ct_std")
#' @return tibble summary
qc_summary <- function(seu, group_col = NULL) {
  md <- seu[[]]

  required <- c("donor_id", "nCount_RNA", "nFeature_RNA", "percent.mt")
  missing <- setdiff(required, colnames(md))
  if (length(missing) > 0) stop("Missing required QC columns: ", paste(missing, collapse = ", "))

  if (!is.null(group_col) && !group_col %in% colnames(md)) {
    stop("group_col not found in metadata: ", group_col)
  }

  df <- md %>%
    mutate(
      donor_id = as.character(.data$donor_id),
      percent.mt = as.numeric(.data$percent.mt)
    ) %>%
    as_tibble(rownames = "cell_id") # keep cells as rows if useful

  # Build grouping variables safely
  group_vars <- if (is.null(group_col)) {
    c("donor_id")
  } else {
    c("donor_id", group_col)
  }

  # Use across(all_of(...)) to programmatically group
  out <- df %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      n_cells = n(),
      nCount_median = median(.data$nCount_RNA, na.rm = TRUE),
      nCount_p05 = stats::quantile(.data$nCount_RNA, probs = 0.05, na.rm = TRUE),
      nCount_p95 = stats::quantile(.data$nCount_RNA, probs = 0.95, na.rm = TRUE),

      nFeature_median = median(.data$nFeature_RNA, na.rm = TRUE),
      nFeature_p05 = stats::quantile(.data$nFeature_RNA, probs = 0.05, na.rm = TRUE),
      nFeature_p95 = stats::quantile(.data$nFeature_RNA, probs = 0.95, na.rm = TRUE),

      mt_median = median(.data$percent.mt, na.rm = TRUE),
      mt_p95 = stats::quantile(.data$percent.mt, probs = 0.95, na.rm = TRUE),
      mt_p99 = stats::quantile(.data$percent.mt, probs = 0.99, na.rm = TRUE),

      .groups = "drop"
    )

  # If we added cell_id column for tibble, drop it from the output grouping columns if present
  out
}
