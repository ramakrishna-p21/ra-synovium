# R/qc_filtering.R
suppressPackageStartupMessages({
  library(dplyr)
  library(rlang)
  library(Seurat)
})

#' Apply QC filters to Seurat object based on qc_params
#' Returns a list with filtered object + audit table of removals.
apply_qc_filters <- function(seu, qc_params) {
  stopifnot(inherits(seu, "Seurat"))
  stopifnot(is.list(qc_params))

  required_cols <- c("donor_id", "ct_std", "ct_qc", "nCount_RNA", "nFeature_RNA", "percent.mt")
  md <- seu[[]]
  missing <- setdiff(required_cols, colnames(md))
  if (length(missing) > 0) {
    stop("Seurat metadata missing required QC columns: ", paste(missing, collapse = ", "))
  }

  # Build keep mask (explicit, readable, audit-friendly)
  keep <- rep(TRUE, nrow(md))

  keep <- keep & (md$nFeature_RNA >= qc_params$min_features)
  keep <- keep & (md$nCount_RNA   >= qc_params$min_counts)

  if (!is.null(qc_params$max_features)) {
    keep <- keep & (md$nFeature_RNA <= qc_params$max_features)
  }
  if (!is.null(qc_params$max_counts)) {
    keep <- keep & (md$nCount_RNA <= qc_params$max_counts)
  }
  if (!is.null(qc_params$max_percent_mt)) {
    keep <- keep & (md$percent.mt <= qc_params$max_percent_mt)
  }

  md2 <- md %>%
    mutate(
      qc_keep = keep,
      qc_fail_low_features = .data$nFeature_RNA < qc_params$min_features,
      qc_fail_low_counts   = .data$nCount_RNA   < qc_params$min_counts,
      qc_fail_high_features = if (!is.null(qc_params$max_features)) .data$nFeature_RNA > qc_params$max_features else FALSE,
      qc_fail_high_counts   = if (!is.null(qc_params$max_counts)) .data$nCount_RNA   > qc_params$max_counts else FALSE,
      qc_fail_high_mt       = if (!is.null(qc_params$max_percent_mt)) .data$percent.mt > qc_params$max_percent_mt else FALSE
    )

  # Audit table: per donor x ct_std (full resolution) and per donor x ct_qc
  summarise_fail <- function(df, group_vars) {
    df %>%
      group_by(across(all_of(group_vars))) %>%
      summarise(
        n_total = n(),
        n_keep = sum(.data$qc_keep),
        n_removed = sum(!.data$qc_keep),

        # failure reasons (not mutually exclusive)
        n_fail_low_features = sum(.data$qc_fail_low_features),
        n_fail_low_counts   = sum(.data$qc_fail_low_counts),
        n_fail_high_features = sum(.data$qc_fail_high_features),
        n_fail_high_counts   = sum(.data$qc_fail_high_counts),
        n_fail_high_mt       = sum(.data$qc_fail_high_mt),

        .groups = "drop"
      )
  }

  overall <- summarise_fail(md2, character()) %>%
    mutate(scope = "overall") %>%
    select("scope", everything())

  by_donor <- summarise_fail(md2, c("donor_id")) %>%
    mutate(scope = "by_donor") %>%
    select("scope", everything())

  by_donor_ctqc <- summarise_fail(md2, c("donor_id", "ct_qc")) %>%
    mutate(scope = "by_donor_ct_qc") %>%
    select("scope", everything())

  by_donor_ctstd <- summarise_fail(md2, c("donor_id", "ct_std")) %>%
    mutate(scope = "by_donor_ct_std") %>%
    select("scope", everything())

  audit <- bind_rows(overall, by_donor, by_donor_ctqc, by_donor_ctstd)

  # Filter object
  cells_keep <- rownames(md)[keep]
  seu_filt <- subset(seu, cells = cells_keep)

  # carry qc_keep into filtered object for completeness (all TRUE)
  seu_filt$qc_keep <- TRUE

  list(seurat_qc = seu_filt, qc_audit = audit)
}
