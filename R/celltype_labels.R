# R/celltype_labels.R
suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(Seurat)
})

#' Standardize ct labels (full granularity) and create collapsed ct_qc for QC plots
#' @param seu Seurat object with metadata column `ct`
#' @param ct_col metadata column name containing raw ct labels
#' @param ct_std_col name for standardized full-resolution labels
#' @param ct_qc_col name for collapsed QC labels
#' @return Seurat object with new meta columns: ct_std, ct_qc
add_celltype_fields <- function(
  seu,
  ct_col = "ct",
  ct_std_col = "ct_std",
  ct_qc_col  = "ct_qc"
) {
  stopifnot(inherits(seu, "Seurat"))
  md <- seu[[]]

  if (!ct_col %in% colnames(md)) {
    stop("Expected metadata column `", ct_col, "` not found in Seurat meta.data.")
  }

  ct_raw <- md[[ct_col]]

  # full-resolution standardization (preserve granularity)
  ct_std <- ct_raw
  # if character, standardize; if factor, coerce to character first
  ct_std <- as.character(ct_std)

  # map known lowercases explicitly
  ct_std <- dplyr::case_when(
    is.na(ct_std) ~ NA_character_,
    ct_std == "fibroblast" ~ "Fibroblast",
    ct_std == "myeloid" ~ "Myeloid",
    TRUE ~ ct_std
  )

  # general cleanup: trim, normalize spacing, keep acronyms like NK
  ct_std <- str_trim(ct_std)
  ct_std <- str_replace_all(ct_std, "\\s+", " ")
  ct_std <- dplyr::case_when(
    is.na(ct_std) ~ NA_character_,
    toupper(ct_std) == "NK" ~ "NK",
    TRUE ~ str_to_title(ct_std)
  )

  # collapsed QC label
  ct_qc <- dplyr::case_when(
    is.na(ct_std) ~ "Unknown",
    ct_std %in% c("Fibroblast", "Myeloid") ~ ct_std,
    TRUE ~ "Other"
  )

  seu[[ct_std_col]] <- ct_std
  seu[[ct_qc_col]]  <- ct_qc

  return(seu)
}
