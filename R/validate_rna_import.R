# R/validate_rna_import.R

validate_rna_sce <- function(sce, cfg) {
  # Dimensions (expected from your validation)
  if (ncol(sce) != 31547L) stop(sprintf("Expected 31,547 cells; got %s", ncol(sce)), call. = FALSE)
  if (nrow(sce) != 36601L) stop(sprintf("Expected 36,601 genes; got %s", nrow(sce)), call. = FALSE)

  # Donor parsing sanity
  donor_id <- SummarizedExperiment::colData(sce)$donor_id
  if (length(unique(donor_id)) != cfg$n_donors_expected) {
    stop(sprintf("Expected %s donors; got %s",
                 cfg$n_donors_expected, length(unique(donor_id))), call. = FALSE)
  }
  if (!(cfg$oa_donor_id %in% unique(donor_id))) {
    stop(sprintf("OA donor %s not found in donor_id.", cfg$oa_donor_id), call. = FALSE)
  }

  # ct labels must exist (from AnnData)
  cd_names <- colnames(as.data.frame(SummarizedExperiment::colData(sce)))
  if (!("ct" %in% cd_names)) stop("Missing 'ct' in colData (cell type labels).", call. = FALSE)
  if (!("ct_subtype" %in% cd_names)) stop("Missing 'ct_subtype' in colData.", call. = FALSE)

  # Integer-like check on counts (sample a manageable set)
  x <- SummarizedExperiment::assay(sce, "X")
  set.seed(1)
  i <- sample(seq_len(nrow(sce)), size = min(2000, nrow(sce)))
  j <- sample(seq_len(ncol(sce)), size = min(2000, ncol(sce)))
  block <- x[i, j, drop = FALSE]
  block_vals <- as.numeric(block)
  block_vals <- block_vals[is.finite(block_vals)]
  if (length(block_vals) == 0) stop("Counts sampling returned no finite values.", call. = FALSE)
  if (any(abs(block_vals - round(block_vals)) > 1e-8)) {
    stop("Counts are not integer-like in sampled block (expected raw UMI-like counts).", call. = FALSE)
  }

  TRUE
}
