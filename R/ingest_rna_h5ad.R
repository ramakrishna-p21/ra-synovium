# R/ingest_rna_h5ad.R

parse_donor_id <- function(cell_barcode) {
  sub("_.*$", "", cell_barcode)
}

read_metadata_csv <- function(path) {
  md <- read.csv(path, stringsAsFactors = FALSE)
  names(md) <- tolower(names(md))
  md
}

ingest_rna_h5ad_to_hdf5se <- function(h5ad_path, metadata_csv_path, out_dir) {
  # 1) Read h5ad (HDF5-backed in-memory representation where supported)
  sce <- zellkonverter::readH5AD(h5ad_path, use_hdf5 = TRUE)

  # 2) Basic checks
  stopifnot("X" %in% SummarizedExperiment::assayNames(sce))
  cell_ids <- colnames(sce)
  stopifnot(!is.null(cell_ids))

  # 3) Add donor_id derived from barcode
  donor_id <- parse_donor_id(cell_ids)
  SummarizedExperiment::colData(sce)$donor_id <- donor_id

  # 4) Merge donor-level metadata onto each cell (safe, no reordering)
  md <- read_metadata_csv(metadata_csv_path)
  if (!("donor" %in% names(md))) {
    stop("metadata CSV must contain a 'donor' column (case-insensitive after tolower()).", call. = FALSE)
  }
  md$donor_id <- md$donor

  # match donor metadata rows to each cell’s donor_id
  idx <- match(donor_id, md$donor_id)
  # allow NAs but we will catch later in validation if needed
  md_cell <- md[idx, , drop = FALSE]
  rownames(md_cell) <- cell_ids

  # bind into colData (keeping existing ct / ct_subtype, etc.)
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  cd <- cbind(cd, md_cell[, setdiff(names(md_cell), names(cd)), drop = FALSE])
  SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)

  # 5) Persist as an HDF5-backed SummarizedExperiment directory
  dir.create(dirname(out_dir), showWarnings = FALSE, recursive = TRUE)
  HDF5Array::saveHDF5SummarizedExperiment(sce, dir = out_dir, replace = TRUE)

  out_dir
}
