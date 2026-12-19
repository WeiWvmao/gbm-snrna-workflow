# Shared input contracts for reference transfer and program scoring.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
options(Seurat.object.assay.version = "v3", future.globals.maxSize = 8 * 1024^3)

table_in <- function(file, required) {
  d <- read.delim(file, colClasses = "character", stringsAsFactors = FALSE,
                  check.names = FALSE, quote = "", na.strings = "")
  if (anyDuplicated(names(d)) || !all(required %in% names(d)))
    stop("Check columns in ", file, ". Required: ", paste(required, collapse = ", "))
  d <- d[required]
  if (anyNA(d) || !nrow(d) || any(vapply(d, function(x) any(x != trimws(x)), logical(1))))
    stop("Blank values, empty file or surrounding whitespace in ", file)
  if ("cell_id" %in% required && anyDuplicated(d$cell_id)) stop("Duplicate cell IDs")
  d
}

table_out <- function(d, path) {
  if (file.exists(path)) stop("Output already exists: ", path)
  write.table(d, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

# Never renormalize an HVG subset. Only complete transcriptomes are accepted.
expression_in <- function(file, mode, cells) {
  x <- readRDS(file)
  stopifnot(inherits(x, "dgCMatrix"), !is.null(rownames(x)), !is.null(colnames(x)))
  for (k in dimnames(x)) stopifnot(!anyNA(k), !anyDuplicated(k), all(nzchar(k)))
  if (!setequal(cells, colnames(x))) stop("Matrix IDs do not match metadata")
  if (any(!is.finite(x@x)) || any(x@x < 0)) stop("Invalid expression values")
  if (mode == "counts") {
    totals <- Matrix::colSums(x)
    if (any(totals <= 0)) stop("Zero RNA count in one or more nuclei")
    x@x <- log1p(x@x * rep(1e4/totals, diff(x@p)))
  } else if (mode == "logCP10K") {
    raw <- x
    raw@x <- expm1(raw@x)
    if (any(abs(Matrix::colSums(raw) - 1e4) > 10)) stop("Expected log1p CP10K")
  } else stop("Use counts or logCP10K")
  x
}

rna <- function(x) {
  obj <- CreateSeuratObject(counts = CreateAssayObject(data = x), assay = "RNA")
  if (!identical(dimnames(obj), dimnames(x))) stop("Seurat changed IDs. Use unique Ensembl IDs")
  obj
}

read_gates <- function(p) table_in(p, c("cell_id", "library", "lineage"))
