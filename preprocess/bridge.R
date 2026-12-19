# Called by run.py with a private temporary directory. Little-endian CSR from
# Python is a CSC matrix after transpose, so no dense copy is needed.
suppressPackageStartupMessages(library(Matrix))
argv <- commandArgs(trailingOnly = TRUE)
stopifnot(length(argv) == 3L)
task <- argv[1]
tmp <- argv[2]
destination <- argv[3]
read_tsv <- function(path) read.delim(path, colClasses = "character", quote = "",
                                       na.strings = character(), check.names = FALSE)
file_at <- function(name) file.path(tmp, name)
if (task == "fit") {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  source(file.path(dirname(script), "decontaminate.R"))
  genes <- readLines(file_at("genes"), warn = FALSE)
  cells <- read_tsv(file_at("pre.tsv"))
  get_matrix <- function(prefix, ids) {
    read_int <- function(suffix) {
      f <- file_at(paste0(prefix, suffix))
      readBin(f, integer(), n = file.size(f) / 4, size = 4L, endian = "little")
    }
    new("dgCMatrix", i = read_int(".i"), p = read_int(".p"),
        x = as.numeric(read_int(".x")), Dim = c(length(genes), length(ids)),
        Dimnames = list(genes, ids))
  }
  counts <- get_matrix("B", cells$cell_id)
  raw <- get_matrix("raw", readLines(file_at("raw.ids"), warn = FALSE))
  filtered <- readLines(file_at("filtered.ids"), warn = FALSE)
  clusters <- setNames(as.integer(cells$cluster), cells$cell_id)
  dx <- decontaminate_library(counts, raw, filtered, clusters)
  mat <- as(dx$corrected, "dgCMatrix")
  writeBin(mat@x, file_at("native.x"), size = 8L, endian = "little")
  writeBin(mat@i, file_at("native.i"), size = 4L, endian = "little")
  writeBin(mat@p, file_at("native.p"), size = 4L, endian = "little")
  saveRDS(mat[, cells$keep == "1", drop = FALSE], destination, compress = FALSE)
  message("Background droplets: ", dx$n_empty)
} else if (task == "combine") {
  cells <- read_tsv(file.path(destination, "cells.tsv"))
  genes <- read_tsv(file.path(destination, "query_genes.tsv"))
  parts <- lapply(unique(cells$library), function(lib) {
    x <- readRDS(file_at(paste0(lib, ".rds")))
    stopifnot(identical(rownames(x), genes$gene_id),
              identical(colnames(x), cells$cell_id[cells$library == lib]))
    x
  })
  sizes <- vapply(parts, function(x) as.double(length(x@x)), numeric(1))
  if (sum(sizes) > .Machine$integer.max) stop("Too many nonzeros for a dgCMatrix")
  x <- as(do.call(cbind, parts), "dgCMatrix")
  stopifnot(identical(colnames(x), cells$cell_id), identical(rownames(x), genes$gene_id))
  saveRDS(x, file.path(destination, "query.rds"), compress = FALSE)
} else stop("Unknown bridge task")
