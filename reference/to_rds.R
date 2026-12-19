#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
f <- function(x) file.path(args[[1]], x)
stopifnot(!file.exists(f("reference.rds")))
r <- read.delim(f("labels.tsv"), stringsAsFactors = FALSE, quote = "", colClasses = "character")
genes <- readLines(f("genes.txt"), warn = FALSE)
m <- as(readMM(f("reference.mtx")), "CsparseMatrix")
stopifnot(inherits(m, "dgCMatrix"), nrow(m) == length(genes), ncol(m) == nrow(r),
          !anyDuplicated(genes), !anyDuplicated(r$cell_id))
dimnames(m) <- list(genes, r$cell_id)
saveRDS(m, f("reference.rds"), compress = FALSE)
