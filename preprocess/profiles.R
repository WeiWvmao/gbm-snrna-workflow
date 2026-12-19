# Run from the repository root after the full-spectrum transfer and marker audit.
suppressPackageStartupMessages(library(Matrix))
source("preprocess/cna.R")
source("preprocess/dependencies.R")
read_tsv <- function(path) read.delim(path, colClasses = "character", check.names = FALSE,
                                      quote = "", stringsAsFactors = FALSE, na.strings = "")
save_tsv <- function(x, path) {
  if (file.exists(path)) stop("Output already exists: ", path)
  write.table(x, path, quote = FALSE, row.names = FALSE, sep = "\t")
}

run_profiles <- function() {
  options(scipen = 100)
  api <- load_cna()
  genome <- api$hg38
  save_tsv(genome[c("symbol", "chromosome_name", "start_position")], "work/hg38.tsv")
  features <- read_tsv("work/query_genes.tsv")
  review <- read_tsv("work/review.tsv")
  review <- review[c("cell_id","display","candidate","family","status","review")]
  stopifnot(!anyNA(review), !anyDuplicated(review$cell_id),
            all(review$review %in% c("0","1")), all(review$family %in% c("OPC","AS","other")),
            all(review$status %in% c("low","broad")), !anyDuplicated(features$symbol))
  q <- readRDS("work/query.rds")
  stopifnot(inherits(q, "dgCMatrix"), !anyDuplicated(colnames(q)),
            identical(rownames(q), features$gene_id), setequal(review$cell_id, colnames(q)),
            nrow(q) >= 6100L, all(is.finite(q@x)), all(q@x >= 0))
  rownames(q) <- features$symbol
  done <- character()
  for (lib in read_tsv("inputs/libraries.tsv")$library) {
    dest <- function(fn) file.path("work", "libs", lib, fn)
    m <- read_tsv(dest("cells.tsv"))
    stopifnot(all(m$library == lib), !anyDuplicated(m$cell_id), !any(m$cell_id %in% done),
              all(m$cell_id %in% colnames(q)))
    done <- c(done, m$cell_id)
    a <- review[match(m$cell_id, review$cell_id), ]
    m <- cbind(m, a[, -1L, drop = FALSE])
    m$native <- as.numeric(m$native)
    m$review <- m$review == "1"
    if (any((m$candidate == "MY" & m$display != "Myeloid") |
            (m$candidate == "EC" & m$display != "Vascular") |
            (m$candidate == "TNK" & m$display != "Lymphoid"))) stop("Reference/lineage mismatch")
    m$review <- m$review | m$status == "low" | m$display == "Review"
    z <- q[, m$cell_id, drop = FALSE]
    stopifnot(all(abs(colSums(z) - m$native) <= 1e-4 * pmax(m$native, 1)))
    m$native <- as.numeric(colSums(z))
    z@x <- z@x * rep(1e6 / m$native, diff(z@p))
    m <- select_references(log1p(z / 100), m)
    sel <- sort(order(-rowSums(z), method = "radix")[seq_len(6100L)])
    signals <- profile_library(as.matrix(z[sel, , drop = FALSE]), m, genome,
                               api$infercna, api$refCorrect2)
    m$review <- as.integer(m$review)
    save_tsv(m, dest("metadata.tsv"))
    bins <- signals$n_genes
    bins <- bins[grepl("_", names(bins))]
    save_tsv(data.frame(bin = names(bins), n_genes = unname(bins)), dest("windows.tsv"))
    save_tsv(data.frame(symbol = signals$used), dest("used.tsv"))
    for (name in c("MY", "EC", "TNK")) {
      raw <- signals[[name]]
      stopifnot(all(is.finite(raw)),
                max(abs(colMeans(raw[m$ref == name, , drop = FALSE]))) < 1e-8)
      # Keep precision near cutoffs and for all chromosome means.
      disk <- round(raw, 5)
      exact <- abs(raw) < 1e-5 | abs(abs(raw) - .1) < 1e-5 | abs(abs(raw) - .15) < 1e-5
      disk[exact] <- raw[exact]
      chr <- paste0("c", 1:22)
      disk[, chr] <- raw[, chr]
      tab <- data.frame(cell_id = m$cell_id, disk, check.names = FALSE)
      save_tsv(tab, dest(paste0(name, ".tsv")))
    }
    rm(z, signals, tab)
    gc()
  }
  stopifnot(setequal(done, colnames(q)))
}
if (sys.nframe() == 0L) run_profiles()
