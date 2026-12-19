# One full-spectrum projection per library, reusing a single GBM-space reference PCA.
# All feature IDs are Ensembl IDs. Input RDS objects contain raw reference counts
# or the retained, unrounded DecontX query counts.
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})
options(Seurat.object.assay.version = "v3", future.globals.maxSize = 8 * 1024^3, warn = 1)

read_table <- function(filename) {
  z <- read.delim(filename, quote = "", check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character", na.strings = character())
  stopifnot(nrow(z) > 0L, !anyNA(z), !anyDuplicated(names(z)))
  z
}

write_table <- function(frame, path) {
  stopifnot(!file.exists(path))
  # Stage beside the destination. The QC file is written last.
  tmp <- tempfile("atlas-", tmpdir = dirname(path))
  on.exit(if (file.exists(tmp)) unlink(tmp))
  con <- if (endsWith(path, ".gz")) gzfile(tmp, "wt", compression = 3L) else file(tmp, "wt")
  tryCatch(write.table(frame, con, sep = "\t", quote = FALSE, row.names = FALSE, na = ""),
           finally = close(con))
  stopifnot(file.rename(tmp, path))
}

rna <- function(x) {
  # x contains log1p CP10K values. The denominator was the whole transcriptome.
  obj <- CreateSeuratObject(counts = CreateAssayObject(data = x), assay = "RNA")
  stopifnot(identical(dimnames(obj), dimnames(x)))
  obj
}

build_reference <- function(dir) {
  path <- function(name) file.path(dir, name)
  stopifnot(!file.exists(path("pca.rds")))
  labels <- read_table(path("labels.tsv"))
  genes <- read_table(path("features.tsv"))$gene_id
  stopifnot(length(genes) == 2000L, !anyDuplicated(genes), !anyDuplicated(labels$cell_id),
            all(labels$lineage %in% c("malignant", "myeloid", "other")),
            all(nzchar(labels$fine)), all(nzchar(labels$middle)), all(nzchar(labels$coarse)))
  labels$binary <- ifelse(labels$lineage == "malignant", "Malignant", "TME")
  x <- project_matrix(path("reference.rds"), genes, labels$cell_id)
  ref <- rna(x)
  rm(x)
  VariableFeatures(ref) <- genes
  ref <- ScaleData(ref, features = genes, verbose = FALSE)
  ref <- RunPCA(ref, features = genes, npcs = 30, seed.use = 201219L, verbose = FALSE)
  stopifnot(identical(colnames(ref), labels$cell_id), setequal(rownames(Loadings(ref[["pca"]])), genes),
            ncol(Embeddings(ref, "pca")) == 30, all(is.finite(Embeddings(ref, "pca"))))
  key <- unique(labels[c("fine", "middle", "coarse", "binary")])
  key <- key[order(key$fine, method = "radix"), , drop = FALSE]
  key$code <- sprintf("L%03d", seq_len(nrow(key)))
  stopifnot(nrow(key) == 99L, !anyDuplicated(key$fine), sum(key$binary == "Malignant") == 28L)
  write_table(key, path("classes.tsv"))
  saveRDS(ref, path("pca.rds"), compress = FALSE)
  audit <- data.frame(nuclei = ncol(ref), features = nrow(ref), pca = ncol(Embeddings(ref, "pca")),
                      seed = 201219L, seurat = as.character(packageVersion("Seurat")),
                      R = R.version.string, bytes = file.size(path("pca.rds")))
  write_table(audit, path("pca_qc.tsv"))
  print(audit)
}

project_matrix <- function(filename, genes, expected) {
  z <- readRDS(filename)
  stopifnot(inherits(z, "dgCMatrix"), !is.null(rownames(z)), !is.null(colnames(z)),
            !anyNA(rownames(z)), !anyNA(colnames(z)), !anyDuplicated(rownames(z)),
            !anyDuplicated(colnames(z)), all(nzchar(rownames(z))), all(nzchar(colnames(z))),
            nrow(z) > length(genes), ncol(z) > 0L, all(is.finite(z@x)), min(z@x) >= 0)
  stopifnot(identical(colnames(z), expected))
  missing <- setdiff(genes, rownames(z))
  if (length(missing)) stop("Missing reference genes in query: ", paste(missing, collapse = ", "))
  totals <- Matrix::colSums(z)
  stopifnot(all(totals > 0))
  x <- z[genes, , drop = FALSE]
  rm(z)
  x <- drop0(x)
  if (any(diff(x@p) == 0L)) stop("Zero panel expression in query. Check the feature axis and QC")
  x@x <- log1p(x@x * rep(1e4 / totals, diff(x@p)))
  x
}

collapse_weights <- function(weights, classes) {
  stopifnot(ncol(weights) == length(classes))
  distinct <- sort(unique(classes), method = "radix")
  z <- matrix(0, nrow(weights), length(distinct), dimnames = list(rownames(weights), distinct))
  for (k in distinct) z[, k] <- rowSums(weights[, classes == k, drop = FALSE])
  stopifnot(max(abs(rowSums(weights) - rowSums(z))) < 1e-8)
  z
}

# Raw full-spectrum weights are retained. A weak side must not be normalized to
# look confident. Tied winners have an empty label and zero margin.
leaders <- function(z, prefix) {
  stopifnot(ncol(z) > 0L, nrow(z) > 0L, all(is.finite(z)), all(z >= 0))
  first <- max.col(z, ties.method = "first")
  ix <- cbind(seq_len(nrow(z)), first)
  top <- z[ix]
  z[ix] <- -Inf
  second <- max.col(z, ties.method = "first")
  next_score <- pmax(0, z[cbind(seq_len(nrow(z)), second)])
  first_label <- colnames(z)[first]
  first_label[top - next_score <= 1e-10] <- ""
  next_label <- colnames(z)[second]
  next_label[next_score <= 0] <- ""
  d <- data.frame(first_label, top, next_label, next_score, gap = top - next_score,
                  row.names = NULL, stringsAsFactors = FALSE)
  names(d) <- paste0(prefix, c("", "_score", "_second", "_second_score", "_margin"))
  d
}

summarize_scores <- function(scores, key, library) {
  stopifnot(identical(colnames(scores), key$fine), !anyDuplicated(key$fine),
            all(is.finite(scores)), all(scores >= 0), max(abs(rowSums(scores) - 1)) < 1e-5)
  m <- key$binary == "Malignant"
  my <- !m & key$middle == "Myeloid"
  stopifnot(any(m), any(my), !anyNA(key$middle))
  p <- rowSums(scores[, m, drop = FALSE])
  host <- rowSums(scores[, !m, drop = FALSE])
  binary <- ifelse(abs(p - host) <= 1e-10, "Tie", ifelse(p > host, "Malignant", "TME"))
  m9 <- collapse_weights(scores[, m, drop = FALSE], key$middle[m])
  h8 <- collapse_weights(scores[, !m, drop = FALSE], key$middle[!m])
  m4 <- collapse_weights(scores[, m, drop = FALSE], key$coarse[m])
  out <- data.frame(cell_id = rownames(scores), library = library, binary = binary,
                    malignant_score = p, host_score = host, binary_margin = abs(p - host),
                    myeloid_score = rowSums(scores[, my, drop = FALSE]), stringsAsFactors = FALSE)
  # Rank aggregated class weights BEFORE choosing a fine label. Each side is
  # retained even if it lost, so a later independent CNA audit can trace conflicts.
  middle <- leaders(m9, "middle")
  hh <- binary == "TME"
  middle[hh, ] <- leaders(h8, "middle")[hh, , drop = FALSE]
  disputed <- binary == "Tie"
  if (any(disputed)) {
    middle[disputed, c("middle", "middle_second")] <- ""
    middle[disputed, c("middle_score","middle_second_score","middle_margin")] <- NA_real_
  }
  allowed <- scores
  for (j in seq_len(ncol(scores))) {
    allowed[binary != key$binary[j] | middle$middle != key$middle[j], j] <- 0
  }
  sub <- leaders(allowed, "fine")
  out <- cbind(out, middle, sub, ambiguous = grepl("Ambiguous", sub$fine, ignore.case = TRUE),
               leaders(m9, "m9"), leaders(m4, "m4"), leaders(h8, "h8"),
               leaders(scores[, my, drop = FALSE], "my"), leaders(scores, "global_fine"))
  stopifnot(!anyDuplicated(names(out)), identical(out$cell_id, rownames(scores)),
            all(out$fine_score <= out$middle_score + 1e-8 | disputed))
  out
}

map_library <- function(ref, labels, key, x, library, index, outdir) {
  stopifnot(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", library), ncol(x) > 30L)
  target <- function(name) file.path(outdir, paste0(library, ".", name))
  stopifnot(!any(file.exists(target(c("qc.tsv", "atlas.tsv.gz", "scores.tsv.gz", "counts.tsv")))))
  genes <- rownames(x)
  lab <- setNames(key$code[match(labels$fine, key$fine)], labels$cell_id)
  stopifnot(identical(colnames(ref), names(lab)), !anyNA(lab),
            identical(rownames(ref), genes), !anyDuplicated(key$code))
  ids <- colnames(x)
  stopifnot(!length(intersect(ids, names(lab))))
  q <- rna(x)
  rm(x)
  invisible(gc())
  seed <- 201219L + index
  set.seed(seed)
  anchors <- FindTransferAnchors(reference = ref, query = q, normalization.method = "LogNormalize",
                                 reduction = "pcaproject", reference.reduction = "pca",
                                 features = genes, npcs = 30, dims = 1:30, k.anchor = 5,
                                 k.score = 30, nn.method = "annoy", n.trees = 50, verbose = FALSE)
  n <- nrow(anchors@anchors)
  if (n < 50L) stop("Insufficient anchors for k.weight = 50")
  pred <- TransferData(anchorset = anchors, refdata = lab, dims = 1:30,
                       weight.reduction = "pcaproject", k.weight = 50, verbose = FALSE)
  stopifnot(setequal(rownames(pred), ids), !anyDuplicated(rownames(pred)))
  scores <- as.matrix(pred[ids, paste0("prediction.score.", key$code), drop = FALSE])
  colnames(scores) <- key$fine
  result <- summarize_scores(scores, key, library)
  stopifnot(identical(result$cell_id, ids), !anyDuplicated(result$cell_id),
            nrow(scores) == nrow(result), ncol(scores) == 99L)
  qc <- data.frame(library = library, query_n = nrow(scores), ref_n = ncol(ref),
                   features = length(genes), fine_classes = ncol(scores), anchors = n, seed = seed,
                   min_sum = min(rowSums(scores)), max_sum = max(rowSums(scores)),
                   n_malignant = sum(result$binary == "Malignant"), n_tme = sum(result$binary == "TME"),
                   n_ties = sum(result$binary == "Tie"), n_middle_blank = sum(!nzchar(result$middle)),
                   n_fine_blank = sum(!nzchar(result$fine)), n_ambiguous = sum(result$ambiguous),
                   median_binary_margin = median(result$binary_margin),
                   median_middle_margin = median(result$middle_margin, na.rm = TRUE),
                   median_fine_margin = median(result$fine_margin),
                   seurat = as.character(packageVersion("Seurat")))
  counts <- aggregate(list(n = rep(1L, nrow(result))), result[c("library","binary","middle","fine")], sum)
  stopifnot(sum(counts$n) == nrow(result))
  write_table(data.frame(cell_id = ids, scores, check.names = FALSE), target("scores.tsv.gz"))
  write_table(result, target("atlas.tsv.gz"))
  write_table(counts, target("counts.tsv"))
  write_table(qc, target("qc.tsv"))
  print(qc)
}

transfer <- function(root) {
  directory <- file.path(root, "ref")
  out <- file.path(root, "annotation", "atlas")
  stopifnot(dir.create(out, recursive = TRUE))
  build_reference(directory)
  labels <- read_table(file.path(directory, "labels.tsv"))
  key <- read_table(file.path(directory, "classes.tsv"))
  ref <- readRDS(file.path(directory, "pca.rds"))
  cells <- read_table(file.path(root, "cells.tsv"))
  stopifnot(!anyDuplicated(cells$cell_id), all(nzchar(cells$library)))
  q <- project_matrix(file.path(root, "query.rds"), rownames(ref), cells$cell_id)
  libs <- unique(cells$library)
  for (i in seq_along(libs)) {
    query <- q[, cells$library == libs[i], drop = FALSE]
    map_library(ref, labels, key, query, libs[i], i, out)
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) == 1L)
  transfer(args[1])
}
