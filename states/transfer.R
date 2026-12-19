# Refit reference PCA and query anchors separately for each lineage.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
if (sys.nframe() == 0L) source(file.path(here, "common.R"))

pick_labels <- function(scores, key, branch) {
  candidate <- scores
  if (branch == "all") {
    mal <- key$lineage == "malignant"
    p <- rowSums(scores[, mal, drop = FALSE])
    binary <- ifelse(abs(p - 0.5) < 1e-10, "tie", ifelse(p > 0.5, "M", "H"))
    candidate[binary == "H", mal] <- -Inf
    candidate[binary == "M", !mal] <- -Inf
  }
  idx <- max.col(candidate, ties.method = "first")
  ans <- data.frame(cell_id = rownames(scores), key[idx, c("fine", "middle", "coarse")],
                    max_score = scores[cbind(seq_len(nrow(scores)), idx)], row.names = NULL)
  if (branch == "all") {
    ans[binary == "tie", c("fine", "middle", "coarse", "max_score")] <- NA
    ans$binary <- binary
    ans$malignant_score <- p
  }
  ans
}

transfer <- function(branch, ref_file, label_file, query_file, gates_file,
                     panel_file, out, ref_mode = "counts", query_mode = "counts") {
  stopifnot(branch %in% c("all", "malignant", "myeloid"))
  labs <- table_in(label_file, c("cell_id", "lineage", "fine", "middle", "coarse"))
  if (!all(labs$lineage %in% c("malignant", "myeloid", "other")))
    stop("Unexpected reference lineage. Check the reference label mapping")
  gates <- read_gates(gates_file)
  genes <- readLines(panel_file, warn = FALSE)
  stopifnot(!anyDuplicated(genes), length(genes) > 30, all(nzchar(genes)))
  refs <- expression_in(ref_file, ref_mode, labs$cell_id)
  queries <- expression_in(query_file, query_mode, gates$cell_id)
  if (!all(genes %in% intersect(rownames(refs), rownames(queries))))
    stop("Panel contains missing features. Check gene IDs before projection")
  if (length(intersect(colnames(refs), colnames(queries)))) stop("Prefix reference and query IDs separately")
  if (branch != "all") labs <- labs[labs$lineage == branch, ]
  if (branch == "myeloid") labs <- labs[labs$fine != "Ambiguous (TAMs)", ]
  key <- unique(labs[c("fine", "middle", "coarse", "lineage")])
  if (anyDuplicated(key$fine) || nrow(key) < 2) stop("Require one hierarchy per fine label and at least two labels")
  if (branch == "all" && length(unique(key$lineage == "malignant")) != 2)
    stop("All-lineage transfer requires malignant and host labels")
  key <- key[order(key$fine, method = "radix"), ]
  key$code <- paste0("C", seq_len(nrow(key)))
  labels <- setNames(key$code[match(labs$fine, key$fine)], labs$cell_id)

  ref <- rna(refs[genes, labs$cell_id, drop = FALSE])
  if (any(Matrix::colSums(refs[genes, labs$cell_id, drop = FALSE]) <= 0))
    stop("Zero panel expression in reference")
  rm(refs)
  VariableFeatures(ref) <- genes
  ref <- ScaleData(ref, features = genes, verbose = FALSE)
  ref <- RunPCA(ref, features = genes, npcs = 30, seed.use = 201219, verbose = FALSE)
  stopifnot(ncol(Embeddings(ref, "pca")) == 30)
  if (branch == "all") keep <- rep(TRUE, nrow(gates)) else keep <- gates$lineage == branch
  if (!any(keep)) stop("Empty query gate")
  libraries <- unique(gates$library)
  calls <- full <- qc <- list()
  for (i in seq_along(libraries)) {
    cells <- gates$cell_id[keep & gates$library == libraries[i]]
    if (!length(cells)) next
    set.seed(201219L + i)
    x <- queries[genes, cells, drop = FALSE]
    if (any(Matrix::colSums(x) <= 0)) stop("Zero panel expression in query")
    a <- FindTransferAnchors(reference = ref, query = rna(x), normalization.method = "LogNormalize",
                             reduction = "pcaproject", reference.reduction = "pca", features = genes,
                             npcs = 30, dims = 1:30, k.anchor = 5, k.score = 30, nn.method = "annoy",
                             n.trees = 50, verbose = FALSE)
    n <- nrow(a@anchors)
    if (n < 50) stop("Insufficient anchors for k.weight = 50")
    p <- TransferData(anchorset = a, refdata = labels, dims = 1:30,
                      weight.reduction = "pcaproject", k.weight = 50, verbose = FALSE)
    stopifnot(setequal(rownames(p), cells))
    scores <- as.matrix(p[cells, paste0("prediction.score.", key$code), drop = FALSE])
    colnames(scores) <- key$fine
    stopifnot(all(is.finite(scores)), all(scores >= 0), max(abs(rowSums(scores) - 1)) < 1e-5)
    calls[[i]] <- pick_labels(scores, key, branch)
    full[[i]] <- data.frame(cell_id = cells, scores, check.names = FALSE)
    qc[[i]] <- data.frame(library = libraries[i], query = length(cells), reference = ncol(ref),
                          features = nrow(Loadings(ref[["pca"]])), anchors = n, seed = 201219L + i)
  }
  result <- do.call(rbind, calls)
  stopifnot(setequal(result$cell_id, gates$cell_id[keep]), !anyDuplicated(result$cell_id))
  table_out(do.call(rbind, full), paste0(out, ".scores.tsv"))
  table_out(do.call(rbind, qc), paste0(out, ".anchors.tsv"))
  table_out(result, out)
}

if (sys.nframe() == 0L) {
  do.call(transfer, as.list(commandArgs(TRUE)))
  print(sessionInfo())
}
