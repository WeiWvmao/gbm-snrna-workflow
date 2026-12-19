# One library at a time. Inputs are gene-by-nucleus sparse count matrices.
# Uses the exported Bioconductor API, including its initialization UMAP.
decontaminate_library <- function(counts_B, raw_droplets, filtered_ids, clusters) {
  for (x in list(counts_B, raw_droplets)) {
    stopifnot(inherits(x, "dgCMatrix"), !is.null(rownames(x)), !is.null(colnames(x)),
              !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)),
              all(is.finite(x@x)), all(x@x >= 0), all(x@x == floor(x@x)))
  }
  ids <- colnames(counts_B)
  stopifnot(identical(rownames(counts_B), rownames(raw_droplets)),
            !anyDuplicated(filtered_ids), all(ids %in% filtered_ids),
            all(filtered_ids %in% colnames(raw_droplets)),
            !anyDuplicated(names(clusters)), setequal(names(clusters), ids),
            !anyNA(clusters), length(unique(clusters)) > 1)
  z <- as.integer(factor(clusters[ids]))
  n <- Matrix::colSums(raw_droplets)
  eligible <- !(colnames(raw_droplets) %in% filtered_ids) & n >= 10 & n <= 80
  if (!any(eligible)) stop("No eligible background droplets")
  background <- raw_droplets[, eligible, drop = FALSE]
  model <- decontX::decontX(
    counts_B, z = z, background = background, maxIter = 500L,
    delta = c(10, 10), estimateDelta = TRUE, convergence = 0.001,
    iterLogLik = 10L, seed = 12345
  )
  iters <- vapply(model$estimates, function(b) as.integer(b$iteration), integer(1))
  if (length(iters) != 1L || anyNA(iters) || any(iters < 1L | iters >= 500L))
    stop("Check decontX iteration limit or package version")
  corrected <- model$decontXcounts
  native <- Matrix::colSums(corrected)
  stopifnot(identical(dimnames(corrected), dimnames(counts_B)),
            all(is.finite(native)), all(native > 0),
            all(native <= Matrix::colSums(counts_B) + 1e-6))
  list(corrected = corrected, native = native, contamination = model$contamination,
       n_empty = sum(eligible), estimates = model$estimates)
}
