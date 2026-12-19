# Single-library helpers. Supply the external infercna and refCorrect2 functions
# explicitly. No network requests, atlas files or patient-specific rules.
reference_panels <- list(
  MY = "PTPRC LRMDA DOCK8 TYROBP AIF1 C1QB FCER1G CSF1R CTSS SPI1",
  EC = "CLDN5 PECAM1 ERG VWF PTPRB FLT1 ABCB1 KDR ESAM CDH5",
  T = "CD3D CD3E TRAC SKAP1 CD247",
  NK = "KLRD1 GNLY NKG7 PRF1 GZMB NCR1",
  MyCore = "LRMDA C1QB CSF1R CTSS SPI1 AIF1",
  Peri = "RGS5 NOTCH3 PDGFRB KCNJ8 ABCC9 CSPG4",
  SMC = "ACTA2 CNN1 MYH11 TAGLN MYL9",
  Fib = "DCN COL1A1 COL1A2 LUM COL3A1 COL6A3",
  OL = "MOG MOBP MAG MBP PLP1 ST18 OPALIN",
  AS = "ADGRV1 SLC1A2 ALDH1L1 AQP4 GJA1 NDRG2",
  OPC = "PCDH15 TNR LHFPL3 PDGFRA VCAN SOX6",
  GP = "SOX2 PTPRZ1 NRCAM DLL3 ASCL1 OLIG2",
  NEU = "SYT1 SNAP25 RBFOX3 MYT1L RBFOX1 NRXN3",
  B = "MS4A1 CD79A CD79B CD19 BANK1 CD22",
  Cycle = "MKI67 TOP2A CENPF CDK1 DIAPH3 ASPM"
)

check_axis <- function(x, cells) {
  stopifnot(all(c("library", "cell_id") %in% names(cells)),
            nrow(cells) > 1L, length(unique(cells$library)) == 1L,
            !anyNA(cells$library), all(nzchar(cells$library)),
            !anyNA(cells$cell_id), all(nzchar(cells$cell_id)),
            !anyDuplicated(cells$cell_id), identical(colnames(x), cells$cell_id),
            !is.null(rownames(x)), !anyDuplicated(rownames(x)),
            !anyNA(rownames(x)), all(nzchar(rownames(x))))
}

# log_cp10k may contain just the panel rows. Normalize using ALL genes first.
select_references <- function(log_cp10k, cells) {
  check_axis(log_cp10k, cells)
  stopifnot(all(c("native", "candidate", "review") %in% names(cells)),
            all(is.finite(cells$native) & cells$native > 0),
            all(cells$candidate %in% c("MY", "EC", "TNK", "-")),
            is.logical(cells$review), !anyNA(cells$review))
  panels <- strsplit(unlist(reference_panels), " ", fixed = TRUE)
  genes <- unique(unlist(panels))
  absent <- setdiff(genes, rownames(log_cp10k))
  if (length(absent)) warning("Missing genes: ", paste(absent, collapse = ", "))
  x <- as.matrix(log_cp10k[intersect(genes, rownames(log_cp10k)), , drop = FALSE])
  stopifnot(all(is.finite(x)), all(x >= 0))
  detected <- sweep(x, 2, log1p(5000 / cells$native), ">=")
  scores <- hits <- matrix(0, nrow(cells), length(panels),
                           dimnames = list(cells$cell_id, names(panels)))
  for (name in names(panels)) {
    use <- intersect(panels[[name]], rownames(x))
    if (length(use) < 2L) stop("Insufficient markers in panel ", name)
    hits[, name] <- colSums(detected[use, , drop = FALSE])
    scores[, name] <- colMeans(x[use, , drop = FALSE]) * (hits[, name] >= 2)
  }
  rivals <- list(MY = c("EC", "T", "NK"), EC = c("MY", "T", "NK"),
                 TNK = c("EC", "MyCore"))
  common <- c("Peri", "SMC", "Fib", "OL", "AS", "OPC", "GP", "NEU", "B")
  scores <- cbind(scores, TNK = pmax(scores[, "T"], scores[, "NK"]))
  ref <- rep("-", nrow(cells))
  for (name in names(rivals)) {
    competing <- apply(scores[, c(common, rivals[[name]]), drop = FALSE], 1, max)
    keep <- cells$candidate == name & !cells$review & hits[, "Cycle"] < 2 &
      scores[, name] > competing
    ref[keep] <- name
  }
  cells$ref <- ref
  cells
}

# upm is a dense, gene-by-nucleus matrix containing the top 6100 genes
# selected AFTER scaling to one million over the entire library gene axis.
profile_library <- function(upm, cells, hg38, infer_fun, correct_fun) {
  check_axis(upm, cells)
  refs <- c("MY", "EC", "TNK")
  stopifnot(is.matrix(upm), nrow(upm) == 6100L, all(is.finite(upm)), all(upm >= 0),
            "ref" %in% names(cells), all(cells$ref %in% c(refs, "-")),
            all(c("symbol", "chromosome_name", "start_position") %in% names(hg38)))
  for (name in refs) {
    if (sum(cells$ref == name) < 3) stop("Need >= 3 reference nuclei in ", name)
  }
  sm <- infer_fun(m = upm, refCells = NULL, window = 100, isLog = FALSE,
                  n = 6000, verbose = TRUE)
  stopifnot(identical(colnames(sm), cells$cell_id), !is.null(rownames(sm)))
  ix <- match(rownames(sm), hg38$symbol)
  # When X or Y is absent the smoothing routine can append row numbers in
  # place of symbols. Drop only those trailing placeholders, never a named gene.
  extra <- which(is.na(ix))
  if (length(extra)) {
    if (length(extra) > 2L || max(extra) != nrow(sm) ||
        min(extra) != nrow(sm) - length(extra) + 1L ||
        !all(rownames(sm)[extra] == as.character(extra)) ||
        any(rownames(sm)[extra] %in% rownames(upm)))
      stop("Unmapped genes in smoothed profile. Check hg38 symbols.")
    message("Skipping ", length(extra), " trailing placeholder row(s).")
  }
  chr <- as.character(hg38$chromosome_name[ix])
  keep <- !is.na(ix) & chr %in% as.character(1:22)
  sm <- as.matrix(sm[keep, , drop = FALSE])
  chr <- as.integer(chr[keep])
  pos <- hg38$start_position[ix[keep]]
  stopifnot(length(unique(chr)) == 22L, all(is.finite(pos) & pos >= 1),
            all(is.finite(sm)))
  bins <- paste(chr, floor((pos - 1) / 1e7), sep = "_")
  idx <- seq_along(chr)
  blocks <- c(split(idx, bins), split(idx, paste0("c", chr)))
  result <- list(n_genes = lengths(blocks), used = rownames(sm))
  for (name in refs) {
    sel <- cells$ref == name
    y <- correct_fun(cna = sm, noise = 0.1, isLog = TRUE, zero_inflate = FALSE,
                     Selected = cells$cell_id[sel])
    stopifnot(identical(dimnames(y), dimnames(sm)), all(is.finite(y)))
    z <- vapply(blocks, function(j) colMeans(y[j, , drop = FALSE]), numeric(nrow(cells)))
    rownames(z) <- cells$cell_id
    result[[name]] <- sweep(z, 2, colMeans(z[sel, , drop = FALSE]), "-")
  }
  result
}
