# Run from repository root. Tests only the wrapper using synthetic inputs.
source("preprocess/cna.R")
genes <- unique(unlist(strsplit(unlist(reference_panels), " ", fixed = TRUE)))
cells <- data.frame(cell_id = paste0("mock", 1:11), library = "synthetic",
                    native = 1000, review = c(rep(FALSE, 10), TRUE),
                    candidate = c(rep(c("MY", "EC", "TNK"), each = 3), "MY", "EC"))
x <- matrix(0, length(genes), 11, dimnames = list(genes, cells$cell_id))
x[c("AIF1", "DOCK8"), c(1:3, 10)] <- log1p(20)
x[c("CLDN5", "ERG"), c(4:6, 11)] <- log1p(20)
x[c("CD3D", "TRAC"), 7:9] <- log1p(20)
x[c("MKI67", "TOP2A"), 10] <- log1p(20)
j <- select_references(x, cells)
stopifnot(identical(j$ref, c(cells$candidate[1:9], "-", "-")))

genome <- data.frame(symbol = paste0("Gene", 1:6100),
                     chromosome_name = rep(1:22, length.out = 6100), start_position = 1)
u <- matrix(rep(1:11, each = 6100), 6100, 11, dimnames = list(genome$symbol, j$cell_id))
# Identity functions stand in for both external algorithms.
v <- profile_library(u, j, genome, function(m, ...) m, function(cna, ...) cna)
stopifnot(all(v$MY[1:3, "c1"] == c(-1, 0, 1)), all(v$EC[5, ] == 0),
          all(v$TNK[8, ] == 0), sum(v$n_genes[grepl("_", names(v$n_genes))]) == 6100)
message("Reference selection and profile aggregation passed")
