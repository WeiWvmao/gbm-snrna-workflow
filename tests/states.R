# Entirely simulated data. Only checks bookkeeping and executable interfaces.
source("states/common.R")
source("states/transfer.R")
source("states/programs.R")
source("states/merge.R")
set.seed(892)
wd <- tempfile("synthetic-")
dir.create(wd)
setwd(wd)
synth <- function(prefix, n) {
  mat <- matrix(rpois(3000 * n, 0.45), nrow = 3000)
  for (k in 1:4) {
    ix <- 1:50 + 50 * (k - 1)
    j <- seq(k, n, 4)
    mat[ix, j] <- mat[ix, j] + 2
  }
  dimnames(mat) <- list(paste0("feature", seq_len(nrow(mat))), paste0(prefix, seq_len(n)))
  as(mat, "dgCMatrix")
}
r <- synth("r", 480)
q <- synth("q", 320)
saveRDS(r, "ref.rds")
saveRDS(q, "query.rds")
lin <- c("malignant", "malignant", "myeloid", "myeloid")
table_out(data.frame(cell_id = colnames(r), lineage = lin, fine = letters[1:4],
                     middle = LETTERS[1:4], coarse = lin), "labels.tsv")
gates <- data.frame(cell_id = colnames(q), library = "synthetic", lineage = lin,
                    donor = "donor", region = "core", family = "example",
                    tier = c("M_support", "M_possible", "Other_host", "Other_host"))
gates$lineage[3:4] <- c("other", "undetermined")
gates$tier[3:4] <- c("Glial_host", "Unresolved")
table_out(gates, "gates.tsv")
calls <- data.frame(id = gates$cell_id, library = gates$library, call = gates$tier,
                    display = ifelse(gates$lineage == "myeloid", "Myeloid", "Glia"),
                    reason = "synthetic")
table_out(calls[320:1, ], "calls.tsv")
writeLines(rownames(r)[1:300], "panel.txt")
table_out(data.frame(mp = rep(mp_names, each = 25), feature = rownames(q)[1:300]), "program.tsv")
for (branch in c("all", "malignant", "myeloid")) {
  out <- paste0(branch, ".tsv")
  transfer(branch, "ref.rds", "labels.tsv", "query.rds", "gates.tsv", "panel.txt", out)
  pred <- read.delim(out)
  stopifnot(nrow(pred) == if (branch == "all") 320 else sum(gates$lineage == branch),
            if (branch == "all") all(pred$binary %in% c("M", "H", "tie")) else all(pred$coarse == branch))
}
programs("query.rds", "gates.tsv", "program.tsv", "scores.tsv")
s <- read.delim("scores.tsv")
stopifnot(nrow(s) == 160, all(s$NEU == pmax(s$MP_9_ExN, s$MP_14_NRGN)))
merge_results("calls.tsv", "gates.tsv", "all.tsv", "malignant.tsv", "myeloid.tsv",
              "scores.tsv", "annotation.tsv")
ann <- read.delim("annotation.tsv", na.strings = "")
stopifnot(identical(ann$cell_id, gates$cell_id), identical(ann$identity_call, gates$tier),
          all(is.na(ann$myeloid_fine) == (gates$lineage != "myeloid")),
          all(is.na(ann$program_MES) == (gates$lineage != "malignant")))
setwd(tempdir())
cat("PASS: simulated transfers and program scores\n")
