# Synthetic score test. A plurality at the fine level need not win its parent.
source("annotation/transfer.R")
key <- data.frame(
  fine = c("A1", "A2", "B1", "M1", "M2", "O"),
  middle = c("A", "A", "B", "Myeloid", "Myeloid", "OPCs"),
  coarse = c("A", "A", "B", "Myeloid", "Myeloid", "OPCs"),
  binary = rep(c("Malignant", "TME"), each = 3), stringsAsFactors = FALSE
)
s <- rbind(c(.30, .25, .40, .05, 0, 0), c(.2, .1, .1, .2, .15, .25),
           c(0, .3, .2, .5, 0, 0), c(.2, .2, .4, .2, 0, 0),
           c(0, 0, 0, 0, 0, 1), c(.35, .35, .30, 0, 0, 0))
dimnames(s) <- list(paste0("q", seq_len(nrow(s))), key$fine)
x <- summarize_scores(s, key, "synthetic")
stopifnot(identical(x$middle, c("A", "Myeloid", "", "", "OPCs", "A")),
          identical(x$fine, c("A1", "M1", "", "", "O", "")),
          x$global_fine[1] == "B1", abs(x$middle_score[1] - .55) < 1e-10,
          x$binary[3] == "Tie", x$m9_margin[4] == 0, x$fine_margin[6] == 0,
          abs(x$host_score[2] - .6) < 1e-10)
bad <- try(summarize_scores(s * 2, key, "synthetic"), silent = TRUE)
stopifnot(inherits(bad, "try-error"))
message("Synthetic hierarchy checks passed")
