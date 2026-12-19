# Score matched-control programs jointly on the selected malignant nuclei.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
if (sys.nframe() == 0L) source(file.path(here, "common.R"))

mp_names <- c("MP_2_OPC", "MP_3_CC", "MP_4_AC", "MP_5_Hypoxia", "MP_6_MES",
              "MP_7_NPC", "MP_8_GPC", "MP_9_ExN", "MP_10_Stress1", "MP_13_Cilia",
              "MP_14_NRGN", "MP_15_Stress2")

programs <- function(query_file, gates_file, panel_file, out, query_mode = "counts") {
  gates <- read_gates(gates_file)
  cells <- gates$cell_id[gates$lineage == "malignant"]
  if (!length(cells)) stop("No malignant queries")
  x <- expression_in(query_file, query_mode, gates$cell_id)[, cells, drop = FALSE]
  pool <- rownames(x)[Matrix::rowSums(x) > 0]
  mp <- table_in(panel_file, c("mp", "feature"))
  if (!setequal(mp$mp, mp_names) || anyDuplicated(mp)) stop("Check program names and duplicate features")
  mp$detected <- mp$feature %in% pool
  table_out(mp, paste0(out, ".features.tsv"))
  features <- setNames(lapply(mp_names, function(k) mp$feature[mp$mp == k & mp$detected]), mp_names)
  if (min(lengths(features)) < 20L) stop("Fewer than 20 detected genes in a program")
  if (length(pool) < 24L * 100L) stop("Insufficient detected background")
  obj <- rna(x)
  rm(x)
  obj2 <- AddModuleScore(object = obj, features = features, pool = pool, nbin = 24, ctrl = 100,
                         assay = "RNA", name = "mp", seed = 1L, search = FALSE, slot = "data")
  raw <- obj2[[]][cells, paste0("mp", seq_along(mp_names)), drop = FALSE]
  names(raw) <- mp_names
  stopifnot(identical(rownames(raw), cells), all(is.finite(as.matrix(raw))))
  combined <- with(raw, data.frame(
    OPC = MP_2_OPC, AC = MP_4_AC, Hypoxia = MP_5_Hypoxia, MES = MP_6_MES,
    NPC = MP_7_NPC, GPC = MP_8_GPC, NEU = pmax(MP_9_ExN, MP_14_NRGN),
    Stress = pmax(MP_10_Stress1, MP_15_Stress2), Cilia = MP_13_Cilia, Cycling = MP_3_CC
  ))
  table_out(data.frame(cell_id = cells, raw, combined), out)
}

if (sys.nframe() == 0L) {
  do.call(programs, as.list(commandArgs(TRUE)))
  print(sessionInfo())
}
