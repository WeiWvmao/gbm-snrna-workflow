# Read selected functions from audited local source checkouts, without running
# top-level analyses or examples. Never source untrusted code.
load_cna <- function(infer_dir = "inputs/software/infercna/R",
                     scalop_dir = "inputs/software/scalop/R",
                     care_file = "inputs/software/GBM-CARE-WT/R/GBM-CARE-WT_CNA_utils.R") {
  env <- new.env(parent = globalenv())
  definitions <- function(path, wanted) {
    for (stmt in parse(file = path)) {
      if (!is.call(stmt) || !is.symbol(stmt[[1]]) ||
          !as.character(stmt[[1]]) %in% c("=", "<-") || !is.symbol(stmt[[2]])) next
      key <- as.character(stmt[[2]])
      if (!key %in% wanted) next
      if (!is.call(stmt[[3]]) || !identical(stmt[[3]][[1]], as.name("function")))
        stop("Unexpected definition: ", key)
      eval(stmt, envir = env)
      wanted <- setdiff(wanted, key)
    }
    if (length(wanted)) stop("Missing from ", path, ": ", paste(wanted, collapse = ", "))
  }
  definitions(file.path(scalop_dir, "matrix-ops.R"), c("rowcenter", "colcenter", "has_dim"))
  for (fn in c("logtpm", "unlogtpm")) definitions(file.path(scalop_dir, paste0(fn, ".R")), fn)
  definitions(file.path(infer_dir, "orderGenes.R"), c(".geneMatch", "orderGenes"))
  definitions(file.path(infer_dir, "splitGenes.R"), c(".envmatch", ".envglob", "splitGenes"))
  definitions(file.path(infer_dir, "utils-infercna.R"), c("runMean", "clip"))
  definitions(file.path(infer_dir, "infercna.R"), c(".mostExpressedGenes", "infercna"))
  definitions(file.path(infer_dir, "utils-useGenome.R"), c(".configureGenome", ".parseGenome"))
  definitions(care_file, c(".refcenter2", ".refrange2", "refCorrect2"))
  load(file.path(infer_dir, "sysdata.rda"), envir = env)
  stopifnot(is.data.frame(env$hg38))
  env$.configureGenome(name = "hg38", data = env$hg38)
  env
}
