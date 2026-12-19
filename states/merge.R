# Join by the stable nucleus key. The global projection is corroborative only.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
if (sys.nframe() == 0L) source(file.path(here, "common.R"))

merge_results <- function(calls_file, gates_file, global_file, malignant_file,
                          myeloid_file, programs_file, out) {
  gates <- table_in(gates_file, c("cell_id", "library", "donor", "region", "family", "lineage", "tier"))
  ids <- gates$cell_id
  # Check both coverage and uniqueness before alignment. Never use row order.
  checked <- function(file, expected, columns, key = "cell_id") {
    d <- read.delim(file, check.names = FALSE, colClasses = "character", quote = "",
                    stringsAsFactors = FALSE, na.strings = "")
    if (anyDuplicated(names(d)) || !all(c(key, columns) %in% names(d)) ||
        anyDuplicated(d[[key]]) || !setequal(d[[key]], expected))
      stop("Missing fields, duplicates or mismatched nucleus set in ", file)
    d[match(expected, d[[key]]), , drop = FALSE]
  }
  calls <- checked(calls_file, ids, c("library", "display", "call", "reason"), "id")
  stopifnot(identical(calls$library, gates$library), identical(calls$call, gates$tier))
  mal <- gates$tier %in% c("M_support", "M_possible")
  mye <- gates$tier == "Other_host" & calls$display == "Myeloid"
  stopifnot(all(mal == (gates$lineage == "malignant")), all(mye == (gates$lineage == "myeloid")),
            all((gates$tier == "Unresolved") == (gates$lineage == "undetermined")))
  fields <- c("fine", "middle", "coarse", "max_score")
  atlas <- checked(global_file, ids, c(fields, "binary", "malignant_score"))
  stopifnot(all(atlas$binary %in% c("M", "H", "tie")))
  tumor <- checked(malignant_file, ids[mal], fields)
  myeloid <- checked(myeloid_file, ids[mye], fields)
  scores <- checked(programs_file, ids[mal], c("OPC", "AC", "Hypoxia", "MES", "NPC",
                    "GPC", "NEU", "Stress", "Cilia", "Cycling"))
  # Preserve the full evidence table. Prefix distinct label systems to prevent collisions.
  attach_columns <- function(d, key, omit, prefix) {
    values <- d[match(ids, d[[key]]), setdiff(names(d), omit), drop = FALSE]
    rownames(values) <- NULL
    names(values) <- paste0(prefix, names(values))
    values
  }
  result <- cbind(gates,
                  attach_columns(calls, "id", c("id", "library"), "identity_"),
                  attach_columns(atlas, "cell_id", "cell_id", "atlas_"),
                  attach_columns(tumor, "cell_id", "cell_id", "malignant_"),
                  attach_columns(myeloid, "cell_id", "cell_id", "myeloid_"),
                  attach_columns(scores, "cell_id", "cell_id", "program_"))
  stopifnot(identical(ids, result$cell_id), !anyDuplicated(names(result)))
  table_out(result, out)
}

if (sys.nframe() == 0L) do.call(merge_results, as.list(commandArgs(TRUE)))
