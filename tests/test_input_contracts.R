test_geneprogram_input_declarations <- function() {
  manifest <- jsonlite::read_json(system.file("scworkbench", "operation-pack.json",
    package = "scwbGenePrograms"))
  slot <- function(name, key) {
    op <- Filter(function(x) x$name == name, manifest$operations)[[1L]]
    Filter(function(x) x$name == key, op$inputs)[[1L]]
  }
  for (op in c("addmodulescore", "ucell", "fixed_feature_mean"))
    stopifnot(identical(slot(op, "matrix")$matrix_contract, list(layers = "any")))
  stopifnot(identical(slot("pathway_enrich", "feature_table")$column_parameters,
    list("feature_col", "p_adj_col", "lfc_col")))
  for (op in c("pathway_enrich", "feature_set_overlap_qc"))
    stopifnot(is.null(slot(op, "matrix")$matrix_contract))
  TRUE
}

test_geneprogram_continuous_scores <- function() {
  f <- geneprogram_fixture(); on.exit(wb_close_bundle(f$bundle))
  wb_attach_matrix(f$bundle, "signal", Matrix::Matrix(f$values / 2, sparse = TRUE),
    layer = "continuous", feature_type = "feature")
  inputs <- list(matrix = list(kind = "matrix", matrix_id = "signal"))
  features <- list(A = f$features[1:2], B = f$features[3:4])
  module <- geneprogram_execute(f, "addmodulescore", inputs,
    list(features = features, pool = f$features, nbin = 4L, ctrl = 2L, seed = 7L))
  stopifnot(all(is.finite(geneprogram_output(module, "module_scores")$value)))
  if (requireNamespace("UCell", quietly = TRUE)) {
    ranked <- geneprogram_execute(f, "ucell", inputs,
      list(features = features, max_rank = 100L, parallel_backend = "serial"))
    stopifnot(all(is.finite(geneprogram_output(ranked, "signature_scores")$value)))
  }
  TRUE
}

test_geneprogram_pathway_custom_columns <- function() {
  f <- geneprogram_fixture(); on.exit(wb_close_bundle(f$bundle))
  enrich <- function(table) {
    result <- geneprogram_execute(f, "pathway_enrich",
      list(matrix = f$matrix, feature_table = wb_prim_feature_table(table)),
      list(namespace = "programs", feature_col = "symbol", p_adj_col = "q",
        lfc_col = "effect", direction = "up", min_set_size = 1L))
    geneprogram_output(result, "pathways")$table$query_size
  }
  ids <- data.frame(feature_id = f$features[1:4], symbol = f$features[c(1, 2, 3, 3)])
  stopifnot(identical(as.numeric(enrich(ids)), c(3, 3)),
    identical(as.numeric(enrich(transform(ids, q = c(.01, .8, .01, .01),
      effect = c(1, 1, -1, -1)))), c(1, 1)))
  TRUE
}
