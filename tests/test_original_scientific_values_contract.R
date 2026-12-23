test_geneprogram_original_twelve_scientific_values_contract <- function() {
  reference <- readRDS(file.path(test_dir, 'fixtures', 'current_scientific_values.rds'))
  f <- geneprogram_fixture(); on.exit(wb_close_bundle(f$bundle), add=TRUE)
  for(name in names(reference$cases)) {
    case <- reference$cases[[name]]
    inputs <- case$inputs
    if('matrix' %in% names(inputs)) inputs$matrix <- f$matrix
    if('space' %in% names(inputs)) inputs$space <- f$space
    result <- geneprogram_execute(f,name,inputs,case$params)
    expected <- reference$expected[[name]][names(result$outputs)]
    # The frozen oracle predates the move of provenance into bindings.
    # Adapt only its schema. Keep every scientific value and type exact.
    if (name %in% c("cell_vector_family_graph_smooth", "cell_vector_winners")) {
      key <- if (name == "cell_vector_winners") "winners" else "smoothing_summary"
      meta <- expected[[key]]$meta
      meta[c("source_score_artifact_id", "source_signal_artifact_id",
        "source_run_id", "source_snapshot_id")] <- NULL
      meta$scworkbench_version <- as.character(utils::packageVersion("scworkbench"))
      expected[[key]]$meta <- meta
    }
    if (name == "winner_cell_sets") {
      manifest <- expected$manifest
      removed <- c("source_winner_artifact_id", "source_score_artifact_id",
        "source_run_id", "source_snapshot_id")
      manifest$meta[removed] <- NULL
      manifest$table[removed] <- NULL
      cols <- manifest$table_storage$columns
      keep <- !cols$names %in% removed
      manifest$table_storage$columns <- lapply(cols, function(x) x[keep])
      expected$manifest <- manifest
    }
    if (name == "cell_vector_family_reduce") {
      # The frozen table holds exact doubles. Its companion vectors predate
      # round-trip serialization and rounded some of these same values.
      frozen <- expected$decision_table$table
      for (key in c("top_score", "runner_up_score", "score_margin")) {
        prior <- expected[[key]]$value
        exact <- frozen[[key]]
        stopifnot(identical(expected[[key]]$cell_id, frozen$cell_id),
          identical(prior, as.character(exact)),
          identical(as.numeric(result$outputs[[key]]$value), exact))
        changed <- as.numeric(prior) != exact
        expected[[key]]$value[changed] <- sprintf("%.17g", exact[changed])
      }
    }
    # The frozen tables use the older physical storage declaration. Adapt
    # only the format tag, retaining all original values and column types.
    for (key in names(expected)) {
      if (identical(expected[[key]]$kind, "obs_table")) {
        stopifnot(identical(expected[[key]]$table_storage$format,
                            "scworkbench.table.typed-json.v1"))
        expected[[key]]$table_storage$metadata_codec <- "r_v1"
        expected[[key]]$table_storage$format <-
          scworkbench::wb_prim_obs_table(expected[[key]]$table)$table_storage$format
      }
    }
    stopifnot(identical(result$outputs,expected))
    if(name=='winner_cell_sets') stopifnot(identical(
      unclass(result$run$operation_pack_registry_requests[[1L]]$family),
      unclass(getFromNamespace('.wb_operation_pack_cell_set_family_normalize','scworkbench')(
        f$bundle,reference$expected[[name]]$cell_set_family))))
  }
  TRUE
}
