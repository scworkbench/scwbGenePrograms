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
    stopifnot(identical(result$outputs,expected))
    if(name=='winner_cell_sets') stopifnot(identical(
      unclass(result$run$operation_pack_registry_requests[[1L]]$family),
      unclass(getFromNamespace('.wb_operation_pack_cell_set_family_normalize','scworkbench')(
        f$bundle,reference$expected[[name]]$cell_set_family))))
  }
  TRUE
}
