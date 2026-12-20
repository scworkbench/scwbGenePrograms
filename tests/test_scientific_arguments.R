test_geneprogram_scientific_arguments <- function() {
  geneprogram_activate_pack()
  root <- tempfile("scientific-")
  b <- wb_init_bundle(root)
  on.exit({try(wb_close_bundle(b),silent=TRUE);unlink(root,recursive=TRUE)})
  ids <- paste0("cell",1:12)
  genes <- c("g3","g1","g2")
  x <- matrix(as.double(1:36),3,dimnames=list(genes,ids))
  wb_define_cells(b,ids)
  wb_attach_matrix(b,"RNA",Matrix::Matrix(x,sparse=TRUE))
  op <- "scwbgeneprograms::fixed_feature_mean"
  contract <- wb_op_interface(op)$scientific_arguments$features
  stopifnot(contract$role=="feature_groups",length(contract$forms)==2L)
  before <- wb_feature_sets(b,matrix_id="RNA")
  run <- function(value) wb_session_run_op(wb_session_new(),b,op,
    inputs=list(matrix="RNA",features=value,chunk_size=4L))
  for (bad in list(c("g1","g1"),list(g1=""),list(A="g1",A="g2"),list("g1","g2"))) {
    stopifnot(inherits(try(run(bad),silent=TRUE),"try-error"))
  }
  expected <- list(c("g2","g1","outside"),list(B=c("g2","g1","outside"),A="g3"))
  runs <- character()
  for (value in expected) {
    r <- run(value)
    rec <- r$run$inputs$scientific_arguments$features
    stopifnot(rec$origin=="manual",rec$universe$count==3L,
      identical(unlist(rec$groups[[1]]$matched), c("g2","g1")),
      identical(unlist(rec$groups[[1]]$missing),"outside"))
    wb_session_promote_current(b,r$session,outputs=c("scores","membership"))
    runs <- c(runs,r$run$run_id)
    wb_session_discard(r$session)
  }
  wb_close_bundle(b)
  b <- wb_open_bundle(root,read_only=TRUE)
  saved <- lapply(runs,function(id)
    wb_prov_run_details(b,id)$run$inputs$scientific_arguments$features)
  stopifnot(identical(before,wb_feature_sets(b,matrix_id="RNA")),
    saved[[1]]$role=="feature_selection",saved[[2]]$role=="feature_groups",
    identical(names(saved[[2]]$groups),c("B","A")),
    identical(unlist(saved[[1]]$groups[[1]]$requested),expected[[1]]),
    identical(unlist(saved[[2]]$groups$B$requested),expected[[2]]$B),
    identical(unlist(saved[[2]]$groups$A$matched),"g3"),
    identical(saved[[1]]$universe,saved[[2]]$universe),
    nchar(saved[[1]]$universe$ordered_ids_sha256)==64L,
    saved[[1]]$matrix_id=="RNA",saved[[1]]$origin=="manual",
    nzchar(saved[[1]]$author))
  TRUE
}
