# Direct callback checks preserve the original undefined runner-up/margin and
# threshold policy; the public case separately exercises current admission.
.gp_single_key_outputs <- function(signal, ...) {
  params <- modifyList(list(rule = "argmax", unknown_label = "unknown",
    ties = "unknown", tie_tol = 1e-8), list(...))
  out <- list()
  getFromNamespace(".run_family_reduce", "scwbGenePrograms")(
    list(signal = function() signal),
    list(write_terminal_primitive = function(name, value, ...) out[[name]] <<- value),
    params, list(effective_cells = c("c3", "c1", "c2")))
  stopifnot(identical(names(out), c("label", "top_score", "runner_up_score",
    "score_margin", "abstain_reason", "decision_table", "label_summary")))
  out
}

test_geneprogram_single_key_reduce_values_contract <- function() {
  signal <- scworkbench::wb_prim_cell_vector_family(c("A", "A", "B", "B"),
    c("c3", "c1", "c2", "c3"), c(1, NA_real_, 3, 4))
  out <- .gp_single_key_outputs(signal, signal_keys = "B")
  cells <- c("c2", "c3")
  expected <- data.frame(cell_id = cells, label = c("B", "B"),
    top_score = c(3, 4), runner_up_score = c(NA_real_, NA_real_),
    score_margin = c(NA_real_, NA_real_), abstain_reason = c("none", "none"),
    stringsAsFactors = FALSE)
  stopifnot(identical(out$decision_table$table, expected),
    identical(out$label, scworkbench::wb_prim_cell_vector(
      stats::setNames(c("B", "B"), cells), "categorical")),
    identical(out$top_score, scworkbench::wb_prim_cell_vector(
      stats::setNames(c(3, 4), cells), "continuous")),
    identical(out$runner_up_score, scworkbench::wb_prim_cell_vector(
      stats::setNames(c(NA_real_, NA_real_), cells), "continuous")),
    identical(out$score_margin, out$runner_up_score),
    identical(out$abstain_reason, scworkbench::wb_prim_cell_vector(
      stats::setNames(c("none", "none"), cells), "categorical")))
  summary <- out$label_summary$table
  stopifnot(identical(summary$label, "B"), identical(summary$n_cells, 2L),
    identical(summary$pct_cells, 1), identical(summary$mean_top_score, 3.5),
    is.nan(summary$mean_margin), identical(summary$n_abstained, 0L))
  # Sole-key input and a one-cell/one-key input use the same scientific rule.
  sole <- scworkbench::wb_prim_cell_vector_family(c("B", "B"), cells, c(3, 4))
  stopifnot(identical(.gp_single_key_outputs(sole), out),
    identical(.gp_single_key_outputs(signal, signal_keys = "B", ties = "first"), out))
  singleton <- .gp_single_key_outputs(scworkbench::wb_prim_cell_vector_family(
    "B", "c3", 7))$decision_table$table
  stopifnot(identical(singleton$label, "B"), identical(singleton$top_score, 7),
    is.na(singleton$runner_up_score), is.na(singleton$score_margin))
  TRUE
}

test_geneprogram_single_key_reduce_missing_threshold_contract <- function() {
  signal <- scworkbench::wb_prim_cell_vector_family(rep("B", 3L),
    c("c3", "c1", "c2"), c(4, NA_real_, 3))
  out <- .gp_single_key_outputs(signal)
  stopifnot(identical(out$decision_table$table$cell_id, c("c3", "c1", "c2")),
    identical(out$decision_table$table$label, c("B", "unknown", "B")),
    identical(out$decision_table$table$top_score, c(4, NA_real_, 3)),
    identical(out$decision_table$table$abstain_reason, rep("none", 3L)),
    all(is.na(out$decision_table$table$score_margin)),
    all(is.nan(out$label_summary$table$mean_margin)),
    is.nan(out$label_summary$table$mean_top_score[out$label_summary$table$label == "unknown"]))
  low <- .gp_single_key_outputs(signal, min_score = 4)
  stopifnot(identical(low$decision_table$table$label, c("B", "unknown", "unknown")),
    identical(low$decision_table$table$abstain_reason, c("none", "none", "min_score")),
    identical(low$decision_table$table$top_score, c(4, NA_real_, 3)))
  # Existing min_margin only acts on finite margins. Do not invent a policy.
  stopifnot(identical(.gp_single_key_outputs(signal, min_margin = 999), out))
  empty <- .gp_single_key_outputs(scworkbench::wb_prim_cell_vector_family(
    rep("B", 3L), c("c3", "c1", "c2"), c(Inf, -Inf, NaN)))
  stopifnot(identical(empty$decision_table$table$label, rep("unknown", 3L)),
    all(is.na(empty$decision_table$table$top_score)),
    all(is.na(empty$decision_table$table$runner_up_score)),
    all(is.na(empty$decision_table$table$score_margin)),
    identical(empty$decision_table$table$abstain_reason, rep("none", 3L)),
    is.nan(empty$label_summary$table$mean_top_score),
    is.nan(empty$label_summary$table$mean_margin))
  writes <- 0L
  invalid <- tryCatch(getFromNamespace(".run_family_reduce", "scwbGenePrograms")(
    list(signal = function() signal), list(write_terminal_primitive = function(...) writes <<- writes + 1L),
    list(signal_keys = "absent"), list(effective_cells = c("c3", "c1", "c2"))), error = identity)
  stopifnot(inherits(invalid, "error"), writes == 0L,
    grepl("No signal_keys remain", conditionMessage(invalid), fixed = TRUE))
  TRUE
}

test_geneprogram_single_key_reduce_public_contract <- function() {
  geneprogram_activate_pack()
  b <- scworkbench::wb_init_bundle(tempfile("single-key-public-"))
  session <- NULL
  on.exit({if (!is.null(session)) try(scworkbench::wb_session_discard(session), silent = TRUE)
    scworkbench::wb_close_bundle(b)}, add = TRUE)
  scworkbench::wb_define_cells(b, c("c3", "c1", "c2"))
  signal <- scworkbench::wb_prim_cell_vector_family(c("A", "A", "B", "B"),
    c("c3", "c1", "c2", "c3"), c(1, NA_real_, 3, 4))
  result <- scworkbench::wb_session_run_op(scworkbench::wb_session_new(), b,
    "scwbgeneprograms::cell_vector_family_reduce", inputs = list(signal = signal,
      signal_keys = "B", cell_set = "all", min_cells = 1L))
  session <- result$session
  # The public bounded reader issues B's cells in the logical session order;
  # the direct callback above receives its caller's raw occurrence order.
  issued <- scworkbench::wb_prim_cell_vector_family(c("B", "B"),
    c("c3", "c2"), c(4, 3))
  stopifnot(identical(result$run$outputs, .gp_single_key_outputs(issued, signal_keys = "B")),
    identical(result$run$outputs$label$cell_id, c("c3", "c2")))
  TRUE
}
