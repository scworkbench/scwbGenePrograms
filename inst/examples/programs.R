# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
wb_operation_pack_load("scwbGenePrograms")
set.seed(42)
b <- wb_init_bundle(tempfile())
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
run <- function(name, ..., session = wb_session_new()) {
  z <- wb_session_run_op(session, b, paste0("scwbgeneprograms::", name),
                         inputs = list(..., min_cells = 1L))
  stopifnot(length(z$run$outputs) > 0L)
  message("OK ", name)
  z
}
ref <- function(z, key) wb_ref_run(z$run$run_id, key)
sets <- list(first = genes[1:10], second = genes[21:30])
wb_feature_set_import_list(b, "rna", sets = sets, namespace = "example",
                           created_by = "example", strict = TRUE, origin = "imported",
                           is_readonly = FALSE)
wb_add_space(b, "two", cbind(x = counts[1, ], y = counts[2, ]))
signal <- wb_prim_cell_vector_family(rep(names(sets), each = 60), rep(cells, 2),
                                    c(counts[1, ], counts[2, ]), value_type = "continuous")
label <- wb_prim_cell_vector(setNames(groups, cells), "categorical")
de <- wb_prim_feature_table(data.frame(feature_id = genes[1:12],
  p_val_adj = .01, avg_log1p_fc = 1), "de_wilcox")
delta <- wb_prim_obs_table(data.frame(feature = genes, observation = "A-B",
                     value = rowMeans(counts[, 1:30]) - rowMeans(counts[, 31:60])))
# Compare scoring rules on the same features.
fixed <- run("fixed_feature_mean", matrix = "rna", features = sets)
table <- run("fixed_feature_mean_table", contrasts = delta, features = sets)
modules <- run("addmodulescore", matrix = "rna", features = sets, nbin = 4L, ctrl = 2L)
ranks <- run("ucell", matrix = "rna", features = sets, max_rank = 50L)
overlap <- run("feature_set_overlap_qc", matrix = "rna", namespace = "example")
enrichment <- run("pathway_enrich", matrix = "rna", feature_table = de, namespace = "example")
# Examine two signals together, then derive cell sets from the winning labels.
quality <- run("cell_vector_family_qc", signal = signal, grouping = label)
smoothed <- run("cell_vector_family_graph_smooth", signal = signal, space = "two", k = 5L)
scaled <- run("cell_vector_family_calibrate", signal = signal)
reduced <- run("cell_vector_family_reduce", signal = signal)
best <- run("cell_vector_winners", signal = signal, min_winners = 1L)
winners <- run("winner_cell_sets", winners = ref(best, "winners"), session = best$session)
print(names(winners$run$outputs))
for (z in list(fixed, table, modules, ranks, overlap, enrichment, quality, smoothed,
               scaled, reduced, winners)) wb_session_discard(z$session)
wb_close_bundle(b)
