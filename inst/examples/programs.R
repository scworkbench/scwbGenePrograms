# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
set.seed(42)
path <- tempfile()
b <- wb_init_bundle(path)
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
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
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = "scwbGenePrograms")
# Compare scoring rules on the same features.
fixed <- wb$ops$fixed_feature_mean(min_cells = 1L, matrix = "rna", features = sets)
table <- wb$ops$fixed_feature_mean_table(min_cells = 1L, contrasts = delta, features = sets)
modules <- wb$ops$addmodulescore(min_cells = 1L, matrix = "rna", features = sets, nbin = 4L, ctrl = 2L)
ranks <- wb$ops$ucell(min_cells = 1L, matrix = "rna", features = sets, max_rank = 50L)
overlap <- wb$ops$feature_set_overlap_qc(min_cells = 1L, matrix = "rna", namespace = "example")
enrichment <- wb$ops$pathway_enrich(min_cells = 1L, matrix = "rna", feature_table = de, namespace = "example")
# Examine two signals together, then derive cell sets from the winning labels.
quality <- wb$ops$cell_vector_family_qc(min_cells = 1L, signal = signal, grouping = label)
smoothed <- wb$ops$cell_vector_family_graph_smooth(min_cells = 1L, signal = signal, space = "two", k = 5L)
scaled <- wb$ops$cell_vector_family_calibrate(min_cells = 1L, signal = signal)
reduced <- wb$ops$cell_vector_family_reduce(min_cells = 1L, signal = signal)
best <- wb$ops$cell_vector_winners(min_cells = 1L, signal = signal, min_winners = 1L)
winners <- wb$ops$winner_cell_sets(min_cells = 1L, winners = best$winners)
print(names(winners))
# Keep the selected result and its dependencies from this comparison.
saved <- wb$keep(winners)
wb$close()
