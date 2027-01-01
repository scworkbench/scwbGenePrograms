# scwbGenePrograms

[Start here with scwbClient](https://github.com/scworkbench/scwbClient/blob/candidate/release-01/START-HERE.md) · Open a synthetic investigation and compare two analyses.


## Start with scwbClient

Open an existing bundle and inspect a method. The example uses its own synthetic data.

```r
wb <- scwbClient::scwb_open(path, packs = "scwbGenePrograms")
wb$guide("ucell")
wb$example("ucell")
wb$close()
```

## Pack reference

`scwbGenePrograms` is an explicitly activated scworkbench current operation pack.
The pack contains twelve methods: ten gene-program operations plus fixed
feature means for cell and non-cell data.


It contributes `scwbgeneprograms::addmodulescore`,
`scwbgeneprograms::ucell`, `scwbgeneprograms::cell_vector_family_reduce`,
`scwbgeneprograms::cell_vector_family_calibrate`,
`scwbgeneprograms::cell_vector_family_qc`,
`scwbgeneprograms::cell_vector_family_graph_smooth`,
`scwbgeneprograms::cell_vector_winners`,
`scwbgeneprograms::winner_cell_sets`,
`scwbgeneprograms::feature_set_overlap_qc`, and
`scwbgeneprograms::pathway_enrich`. Unqualified historical names resolve only
when the pack is active; new provenance records the qualified identity.

Core authenticates every typed input and owns identifiers, staging,
publication, promotion, registry admission, provenance, replay, and recipient
validation. The pack receives only typed readers and sanctioned writers.
UCell reads authenticated bounded cell slices while the pack owns partitioning,
scoring, merge, and its final summary. Feature-set methods consume an
authenticated registry snapshot. Winner-derived cell sets are submitted as
one family request and applied atomically by core. Graph smoothing consumes
logical registered spaces and, for retained artifact inputs, a conditional core-owned ancestry reader.

Promoted artifacts remain inspectable without this package. Prospective
execution and strict replay require the exact compatible pack identity.

### Fixed feature means

`scwbgeneprograms::fixed_feature_mean` projects a typed matrix to a
`cell_vector_family`. `fixed_feature_mean_table` projects an `obs_table` of
feature-by-observation values to non-cell scores. Both compute
`sum(matched_weight * value) / sum(matched_weight)` with no sampled controls,
ranking, log transform, expression-dependent feature selection or calibration.
Signed values are preserved. Use existing `cell_vector_family_qc` for grouped
cell summaries.

Both require `features`, a named list of fixed, unique feature-ID vectors.
Keys retain list order. For a singleton JSON array use an explicit singleton list
(e.g. `features=list(single=list("g1"))`) through the current parameter transport.
Optional `weights` is a typed `obs_table`; `set_col`,
`weight_feature_col`, `weight_col` default to `set`, `feature`, `weight`.
It must cover every declared membership exactly once with strictly positive,
finite numeric weights; missing and extra rows, duplicates, zeros and negative
weights reject. Omission means uniform weights. Registry ranks are not weights;
callers can resolve fixed programme definitions first, then supply this explicit
parameter/table contract. `missing_features_policy` is `drop` (default) or
`error`. An empty input or no matched features for any set always rejects.
Weights normalize over matched features only. The `membership` evidence output
retains every requested feature, matched status, original and effective weight,
and scaled denominator (`denominator_scale * denominator_scaled`); missing
features have effective weight zero. Scaling the denominator before summation
avoids overflowing a valid positive-weight sum. Nonfinite input or score rejects.
Duplicate membership policy is always rejection.

The matrix route uses a one-pass typed cell partition (`chunk_size=256` default)
and retains the effective canonical cell axis, including source selection. It
materializes one feature-by-chunk block plus its scoring temporary and the full
programme-by-cell output, not a full expression matrix. The non-cell route uses
`feature_col`, `observation_col`, `value_col` (defaults `feature`, `observation`,
`value`) naming distinct columns. Unique feature-observation rows must form a
complete rectangle. This route materializes its typed input table, a dense
feature-by-observation matrix and programme-by-observation scores; it is intended
for bounded contrast tables, not atlas-size expression. Observations and feature
universes retain first-occurrence order; programmes retain parameter order.
Outputs have `set`, `observation`, `score` columns and never imply cell identities.

The current contract admits non-cell tables with an empty effective cell axis.
No graph is needed for table scoring. Scientific parameters and qualified method
names retain their original meaning; current declaration/distribution identities
describe this source. Historical bundles use their original release. Retained
native outputs remain inspectable without the producing pack.

The current declaration is the authored source of scientific parameters and primitive roles. All twelve methods retain their original schemas and calculations. Optional weight/grouping inputs remain optional; runtime family keys and sparse input membership are explicit. Reduction retains all seven terminals. Registry and cell-set admission use the existing core owners and minimal invocation facts.

The historical ABI manifest generator and transport/receipt equivalence tools are retired from this source distribution. Their original code and evidence remain in Git and the migration evidence archive. Current contract tests execute public sessions; fixed-mean tests include asymmetric hand oracles, retained/fresh consumers and input guards. Numerical callback comparison evidence covers all twelve original methods in the unchanged CPU R4.5.2 image.

The migration preserves an original `cell_vector_family_reduce` limitation:
selecting exactly one signal key raises an error in the unchanged callback.
New single-key reduction support is not claimed.

Version 0.1.1 keeps occurrence provenance in core native run inputs, DAG and
registry admission records. Smoothing summaries omit `source_signal_artifact_id`,
`source_run_id` and `source_snapshot_id`; the existing authenticated ancestry read
and parameter assertions remain active. Winner tables omit their three source
occurrence metadata fields. Their optional `source_*` parameters are caller
annotations recorded in invocation parameters, and establish no source authority.
Winner-cell-set manifests omit the four source occurrence fields from rows and
metadata, including empty manifests. Their admission requests keep stable source
labels and `created_by`, with nullable occurrence source fields left NULL in both
staged and retained cases. Use `wb_operation_pack_registry_receipts()` and
`wb_prov_run_details()` to follow sets to the admission run and its actual winners
and score producers; labels copied from winner metadata are no longer used as
provenance. Membership, selection rules, winner arithmetic and pruning are
unchanged. Historical payloads and admission receipts are unchanged.

## Executable operation examples

* [programs.R](inst/examples/programs.R) — Compare scoring methods, inspect signal quality and derive cell sets from the winning labels.

Each script creates a temporary bundle. The small datasets and computation
budgets demonstrate the interfaces. Choose settings appropriate to the
scientific question before analyzing real data.

After installing the pack and its dependencies, run an example from the
repository root in a fresh process.

```sh
Rscript --vanilla inst/examples/programs.R
```

The [operation index](inst/scworkbench/examples.tsv) links every operation
to its installed example. With this pack active, use
`wb$guide("scwbgeneprograms::addmodulescore")` in scwbClient to see the call template,
argument guidance and installed script path.

## Installed walkthroughs

Use the qualified name with `wb$guide(operation, format = "list")$walkthrough` to locate the installed copy.

- [`scwbgeneprograms::pathway_enrich`](inst/scworkbench/guides/pathway_enrich.md)
