# Fixed definitions are parameters; arbitrary positive weights are typed data,
# never feature-set registry ranks. One evidence row per requested membership.
.gp_fixed_plan <- function(features, universe, weights, params) {
  .gp_assert(is.list(features) && length(features) > 0L &&
    !is.null(names(features)) && !anyNA(names(features)) &&
    all(nzchar(names(features))) && !anyDuplicated(names(features)),
    'features must be a nonempty list with unique nonempty set names.')
  features <- lapply(features, function(x) {
    x <- as.character(unlist(x, use.names = FALSE))
    .gp_assert(length(x) > 0L && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x),
      'Each feature set must contain unique nonempty feature IDs.')
    x
  })
  evidence <- do.call(rbind, lapply(names(features), function(key)
    data.frame(set = key, feature = features[[key]], stringsAsFactors = FALSE)))
  rownames(evidence) <- NULL
  evidence$weight <- 1
  if (!is.null(weights)) {
    .gp_kind(weights, 'obs_table'); w <- weights$table
    cols <- unlist(params[c('set_col','weight_feature_col','weight_col')],use.names=FALSE)
    .gp_assert(length(cols)==3L && !anyDuplicated(cols) && all(cols %in% names(w)),
      'Weight columns must exist and be distinct.')
    set <- as.character(w[[cols[1]]]); feature <- as.character(w[[cols[2]]])
    value <- w[[cols[3]]]
    .gp_assert(nrow(w)>0L && !anyNA(set) && !anyNA(feature) &&
      all(nzchar(set)) && all(nzchar(feature)) && is.numeric(value) &&
      all(is.finite(value)) && all(value > 0),
      'Weights must have nonempty keys and strictly positive finite numeric values.')
    pairs <- data.frame(set=set,feature=feature,stringsAsFactors=FALSE)
    .gp_assert(!anyDuplicated(pairs), 'Duplicate weight memberships are forbidden.')
    .gp_assert(nrow(pairs)==nrow(evidence), 'Weights must exactly cover declared memberships.')
    index <- vapply(seq_len(nrow(evidence)), function(i) {
      hit <- which(set==evidence$set[i] & feature==evidence$feature[i])
      .gp_assert(length(hit)==1L, 'Weights must exactly cover declared memberships.')
      hit
    }, integer(1))
    evidence$weight <- value[index]
  }
  evidence$matched <- evidence$feature %in% universe
  if (identical(params$missing_features_policy,'error'))
    .gp_assert(all(evidence$matched), 'A requested feature is missing from the input universe.')
  evidence$effective_weight <- 0
  evidence$denominator_scale <- 0
  evidence$denominator_scaled <- 0
  for (key in names(features)) {
    rows <- which(evidence$set==key & evidence$matched)
    .gp_assert(length(rows)>0L, 'A fixed feature set has no matched features.')
    # Rescale first to prevent overflow in an otherwise valid positive sum.
    w <- evidence$weight[rows]; scale <- max(w); w <- w/scale; total <- sum(w)
    evidence$denominator_scale[evidence$set==key] <- scale
    evidence$denominator_scaled[evidence$set==key] <- total
    evidence$effective_weight[rows] <- w/total
  }
  list(keys=names(features),evidence=evidence)
}

.gp_fixed_project <- function(values, feature_ids, plan) {
  .gp_assert(is.numeric(values) && all(is.finite(values)),
    'Projection values must be finite numeric values.')
  result <- matrix(0,length(plan$keys),ncol(values),
    dimnames=list(plan$keys,colnames(values)))
  for (i in seq_along(plan$keys)) {
    e <- plan$evidence[plan$evidence$set==plan$keys[i] & plan$evidence$matched,,drop=FALSE]
    # Row-by-row weighted accumulation avoids a dense features-by-programmes map.
    for (j in seq_len(nrow(e)))
      result[i,] <- result[i,] + e$effective_weight[j]*values[match(e$feature[j],feature_ids),]
  }
  .gp_assert(all(is.finite(result)), 'Projection produced nonfinite scores.')
  result
}

.gp_fixed_evidence <- function(plan, params) scworkbench::wb_prim_obs_table(
  plan$evidence, table_type='fixed_feature_mean_membership',entity_kind='set_feature',
  meta=list(missing_features_policy=params$missing_features_policy,
    duplicate_policy='reject',weight_policy='strictly_positive_finite',
    normalization='sum_matched_weights',formula='sum(weight * value) / sum(matched_weight)'))

.run_fixed_feature_mean <- function(readers,writers,params,context) {
  grant <- context$typed_slice_reads$matrix_chunks
  .gp_assert(is.list(grant), 'Fixed mean requires its typed matrix grant.')
  cells <- as.character(grant$cells); universe <- as.character(grant$features)
  weights <- if ('weights' %in% names(readers)) readers$weights() else NULL
  plan <- .gp_fixed_plan(params$features,universe,weights,params)
  scores <- matrix(0,length(plan$keys),length(cells),dimnames=list(plan$keys,cells))
  for (part in scworkbench::wb_partition_axis(cells,params$chunk_size)) {
    source <- readers$matrix_chunks(features=universe,cells=part)
    block <- as.matrix(source$values)
    scores[,match(part,cells)] <- .gp_fixed_project(block,universe,plan)
  }
  .gp_write(writers,'scores',scworkbench::wb_prim_cell_vector_family(
    rep(plan$keys,each=length(cells)),rep(cells,times=length(plan$keys)),
    as.numeric(t(scores)),value_type='continuous'))
  .gp_write(writers,'membership',.gp_fixed_evidence(plan,params))
  invisible(list(status='ok'))
}

.run_fixed_feature_mean_table <- function(readers,writers,params,context) {
  .gp_assert(length(context$effective_cells)==0L,'Non-cell scoring must have an empty cell axis.')
  source <- readers$contrasts(); .gp_kind(source,'obs_table'); d <- source$table
  columns <- unlist(params[c('feature_col','observation_col','value_col')],use.names=FALSE)
  .gp_assert(length(columns)==3L && !anyDuplicated(columns) && all(columns %in% names(d)),
    'Contrast columns must exist and be distinct.')
  feature <- as.character(d[[columns[1]]]); observation <- as.character(d[[columns[2]]])
  value <- d[[columns[3]]]
  .gp_assert(nrow(d)>0L && !anyNA(feature) && !anyNA(observation) &&
    all(nzchar(feature)) && all(nzchar(observation)) && is.numeric(value) &&
    all(is.finite(value)), 'Contrasts require nonempty keys and finite numeric values.')
  .gp_assert(!anyDuplicated(data.frame(feature,observation)),
    'Duplicate feature-observation rows are forbidden.')
  universe <- unique(feature); observations <- unique(observation)
  .gp_assert(nrow(d)==length(universe)*length(observations),
    'Contrasts must form a complete feature-by-observation table.')
  weights <- if ('weights' %in% names(readers)) readers$weights() else NULL
  plan <- .gp_fixed_plan(params$features,universe,weights,params)
  # Typed tables are materialized by the current SDK. No cell identities implied.
  values <- matrix(0,length(universe),length(observations),dimnames=list(universe,observations))
  values[cbind(match(feature,universe),match(observation,observations))] <- value
  scores <- .gp_fixed_project(values,universe,plan)
  out <- data.frame(set=rep(plan$keys,each=length(observations)),
    observation=rep(observations,times=length(plan$keys)),score=as.numeric(t(scores)),
    stringsAsFactors=FALSE)
  .gp_write(writers,'scores',scworkbench::wb_prim_obs_table(out,
    table_type='fixed_feature_mean_scores',entity_kind='set_observation',
    meta=list(feature_col=params$feature_col,observation_col=params$observation_col,
      value_col=params$value_col,formula='sum(weight * value) / sum(matched_weight)')))
  .gp_write(writers,'membership',.gp_fixed_evidence(plan,params))
  invisible(list(status='ok'))
}
