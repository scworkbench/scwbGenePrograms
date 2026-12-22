# Tiny asymmetric hand oracles; all operations execute through the public API.
test_fixed_feature_mean_contract <- function(root) {
  library(scworkbench)
  wb_operation_pack_load('scwbGenePrograms')
  dir.create(root,recursive=TRUE,showWarnings=FALSE)
  features<-list(A=c('g1','g2','absent'),B=c('g3','g1'))
  weights<-wb_prim_obs_table(data.frame(set=c('B','A','A','B','A'),
    feature=c('g1','absent','g2','g3','g1'),weight=c(1,10,3,3,1)),
    table_type='fixed_weights',entity_kind='set_feature')
  # g3,g1,g2 order differs from memberships. Signed values are preserved.
  cells<-c('c3','c1','c2','c4'); genes<-c('g3','g1','g2')
  x<-matrix(c(-3,2,6, 9,-2,4, 1,8,-4, 5,10,2),3,dimnames=list(genes,cells))
  uniform<-rbind(A=c(4,1,2,6),B=c(-.5,3.5,4.5,7.5));colnames(uniform)<-cells
  weighted<-rbind(A=c(5,2.5,-1,4),B=c(-1.75,6.25,2.75,6.25));colnames(weighted)<-cells
  b<-wb_init_bundle(file.path(root,'cell_bundle'));wb_define_cells(b,c(cells,'outside'))
  wb_attach_matrix(b,'expression',Matrix::Matrix(x,sparse=TRUE),cell_ids=cells,layer='continuous')
  grouping<-wb_prim_cell_vector(setNames(c('left','left','right','right'),cells),'categorical')
  call<-function(extra=list()) {
    inputs<-list(matrix='expression',features=features,chunk_size=2L,min_cells=1L)
    inputs[names(extra)]<-extra
    wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::fixed_feature_mean',inputs=inputs)
  }
  inventory<-function()list(art=wb_art_list(b)$artifact_id,matrix=wb_matrices(b)$matrix_id)
  before<-inventory()
  badweights<-weights;badweights$table$weight[1]<-0
  duplicate<-weights;duplicate$table<-rbind(duplicate$table,duplicate$table[1,])
  for(extra in list(list(missing_features_policy='error'),list(features=list(empty=c('absent','absent2'))),
    list(weights=badweights),list(weights=duplicate))) {
    e<-tryCatch(call(extra),error=identity);stopifnot(inherits(e,'error'),identical(before,inventory()))
    cat('EXPECTED_REJECTION:',conditionMessage(e),'\n')
  }
  u<-call()
  p2<-wb_session_promote_current(b,u$session,outputs='scores');stopifnot(all(p2$promoted$status=='ok'))
  invisible(wb_session_discard(u$session))
  w<-call(list(weights=weights))
  family_matrix<-function(f)matrix(f$value,nrow=length(cells),dimnames=list(cells,unique(f$key)))
  stopifnot(max(abs(t(family_matrix(u$run$outputs$scores))-uniform))<1e-14,
    max(abs(t(family_matrix(w$run$outputs$scores))-weighted))<1e-14)
  evidence<-w$run$outputs$membership$table
  stopifnot(sum(!evidence$matched)==1L,all(evidence$effective_weight[!evidence$matched]==0),
    all(tapply(evidence$effective_weight,evidence$set,sum)==1),
    all(evidence$denominator_scale==3),all(evidence$denominator_scaled==4/3))
  qc<-wb_session_run_op(w$session,b,'scwbgeneprograms::cell_vector_family_qc',inputs=list(
    signal=wb_ref_run(w$run$run_id,'scores'),grouping=grouping,correlation_methods=c('pearson','spearman'),min_cells=1L))
  g<-qc$run$outputs$group_summary$table
  stopifnot(w$run$run_id%in%qc$run$inputs$parents,nrow(g)==4L,
    g$score_mean[g$key=='A' & g$group_id=='left']==3.75,
    g$score_mean[g$key=='B' & g$group_id=='right']==4.5)
  p<-wb_session_promote_current(b,qc$session,outputs=list(wb_ref_run(w$run$run_id,'scores'),
    wb_ref_run(qc$run$run_id,'group_summary')));stopifnot(all(p$promoted$status=='ok'))
  invisible(wb_session_discard(qc$session))
  # A fresh session consumes the retained family through the original QC method.
  id<-p$promoted$artifact_id[p$promoted$output=='scores'][1]
  fresh<-wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::cell_vector_family_qc',
    inputs=list(signal=wb_ref_artifact(id,'scores'),grouping=grouping,correlation_methods=c('pearson','spearman'),min_cells=1L))
  stopifnot(identical(fresh$run$outputs$group_summary$table,g))
  pp<-wb_session_promote_current(b,fresh$session,outputs='group_summary');stopifnot(all(pp$promoted$status=='ok'))
  invisible(wb_session_discard(fresh$session))
  # Existing AddModuleScore dispatch/science remains the old implementation.
  legacy_features<-list(L=c('g1','g2'))
  legacy<-wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::addmodulescore',
    inputs=list(matrix='expression',features=legacy_features,pool=genes,nbin=2L,ctrl=1L,seed=7L,min_cells=1L))
  legacy_values<-getFromNamespace('.wb_family_materialize','scworkbench')(
    legacy$session$staging_bundle,legacy$run$outputs$module_scores)$value
  stopifnot(length(legacy_values)==4L, all(is.finite(legacy_values)),
    max(abs(legacy_values-c(7,-8,1,1)))<1e-14)
  cell_expected<-list(uniform=uniform,weighted=weighted,membership=evidence,
    source=x,producer=w$run$run_id,scores_id=id)
  saveRDS(cell_expected,file.path(root,'cell_expected.rds'))
  invisible(wb_session_discard(legacy$session))
  stopifnot(isTRUE(wb_finalize_recipient_bundle(b)$ready));wb_close_bundle(b)
  dir.create(file.path(root,'cell_relocated'));stopifnot(all(file.copy(list.files(file.path(root,'cell_bundle'),all.files=TRUE,no..=TRUE,full.names=TRUE),file.path(root,'cell_relocated'),recursive=TRUE)))
  # Non-cell route in a separate bundle with no registered cells, matrix or graph.
  b<-wb_init_bundle(file.path(root,'table_bundle'))
  d<-data.frame(feature=rep(genes,4),observation=rep(cells,each=3),value=as.numeric(x))
  d<-d[c(8,3,11,1,5,7,2,10,6,9,12,4),] # reorder both keys deliberately
  contrasts<-wb_prim_obs_table(d,table_type='feature_contrasts',entity_kind='feature_observation')
  tcall<-function(extra=list()) {
    inputs<-list(contrasts=contrasts,features=features);inputs[names(extra)]<-extra
    wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::fixed_feature_mean_table',inputs=inputs)
  }
  for(change in list(list(contrasts=wb_prim_obs_table(d[-1,],table_type='incomplete')),
    list(contrasts=wb_prim_obs_table(rbind(d,d[1,]),table_type='duplicate')))) {
    e<-tryCatch(tcall(change),error=identity);stopifnot(inherits(e,'error'))
    cat('EXPECTED_REJECTION:',conditionMessage(e),'\n')
  }
  tu<-tcall()
  up<-wb_session_promote_current(b,tu$session,outputs='scores');stopifnot(all(up$promoted$status=='ok'))
  invisible(wb_session_discard(tu$session))
  tw<-tcall(list(weights=weights))
  check_table<-function(out,expected){
    stopifnot(identical(unique(out$observation),unique(d$observation)))
    for(i in seq_len(nrow(out)))stopifnot(abs(out$score[i]-expected[out$set[i],out$observation[i]])<1e-14)
  }
  check_table(tu$run$outputs$scores$table,uniform);check_table(tw$run$outputs$scores$table,weighted)
  stopifnot(tw$run$inputs$effective_n==0L,length(wb_cells(b))==0L,
    identical(tw$run$outputs$membership$table,evidence))
  tp<-wb_session_promote_current(b,tw$session,outputs='scores');stopifnot(all(tp$promoted$status=='ok'))
  invisible(wb_session_discard(tw$session))
  tid<-tp$promoted$artifact_id[tp$promoted$output=='scores'][1]
  # Retained non-cell output is a lawful table input for another fixed projection:
  # programmes become features; observations stay observations; no cells invented.
  nested<-wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::fixed_feature_mean_table',inputs=list(
    contrasts=wb_ref_artifact(tid,'scores'),feature_col='set',observation_col='observation',value_col='score',
    features=list(AB=c('A','B'))))
  check_nested<-nested$run$outputs$scores$table
  for(i in seq_len(nrow(check_nested)))stopifnot(abs(check_nested$score[i]-mean(weighted[,check_nested$observation[i]]))<1e-14)
  np<-wb_session_promote_current(b,nested$session,outputs='scores');stopifnot(all(np$promoted$status=='ok'))
  saveRDS(list(weighted=weighted,uniform=uniform,membership=evidence,scores_id=tid,
    producer=tw$run$run_id,observations=unique(d$observation)),file.path(root,'table_expected.rds'))
  invisible(wb_session_discard(nested$session))
  stopifnot(length(wb_cells(b))==0L,isTRUE(wb_finalize_recipient_bundle(b)$ready));wb_close_bundle(b)
  dir.create(file.path(root,'table_relocated'));stopifnot(all(file.copy(list.files(file.path(root,'table_bundle'),all.files=TRUE,no..=TRUE,full.names=TRUE),file.path(root,'table_relocated'),recursive=TRUE)))
  cat('FIXED_MEAN_CELL_TABLE_HAND_ORACLES_AND_LIFECYCLES_PASS\n');TRUE
}

test_fixed_feature_mean_guards <- function() {
  plan<-getFromNamespace('.gp_fixed_plan','scwbGenePrograms')
  project<-getFromNamespace('.gp_fixed_project','scwbGenePrograms')
  params<-list(set_col='set',weight_feature_col='feature',weight_col='weight',missing_features_policy='drop')
  feature<-list(A=c('g1','g2'))
  make<-function(weight)cbind(data.frame(set=c('A','A'),feature=c('g1','g2')),weight=weight)
  reject<-function(expr)stopifnot(inherits(tryCatch(force(expr),error=identity),'error'))
  for(w in list(c(-1,2),c(0,2),c(NA,2),c(Inf,2),c(NaN,2)))
    reject(plan(feature,c('g1','g2'),scworkbench::wb_prim_obs_table(make(w)),params))
  reject(plan(list(A=c('g1','g1')),c('g1'),NULL,params))
  reject(plan(list(A=c('absent')),c('g1'),NULL,params))
  reject(plan(feature,c('g1','g2'),scworkbench::wb_prim_obs_table(make(c(1,2))[-1,]),params))
  p<-plan(feature,c('g2','g1'),scworkbench::wb_prim_obs_table(make(c(1e308,1e308))),params)
  stopifnot(identical(p$evidence$effective_weight,c(.5,.5)),
    project(matrix(c(-2,4),2),c('g2','g1'),p)[1,1]==1)
  for(x in c(NA_real_,NaN,Inf,-Inf))reject(project(matrix(c(x,2),2),c('g2','g1'),p))
  cat('FIXED_MEAN_WEIGHT_KEY_FINITE_AND_OVERFLOW_GUARDS_PASS\n');TRUE
}

test_fixed_feature_mean_table_negatives <- function(root) {
  library(scworkbench);wb_operation_pack_load('scwbGenePrograms')
  b<-wb_init_bundle(root);on.exit(wb_close_bundle(b))
  d<-data.frame(feature=rep(c('g2','g1'),2),observation=rep(c('wellB','wellA'),each=2),value=c(-2,4,8,6))
  invalid<-list(incomplete=d[-1,],duplicate=rbind(d,d[1,]),nonfinite=transform(d,value=c(Inf,4,8,6)))
  expected<-c(incomplete='complete feature-by-observation',duplicate='Duplicate feature-observation',nonfinite='Contrasts require nonempty keys and finite numeric values.')
  for(name in names(invalid)) {
    input<-scworkbench::wb_prim_obs_table(invalid[[name]],table_type='feature_contrasts')
    e<-tryCatch(wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::fixed_feature_mean_table',
      inputs=list(contrasts=input,features=list(A=c('g1','g2')))),error=identity)
    cat('OBSERVED_TABLE_REJECTION:',name,conditionMessage(e),'\n')
    stopifnot(inherits(e,'error'),grepl(expected[name],conditionMessage(e),fixed=TRUE),
      nrow(wb_art_list(b))==0L,length(wb_cells(b))==0L)
    cat('EXPECTED_TABLE_REJECTION:',conditionMessage(e),'\n')
  }
  # A one-feature array remains expressible using an explicit singleton list.
  ok<-wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::fixed_feature_mean_table',
    inputs=list(contrasts=wb_prim_obs_table(d),features=list(single=list('g1'))))
  stopifnot(identical(ok$run$outputs$scores$table$score,c(4,6)))
  invisible(wb_session_discard(ok$session))
  cat('TABLE_CONTRACT_NEGATIVES_AND_SINGLE_FEATURE_PASS\n');TRUE
}
