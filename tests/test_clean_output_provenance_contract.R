# Requires the fixed fixture from scwbTrajectory/tests/fixtures/output-provenance.
# No model fitting: known counts, exact one-neighbor arithmetic and winner sets.
test_geneprogram_clean_output_provenance_contract <- function(root = NULL) {
  library(scworkbench)
  wb_operation_pack_load('scwbOutputProvenanceFixture');wb_operation_pack_load('scwbGenePrograms')
  if(is.null(root)){root<-tempfile('gp-clean-provenance-');on.exit(unlink(root,recursive=TRUE),add=TRUE)}
  dir.create(root);b<-wb_init_bundle(file.path(root,'source.bundle'))
  wb_define_cells(b,letters[1:5]);wb_attach_matrix(b,'counts',matrix(as.integer(c(1,5,2,1,3,2,4,1,5,0)),2L,
    dimnames=list(c('g1','g2'),letters[1:5])),feature_type='gene')
  coords<-cbind(D1=c(0,1,3,7,12),D2=c(0,.2,.1,.4,.3));rownames(coords)<-letters[1:5];wb_add_space(b,'latent',coords)
  stopifnot(wb_finalize_recipient_bundle(b)$ready);wb_close_bundle(b)
  fs::dir_copy(b$dir,file.path(root,'blank.bundle'));b<-wb_open_bundle(b$dir)
  ns<-asNamespace('scworkbench');payload_hash<-function(v)get('.wb_prov_payload_identity',ns)(NULL,v)$content_sha256
  emit<-function(){
    r<-wb_session_run_op(wb_session_new(),b,'provenancefixture::emit',inputs=list(matrix='counts',min_cells=1L))
    p<-wb_session_promote_current(b,r$session,outputs=names(r$run$outputs));wb_session_discard(r$session)
    list(run=r$run$run_id,id=p$promoted$artifact_id[p$promoted$output=='signal'])
  }
  one<-emit();two<-emit();stopifnot(one$id!=two$id)
  smooth_args<-function(id)list(signal=wb_ref_artifact(id,'signal'),space='latent',k=1L,alpha=.5,query_chunk_size=2L,min_cells=1L)
  smooth<-function(args)wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::cell_vector_family_graph_smooth',inputs=args)
  s2<-smooth(smooth_args(two$id))
  wb_session_discard(s2$session)
  for(parameter in c('source_signal_artifact_id','source_run_id','source_snapshot_id')){
    bad<-smooth_args(one$id);bad[[parameter]]<-'wrong_actual_source'
    error<-tryCatch(smooth(bad),error=identity)
    cat('ANCESTRY_ASSERTION_NEGATIVE',parameter,if(inherits(error,'error'))conditionMessage(error) else 'UNEXPECTED_ACCEPTANCE','\n')
    stopifnot(inherits(error,'error'),grepl('ancestry parameter assertion',conditionMessage(error),ignore.case=TRUE))
  }
  s1<-smooth(smooth_args(one$id))
  stopifnot(identical(lapply(s1$run$outputs,payload_hash),lapply(s2$run$outputs,payload_hash)),
    identical(s1$run$outputs$smoothed_signal$value,c(1.5,1.5,2.5,3.5,4.5,3,3,1.5,1.5,.5)))
  forbidden<-c('source_signal_artifact_id','source_score_artifact_id','source_winner_artifact_id','source_run_id','source_snapshot_id')
  stopifnot(!any(forbidden%in%names(s1$run$outputs$smoothing_summary$meta)),
    identical(s1$run$outputs$smoothing_summary$meta$source_space_id,'latent'))
  w1<-wb_session_run_op(s1$session,b,'scwbgeneprograms::cell_vector_winners',inputs=list(signal=wb_ref_run(s1$run$run_id,'smoothed_signal'),min_winners=1L,min_cells=1L))
  w2<-wb_session_run_op(w1$session,b,'scwbgeneprograms::cell_vector_winners',inputs=list(signal=wb_ref_run(s1$run$run_id,'smoothed_signal'),min_winners=1L,min_cells=1L,
    source_score_artifact_id='caller_annotation_score',source_run_id='caller_annotation_run',source_snapshot_id='caller_annotation_snapshot'))
  stopifnot(identical(payload_hash(w1$run$outputs$winners),payload_hash(w2$run$outputs$winners)),
    !any(forbidden%in%names(w1$run$outputs$winners$meta)),
    identical(w2$run$params$source_run_id,'caller_annotation_run'),
    identical(w1$run$outputs$winners$table$winner,c('g2','g2','g1','g1','g1')))
  admission_args<-function(ref)list(winners=ref,source='stable_winner_source',created_by='requested_operator_label',min_cells=1L)
  a0<-wb_session_run_op(w2$session,b,'scwbgeneprograms::winner_cell_sets',inputs=admission_args(wb_ref_run(w1$run$run_id,'winners')))
  manifest<-a0$run$outputs$manifest
  stopifnot(!any(forbidden%in%names(manifest$table)),!any(forbidden%in%names(manifest$meta)),
    identical(manifest$table$cell_set,c('set:winner_g1','set:winner_g2')),identical(manifest$table$n_cells,c(3L,2L)))
  family0<-a0$run$operation_pack_registry_requests[[1L]]
  stopifnot(is.null(family0$family$source$input_artifact_id),is.null(family0$family$source$input_run_id),
    is.null(family0$family$source$input_snapshot_id),family0$family$source$label=='stable_winner_source',
    family0$family$source$created_by=='requested_operator_label')
  p0<-wb_session_promote_current(b,a0$session,outputs=list(wb_ref_run(a0$run$run_id,'manifest'),wb_ref_run(s1$run$run_id,'smoothing_summary'),wb_ref_run(w1$run$run_id,'winners')))
  winner_id<-p0$promoted$artifact_id[p0$promoted$run_id==w1$run$run_id & p0$promoted$output=='winners']
  summary_id<-p0$promoted$artifact_id[p0$promoted$run_id==s1$run$run_id & p0$promoted$output=='smoothing_summary']
  stopifnot(length(winner_id)==1L,length(summary_id)==1L)
  jsonlite::write_json(p0,file.path(root,'STAGED_PROMOTION.json'),pretty=TRUE,auto_unbox=TRUE)
  wb_session_discard(a0$session)
  a1<-wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::winner_cell_sets',inputs=admission_args(wb_ref_artifact(winner_id,'winners')))
  stopifnot(identical(payload_hash(manifest),payload_hash(a1$run$outputs$manifest)),
    identical(family0$family_identity,a1$run$operation_pack_registry_requests[[1L]]$family_identity))
  p1<-wb_session_promote_current(b,a1$session,outputs='manifest');wb_session_discard(a1$session)
  receipt<-wb_operation_pack_registry_receipts(b)
  details<-wb_prov_run_details(b,a1$run$run_id,p1$provenance_snapshot_id)
  staged_details<-wb_prov_run_details(b,a0$run$run_id,p0$provenance_snapshot_id)
  winner<-wb_prov_run_details(b,w1$run$run_id,p0$provenance_snapshot_id)
  score<-wb_prov_run_details(b,s1$run$run_id,p0$provenance_snapshot_id)
  source<-wb_prov_run_details(b,one$run)
  stopifnot(a1$run$run_id%in%receipt$run_id,w1$run$run_id%in%staged_details$parents,
    s1$run$run_id%in%winner$parents,
    any(details$entity_bindings$direction=='output' & details$entity_bindings$entity_kind=='cell_set'),
    any(details$entity_bindings$direction=='input' & details$entity_bindings$entity_kind=='artifact' & details$entity_bindings$entity_id==winner_id),
    any(winner$outputs$artifact_id==winner_id),any(score$entity_bindings$entity_id==one$id),any(source$outputs$artifact_id==one$id),
    identical(wb_cells(b,cell_set='set:winner_g1'),c('c','d','e')),identical(wb_cells(b,cell_set='set:winner_g2'),c('a','b')))
  jsonlite::write_json(list(status='PUBLIC_STAGED_AND_RETAINED_ADMISSION_CHAIN_PASS',receipt=receipt,admission=details,
    staged_admission=staged_details,winner=winner,score=score,source=source),file.path(root,'PUBLIC_PROVENANCE_CHAIN.json'),pretty=TRUE,auto_unbox=TRUE)
  manifest_id<-p1$promoted$artifact_id[p1$promoted$output=='manifest']
  plans<-list(smoothing=wb_target_reproduction_plan(b,paste0('artifact:',summary_id)),winners_and_sets=wb_target_reproduction_plan(b,paste0('artifact:',manifest_id)))
  saveRDS(plans,file.path(root,'plans.rds'));stopifnot(wb_finalize_recipient_bundle(b)$ready);wb_close_bundle(b)
  for(name in names(plans)){
    destination<-file.path(root,paste0(name,'-replay.bundle'));fs::dir_copy(file.path(root,'blank.bundle'),destination)
    result<-wb_target_execute_plan(plans[[name]],destination)
    stopifnot(result$status=='promoted_and_verified',all(result$verification$replay_equivalence_policy=='exact_canonical_value'))
    jsonlite::write_json(result,file.path(root,paste0(name,'_REPLAY.json')),pretty=TRUE,auto_unbox=TRUE)
    cat('GENEPROGRAM_EXACT_SOURCE_ONLY_REPLAY_PASS',name,'\n')
  }
  # Delete one real parent edge only in an owned clone. Public validation must
  # reject the missing native admission-to-winner relation.
  damaged<-file.path(root,'missing-link.bundle');fs::dir_copy(file.path(root,'source.bundle'),damaged)
  copy<-wb_open_bundle(damaged)
  removed<-DBI::dbExecute(copy$con,'DELETE FROM prov_run_edges WHERE snapshot_id=? AND parent_run_id=? AND child_run_id=?',
    params=list(p0$provenance_snapshot_id,w1$run$run_id,a0$run$run_id))
  stopifnot(removed>0L);finalized<-wb_finalize_recipient_bundle(copy);wb_close_bundle(copy)
  report<-wb_bundle_validation_report(damaged,'recipient')
  jsonlite::write_json(report,file.path(root,'MISSING_LINK_VALIDATION.json'),pretty=TRUE,auto_unbox=TRUE)
  stopifnot(!report$ok);cat('MISSING_LINK_DIAGNOSTICS',paste(report$diagnostics$code,collapse=','),'\n')
  .gp_test_retained_source_corruption(root)
  jsonlite::write_json(list(status='CLEAN_GENEPROGRAM_OUTPUTS_AUTHORITY_CHAIN_AND_EXACT_REPLAY_PASS',scientific_fits=0,
    different_score_occurrences_equal=TRUE,staged_retained_admission_equal=TRUE,missing_link_rejected=TRUE),file.path(root,'RESULT.json'),pretty=TRUE,auto_unbox=TRUE)
  cat('CLEAN_GENEPROGRAM_PROVENANCE_MEMBERSHIP_GUARDS_AND_REPLAY_PASS\n');TRUE
}

.gp_test_retained_source_corruption <- function(root) {
  chain<-jsonlite::read_json(file.path(root,'PUBLIC_PROVENANCE_CHAIN.json'),simplifyVector=TRUE)
  winner_id<-chain$winner$outputs$artifact_id[chain$winner$outputs$output_name=='winners']
  manifest_id<-chain$admission$outputs$artifact_id[chain$admission$outputs$output_name=='manifest']
  signal_id<-chain$source$outputs$artifact_id[chain$source$outputs$output_name=='signal']
  ns<-asNamespace('scworkbench');b<-wb_open_bundle(file.path(root,'source.bundle'))
  original<-wb_art_load(b,manifest_id)
  annotated<-wb_session_run_op(wb_session_new(),b,'scwbgeneprograms::winner_cell_sets',inputs=list(
    winners=wb_ref_artifact(winner_id,'winners'),source_winner_artifact_id='caller_annotation_not_authority',
    source='stable_winner_source',created_by='requested_operator_label',min_cells=1L))
  stopifnot(identical(get('.wb_prov_payload_identity',ns)(NULL,original)$content_sha256,
    get('.wb_prov_payload_identity',ns)(NULL,annotated$run$outputs$manifest)$content_sha256),
    annotated$run$params$source_winner_artifact_id=='caller_annotation_not_authority',
    is.null(annotated$run$operation_pack_registry_requests[[1L]]$family$source$input_artifact_id))
  wb_session_discard(annotated$session);wb_close_bundle(b)
  destination<-tempfile('corrupt-signal-',tmpdir=root,fileext='.bundle');fs::dir_copy(file.path(root,'source.bundle'),destination)
  copy<-wb_open_bundle(destination)
  changed<-DBI::dbExecute(copy$con,paste0('UPDATE artifact_pseudotime SET pseudotime=pseudotime+0.125 ',
    'WHERE artifact_id=? AND cell_id=?'),params=list(signal_id,'a'))
  stopifnot(changed>0L)
  before<-nrow(wb_prov_list_heads(copy))
  error<-tryCatch(wb_session_run_op(wb_session_new(),copy,'scwbgeneprograms::cell_vector_family_graph_smooth',
    inputs=list(signal=wb_ref_artifact(signal_id,'signal'),space='latent',k=1L,min_cells=1L)),error=base::identity)
  stopifnot(inherits(error,'error'));cat('EXPECTED_CORRUPT_SIGNAL_REJECTION',conditionMessage(error),'\n')
  stopifnot(grepl('committed_table_invalid|content|identity|payload|source|artifact|attestation|canonical|token|checksum|digest',conditionMessage(error),ignore.case=TRUE),
    nrow(wb_prov_list_heads(copy))==before)
  wb_close_bundle(copy)
  jsonlite::write_json(list(status='CALLER_ANNOTATIONS_NOT_AUTHORITY_AND_CORRUPT_SIGNAL_REJECTED',message=conditionMessage(error)),
    file.path(root,'CORRUPT_SIGNAL_REJECTION.json'),pretty=TRUE,auto_unbox=TRUE)
  cat('GP_CALLER_ANNOTATION_AND_ACTUAL_RETAINED_PAYLOAD_CORRUPTION_GUARDS_PASS\n');TRUE
}
