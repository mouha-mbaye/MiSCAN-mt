#!/usr/bin/env Rscript
required<-c("dplyr","readr","tidyr","ggplot2","pwalign")
missing<-required[!vapply(required,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
if(length(missing))stop("Missing packages: ",paste(missing,collapse=", "))
cmd<-commandArgs(FALSE);fa<-grep("^--file=",cmd,value=TRUE);script<-if(length(fa))sub("^--file=","",fa[1])else"bin/validate_variant_calls.R"
root<-normalizePath(file.path(dirname(script),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"R","analytical_eligibility.R"));source(file.path(root,"R","variant_validation.R"))
args<-commandArgs(TRUE)
if(length(args)!=11L)stop("Usage: validate_variant_calls.R <validation.yml> <calling.yml> <subject_calls.tsv> <subject_variants.tsv> <read_positions.tsv> <read_insertions.tsv> <callability.tsv> <trimmed_metrics.tsv> <mt.paf> <reference.fasta> <output_dir>")
names(args)<-c("validation_config","calling_config","calls","variants","read_positions","read_insertions","callability","metrics","paf","reference","out")
for(p in args[-11])if(!file.exists(p))stop("Missing input: ",p)
vcfg<-parse_validation_config(args["validation_config"]);ccfg<-read_simple_yaml(args["calling_config"])
rd<-function(p)readr::read_tsv(p,show_col_types=FALSE,progress=FALSE,na=c("","NA"))
calls<-rd(args["calls"]);variants<-rd(args["variants"]);rp<-rd(args["read_positions"]);ri<-rd(args["read_insertions"]);callability<-rd(args["callability"])
invisible(file.info(args[c("metrics","paf")]))
reference<-paste0(readLines(args["reference"],warn=FALSE)[!grepl("^>",readLines(args["reference"],warn=FALSE))],collapse="")|>toupper()
if(nchar(reference)!=ccfg$reference$genome_length)stop("Unexpected reference length")
eligible<-unique(calls[c("candidate_subject_id","group","locus")]);thresholds<-vcfg$snv$phred_thresholds

# Reconcile SNVs directly from private per-read observations at each configured threshold.
snv_by_q<-list()
for(q in thresholds){
  z<-dplyr::bind_rows(lapply(split(rp,paste(rp$candidate_subject_id,rp$locus,rp$reference_position,sep="\t")),function(x){
    y<-reconcile_snv_at_threshold(x,q);if(!y$definitive_SNV)return(NULL)
    data.frame(candidate_subject_id=x$candidate_subject_id[1],group=x$group[1],locus=x$locus[1],reference_position=x$reference_position[1],reference_base=x$reference_base[1],alternate_base=y$alternate_base,variant_label=sprintf("m.%d%s>%s",x$reference_position[1],x$reference_base[1],y$alternate_base),base_quality=y$base_quality,number_reads_supporting=y$number_reads_supporting,number_reads_callable=y$number_reads_callable,stringsAsFactors=FALSE)
  }))
  z$minimum_phred<-q;snv_by_q[[as.character(q)]]<-z
}
q20<-snv_by_q[["20"]]
original_snv<-variants[variants$variant_type=="substitution",]
if(!setequal(paste(q20$candidate_subject_id,q20$locus,q20$variant_label),paste(original_snv$candidate_subject_id,original_snv$locus,original_snv$variant_label)))stop("Q20 SNVs differ from Step 8 definitive substitutions")
keys<-function(x)paste(x$candidate_subject_id,x$locus,x$variant_label)
snv_validation<-q20|>dplyr::mutate(read_support=original_snv$read_support[match(keys(q20),keys(original_snv))],phred20_call=TRUE,phred25_call=keys(q20)%in%keys(snv_by_q[["25"]]),phred30_call=keys(q20)%in%keys(snv_by_q[["30"]]),variant_validation_status="definitive_SNV")

sens<-dplyr::bind_rows(lapply(thresholds,function(q){z<-snv_by_q[[as.character(q)]];dplyr::bind_rows(lapply(split(eligible,paste(eligible$group,eligible$locus)),function(e){v<-z[z$group==e$group[1]&z$locus==e$locus[1],];burden<-table(factor(v$candidate_subject_id,levels=e$candidate_subject_id));data.frame(minimum_phred=q,group=e$group[1],locus=e$locus[1],subjects_eligible=nrow(e),unique_SNV=length(unique(v$variant_label)),subject_variant_calls=nrow(v),positions_with_SNV=length(unique(v$reference_position)),median_SNV_per_subject=median(as.numeric(burden))) }))}))
allq<-dplyr::bind_rows(snv_by_q)
stability<-allq|>dplyr::group_by(.data$locus,.data$reference_position,.data$reference_base,.data$alternate_base,.data$variant_label)|>dplyr::summarise(n_subjects_Q20=dplyr::n_distinct(.data$candidate_subject_id[.data$minimum_phred==20]),n_subjects_Q25=dplyr::n_distinct(.data$candidate_subject_id[.data$minimum_phred==25]),n_subjects_Q30=dplyr::n_distinct(.data$candidate_subject_id[.data$minimum_phred==30]),stable_Q20_Q25=.data$n_subjects_Q20==.data$n_subjects_Q25,stable_Q20_Q30=.data$n_subjects_Q20==.data$n_subjects_Q30,.groups="drop")

# Indel normalization, per-read flank metrics, repeat context, and independent local gap placement.
indels<-variants[variants$variant_type%in%c("insertion","deletion"),,drop=FALSE]
norm<-dplyr::bind_rows(lapply(seq_len(nrow(indels)),function(i)normalize_indel(indels$reference_position[i],indels$reference_base[i],indels$alternate_base[i],reference)))
indels<-dplyr::bind_cols(indels|>dplyr::rename(original_position="reference_position",original_ref="reference_base",original_alt="alternate_base",original_label="variant_label"),norm)
repctx<-dplyr::bind_rows(lapply(indels$normalized_position,function(p)detect_repeat_context(reference,p,vcfg$indel$repeat_window,vcfg$indel$maximum_motif_length,vcfg$indel$minimum_repeat_units)))
indels<-dplyr::bind_cols(indels,repctx)

local_check<-function(filename,event){
  w<-vcfg$indel$local_alignment_window;wp<-circular_positions(event$original_position,w,w,nchar(reference))
  x<-rp[rp$filename==filename&rp$locus==event$locus&rp$reference_position%in%wp,];if(nrow(x)<10)return(c(attempted=FALSE,same=FALSE))
  x<-x[match(wp,x$reference_position,nomatch=0L),];x<-x[!duplicated(x$reference_position),]
  positions<-x$reference_position;query<-character()
  for(p in positions){b<-x$observed_base[x$reference_position==p][1];if(!is.na(b)&&b!="-")query<-c(query,b);ins<-ri$inserted_sequence[ri$filename==filename&ri$reference_position==p];if(length(ins))query<-c(query,ins[1])}
  query<-paste0(query,collapse="");refseg<-circular_subsequence(reference,positions)
  if(nchar(query)<5||grepl("[^ACGT]",query))return(c(attempted=FALSE,same=FALSE))
  a<-pwalign::pairwiseAlignment(query,refseg,type="global",gapOpening=vcfg$indel$local_gap_opening,gapExtension=vcfg$indel$local_gap_extension)
  found<-indels_from_aligned_strings(as.character(pwalign::alignedPattern(a)),as.character(pwalign::alignedSubject(a)),positions,reference)
  c(attempted=TRUE,same=event$normalized_label%in%found$normalized_label)
}
detail<-list();align_detail<-list()
for(i in seq_len(nrow(indels))){e<-indels[i,];files<-strsplit(e$read_support,";",fixed=TRUE)[[1]]
  fq<-dplyr::bind_rows(lapply(files,function(f){x<-rp[rp$filename==f,];end<-e$original_position+if(e$variant_type=="deletion")nchar(e$original_ref)-1L else 0L;z<-flank_quality_metrics(x,e$original_position,vcfg$indel$flank_window,nchar(reference),end,vcfg$indel$minimum_flank_phred);z$filename<-f;z}))
  lc<-lapply(files,function(f)local_check(f,e));attempted<-any(vapply(lc,`[[`,logical(1),"attempted"));same<-any(vapply(lc,`[[`,logical(1),"same"))
  low<-any(is.na(c(fq$left_flank_min_quality,fq$right_flank_min_quality))|c(fq$left_flank_min_quality,fq$right_flank_min_quality)<vcfg$indel$minimum_flank_phred)
  safe_min<-function(v)if(any(is.finite(v)))min(v,na.rm=TRUE)else NA_real_;safe_med<-function(v)if(any(is.finite(v)))median(v,na.rm=TRUE)else NA_real_
  z<-dplyr::bind_cols(e,data.frame(left_flank_min_quality=safe_min(fq$left_flank_min_quality),right_flank_min_quality=safe_min(fq$right_flank_min_quality),flank_median_quality=safe_med(fq$flank_median_quality),flank_low_quality_fraction=mean(fq$flank_low_quality_fraction,na.rm=TRUE),low_flank_quality=low,primary_alignment_support=TRUE,local_alignment_support=same,same_normalized_indel=same,alignment_sensitive=attempted&&!same,stringsAsFactors=FALSE))
  detail[[i]]<-z;align_detail[[i]]<-data.frame(candidate_subject_id=e$candidate_subject_id,locus=e$locus,original_indel=e$original_label,primary_alignment_support=TRUE,local_alignment_support=same,same_normalized_indel=same,alignment_sensitive=attempted&&!same,local_alignment_attempted=attempted)
}
indel_validation<-dplyr::bind_rows(detail);alignment_sensitivity<-dplyr::bind_rows(align_detail)
num_reads<-rp|>dplyr::distinct(.data$candidate_subject_id,.data$locus,.data$filename)|>dplyr::count(.data$candidate_subject_id,.data$locus,name="number_available_reads")
imr<-indel_validation|>dplyr::mutate(number_reads_supporting_normalized=lengths(strsplit(.data$read_support,";",fixed=TRUE)))|>dplyr::group_by(.data$candidate_subject_id,.data$locus,.data$normalized_label)|>dplyr::summarise(number_reads_supporting_normalized=max(.data$number_reads_supporting_normalized),.groups="drop")|>dplyr::left_join(num_reads,by=c("candidate_subject_id","locus"))|>dplyr::group_by(.data$candidate_subject_id,.data$locus)|>dplyr::mutate(number_distinct_normalized_indels=dplyr::n_distinct(.data$normalized_label),stronger_support=.data$number_reads_supporting_normalized>1,manual_review_required=.data$number_available_reads>1&.data$number_distinct_normalized_indels>1)|>dplyr::ungroup()
indel_validation<-indel_validation|>dplyr::left_join(imr|>dplyr::select(dplyr::all_of(c("candidate_subject_id","locus","normalized_label","number_available_reads","number_reads_supporting_normalized","stronger_support","manual_review_required"))),by=c("candidate_subject_id","locus","normalized_label"))
freq<-indel_validation|>dplyr::count(.data$group,.data$locus,.data$original_label,name="n_subjects")
freq$original_position<-indel_validation$original_position[match(paste(freq$group,freq$locus,freq$original_label),paste(indel_validation$group,indel_validation$locus,indel_validation$original_label))]
freq$n_callable<-mapply(function(g,l,p){z<-callability$n_callable[callability$group==g&callability$locus==l&callability$reference_position==p];if(length(z))as.numeric(z[1])else NA_real_},freq$group,freq$locus,freq$original_position)
freq$indel_frequency<-freq$n_subjects/freq$n_callable;freq$original_position<-NULL
indel_validation<-indel_validation|>dplyr::left_join(freq,by=c("group","locus","original_label"))|>dplyr::mutate(unexpected_high_frequency=.data$indel_frequency>=vcfg$unexpected_indel_frequency_threshold,variant_validation_status=mapply(classify_indel,.data$is_repeat_region,.data$low_flank_quality,.data$alignment_sensitive,.data$local_alignment_support,.data$stronger_support),retained_for_interpretation=FALSE)

# Manual trace-review queue, including unstable SNVs and every technically concerning indel.
manual<-list()
for(i in seq_len(nrow(indel_validation))){e<-indel_validation[i,];reasons<-c(if(e$is_repeat_region)"indel_in_repeat_region",if(e$low_flank_quality)"indel_low_flank_quality",if(e$alignment_sensitive)"indel_alignment_sensitive",if(e$manual_review_required)"discordant_multiple_reads",if(e$unexpected_high_frequency)"unexpected_high_frequency_indel")
  if(!length(reasons)&&e$variant_validation_status=="candidate_indel_uncertain")reasons<-"other"
  if(length(reasons))for(f in strsplit(e$read_support,";",fixed=TRUE)[[1]])manual[[length(manual)+1L]]<-data.frame(candidate_subject_id=e$candidate_subject_id,filename=f,locus=e$locus,variant_label=e$original_label,variant_type=e$variant_type,reference_position=e$original_position,reason_for_review=paste(reasons,collapse=";"),base_quality_or_flank_quality=e$flank_median_quality,repeat_context=e$repeat_context,alignment_sensitive=e$alignment_sensitive,multiple_read_support=e$stronger_support,review_priority=if(any(reasons%in%c("indel_alignment_sensitive","discordant_multiple_reads","unexpected_high_frequency_indel")))"HIGH"else"MEDIUM")
}
unstable<-snv_validation[!snv_validation$phred30_call,]
if(nrow(unstable))for(i in seq_len(nrow(unstable)))for(f in strsplit(unstable$read_support[i],";",fixed=TRUE)[[1]])manual[[length(manual)+1L]]<-data.frame(candidate_subject_id=unstable$candidate_subject_id[i],filename=f,locus=unstable$locus[i],variant_label=unstable$variant_label[i],variant_type="substitution",reference_position=unstable$reference_position[i],reason_for_review="SNV_quality_unstable",base_quality_or_flank_quality=unstable$base_quality[i],repeat_context=NA_character_,alignment_sensitive=FALSE,multiple_read_support=unstable$number_reads_supporting[i]>1,review_priority="LOW")
manual_review<-dplyr::bind_rows(manual)
validated<-snv_validation|>dplyr::mutate(variant_type="substitution",retained_for_interpretation=.data$phred30_call)|>dplyr::select(dplyr::everything())
if(any(indel_validation$retained_for_interpretation))stop("Invariant violated: retained for interpretation indel")

# Public-safe aggregates and figures.
snv_summary<-snv_validation|>dplyr::group_by(.data$group,.data$locus)|>dplyr::summarise(subject_SNV_Q20=dplyr::n(),subject_SNV_Q25=sum(.data$phred25_call),subject_SNV_Q30=sum(.data$phred30_call),stable_subject_SNV_Q20_Q30=sum(.data$phred30_call),unique_SNV_Q20=dplyr::n_distinct(.data$variant_label),unique_SNV_Q30=dplyr::n_distinct(.data$variant_label[.data$phred30_call]),.groups="drop")
indel_summary<-indel_validation|>dplyr::group_by(.data$group,.data$locus,.data$normalized_position,.data$normalized_ref,.data$normalized_alt,.data$normalized_label,.data$variant_validation_status,.data$is_repeat_region,.data$alignment_sensitive,.data$unexpected_high_frequency)|>dplyr::summarise(n_subjects=dplyr::n_distinct(.data$candidate_subject_id),n_callable=max(.data$n_callable),indel_frequency=max(.data$indel_frequency),retained_for_interpretation=any(.data$retained_for_interpretation),.groups="drop")
align_public<-indel_validation|>dplyr::group_by(.data$locus,.data$normalized_label)|>dplyr::summarise(n_subjects=dplyr::n_distinct(.data$candidate_subject_id),n_local_alignment_support=sum(.data$local_alignment_support),n_alignment_sensitive=sum(.data$alignment_sensitive),.groups="drop")
manual_summary<-manual_review|>tidyr::separate_longer_delim("reason_for_review",delim=";")|>dplyr::count(.data$locus,.data$reason_for_review,.data$review_priority,name="review_items")
validated_position<-snv_validation|>dplyr::filter(.data$phred30_call)|>dplyr::count(.data$group,.data$locus,.data$reference_position,.data$reference_base,.data$alternate_base,.data$variant_label,name="n_variant")|>dplyr::left_join(callability|>dplyr::select(dplyr::all_of(c("group","locus","reference_position","n_callable"))),by=c("group","locus","reference_position"))|>dplyr::mutate(variant_frequency=.data$n_variant/.data$n_callable,retained_for_interpretation=TRUE)
source(file.path(root, "R", "production_output_routing.R"))
routes <- production_output_routes(root, "variant_validation", args["out"])
out<-routes$work;fig<-file.path(out,"figures");pub<-routes$public;dir.create(fig,recursive=TRUE,showWarnings=FALSE);dir.create(pub,recursive=TRUE,showWarnings=FALSE)
wp<-function(x,n) production_write_output(routes,x,n)
wpub<-function(x,n) production_write_output(routes,x,n)
wp(snv_validation,"snv_validation.tsv");wpub(sens,"snv_quality_sensitivity.tsv");wpub(stability,"snv_stability.tsv");wp(indel_validation,"indel_validation.tsv");wpub(indel_summary,"indel_validation_summary.tsv");wp(alignment_sensitivity,"indel_alignment_sensitivity.tsv");readr::write_tsv(align_public,file.path(pub,"indel_alignment_sensitivity.tsv"),na="NA");wp(imr,"indel_multiread_review.tsv");wp(manual_review,"manual_trace_review.tsv");wpub(manual_summary,"manual_trace_review_summary.tsv");wp(validated,"validated_variants.tsv");wpub(snv_summary,"snv_validation_summary.tsv");wpub(validated_position,"validated_position_variant_summary.tsv")
manifest<-data.frame(reference_accession=ccfg$reference$accession,reference_sha256=ccfg$reference$sha256,analytical_scenario=ccfg$analysis$analytical_scenario,mott_cutoff=ccfg$analysis$mott_cutoff,phred_thresholds=paste(thresholds,collapse=","),flank_window=vcfg$indel$flank_window,minimum_flank_phred=vcfg$indel$minimum_flank_phred,repeat_window=vcfg$indel$repeat_window,maximum_motif_length=vcfg$indel$maximum_motif_length,minimum_repeat_units=vcfg$indel$minimum_repeat_units,unexpected_indel_frequency_threshold=vcfg$unexpected_indel_frequency_threshold,local_aligner="pwalign::pairwiseAlignment(global)",pwalign_version=as.character(utils::packageVersion("pwalign")),analysis_date=format(Sys.Date(),"%Y-%m-%d"))
wpub(manifest,"variant_validation_manifest.tsv")
savep<-function(p,n){ggplot2::ggsave(file.path(fig,paste0(n,".png")),p,width=9,height=6,dpi=300);ggplot2::ggsave(file.path(fig,paste0(n,".pdf")),p,width=9,height=6)}
savep(ggplot2::ggplot(sens,ggplot2::aes(factor(.data$minimum_phred),.data$subject_variant_calls,fill=.data$group))+ggplot2::geom_col(position="dodge")+ggplot2::facet_wrap(~locus)+ggplot2::theme_bw()+ggplot2::labs(x="Minimum Phred",y="Subject-level SNV calls"),"SNV_stability_Q20_Q25_Q30")
fq20<-snv_by_q[["20"]]|>dplyr::count(.data$group,.data$locus,.data$variant_label,name="n20");fq30<-snv_by_q[["30"]]|>dplyr::count(.data$group,.data$locus,.data$variant_label,name="n30");den<-eligible|>dplyr::count(.data$group,.data$locus,name="den");fp<-dplyr::full_join(fq20,fq30,by=c("group","locus","variant_label"))|>dplyr::mutate(n20=dplyr::coalesce(.data$n20,0L),n30=dplyr::coalesce(.data$n30,0L))|>dplyr::left_join(den,by=c("group","locus"))|>dplyr::mutate(f20=.data$n20/.data$den,f30=.data$n30/.data$den)
savep(ggplot2::ggplot(fp,ggplot2::aes(.data$f20,.data$f30,color=.data$group))+ggplot2::geom_abline()+ggplot2::geom_point()+ggplot2::facet_wrap(~locus)+ggplot2::coord_equal()+ggplot2::theme_bw()+ggplot2::labs(x="SNV frequency Q20",y="SNV frequency Q30"),"SNV_frequency_Q20_vs_Q30")
savep(ggplot2::ggplot(indel_validation,ggplot2::aes(.data$variant_validation_status,fill=.data$locus))+ggplot2::geom_bar()+ggplot2::coord_flip()+ggplot2::theme_bw()+ggplot2::labs(x=NULL,y="Subject-level candidate indels"),"indel_validation_status")
savep(ggplot2::ggplot(indel_validation,ggplot2::aes(.data$normalized_position,y=.data$locus,color=.data$variant_validation_status))+ggplot2::geom_jitter(height=.15)+ggplot2::facet_wrap(~locus,scales="free_x")+ggplot2::theme_bw()+ggplot2::labs(x="Normalized rCRS position",y=NULL),"indel_positions")
cat(sprintf("Variant validation complete: %d Q20 SNVs; %d Q30-stable calls; %d candidate indels; %d manual-review rows\n",nrow(snv_validation),sum(snv_validation$phred30_call),nrow(indel_validation),nrow(manual_review)))
