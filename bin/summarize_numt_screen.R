#!/usr/bin/env Rscript
required <- c("dplyr", "readr", "ggplot2")
missing <- required[!vapply(required, requireNamespace, quietly=TRUE,FUN.VALUE=logical(1))]
if(length(missing)) stop("Missing R packages: ",paste(missing,collapse=", "))
cmd <- commandArgs(trailingOnly=FALSE); fa <- grep("^--file=",cmd,value=TRUE)
script <- if(length(fa)) sub("^--file=","",fa[1]) else "bin/summarize_numt_screen.R"
root <- normalizePath(file.path(dirname(script),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"R","alignment.R")); source(file.path(root,"R","numt_screen.R"))
args <- commandArgs(trailingOnly=TRUE)
# BEGIN STUDY METADATA
source(file.path(root, "R", "study_metadata.R"))
study_runtime <- study_options(args)
args <- study_runtime$args
# END STUDY METADATA
if(!length(args) %in% c(5L,7L)) stop("Usage: summarize_numt_screen.R <trimmed_metrics.tsv> <alignment_summary.tsv> <rCRS.paf> <nuclear.paf> <output_dir> [--hit-window <bp>]")
metrics_path<-args[1]; mt_summary_path<-args[2]; mt_paf_path<-args[3]; nuclear_paf_path<-args[4]; out_dir<-args[5]
hit_window<-10000L
if(length(args)==7L){if(args[6]!="--hit-window") stop("Unknown option"); hit_window<-as.integer(args[7])}
for(p in c(metrics_path,mt_summary_path,mt_paf_path,nuclear_paf_path)) if(!file.exists(p)) stop("Missing input: ",p)
source(file.path(root, "R", "production_output_routing.R"))
routes <- production_output_routes(root, "numt_screen", out_dir)
out_dir <- routes$work
fig_dir<-file.path(out_dir,"figures"); public_dir<-routes$public
dir.create(fig_dir,recursive=TRUE,showWarnings=FALSE); dir.create(public_dir,recursive=TRUE,showWarnings=FALSE)
rd<-function(p) readr::read_tsv(p,show_col_types=FALSE,progress=FALSE,na=c("","NA"))
metrics<-rd(metrics_path); mt_summary<-rd(mt_summary_path)

# BEGIN STUDY METADATA
metrics <- study_apply_metadata(metrics, study_runtime$metadata)
# END STUDY METADATA
parse_paf <- function(path, prefix) {
 lines<-readLines(path,warn=FALSE); if(!length(lines)) return(data.frame())
 dplyr::bind_rows(lapply(lines,function(line){f<-strsplit(line,"\t",fixed=TRUE)[[1]]; tags<-f[-seq_len(12)]; cg<-get_paf_tag(tags,"cg","Z"); cc<-parse_cigar_counts(cg)
  data.frame(filename=paste0(sub("\\|.*$","",f[1]),".ab1"),query_name=f[1],query_length=as.integer(f[2]),
   query_start0=as.integer(f[3]),query_end0=as.integer(f[4]),strand=f[5],reference_name=f[6],
   reference_start=as.integer(f[8])+1L,reference_end=as.integer(f[9]),matches=as.integer(f[10]),
   block_length=as.integer(f[11]),mapping_quality=as.integer(f[12]),alignment_score=suppressWarnings(as.numeric(get_paf_tag(tags,"AS","i"))),
   alignment_type=get_paf_tag(tags,"tp","A"),cigar=cg,aligned_query_bases=cc[["query"]],
   identity_fraction=as.integer(f[10])/as.integer(f[11]),source=prefix)
 }))
}
mt_paf<-parse_paf(mt_paf_path,"mtDNA"); nuc_paf<-parse_paf(nuclear_paf_path,"nuclear")
is_primary<-function(x) is.na(x$alignment_type)|x$alignment_type!="S"
mt_primary<-mt_paf[is_primary(mt_paf),,drop=FALSE]; nuc_primary<-nuc_paf[is_primary(nuc_paf),,drop=FALSE]
nuc_secondary<-nuc_paf[!is.na(nuc_paf$alignment_type)&nuc_paf$alignment_type=="S",,drop=FALSE]
best_row<-function(x){if(!nrow(x)) return(NULL); score<-ifelse(is.na(x$alignment_score),-Inf,x$alignment_score); x[order(-score,-x$matches,-x$aligned_query_bases,-x$mapping_quality),,drop=FALSE][1,]}

rows<-lapply(seq_len(nrow(metrics)),function(i){m<-metrics[i,]; mt<-mt_summary[mt_summary$filename==m$filename,]; nx<-nuc_primary[nuc_primary$filename==m$filename,,drop=FALSE]; nb<-best_row(nx)
 nuc_count<-nrow(nx); sec_count<-sum(nuc_secondary$filename==m$filename)
 nuc_mapped<-!is.null(nb); mt_mapped<-nrow(mt)>0 && mt$alignment_status!="unmapped"
 complex<- (nrow(mt)>0 && mt$alignment_status=="multiple_primary_problem") || nuc_count>1L || (nuc_count>1L && length(unique(nx$strand))>1L)
 out<-data.frame(filename=m$filename,candidate_subject_id=m$candidate_subject_id,group=m$group,locus=m$locus,trimmed_length=m$trimmed_length,
  mtdna_mapped=mt_mapped,mtdna_reference_start=if(nrow(mt))mt$reference_start else NA,mtdna_reference_end=if(nrow(mt))mt$reference_end else NA,
  mtdna_aligned_query_bases=if(nrow(mt))mt$aligned_query_bases else NA,mtdna_query_coverage=if(nrow(mt))mt$query_coverage_fraction else NA,
  mtdna_identity=if(nrow(mt))mt$identity_fraction else NA,mtdna_mapq=if(nrow(mt))mt$mapping_quality else NA,mtdna_alignment_score=if(nrow(mt))mt$alignment_score else NA,
  nuclear_mapped=nuc_mapped,nuclear_reference_name=if(nuc_mapped)nb$reference_name else NA,nuclear_reference_start=if(nuc_mapped)nb$reference_start else NA,
  nuclear_reference_end=if(nuc_mapped)nb$reference_end else NA,nuclear_strand=if(nuc_mapped)nb$strand else NA,
  nuclear_aligned_query_bases=if(nuc_mapped)nb$aligned_query_bases else NA,nuclear_query_coverage=if(nuc_mapped)nb$aligned_query_bases/m$trimmed_length else NA,
  nuclear_identity=if(nuc_mapped)nb$identity_fraction else NA,nuclear_mapq=if(nuc_mapped)nb$mapping_quality else NA,
  nuclear_alignment_score=if(nuc_mapped)nb$alignment_score else NA,nuclear_primary_alignment_count=nuc_count,nuclear_secondary_alignment_count=sec_count,
  complex_alignment=complex)
 out$delta_identity<-safe_delta(out$mtdna_identity,out$nuclear_identity)
 out$delta_query_coverage<-safe_delta(out$mtdna_query_coverage,out$nuclear_query_coverage)
 out$delta_aligned_query_bases<-safe_delta(out$mtdna_aligned_query_bases,out$nuclear_aligned_query_bases)
 out$delta_alignment_score<-safe_delta(out$mtdna_alignment_score,out$nuclear_alignment_score)
 out$identity_class<-classify_identity(as.list(out),numt_default_parameters()); out
})
summary<-dplyr::bind_rows(rows)

nuclear_public<-function(x){if(!nrow(x))return(data.frame(filename=character(),reference_name=character(),reference_start=integer(),reference_end=integer(),strand=character(),aligned_query_bases=integer(),identity_fraction=numeric(),mapping_quality=integer(),alignment_score=numeric(),cigar=character())); x[c("filename","reference_name","reference_start","reference_end","strand","aligned_query_bases","identity_fraction","mapping_quality","alignment_score","cigar")]}
nuclear_primary_out<-nuclear_public(nuc_primary); nuclear_secondary_out<-nuclear_public(nuc_secondary)
suspect_classes<-c("nuclear_preferred","nuclear_only_detected","competitive_mt_nuclear","complex_alignment","uncertain")
suspect<-summary[summary$identity_class%in%suspect_classes,]
noninformative<-summary[summary$identity_class%in%c("too_short_to_interpret","unmapped_both","uncertain"),]

complex_names <- study_diagnostic_filenames(study_runtime$metadata, "numt")
segment_string<-function(x,ref=TRUE){if(!nrow(x))return(NA_character_); paste0(if(ref)paste0(x$reference_name,":",x$reference_start,"..",x$reference_end,"(",x$strand,")") else paste0(x$query_start0,"..",x$query_end0,"(",x$strand,")"),collapse=";")}
complex_review<-dplyr::bind_rows(lapply(complex_names,function(fn){mt<-mt_primary[mt_primary$filename==fn,];nu<-nuc_primary[nuc_primary$filename==fn,]
 data.frame(filename=fn,candidate_subject_id=summary$candidate_subject_id[match(fn,summary$filename)],
  mtdna_segments=segment_string(mt),mtdna_query_order=segment_string(mt,FALSE),nuclear_segments=segment_string(nu),
  nuclear_query_order=segment_string(nu,FALSE),nuclear_segment_overlaps_discordant_query=if(!nrow(nu)||!nrow(mt))FALSE else any(vapply(seq_len(nrow(nu)),function(i)any(nu$query_start0[i]<mt$query_end0 & nu$query_end0[i]>mt$query_start0),logical(1))),
  interpretation="Descriptive complex alignment; no automatic chimera or NUMT conclusion")
}))

# Cluster primary nuclear hits on each reference/locus within a configurable window.
hitmeta<-dplyr::left_join(nuc_primary,metrics[c("filename","candidate_subject_id","locus")],by="filename")
clusters<-list()
for(key in unique(paste(hitmeta$reference_name,hitmeta$locus,sep="\t"))){parts<-strsplit(key,"\t",fixed=TRUE)[[1]];x<-hitmeta[hitmeta$reference_name==parts[1]&hitmeta$locus==parts[2],];x<-x[order(x$reference_start),]
 if(!nrow(x))next; cid<-integer(nrow(x));k<-1L;end<-x$reference_end[1];cid[1]<-k
 if(nrow(x)>1)for(i in 2:nrow(x)){if(x$reference_start[i]>end+hit_window)k<-k+1L;cid[i]<-k;end<-max(end,x$reference_end[i])}
 x$cluster<-cid
 clusters[[length(clusters)+1L]]<-x|>dplyr::group_by(.data$reference_name,.data$locus,.data$cluster)|>dplyr::summarise(region_start=min(.data$reference_start),region_end=max(.data$reference_end),number_reads=dplyr::n_distinct(.data$filename),number_subjects=dplyr::n_distinct(.data$candidate_subject_id),median_identity=median(.data$identity_fraction),median_query_coverage=median(.data$aligned_query_bases/.data$query_length),.groups="drop")|>dplyr::select(-"cluster")
}
recurrent<-dplyr::bind_rows(clusters)|>dplyr::arrange(dplyr::desc(.data$number_reads),.data$reference_name,.data$region_start)

subject<-summary|>dplyr::group_by(.data$candidate_subject_id,.data$group,.data$locus)|>dplyr::summarise(number_reads=dplyr::n(),
 number_reads_mtdna_preferred=sum(.data$identity_class=="mitochondrial_preferred"),number_reads_nuclear_preferred=sum(.data$identity_class=="nuclear_preferred"),
 number_reads_competitive=sum(.data$identity_class=="competitive_mt_nuclear"),number_reads_mt_only=sum(.data$identity_class=="mt_only_detected"),
 number_reads_nuclear_only=sum(.data$identity_class=="nuclear_only_detected"),number_reads_uncertain=sum(.data$identity_class%in%c("uncertain","unmapped_both","too_short_to_interpret","complex_alignment")),
 subject_identity_status=subject_identity_status(.data$identity_class),notes="All technical reads retained; no consensus and no automatic exclusion",.groups="drop")

save_plot<-function(p,stem){ggplot2::ggsave(file.path(fig_dir,paste0(stem,".pdf")),p,width=8,height=6);ggplot2::ggsave(file.path(fig_dir,paste0(stem,".png")),p,width=8,height=6,dpi=300)}
both<-summary[summary$mtdna_mapped&summary$nuclear_mapped,]
if(nrow(both)){save_plot(ggplot2::ggplot(both,ggplot2::aes(.data$nuclear_identity,.data$mtdna_identity,color=.data$locus))+ggplot2::geom_point()+ggplot2::geom_abline(linetype="dotted")+ggplot2::theme_bw(),"mt_vs_nuclear_identity")
 save_plot(ggplot2::ggplot(both,ggplot2::aes(.data$nuclear_query_coverage,.data$mtdna_query_coverage,color=.data$locus))+ggplot2::geom_point()+ggplot2::geom_abline(linetype="dotted")+ggplot2::theme_bw(),"mt_vs_nuclear_query_coverage")
 score<-both[!is.na(both$delta_alignment_score),];if(nrow(score))save_plot(ggplot2::ggplot(score,ggplot2::aes(.data$delta_alignment_score,fill=.data$locus))+ggplot2::geom_histogram(bins=30,alpha=.6,position="identity")+ggplot2::geom_vline(xintercept=0,linetype="dotted")+ggplot2::theme_bw(),"delta_alignment_score")}
if(nrow(recurrent))save_plot(ggplot2::ggplot(recurrent,ggplot2::aes(.data$reference_name,.data$region_start,size=.data$number_reads,color=.data$locus))+ggplot2::geom_point()+ggplot2::coord_flip()+ggplot2::theme_bw()+ggplot2::labs(x="Nuclear reference",y="Region start"),"nuclear_hit_locations")

outputs<-list(numt_screen_summary.tsv=summary,nuclear_primary_alignments.tsv=nuclear_primary_out,nuclear_secondary_alignments.tsv=nuclear_secondary_out,suspect_reads.tsv=suspect,noninformative_reads.tsv=noninformative,complex_alignment_review.tsv=complex_review,recurrent_nuclear_hits.tsv=recurrent,subject_numt_summary.tsv=subject)
for(n in names(outputs)) production_write_output(routes, outputs[[n]], n)
cat(sprintf("NUMT screen summary complete: %d reads; %d nuclear mappings; %d suspect/complex classifications\n",nrow(summary),sum(summary$nuclear_mapped),nrow(suspect)))
