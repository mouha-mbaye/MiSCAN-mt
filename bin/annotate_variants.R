#!/usr/bin/env Rscript
required<-c("dplyr","readr","tidyr","ggplot2")
missing<-required[!vapply(required,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))];if(length(missing))stop("Missing packages: ",paste(missing,collapse=", "))
cmd<-commandArgs(FALSE);fa<-grep("^--file=",cmd,value=TRUE);script<-if(length(fa))sub("^--file=","",fa[1])else"bin/annotate_variants.R";root<-normalizePath(file.path(dirname(script),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"R","variant_annotation.R"))
args<-commandArgs(TRUE);if(length(args)!=12L)stop("Usage: annotate_variants.R <validated.tsv> <stability.tsv> <read_positions.tsv> <subject_calls.tsv> <indels.tsv> <features.tsv> <external_manifest.tsv> <dbsnp.tsv> <clinvar.tsv> <mitomap.tsv> <reference.fasta> <output_dir>")
names(args)<-c("validated","stability","read_positions","subject_calls","indels","features","external_manifest","dbsnp","clinvar","mitomap","reference","out");for(p in args[-12])if(!file.exists(p))stop("Missing input: ",p)
rd<-function(p)readr::read_tsv(p,show_col_types=FALSE,progress=FALSE,na=c("","NA"))
validated<-rd(args["validated"]);stability<-rd(args["stability"]);rp<-rd(args["read_positions"]);subject_calls<-rd(args["subject_calls"]);indels<-rd(args["indels"]);features<-rd(args["features"]);ext_manifest<-rd(args["external_manifest"]);dbsnp<-rd(args["dbsnp"]);clinvar<-rd(args["clinvar"]);mitomap<-rd(args["mitomap"])
snapshot_status <- function(resource, path) {
  row <- ext_manifest[ext_manifest$resource==resource,,drop=FALSE]
  if (nrow(row)!=1L || is.na(row$status) ||
      !row$status %in% c("downloaded", "manual_import_required", "not_available", "failed"))
    stop("Invalid annotation resource status for ", resource)
  if (row$status=="downloaded" &&
      !identical(unname(tools::sha256sum(path)), as.character(row$sha256)))
    stop("Annotation snapshot checksum mismatch for ", resource)
  row$status
}
dbsnp_status <- snapshot_status("dbSNP", args["dbsnp"])
clinvar_status <- snapshot_status("ClinVar", args["clinvar"])
mitomap_status <- snapshot_status("MITOMAP", args["mitomap"])
if (dbsnp_status!="downloaded") dbsnp <- dbsnp[0,]
if (clinvar_status!="downloaded") clinvar <- clinvar[0,]
if (mitomap_status!="downloaded") mitomap <- mitomap[0,]
reference<-paste0(readLines(args["reference"],warn=FALSE)[!grepl("^>",readLines(args["reference"],warn=FALSE))],collapse="")|>toupper();if(nchar(reference)!=16569L)stop("Unexpected rCRS length");validate_mtcyb_reference(reference)
source(file.path(root,"R","schema_compatibility.R"))
validated <- canonicalize_interpretation(validated)
required_cols<-c("variant_type","retained_for_interpretation","phred30_call");if(any(!required_cols%in%names(validated)))stop("Validated table lacks authoritative Step 8b fields")
main<-validated|>dplyr::filter(.data$variant_type=="substitution",.data$retained_for_interpretation,.data$phred30_call)
if(any(main$variant_type!="substitution")||any(!main$phred30_call))stop("Non-Q30 SNV in main annotation set")
if(any(main$reference_base!=substring(reference,main$reference_position,main$reference_position)))stop("Reference allele mismatch")
unique_variants<-main|>dplyr::distinct(.data$locus,.data$variant_label,.data$reference_position,.data$reference_base,.data$alternate_base)|>dplyr::arrange(.data$locus,.data$reference_position,.data$alternate_base)
if(any(unique_variants$reference_position<1|unique_variants$reference_position>16569))stop("Coordinate outside rCRS")

annotated<-dplyr::bind_rows(lapply(seq_len(nrow(unique_variants)),function(i){v<-unique_variants[i,];f<-annotate_position_features(v$reference_position,features)
  cyb<-if(v$locus=="MTCYB")annotate_mtcyb_snv(v$reference_position,v$reference_base,v$alternate_base,reference)else data.frame(position_in_gene=NA_integer_,coding_sequence_position=NA_integer_,codon_number=NA_integer_,codon_position=NA_integer_,reference_codon=NA_character_,alternate_codon=NA_character_,reference_amino_acid=NA_character_,alternate_amino_acid=NA_character_,protein_position=NA_integer_,protein_change=NA_character_,consequence=NA_character_)
  ds<-match_external_annotation(v,dbsnp,c("dbsnp_rs_id","dbsnp_ref","dbsnp_alt"));cv<-match_external_annotation(v,clinvar,c("clinvar_accession","clinvar_clinical_significance","clinvar_review_status","clinvar_condition"));mm<-match_external_annotation(v,mitomap,c("mitomap_variant_id_or_label","mitomap_frequency","mitomap_disease_association","mitomap_notes"))
  dplyr::bind_cols(v,f,cyb,ds,cv,mm)
}))|>dplyr::mutate(dbsnp_rs_id=dplyr::na_if(.data$dbsnp_rs_id,""),clinvar_present=!is.na(.data$clinvar_accession),mitomap_present=!is.na(.data$mitomap_variant_id_or_label),database_annotations=dplyr::case_when(.data$clinvar_present|.data$mitomap_present|!is.na(.data$dbsnp_rs_id)~"external_annotation_present",TRUE~"external_annotations_not_imported_or_absent"))
annotated$dbsnp_snapshot_status <- rep(dbsnp_status, nrow(annotated))
annotated$clinvar_snapshot_status <- rep(clinvar_status, nrow(annotated))
annotated$mitomap_snapshot_status <- rep(mitomap_status, nrow(annotated))
if (clinvar_status!="downloaded") annotated$clinvar_present[] <- NA
if (mitomap_status!="downloaded") annotated$mitomap_present[] <- NA
if(any(!is.na(annotated$dbsnp_rs_id)&(annotated$dbsnp_ref!=annotated$reference_base|annotated$dbsnp_alt!=annotated$alternate_base)))stop("Incompatible dbSNP allele match")

# Q30 callable denominator reconstructed from the same private observations; the
# authoritative SNV list itself remains the Step 8b retained for interpretation set.
candidate_positions<-unique_variants[c("locus","reference_position")]
rp2<-rp|>dplyr::semi_join(candidate_positions,by=c("locus","reference_position"))
q30_callable<-dplyr::bind_rows(lapply(split(rp2,paste(rp2$candidate_subject_id,rp2$locus,rp2$reference_position,sep="\t")),function(x){x<-x[!duplicated(x$filename),];good<-x$observed_base%in%c("A","C","G","T")&is.finite(x$base_quality)&x$base_quality>=30;alleles<-unique(x$observed_base[good]);data.frame(candidate_subject_id=x$candidate_subject_id[1],group=x$group[1],locus=x$locus[1],reference_position=x$reference_position[1],callable=length(alleles)==1L)}))
eligible<-subject_calls|>dplyr::distinct(.data$candidate_subject_id,.data$group,.data$locus)
groups<-eligible|>dplyr::distinct(.data$group,.data$locus)
freq_grid<-unique_variants|>dplyr::inner_join(groups,by="locus",relationship="many-to-many")
freq<-dplyr::bind_rows(lapply(seq_len(nrow(freq_grid)),function(i){v<-freq_grid[i,];e<-eligible[eligible$group==v$group&eligible$locus==v$locus,];c<-q30_callable[q30_callable$group==v$group&q30_callable$locus==v$locus&q30_callable$reference_position==v$reference_position&q30_callable$callable,];nvar<-dplyr::n_distinct(main$candidate_subject_id[main$group==v$group&main$locus==v$locus&main$variant_label==v$variant_label]);data.frame(locus=v$locus,variant_label=v$variant_label,reference_position=v$reference_position,reference_base=v$reference_base,alternate_base=v$alternate_base,group=v$group,n_eligible=nrow(e),n_callable=dplyr::n_distinct(c$candidate_subject_id),n_variant=nvar,variant_frequency=if(nrow(c))nvar/dplyr::n_distinct(c$candidate_subject_id)else NA_real_,callable_fraction=if(nrow(e))dplyr::n_distinct(c$candidate_subject_id)/nrow(e)else NA_real_)}))
validate_frequency_table(freq)
support<-stability|>dplyr::transmute(.data$locus,.data$variant_label,Q20_support=.data$n_subjects_Q20,Q25_support=.data$n_subjects_Q25,Q30_support=.data$n_subjects_Q30)
annotated<-annotated|>dplyr::left_join(support,by=c("locus","variant_label"))|>dplyr::mutate(retained_for_interpretation=TRUE)
freq<-freq|>dplyr::arrange(.data$locus,.data$reference_position,.data$alternate_base,.data$group)
annotated_group<-freq|>dplyr::left_join(annotated,by=c("locus","variant_label","reference_position","reference_base","alternate_base"))

sensitivity<-validated|>dplyr::filter(.data$variant_type=="substitution",.data$phred20_call,!.data$retained_for_interpretation)|>dplyr::distinct(.data$locus,.data$variant_label,.data$reference_position,.data$reference_base,.data$alternate_base,.data$phred20_call,.data$phred25_call,.data$phred30_call)
excluded_indels<-indels|>dplyr::distinct(.data$normalized_label,.data$variant_validation_status)|>dplyr::mutate(reason_not_annotated="candidate_indel_not_retained_for_interpretation")
protein<-annotated[annotated$locus=="MTCYB",]|>dplyr::rowwise()|>dplyr::mutate(groups_observed=paste(sort(unique(main$group[main$variant_label==.data$variant_label&main$locus=="MTCYB"])),collapse=";"),number_subjects_total=dplyr::n_distinct(main$candidate_subject_id[main$variant_label==.data$variant_label&main$locus=="MTCYB"]))|>dplyr::ungroup()|>dplyr::select(dplyr::all_of(c("variant_label","coding_sequence_position","codon_number","reference_codon","alternate_codon","protein_position","reference_amino_acid","alternate_amino_acid","protein_change","consequence","groups_observed","number_subjects_total")))|>dplyr::arrange(.data$coding_sequence_position,.data$alternate_codon)

conflicts<-dplyr::bind_rows(lapply(list(dbSNP=dbsnp,ClinVar=clinvar,MITOMAP=mitomap),function(s){
  if(!nrow(s))return(NULL)
  dplyr::bind_rows(lapply(seq_len(nrow(unique_variants)),function(i){
    v<-unique_variants[i,]
    x<-s[s$reference_position==v$reference_position&!(s$reference_base==v$reference_base&s$alternate_base==v$alternate_base),]
    if(!nrow(x))return(NULL)
    data.frame(variant_label=v$variant_label,reference_position=v$reference_position,expected_ref=v$reference_base,expected_alt=v$alternate_base,conflicting_records=nrow(x))
  }))
}),.id="resource")
if(!nrow(conflicts))conflicts<-data.frame(resource=character(),variant_label=character(),reference_position=integer(),expected_ref=character(),expected_alt=character(),conflicting_records=integer())
source(file.path(root, "R", "production_output_routing.R"))
routes <- production_output_routes(root, "variant_annotation", args["out"])
out<-routes$work;fig<-file.path(out,"figures");pub<-routes$public;dir.create(fig,recursive=TRUE,showWarnings=FALSE);dir.create(pub,recursive=TRUE,showWarnings=FALSE)
write_both<-function(x,n) production_write_output(routes,x,n)
write_both(annotated,"unique_variant_annotation.tsv");write_both(freq,"variant_group_frequencies.tsv");write_both(annotated_group,"annotated_validated_SNVs.tsv");write_both(protein,"MTCYB_protein_variants.tsv");write_both(sensitivity,"sensitivity_SNVs.tsv");write_both(excluded_indels,"excluded_indels_for_annotation.tsv");write_both(conflicts,"external_annotation_conflicts.tsv")
feature_sha<-trimws(strsplit(system2("sha256sum",args["features"],stdout=TRUE)," ",fixed=TRUE)[[1]][1]);release_col<-if("release_or_snapshot"%in%names(ext_manifest))"release_or_snapshot"else"version_or_release";manifest<-data.frame(reference_accession="NC_012920.1",reference_sha256="fc392cde8e63b4d2e3a870bb97cc0626dea33d46dfb8abdebffada040f42ec92",feature_snapshot=basename(args["features"]),feature_sha256=feature_sha,analytical_scenario="primary",mott_cutoff=0.02,publication_threshold="Q30",translation_table="NCBI vertebrate mitochondrial code 2",external_resource_status=paste(paste(ext_manifest$resource,ext_manifest[[release_col]],sep="="),collapse=";"),analysis_date=format(Sys.Date(),"%Y-%m-%d"));write_both(manifest,"annotation_manifest.tsv")
savep<-function(p,n,w=9,h=6){ggplot2::ggsave(file.path(fig,paste0(n,".png")),p,width=w,height=h,dpi=300);ggplot2::ggsave(file.path(fig,paste0(n,".pdf")),p,width=w,height=h);ggplot2::ggsave(file.path(pub,paste0(n,".png")),p,width=w,height=h,dpi=300);ggplot2::ggsave(file.path(pub,paste0(n,".pdf")),p,width=w,height=h)}
savep(ggplot2::ggplot(freq[freq$locus=="DLOOP"&freq$n_variant>0,],ggplot2::aes(.data$reference_position,.data$variant_frequency,color=.data$group,size=.data$n_variant))+ggplot2::geom_point()+ggplot2::theme_bw()+ggplot2::labs(x="rCRS position",y="Descriptive variant frequency"),"validated_SNV_map_DLOOP")
savep(ggplot2::ggplot(annotated_group[annotated_group$locus=="MTCYB"&annotated_group$n_variant>0,],ggplot2::aes(.data$coding_sequence_position,.data$variant_frequency,color=.data$consequence,shape=.data$group))+ggplot2::geom_point(size=3)+ggplot2::theme_bw()+ggplot2::labs(x="Position in MT-CYB CDS",y="Descriptive variant frequency"),"validated_SNV_map_MTCYB")
savep(ggplot2::ggplot(dplyr::count(protein,.data$consequence),ggplot2::aes(.data$consequence,.data$n,fill=.data$consequence))+ggplot2::geom_col()+ggplot2::theme_bw()+ggplot2::theme(legend.position="none")+ggplot2::labs(x=NULL,y="Unique MT-CYB SNVs"),"MTCYB_consequence_counts")
heat<-freq|>dplyr::mutate(label=factor(.data$variant_label,levels=rev(unique(.data$variant_label))))
savep(ggplot2::ggplot(heat,ggplot2::aes(.data$group,.data$label,fill=.data$variant_frequency))+ggplot2::geom_tile()+ggplot2::facet_grid(locus~.,scales="free_y",space="free_y")+ggplot2::scale_fill_viridis_c(na.value="grey90")+ggplot2::theme_bw()+ggplot2::labs(x=NULL,y=NULL,fill="Frequency"),"validated_SNV_frequency_heatmap",8,12)
imported_count<-if("status"%in%names(ext_manifest))sum(ext_manifest$status=="downloaded")else sum(ext_manifest[[release_col]]!="NOT_IMPORTED")
cat(sprintf("Variant annotation complete: %d unique Q30 SNVs (%d DLOOP, %d MTCYB); external snapshots imported: %d\n",nrow(annotated),sum(annotated$locus=="DLOOP"),sum(annotated$locus=="MTCYB"),imported_count))
