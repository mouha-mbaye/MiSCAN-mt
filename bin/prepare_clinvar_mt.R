#!/usr/bin/env Rscript
args<-commandArgs(TRUE);if(length(args)!=2L)stop("Usage: prepare_clinvar_mt.R <clinvar-mt-query.tsv> <output.tsv>")
x<-read.delim(args[1],header=FALSE,stringsAsFactors=FALSE,quote="",comment.char="",na.strings=".")
names(x)<-c("chrom","reference_position","reference_base","alternate_base","clinvar_variation_id","clinvar_allele_id","dbsnp_rs_id","clinvar_accession","clinvar_clinical_significance","clinvar_review_status","clinvar_condition","clinvar_hgvs")
x<-x[nchar(x$reference_base)==1L&nchar(x$alternate_base)==1L,]
x$reference_accession<-"NC_012920.1";x$clinvar_last_evaluated<-NA_character_
x<-x[,c("reference_accession","reference_position","reference_base","alternate_base","clinvar_variation_id","clinvar_allele_id","dbsnp_rs_id","clinvar_accession","clinvar_clinical_significance","clinvar_review_status","clinvar_condition","clinvar_last_evaluated","clinvar_hgvs")]
x<-x[order(x$reference_position,x$reference_base,x$alternate_base,x$clinvar_variation_id),]
write.table(x,args[2],sep="\t",row.names=FALSE,quote=FALSE,na="NA")
