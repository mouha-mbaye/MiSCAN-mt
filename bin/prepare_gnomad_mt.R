#!/usr/bin/env Rscript
args<-commandArgs(TRUE);if(length(args)!=3L)stop("Usage: prepare_gnomad_mt.R <bcftools-query.tsv> <rCRS.fasta> <output.tsv>")
x<-read.delim(args[1],header=FALSE,stringsAsFactors=FALSE,quote="",na.strings=c(".","NA"))
names(x)<-c("chrom","reference_position","reference_base","alternate_base","AN","AC_hom","AC_het","AF_hom","AF_het","hap_AF_hom","hap_AF_het")
x<-x[x$chrom=="chrM"&nchar(x$reference_base)==1L&nchar(x$alternate_base)==1L&x$reference_base%in%c("A","C","G","T")&x$alternate_base%in%c("A","C","G","T"),]
ref_lines<-readLines(args[2],warn=FALSE);ref<-toupper(paste(ref_lines[!grepl("^>",ref_lines)],collapse=""))
if(nchar(ref)!=16569L)stop("Unexpected rCRS length")
if(any(x$reference_position<1L|x$reference_position>16569L))stop("gnomAD position outside rCRS")
if(any(substring(ref,x$reference_position,x$reference_position)!=x$reference_base))stop("gnomAD REF differs from rCRS")
x$reference_accession<-"NC_012920.1"
x$gnomad_mt_AC<-x$AC_hom+x$AC_het;x$gnomad_mt_AN<-x$AN;x$gnomad_mt_AF<-x$gnomad_mt_AC/x$AN
x$gnomad_mt_homoplasmic_AF<-x$AF_hom;x$gnomad_mt_heteroplasmic_AF<-x$AF_het
x$gnomad_mt_haplogroup_frequencies<-paste0("hom=",x$hap_AF_hom,";het=",x$hap_AF_het)
out<-x[,c("reference_accession","reference_position","reference_base","alternate_base","gnomad_mt_AC","gnomad_mt_AN","gnomad_mt_AF","gnomad_mt_homoplasmic_AF","gnomad_mt_heteroplasmic_AF","gnomad_mt_haplogroup_frequencies")]
if(anyDuplicated(out[c("reference_accession","reference_position","reference_base","alternate_base")]))stop("Duplicate exact gnomAD allele")
out<-out[order(out$reference_position,out$reference_base,out$alternate_base),]
write.table(out,args[3],sep="\t",row.names=FALSE,quote=FALSE,na="NA")
