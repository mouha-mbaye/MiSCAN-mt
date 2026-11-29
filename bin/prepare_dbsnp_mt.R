#!/usr/bin/env Rscript
args<-commandArgs(TRUE);if(length(args)!=3L)stop("Usage: prepare_dbsnp_mt.R <refsnp-chrMT.json.bz2> <rCRS.fasta> <output.tsv>")
if(!requireNamespace("jsonlite",quietly=TRUE))stop("Missing R package: jsonlite")
ref_lines<-readLines(args[2],warn=FALSE);ref<-toupper(paste(ref_lines[!grepl("^>",ref_lines)],collapse=""));if(nchar(ref)!=16569L)stop("Unexpected rCRS length")
con<-bzfile(args[1],"rt");on.exit(close(con));rows<-list();i<-0L
repeat{
  lines<-readLines(con,n=1000L,warn=FALSE);if(!length(lines))break
  for(line in lines){z<-jsonlite::fromJSON(line,simplifyVector=FALSE);placements<-z$primary_snapshot_data$placements_with_allele
    for(p in placements){if(!identical(p$seq_id,"NC_012920.1")||!isTRUE(p$is_ptlp))next
      for(a in p$alleles){s<-a$allele$spdi;if(is.null(s)||!identical(s$seq_id,"NC_012920.1"))next
        dr<-s$deleted_sequence;ins<-s$inserted_sequence;if(nchar(dr)!=1L||nchar(ins)!=1L||dr==ins||!dr%in%c("A","C","G","T")||!ins%in%c("A","C","G","T"))next
        i<-i+1L;rows[[i]]<-data.frame(reference_accession="NC_012920.1",reference_position=as.integer(s$position)+1L,reference_base=dr,alternate_base=ins,dbsnp_rs_id=paste0("rs",z$refsnp_id),stringsAsFactors=FALSE)
      }
    }
  }
}
if(!length(rows))stop("No NC_012920.1 SNVs found in dbSNP JSON")
x<-do.call(rbind,rows);if(any(x$reference_position<1L|x$reference_position>16569L))stop("dbSNP position outside rCRS")
if(any(substring(ref,x$reference_position,x$reference_position)!=x$reference_base))stop("dbSNP REF differs from rCRS")
key<-paste(x$reference_accession,x$reference_position,x$reference_base,x$alternate_base,sep=":")
out<-do.call(rbind,lapply(split(seq_len(nrow(x)),key),function(ix){z<-x[ix[1],,drop=FALSE];z$dbsnp_rs_id<-paste(sort(unique(x$dbsnp_rs_id[ix])),collapse="|");z}))
out<-out[order(out$reference_position,out$reference_base,out$alternate_base),]
if(anyDuplicated(out[c("reference_accession","reference_position","reference_base","alternate_base")]))stop("Duplicate exact dbSNP allele after collapse")
write.table(out,args[3],sep="\t",row.names=FALSE,quote=FALSE,na="NA")
