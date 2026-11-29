#!/usr/bin/env Rscript
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), ".."))
source(file.path(root,"R","variant_calling.R"))
ref <- paste0(rep("ACGT", 5), collapse="")
aln <- function(strand="+", cigar="4M", qstart=0L, qend=4L, rstart=0L, rend=4L)
  list(read_id="r1",strand=strand,cigar=cigar,qstart=qstart,qend=qend,rstart=rstart,rend=rend)
call <- function(a=aln(), seq="ACGT", q=rep(30,4), reference=ref)
  alignment_to_observations(a,seq,q,reference,20,nchar(reference))

# Forward substitution and reference calls.
x <- call(seq="AGGT")$position
stopifnot(x$call_status[1]=="reference", x$call_status[2]=="variant", x$variant_label[2]=="m.2C>G")
# Reverse strand: original AGGT is traversed backwards and complemented;
# its second raw base creates a mismatch at reference position 3.
x <- call(aln("-"), seq="AGGT")$position
stopifnot(x$call_status[1]=="reference", x$call_status[3]=="variant", x$observed_base[3]=="C")
# Low-quality mismatches and IUPAC observations are not definitive.
stopifnot(call(seq="AGGT",q=c(30,10,30,30))$position$call_status[2]=="low_quality")
stopifnot(call(seq="ANGT")$position$call_status[2]=="ambiguous")
# Insertion and deletion.
x <- call(aln(cigar="2M1I2M",qend=5L,rend=4L),seq="ACTGT",q=rep(30,5))
stopifnot(nrow(x$insertion)==1L, x$insertion$variant_label=="m.2C>CT")
x <- call(aln(cigar="2M1D1M",qend=3L,rend=4L),seq="ACT",q=rep(30,3))$position
stopifnot(x$call_status[3]=="deletion", x$variant_label[3]=="m.3del")
# Circular D-loop split segments map 16569 then 1 without out-of-range coordinates.
circ <- paste0(rep("A",16569),collapse="")
a <- list(read_id="c",strand="+",cigar="1M",qstart=0L,qend=1L,rstart=16568L,rend=16569L)
b <- list(read_id="c",strand="+",cigar="1M",qstart=1L,qend=2L,rstart=0L,rend=1L)
stopifnot(call(a,"AA",c(30,30),circ)$position$reference_position==16569L,
          call(b,"AA",c(30,30),circ)$position$reference_position==1L)
# Multiple-read concordance, one callable plus non-callable, and discordance.
p <- call(seq="AGGT")$position[2,]; p2 <- p; p2$read_id <- "r2"
stopifnot(reconcile_position(rbind(p,p2))$call_status=="variant")
p2$call_status <- "low_quality"; stopifnot(reconcile_position(rbind(p,p2))$call_status=="variant")
p2$call_status <- "reference"; p2$observed_base <- "C"
stopifnot(reconcile_position(rbind(p,p2))$call_status=="discordant")
# Callable denominators exclude low quality.
d <- rbind(data.frame(call_status=c("reference","variant","low_quality"),subject_base=c("C","G","G")))
s <- summarize_variant_denominator(d,"G"); stopifnot(s$n_callable==2L,s$n_variant==1L,s$variant_frequency==0.5)
# Eligibility filtering is an upstream exact-set operation, tested synthetically.
eligible <- data.frame(id=c("s1","s2"),scenario=c("primary","strict"),status=c("eligible_mtDNA","eligible_mtDNA"))
stopifnot(identical(eligible$id[eligible$scenario=="primary" & eligible$status=="eligible_mtDNA"],"s1"))
# Reference validation succeeds and fails loudly.
validate_reference_bases(data.frame(reference_position=1L,reference_base="A"),ref)
bad <- try(validate_reference_bases(data.frame(reference_position=1L,reference_base="C"),ref),silent=TRUE)
stopifnot(inherits(bad,"try-error"))
cat("All variant-calling tests passed\n")
