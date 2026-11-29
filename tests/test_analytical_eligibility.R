#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=FALSE);fa<-grep("^--file=",args,value=TRUE);script<-if(length(fa))sub("^--file=","",fa[1])else"tests/test_analytical_eligibility.R"
root<-normalizePath(file.path(dirname(script),".."),mustWork=TRUE);source(file.path(root,"R","analytical_eligibility.R"))
cfg<-read_simple_yaml(file.path(root,"config","analytical_eligibility.yml")); stopifnot(cfg$trimming$primary_cutoff==.05)
mk<-function(filename="r1",group="cancer",mt=TRUE,nuc=FALSE,mi=.99,mc=.9,ml=300,ms=600,ni=NA,nc=NA,nl=NA,ns=NA,len=350,complex=FALSE,locus="MTCYB")data.frame(filename=filename,group=group,locus=locus,trimmed_length=len,mtdna_mapped=mt,mtdna_identity=mi,mtdna_query_coverage=mc,mtdna_aligned_query_bases=ml,mtdna_alignment_score=ms,nuclear_mapped=nuc,nuclear_identity=ni,nuclear_query_coverage=nc,nuclear_aligned_query_bases=nl,nuclear_alignment_score=ns,delta_identity=mi-ni,delta_query_coverage=mc-nc,delta_aligned_query_bases=ml-nl,complex_alignment=complex)
ev<-function(x,s="primary")evaluate_subject_eligibility(x,cfg$scenarios[[s]],cfg$nuclear_competition,cfg$multiple_reads)
stopifnot(ev(mk())$analytical_status=="eligible_mtDNA")
stopifnot(ev(mk(nuc=TRUE,ni=1,nc=1,nl=350,ns=700,mi=.97,mc=.7,ml=250))$analytical_status=="excluded_nuclear_signal")
stopifnot(ev(mk(mt=FALSE,nuc=TRUE,mi=NA,mc=NA,ml=NA,ms=NA,ni=.99,nc=.9,nl=300,ns=600))$analytical_status=="excluded_nuclear_signal")
stopifnot(ev(mk(complex=TRUE))$analytical_status=="excluded_complex_alignment")
stopifnot(ev(mk(len=20,ml=20,mc=.9))$analytical_status=="insufficient_information")
stopifnot(ev(rbind(mk("a"),mk("b")))$analytical_status=="eligible_mtDNA")
conf<-rbind(mk("a"),mk("b",mt=FALSE,nuc=TRUE,mi=NA,mc=NA,ml=NA,ms=NA,ni=.99,nc=.9,nl=300,ns=600));stopifnot(ev(conf)$analytical_status=="excluded_conflicting_reads")
stopifnot(ev(mk(group="cancer"))$analytical_status==ev(mk(group="control"))$analytical_status)
for(x in list(mk(),mk(mi=.975,mc=.5,ml=150),conf,mk(len=20))){a<-vapply(c("strict","primary","permissive"),function(s)ev(x,s)$analytical_status=="eligible_mtDNA",logical(1));stopifnot(!(a[1]&&!a[2]),!(a[2]&&!a[3]))}
stopifnot(identical(ev(mk()),ev(mk())))
cat("All analytical eligibility tests passed\n")
