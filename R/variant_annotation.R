feature_contains <- function(position,start,end,circular=FALSE,genome_length=16569L) {
  if(any(position<1L|position>genome_length))stop("Coordinate outside mitochondrial genome")
  if(isTRUE(circular)||start>end)position>=start|position<=end else position>=start&position<=end
}

annotate_position_features <- function(position,features,genome_length=16569L) {
  hit<-vapply(seq_len(nrow(features)),function(i)feature_contains(position,features$start[i],features$end[i],features$circular[i],genome_length),logical(1))
  x<-features[hit,,drop=FALSE]
  if(!nrow(x))return(data.frame(feature_type=NA_character_,feature_name=NA_character_,gene_symbol=NA_character_,region_annotation="intergenic_variant",overlapping_feature=NA_character_))
  genes<-unique(stats::na.omit(x$gene_symbol));genes<-genes[nzchar(genes)]
  data.frame(feature_type=paste(unique(x$feature_type),collapse=";"),feature_name=paste(unique(x$feature_name),collapse=";"),gene_symbol=if(length(genes))paste(genes,collapse=";")else NA_character_,region_annotation=if(any(x$feature_type=="control_region"))"control_region_variant"else if(any(x$feature_type=="CDS"))"coding_region_variant"else"noncoding_gene_variant",overlapping_feature=paste(unique(ifelse(is.na(x$gene_symbol),x$feature_name,x$gene_symbol)),collapse=";"))
}

standard_genetic_code <- function() {
  codons<-c("TTT","TTC","TTA","TTG","TCT","TCC","TCA","TCG","TAT","TAC","TAA","TAG","TGT","TGC","TGA","TGG","CTT","CTC","CTA","CTG","CCT","CCC","CCA","CCG","CAT","CAC","CAA","CAG","CGT","CGC","CGA","CGG","ATT","ATC","ATA","ATG","ACT","ACC","ACA","ACG","AAT","AAC","AAA","AAG","AGT","AGC","AGA","AGG","GTT","GTC","GTA","GTG","GCT","GCC","GCA","GCG","GAT","GAC","GAA","GAG","GGT","GGC","GGA","GGG")
  aa<-strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG","")[[1]]
  stats::setNames(aa,codons)
}

vertebrate_mitochondrial_code <- function(){x<-standard_genetic_code();x[c("ATA","TGA","AGA","AGG")]<-c("M","W","*","*");x}
translate_codon <- function(codon,mitochondrial=TRUE){codon<-toupper(codon);if(nchar(codon)!=3L||grepl("[^ACGT]",codon))return(NA_character_);unname((if(mitochondrial)vertebrate_mitochondrial_code()else standard_genetic_code())[codon])}

expected_mtcyb_protein <- function() paste0(
  "MTPMRKTNPLMKLINHSFIDLPTPSNISAWWNFGSLLGACLILQITTGLFLAMHYSPDASTAFSSIAHITRDVNYGWIIRYLHANGASMFFICLFLHIGRGL",
  "YYGSFLYSETWNIGIILLLATMATAFMGYVLPWGQMSFWGATVITNLLSAIPYIGTDLVQWIWGGYSVDSPTLTRFFTFHFILPFIIAALATLHLLFLHETG",
  "SNNPLGITSHSDKITFHPYYTIKDALGLLLFLLSLMTLTLFSPDLLGDPDNYTLANPLNTPPHIKPEWYFLFAYTILRSVPNKLGGVLALLLSILILAMIPIL",
  "HMSKQQSMMFRPLSQSLYWLLAADLLILTWIGGQPVSYPFTIIGQVASVLYFTTILILMPTISLIENKMLKWA")

validate_mtcyb_reference <- function(reference,start=14747L,end=15887L) {
  cds<-substring(reference,start,end)
  if(nchar(cds)!=1141L)stop("MT-CYB CDS length is not 1141 nt")
  codons<-substring(cds,seq(1L,1140L,3L),seq(3L,1140L,3L));protein<-paste0(vapply(codons,translate_codon,character(1)),collapse="")
  if(nchar(protein)!=380L||protein!=expected_mtcyb_protein())stop("MT-CYB reference translation differs from YP_003024038.1")
  if(substr(cds,1,3)!="ATG"||substr(cds,1141,1141)!="T")stop("Unexpected MT-CYB start or incomplete terminal stop")
  invisible(protein)
}

annotate_mtcyb_snv <- function(position,reference_base,alternate_base,reference,start=14747L,end=15887L) {
  if(nchar(reference_base)!=1L||nchar(alternate_base)!=1L||!reference_base%in%c("A","C","G","T")||!alternate_base%in%c("A","C","G","T"))stop("MT-CYB workflow accepts SNVs only")
  if(position<start||position>end)stop("MT-CYB position outside CDS")
  actual<-substring(reference,position,position);if(actual!=reference_base)stop("Reference allele mismatch")
  cpos<-position-start+1L
  if(cpos==1141L)return(data.frame(position_in_gene=cpos,coding_sequence_position=cpos,codon_number=381L,codon_position=1L,reference_codon="T(AA)",alternate_codon=paste0(alternate_base,"(AA)"),reference_amino_acid="*",alternate_amino_acid=NA_character_,protein_position=381L,protein_change="p.Ter381?",consequence="stop_lost"))
  codon_number<-(cpos-1L)%/%3L+1L;codon_position<-(cpos-1L)%%3L+1L;cs<-(codon_number-1L)*3L+1L
  cds<-substring(reference,start,end);rc<-substring(cds,cs,cs+2L);chars<-strsplit(rc,"",fixed=TRUE)[[1]];chars[codon_position]<-alternate_base;ac<-paste0(chars,collapse="")
  raa<-translate_codon(rc);aaa<-translate_codon(ac)
  consequence<-if(codon_number==1L&&raa=="M"&&aaa!="M")"start_lost"else if(raa!="*"&&aaa=="*")"stop_gained"else if(raa=="*"&&aaa!="*")"stop_lost"else if(raa==aaa)"synonymous"else if(raa!="*"&&aaa!="*")"missense"else"other_coding"
  aa3<-function(x)if(x=="*")"Ter"else x
  data.frame(position_in_gene=cpos,coding_sequence_position=cpos,codon_number=codon_number,codon_position=codon_position,reference_codon=rc,alternate_codon=ac,reference_amino_acid=raa,alternate_amino_acid=aaa,protein_position=codon_number,protein_change=sprintf("p.%s%d%s",aa3(raa),codon_number,aa3(aaa)),consequence=consequence)
}

match_external_annotation <- function(variant,snapshot,id_columns) {
  empty<-stats::setNames(as.list(rep(NA_character_,length(id_columns))),id_columns)
  if(!nrow(snapshot))return(as.data.frame(empty,stringsAsFactors=FALSE))
  exact<-snapshot$reference_position==variant$reference_position&snapshot$reference_base==variant$reference_base&snapshot$alternate_base==variant$alternate_base
  if(!any(exact))return(as.data.frame(empty,stringsAsFactors=FALSE))
  z<-snapshot[which(exact)[1],id_columns,drop=FALSE];z[]<-lapply(z,as.character);z
}

validate_frequency_table <- function(x){if(any(x$n_variant>x$n_callable,na.rm=TRUE)||any(x$variant_frequency>1,na.rm=TRUE))stop("Invalid callable denominator");invisible(TRUE)}
