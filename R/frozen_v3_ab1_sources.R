# Source: R/heteroplasmy_screen.R:1-1
safe_ratio <- function(a,b) ifelse(is.finite(a)&is.finite(b)&b>0,a/b,NA_real_)

# Source: R/heteroplasmy_screen.R:3-16
peak_signal_metrics <- function(trace, peak_location, called_base, alignment_window=5L,
                                noise_window=20L, exclusion_window=3L) {
  if(!is.matrix(trace)||!all(c("A","C","G","T")%in%colnames(trace)))stop("Trace must contain A/C/G/T channels")
  p<-as.integer(peak_location);if(p<1L||p>nrow(trace))stop("Invalid peak location")
  center<-as.numeric(trace[p,c("A","C","G","T")]);names(center)<-c("A","C","G","T")
  ranked<-order(center,decreasing=TRUE);major<-names(center)[ranked[1L]];minor<-names(center)[ranked[2L]]
  major_height<-center[[major]];minor_height<-center[[minor]]
  candidates<-setdiff(names(center),major);lo<-max(1L,p-alignment_window);hi<-min(nrow(trace),p+alignment_window)
  maxima<-vapply(candidates,function(b)max(trace[lo:hi,b],na.rm=TRUE),numeric(1));neighbor_base<-names(which.max(maxima));neighbor_height<-maxima[[neighbor_base]];neighbor_at<-which.max(trace[lo:hi,neighbor_base])+lo-1L
  nlo<-max(1L,p-noise_window);nhi<-min(nrow(trace),p+noise_window);outside<-setdiff(nlo:nhi,max(1L,p-exclusion_window):min(nrow(trace),p+exclusion_window));secondary<-setdiff(c("A","C","G","T"),major)
  background<-if(length(outside))median(as.numeric(trace[outside,secondary,drop=FALSE]),na.rm=TRUE)else NA_real_
  local_signal<-median(rowSums(trace[nlo:nhi,c("A","C","G","T"),drop=FALSE]),na.rm=TRUE)
  data.frame(called_base=called_base,major_base=major,minor_base=minor,major_peak_height=major_height,minor_peak_height=minor_height,minor_peak_fraction=safe_ratio(minor_height,major_height+minor_height),minor_to_major_ratio=safe_ratio(minor_height,major_height),exact_PLOC_minor_peak_fraction=safe_ratio(minor_height,major_height+minor_height),exact_PLOC_minor_to_major_ratio=safe_ratio(minor_height,major_height),peak_location=p,neighbor_peak_base=neighbor_base,neighbor_peak_maximum=neighbor_height,neighbor_peak_offset=neighbor_at-p,neighbor_to_major_ratio=safe_ratio(neighbor_height,major_height),local_peak_displacement_warning=neighbor_at!=p,secondary_peak_offset=neighbor_at-p,local_signal_median=local_signal,local_secondary_background=background,local_noise_ratio=safe_ratio(background,major_height),background_to_exact_minor_ratio=safe_ratio(background,minor_height),stringsAsFactors=FALSE)
}

# Source: R/heteroplasmy_screen.R:18-23
flank_quality_metrics <- function(quality,index,flank=5L) {
  take<-function(ix)if(length(ix))median(quality[ix],na.rm=TRUE)else NA_real_;n<-length(quality)
  left<-if(index>1L)seq.int(max(1L,index-flank),index-1L)else integer();right<-if(index<n)seq.int(index+1L,min(n,index+flank))else integer()
  local<-max(1L,index-flank):min(n,index+flank)
  data.frame(base_quality=quality[index],left_flank_quality=take(left),right_flank_quality=take(right),local_median_quality=take(local))
}

# Source: R/patient_heteroplasmy_screen.R:12-12
p1_bind <- function(x) { x<-Filter(function(z) !is.null(z)&&nrow(z)>0L,x); if(!length(x))return(data.frame());do.call(rbind,x) }

# Source: R/patient_heteroplasmy_screen.R:64-83
p1_projection <- function(a,trim_start,trimmed_length) {
  empty<-data.frame(reference_position=integer(),called_base_index=integer(),orientation=character(),projected=logical())
  if(!nrow(a))return(empty)
  if(any(a$qlength!=trimmed_length)||anyNA(a$cigar))stop("Historical alignment/trim length mismatch")
  z<-p1_bind(lapply(seq_len(nrow(a)),function(i) {
    b<-a[i,];q0<-if(b$strand=="-")b$qlength-b$qend else b$qstart
    x<-cigar_position_states(b$cigar,q0,b$rstart)
    x<-x[x$base_covered & x$reference_callable,,drop=FALSE]
    if(!nrow(x))return(NULL)
    idx<-if(b$strand=="-") b$qlength-x$aligned_query_position+1L else x$aligned_query_position
    if(any(idx<1L|idx>trimmed_length))stop("Projection outside persisted trim")
    data.frame(reference_position=x$reference_position,called_base_index=idx+trim_start-1L,orientation=b$strand)
  }))
  if(!nrow(z))return(empty)
  if(any(z$reference_position<1L|z$reference_position>16569L))stop("Non-rCRS projection")
  # No forced mappings: conflicting or repeated indices remain non-callable.
  z$projected<-!(duplicated(z$reference_position)|duplicated(z$reference_position,fromLast=TRUE)|
    duplicated(z$called_base_index)|duplicated(z$called_base_index,fromLast=TRUE))
  z
}

# Source: R/patient_heteroplasmy_screen.R:85-101
p1_events <- function(td,projection,reference,frozen,metadata) {
  if(!nrow(projection))return(data.frame())
  pp<-projection$called_base_index[projection$projected]
  lo<-if(length(pp))min(pp) else NA_real_;hi<-if(length(pp))max(pp) else NA_real_
  read_mean<-if(length(pp))mean(td$qualities[unique(pp)],na.rm=TRUE) else NA_real_
  p1_bind(lapply(seq_len(nrow(projection)),function(j) {
    p<-projection[j,];idx<-p$called_base_index
    sig<-peak_signal_metrics(td$trace,td$peak_locations[idx],td$called_bases[idx],
      frozen$neighborhood_QC$window_points,frozen$background_QC$window_points,frozen$background_QC$exclusion_points)
    qual<-flank_quality_metrics(td$qualities,idx,5L)
    rep<-detect_repeat_context(reference,p$reference_position,10L,4L,3L)
    cbind(metadata[,setdiff(names(metadata),"orientation"),drop=FALSE],p,reference_base=substring(reference,p$reference_position,p$reference_position),
      base_quality=td$qualities[idx],local_median_quality=qual$local_median_quality,
      read_analysis_region_mean_quality=read_mean,distance_from_analysis_edge=min(idx-lo,hi-idx),
      repeat_context=rep$repeat_context,is_repeat_region=rep$is_repeat_region,sig)
  }))
}

# Source: R/castillo_frozen_v3_execution.R:126-145
castillo_b4c_parse_paf <- function(lines) {
  if (!length(lines)) return(data.frame())
  rows <- lapply(lines, function(line) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    if (length(fields) < 12L) stop("Malformed minimap2 PAF record")
    tags <- fields[-seq_len(12L)]
    data.frame(
      query_id = fields[[1L]], query_length = as.integer(fields[[2L]]),
      query_start0 = as.integer(fields[[3L]]), query_end0 = as.integer(fields[[4L]]),
      orientation = fields[[5L]], reference_name = fields[[6L]],
      reference_length = as.integer(fields[[7L]]), reference_start0 = as.integer(fields[[8L]]),
      reference_end0 = as.integer(fields[[9L]]), n_matches = as.integer(fields[[10L]]),
      alignment_block_length = as.integer(fields[[11L]]), mapq = as.integer(fields[[12L]]),
      cigar = get_paf_tag(tags, "cg", "Z"), alignment_type = get_paf_tag(tags, "tp", "A"),
      alignment_score = suppressWarnings(as.numeric(get_paf_tag(tags, "AS", "i"))),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# Source: R/castillo_frozen_v3_execution.R:177-182
castillo_b4c_complement <- function(base) {
  map <- c(A = "T", C = "G", G = "C", T = "A", N = "N")
  out <- unname(map[toupper(as.character(base))])
  out[is.na(out)] <- NA_character_
  out
}

# Source: R/castillo_frozen_v3_execution.R:184-186
castillo_b4c_canonical_base <- function(base, orientation) {
  ifelse(orientation == "-", castillo_b4c_complement(base), as.character(base))
}

