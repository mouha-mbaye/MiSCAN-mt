# Public integration for the locked Frozen v3 metric and decision functions.
frozen_ab1_projection <- function(lines, id, locus, trim, genome_length) {
  empty <- function(reason) list(positions=p1_projection(data.frame(), 1L, 0L), status=reason)
  if (!length(lines)) return(empty("NO_MITOCHONDRIAL_ALIGNMENT"))
  paf <- castillo_b4c_parse_paf(lines)
  if (anyNA(paf$query_id) || any(paf$query_id != id)) stop("PAF query does not match the trace")
  primary <- which(is.na(paf$alignment_type) | paf$alignment_type == "P")
  if (!length(primary)) return(empty("NO_PRIMARY_ALIGNMENT"))
  a <- paf[primary, , drop=FALSE]
  if (!all(a$reference_name == "NC_012920.1") || !all(a$reference_length == genome_length) ||
      !all(a$query_length == trim$length) || !all(a$orientation %in% c("+", "-")) ||
      !all(a$query_start0 >= 0 & a$query_start0 <= a$query_end0 & a$query_end0 <= trim$length) ||
      !all(a$reference_start0 >= 0 & a$reference_start0 < a$reference_end0 &
           a$reference_end0 <= genome_length) ||
      !all(grepl("^([1-9][0-9]*[M=XIDN])+$", a$cigar)))
    stop("Invalid primary PAF coordinates or CIGAR")
  for (j in seq_len(nrow(a))) {
    lengths <- parse_cigar_counts(a$cigar[j])
    if (lengths[["query"]] != a$query_end0[j] - a$query_start0[j] ||
        lengths[["reference"]] != a$reference_end0[j] - a$reference_start0[j])
      stop("Primary PAF span differs from CIGAR")
  }
  if (nrow(a) > 1L) {
    # A single rotated hit may be split across rCRS position 1 by the native aligner.
    tags <- lapply(lines[primary], function(line) strsplit(line, "\t", fixed=TRUE)[[1]][-seq_len(12L)])
    tag <- function(key, type) vapply(tags, get_paf_tag, "", tag=key, type=type)
    parent <- tag("oc", "Z")
    piece <- suppressWarnings(as.integer(tag("op", "i")))
    total <- suppressWarnings(as.integer(tag("on", "i")))
    if (locus != "DLOOP" || nrow(a) != 2L || length(unique(a$orientation)) != 1L ||
        anyNA(parent) || !all(nzchar(parent)) || length(unique(parent)) != 1L ||
        anyNA(total) || !all(total == 2L) || !identical(sort(piece), 1:2) ||
        !any(a$reference_start0 == 0L) || !any(a$reference_end0 == genome_length))
      return(empty("AMBIGUOUS_PRIMARY_ALIGNMENT"))
  }
  old <- data.frame(qlength=a$query_length, qstart=a$query_start0, qend=a$query_end0,
    strand=a$orientation, rstart=a$reference_start0, cigar=a$cigar)
  positions <- p1_projection(old, trim$start, trim$length)
  list(positions=positions, status=if (any(positions$projected)) "PROJECTED" else "NO_UNIQUE_PROJECTION")
}

frozen_ab1_events <- function(td, projection, trim, target, metadata, reference, frozen) {
  idx <- seq_along(td$called_bases)
  in_trim <- if (trim$length > 0L) idx >= trim$start & idx <= trim$end else rep(FALSE, length(idx))
  fields <- list(event_id=paste0(metadata$filename, ":", idx), trace_id=metadata$filename,
    candidate_subject_id=metadata$candidate_subject_id, group=metadata$group, locus=metadata$locus,
    called_base_index=idx, abif_ploc0=td$peak_locations-1L, peak_location=td$peak_locations,
    base_quality=td$qualities, called_base=td$called_bases, dye_order=td$dye_order,
    retained=in_trim, reference_position=NA_integer_, orientation=NA_character_, reference_base=NA_character_,
    local_median_quality=NA_real_, read_analysis_region_mean_quality=NA_real_, distance_from_analysis_edge=NA_real_,
    exact_PLOC_minor_peak_fraction=NA_real_, background_to_exact_minor_ratio=NA_real_,
    repeat_context=NA_character_, is_repeat_region=NA, major_base=NA_character_, minor_base=NA_character_,
    major_peak_height=NA_real_, minor_peak_height=NA_real_, local_secondary_background=NA_real_,
    exact_PLOC_minor_to_major_ratio=NA_real_, canonical_called_base=NA_character_,
    canonical_major_base=NA_character_, canonical_minor_base=NA_character_,
    analysis_scope=FALSE, projection_status=ifelse(in_trim, projection$status, "OUTSIDE_TRIM"))
  events <- as.data.frame(lapply(fields, rep_len, length.out=length(idx)), stringsAsFactors=FALSE)
  positions <- projection$positions
  if (!nrow(positions)) return(events)
  bad <- positions$called_base_index[!positions$projected]
  events$projection_status[in_trim] <- "UNPROJECTED_BASE"
  events$projection_status[bad] <- "AMBIGUOUS_PROJECTION"
  good <- positions[positions$projected, , drop=FALSE]
  if (!nrow(good)) return(events)
  # The historical helper computes the regional mean and edges over the unique
  # projection. The configured locus limits screening, while that regional
  # metric retains its original definition.
  metrics <- p1_events(td, good, reference, frozen, metadata)
  j <- metrics$called_base_index
  for (field in intersect(names(events), names(metrics))) events[j, field] <- metrics[[field]]
  events$canonical_called_base[j] <- ifelse(metrics$orientation == "-",
    complement_base(metrics$called_base), metrics$called_base)
  for (base in c("major_base", "minor_base")) {
    out <- paste0("canonical_", base)
    events[j, out] <- castillo_b4c_canonical_base(metrics[[base]], metrics$orientation)
  }
  pos <- good$reference_position
  scope <- if (target$start <= target$end) pos >= target$start & pos <= target$end else
    pos >= target$start | pos <= target$end
  events$analysis_scope[j] <- scope
  events$projection_status[j] <- ifelse(scope, "PROJECTED", "OUTSIDE_LOCUS")
  events
}

frozen_ab1_decisions <- function(e, frozen, lock_sha) {
  d <- frozen_v3_detection_scoped(e, frozen, e$analysis_scope)
  names(d)[names(d) == "high"] <- "high_confidence"
  if (anyNA(d$callable) || anyNA(d$candidate) || anyNA(d$high_confidence))
    stop("Incomplete Frozen v3 decisions")
  status <- ifelse(e$projection_status %in% c("OUTSIDE_TRIM", "OUTSIDE_LOCUS"), "NOT_ANALYZED",
    ifelse(!e$analysis_scope, "NOT_PROJECTABLE",
      ifelse(!d$callable, "NOT_EVALUABLE",
        ifelse(d$high_confidence, "HIGH_CONFIDENCE", ifelse(d$candidate, "CANDIDATE", "NON_CANDIDATE")))))
  reason <- ifelse(!e$analysis_scope, e$projection_status,
    ifelse(!d$trace_quality | !d$base_gate, "LOCKED_QUALITY_GATE",
      ifelse(!d$edge, "LOCKED_EDGE_GATE",
        ifelse(d$high_confidence, "LOCKED_HIGH_CONFIDENCE_RULES_MET",
          ifelse(d$candidate, "LOCKED_CANDIDATE_RULES_MET",
            ifelse(!is.finite(e$exact_PLOC_minor_peak_fraction) | !is.finite(e$background_to_exact_minor_ratio),
              "MISSING_TRACE_SIGNAL_METRIC", "CANDIDATE_SIGNAL_RULES_NOT_MET"))))))
  cbind(e, d, data.frame(event_status=status, reason=reason,
    frozen_v3_source_config=rep("V2_154", nrow(e)), frozen_v3_config_sha256=rep(lock_sha, nrow(e))))
}
