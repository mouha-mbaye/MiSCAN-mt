# Explicit trace metadata and optional diagnostic selection. No sequence processing.
study_options <- function(args) {
  at <- which(args == "--study-metadata")
  if (length(at) > 1L || (length(at) && at == length(args)))
    stop("Invalid --study-metadata option", call.=FALSE)
  metadata <- NULL
  if (length(at)) {
    path <- args[at + 1L]
    if (!file.exists(path) || dir.exists(path)) stop("Study metadata file is unavailable", call.=FALSE)
    metadata <- read.delim(path, colClasses="character", check.names=FALSE,
      stringsAsFactors=FALSE, na.strings=c("", "NA"))
    metadata <- study_validate_metadata(metadata)
    args <- args[-c(at, at + 1L)]
  }
  list(args=args, metadata=metadata)
}

study_validate_metadata <- function(x) {
  required <- c("filename", "candidate_subject_id", "group", "locus")
  if (!all(required %in% names(x)) || anyDuplicated(names(x)) || !nrow(x))
    stop("Trace metadata requires filename, candidate_subject_id, group and locus", call.=FALSE)
  if (anyNA(x[required]) || any(!nzchar(as.matrix(x[required]))) ||
      anyDuplicated(x$filename)) stop("Trace metadata keys must be complete and unique", call.=FALSE)
  # Subject identity is explicit; a subject may have multiple traces/loci, not groups.
  groups <- split(x$group, x$candidate_subject_id)
  if (any(vapply(groups, function(z) length(unique(z)) != 1L, logical(1))))
    stop("Trace metadata has conflicting subject groups", call.=FALSE)
  for (field in c("diagnostic_qc", "diagnostic_trim", "diagnostic_numt")) {
    if (!field %in% names(x)) x[[field]] <- FALSE
    v <- as.character(x[[field]])
    if (anyNA(v) || !all(v %in% c("TRUE", "FALSE")))
      stop("Diagnostic flags must be explicit TRUE or FALSE", call.=FALSE)
    x[[field]] <- v == "TRUE"
  }
  x
}

study_apply_metadata <- function(x, metadata=NULL, override=FALSE) {
  if (!"filename" %in% names(x) || anyDuplicated(x$filename))
    stop("Input requires unique trace filenames", call.=FALSE)
  if (!is.null(metadata)) {
    metadata <- study_validate_metadata(metadata)
    j <- match(x$filename, metadata$filename)
    if (anyNA(j)) stop("Required trace metadata mapping is incomplete", call.=FALSE)
    for (field in c("candidate_subject_id", "group", "locus")) {
      if (!override && (!field %in% names(x) ||
          !identical(as.character(x[[field]]), as.character(metadata[[field]][j]))))
        stop("Persisted trace metadata differs from supplied mapping", call.=FALSE)
      x[[field]] <- metadata[[field]][j]
    }
  }
  study_validate_metadata(x)
  if (!"inferred_sample_id" %in% names(x)) x$inferred_sample_id <- x$candidate_subject_id
  x
}

study_diagnostic_filenames <- function(metadata, stage) {
  if (!stage %in% c("qc", "trim", "numt")) stop("Unknown diagnostic stage", call.=FALSE)
  if (is.null(metadata)) return(character())
  metadata <- study_validate_metadata(metadata)
  metadata$filename[metadata[[paste0("diagnostic_", stage)]]]
}

study_multiple_subjects <- function(metadata, locus) {
  metadata <- study_validate_metadata(metadata)
  x <- metadata[metadata$locus == locus, , drop=FALSE]
  ids <- unique(x$candidate_subject_id)
  ids[vapply(ids, function(id) length(unique(x$filename[x$candidate_subject_id == id])) > 1L, logical(1))]
}

study_subject_count <- function(metadata, group, locus) {
  metadata <- study_validate_metadata(metadata)
  length(unique(metadata$candidate_subject_id[metadata$group == group & metadata$locus == locus]))
}
