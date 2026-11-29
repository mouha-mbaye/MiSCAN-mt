#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
usage <- paste("Usage: Rscript --vanilla bin/screen_frozen_v3_ab1.R",
  "<study_metadata.tsv> <new-output-dir> [--reference <NC_012920.1.fasta>]")
if (identical(args, "--help")) {
  cat(usage, "\n")
  quit(status=0L)
}
if (!length(args) %in% c(2L, 4L) || (length(args) == 4L && args[3] != "--reference"))
  stop(usage, call.=FALSE)
script <- grep("^--file=", commandArgs(FALSE), value=TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "", script[[1L]])), ".."))
for (file in c("study_metadata", "abif_trace", "trimming", "alignment", "post_alignment_qc",
              "variant_validation", "variant_calling", "frozen_v3_support", "frozen_v3_portable_detection",
              "frozen_v3_ab1_sources", "frozen_v3_ab1"))
  source(file.path(root, "R", paste0(file, ".R")))

digest <- function(path) unname(tools::sha256sum(path))
require_digest <- function(path, expected) {
  if (!file.exists(path) || !identical(digest(path), expected))
    stop("Missing file or integrity check failed: ", basename(path), call.=FALSE)
}
lock <- file.path(root, "config", "heteroplasmy_screen_frozen_v3.yml")
cfg_path <- file.path(root, "config", "variant_calling.yml")
target_path <- file.path(root, "assets", "regions", "mtDNA_targets.tsv")
lock_sha <- "84050f7d8e1405d4043986b95ee0abc0ee5f2bf1469140c1e896b6c8603efee5"
ref_path <- if (length(args) == 4L) args[4] else file.path(root, "assets/reference/NC_012920.1.fasta")
require_digest(lock, lock_sha)
require_digest(cfg_path, "a9d9cd7d9bfd7b83de10d239e3dcddd6fe06a6ab4d639581a0c98aa2885ea06e")
require_digest(target_path, "a1a36c0c48308102552ac85eaee3f0c8ff19c93ed786867ca9473d4b3128d6cf")
frozen <- read_yaml_portable(lock)
cfg <- read_yaml_portable(cfg_path)
require_digest(ref_path, cfg$reference$sha256)
ref_path <- normalizePath(ref_path)
ref <- paste(readLines(ref_path)[-1L], collapse="")
targets <- read.delim(target_path, check.names=FALSE)
metadata_path <- normalizePath(args[1], mustWork=TRUE)
metadata_sha <- digest(metadata_path)
metadata <- read.delim(metadata_path, colClasses="character", quote="", check.names=FALSE,
  na.strings=c("", "NA"), fill=FALSE)
metadata <- study_validate_metadata(metadata)
if (!"source_file" %in% names(metadata) || anyNA(metadata$source_file) ||
    any(!grepl("[.]ab1$", metadata$source_file, ignore.case=TRUE)))
  stop("Metadata requires a source_file AB1 path for each trace", call.=FALSE)
if (!all(grepl("^[A-Za-z0-9_.-]+[.]ab1$", metadata$filename)) ||
    anyDuplicated(tolower(metadata$filename)) || !all(metadata$locus %in% targets$locus) ||
    any(grepl("[[:cntrl:]]", unlist(metadata[c("source_file","candidate_subject_id","group")]))))
  stop("Use unique trace keys ending in .ab1, valid text fields, and locus DLOOP or MTCYB", call.=FALSE)
paths <- path.expand(metadata$source_file)
relative <- !startsWith(paths, "/")
paths[relative] <- file.path(dirname(metadata_path), paths[relative])

if (!requireNamespace("sangerseqR", quietly=TRUE) || Sys.which("python3") == "" ||
    Sys.which("minimap2") == "")
  stop("AB1 screening requires sangerseqR, Python 3 and minimap2", call.=FALSE)
minimap2 <- system2("minimap2", "--version", stdout=TRUE)
if (!identical(minimap2, "2.31-r1302"))
  stop("AB1 screening requires minimap2 2.31-r1302", call.=FALSE)
if (nzchar(Sys.getenv("MTDNA_EXEC_PREFIX")))
  stop("Unset MTDNA_EXEC_PREFIX and run the screening command directly in MiSCAN-mt's environment",
    call.=FALSE)
out <- path.expand(args[2])
if (!dir.create(out, recursive=FALSE, showWarnings=FALSE))
  stop("Choose a new output directory with an existing parent", call.=FALSE)
out <- normalizePath(out)
dir.create(file.path(out, "alignment"), showWarnings=FALSE)

write_tsv <- function(x, path) write.table(x, path, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
prototype <- frozen_ab1_events(list(called_bases=character(), peak_locations=integer(),
  qualities=numeric(), dye_order=""), list(positions=data.frame(), status=""), list(length=0L),
  targets[1,], metadata[1,], ref, frozen)
metric_file <- file.path(out, "event_metrics.tsv")
screen_file <- file.path(out, "screening_results.tsv")
issues_file <- file.path(out, "issues.tsv")
summary_file <- file.path(out, "trace_summary.tsv")
write_tsv(prototype, metric_file)
write_tsv(frozen_ab1_decisions(prototype, frozen, lock_sha), screen_file)
write_tsv(data.frame(trace_id=character(), event_id=character(), event_status=character(),
  reason=character(), detail=character()), issues_file)
append_tsv <- function(x, path) write.table(x, path, append=TRUE, sep="\t", row.names=FALSE,
  col.names=FALSE, quote=FALSE, na="NA")

process_trace <- function(k, row, directory) {
  path <- paths[k]
  if (!file.exists(path) || dir.exists(path)) stop("AB1 file unavailable")
  input_sha <- digest(path)
  td <- extract_abif_trace(path)
  if (!identical(input_sha, digest(path))) stop("AB1 file changed while being read")
  sequence <- paste(td$called_bases, collapse="")
  validation <- validate_sequence_quality(sequence, td$qualities)
  if (validation$status != "valid") stop(validation$message)
  trim <- modified_mott_trim(td$qualities, cfg$analysis$mott_cutoff)
  projection <- list(positions=data.frame(), status="EMPTY_TRIM")
  if (trim$length > 0L) {
    id <- basename(directory)
    fasta <- file.path(directory, "trimmed.fasta")
    loci <- file.path(directory, "locus.tsv")
    paf <- file.path(directory, "mt.paf")
    writeLines(c(paste0(">", id), substr(sequence, trim$start, trim$end)), fasta, useBytes=TRUE)
    write_tsv(data.frame(read_id=id, locus=row$locus), loci)
    code <- system2("bash", shQuote(c(file.path(root, "bin", "run_alignment.sh"), ref_path, fasta, paf, loci)),
      stdout=file.path(directory, "alignment.stdout.log"), stderr=file.path(directory, "alignment.stderr.log"))
    if (code != 0L || !file.exists(paf)) stop("Mitochondrial alignment failed; see alignment logs")
    projection <- frozen_ab1_projection(readLines(paf, warn=FALSE), id, row$locus, trim, nchar(ref))
  }
  target <- targets[targets$locus == row$locus, ]
  e <- frozen_ab1_events(td, projection, trim, target, row, ref, frozen)
  decisions <- frozen_ab1_decisions(e, frozen, lock_sha)
  status <- if (any(e$analysis_scope)) "SCREENED" else
    if (any(e$projection_status == "OUTSIDE_LOCUS")) "OUTSIDE_CONFIGURED_LOCUS" else projection$status
  list(e=e, decisions=decisions, status=status, trim=trim, sha=input_sha)
}

summary <- vector("list", nrow(metadata))
for (i in seq_len(nrow(metadata))) {
  row <- metadata[i, , drop=FALSE]
  folder <- file.path(out, "alignment", sprintf("trace_%06d", i))
  dir.create(folder)
  result <- tryCatch(process_trace(i, row, folder), error=function(err) err)
  failed <- inherits(result, "error")
  if (failed) {
    append_tsv(data.frame(trace_id=row$filename, event_id=NA_character_, event_status="TECHNICAL_ERROR",
      reason="TRACE_PROCESSING_ERROR", detail=gsub("[[:cntrl:]]", " ", conditionMessage(result))), issues_file)
  } else {
    append_tsv(result$e, metric_file)
    append_tsv(result$decisions, screen_file)
    d <- result$decisions
    excluded <- d[!d$callable, c("trace_id","event_id","event_status","reason"), drop=FALSE]
    append_tsv(transform(excluded, detail=rep(NA_character_, nrow(excluded))), issues_file)
  }
  summary[[i]] <- data.frame(trace_id=row$filename, candidate_subject_id=row$candidate_subject_id,
    group=row$group, locus=row$locus, alignment_directory=file.path("alignment", basename(folder)),
    ab1_sha256=if (failed) NA_character_ else result$sha,
    trace_status=if (failed) "TECHNICAL_ERROR" else result$status,
    orientation=if (failed) NA_character_ else paste(unique(stats::na.omit(result$e$orientation)), collapse=","),
    trim_start=if (failed) NA_integer_ else result$trim$start,
    trim_end=if (failed) NA_integer_ else result$trim$end,
    n_events=if (failed) NA_integer_ else nrow(result$e),
    n_in_scope=if (failed) NA_integer_ else sum(result$e$analysis_scope),
    n_evaluable=if (failed) NA_integer_ else sum(d$callable),
    n_candidate=if (failed) NA_integer_ else sum(d$candidate),
    n_high_confidence=if (failed) NA_integer_ else sum(d$high_confidence))
}
summary <- do.call(rbind, summary)
write_tsv(summary, summary_file)
failed <- summary$trace_status == "TECHNICAL_ERROR"
proof <- c(status=if (any(failed)) "COMPLETE_WITH_TRACE_ERRORS" else "COMPLETE",
  profile="rCRS_projected_amplicon_configured_locus_v1",
  frozen_v3_config_sha256=lock_sha, reference_sha256=cfg$reference$sha256,
  targets_sha256=digest(target_path), trimming_config_sha256=digest(cfg_path),
  mott_cutoff=cfg$analysis$mott_cutoff, metadata_sha256=metadata_sha,
  minimap2=minimap2, R=as.character(getRversion()), sangerseqR=as.character(packageVersion("sangerseqR")),
  UTC=format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz="UTC"),
  setNames(vapply(c(metric_file,screen_file,issues_file,summary_file), digest, ""),
    paste0(basename(c(metric_file,screen_file,issues_file,summary_file)), "_sha256")))
write_tsv(data.frame(field=names(proof), value=unname(proof)), file.path(out, "provenance.tsv"))
cat(sprintf("Processed %d AB1 trace(s); %d technical error(s)\n", nrow(summary), sum(failed)))
if (any(failed)) quit(status=1L)
