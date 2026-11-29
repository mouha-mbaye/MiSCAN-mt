#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript bin/screen_frozen_v3_metrics.R <event-metrics.tsv> <decisions.tsv>", call.=FALSE)
if (file.exists(args[2L])) stop("Decision output already exists", call.=FALSE)
script <- grep("^--file=", commandArgs(FALSE), value=TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "", script[[1L]])), ".."))
source(file.path(root, "R", "frozen_v3_support.R"))
source(file.path(root, "R", "frozen_v3_portable_detection.R"))
lock <- file.path(root, "config", "heteroplasmy_screen_frozen_v3.yml")
digest <- unname(tools::sha256sum(lock))
if (!identical(digest, "84050f7d8e1405d4043986b95ee0abc0ee5f2bf1469140c1e896b6c8603efee5"))
  stop("Frozen v3 configuration integrity check failed", call.=FALSE)

events <- read.delim(args[1L], colClasses="character", check.names=FALSE,
  na.strings=c("", "NA"), quote="", stringsAsFactors=FALSE)
numeric_fields <- c("base_quality", "local_median_quality", "read_analysis_region_mean_quality",
  "distance_from_analysis_edge", "exact_PLOC_minor_peak_fraction", "background_to_exact_minor_ratio")
logical_fields <- c("analysis_scope", "is_repeat_region")
if (!all(c("event_id", numeric_fields, logical_fields) %in% names(events)) ||
    anyDuplicated(names(events)) || !nrow(events) || anyNA(events$event_id) ||
    anyDuplicated(events$event_id))
  stop("A nonempty event table with the documented columns and unique event_id is required", call.=FALSE)
for (field in numeric_fields) {
  original <- events[[field]]
  value <- suppressWarnings(as.numeric(original))
  if (any(!is.na(original) & !is.finite(value)))
    stop("Invalid numeric metric: ", field, call.=FALSE)
  events[[field]] <- value
}
for (field in logical_fields) {
  value <- events[[field]]
  if (anyNA(value) || any(!value %in% c("TRUE", "FALSE")))
    stop(field, " requires explicit TRUE or FALSE for every event", call.=FALSE)
  events[[field]] <- value == "TRUE"
}

result <- frozen_v3_detection_scoped(events, read_yaml_portable(lock), events$analysis_scope)
names(result)[names(result) == "high"] <- "high_confidence"
output <- data.frame(events, result, frozen_v3_source_config="V2_154",
  frozen_v3_config_sha256=digest, check.names=FALSE)
write.table(output, args[2L], sep="\t", row.names=FALSE, quote=FALSE, na="NA")
