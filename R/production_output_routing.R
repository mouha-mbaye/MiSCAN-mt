# Standalone release routing. Outputs remain together in the caller's run directory.
production_output_routes <- function(root, stage, work_dir) {
  if (length(work_dir) != 1L || is.na(work_dir) || !nzchar(work_dir))
    stop("Supply an output directory for this run")
  work <- normalizePath(path.expand(work_dir), winslash="/", mustWork=FALSE)
  list(work=work, private=work, public=work, callability=work, stage=stage)
}

production_write_output <- function(routes, x, name) {
  if (length(name) != 1L || is.na(name) || !nzchar(name) ||
      grepl("[/\\\\]", name) || name %in% c(".", ".."))
    stop("Invalid output filename")
  dir.create(routes$work, recursive=TRUE, showWarnings=FALSE)
  readr::write_tsv(x, file.path(routes$work, name), na="NA")
}
