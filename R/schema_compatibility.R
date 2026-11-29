# Exact compatibility for the historical boolean schema. No inferred selection.
interpretation_flag <- function(x) {
  if (!is.data.frame(x) || anyDuplicated(names(x))) stop("Invalid or duplicate schema columns")
  current <- "retained_for_interpretation"
  legacy <- "publication_ready" # Explicit legacy compatibility identifier.
  present <- intersect(c(current, legacy), names(x))
  if (!length(present)) stop("Required interpretation field missing")
  logical_values <- function(v) {
    if (is.logical(v)) return(v)
    if (is.numeric(v) && all(is.na(v) | v %in% c(0, 1))) return(as.logical(v))
    stop("Interpretation field requires logical or numeric 0/1/NA values")
  }
  values <- lapply(present, function(n) logical_values(x[[n]]))
  if (length(values) == 2L && !identical(values[[1]], values[[2]]))
    stop("Conflicting interpretation fields")
  values[[1]]
}

canonicalize_interpretation <- function(x) {
  value <- interpretation_flag(x)
  legacy <- "publication_ready" # Explicit legacy compatibility identifier.
  if (!"retained_for_interpretation" %in% names(x))
    names(x)[names(x) == legacy] <- "retained_for_interpretation"
  x[[legacy]] <- NULL
  x$retained_for_interpretation <- value
  x
}
