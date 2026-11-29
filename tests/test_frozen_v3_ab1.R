#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
root <- normalizePath(file.path(dirname(script), ".."))
for (f in c("alignment", "post_alignment_qc", "variant_calling", "frozen_v3_support",
           "frozen_v3_portable_detection", "frozen_v3_ab1_sources", "frozen_v3_ab1"))
  source(file.path(root, "R", paste0(f, ".R")))

# The 50M + 50M seam projection is the historical geometry fixture.
paf <- function(strand, starts, ends, locus="DLOOP") {
  lines <- sprintf("trace\t100\t%d\t%d\t%s\tNC_012920.1\t16569\t%d\t%d\t50\t50\t60\ttp:A:P\tcg:Z:50M\toc:Z:1\top:i:%d\ton:i:2",
    starts, ends, strand, c(16519, 0), c(16569, 50), 1:2)
  frozen_ab1_projection(lines, "trace", locus, list(start=6L, length=100L), 16569L)
}
expected <- c(16520:16569, 1:50)
a <- paf("+", c(0,50), c(50,100))
b <- paf("-", c(50,0), c(100,50))
stopifnot(identical(a$positions$reference_position, expected), identical(b$positions$reference_position, expected),
  identical(a$positions$called_base_index, 6:105), identical(b$positions$called_base_index, 105:6),
  all(a$positions$projected), all(b$positions$projected),
  paf("+", c(0,50), c(50,100), "MTCYB")$status == "AMBIGUOUS_PRIMARY_ALIGNMENT",
  identical(complement_base(c("R","Y","N")), c("Y","R","N")),
  identical(castillo_b4c_canonical_base(c("A","C","G","T"), c("-","+","-","+")), c("T","C","C","T")))

frozen <- read_yaml_portable(file.path(root, "config/heteroplasmy_screen_frozen_v3.yml"))
e <- read.delim(file.path(root, "examples/frozen-v3/metrics.tsv"))
e$projection_status <- "PROJECTED"
d <- frozen_ab1_decisions(e, frozen, "test")
stopifnot(all(d$callable), all(d$candidate), all(d$high_confidence))
e$analysis_scope[1] <- FALSE
e$projection_status[1] <- "OUTSIDE_LOCUS"
d <- frozen_ab1_decisions(e, frozen, "test")
stopifnot(identical(d$candidate, c(FALSE, TRUE)), d$event_status[1]=="NOT_ANALYZED",
  d$reason[1]=="OUTSIDE_LOCUS", d$high_confidence[2])
cat("AB1 integration geometry, reverse-complement display and Frozen scope tests passed\n")
