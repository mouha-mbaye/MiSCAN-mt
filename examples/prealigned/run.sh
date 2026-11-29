#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 1 ]]; then
  echo "Usage: bash examples/prealigned/run.sh <new-output-directory>" >&2
  exit 2
fi
out=$1
if [[ -e "$out" || -L "$out" ]]; then
  echo "Choose a fresh output directory: $out" >&2
  exit 2
fi
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
demo="$root/examples/prealigned"
python3 "$root/bin/check_paf.py" "$demo/metrics.tsv" "$demo/mt.paf" "$demo/nuclear.paf"
Rscript --vanilla "$root/bin/call_variants.R" \
  "$root/config/variant_calling.yml" "$root/config/analytical_eligibility.yml" \
  "$demo/metrics.tsv" "$demo/mt.paf" "$demo/nuclear.paf" "$demo/eligibility.tsv" \
  "$root/assets/reference/NC_012920.1.fasta" "$root/assets/regions/mtDNA_targets.tsv" "$out"
Rscript --vanilla - "$out" <<'R'
out <- commandArgs(TRUE)[[1L]]
read_table <- function(name) read.delim(file.path(out, name), check.names=FALSE)
v <- read_table("subject_variants.tsv")
p <- read_table("position_callability_summary.tsv")
calls <- read_table("subject_position_calls.tsv")
stopifnot(nrow(v) == 1L, identical(v$variant_label, "m.15664C>T"),
  length(unique(calls$candidate_subject_id)) == 1L, nrow(calls) == 1141L,
  all(p$n_callable <= p$n_eligible_subjects), any(p$n_callable == 0))
cat("MiSCAN-mt Quick Start verified one expected SNV and the full MT-CYB callability domain\n")
R
