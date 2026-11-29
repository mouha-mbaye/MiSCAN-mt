#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"; output="${1:-$root/assets/external_annotations/dbsnp/dbsnp_snapshot.tsv}"
url='https://ftp.ncbi.nlm.nih.gov/snp/archive/b157/JSON/refsnp-chrMT.json.bz2'
tmp="$(mktemp -d)";trap 'rm -rf "$tmp"' EXIT
curl -fL "$url" -o "$tmp/refsnp-chrMT.json.bz2"
test "$(md5sum "$tmp/refsnp-chrMT.json.bz2" | cut -d' ' -f1)" = 'b61f347e8ba099a65cd10945725afda2'
Rscript "$root/bin/prepare_dbsnp_mt.R" "$tmp/refsnp-chrMT.json.bz2" "$root/assets/reference/NC_012920.1.fasta" "$output"
sha256sum "$output"
