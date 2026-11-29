#!/usr/bin/env bash
set -euo pipefail
release="${1:-20260804}"
output="${2:-assets/external_annotations/clinvar}"
base="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38"
mkdir -p "$output"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
vcf="clinvar_${release}.vcf.gz"
curl -fL "$base/$vcf" -o "$tmp/$vcf"
curl -fL "$base/$vcf.tbi" -o "$tmp/$vcf.tbi"
bcftools query -r MT -i 'TYPE="snp" && strlen(REF)=1 && strlen(ALT)=1' \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%ID\t%INFO/ALLELEID\t%INFO/RS\t%INFO/CLNSIGSCV\t%INFO/CLNSIG\t%INFO/CLNREVSTAT\t%INFO/CLNDN\t%INFO/CLNHGVS\n' \
  "$tmp/$vcf" > "$tmp/clinvar_mt_query.tsv"
Rscript "$(dirname "$0")/prepare_clinvar_mt.R" "$tmp/clinvar_mt_query.tsv" "$output/clinvar_${release}_mt.tsv"
sha256sum "$tmp/$vcf" "$tmp/$vcf.tbi" "$output/clinvar_${release}_mt.tsv"
