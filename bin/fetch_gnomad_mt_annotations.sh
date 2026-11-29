#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"; output="${1:-$root/assets/external_annotations/gnomad_mt/gnomad_mt_snapshot.tsv}"
url='https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/gnomad.genomes.v3.1.sites.chrM.vcf.bgz'
tmp="$(mktemp -d)";trap 'rm -rf "$tmp"' EXIT
curl -fL "$url" -o "$tmp/gnomad.vcf.bgz"
test "$(md5sum "$tmp/gnomad.vcf.bgz" | cut -d' ' -f1)" = 'd0ef2bd882ae44236897d743cb5528cf'
bcftools query -i 'TYPE="snp" && strlen(REF)=1 && strlen(ALT)=1' -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AN\t%INFO/AC_hom\t%INFO/AC_het\t%INFO/AF_hom\t%INFO/AF_het\t%INFO/hap_AF_hom\t%INFO/hap_AF_het\n' "$tmp/gnomad.vcf.bgz" > "$tmp/query.tsv"
Rscript "$root/bin/prepare_gnomad_mt.R" "$tmp/query.tsv" "$root/assets/reference/NC_012920.1.fasta" "$output"
sha256sum "$output"
