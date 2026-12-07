#!/usr/bin/env bash
# Step 0: download CDS (and C. elegans GFF3) for every enabled species in config/species.tsv.
# Writes data/raw/<tag>.cds.fa.gz and data/raw/Cele.gff3.gz, plus data/raw/MANIFEST.tsv (URL, date, md5) for your Methods.
# Use --list to print the full file URLs without downloading (to check them in a browser).
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ ${1:-} == --list ]]; then
  grep -v '^#' config/species.tsv | while IFS=$'\t' read -r tag sp src bp rel base; do
    [[ -z ${tag:-} ]] && continue
    echo "$tag  ${base}.CDS_transcripts.fa.gz"
    [[ $tag == Cele ]] && echo "$tag  ${base}.annotations.gff3.gz"
  done
  exit 0
fi
mkdir -p data/raw
manifest=data/raw/MANIFEST.tsv
echo -e "tag\tfile\turl\tdownloaded\tmd5" > "$manifest"

fetch () {  # tag kind url out
  local tag=$1 url=$2 out=$3
  if [[ ! -s $out ]]; then
    echo "[download] $url"
    wget -q -O "$out" "$url" || { echo "FAILED: $url  -> check the release/bioproject in config/species.tsv"; rm -f "$out"; exit 1; }
  fi
  echo -e "$tag\t$out\t$url\t$(date -I)\t$(md5sum "$out" | cut -d' ' -f1)" >> "$manifest"
}

grep -v '^#' config/species.tsv | while IFS=$'\t' read -r tag sp src bp rel base; do
  [[ -z ${tag:-} ]] && continue
  fetch "$tag" "${base}.CDS_transcripts.fa.gz" "data/raw/${tag}.cds.fa.gz"
  if [[ $tag == Cele ]]; then
    fetch "$tag" "${base}.annotations.gff3.gz" "data/raw/Cele.gff3.gz"
  fi
done
echo "Done. Manifest: $manifest"
