#!/usr/bin/env bash
# Download the whole-file reference data needed before locus selection:
#   - GENCODE v46 comprehensive GTF (gene/transcript annotation)
#   - ClinVar GRCh38 VCF + tabix index (labels)
# Each file is verified against the publisher's MD5 and logged in data/PROVENANCE.md.
# Files that already exist are skipped, so a re-run never silently replaces the
# ClinVar release the analysis was built on.
#
# The AVI scores are NOT fetched here: the download needs a signed-in browser
# (see data/PROVENANCE.md and the README).
#
# Run from the repo root:  bash scripts/00_fetch_references.sh
set -euo pipefail

RAW=data/raw
PROV=data/PROVENANCE.md
mkdir -p "$RAW"

GENCODE_BASE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46
CLINVAR_BASE=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38

# fetch URL DEST: download to DEST.part (keeping the server's timestamp), fail on HTTP errors
fetch() {
  curl -fSL -R --retry 3 -o "$2.part" "$1"
}

# verify_and_keep DEST EXPECTED_MD5: promote DEST.part to DEST only if the MD5 matches
verify_and_keep() {
  if echo "$2  $1.part" | md5sum --check --quiet -; then
    mv "$1.part" "$1"
  else
    rm -f "$1.part"
    echo "MD5 mismatch for $1, download removed" >&2
    exit 1
  fi
}

# log_provenance FILE URL VERSION MD5 LICENCE: append one row to data/PROVENANCE.md
log_provenance() {
  local server_date
  server_date=$(date -u -r "$RAW/$1" +%Y-%m-%d)   # Last-Modified, preserved by curl -R
  printf '| `%s` | %s | %s | %s | %s | MD5 `%s` | %s |\n' \
    "$1" "$2" "$3" "$server_date" "$(date -u +%Y-%m-%d)" "$4" "$5" >> "$PROV"
}

# --- GENCODE v46 comprehensive annotation --------------------------------------
f=gencode.v46.annotation.gtf.gz
if [[ -s $RAW/$f ]]; then
  echo "skip $f (already present)"
else
  fetch "$GENCODE_BASE/$f" "$RAW/$f"
  md5=$(curl -fsSL "$GENCODE_BASE/MD5SUMS" | awk -v f="$f" '$2 == f {print $1}')
  verify_and_keep "$RAW/$f" "$md5"
  log_provenance "$f" "$GENCODE_BASE/$f" "GENCODE release 46" "$md5" "public, no use restrictions"
  echo "downloaded $f"
fi

# --- ClinVar GRCh38 VCF + index -----------------------------------------------
f=clinvar.vcf.gz
if [[ -s $RAW/$f ]]; then
  echo "skip $f (already present)"
else
  # The .md5 file names the dated weekly release, e.g. clinvar_20261122.vcf.gz
  md5_line=$(curl -fsSL "$CLINVAR_BASE/$f.md5")
  md5=$(echo "$md5_line" | awk '{print $1}')
  release=$(echo "$md5_line" | grep -oE 'clinvar_[0-9]{8}' || echo "unknown")
  fetch "$CLINVAR_BASE/$f" "$RAW/$f"
  verify_and_keep "$RAW/$f" "$md5"
  # No published MD5 for the index. Two separate lines, not `fetch ... && mv ...`:
  # set -e ignores failures on the left of &&.
  fetch "$CLINVAR_BASE/$f.tbi" "$RAW/$f.tbi"
  mv "$RAW/$f.tbi.part" "$RAW/$f.tbi"
  log_provenance "$f" "$CLINVAR_BASE/$f" "$release (weekly release)" "$md5" "public (NCBI), no use restrictions"
  echo "downloaded $f ($release)"
fi
