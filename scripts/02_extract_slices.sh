#!/usr/bin/env bash
# Extract raw per-locus slices for the 16 study loci in config/loci.tsv.
# One file per source per gene: data/interim/<source>/<gene>.tsv.gz
# Slices are raw: no filtering, renaming or feature logic (that is 03_build_features.py).
#
# Sources:
#   avi   local tabix query on the AVI SNV score file (Permissive Use tier)
#
# Regions are the MANE windows from loci.tsv. They are 1-based and inclusive, which is
# also what a tabix region string "chr:start-end" means, so no conversion is needed.
#
# Existing slices are skipped; delete a file to re-extract it.
# Run from the repo root:  conda run -n avi bash scripts/02_extract_slices.sh
set -euo pipefail

LOCI=config/loci.tsv
OUT=data/interim
AVI=data/raw/alphagenome_variant_impact_score_snvs.tsv.gz

# --- Preconditions --------------------------------------------------------------
for tool in tabix; do
  command -v "$tool" >/dev/null || { echo "missing $tool: run inside the avi env" >&2; exit 1; }
done
[[ -s $AVI && -s $AVI.tbi ]] || { echo "missing $AVI or its .tbi (see data/PROVENANCE.md)" >&2; exit 1; }

# `read` below assigns columns by position, so refuse a loci.tsv with a different layout.
expected_header=$'gene\tgene_id\tmane_transcript\tchrom\tstrand\ttx_start\ttx_end\twin_start\twin_end\tn_plp\tn_blb\tsource'
[[ $(head -n 1 "$LOCI") == "$expected_header" ]] || { echo "unexpected header in $LOCI" >&2; exit 1; }

n_mismatch=0

# count_rows FILE: data rows in a gzipped slice (lines not starting with #).
# awk rather than `grep -vc`: grep exits 1 when the count is 0, which set -e would treat as a crash.
count_rows() {
  zcat "$1" | awk '!/^#/ {n++} END {print n + 0}'
}

# --- AVI ------------------------------------------------------------------------
# extract_avi GENE REGION EXPECTED_ROWS
extract_avi() {
  local dest=$OUT/avi/$1.tsv.gz
  if [[ -s $dest ]]; then
    echo "  avi: skip extraction (present)"
  else
    # -h keeps the "#CHROM POS REF ALT raw_score PHRED" header line.
    # mv on its own line: with pipefail, a failed tabix stops the script before the
    # rename, so a truncated slice can never be promoted from .part.
    tabix -h "$AVI" "$2" | gzip -c > "$dest.part"
    mv "$dest.part" "$dest"
  fi
  local n
  n=$(count_rows "$dest")
  if (( n == $3 )); then
    echo "  avi: $n rows (= window x 3) OK"
  else
    echo "  avi: $n rows, expected $3  MISMATCH" >&2
    n_mismatch=$((n_mismatch + 1))
  fi
}

# --- Main loop over the loci ----------------------------------------------------
mkdir -p "$OUT/avi"

# Process substitution `< <(...)`, not `tail ... | while`: a piped loop runs in a
# subshell, so changes to n_mismatch inside it would be lost when it ends.
while IFS=$'\t' read -r gene _gene_id _tx chrom _strand _tx_start _tx_end \
                        win_start win_end _n_plp _n_blb _source; do
  region="$chrom:$win_start-$win_end"
  echo "$gene $region"
  extract_avi "$gene" "$region" $(( (win_end - win_start + 1) * 3 ))
done < <(tail -n +2 "$LOCI")

if (( n_mismatch > 0 )); then
  echo "$n_mismatch row-count check(s) failed" >&2
  exit 1
fi
echo "all checks passed"
