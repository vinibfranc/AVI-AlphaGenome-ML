#!/usr/bin/env bash
# Extract raw per-locus slices for the 16 study loci in config/loci.tsv.
# One file per source per gene: data/interim/<source>/<gene>.tsv.gz
# Slices are raw: no filtering, renaming or feature logic (that is 03_build_features.py).
#
# Sources:
#   avi     local tabix query on the AVI SNV score file (Permissive Use tier)
#   gnomad  remote region query on the gnomAD v4.1 joint sites VCF (CC0)
#   clinvar local region query on the ClinVar GRCh38 VCF; contigs renamed 17 -> chr17
#
# Regions are the MANE windows from loci.tsv. They are 1-based and inclusive, which is
# also what a tabix region string "chr:start-end" means, so no conversion is needed.
#
# Existing slices are skipped; delete a file to re-extract it.
# Run from the repo root:  conda run -n avi bash scripts/02_extract_slices.sh
set -euo pipefail

LOCI=config/loci.tsv
OUT=data/interim
PROV=data/PROVENANCE.md
AVI=data/raw/alphagenome_variant_impact_score_snvs.tsv.gz
GNOMAD_BASE=https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint
GNOMAD_TBI=data/raw/gnomad_tbi
CLINVAR=data/raw/clinvar.vcf.gz

# --- Preconditions --------------------------------------------------------------
for tool in tabix bcftools curl; do
  command -v "$tool" >/dev/null || { echo "missing $tool: run inside the avi env" >&2; exit 1; }
done
[[ -s $AVI && -s $AVI.tbi ]] || { echo "missing $AVI or its .tbi (see data/PROVENANCE.md)" >&2; exit 1; }
[[ -s $CLINVAR && -s $CLINVAR.tbi ]] || { echo "missing $CLINVAR or its .tbi: run scripts/00_fetch_references.sh" >&2; exit 1; }

# `read` below assigns columns by position, so refuse a loci.tsv with a different layout.
expected_header=$'gene\tgene_id\tmane_transcript\tchrom\tstrand\ttx_start\ttx_end\twin_start\twin_end\tn_plp\tn_blb\tsource'
[[ $(head -n 1 "$LOCI") == "$expected_header" ]] || { echo "unexpected header in $LOCI" >&2; exit 1; }

n_fail=0   # failed checks, reported at the end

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
    n_fail=$((n_fail + 1))
  fi
}

# --- gnomAD v4.1 joint ----------------------------------------------------------
# Raw slice: every record overlapping the window, all variant types, all FILTER values.
# Only these INFO fields are extracted. The same VCF also carries SpliceAI and Pangolin
# scores, which are CC BY-NC (gnomAD terms) and deep-learning predictions: never add them.
GNOMAD_FORMAT='%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/AC_joint\t%INFO/AN_joint\t%INFO/AF_joint\t%INFO/fafmax_faf95_max_joint\n'
GNOMAD_HEADER=$'#CHROM\tPOS\tREF\tALT\tFILTER\tAC_joint\tAN_joint\tAF_joint\tfafmax_faf95_max_joint'

# extract_gnomad GENE CHROM REGION
extract_gnomad() {
  local dest=$OUT/gnomad/$1.tsv.gz
  local vcf=$GNOMAD_BASE/gnomad.joint.v4.1.sites.$2.vcf.bgz
  local tbi=$GNOMAD_TBI/gnomad.joint.v4.1.sites.$2.vcf.bgz.tbi
  if [[ -s $dest ]]; then
    echo "  gnomad: skip extraction (present)"
  else
    # Fetch the chromosome's index once into data/raw. Otherwise htslib downloads it
    # into the current directory on every query.
    if [[ ! -s $tbi ]]; then
      curl -fsSL -R --retry 3 -o "$tbi.part" "$vcf.tbi"
      mv "$tbi.part" "$tbi"
    fi
    # "URL##idx##PATH" is htslib syntax for "data at URL, index at local PATH".
    # The { ...; } group writes our header line, then the records, into one stream.
    { echo "$GNOMAD_HEADER"
      bcftools query -r "$3" -f "$GNOMAD_FORMAT" "$vcf##idx##$tbi"
    } | gzip -c > "$dest.part"
    mv "$dest.part" "$dest"
  fi
  # One pass: records, SNV records, and records with >1 ALT (expected 0: joint VCFs are split)
  local n n_snv n_multi
  read -r n n_snv n_multi < <(zcat "$dest" | awk -F'\t' '!/^#/ {
      n++; if (length($3) == 1 && length($4) == 1) s++; if ($4 ~ /,/) m++
    } END {print n + 0, s + 0, m + 0}')
  if (( n > 0 && n_multi == 0 )); then
    echo "  gnomad: $n records ($n_snv SNVs), none multi-allelic OK"
  else
    echo "  gnomad: $n records, $n_multi multi-allelic  FAILED" >&2
    n_fail=$((n_fail + 1))
  fi
}

# --- ClinVar --------------------------------------------------------------------
# Raw slice: every record overlapping the window, all variant types, all CLNSIG values.
# ID is the ClinVar VariationID. The somatic ONC*/SCI* classification fields are not
# extracted: our labels are germline classifications (CLNSIG).
CLINVAR_FORMAT='%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/CLNSIG\t%INFO/CLNREVSTAT\t%INFO/CLNSIGCONF\t%INFO/CLNVC\t%INFO/GENEINFO\t%INFO/MC\t%INFO/ORIGIN\n'
CLINVAR_HEADER=$'#CHROM\tPOS\tID\tREF\tALT\tCLNSIG\tCLNREVSTAT\tCLNSIGCONF\tCLNVC\tGENEINFO\tMC\tORIGIN'

# extract_clinvar GENE CHROM WIN_START WIN_END
extract_clinvar() {
  local dest=$OUT/clinvar/$1.tsv.gz
  # ClinVar names contigs 17, X, MT. Strip "chr" for the query; rename back in the output.
  local cv_chrom=${2#chr}
  if [[ $cv_chrom == M ]]; then cv_chrom=MT; fi
  if [[ -s $dest ]]; then
    echo "  clinvar: skip extraction (present)"
  else
    { echo "$CLINVAR_HEADER"
      bcftools query -r "$cv_chrom:$3-$4" -f "$CLINVAR_FORMAT" "$CLINVAR" \
        | awk 'BEGIN {FS = OFS = "\t"} {$1 = ($1 == "MT") ? "chrM" : "chr" $1; print}'
    } | gzip -c > "$dest.part"
    mv "$dest.part" "$dest"
  fi
  # records, SNVs, multi-ALT records (expected 0), rows whose chrom isn't the locus's
  local n n_snv n_multi n_badchrom
  read -r n n_snv n_multi n_badchrom < <(zcat "$dest" | awk -F'\t' -v c="$2" '!/^#/ {
      n++; if (length($4) == 1 && length($5) == 1 && $5 != ".") s++
      if ($5 ~ /,/) m++; if ($1 != c) b++
    } END {print n + 0, s + 0, m + 0, b + 0}')
  if (( n > 0 && n_multi == 0 && n_badchrom == 0 )); then
    echo "  clinvar: $n records ($n_snv SNVs), chrom = $2 OK"
  else
    echo "  clinvar: $n records, $n_multi multi-allelic, $n_badchrom wrong chrom  FAILED" >&2
    n_fail=$((n_fail + 1))
  fi
}

# One PROVENANCE row for all gnomAD queries, added on the first run only.
log_gnomad_provenance() {
  if grep -q 'gnomad.joint.v4.1' "$PROV"; then return; fi
  printf '| `gnomad.joint.v4.1.sites.<chrom>.vcf.bgz` (remote region queries; `.tbi` saved in `data/raw/gnomad_tbi/`) | %s/gnomad.joint.v4.1.sites.<chrom>.vcf.bgz | gnomAD v4.1 joint (exomes + genomes) | 2024-05-01 | %s (queried) | none (version-pinned path) | CC0 1.0 (https://gnomad.broadinstitute.org/terms). Only FILTER, AC/AN/AF_joint, fafmax_faf95_max_joint extracted; the SpliceAI/Pangolin INFO fields are CC BY-NC and not used |\n' \
    "$GNOMAD_BASE" "$(date -u +%Y-%m-%d)" >> "$PROV"
}

# --- Main loop over the loci ----------------------------------------------------
mkdir -p "$OUT/avi" "$OUT/gnomad" "$OUT/clinvar" "$GNOMAD_TBI"

# Process substitution `< <(...)`, not `tail ... | while`: a piped loop runs in a
# subshell, so changes to n_fail inside it would be lost when it ends.
while IFS=$'\t' read -r gene _gene_id _tx chrom _strand _tx_start _tx_end \
                        win_start win_end _n_plp _n_blb _source; do
  region="$chrom:$win_start-$win_end"
  echo "$gene $region"
  extract_avi "$gene" "$region" $(( (win_end - win_start + 1) * 3 ))
  extract_gnomad "$gene" "$chrom" "$region"
  extract_clinvar "$gene" "$chrom" "$win_start" "$win_end"
done < <(tail -n +2 "$LOCI")
log_gnomad_provenance

if (( n_fail > 0 )); then
  echo "$n_fail check(s) failed" >&2
  exit 1
fi
echo "all checks passed"
