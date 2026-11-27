#!/usr/bin/env bash
# Extract raw per-locus slices for the 16 study loci in config/loci.tsv.
# One file per source per gene: data/interim/<source>/<gene>.tsv.gz
# Slices are raw: no filtering, renaming or feature logic (that is 03_build_features.py).
#
# Sources:
#   avi     local tabix query on the AVI SNV score file (Permissive Use tier)
#   gnomad  remote region query on the gnomAD v4.1 joint sites VCF (CC0)
#   clinvar local region query on the ClinVar GRCh38 VCF; contigs renamed 17 -> chr17
#   phastcons470, phylop_cactus241
#           remote UCSC bigWigs, expanded from bedGraph to one row per 1-based position
#   sequence
#           remote UCSC hg38.2bit, window ±100 bp, one row per 1-based position,
#           soft-masking kept (lower case = repeat)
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
UCSC_BASE=https://hgdownload.soe.ucsc.edu/goldenpath/hg38
PHASTCONS_URL=$UCSC_BASE/phastCons470way/hg38.phastCons470way.bw
PHYLOP_URL=$UCSC_BASE/cactus241way/cactus241way.phyloP.bw
TWOBIT_URL=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit
SEQ_PAD=100   # bp beyond the window, so trinucleotide context and GC over 200 bp are defined at its edges
UDC=data/cache/udc   # UCSC tools cache remote blocks here (default would be /tmp/udcCache)

# --- Preconditions --------------------------------------------------------------
for tool in tabix bcftools curl bigWigToBedGraph twoBitToFa; do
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

# check_positions FILE START END: for a per-base slice, print "rows out_of_sequence".
# out_of_sequence counts rows whose POS (column 2) isn't START, START+1, ..., END; expected 0.
check_positions() {
  zcat "$1" | awk -F'\t' -v start="$2" -v end="$3" '!/^#/ {
      n++; expect = (n == 1) ? start : prev + 1; if ($2 != expect) bad++; prev = $2
    } END {if (prev != end) bad++; print n + 0, bad + 0}'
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

# --- Conservation bigWigs (phastCons 470-way, phyloP Cactus 241-way) --------------
# bigWigToBedGraph returns intervals that are 0-based half-open and run-length merged,
# with missing scores as gaps. The awk below expands them to one row per 1-based
# position in the window, writing NA for every base with no score.
EXPAND_BEDGRAPH='
BEGIN {OFS = "\t"; print "#CHROM", "POS", col; next_pos = ws}
{
  # bedGraph [start, end) covers the 1-based positions start+1 .. end; clip to the window
  first = ($2 + 1 > ws) ? $2 + 1 : ws
  last  = ($3 < we) ? $3 : we
  while (next_pos < first) print chrom, next_pos++, "NA"   # gap before this interval
  for (p = first; p <= last; p++) print chrom, p, $4
  if (last + 1 > next_pos) next_pos = last + 1
}
END {while (next_pos <= we) print chrom, next_pos++, "NA"}   # gap at the end of the window
'

# extract_bigwig SOURCE URL GENE CHROM WIN_START WIN_END
# SOURCE is both the output directory and the value column name.
extract_bigwig() {
  local source=$1 url=$2 gene=$3 chrom=$4 ws=$5 we=$6
  local dest=$OUT/$source/$gene.tsv.gz
  if [[ -s $dest ]]; then
    echo "  $source: skip extraction (present)"
  else
    # 1-based inclusive [ws, we] = 0-based half-open [ws - 1, we): only the start shifts
    bigWigToBedGraph -udcDir="$UDC" -chrom="$chrom" -start=$((ws - 1)) -end="$we" "$url" /dev/stdout \
      | awk -v chrom="$chrom" -v ws="$ws" -v we="$we" -v col="$source" "$EXPAND_BEDGRAPH" \
      | gzip -c > "$dest.part"
    mv "$dest.part" "$dest"
  fi
  local n n_bad n_na
  read -r n n_bad < <(check_positions "$dest" "$ws" "$we")
  n_na=$(zcat "$dest" | awk -F'\t' '$3 == "NA" {na++} END {print na + 0}')
  if (( n == we - ws + 1 && n_bad == 0 )); then
    echo "  $source: $n positions ($ws..$we), $n_na NA OK"
  else
    echo "  $source: $n positions, expected $((we - ws + 1)); $n_bad out of sequence  FAILED" >&2
    n_fail=$((n_fail + 1))
  fi
}

# --- Reference sequence (hg38.2bit) --------------------------------------------
# twoBitToFa writes FASTA whose header gives the range with a 0-based start
# (">chr11:5220363-5232171" for 1-based 5220364..5232171). The awk skips that header
# and numbers the bases itself, so the misleading coordinates never reach the slice.
EXPAND_FASTA='
BEGIN {OFS = "\t"; print "#CHROM", "POS", "base"; pos = start}
/^>/ {next}
{for (i = 1; i <= length($0); i++) print chrom, pos++, substr($0, i, 1)}
'

# extract_sequence GENE CHROM WIN_START WIN_END
extract_sequence() {
  local gene=$1 chrom=$2
  local ps=$(( $3 - SEQ_PAD )) pe=$(( $4 + SEQ_PAD ))   # padded range, 1-based inclusive
  (( ps >= 1 )) || ps=1
  local dest=$OUT/sequence/$gene.tsv.gz
  if [[ -s $dest ]]; then
    echo "  sequence: skip extraction (present)"
  else
    # Same conversion as the bigWigs: 1-based [ps, pe] = 0-based half-open [ps - 1, pe)
    twoBitToFa -udcDir="$UDC" -seq="$chrom" -start=$((ps - 1)) -end="$pe" "$TWOBIT_URL" /dev/stdout \
      | awk -v chrom="$chrom" -v start="$ps" "$EXPAND_FASTA" \
      | gzip -c > "$dest.part"
    mv "$dest.part" "$dest"
  fi
  local n n_bad n_lower n_n
  read -r n n_bad < <(check_positions "$dest" "$ps" "$pe")
  read -r n_lower n_n < <(zcat "$dest" | awk -F'\t' '!/^#/ {
      if ($3 ~ /[acgtn]/) lo++; if ($3 ~ /[Nn]/) nn++
    } END {print lo + 0, nn + 0}')
  if (( n == pe - ps + 1 && n_bad == 0 )); then
    echo "  sequence: $n positions ($ps..$pe), $n_lower soft-masked, $n_n N OK"
  else
    echo "  sequence: $n positions, expected $((pe - ps + 1)); $n_bad out of sequence  FAILED" >&2
    n_fail=$((n_fail + 1))
  fi
}

# log_provenance_once KEY ROW: append ROW to PROVENANCE.md unless a line already contains KEY.
# Keeps reruns from adding duplicate rows.
log_provenance_once() {
  if grep -qF "$1" "$PROV"; then return; fi
  echo "$2" >> "$PROV"
}

log_remote_provenance() {
  local today
  today=$(date -u +%Y-%m-%d)
  log_provenance_once 'gnomad.joint.v4.1' \
    "| \`gnomad.joint.v4.1.sites.<chrom>.vcf.bgz\` (remote region queries; \`.tbi\` saved in \`data/raw/gnomad_tbi/\`) | $GNOMAD_BASE/gnomad.joint.v4.1.sites.<chrom>.vcf.bgz | gnomAD v4.1 joint (exomes + genomes) | 2024-05-01 | $today (queried) | none (version-pinned path) | CC0 1.0 (https://gnomad.broadinstitute.org/terms). Only FILTER, AC/AN/AF_joint, fafmax_faf95_max_joint extracted; the SpliceAI/Pangolin INFO fields are CC BY-NC and not used |"
  log_provenance_once 'hg38.phastCons470way.bw' \
    "| \`hg38.phastCons470way.bw\` (remote region queries) | $PHASTCONS_URL | UCSC hg38 phastCons 470-way | 2023-09-30 | $today (queried) | published MD5 \`b3b0faf07848d905540a2ab161a95cd2\` (whole file, md5sum.txt; not checked, region queries only) | UCSC: \"freely available for any use\" (https://genome.ucsc.edu/conditions.html); per-track restrictions are listed on track pages, which were not script-readable |"
  log_provenance_once 'hg38.2bit' \
    "| \`hg38.2bit\` (remote region queries) | $TWOBIT_URL | UCSC hg38 (GRCh38) reference, soft-masked | 2015-04-30 | $today (queried) | published MD5 \`dcc3ea27079aa6dc3f9deccd7275e0f8\` (whole file, md5sum.txt; not checked, region queries only) | UCSC: \"freely available for any use\" (https://genome.ucsc.edu/conditions.html) |"
  log_provenance_once 'cactus241way.phyloP.bw' \
    "| \`cactus241way.phyloP.bw\` (remote region queries) | $PHYLOP_URL | Zoonomia Cactus 241-way phyloP, via UCSC hg38 | 2021-05-10 | $today (queried) | published MD5 \`fffa7057e9afa1e177090108775d6418\` (listed as hg38.cactus241way.phyloP.bw in md5sum.txt; not checked, region queries only) | UCSC: \"freely available for any use\" (https://genome.ucsc.edu/conditions.html); per-track restrictions are listed on track pages, which were not script-readable |"
}

# --- Main loop over the loci ----------------------------------------------------
mkdir -p "$OUT"/{avi,gnomad,clinvar,phastcons470,phylop_cactus241,sequence} "$GNOMAD_TBI" "$UDC"

# Process substitution `< <(...)`, not `tail ... | while`: a piped loop runs in a
# subshell, so changes to n_fail inside it would be lost when it ends.
while IFS=$'\t' read -r gene _gene_id _tx chrom _strand _tx_start _tx_end \
                        win_start win_end _n_plp _n_blb _source; do
  region="$chrom:$win_start-$win_end"
  echo "$gene $region"
  extract_avi "$gene" "$region" $(( (win_end - win_start + 1) * 3 ))
  extract_gnomad "$gene" "$chrom" "$region"
  extract_clinvar "$gene" "$chrom" "$win_start" "$win_end"
  extract_bigwig phastcons470 "$PHASTCONS_URL" "$gene" "$chrom" "$win_start" "$win_end"
  extract_bigwig phylop_cactus241 "$PHYLOP_URL" "$gene" "$chrom" "$win_start" "$win_end"
  extract_sequence "$gene" "$chrom" "$win_start" "$win_end"
done < <(tail -n +2 "$LOCI")
log_remote_provenance

if (( n_fail > 0 )); then
  echo "$n_fail check(s) failed" >&2
  exit 1
fi
echo "all checks passed"
