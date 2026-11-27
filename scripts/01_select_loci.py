#!/usr/bin/env python
"""Select the 16 study loci and write config/loci.tsv.

The four paper loci (BRCA1, HBB, DNM1, PLA2G7) are always included. Twelve more are
drawn with a fixed seed from protein-coding genes that pass the eligibility rule
in CLAUDE.md section 5.

All coordinates come from each gene's MANE Select transcript (GENCODE v46) and are
1-based and inclusive, the same convention as GTF and VCF.

Run from the repo root:  python scripts/01_select_loci.py
"""
import gzip
import re
from collections import Counter
from pathlib import Path

import pandas as pd
import pysam

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
GTF = Path("data/raw/gencode.v46.annotation.gtf.gz")
CLINVAR = Path("data/raw/clinvar.vcf.gz")
FLANK = 5_000  # bp added on each side of the MANE transcript
PAPER_LOCI = ["BRCA1", "HBB", "DNM1", "PLA2G7"]
MIN_STARS = 1  # ClinVar review-status threshold used for the selection counts

# ClinVar review status (CLNREVSTAT) -> gold stars.
# Source: https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/
STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "no_assertion_criteria_provided": 0,
    "no_classification_provided": 0,
    "no_classification_for_the_single_variant": 0,
}
# Clinical significance (CLNSIG) values kept as labels; anything else is dropped.
PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}  # label 1
BLB = {"Benign", "Likely_benign", "Benign/Likely_benign"}                  # label 0


# ---------------------------------------------------------------------------
# Section 1: MANE Select transcripts from the GENCODE GTF
# ---------------------------------------------------------------------------
def _attr(attrs: str, key: str) -> str | None:
    """Return the value of `key "value";` from GTF column 9, or None if absent."""
    m = re.search(rf'\b{key} "([^"]*)";', attrs)
    return m.group(1) if m else None


def load_mane_transcripts(gtf_path: Path) -> pd.DataFrame:
    """One row per MANE Select transcript, with its gene, span and ±FLANK window."""
    rows = []
    with gzip.open(gtf_path, "rt") as fh:
        for line in fh:
            # Cheap substring test first: discards ~99% of lines without splitting them.
            # The quotes make it an exact tag match (not e.g. MANE_Plus_Clinical).
            if 'tag "MANE_Select"' not in line:
                continue
            chrom, _source, feature, start, end, _score, strand, _frame, attrs = (
                line.rstrip("\n").split("\t")
            )
            # The tag is repeated on the transcript's exon/CDS/UTR lines; keep one row.
            if feature != "transcript":
                continue
            rows.append({
                "gene": _attr(attrs, "gene_name"),
                "gene_id": _attr(attrs, "gene_id"),
                "gene_type": _attr(attrs, "gene_type"),
                "mane_transcript": _attr(attrs, "transcript_id"),
                "chrom": chrom,
                "strand": strand,
                "tx_start": int(start),   # GTF: 1-based, inclusive
                "tx_end": int(end),
            })

    df = pd.DataFrame(rows)

    # B2 requires exactly one MANE Select per gene. Keep only those, report the rest.
    n_per_gene = df.groupby("gene_id")["mane_transcript"].transform("size")
    multi = df.loc[n_per_gene > 1, "gene"].unique()
    if len(multi):
        print(f"[section 1] dropping {len(multi)} gene(s) with >1 MANE Select: {list(multi)}")
    df = df.loc[n_per_gene == 1]   # no .copy() needed: pandas 3 Copy-on-Write

    # Window = transcript ±FLANK, still 1-based inclusive; clip so it can't go below 1.
    df["win_start"] = (df["tx_start"] - FLANK).clip(lower=1)
    df["win_end"] = df["tx_end"] + FLANK

    return df.sort_values(["chrom", "tx_start"], ignore_index=True)


# ---------------------------------------------------------------------------
# Section 2: ClinVar labelled SNVs, counted per MANE window
# ---------------------------------------------------------------------------
def load_clinvar_labelled_snvs(vcf_path: Path) -> pd.DataFrame:
    """Every ClinVar SNV with a P/LP or B/LB classification, at any star level.

    One row per variant. `genes` is the list of symbols in GENEINFO.
    """
    rows = []
    skipped_status = Counter()   # review statuses missing from STARS (should be none)
    with pysam.VariantFile(str(vcf_path)) as vcf:
        for rec in vcf:          # streams the whole file; the index isn't needed
            # SNV = exactly one ALT, and both REF and ALT one base long
            if rec.alts is None or len(rec.alts) != 1:
                continue
            if len(rec.ref) != 1 or len(rec.alts[0]) != 1:
                continue

            # CLNSIG / CLNREVSTAT are declared Number=. in the header, so pysam splits
            # them on commas into tuples. Re-join to recover the original string.
            clnsig = ",".join(rec.info.get("CLNSIG", ()))
            if clnsig in PLP:
                label = 1
            elif clnsig in BLB:
                label = 0
            else:
                continue

            revstat = ",".join(rec.info.get("CLNREVSTAT", ()))
            if revstat not in STARS:
                skipped_status[revstat] += 1
                continue

            geneinfo = rec.info.get("GENEINFO")          # e.g. "BRCA1:672|NBR2:10230"
            genes = [g.split(":")[0] for g in geneinfo.split("|")] if geneinfo else []

            rows.append({
                "chrom": "chrM" if rec.chrom == "MT" else f"chr{rec.chrom}",  # ClinVar: "17"
                "pos": rec.pos,          # pysam .pos is 1-based (VCF POS); .start is 0-based
                "ref": rec.ref,
                "alt": rec.alts[0],
                "clnsig": clnsig,
                "label": label,
                "stars": STARS[revstat],
                "genes": genes,
            })

    if skipped_status:
        print(f"[section 2] skipped unknown review statuses: {dict(skipped_status)}")
    return pd.DataFrame(rows)


def count_labels_per_window(mane: pd.DataFrame, clinvar: pd.DataFrame,
                            min_stars: int) -> pd.DataFrame:
    """Add n_plp / n_blb: SNVs inside each gene's window whose GENEINFO names that gene."""
    cv = clinvar.loc[clinvar["stars"] >= min_stars]

    # explode: one row per (variant, gene in GENEINFO); a 2-gene variant becomes 2 rows
    cv = cv.explode("genes").rename(columns={"genes": "gene"})

    # inner merge keeps only pairs whose gene has a MANE window on the same chromosome
    hits = cv.merge(mane[["gene", "chrom", "win_start", "win_end"]],
                    on=["gene", "chrom"], how="inner")
    # Series.between is inclusive on both ends by default, as our 1-based windows are
    hits = hits.loc[hits["pos"].between(hits["win_start"], hits["win_end"])]

    # per gene: how many rows have label 1 and label 0 -> two columns
    counts = (hits.groupby("gene")["label"]
                  .value_counts()
                  .unstack(fill_value=0)
                  .rename(columns={1: "n_plp", 0: "n_blb"}))

    # left merge keeps genes with no labelled SNVs (their counts are NaN -> 0)
    out = mane.merge(counts[["n_plp", "n_blb"]], left_on="gene", right_index=True, how="left")
    out[["n_plp", "n_blb"]] = out[["n_plp", "n_blb"]].fillna(0).astype(int)
    return out


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    mane = load_mane_transcripts(GTF)

    print(f"MANE Select transcripts (one per gene): {len(mane):,}")
    print("gene_type counts:", mane["gene_type"].value_counts().to_dict())
    print("chromosomes:", sorted(mane["chrom"].unique(), key=lambda c: (len(c), c)))

    dup_names = mane.loc[mane["gene"].duplicated(keep=False)]
    print(f"gene names on more than one gene_id: {len(dup_names)} rows")
    if len(dup_names):
        print(dup_names[["gene", "gene_id", "chrom", "tx_start"]].to_string(index=False))

    print("\nPaper loci (compare with Stage 0):")
    cols = ["gene", "mane_transcript", "chrom", "strand", "tx_start", "tx_end", "win_start", "win_end"]
    print(mane.loc[mane["gene"].isin(PAPER_LOCI), cols].to_string(index=False))

    # --- Section 2 ---
    clinvar = load_clinvar_labelled_snvs(CLINVAR)
    print(f"\nClinVar labelled SNVs (P/LP or B/LB, any stars): {len(clinvar):,}")
    print("label x stars:")
    print(pd.crosstab(clinvar["label"], clinvar["stars"], margins=True).to_string())
    n_nogene = (clinvar["genes"].str.len() == 0).sum()
    print(f"SNVs with no GENEINFO: {n_nogene:,}")
    cv_symbols = set(clinvar["genes"].explode().dropna())
    print(f"distinct GENEINFO symbols: {len(cv_symbols):,}; "
          f"not a MANE gene name in GENCODE v46: {len(cv_symbols - set(mane['gene'])):,}")

    mane = count_labels_per_window(mane, clinvar, MIN_STARS)
    print(f"\nPer-window counts at >= {MIN_STARS} star (Stage 0, unfiltered: "
          "BRCA1 1032/3502, HBB 192/792, DNM1 64/566, PLA2G7 3/27):")
    print(mane.loc[mane["gene"].isin(PAPER_LOCI), ["gene", "n_plp", "n_blb"]].to_string(index=False))

    print("\nPreview for section 3 (label thresholds only, nothing else applied):")
    for t in (10, 20, 30, 50):
        n = ((mane["n_plp"] >= t) & (mane["n_blb"] >= t)).sum()
        print(f"  genes with >= {t} P/LP and >= {t} B/LB: {n:,}")
