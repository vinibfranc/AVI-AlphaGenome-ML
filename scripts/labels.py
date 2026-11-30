"""ClinVar label rule (CLAUDE.md §6), applied to the per-locus ClinVar slices.

Helper module, not a pipeline step: imported by 03_build_features.py (and any notebook).
01_select_loci.py applies the same rule with pysam to the whole VCF; the per-gene counts
in config/loci.tsv are the reconciliation check between the two.
"""
import pandas as pd

KEY = ["gene", "chrom", "pos", "ref", "alt"]
BASES = {"A", "C", "G", "T"}
MIN_STARS = 1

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
PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}   # class 1
BLB = {"Benign", "Likely_benign", "Benign/Likely_benign"}                   # class 0


def clinvar_labels(cv: pd.DataFrame, min_stars: int = MIN_STARS) -> pd.DataFrame:
    """One row per labelled SNV: KEY + clinvar_class (1 = P/LP, 0 = B/LB) + clinvar_stars.

    `cv` is slices.load_source("clinvar"). Rule: REF and ALT single bases in A/C/G/T;
    CLNSIG P/LP or B/LB; >= `min_stars`; GENEINFO names the locus gene; no ORIGIN filter.
    """
    snv = cv.loc[cv["ref"].isin(BASES) & cv["alt"].isin(BASES)]

    # Records without a germline classification (CLNSIG missing) carry only somatic /
    # oncogenicity classifications and have no CLNREVSTAT. Every other record must have
    # a review status we know how to score.
    germline = snv["CLNSIG"].notna()
    unknown = set(snv.loc[germline, "CLNREVSTAT"]) - set(STARS)
    if unknown:
        raise ValueError(f"unmapped ClinVar review status: {sorted(unknown)}")
    stars = snv["CLNREVSTAT"].map(STARS)          # NaN where there is no germline class

    # GENEINFO is "SYM:ID|SYM:ID"; the label counts only if it names this locus's gene
    symbols = snv["GENEINFO"].fillna("").str.split("|").apply(
        lambda pairs: {p.split(":")[0] for p in pairs if p})
    names_locus = pd.Series([g in s for g, s in zip(snv["gene"], symbols)], index=snv.index)

    keep = snv["CLNSIG"].isin(PLP | BLB) & (stars >= min_stars) & names_locus
    out = snv.loc[keep, KEY].assign(
        clinvar_class=snv.loc[keep, "CLNSIG"].isin(PLP).astype("Int8"),
        clinvar_stars=stars[keep].astype("Int8"),
    )
    if out.duplicated(KEY).any():
        raise ValueError("duplicate labelled SNVs")
    return out.reset_index(drop=True)
