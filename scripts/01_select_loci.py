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
from itertools import combinations
from pathlib import Path

import numpy as np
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
MIN_PLP = 20  # eligibility: at least this many P/LP SNVs in the window ...
MIN_BLB = 20  # ... and at least this many B/LB SNVs
MAX_SPAN = 100_000  # eligibility: MANE transcript length (bp), keeps AVI row count manageable
EXCLUDED_CHROMS = {"chrY", "chrM"}
N_DRAW = 12  # genes drawn from the eligible pool
SEED = 2026  # numpy Generator seed for the draw
LOCI_OUT = Path("config/loci.tsv")
LOCI_COLUMNS = ["gene", "gene_id", "mane_transcript", "chrom", "strand", "tx_start",
                "tx_end", "win_start", "win_end", "n_plp", "n_blb", "source"]
# Chromosome sort order; plain string sorting would give chr1, chr10, chr11, ..., chr2
CHROM_RANK = {f"chr{i}": i for i in range(1, 23)} | {"chrX": 23, "chrY": 24, "chrM": 25}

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
# Section 3: eligibility rule (CLAUDE.md section 5)
# ---------------------------------------------------------------------------
def overlaps(chrom, start, end, other_chrom, other_start, other_end):
    """Do 1-based inclusive intervals overlap? Works elementwise on pandas Series.

    [a1, b1] and [a2, b2] overlap  <=>  a1 <= b2 and a2 <= b1 (same chromosome).
    """
    return (chrom == other_chrom) & (start <= other_end) & (other_start <= end)


def apply_eligibility(mane: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of `mane` with one boolean column per rule plus `eligible`.

    Paper loci are flagged `is_paper` and are never `eligible`; they are added
    separately in section 4. Overlap between candidates is also handled there.
    """
    paper = mane.loc[mane["gene"].isin(PAPER_LOCI)]
    assert len(paper) == len(PAPER_LOCI), f"paper locus missing from MANE: {PAPER_LOCI}"

    # OR together the overlap test against each of the 4 paper windows
    near_paper = pd.Series(False, index=mane.index)
    for p in paper.itertuples():
        near_paper |= overlaps(mane["chrom"], mane["win_start"], mane["win_end"],
                               p.chrom, p.win_start, p.win_end)

    # .assign returns a NEW DataFrame, so the caller's `mane` is not modified
    df = mane.assign(
        is_paper=mane["gene"].isin(PAPER_LOCI),
        ok_labels=(mane["n_plp"] >= MIN_PLP) & (mane["n_blb"] >= MIN_BLB),
        ok_span=(mane["tx_end"] - mane["tx_start"] + 1) <= MAX_SPAN,
        ok_chrom=~mane["chrom"].isin(EXCLUDED_CHROMS),
        ok_no_paper_overlap=~near_paper,
    )
    df["eligible"] = (~df["is_paper"] & df["ok_labels"] & df["ok_span"]
                      & df["ok_chrom"] & df["ok_no_paper_overlap"])
    return df


# ---------------------------------------------------------------------------
# Section 4: seeded draw and config/loci.tsv
# ---------------------------------------------------------------------------
def draw_loci(pool: pd.DataFrame, n: int, seed: int) -> pd.DataFrame:
    """Draw n genes at random from `pool`, skipping any whose window overlaps one
    already drawn. Rows are returned in draw order.

    Shuffle once, then walk down the shuffled list. This is the same as drawing one
    gene at a time without replacement and redrawing whenever it overlaps.
    """
    # Fix the order by a unique key first, so the draw depends only on the seed and on
    # which genes are in the pool, not on how earlier steps happened to sort the rows.
    pool = pool.sort_values("gene_id", ignore_index=True)
    rng = np.random.default_rng(seed)
    shuffled = pool.iloc[rng.permutation(len(pool))]

    chosen, skipped = [], []
    for g in shuffled.itertuples():
        if any(overlaps(g.chrom, g.win_start, g.win_end, c.chrom, c.win_start, c.win_end)
               for c in chosen):
            skipped.append(g.gene)
            continue
        chosen.append(g)
        if len(chosen) == n:
            break

    assert len(chosen) == n, f"pool ran out after {len(chosen)} genes"
    print(f"[section 4] skipped for overlapping an earlier draw: {skipped or 'none'}")
    # g.Index is the row label, so .loc recovers the full rows in draw order
    return shuffled.loc[[c.Index for c in chosen]]


def build_loci_table(mane: pd.DataFrame, drawn: pd.DataFrame) -> pd.DataFrame:
    """Paper loci + drawn genes -> the config/loci.tsv table, sorted and checked."""
    loci = pd.concat([
        mane.loc[mane["is_paper"]].assign(source="paper"),
        drawn.assign(source="drawn"),
    ])[LOCI_COLUMNS]
    # sort_values applies `key` to each sort column separately; only chrom needs a rank
    loci = loci.sort_values(
        ["chrom", "tx_start"],
        key=lambda col: col.map(CHROM_RANK) if col.name == "chrom" else col,
        ignore_index=True,
    )

    assert len(loci) == len(PAPER_LOCI) + N_DRAW
    assert (loci["source"] == "paper").sum() == len(PAPER_LOCI)
    assert loci["gene"].is_unique
    for a, b in combinations(loci.itertuples(), 2):   # all 120 pairs of the 16 loci
        assert not overlaps(a.chrom, a.win_start, a.win_end,
                            b.chrom, b.win_start, b.win_end), f"{a.gene} overlaps {b.gene}"
    return loci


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

    # --- Section 3 ---
    mane = apply_eligibility(mane)
    rules = ["ok_labels", "ok_span", "ok_chrom", "ok_no_paper_overlap"]
    cand = mane.loc[~mane["is_paper"]]
    print(f"\nEligibility over {len(cand):,} non-paper genes")
    print(f"  {'rule':22s} {'fails alone':>12s} {'remaining (in order)':>22s}")
    remaining = pd.Series(True, index=cand.index)
    for rule in rules:
        remaining &= cand[rule]
        print(f"  {rule:22s} {(~cand[rule]).sum():>12,} {remaining.sum():>22,}")
    pool = mane.loc[mane["eligible"]]
    assert len(pool) == remaining.sum()
    print(f"  eligible pool: {len(pool):,}")

    print("\nGenes excluded only because their window overlaps a paper locus:")
    only_overlap = cand.loc[~cand["ok_no_paper_overlap"]
                            & cand[["ok_labels", "ok_span", "ok_chrom"]].all(axis=1)]
    print("  " + (", ".join(only_overlap["gene"]) or "(none)"))
    print("All genes whose window overlaps a paper locus:",
          ", ".join(cand.loc[~cand["ok_no_paper_overlap"], "gene"]))

    print("\nPaper loci against the rules (they are force-included regardless):")
    print(mane.loc[mane["is_paper"], ["gene", "n_plp", "n_blb"] + rules[:3]].to_string(index=False))

    win_len = pool["win_end"] - pool["win_start"] + 1
    print(f"\nEligible pool: window length median {win_len.median():,.0f} bp, "
          f"mean {win_len.mean():,.0f} bp -> 12 genes ~ {12 * win_len.mean() * 3:,.0f} AVI rows")
    print("Eligible pool by chromosome:",
          pool["chrom"].value_counts().sort_index(key=lambda idx: idx.map(CHROM_RANK)).to_dict())

    # --- Section 4 ---
    drawn = draw_loci(pool, N_DRAW, SEED)
    print(f"\nDrawn (seed {SEED}, in draw order): {', '.join(drawn['gene'])}")

    loci = build_loci_table(mane, drawn)
    LOCI_OUT.parent.mkdir(exist_ok=True)
    loci.to_csv(LOCI_OUT, sep="\t", index=False)

    win_len = loci["win_end"] - loci["win_start"] + 1
    print(f"\nWrote {LOCI_OUT}:")
    print(loci.assign(win_len=win_len)[
        ["gene", "source", "chrom", "strand", "mane_transcript", "win_len", "n_plp", "n_blb"]
    ].to_string(index=False))
    n_lab = loci["n_plp"] + loci["n_blb"]
    print(f"\nTotal: {win_len.sum():,} bp -> {3 * win_len.sum():,} AVI rows; "
          f"{loci['n_plp'].sum():,} P/LP + {loci['n_blb'].sum():,} B/LB = {n_lab.sum():,} labelled SNVs")
    print(f"Largest gene share of labels: {loci.loc[n_lab.idxmax(), 'gene']} "
          f"{n_lab.max() / n_lab.sum():.0%} (was 73% with the four paper loci alone)")
