#!/usr/bin/env python
"""Build data/features.parquet: one row per AVI SNV, with keys, target and 12 features.

Spec: CLAUDE.md §6 and the decisions table at the end of
notebooks/00_explore_sources.ipynb. Inputs are the per-locus slices in data/interim/
(scripts/02_extract_slices.sh), config/loci.tsv and the GENCODE GTF. Parsing lives in
scripts/slices.py, annotation rules in scripts/annotation.py and the label rule in
scripts/labels.py, so this script only assembles.

The frame `feat` starts as AVI's SNVs and grows one section at a time through left
joins; each section checks the row count is unchanged.

Run from the repo root:  python scripts/03_build_features.py
"""
import time

import numpy as np
import pandas as pd

# Running `python scripts/03_build_features.py` puts scripts/ on sys.path, so the
# helper modules import directly.
import annotation
import labels
import slices

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
OUT = slices.REPO / "data" / "features.parquet"
VKEY = ["gene", "chrom", "pos", "ref", "alt"]   # one variant
PKEY = ["gene", "chrom", "pos"]                 # one position (per-base sources)
AF_PSEUDOCOUNT = 1e-8                           # gnomad_af_log = log10(AF + 1e-8); unobserved -> -8

# Final layout (CLAUDE.md §6): keys, target, then features in the spec's numbering
KEYS = ["chrom", "pos", "ref", "alt", "variant_id", "gene"]
TARGET = ["clinvar_class", "clinvar_stars"]
FEATURES = ["avi_phred", "phastcons470", "phylop_cactus241", "gnomad_af_log",
            "dist_to_splice", "region_class", "substitution_type", "trinuc_context",
            "is_cpg", "gc_200bp", "rel_pos_in_gene", "coding_consequence"]
# Fixed category lists, so every homework gets the same one-hot columns in the same order
CATEGORIES = {
    "region_class": ["cds", "utr5", "utr3", "intron_proximal", "intron_deep", "upstream", "downstream"],
    "coding_consequence": ["synonymous", "missense", "nonsense", "start_lost", "stop_lost", "non-coding"],
    "substitution_type": annotation.SUBSTITUTIONS,
    "trinuc_context": annotation.TRINUCS,
}


def check_rows(feat: pd.DataFrame, expected: int, step: str) -> None:
    """Every section must leave the number of rows unchanged."""
    if len(feat) != expected:
        raise AssertionError(f"{step}: {len(feat):,} rows, expected {expected:,}")


# ---------------------------------------------------------------------------
# Section 1: load the slices; AVI's SNVs are the base table
# ---------------------------------------------------------------------------
def load_inputs() -> dict:
    sources = ["avi", "phastcons470", "phylop_cactus241", "gnomad", "clinvar", "sequence"]
    return {s: slices.load_source(s) for s in sources}


def base_table(avi: pd.DataFrame) -> pd.DataFrame:
    """Keys plus avi_phred. PHRED, not raw_score (notebook §1 decision)."""
    return avi[VKEY + ["PHRED"]].rename(columns={"PHRED": "avi_phred"})


# ---------------------------------------------------------------------------
# Section 2: per-position conservation scores
# ---------------------------------------------------------------------------
def add_conservation(feat: pd.DataFrame, phastcons: pd.DataFrame, phylop: pd.DataFrame) -> pd.DataFrame:
    """phastcons470 (NaN kept where UCSC has no score) and phylop_cactus241.

    many_to_one: the three SNVs at a position share that position's single score.
    """
    for src, col in [(phastcons, "phastcons470"), (phylop, "phylop_cactus241")]:
        feat = feat.merge(src[PKEY + [col]], on=PKEY, how="left", validate="many_to_one")
    return feat


# ---------------------------------------------------------------------------
# Section 3: gnomAD allele frequency
# ---------------------------------------------------------------------------
def add_gnomad(feat: pd.DataFrame, gnomad: pd.DataFrame) -> pd.DataFrame:
    """gnomad_af_log = log10(AF_joint + 1e-8) if observed (AC > 0 and PASS), else -8.

    Absent SNVs, records with AC = 0 and non-PASS records are all "not observed"
    (notebook §3 decision).
    """
    snv = gnomad.loc[gnomad["ref"].str.len().eq(1) & gnomad["alt"].str.len().eq(1)]
    observed = snv.loc[snv["AC_joint"].gt(0) & snv["FILTER"].eq("PASS"), VKEY + ["AF_joint"]]
    feat = feat.merge(observed, on=VKEY, how="left", validate="one_to_one")
    feat["gnomad_af_log"] = np.log10(feat["AF_joint"].fillna(0) + AF_PSEUDOCOUNT)
    return feat.drop(columns="AF_joint")


# ---------------------------------------------------------------------------
# Section 4: annotation relative to the MANE Select transcript
# ---------------------------------------------------------------------------
def add_annotation(feat: pd.DataFrame, models: dict) -> pd.DataFrame:
    """region_class, dist_to_splice (cap 100), rel_pos_in_gene (clipped) per position,
    then coding_consequence per SNV (it depends on ALT)."""
    positions = feat[PKEY].drop_duplicates()
    positions = positions.assign(
        region_class=annotation.region_class(positions, models),
        dist_to_splice=annotation.dist_to_splice(positions, models),
        rel_pos_in_gene=annotation.rel_pos_in_gene(positions, models),
    )
    feat = feat.merge(positions, on=PKEY, how="left", validate="many_to_one")
    feat["coding_consequence"] = annotation.coding_consequence(feat, models)
    return feat


# ---------------------------------------------------------------------------
# Section 5: sequence context (hg38, window +/-100 bp)
# ---------------------------------------------------------------------------
def add_sequence_context(feat: pd.DataFrame, sequence: pd.DataFrame) -> pd.DataFrame:
    """substitution_type, trinuc_context, is_cpg, gc_200bp.

    sequence_context returns a frame aligned to feat's index, so it attaches by index
    (join) rather than by key (merge).
    """
    arrays = annotation.genome_arrays(sequence)
    return feat.join(annotation.sequence_context(feat, arrays))


# ---------------------------------------------------------------------------
# Section 6: target
# ---------------------------------------------------------------------------
def add_target(feat: pd.DataFrame, clinvar: pd.DataFrame, loci: pd.DataFrame) -> pd.DataFrame:
    """clinvar_class (1 = P/LP, 0 = B/LB, <NA> = unlabelled) and clinvar_stars."""
    lab = labels.clinvar_labels(clinvar)
    feat = feat.merge(lab, on=VKEY, how="left", validate="one_to_one")

    # No label may be lost in the join (a labelled SNV missing from AVI would vanish)
    n_found = int(feat["clinvar_class"].notna().sum())
    if n_found != len(lab):
        raise AssertionError(f"{len(lab) - n_found} labelled SNVs not among AVI's SNVs")

    # Per-gene counts must equal those 01_select_loci.py computed with pysam
    counts = feat.groupby(["gene", "clinvar_class"]).size().unstack(fill_value=0)
    counts = counts.reindex(loci["gene"])
    expected = loci.set_index("gene")
    if not ((counts[1] == expected["n_plp"]).all() and (counts[0] == expected["n_blb"]).all()):
        raise AssertionError("label counts differ from config/loci.tsv")
    return feat


# ---------------------------------------------------------------------------
# Section 7: assemble, validate, write
# ---------------------------------------------------------------------------
def to_category(values: pd.Series, categories: list, name: str) -> pd.Series:
    """Cast to a fixed-category dtype. A value outside `categories` would silently become
    NaN in the cast, so check both directions first: nothing unexpected, nothing missing."""
    seen = set(values.dropna().unique())
    unexpected, absent = seen - set(categories), set(categories) - seen
    if unexpected or absent:
        raise AssertionError(f"{name}: unexpected {sorted(unexpected)}, never seen {sorted(absent)}")
    return values.astype(pd.CategoricalDtype(categories))


def assemble(feat: pd.DataFrame, loci: pd.DataFrame) -> pd.DataFrame:
    """variant_id, final column order and dtypes."""
    # built while chrom is still a plain string
    feat = feat.assign(variant_id=feat["chrom"] + ":" + feat["pos"].astype(str) + ":"
                       + feat["ref"] + ">" + feat["alt"])
    # loci.tsv is sorted by chromosome, so unique() gives chromosome order
    feat["gene"] = to_category(feat["gene"], loci["gene"].tolist(), "gene")
    feat["chrom"] = to_category(feat["chrom"], loci["chrom"].unique().tolist(), "chrom")
    for col, cats in CATEGORIES.items():
        feat[col] = to_category(feat[col], cats, col)
    feat["dist_to_splice"] = feat["dist_to_splice"].astype("int16")   # whole numbers 1..100
    return feat[KEYS + TARGET + FEATURES].reset_index(drop=True)


def validate(feat: pd.DataFrame, n_expected: int) -> None:
    """The checks listed in the plan; any failure stops the script before writing."""
    assert len(feat) == n_expected, "row count"
    assert feat["variant_id"].is_unique, "variant_id not unique"
    assert feat[KEYS].notna().all().all(), "missing key"

    # Missing values: only phastCons may be NaN (3 SNVs per unscored position)
    na = feat[FEATURES].isna().sum()
    assert (na.drop("phastcons470") == 0).all(), f"unexpected NaN: {na[na > 0].to_dict()}"
    assert na["phastcons470"] % 3 == 0, "phastCons NaN not whole positions"

    # Ranges
    assert feat["dist_to_splice"].between(1, annotation.DIST_CAP).all(), "dist_to_splice range"
    assert feat["rel_pos_in_gene"].between(0, 1).all(), "rel_pos_in_gene range"
    assert feat["gc_200bp"].between(0, 1).all(), "gc_200bp range"
    assert feat["gnomad_af_log"].between(np.log10(AF_PSEUDOCOUNT), 1e-6).all(), "gnomad_af_log range"
    assert (feat["avi_phred"] >= 0).all(), "avi_phred negative"

    # Internal consistency of the sequence features
    assert (feat["is_cpg"] == feat["trinuc_context"].astype(str).str.endswith("CG")).all(), "is_cpg"
    assert (feat["trinuc_context"].astype(str).str[1]
            == feat["substitution_type"].astype(str).str[0]).all(), "trinuc centre != substitution REF"


def summary(feat: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({"dtype": feat.dtypes.astype(str), "missing": feat.isna().sum()})


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    t0 = time.time()

    # --- Section 1 ---
    data = load_inputs()
    feat = base_table(data["avi"])
    loci = slices.load_loci()
    n_expected = int((3 * (loci["win_end"] - loci["win_start"] + 1)).sum())
    check_rows(feat, n_expected, "section 1")
    print(f"[1] base table: {len(feat):,} AVI SNVs (= 3 x total window length) "
          f"in {time.time() - t0:.0f}s")

    # --- Section 2 ---
    feat = add_conservation(feat, data["phastcons470"], data["phylop_cactus241"])
    check_rows(feat, n_expected, "section 2")
    print(f"[2] conservation: phastcons470 NaN on {feat['phastcons470'].isna().sum():,} rows "
          f"(= 3 x {feat['phastcons470'].isna().sum() // 3:,} positions); "
          f"phylop_cactus241 NaN on {feat['phylop_cactus241'].isna().sum():,}")

    # --- Section 3 ---
    feat = add_gnomad(feat, data["gnomad"])
    check_rows(feat, n_expected, "section 3")
    observed = feat["gnomad_af_log"] > np.log10(AF_PSEUDOCOUNT)
    print(f"[3] gnomAD: {observed.sum():,} SNVs observed (AC > 0 and PASS), "
          f"{observed.mean():.1%}; gnomad_af_log range "
          f"{feat['gnomad_af_log'].min():.2f} to {feat['gnomad_af_log'].max():.2f}")

    # --- Section 4 ---
    models = annotation.build_models(slices.load_mane_features(annotation.MODEL_FEATURES),
                                     data["sequence"])
    feat = add_annotation(feat, models)
    check_rows(feat, n_expected, "section 4")
    per_position = feat.drop_duplicates(PKEY)["region_class"].value_counts()
    print(f"[4] region_class (positions): {per_position.to_dict()}")
    print(f"    coding_consequence (SNVs): {feat['coding_consequence'].value_counts().to_dict()}")
    print(f"    dist_to_splice {feat['dist_to_splice'].min():.0f}-{feat['dist_to_splice'].max():.0f}; "
          f"rel_pos_in_gene {feat['rel_pos_in_gene'].min():.0f}-{feat['rel_pos_in_gene'].max():.0f}")

    # --- Section 5 ---
    feat = add_sequence_context(feat, data["sequence"])
    check_rows(feat, n_expected, "section 5")
    print(f"[5] substitution_type: {feat['substitution_type'].value_counts().sort_index().to_dict()}")
    print(f"    trinuc_context: {feat['trinuc_context'].nunique()} contexts; is_cpg {feat['is_cpg'].mean():.2%}; "
          f"gc_200bp {feat['gc_200bp'].min():.2f}-{feat['gc_200bp'].max():.2f}")

    # --- Section 6 ---
    feat = add_target(feat, data["clinvar"], loci)
    check_rows(feat, n_expected, "section 6")
    n_lab = int(feat["clinvar_class"].notna().sum())
    print(f"[6] clinvar_class: {n_lab:,} labelled ({int(feat['clinvar_class'].sum()):,} P/LP), "
          f"{len(feat) - n_lab:,} unlabelled; per-gene counts match config/loci.tsv")

    # --- Section 7 ---
    feat = assemble(feat, loci)
    validate(feat, n_expected)
    OUT.parent.mkdir(exist_ok=True)
    feat.to_parquet(OUT, engine="pyarrow", index=False)
    print(f"[7] all checks passed; wrote {OUT.relative_to(slices.REPO)} "
          f"({OUT.stat().st_size / 1e6:.1f} MB) in {time.time() - t0:.0f}s total\n")
    print(summary(feat).to_string())
