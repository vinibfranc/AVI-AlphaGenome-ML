"""Load the per-locus raw slices written by 02_extract_slices.sh.

Helper module, not a pipeline step: imported by notebooks/00_explore_sources.ipynb and
(later) 03_build_features.py, so both parse the slices identically.

Each source is returned as ONE long DataFrame: the 16 per-gene files concatenated, with
a leading `gene` column. Key columns are renamed #CHROM/POS/REF/ALT -> chrom/pos/ref/alt
(identical across sources, so joins read naturally); every other column keeps its
source name (PHRED, AF_joint, CLNSIG, ...) so it can be traced to the source docs.
Positions are 1-based, as in every slice.
"""
import gzip
import re
from pathlib import Path

import pandas as pd

# Resolved from this file, not the working directory, so imports work from anywhere.
REPO = Path(__file__).resolve().parents[1]
INTERIM = REPO / "data" / "interim"
LOCI_TSV = REPO / "config" / "loci.tsv"
GTF = REPO / "data" / "raw" / "gencode.v46.annotation.gtf.gz"

KEY_RENAME = {"#CHROM": "chrom", "POS": "pos", "REF": "ref", "ALT": "alt"}
KEY_DTYPES = {"#CHROM": "str", "POS": "int64", "REF": "str", "ALT": "str"}

# Per source: dtype of each non-key column, and which token means "missing" in it.
# Missing tokens are declared per column, so key columns can never become NaN
# (e.g. ClinVar's ALT "." stays the literal string ".").
SOURCES = {
    "avi": {
        "dtype": {"raw_score": "float64", "PHRED": "float64"},
        "na": {},                                   # AVI has no missing values
    },
    "gnomad": {
        "dtype": {"FILTER": "str", "AC_joint": "Int64", "AN_joint": "Int64",
                  "AF_joint": "float64", "fafmax_faf95_max_joint": "float64"},
        "na_token": ".",                            # VCF convention
    },
    "clinvar": {
        "dtype": {"ID": "int64", "CLNSIG": "str", "CLNREVSTAT": "str", "CLNSIGCONF": "str",
                  "CLNVC": "str", "GENEINFO": "str", "MC": "str", "ORIGIN": "str"},
        "na_token": ".",
    },
    "phastcons470": {"dtype": {"phastcons470": "float64"}, "na_token": "NA"},
    "phylop_cactus241": {"dtype": {"phylop_cactus241": "float64"}, "na_token": "NA"},
    "sequence": {"dtype": {"base": "str"}, "na": {}},   # soft-masked: case is meaningful
}


def load_loci() -> pd.DataFrame:
    """config/loci.tsv: one row per study locus (1-based inclusive windows)."""
    return pd.read_csv(LOCI_TSV, sep="\t")


def _read_slice(path: Path, source: str) -> pd.DataFrame:
    spec = SOURCES[source]
    value_cols = list(spec["dtype"])
    na = spec.get("na", {c: [spec["na_token"]] for c in value_cols} if "na_token" in spec else {})
    return pd.read_csv(
        path, sep="\t",
        dtype={**KEY_DTYPES, **spec["dtype"]},
        na_values=na,
        keep_default_na=False,   # only the tokens declared above mean "missing"
    ).rename(columns=KEY_RENAME)


def load_source(source: str, genes: list[str] | None = None) -> pd.DataFrame:
    """All per-gene slices of one source as a single frame with a leading `gene` column."""
    if source not in SOURCES:
        raise ValueError(f"unknown source {source!r}; choose from {list(SOURCES)}")
    loci = load_loci()
    if genes is not None:
        loci = loci.loc[loci["gene"].isin(genes)]

    frames = []
    for locus in loci.itertuples():
        df = _read_slice(INTERIM / source / f"{locus.gene}.tsv.gz", source)
        bad = (df["chrom"] != locus.chrom).sum()
        if bad:
            raise ValueError(f"{source}/{locus.gene}: {bad} rows not on {locus.chrom}")
        frames.append(df.assign(gene=locus.gene))

    out = pd.concat(frames, ignore_index=True)
    # gene first, then the source's own columns
    return out[["gene"] + [c for c in out.columns if c != "gene"]]


def _attr(attrs: str, key: str) -> str | None:
    m = re.search(rf'\b{key} "([^"]*)";', attrs)
    return m.group(1) if m else None


def load_mane_features(features=("exon", "CDS", "UTR")) -> pd.DataFrame:
    """Exon / CDS / UTR records of the 16 loci's MANE Select transcripts, from the GTF.

    Coordinates stay 1-based inclusive (GTF convention). Scans the whole GTF (~30 s).
    """
    loci = load_loci()
    tx_to_gene = dict(zip(loci["mane_transcript"], loci["gene"]))
    rows = []
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#") or 'tag "MANE_Select"' not in line:
                continue
            chrom, _, feature, start, end, _, strand, _, attrs = line.rstrip("\n").split("\t")
            if feature not in features:
                continue
            tx = _attr(attrs, "transcript_id")
            if tx not in tx_to_gene:
                continue
            exon_number = _attr(attrs, "exon_number")
            rows.append({"gene": tx_to_gene[tx], "feature": feature, "chrom": chrom,
                         "start": int(start), "end": int(end), "strand": strand,
                         "exon_number": int(exon_number) if exon_number else None})
    return pd.DataFrame(rows).astype({"exon_number": "Int64"})
