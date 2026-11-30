"""Annotation features relative to each locus's MANE Select transcript (CLAUDE.md §5, B2).

Helper module, not a pipeline step: used by notebooks/00_explore_sources.ipynb and
03_build_features.py. All positions are 1-based (GTF and slice convention).

Functions take a frame with at least `gene` and `pos` (plus `ref`/`alt` for consequences)
and return a Series aligned to its index.
"""
from itertools import product

import numpy as np
import pandas as pd

import slices

# Standard genetic code. Codons enumerated with the first base varying slowest over
# T, C, A, G (the textbook table layout); * = stop.
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {"".join(c): aa for c, aa in zip(product("TCAG", repeat=3), _AMINO)}
_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

MODEL_FEATURES = ("exon", "CDS", "UTR", "stop_codon")

# Decided in notebooks/00_explore_sources.ipynb §5 (28 Nov 2026)
DIST_CAP = 100      # bp; AVI and label signals are flat beyond this
PROXIMAL_BP = 8     # intronic bases from a junction counted as intron_proximal

# Sequence-context definitions (decided 30 Nov 2026, planning 03_build_features.py)
GC_FLANK = 100      # bp each side of the variant for gc_200bp; the variant base is excluded
SUBSTITUTIONS = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]          # pyrimidine strand
TRINUCS = [f"{a}{c}{b}" for c in "CT" for a in "ACGT" for b in "ACGT"]  # 32, centre C or T


def complement(base: str) -> str:
    return base.translate(_COMPLEMENT)


def build_models(features: pd.DataFrame, sequence: pd.DataFrame) -> dict:
    """One dict per gene: strand, transcript span, exons, splice junctions, coding sequence.

    `features`: slices.load_mane_features(MODEL_FEATURES); `sequence`: the sequence slice.
    """
    loci = slices.load_loci().set_index("gene")
    models = {}
    for gene, f in features.groupby("gene"):
        strand = loci.at[gene, "strand"]
        exons = f.loc[f["feature"] == "exon", ["start", "end"]].sort_values("start").to_numpy()

        # Splice junctions sit between an exon's last base and the next intron base.
        # Store each as a half-integer (e.g. 100.5 lies between bases 100 and 101), so
        # the distance from a base is |pos - junction| + 0.5: adjacent bases get 1.
        junctions = np.concatenate([exons[:-1, 1] + 0.5, exons[1:, 0] - 0.5])

        # Coding sequence = CDS + stop codon (GENCODE's CDS excludes the stop codon),
        # in transcript 5'->3' order: ascending on +, descending on -.
        coding = f.loc[f["feature"].isin(["CDS", "stop_codon"])]
        positions = np.concatenate([np.arange(s, e + 1) for s, e in zip(coding["start"], coding["end"])])
        positions = np.sort(positions)
        if strand == "-":
            positions = positions[::-1]

        seq = sequence.loc[sequence["gene"] == gene]
        base_at = dict(zip(seq["pos"], seq["base"].str.upper()))
        cds = "".join(base_at[p] for p in positions)
        if strand == "-":
            cds = complement(cds)   # positions already reversed: reverse + complement

        models[gene] = {
            "strand": strand,
            "tx_start": int(loci.at[gene, "tx_start"]), "tx_end": int(loci.at[gene, "tx_end"]),
            "exons": exons, "junctions": junctions,
            "cds_positions": positions, "cds_seq": cds,
            "cds_index": pd.Series(np.arange(len(positions)), index=positions),
        }
    return models


def translate(seq: str) -> str:
    return "".join(CODON_TABLE[seq[i:i + 3]] for i in range(0, len(seq) - 2, 3))


def check_models(models: dict) -> pd.DataFrame:
    """Per-gene reading-frame checks; any failure means a coordinate or strand bug."""
    rows = []
    for gene, m in models.items():
        protein = translate(m["cds_seq"])
        rows.append({"gene": gene, "strand": m["strand"], "coding_bp": len(m["cds_seq"]),
                     "length_multiple_of_3": len(m["cds_seq"]) % 3 == 0,
                     "starts_ATG": m["cds_seq"][:3] == "ATG", "ends_with_stop": protein.endswith("*"),
                     "internal_stops": protein[:-1].count("*"), "protein_aa": len(protein) - 1})
    return pd.DataFrame(rows).set_index("gene")


def dist_to_splice(df: pd.DataFrame, models: dict, cap: int | None = DIST_CAP) -> pd.Series:
    """Bases from each position to the nearest MANE exon-intron junction (adjacent = 1).

    Capped at `cap`; single-exon transcripts (no junction) get the cap. With cap=None the
    raw distance is returned, and single-exon transcripts get NaN.
    """
    out = pd.Series(np.nan, index=df.index)
    for gene, rows in df.groupby("gene").groups.items():
        j = models[gene]["junctions"]
        if len(j) == 0:
            continue
        pos = df.loc[rows, "pos"].to_numpy()[:, None]
        out.loc[rows] = np.abs(pos - j).min(axis=1) + 0.5
    if cap is not None:
        out = out.fillna(cap).clip(upper=cap)
    return out


def region_class(df: pd.DataFrame, models: dict, proximal_bp: int = PROXIMAL_BP) -> pd.Series:
    """cds / utr5 / utr3 / intron_proximal / intron_deep / upstream / downstream.

    "cds" includes the stop codon. intron_proximal = intronic and within `proximal_bp`
    bases of a junction. upstream/downstream follow the transcript's strand.
    """
    dist = dist_to_splice(df, models, cap=None)
    out = pd.Series(pd.NA, index=df.index, dtype="string")
    for gene, rows in df.groupby("gene").groups.items():
        m = models[gene]
        pos = df.loc[rows, "pos"].to_numpy()
        plus = m["strand"] == "+"
        in_exon = ((pos[:, None] >= m["exons"][:, 0]) & (pos[:, None] <= m["exons"][:, 1])).any(axis=1)
        in_cds = np.isin(pos, m["cds_positions"])
        lo, hi = m["cds_positions"].min(), m["cds_positions"].max()
        in_tx = (pos >= m["tx_start"]) & (pos <= m["tx_end"])
        before = pos < m["tx_start"]          # genomically left of the transcript
        five_side_utr = (pos < lo) if plus else (pos > hi)
        proximal = dist.loc[rows].to_numpy() <= proximal_bp
        out.loc[rows] = np.select(
            [in_cds, in_exon & five_side_utr, in_exon, in_tx & proximal, in_tx,
             before == plus],   # left of a + transcript, or right of a - one, is upstream
            ["cds", "utr5", "utr3", "intron_proximal", "intron_deep", "upstream"],
            "downstream")
    return out


def rel_pos_in_gene(df: pd.DataFrame, models: dict, clip: bool = True) -> pd.Series:
    """Position along the transcript, 5' end = 0, 3' end = 1.

    Flanks are clipped to 0 (upstream) and 1 (downstream); with clip=False they fall
    outside [0, 1] by an amount that depends on transcript length.
    """
    out = pd.Series(np.nan, index=df.index)
    for gene, rows in df.groupby("gene").groups.items():
        m = models[gene]
        frac = (df.loc[rows, "pos"] - m["tx_start"]) / (m["tx_end"] - m["tx_start"])
        out.loc[rows] = frac if m["strand"] == "+" else 1 - frac
    return out.clip(0, 1) if clip else out


def coding_consequence(df: pd.DataFrame, models: dict) -> pd.Series:
    """synonymous / missense / nonsense / stop_lost / start_lost / non-coding, per SNV.

    Uses the MANE coding sequence (CDS + stop codon). A change between two stop codons
    counts as synonymous (VEP's "stop_retained").
    """
    out = pd.Series("non-coding", index=df.index, dtype="string")
    for gene, rows in df.groupby("gene").groups.items():
        m = models[gene]
        sub = df.loc[rows]
        idx = sub["pos"].map(m["cds_index"])           # coding index, NaN if not coding
        coding = idx.notna()
        if not coding.any():
            continue
        plus = m["strand"] == "+"
        cds = m["cds_seq"]
        labels = []
        for i, ref, alt in zip(idx[coding].astype(int), sub.loc[coding, "ref"], sub.loc[coding, "alt"]):
            ref_c, alt_c = (ref, alt) if plus else (complement(ref), complement(alt))
            assert cds[i] == ref_c, f"{gene}: REF mismatch at coding index {i}"
            start = i - i % 3
            codon = cds[start:start + 3]
            new = codon[:i % 3] + alt_c + codon[i % 3 + 1:]
            aa, aa_new = CODON_TABLE[codon], CODON_TABLE[new]
            if start == 0 and aa_new != "M":
                labels.append("start_lost")
            elif aa == aa_new:
                labels.append("synonymous")
            elif aa_new == "*":
                labels.append("nonsense")
            elif aa == "*":
                labels.append("stop_lost")
            else:
                labels.append("missense")
        out.loc[sub.index[coding]] = labels
    return out


# ---------------------------------------------------------------------------
# Sequence context (hg38 sequence slice: each window ±100 bp, one row per base)
# ---------------------------------------------------------------------------
def genome_arrays(sequence: pd.DataFrame) -> dict:
    """gene -> (first 1-based position, upper-case base array). Index = pos - first."""
    arrays = {}
    for gene, s in sequence.groupby("gene"):
        pos = s["pos"].to_numpy()
        assert (np.diff(pos) == 1).all(), f"{gene}: sequence positions not consecutive"
        arrays[gene] = (int(pos[0]), s["base"].str.upper().to_numpy(dtype="U1"))
    return arrays


def sequence_context(df: pd.DataFrame, arrays: dict, flank: int = GC_FLANK) -> pd.DataFrame:
    """substitution_type, trinuc_context, is_cpg and gc_200bp for each SNV in `df`.

    substitution_type and trinuc_context are on the pyrimidine strand: an SNV whose REF is
    A or G is described from the other strand (triplet reverse-complemented, ALT
    complemented), so G>A in C.G.T becomes C>T in A.C.G. is_cpg is strand-independent:
    REF is the C or the G of a CpG on the + strand. gc_200bp is the G/C fraction of the
    `flank` bases on each side, excluding the variant base itself.
    """
    n = len(df)
    prev, nxt = np.empty(n, dtype="U1"), np.empty(n, dtype="U1")
    gc = np.empty(n)
    pos_all = df["pos"].to_numpy()
    # .indices gives each gene's rows as POSITIONS (0..n-1), so plain numpy indexing works
    for gene, rows in df.groupby("gene").indices.items():
        first, bases = arrays[gene]
        i = pos_all[rows] - first                         # 1-based pos -> array index
        assert (i - flank >= 0).all() and (i + flank < len(bases)).all(), f"{gene}: window past padding"
        prev[rows], nxt[rows] = bases[i - 1], bases[i + 1]

        is_gc = np.isin(bases, ["G", "C"])
        csum = np.concatenate([[0], np.cumsum(is_gc)])    # csum[k] = G/C count in bases[:k]
        window = csum[i + flank + 1] - csum[i - flank]    # bases i-flank .. i+flank inclusive
        gc[rows] = (window - is_gc[i]) / (2 * flank)      # drop the variant base itself

    ref = df["ref"].to_numpy(dtype="U1")
    alt = df["alt"].to_numpy(dtype="U1")
    flip = np.isin(ref, ["A", "G"])
    comp = lambda a: np.char.translate(a, _COMPLEMENT)    # elementwise complement
    c_ref = np.where(flip, comp(ref), ref)
    c_alt = np.where(flip, comp(alt), alt)
    five = np.where(flip, comp(nxt), prev)                # reverse complement swaps the flanks
    three = np.where(flip, comp(prev), nxt)

    return pd.DataFrame({
        "substitution_type": np.char.add(np.char.add(c_ref, ">"), c_alt),
        "trinuc_context": np.char.add(np.char.add(five, c_ref), three),
        "is_cpg": ((ref == "C") & (nxt == "G")) | ((ref == "G") & (prev == "C")),
        "gc_200bp": gc,
    }, index=df.index)
