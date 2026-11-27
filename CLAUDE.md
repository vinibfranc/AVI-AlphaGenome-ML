# AVI coursework project — context and spec

Context file for Claude Code. Written 25 Nov 2026 from a planning conversation.
Drop this in the repo root (rename to `CLAUDE.md` if you want it auto-loaded).

---

## 1. Who and why

Vinicius Bonetti Franceschi — PhD student, Imperial College London (Volz / Faria labs).
Background: computational phylogenetics, pathogen genomics, pathogen variant fitness
estimation. Strong R, Python, Shell, Nextflow, Snakemake. Limited deep-learning
experience — this project is partly to build and demonstrate ML competence.

Two purposes at once:

1. **Coursework.** Imperial "Machine Learning with Python" parts 1–3 (scikit-learn),
   Nov–Dec 2026. Homework 1 and 2 must both be satisfied by the same dataset.
2. **Portfolio.** Supporting a Google DeepMind Student Researcher 2027 application
   (Genomics team, London). Applications close **13 December 2026**. The repo should
   be clean and legible to a genomics-ML reviewer. Prefer a small finished thing with
   a good README over an ambitious half-built thing.

Implication for how to work: favour clarity and correctness over cleverness. Every
analysis decision should be explainable in one sentence in the README.

---

## 2. The scientific question

AlphaGenome Atlas (DeepMind, medRxiv preprint 2026) ran AlphaGenome as in-silico
saturation mutagenesis across the whole human genome, then trained the **AlphaGenome
Variant Impact (AVI)** score — a linear hypernetwork over **18 features** — to
prioritise variants. Ten of those features come from AlphaGenome's deep-learning
modality predictions; the rest are AlphaMissense, two conservation scores, three VEP
protein loss-of-function consequences, and two indel-type indicators.

AVI's training labels are a **proxy**: gnomAD v4.1 population-max filtering allele
frequency thresholded at 0.001 (above = benign/0, below = impactful/1). No functional
measurements in the training signal.

**Our question:** how much of AVI's variant-prioritisation signal is recoverable from
public, non-deep-learning features alone (conservation, annotation, sequence context,
allele frequency)? Equivalently — what is the deep learning actually buying?

This mirrors the ablation analysis in the paper's Table S2, which reported that
removing AlphaGenome features degraded non-coding performance while removing protein
features degraded coding performance. We are asking a related but external version of
that question.

---

## 3. LICENCE CONSTRAINTS — read before touching any data

AlphaGenome Services Additional Terms of Service, last modified 6 Nov 2026.

The downloads page at `https://alphagenome.google/downloads` has **two sections**.
They have different terms and must not be mixed.

**PERMISSIVE USE — "for commercial and non-commercial use" — THIS PROJECT MAY USE:**
- AlphaGenome 1 Variant effect scores (AVI, Tabix)
- AlphaGenome 1 motifs (TF-MoDISco and compendium motif *metadata lookup tables*)

**NON-COMMERCIAL ONLY — THIS PROJECT MUST NOT USE:**
- AlphaGenome 1 Variant effect scores including *AVI feature attributions* and
  *splicing scores*
- AlphaGenome 1 motifs — genome-wide *motif instance archives*
- Anything AlphaGenome 2
- Anything from the AlphaGenome API

Reason: the terms prohibit using the Services or outputs "to train machine learning
models or related technology for predicting the effects of genetic variants similar to
AlphaGenome" — **except** for the Permissive Use Downloadable Artifacts. Our whole
project is training such models, so the exception is the only thing that makes this
legitimate. The 18-column AVI feature attribution file would be the obvious feature
matrix and is **off limits**; this is deliberate, not an oversight.

Hard rules for the repo:
- Permissive-tier files only. Never add a non-commercial file "for a couple of extra
  columns".
- No API key anywhere. Credentials are personal and must not be published or shared.
- Do not commit bulk data. Ship a download script; add data paths to `.gitignore`.
- Record the download date and file version of every artifact in `data/PROVENANCE.md`.
- Cite the Atlas paper and name the exact file used in the README, even though the
  permissive tier waives the notice requirement. Good attribution is a positive signal
  to the audience for this repo.

If a new data need arises that is only satisfiable from the non-commercial tier, stop
and raise it rather than working around it.

---

## 4. Data sources

| Source | What | Where | Notes |
|---|---|---|---|
| AVI scores | AVI `raw_score` + `PHRED` per SNV | `https://alphagenome.google/downloads` (permissive tier) → `avi_scores_snvs_tabix.zip` containing `alphagenome_variant_impact_score_snvs.tsv.gz` (+ .tbi) | Tabix (bgzip + .tbi), single genome-wide file, hg38, SNVs only. Header `#CHROM POS REF ALT raw_score PHRED`; 1-based POS; `chr` prefix; 3 rows (alts) per position. Download requires a signed-in browser |
| PhastCons 470-way | conservation | `https://hgdownload.soe.ucsc.edu/goldenpath/hg38/phastCons470way/` | bigWig. One of AVI's own features |
| Cactus 241-way (Zoonomia) | conservation | `https://hgdownload.soe.ucsc.edu/goldenpath/hg38/cactus241way/` | bigWig of **phyloP** scores (`cactus241way.phyloP.bw`), not phastCons. Also one of AVI's features |
| GENCODE v46 | gene / exon / UTR annotation | GENCODE release 46 GTF, hg38 | Matches the annotation the paper used |
| ClinVar | pathogenic/benign labels | NCBI ClinVar VCF for GRCh38 | Tabix-indexed; verify current path |
| gnomAD v4.1 | allele frequency | gnomAD sites VCF, hg38 | Tabix-indexed; remote region query |
| hg38 FASTA | reference sequence | UCSC or GENCODE primary assembly | For trinucleotide context; index with faidx |

All non-DeepMind sources above are public reference resources with no training
restriction.

**Verify, do not assume, the AVI file's column names and header format.** Inspect with
`tabix -H` and `zcat ... | head` before writing any parser. Do not hard-code column
positions from guesswork.

---

## 5. Locus selection

Do **not** attempt genome-wide (~9 billion rows). **16 loci in total** (decided 26 Nov
2026), listed in `config/loci.tsv` and produced by `scripts/01_select_loci.py`.

**Four paper loci**, kept as named case studies so results can be read against the
Atlas figures (force-included even where they fail the thresholds below):

- **BRCA1** (chr17, minus strand) — paper Fig. 2E, fig. S8; saturation genome editing
- **HBB** (chr11, minus) — paper Fig. 2C; densely annotated in ClinVar
- **DNM1** (chr9, plus) — paper Fig. 3; deep intronic splicing case
- **PLA2G7** (chr6, minus) — paper Fig. 4D–G; regulatory/upstream case

**Twelve rule-selected genes.** Why: with four genes, grouped CV by gene is
leave-one-gene-out. BRCA1 holds ~73% of the ClinVar labels and PLA2G7 has 3 P/LP SNVs, so
the folds are degenerate and the nested-CV inner loop would see only 3 genes. Rule:
protein-coding genes with exactly one MANE Select transcript, ≥20 P/LP and ≥20 B/LB
ClinVar SNVs (≥1 star, GENEINFO names the gene), MANE span ≤100 kb, not chrY/chrM, and
a window that overlaps no other selected window. Draw 12 from the eligible pool with a
recorded seed. Thresholds to be confirmed when the script runs.

**Coordinates: MANE Select (option "B2").** Every locus window and every annotation
feature (`region_class`, `dist_to_splice`, `rel_pos_in_gene`) is computed relative to
the gene's single MANE Select transcript in GENCODE v46 (comprehensive GTF), never the
gene record or other isoforms. Window = MANE span ±5 kb, 1-based inclusive. Accepted
cost: isoform-specific effects are not modelled. The four paper loci, verified 26 Nov 2026:
BRCA1 ENST00000357654.9, HBB ENST00000335295.4, DNM1 ENST00000372923.8, PLA2G7
ENST00000274793.12. Together they give 617,157 AVI rows (window length × 3 alts).

Actual scale (seed 2026 draw, 27 Nov 2026): 717,393 bp → 2,152,179 AVI SNVs across 16 loci;
10,356 ClinVar-labelled SNVs at ≥1 star (2,159 P/LP, 8,197 B/LB; BRCA1 43% of labels).

**Access (verified at Stage 0):** gnomAD, UCSC bigWigs and ClinVar all serve HTTP range
requests, so we use remote region queries (ClinVar is still downloaded whole once, so
labels don't change between runs). The AVI zip cannot be fetched by script (HTTP 500
without a signed-in browser) and is one genome-wide file, so it is downloaded manually
and the extracted `.tsv.gz` is queried locally with tabix.

---

## 6. Column specification

### Keys (not features)
| Column | Type | Source |
|---|---|---|
| `chrom` | str | AVI file |
| `pos` | int | AVI file (1-based) |
| `ref` | str | AVI file |
| `alt` | str | AVI file |
| `variant_id` | str | constructed `chrom:pos:ref>alt` |
| `gene` | str | GENCODE interval the variant falls in — **needed for grouped CV** |

### Target (homework 2)
| Column | Type | Source |
|---|---|---|
| `clinvar_class` | binary | ClinVar: Pathogenic/Likely pathogenic = 1, Benign/Likely benign = 0, everything else dropped |
| `clinvar_review_status` | str | keep for filtering; consider restricting to ≥1 star |

### Features
| # | Column | Type | Source | Rationale |
|---|---|---|---|---|
| 1 | `avi_phred` | float | AVI file | The single DeepMind-derived feature. Also the baseline comparator |
| 2 | `phastcons470` | float | UCSC bigWig | Conservation; an AVI input |
| 3 | `phylop_cactus241` | float | UCSC bigWig `cactus241way.phyloP.bw` | Conservation (phyloP: signed, + = conserved, − = fast-evolving); an AVI input |
| 4 | `gnomad_af_log` | float | gnomAD v4.1 **joint** | log10(AF + 1e-8). Extract both `AF_joint` (pooled AF) and `fafmax_faf95_max_joint` (popmax filtering AF, i.e. AVI's training-label variable); choose after exploration. Treatment of SNVs absent from gnomAD is also decided then. **See confound note below** |
| 5 | `dist_to_splice` | int | GENCODE | min distance to nearest exon–intron boundary; cap at e.g. 500 |
| 6 | `region_class` | categorical | GENCODE | one of: cds, utr5, utr3, intron_proximal (≤8 bp), intron_deep, upstream, downstream |
| 7 | `substitution_type` | categorical | ref/alt | transition vs transversion, or 6-class collapsed substitution |
| 8 | `trinuc_context` | categorical | hg38 FASTA | ref base plus 1 bp either side |
| 9 | `is_cpg` | bool | hg38 FASTA | variant in a CpG dinucleotide |
| 10 | `gc_200bp` | float | hg38 FASTA | local GC fraction, 200 bp window |
| 11 | `rel_pos_in_gene` | float | GENCODE | position normalised 0–1 along the transcript |

Eleven features, mixed continuous and categorical. Satisfies the ≥4 non-target column
requirement with room to drop weak ones.

### Confound to state explicitly in the README
`gnomad_af_log` is close to AVI's own training label (AF thresholded at 0.001), and
ClinVar pathogenic variants are rare by construction. So allele frequency will look
strong, and `avi_phred` and `gnomad_af_log` will correlate. **Name this rather than
hiding it**, and run the supervised models both with and without `gnomad_af_log`. The
contrast is one of the more interesting things the project can report.

---

## 7. Homework 1 — unsupervised (due first)

Requirements: ≥4 non-target columns, ≥100 rows, a dimensionality-reduction
visualisation of the whole dataset, a clustering algorithm, and appropriate evaluation.

Plan:
1. Build the feature matrix above. Standardise continuous columns; one-hot the
   categoricals. **Scaling before PCA is not optional** given the mixed units.
2. PCA for the primary visualisation (report explained variance ratio); UMAP or t-SNE
   as a secondary view, clearly labelled as non-linear and not distance-preserving.
3. Cluster with k-means (sweep k, elbow + silhouette) and at least one method that
   does not assume spherical clusters — HDBSCAN or agglomerative.
4. Evaluate two ways:
   - **Internal:** silhouette score, Davies–Bouldin.
   - **External:** adjusted Rand index against `region_class`, and separately against
     `clinvar_class`.

The interesting question, and the one the writeup should answer: **does unsupervised
structure follow functional class, or does it just recover genomic region?** The
honest expected answer is mostly region — say so if that is what happens. A clean
negative result well evidenced is a better artefact than a forced positive.

---

## 8. Homework 2 — supervised

Requirements: train a classifier or regressor, evaluate with cross-validation, tune
hyperparameters using the CV results.

Plan:
1. Target `clinvar_class`. Expect class imbalance — check and report the ratio.
2. **Use grouped cross-validation by `gene`** (`StratifiedGroupKFold`). Variants from
   the same gene are not independent; ungrouped CV will leak and inflate scores. This
   is the single most important methodological decision in the project.
3. Models, in increasing complexity: logistic regression (interpretable coefficients),
   random forest, gradient boosting. Nothing deeper — the point is a clean comparison.
4. **Metric: AUPRC**, not AUROC, matching the paper and appropriate under imbalance.
5. **Baselines to beat, both essential:**
   - `avi_phred` alone as a single-feature ranker.
   - All features *except* `avi_phred`.
   The gap between these two answers the project's question.
6. Tune with `GridSearchCV` or `RandomizedSearchCV` **inside** the CV loop (nested CV),
   not on the same folds used for reporting.
7. Report feature importances — permutation importance preferred over impurity-based.

---

## 9. Part 3 (optional extension)

Course part 3 covers hyperparameter tuning, text data, unsupervised methods, and points
at Keras. No homework set. If time allows before 13 December, the highest-value
extension is **calibration** — are predicted probabilities meaningful? The paper's
discussion explicitly calls for robust calibration standards for non-coding variants,
so a calibration curve and Brier score connects the project directly to a stated open
problem. Do not start a Keras model unless everything above is finished.

---

## 10. Repo conventions

```
data/            # gitignored; PROVENANCE.md tracked
  PROVENANCE.md  # source, URL, download date, file version, licence tier
config/
  loci.tsv              # the 16 study loci (tracked; output of 01_select_loci.py)
scripts/                # numbered in run order
  00_fetch_references.sh  # whole-file downloads: GENCODE GTF, ClinVar VCF (+ PROVENANCE rows)
  01_select_loci.py       # MANE windows + ClinVar counts -> seeded draw -> config/loci.tsv
  02_extract_slices.sh    # per-locus region queries: AVI, gnomAD, ClinVar, bigWigs, hg38.2bit
  03_build_features.py    # join slices into data/features.parquet
notebooks/
  00_explore_sources.ipynb  # EDA of raw slices; ends in the feature-decisions table
  hw1_unsupervised.ipynb
  hw2_supervised.ipynb
README.md
environment.yml
```

- Python 3.11+. Core deps: pandas, numpy, scikit-learn, pysam, pyBigWig, pyfaidx,
  matplotlib, seaborn. `umap-learn` and `hdbscan` optional.
- Set and record a random seed everywhere.
- One intermediate artefact: `data/features.parquet`. Notebooks should load that, not
  re-run extraction.
- README must state, up front: the question, the licence tier used, the loci, the
  confound in section 6, and the headline result including negative ones.

---

## 11. Things already decided — do not relitigate without reason

- Permissive tier only; AVI feature attributions are off limits (section 3).
- 16 loci, not genome-wide: 4 paper loci + 12 rule-selected, seeded-random genes
  (section 5). Revised from "four loci" on 26 Nov 2026 because grouped CV needs more groups.
- MANE Select transcript for all windows and annotation features (section 5).
- Grouped CV by gene (section 8).
- AUPRC not AUROC (section 8).
- AVI is one feature and the baseline — not the target, and not excluded (section 6).
- Honest negative results are acceptable outputs and should not be engineered away.
