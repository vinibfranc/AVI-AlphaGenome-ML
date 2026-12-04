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

Decisions below were settled in `notebooks/00_explore_sources.ipynb` (27–28 Nov 2026);
its final "Decisions" table is the detailed spec for `03_build_features.py`. Annotation
rules and cut-offs live in `scripts/annotation.py`; slice parsing in `scripts/slices.py`.
One row per AVI SNV: 2,152,179 rows.

### Keys (not features)
| Column | Type | Source |
|---|---|---|
| `chrom` | str | AVI file |
| `pos` | int | AVI file (1-based) |
| `ref` | str | AVI file |
| `alt` | str | AVI file |
| `variant_id` | str | constructed `chrom:pos:ref>alt` |
| `gene` | str | the study locus (MANE window, `config/loci.tsv`) the variant falls in — **the grouped-CV key** |

### Target (homework 2)
| Column | Type | Source |
|---|---|---|
| `clinvar_class` | binary | ClinVar SNV (ALT in A/C/G/T): CLNSIG P/LP = 1, B/LB = 0, everything else missing. Requires ≥1 star and GENEINFO naming the locus gene; no ORIGIN filter. 10,356 labels (2,159 P/LP, 8,197 B/LB); matches `config/loci.tsv` |
| `clinvar_stars` | int | review stars from CLNREVSTAT; metadata, not a feature |

### Features
| # | Column | Type | Source | Rationale |
|---|---|---|---|---|
| 1 | `avi_phred` | float | AVI file | The single DeepMind-derived feature. Also the baseline comparator. `PHRED`, not `raw_score`: same ranking, finer resolution (raw_score is stored to ~4 s.f.) |
| 2 | `phastcons470` | float | UCSC bigWig | Conservation; an AVI input. **NaN kept** where UCSC has no score (1.9% of positions, mostly repeats); imputed with constant 0 inside each model pipeline, no indicator |
| 3 | `phylop_cactus241` | float | UCSC bigWig `cactus241way.phyloP.bw` | Conservation (phyloP: signed, + = conserved, − = fast-evolving); an AVI input. Complete |
| 4 | `gnomad_af_log` | float | gnomAD v4.1 **joint** | log10(AF_joint + 1e-8) if the SNV is observed (AC_joint > 0 **and** FILTER = PASS), else −8 (absent, AC = 0 and non-PASS alike). `fafmax_faf95_max_joint` (AVI's label variable) is descriptive only: undefined for singletons. **See confound note below** |
| 5 | `dist_to_splice` | int | GENCODE MANE | bases to the nearest exon–intron junction (adjacent bases = 1), **capped at 100**; single-exon SOX4 takes the cap |
| 6 | `region_class` | categorical | GENCODE MANE | one of: cds (incl. stop codon), utr5, utr3, intron_proximal (≤8 bp), intron_deep, upstream, downstream |
| 7 | `substitution_type` | categorical | ref/alt | 6 pyrimidine-strand classes C>A, C>G, C>T, T>A, T>C, T>G (A/G-reference SNVs complemented). Not Ts/Tv: that would merge C>T (20.7% P/LP) with T>C (6.8%) |
| 8 | `trinuc_context` | categorical | hg38 | ref base ±1 bp on the pyrimidine strand (reverse-complemented when REF is A/G): 32 contexts, kept separate from `substitution_type`; one-hot encoding happens in each model pipeline |
| 9 | `is_cpg` | bool | hg38 | REF is the C or the G of a CpG on the + strand (equivalently, context ends in CG) |
| 10 | `gc_200bp` | float | hg38 | G/C fraction of the 100 bp on each side, **excluding** the variant base (exactly 200 bases) |
| 11 | `rel_pos_in_gene` | float | GENCODE MANE | position along the transcript, 5′ end = 0, 3′ end = 1; flanks **clipped** to 0 / 1 |
| 12 | `coding_consequence` | categorical | GENCODE MANE + hg38 | synonymous / missense / nonsense / start_lost / stop_lost / non-coding, from the MANE codon (CDS + stop codon). Added 28 Nov 2026: AVI's own inputs include VEP consequences, and within CDS consequence nearly determines the label (nonsense 99.9% P/LP, synonymous 0.2%). Validated against ClinVar MC |

Twelve features, mixed continuous and categorical. Satisfies the ≥4 non-target column
requirement with room to drop weak ones. Built by `scripts/03_build_features.py`
(30 Nov 2026); categoricals are stored with fixed category lists so every homework sees
the same one-hot columns.

### Confound to state explicitly in the README
`gnomad_af_log` is close to AVI's own training label (AF thresholded at 0.001), and
ClinVar pathogenic variants are rare by construction. So allele frequency will look
strong, and `avi_phred` and `gnomad_af_log` will correlate. **Name this rather than
hiding it**, and run the supervised models both with and without `gnomad_af_log`. The
contrast is one of the more interesting things the project can report.

Measured (notebook §3, final labels): 78% of P/LP vs 36% of B/LB SNVs have no
PASS-observed allele; AF_joint > 0.001 for 1 of 2,159 P/LP (the HBB sickle-cell variant,
AF 0.27%, a recessive allele kept common by heterozygote advantage) against 10.6% of B/LB.
That one variant is exactly the kind AVI's frequency-based training label would call benign.

### Other caveats for the README (from the exploration notebook)
- **Selection bias:** the locus rule favours clinically well-tested, shorter genes; the
  100 kb span cap removed 472 label-rich genes.
- **MANE only:** one transcript per gene, so isoform-specific effects are not modelled.
- **gnomAD detection power varies:** AN is bimodal (~1.5e5 genome-only vs ~1.6e6
  exome-covered) and lower on chrX, so "absent" means less in introns and on chrX.
- **Label ascertainment:** 1,253 labelled intronic SNVs sit 11–20 bp from a junction,
  almost all B/LB (clinical panels sequence exons ± ~20 bp); a model can learn
  sequencing practice there rather than biology.
- **Labels track consequence and region:** nonsense/splice-site ~99% P/LP, synonymous
  0.2%, deep intronic 0.7%; BRCA1 still holds 43% of labels.

---

## 7. Homework 1 — unsupervised (done 1 Dec 2026)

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

### As built (`notebooks/hw1_unsupervised.ipynb`, 30 Nov – 1 Dec 2026)
Where the build refined the plan above. The notebook's §7 has the evidence table and the
requirements checklist.

| Decision | Choice | Why |
|---|---|---|
| Row sets | **W** = all 2,152,179 SNVs: scaler, PCA, k-means sweep. **L** = the 10,356 labelled SNVs: k-means refit, Ward, HDBSCAN, UMAP, every ClinVar score | Ward and HDBSCAN are O(n²); CDS is 58% of L but 5% of W |
| Inputs | 7 features → 12 columns. Continuous, standardised with the scaler fitted on W: `phastcons470`, `phylop_cactus241`, `dist_to_splice`, `gc_200bp`, `rel_pos_in_gene`. One-hot, left 0/1: `is_cpg`, `substitution_type`. `trinuc_context` dropped (`is_cpg` + `substitution_type` are its collapsed form) | Standardising every one-hot gave trinuc 56% of the variance and PC1 + PC2 11%; as built PC1 + PC2 = 49% |
| Held out as yardsticks | `region_class`, `coding_consequence`, `clinvar_class`, `avi_phred`, `gnomad_af_log`, `gene` | ARI against region is circular if region is an input; `avi_phred ≥ 20` alone gives ARI 0.849 against ClinVar, so AVI as an input would dominate |
| Choosing k | Best silhouette, fixed in advance (k = 2 on W, k = 3 on L); k = 7, the number of region classes, reported alongside | ARI against ClinVar plays no part in choosing k |
| Ward | scipy `linkage` + `fcluster`; asserted identical to sklearn `AgglomerativeClustering` | sklearn has no dendrogram |
| HDBSCAN | `sklearn.cluster.HDBSCAN` on PC1–PC5 of L (≈ the 5 continuous inputs). Setting = best non-noise silhouette among settings with ≤ 50% noise → min_cluster_size = min_samples = 200 | On the 12 columns it recovers the one-hot lattice (ARI 0.78 against substitution type) |
| UMAP | Secondary view of L, on PC1–PC5; umap defaults (15 neighbours, min_dist 0.1), seed 2026 | On the 12 columns 95.7% of a row's neighbours share its substitution type |
| Reference partitions | `region_class`, `coding_consequence`, `gene`, `phyloP ≥ 2.27` (Zoonomia 5% FDR constraint cut; Sullivan et al. 2023, *Science* 380:eabn2937), `AVI PHRED ≥ 20`; scored exactly like clusterings | They give the ARI and AMI values a scale |

**Result.** Structure follows conservation, then distance to a splice junction, **not**
annotated region (ARI ≤ 0.14), so the "mostly region" expectation above was wrong. It
agrees with ClinVar only through conservation, and less well than the single
`phyloP ≥ 2.27` cut: ARI 0.50 against at most 0.20 for any clustering; AVI ≥ 20 reaches
0.85. Negative results: no clustering beats that cut; HDBSCAN leaves 48.5% of L as noise
that carries no signal (22.6% P/LP against 20.8% overall); 334 of L's 743 P/LP nonsense
SNVs fall in a 90%-benign cluster, because per-position inputs cannot see the codon.

**Carried into HW2.** Conservation is the strong single feature, so the question is what
the rest add on top of it. `coding_consequence` is the clearest missing piece. The
P/LP-richest corner (highly conserved bases at a junction, 89–97% P/LP) is 41–64% COL3A1,
so grouping CV by gene matters. 1,190 of the 1,253 intronic SNVs 11–20 bp from a junction
form one cluster: the ascertainment pattern is learnable and worth checking.

---

## 8. Homework 2 — supervised (done 4 Dec 2026)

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

### As built (`notebooks/hw2_supervised.ipynb`, 1–4 Dec 2026)
Where the build refined the plan above. The notebook's §8 has the summary table, the
evidence table and the requirements checklist. Rows: the 10,356 labelled SNVs only.

| Decision | Choice | Why |
|---|---|---|
| Outer CV | `StratifiedGroupKFold(5)` by gene. Deterministic: `shuffle` only breaks ties, so every seed gives the same folds. BRCA1 is fold 0 and COL3A1 fold 1, each alone; fold prevalence 0.113–0.317 | Untuned HGB scores the same pooled AUPRC as under leave-one-gene-out (0.966 against 0.965) at a third of the cost. Random-row folds score the untuned public model 0.986, grouped by gene 0.962: the leak is as large as the gap to AVI |
| Inner CV | `StratifiedGroupKFold(3)` by gene inside each outer training set; `GridSearchCV(scoring="average_precision")`; outer test genes never enter tuning (asserted) | Whenever BRCA1 is in an outer training set it is an inner fold alone, so it counts for a third of the tuning score (`GridSearchCV` takes the unweighted mean of the inner folds) |
| Reporting | Headline = pooled out-of-fold AUPRC on all 10,356 rows. Beside it, the paired per-fold difference from AVI on the same rows, and the count of folds above AVI. No significance tests | Fold prevalence varies threefold, so means of per-fold AUPRCs mix baselines; five folds are too few for a test |
| AVI-scale check (`on_avi_scale`, §5) | Within each fold, keep the model's ranking but give it AVI's sorted values from that fold; re-pool | Pooled predictions come from five fold models with no shared scale. Models with AVI beat it in folds 2–3 yet sit 0.000–0.002 below it pooled; on AVI's scale they score 0.989–0.992. Rule: differences below ~0.01 are read per fold |
| Feature sets | public (10; `trinuc_context` dropped), public − AF (9), public + AVI (11), public + AVI − AF (10); × LR, RF, HGB = 12 nested runs. Rankers: AVI, phyloP | The question, plus the confound contrast |
| Encoding | LR: z-scored continuous + one-hot. RF: one-hot, unscaled. HGB: native categorical splits from the category dtype. phastCons NaN → 0 in every pipeline. One-hot categories fixed from the dtype | Scale only where the model needs it; every fold gets the same columns even when a category has no training rows |
| Grids | LR `C` 1e-3…1e2 (6). RF 500 trees, `max_features` {0.1, 0.2, 0.4, 0.7} × `min_samples_leaf` {1, 3, 10} (12). HGB `learning_rate` {0.01, 0.03, 0.1} × `max_iter` {100, 300, 1000} × `max_leaf_nodes` {7, 15, 31} × `min_samples_leaf` {10, 30, 100} (81). HGB `early_stopping=False` | Widened from the first grids until the inner picks left the edges (inner picks only, never outer scores). HGB's early stopping uses an ungrouped validation split |
| `nested_cv(family, features, **fixed)` | Returns `oof` (out-of-fold probabilities), `folds` (per-fold picks, inner and outer AUPRC), `inner` (every `cv_results_`) and `models` (the refit outer models); `**fixed` sets untuned estimator parameters | The refit models are reused by §6's intronic scoring and §7's importance |
| Design checks (§5, once, HGB · public) | `trinuc_context` added: −0.007. `class_weight="balanced"`: +0.001, but mean P(P/LP) 0.244 against prevalence 0.208 (unweighted 0.209) | Decisions stand whatever the result; reported, not chosen by outer score |
| Family explained | HGB alone in §5's curves and design checks, and in §6–§7; §5's headline and allele-frequency tables cover all 12 runs | The three families are within 0.008 of each other on every feature set |
| Breakdowns (§6) | 12 subsets by consequence and region, three of them repeated without the 11–20 bp intronic band. Pooled within a subset, plus paired per fold only where the fold has ≥ 10 of each class | Per-fold AUPRC on a handful of P/LP is noise |
| Ascertainment check (§6) | All intronic SNVs (~1.5 M) scored by their gene's outer-fold model; mean P(P/LP) by distance bin | Tests for a step at the panel edge, not only performance on labelled rows |
| Permutation importance (§7) | Outer test folds, raw features before encoding, `average_precision`, 10 repeats. Groups (conservation, annotation, sequence context, AF, AVI) by `permuted_drop`, which reproduces sklearn's RNG scheme and matches it exactly on single features (asserted) | phastCons–phyloP ρ = 0.81; region, consequence and splice distance overlap |

**Result.** Public features recover most of AVI's ranking, not all: pooled AUPRC 0.966
(HGB; 0.962–0.966 over families) against AVI 0.988 and phyloP 0.823, below AVI in 30 of
30 run-folds without AVI, and still 0.015–0.025 below on AVI's scale. In screening terms,
at 90% recall the public model ranks 125 B/LB above its threshold, AVI 26. The gap is in
missense (0.914 against 0.980; 0.951 on AVI's scale) and above all deep intron (0.046
against 0.786, 22 P/LP, no per-fold check possible); the rest of the CDS is solved by
consequence (0.998 against 0.997). The public model is consequence (permutation drop
0.435) plus phyloP (0.203); with AVI added, AVI is 0.614 and nothing else above 0.020.
Allele frequency adds 0.003–0.009 without AVI (mostly fold 4: DNM1, MYORG) and nothing
with it; it hurts HBB (+0.026 without it), whose recessive P/LP are seen in gnomAD as
often and at the same frequencies as its B/LB. Negative results: public + AVI never beats
AVI pooled (gains only within folds, up to 0.015); no ascertainment artefact (mean
P(P/LP) 0.024 in the band against 0.022 at 21–30 bp, no step at 20 bp); upstream's pooled
gap (−0.452) is a transfer failure across genes, −0.005 within HBB's fold.

**Carried into calibration (§9).**
- Unweighted HGB is right on average (mean P 0.209, prevalence 0.208). That is
  calibration in the large only; class weighting breaks it, so keep models unweighted.
- Calibrate per fold, or on AVI's scale: pooled probabilities come from five fold models.
- The out-of-fold probabilities live only in the notebook's memory
  (`runs[(family, set)]["oof"]`, and `scores`). Calibration appended to
  `hw2_supervised.ipynb` reuses them; a separate notebook must rerun the nested CV
  (~11–15 min) or the project needs a second artefact beside `features.parquet`.
- The non-coding calibration the paper asks about rests on thin data here: 22 deep
  intronic P/LP, 27 in the 3′ UTR (20 of them in ATRIP) and 20 upstream (all in HBB).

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
  slices.py               # helper (not a step): load data/interim slices, one frame per source
  annotation.py           # helper (not a step): MANE transcript models and annotation features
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
- Feature and label rules in section 6, settled by the exploration notebook
  (`notebooks/00_explore_sources.ipynb`, decisions table): labels at ≥1 star with GENEINFO
  naming the locus gene; `gnomad_af_log` from PASS-observed AF_joint, else −8; phastCons NaN
  imputed in-pipeline; `dist_to_splice` cap 100; `rel_pos_in_gene` clipped.
- 12 features, not 11: `coding_consequence` added 28 Nov 2026 (section 6).
- HW1 as built (section 7, 1 Dec 2026): 7 inputs encoded as 12 columns; region,
  consequence, AVI, allele frequency, ClinVar and gene held out as yardsticks; k by best
  silhouette; HDBSCAN and UMAP on PC1–PC5 of the labelled rows.
- HW2 as built (section 8, 4 Dec 2026): outer `StratifiedGroupKFold(5)` by gene, inner
  3 by gene; headline = pooled out-of-fold AUPRC, with paired per-fold differences and the
  AVI-scale check beside it; public feature set of 10 (`trinuc_context` dropped); no class
  weighting; HGB is the family explained in §5's curves and checks and in §6–§7.
