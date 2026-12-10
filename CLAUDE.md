# AVI coursework project

Context for Claude Code. Results and caveats are in `README.md`; the reasoning behind
each decision is in each notebook's closing section. Notebooks and scripts cite this file
by section ("CLAUDE.md §6"), so keep the section numbers stable.

## 1. Purpose
- **Coursework.** Imperial "Machine Learning with Python" parts 1–3 (scikit-learn),
  Nov–Dec 2026. Homework 1 and 2 must use the same dataset.
- **Portfolio.** Google DeepMind Student Researcher 2027 application (Genomics, London),
  closing **13 Dec 2026**. The repo should be clean and legible to a genomics-ML reviewer.
- Favour clarity and correctness over cleverness. Every analysis decision should be
  explainable in one sentence in the README.

## 2. The question
AlphaGenome Atlas (DeepMind, medRxiv preprint 2026) ran AlphaGenome as in-silico
saturation mutagenesis across the human genome and trained the **AlphaGenome Variant
Impact (AVI)** score, a linear hypernetwork over 18 features: ten from AlphaGenome's
modality predictions, plus AlphaMissense, two conservation scores, three VEP protein
loss-of-function consequences and two indel indicators. Its training label is a proxy,
gnomAD v4.1 popmax filtering AF thresholded at 0.001 (above = benign).

**Our question:** how much of AVI's variant-prioritisation signal is recoverable from
public, non-deep-learning features alone (conservation, annotation, sequence context,
allele frequency)? An external version of the paper's Table S2 ablation.

## 3. Licence constraints: read before touching any data
The AlphaGenome Services Additional Terms of Service (last modified 6 Nov 2026) prohibit
using outputs "to train machine learning models or related technology for predicting the
effects of genetic variants similar to AlphaGenome", **except** the Permissive Use
Downloadable Artifacts. This project trains such models, so that exception is what makes
it legitimate. `https://alphagenome.google/downloads` has two tiers that must not be mixed:
- **May use (permissive):** AlphaGenome 1 Variant effect scores (AVI, Tabix); AlphaGenome 1
  motif *metadata lookup tables* (TF-MoDISco and compendium).
- **Must not use (non-commercial):** AVI *feature attributions* (the 18-column file, off
  limits on purpose) and *splicing scores*; genome-wide *motif instance archives*;
  anything AlphaGenome 2; anything from the AlphaGenome API.

Hard rules:
- Permissive-tier files only. If a need can only be met from the non-commercial tier,
  stop and raise it rather than working around it.
- No API key anywhere.
- No bulk data in git: download scripts only, data paths in `.gitignore`.
- Record source, URL, download date, file version and tier in `data/PROVENANCE.md`.
- Cite the Atlas paper and name the exact AVI file in the README.

## 4. Data sources
All sources except AVI are public reference resources with no training restriction.

| Source | Gives | Access |
|---|---|---|
| AVI SNV scores: `alphagenome_variant_impact_score_snvs.tsv.gz` + `.tbi`, from `avi_scores_snvs_tabix.zip` | `avi_phred` | Manual download in a signed-in browser (scripts get HTTP 500), then local tabix. Header `#CHROM POS REF ALT raw_score PHRED`; 1-based; `chr` prefix; 3 alts per position |
| UCSC phastCons 470-way; Cactus 241-way phyloP (`cactus241way.phyloP.bw`) | conservation | Remote bigWig queries |
| gnomAD v4.1 joint sites VCF | allele frequency | Remote tabix queries |
| ClinVar GRCh38 VCF | labels | Downloaded whole once, so labels do not change between runs |
| GENCODE v46 comprehensive GTF | annotation | Downloaded whole |
| UCSC `hg38.2bit` | sequence context | Remote region queries |

## 5. Loci
- **16 loci** in `config/loci.tsv`, from `scripts/01_select_loci.py`. Not genome-wide.
- **Four paper loci**, force-included as case studies: BRCA1 (Fig. 2E, S8), HBB (Fig. 2C),
  DNM1 (Fig. 3, deep intronic splicing), PLA2G7 (Fig. 4D–G, upstream).
- **Twelve drawn with seed 2026** from protein-coding genes with one MANE Select transcript,
  ≥ 20 P/LP and ≥ 20 B/LB ClinVar SNVs (≥ 1 star, GENEINFO names the gene), MANE span
  ≤ 100 kb, not chrY/chrM, and no overlap with another window. With four genes alone,
  grouped CV would be degenerate.
- **Coordinates (option "B2").** Windows and annotation features use each gene's MANE
  Select transcript in GENCODE v46, never the gene record or other isoforms. Window = MANE
  span ± 5 kb, 1-based inclusive.
- **Scale:** 717,393 bp, 2,152,179 AVI SNVs; 10,356 ClinVar-labelled (2,159 P/LP, 8,197
  B/LB; BRCA1 43% of labels).

## 6. Columns
`data/features.parquet`, one row per AVI SNV, built by `scripts/03_build_features.py`.
The detailed spec is the "Decisions" table at the end of `notebooks/00_explore_sources.ipynb`;
the rules live in `scripts/annotation.py` and `scripts/labels.py`.
- **Keys:** `chrom`, `pos` (1-based), `ref`, `alt`, `variant_id` (`chrom:pos:ref>alt`),
  `gene` (the locus, and **the grouped-CV key**).
- **Target:** `clinvar_class`, 1 for P/LP, 0 for B/LB, missing otherwise; ≥ 1 star and
  GENEINFO naming the locus gene, no ORIGIN filter. `clinvar_stars` is metadata.
- **12 features**, categoricals stored with fixed category lists:

| Column | Rule |
|---|---|
| `avi_phred` | AVI `PHRED`: the one DeepMind-derived feature, and the baseline |
| `phastcons470` | NaN kept (1.9% of positions); set to 0 inside each model pipeline |
| `phylop_cactus241` | signed phyloP; complete |
| `gnomad_af_log` | log10(AF_joint + 1e-8) if AC_joint > 0 and FILTER = PASS, else −8 |
| `dist_to_splice` | bases to the nearest exon–intron junction, capped at 100 |
| `region_class` | cds, utr5, utr3, intron_proximal (≤ 8 bp), intron_deep, upstream, downstream |
| `substitution_type`, `trinuc_context` | 6 classes and 32 contexts, on the pyrimidine strand |
| `is_cpg`, `gc_200bp` | REF in a CpG; G/C fraction of the 100 bp each side, variant excluded |
| `rel_pos_in_gene` | 0 at the transcript's 5′ end, 1 at its 3′ end; flanks clipped |
| `coding_consequence` | synonymous, missense, nonsense, start_lost, stop_lost, non-coding (MANE codon) |

**The confound.** `gnomad_af_log` is close to AVI's own training label, and ClinVar P/LP
are rare by construction, so allele frequency looks strong and correlates with AVI. Name
it in the README, and run the supervised models with and without it.

**Caveats the README carries:** selection bias (the rule favours well-tested, shorter
genes; the 100 kb cap removed 472 label-rich genes); MANE only; gnomAD detection power
varies (AN bimodal, lower on chrX); the ascertainment band (1,253 labelled intronic SNVs
11–20 bp from a junction, almost all B/LB); labels track consequence and region.

## 7. HW1: unsupervised (done 1 Dec 2026)
Requirements: ≥ 4 non-target columns, ≥ 100 rows, a dimensionality-reduction view of the
whole dataset, a clustering algorithm, and appropriate evaluation.
`notebooks/hw1_unsupervised.ipynb`; its §7 has the evidence and the requirements checklist.

## 8. HW2: supervised (done 4 Dec 2026)
Requirements: train a classifier or regressor, evaluate with cross-validation, tune
hyperparameters using the CV results. Baselines: `avi_phred` alone, and all features
except `avi_phred`. `notebooks/hw2_supervised.ipynb`; its §8 has the summary, the evidence
and the requirements checklist. Out-of-fold predictions are not saved: new work that needs
them appends to HW2 or copies its helpers and reruns them, as `hw3_ext_pytorch.ipynb` does.

## 9. Calibration (done 4 Dec 2026)
Course part 3 set no homework. Calibration was chosen because the paper calls for
calibration standards for non-coding variants. Appended to HW2 as §9, reusing its
out-of-fold probabilities; "9 · Observations" there has the detail.

## 10. Extension: PyTorch (done 7 Dec 2026)
`notebooks/hw3_ext_pytorch.ipynb`, chosen over Keras because the DeepMind posting asks for
RL and post-training. The HW2 task retold as LLM post-training on the same public features,
folds, pick rule and metric: an MLP (SFT), a Bradley–Terry reward model on within-gene
pairs, and REINFORCE with a KL anchor on a clinical-cost reward. Its §5 has the summary,
the evidence and the checks. Runs in the `avi` env only, about 5 minutes on CPU.

**Wording rule.** Within-gene Bradley–Terry has the "lowest Brier score", not the
"best-calibrated" probabilities: Brier mixes ranking and calibration, and by slope HGB
(0.975) is better calibrated.

## 11. Repo conventions
```
data/                       # gitignored except PROVENANCE.md
config/loci.tsv             # the 16 loci (output of 01_select_loci.py)
scripts/                    # numbered in run order
  00_fetch_references.sh    # GENCODE GTF, ClinVar VCF (+ PROVENANCE rows)
  01_select_loci.py         # MANE windows + ClinVar counts -> seeded draw -> loci.tsv
  02_extract_slices.sh      # per-locus queries: AVI, gnomAD, ClinVar, bigWigs, hg38.2bit
  03_build_features.py      # join slices into data/features.parquet
  slices.py, annotation.py, labels.py   # helpers, not steps
notebooks/
  00_explore_sources.ipynb  # EDA of raw slices; ends in the feature-decisions table
  hw1_unsupervised.ipynb
  hw2_supervised.ipynb      # §9 is calibration
  hw3_ext_pytorch.ipynb     # PyTorch extension (avi env)
```
- The `avi` env (`environment.yml`) produces the committed outputs. PyTorch (`pytorch-cpu`
  with `nomkl`) is in `avi` only. Keep notebook code independent of the parquet engine.
- Notebooks load `data/features.parquet` only, never re-run extraction, and are committed
  with outputs. pandas 3 (Copy-on-Write). Seed 2026 everywhere.
- Scratch files go outside the repo.
- The README states up front the question, the licence tier, the loci, the confound (§6)
  and the headline result, negative results included.

## 12. Already decided: do not relitigate without reason
- Permissive tier only; no AVI feature attributions (§3).
- 16 loci, not genome-wide; MANE Select for every window and annotation feature (§5).
- Feature and label rules as in §6; 12 features (`coding_consequence` added 28 Nov 2026).
- AVI is one feature and the baseline, not the target, and not excluded.
- Grouped CV by gene: outer `StratifiedGroupKFold(5)`, inner 3, tuning only inside.
- AUPRC, not AUROC. Headline = pooled out-of-fold AUPRC, with paired per-fold differences
  and the AVI-scale check beside it; differences below ~0.01 are read per fold.
- Public feature set of 10 (`trinuc_context` dropped); no class weighting.
- HW1: 7 inputs as 12 columns; region, consequence, AVI, allele frequency, ClinVar and gene
  held out as yardsticks; k by best silhouette; HDBSCAN and UMAP on PC1–PC5 of the
  labelled rows.
- Calibration: appended to HW2, no new models; AVI made a probability by a per-fold Platt
  map; recalibration across genes reported, not adopted.
- Extension: PyTorch, not Keras; public features only; HW2's folds and pick rule;
  within-gene pairs; RL's β reported, never tuned; seed 2026, with 2027–2028 as a seed check.
- Honest negative results stay; do not engineer them away.
