# AVI-AlphaGenome-ML

**How much of AlphaGenome's variant-prioritisation signal can public, non-deep-learning features recover?**

AlphaGenome Variant Impact (AVI) scores every possible human SNV with a linear hypernetwork over 18 features, ten of them from AlphaGenome's deep-learning predictions (AlphaGenome Atlas, Google DeepMind, 2026, [medRxiv preprint](https://www.medrxiv.org/content/10.64898/2026.09.16.26363192v1)). This project compares AVI with conservation, annotation, sequence context and allele frequency at ranking ClinVar pathogenic above benign variants in 16 gene loci. It's an external version of the paper's ablation (Table S2), built as coursework for Imperial's *Machine Learning with Python* (scikit-learn), with a PyTorch extension that retells the task as LLM post-training.

**In short:**
- Under gene-grouped nested cross-validation, gradient boosting on public features ranks ClinVar variants with AUPRC 0.966. AVI alone scores 0.988, and conservation alone 0.823.
- AVI is ahead in every fold. Most of the gap is in missense and, above all, deep intronic variants. In deep introns AVI reaches AUPRC 0.786 against 0.046 for public features, although only 22 of these variants are pathogenic.
- Unsupervised structure in the public features follows conservation rather than annotated region.
- Pooled across genes, the public model's probabilities are well calibrated. Gene by gene they are not, and recalibrating them with a map learned on other genes raises their Brier score.
- In a PyTorch extension, none of three models (a neural network, a Bradley–Terry reward model on within-gene pairs, and an RL step with a KL anchor) matches AVI. Within-gene pairs give the public probabilities with the lowest Brier score and the cheapest decisions under an assumed clinical cost. RL converges to its closed-form optimum, but thresholding a calibrated model gives cheaper decisions.

## Data
- **AVI:** `alphagenome_variant_impact_score_snvs.tsv.gz` ("AVI SNV scores", hg38) from [alphagenome.google/downloads](https://alphagenome.google/downloads). It's a **Permissive Use** artifact. AVI feature attributions, splicing scores and the API are deliberately not used.
- **Public:** GENCODE v46 (MANE Select), ClinVar (2026-11-22), gnomAD v4.1 joint, phastCons 470-way, phyloP Cactus 241-way, hg38.
- **Provenance:** versions, checksums and licences are in [`data/PROVENANCE.md`](data/PROVENANCE.md). Bulk data aren't committed.

## Dataset
- **Loci:** 16, each a MANE Select transcript ±5 kb ([`config/loci.tsv`](config/loci.tsv)). Four are the paper's case studies (BRCA1, HBB, DNM1, PLA2G7). Twelve were drawn with seed 2026 from genes with ≥20 pathogenic and ≥20 benign ClinVar SNVs and a span ≤100 kb.
- **Feature table:** `data/features.parquet` holds all 2,152,179 possible SNVs with 12 features:
  - AVI PHRED (the baseline)
  - phastCons and phyloP
  - gnomAD allele frequency
  - region class, distance to splice junction, position in transcript, coding consequence
  - substitution class, trinucleotide context, CpG, GC
- **Labels:** 10,356 ClinVar labels (2,159 P/LP, 8,197 B/LB; at least 1 star).
- **Where the choices are argued:** [`notebooks/00_explore_sources.ipynb`](notebooks/00_explore_sources.ipynb).

## The allele-frequency confound
AVI was trained on a gnomAD-frequency label (popmax filtering AF above 0.001 counts as benign), and ClinVar pathogenic variants are rare by construction. Here, 78% of P/LP SNVs are unobserved in gnomAD, against 36% of B/LB. Supervised models are therefore run with and without allele frequency.

## Results

### HW1: unsupervised structure ([`notebooks/hw1_unsupervised.ipynb`](notebooks/hw1_unsupervised.ipynb))
- **Inputs:** clusters were built from seven public inputs: phastCons, phyloP, distance to a splice junction, GC, position in transcript, CpG and substitution class.
- **Held out:** region, coding consequence, AVI, allele frequency, gene and ClinVar class were used only to judge the clusters.
- **Methods:** PCA on all 2.15M SNVs; k-means, Ward and HDBSCAN; UMAP on the labelled SNVs.

**Headline.** The structure in the public features follows conservation first and distance to a splice junction second, rather than annotated region. Its agreement with ClinVar comes only through conservation, and the best clustering agrees with ClinVar less than a single published phyloP threshold does (ARI 0.20 against 0.50). The table gives agreement with ClinVar class as the adjusted Rand index (ARI), where 0 is chance and 1 is identical.

| Partition of the 10,356 labelled SNVs | ARI vs ClinVar |
|---|---|
| Best clustering | 0.20 |
| phyloP ≥ 2.27 (Zoonomia 5% FDR constraint threshold) | 0.50 |
| AVI PHRED ≥ 20 (carries the confound above) | 0.85 |

**Negative results.**
- Although we expected the clusters to follow annotated region, no clustering recovers it (ARI ≤ 0.14).
- No clustering beats the single phyloP threshold at recovering ClinVar class.
- HDBSCAN labels 48.5% of labelled SNVs as noise, and these are no richer in P/LP than the labelled set as a whole (22.6% against 20.8%).
- 334 of the 743 pathogenic nonsense SNVs are assigned to a cluster that is 90% benign, because per-position features carry no information on how the allele changes the codon.

**Carried into HW2.**
- **One gene dominates the most P/LP-rich clusters.** These are highly conserved bases at a splice junction, 89–97% P/LP, and 41–64% of their SNVs are in COL3A1. This is another reason to group cross-validation by gene.
- **Ascertainment forms its own cluster.** 1,190 of the 1,253 benign SNVs 11–20 bp into introns belong to the same cluster. This pattern reflects clinical sequencing practice, and a supervised model could learn it.

### HW2: supervised ranking ([`notebooks/hw2_supervised.ipynb`](notebooks/hw2_supervised.ipynb))
- **Task:** rank the 10,356 labelled SNVs, pathogenic above benign. There are 3.8 benign per pathogenic, so a random ranking scores AUPRC 0.208.
- **Models:** logistic regression, random forest and histogram gradient boosting (HGB). Each was trained on four feature sets:
  - public features (10);
  - public features without allele frequency;
  - each of those two with AVI PHRED added.
- **Validation:** nested cross-validation grouped by gene.
  - Five outer folds score the models.
  - Grid search on three inner folds, inside each outer training set, tunes them.
  - Metric: AUPRC (average precision), pooled over the out-of-fold predictions and compared with AVI fold by fold.
- **Why group by gene:** with random-row folds an untuned public model scores 0.986 instead of 0.962, so sharing genes between training and test folds inflates the score by about as much as the gap between public features and AVI.
- **References:** AVI PHRED and phyloP, each used directly as a ranking.

**Headline.** Public features recover most of AVI's ranking, but not all of it. The table gives pooled out-of-fold AUPRC, overall and within three subsets, for HGB only, because the three model families are within 0.008 of each other on every feature set.

| Method | All (10,356 SNVs; 2,159 P/LP) | Missense (1,577; 891) | Non-coding (4,321; 498) | Deep intron, > 8 bp (3,085; 22) | B/LB ranked above 90% recall |
|---|---|---|---|---|---|
| AVI PHRED alone | 0.988 | 0.980 | 0.981 | 0.786 | 26 |
| HGB, public + AVI | 0.986 | 0.950 | 0.986 | 0.739 | 55 |
| HGB, public | 0.966 | 0.914 | 0.921 | 0.046 | 125 |
| HGB, public without allele frequency | 0.959 | 0.877 | 0.921 | 0.043 | 121 |
| phyloP alone | 0.823 | 0.922 | 0.910 | 0.092 | 2,160 |
| Random ranking (prevalence) | 0.208 | 0.565 | 0.115 | 0.007 | |

Pooled AUPRC ranks the predictions of five separately fitted fold models together, which costs the models 0.003–0.011. The notebook (§5) therefore also places each model on AVI's scale fold by fold. There, the public model scores 0.973 overall and 0.951 on missense, but still only 0.031 on deep intron.

**What the public model uses.** Mostly coding consequence and conservation.
- **Public model:** shuffling coding consequence on the outer test folds costs 0.435 of AUPRC, and phyloP 0.203. Every other feature costs 0.034 or less.
- **With AVI in the feature set:** shuffling AVI costs 0.614, and no other feature more than 0.020.

**Allele frequency, the confound.**
- **Without AVI:** removing allele frequency costs 0.003–0.009 of pooled AUPRC, most of it in one fold (DNM1, MYORG).
- **With AVI:** it changes pooled AUPRC by at most 0.001, so the information it gives about ClinVar class is redundant with AVI.
- **It hurts HBB** (+0.026 without it). HBB's pathogenic variants are recessive alleles (sickle cell, β-thalassaemia) that appear in gnomAD as often, and at the same frequencies, as its benign ones. A frequency-based label, including AVI's own training label, would classify them as benign.

**Negative results.**
- **Public features never beat AVI.** They are below it in all 30 fold-by-model comparisons without AVI.
- **Public features add almost nothing on top of AVI.** The models gain up to 0.015 within the two folds where AVI is weakest, but are 0.000–0.002 below AVI when pooled. Differences this small depend on how the fold models are pooled, so we read them per fold.
- **The model did not learn where clinical panels stop sequencing.**
  - Benign labels accumulate 11–20 bp into introns, but the model's predicted probability shows no step at 20 bp.
  - Leaving those rows out helps the public model more than AVI.
- **Tuning and two design checks change little.**
  - The median grid setting is within 0.014 of the best.
  - Adding trinucleotide context costs 0.007.
  - Class weighting adds 0.001 but inflates the mean predicted probability to 0.244, against a prevalence of 0.208.
- **Public models transfer poorly across genes for upstream variants.** All 20 upstream pathogenic SNVs are in HBB. The gap to AVI is 0.452 pooled, but 0.005 within HBB's fold.

**Caveats.**
- **AVI is not only AlphaGenome.**
  - Its 18 inputs include AlphaMissense, phyloP, phastCons and VEP loss-of-function consequences.
  - The missense gap may therefore owe much to AlphaMissense, while the deep intronic gap is the result most plausibly explained by AlphaGenome's splicing predictions.
  - The feature attributions that would show which inputs drive AVI's lead are in the non-commercial tier, so we did not use them.
- **Thin subsets.** The deep intronic result is based on 22 pathogenic SNVs in 7 genes, too few in any fold for a per-fold check.
- **Five folds, two of them single genes (BRCA1, COL3A1).** We run no significance tests and report per-fold consistency instead.

### Calibration of the predicted probabilities (HW2 §9)
AUPRC depends only on the ranking, and any monotone rescaling of a score leaves it unchanged. However, clinical use needs probabilities. ClinGen maps a score to an ACMG evidence strength (PP3/BP4) only after calibrating it against labelled variants, and the Atlas paper calls for calibration standards for non-coding variants.
- **Predictions:** the out-of-fold probabilities above, with no new models.
- **AVI as a probability:** a Platt map (a logistic regression of the label on PHRED) fitted on each outer training set.

| Method | Mean P(P/LP) (prevalence 0.2085) | Calibration slope (1 is ideal; below 1, over-confident) | Brier score |
|---|---|---|---|
| AVI → Platt map | 0.2088 | 1.01 | 0.0137 |
| HGB, public + AVI | 0.2075 | 0.67 | 0.0153 |
| HGB, public | 0.2085 | 0.98 | 0.0268 |
| HGB, public, class-weighted | 0.2440 | 0.98 | 0.0347 |

- **Pooled across genes, the public model is well calibrated.** Its mean prediction equals the prevalence, and its slope is 0.98.
- **A two-parameter map of AVI has a lower Brier score than any model built on top of AVI.**
  - HGB with AVI added is over-confident (slope 0.67).
  - A likely cause, which we did not test, is that AUPRC (the tuning metric) ignores calibration, so once AVI separates the classes the boosted trees keep pushing the log-odds outwards.
- **Class weighting costs calibration.** It shifts every prediction upwards, which the slope alone does not detect.
- **In each fold, every method errs in the same direction.**
  - Fold 2 (HBB, TPM2, DONSON, PLA2G7) is under-predicted (0.117–0.148 against an observed 0.171).
  - Fold 4 (DNM1, MYORG, PLS3, PNPT1) is over-predicted (0.128–0.146 against 0.113).
  - AVI → Platt shares both errors, so the errors come from the genes themselves.
- **Non-coding variants:**
  - The public model over-predicts deep intronic variants 1.6-fold (0.0113 against 0.0071), mostly because of the ascertainment band.
  - It under-predicts upstream ones (0.063 against 0.282), the transfer failure described above.
  - AVI → Platt is closer on both (0.0077 and 0.210).

**Negative result.** We also recalibrated each fold with a Platt map learned on the other four folds' predictions. This fixes the pooled slope (HGB with AVI, 0.67 → 0.95) but raises the Brier score of all four models tried (HGB on public features, 0.0268 → 0.0304). Each fold is miscalibrated in its own way, so a map learned on other genes mis-corrects the gene at hand. A calibration standard for variant scores therefore has to be checked gene by gene, and not only on pooled predictions.

**Caveat.** Every probability here is relative to a label set that is 21% P/LP rather than to a clinical prior.

### Extension: PyTorch, a reward model from pairs, and RL ([`notebooks/hw3_ext_pytorch.ipynb`](notebooks/hw3_ext_pytorch.ipynb))
This notebook retells the same task as a small-scale version of LLM post-training.
- **The same setup as HW2:** the same 10 public features, folds, tuning rule and metric.
- **New:** each step is written by hand in PyTorch and checked against a known answer.
- **Scope:** nothing is pretrained and the data are tabular, so this says nothing about sequence models such as AlphaGenome.

| LLM post-training | Here |
|---|---|
| Supervised fine-tuning (SFT) | An MLP (26 → 64 → 64 → 1) that imitates the ClinVar labels. Weight decay and the number of epochs are tuned on grouped inner folds |
| A reward model from preferences between two answers to the same prompt | Bradley–Terry on pairs of one P/LP and one B/LB variant from the **same gene**, which plays the role of the prompt. A Platt map then gives the score a probability scale |
| RL with a KL penalty to the SFT model | REINFORCE on a clinical-cost reward, with a KL penalty to the frozen SFT network. A missed P/LP costs 5 and a false flag costs 1, so the Bayes rule flags when P(P/LP) > 1/6 |

| Method (seed 2026) | AUPRC, pooled | AUPRC on AVI's scale | Brier score | Cost per variant, flagging at 1/6 |
|---|---|---|---|---|
| AVI (PHRED; its Platt map for the last two columns) | 0.988 | 0.988 | 0.0137 | 0.044 |
| HGB, public (HW2) | 0.966 | 0.973 | 0.0268 | 0.095 |
| SFT MLP | 0.963 | 0.968 | 0.0270 | 0.100 |
| Bradley–Terry, within gene → Platt map | 0.963 | 0.968 | 0.0256 | 0.087 |
| RL without the KL penalty, greedy (flags, no probabilities) | 0.966 | 0.966 | | 0.097 |

For comparison, always passing costs 1.04 per variant and always flagging costs 0.79.

- **The gap to AVI remains.**
  - The MLP ranks variants about as well as HW2's models (pooled AUPRC 0.957–0.963 over three seeds) and is below AVI in all five folds.
  - Its one clear weakness is HBB's upstream variants, which none of its training genes contain. It ranks them even lower than HGB does (mean P(P/LP) 0.005 against 0.094).
  - When to stop training mattered more than the choice of model. On one fold's inner splits, stopping at the chosen epoch instead of after 150 epochs gains 0.044 AUPRC, five times the spread between HW2's three model families.
- **Within-gene pairs give the same ranking and better probabilities.**
  - Within a gene, the gene's base rate cancels from the comparison, as in a matched case–control study. The pairs therefore learn the same ranking as the labels (0.968 on AVI's scale for both).
  - After a Platt map, their probabilities have the lowest Brier score of any public method (0.0248–0.0257 over three seeds, against 0.0270–0.0301 for the MLP and 0.0268 for HGB).
  - Their calibration slope is no better than the MLP's (0.85 against 0.86), and worse than HGB's (0.98).
  - They also make the cheapest public decisions (0.085–0.087 per variant, against 0.098–0.103 for the MLP and 0.095 for HGB).
  - Applying the same map to the MLP does not help, so the gain comes from the pairs. Pairs drawn across genes are worse on every measure.
- **RL behaves as the theory predicts, with little practical gain.**
  - REINFORCE's gradient estimate matches autograd's exact gradient.
  - At every KL strength, the trained policy matches the closed-form optimum π* ∝ π_SFT · exp(R/β), the identity behind DPO, within seed noise.
  - Used greedily, it beats its starting rule (the MLP thresholded at 1/6) by about the size of seed noise.
  - This is expected, because the reward is a known function of the label, so RL here is in effect cost-sensitive fine-tuning. Calibrating a better model and thresholding it gives cheaper decisions.
- **A better ranking does not always give better decisions, as fold 4 (DNM1, MYORG, PLS3, PNPT1) shows.**
  - AVI ranks best (AUPRC 0.965, against 0.917–0.924 for HGB, the MLP and within-gene pairs).
  - However, its decisions at 1/6 cost more than those of five of the seven public rules (0.062, against 0.051–0.054 for the same three).
  - Its Platt map, fitted on other genes, puts 55 variants between 1/6 and ½, and only 11% of them are P/LP.
  - This is the gene-by-gene miscalibration found in HW2 §9, which here changes which method makes the best decisions.

**Negative results and limits.** Pairs did not improve the ranking, and a baseline barely reduced REINFORCE's noise (0.72 → 0.69 of the gradient's squared length). The RL step is a one-step bandit with a reward computed from the label, which is the setting where RL is least needed. The 5 : 1 cost ratio is an assumption, and costs are relative to the 21% P/LP label set. Lastly, three seeds per network give ranges rather than distributions, so we do not read differences below about 0.005 as findings.

## Other caveats
- **Gene selection:** the loci favour clinically well-tested, shorter genes.
- **One transcript per gene:** isoforms are not modelled.
- **Labels track coding consequence:** nonsense variants are 99.9% P/LP and synonymous variants 0.2%.
- **Ascertainment:** benign labels accumulate 11–20 bp into introns, where clinical panels stop sequencing.
- **Label concentration:** BRCA1 holds 43% of labels, so cross-validation is grouped by gene.
- **Labels share evidence with the features:** ClinVar curators use population frequency (ACMG BA1/BS1) and computational evidence including conservation (PP3/BP4). Every ranker here is therefore scored against labels built partly from similar evidence.

## Status
- [x] Data pipeline and exploration
- [x] HW1: unsupervised structure (PCA, k-means, Ward, HDBSCAN, UMAP). Does it follow function, or only genomic region?
- [x] HW2: supervised (grouped nested CV, AUPRC). AVI alone vs public features.
- [x] Calibration (HW2 §9): reliability diagrams, slope and Brier score; per fold and by variant class; recalibration across genes.
- [x] Extension (PyTorch): SFT network, Bradley–Terry reward model on within-gene pairs, REINFORCE with a KL anchor.

## Reproduce
```bash
conda env create -f environment.yml && conda activate avi
# Download "AVI SNV scores" from alphagenome.google/downloads in a signed-in browser
# and extract alphagenome_variant_impact_score_snvs.tsv.gz (+ .tbi) into data/raw/
bash scripts/00_fetch_references.sh   # GENCODE GTF, ClinVar VCF (MD5-checked)
python scripts/01_select_loci.py      # -> config/loci.tsv
bash scripts/02_extract_slices.sh     # per-locus slices -> data/interim/ (remote queries)
python scripts/03_build_features.py   # -> data/features.parquet (validated)
jupyter nbconvert --to notebook --execute --inplace notebooks/hw1_unsupervised.ipynb   # HW1, ~4 min
jupyter nbconvert --to notebook --execute --inplace notebooks/hw2_supervised.ipynb     # HW2 incl. calibration, 16–23 min on 14 cores
jupyter nbconvert --to notebook --execute --inplace notebooks/hw3_ext_pytorch.ipynb    # extension, ~5 min (CPU-only PyTorch)
```
