# AVI-AlphaGenome-ML

**How much of AlphaGenome's variant-prioritisation signal can public, non-deep-learning features recover?**

AlphaGenome Variant Impact (AVI) scores every possible human SNV with a linear hypernetwork over 18 features, ten of them from AlphaGenome's deep-learning predictions (AlphaGenome Atlas, Google DeepMind, medRxiv preprint, 2026). This project compares AVI with conservation, annotation, sequence context and allele frequency at ranking ClinVar pathogenic above benign variants in 16 gene loci. It's an external version of the paper's ablation (Table S2), built as coursework for Imperial's *Machine Learning with Python* (scikit-learn).

**In short: most of it, but not all.**
- Under gene-grouped nested cross-validation, gradient boosting on public features ranks ClinVar variants with AUPRC 0.966. AVI alone scores 0.988, and conservation alone 0.823.
- AVI's lead holds in every fold. It sits in missense and, above all, deep intronic variants: 0.046 against 0.786, though only 22 deep intronic variants are pathogenic.
- Unsupervised structure in the public features follows conservation, not annotated region.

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

## Confound, stated up front
AVI was trained on a gnomAD-frequency label (popmax filtering AF above 0.001 counts as benign), and ClinVar pathogenic variants are rare by construction. Here, 78% of P/LP SNVs are unobserved in gnomAD, against 36% of B/LB. Supervised models are therefore run with and without allele frequency.

## Results

### HW1: unsupervised structure ([`notebooks/hw1_unsupervised.ipynb`](notebooks/hw1_unsupervised.ipynb))
- **Inputs:** clusters were built from seven public inputs: phastCons, phyloP, distance to a splice junction, GC, position in transcript, CpG and substitution class.
- **Held out:** region, coding consequence, AVI, allele frequency, gene and ClinVar class were used only to judge the clusters.
- **Methods:** PCA on all 2.15M SNVs; k-means, Ward and HDBSCAN; UMAP on the labelled SNVs.

**Headline.** The structure follows conservation, then distance to a splice junction, not annotated region. It agrees with ClinVar only through conservation, and less well than a single published conservation cut. The table gives agreement with ClinVar class as the adjusted Rand index (ARI: 0 = chance, 1 = identical):

| Partition of the 10,356 labelled SNVs | ARI vs ClinVar |
|---|---|
| Best clustering | 0.20 |
| phyloP ≥ 2.27 (Zoonomia 5% FDR constraint threshold) | 0.50 |
| AVI PHRED ≥ 20 (carries the confound above) | 0.85 |

**Negative results.**
- No clustering recovers annotated region (ARI ≤ 0.14). We had expected it to.
- No clustering beats the single conservation cut at recovering ClinVar class.
- HDBSCAN leaves 48.5% of labelled SNVs as noise, and the noise carries no signal (22.6% P/LP against 20.8% overall).
- 334 of the 743 pathogenic nonsense SNVs land in a 90%-benign cluster. Per-position features can't see what the allele does to the codon.

**Carried into HW2.**
- **One gene dominates the most pathogenic-rich corner.** That corner is highly conserved bases at a junction, 89–97% P/LP, and 41–64% of it is COL3A1. That is one more reason to group cross-validation by gene.
- **Ascertainment forms its own cluster.** 1,190 of the 1,253 benign SNVs 11–20 bp into introns cluster together. That reflects sequencing practice, which a supervised model could learn.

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
- **Why group by gene:** with random-row folds an untuned public model scores 0.986 instead of 0.962. That leak is as large as the whole gap to AVI.
- **References:** AVI PHRED and phyloP, each used directly as a ranking.

**Headline.** Public features recover most of AVI's ranking, but not all of it. The table gives pooled out-of-fold AUPRC, overall and within three subsets. It shows HGB, since the three model families are within 0.008 of each other on every feature set.

| Method | All (10,356 SNVs; 2,159 P/LP) | Missense (1,577; 891) | Non-coding (4,321; 498) | Deep intron, > 8 bp (3,085; 22) | B/LB ranked above 90% recall |
|---|---|---|---|---|---|
| AVI PHRED alone | 0.988 | 0.980 | 0.981 | 0.786 | 26 |
| HGB, public + AVI | 0.986 | 0.950 | 0.986 | 0.739 | 55 |
| HGB, public | 0.966 | 0.914 | 0.921 | 0.046 | 125 |
| HGB, public without allele frequency | 0.959 | 0.877 | 0.921 | 0.043 | 121 |
| phyloP alone | 0.823 | 0.922 | 0.910 | 0.092 | 2,160 |
| Random ranking (prevalence) | 0.208 | 0.565 | 0.115 | 0.007 | |

Pooled AUPRC ranks the predictions of five separately fitted fold models together, which costs the models 0.003–0.011. The notebook (§5) therefore also places each model on AVI's scale fold by fold. There, the public model scores 0.973 overall and 0.951 on missense, but still only 0.031 on deep intron.

**What the public model uses.** It is coding consequence plus conservation:
- **Public model:** shuffling coding consequence on the outer test folds costs 0.435 of AUPRC, and phyloP 0.203. Every other feature costs 0.034 or less.
- **With AVI in the feature set:** shuffling AVI costs 0.614, and no other feature more than 0.020.

**Allele frequency, the confound.**
- **Without AVI:** removing allele frequency costs 0.003–0.009 of pooled AUPRC, most of it in one fold (DNM1, MYORG).
- **With AVI:** it changes nothing (at most 0.001). Whatever frequency tells a model about ClinVar class, AVI already tells it.
- **It hurts HBB** (+0.026 without it). HBB's pathogenic variants are recessive alleles (sickle cell, β-thalassaemia), seen in gnomAD as often, and at the same frequencies, as its benign ones. A frequency-based label, AVI's own training label included, would call them benign.

**Negative results.**
- **Public features never beat AVI.** They are below it in all 30 fold-by-model comparisons without AVI.
- **Adding public features to AVI buys almost nothing.** The models gain up to 0.015 within the two folds where AVI is weakest, but sit 0.000–0.002 below AVI pooled. Differences this small depend on how the fold models are pooled, so they are read per fold.
- **The model didn't learn the clinical-panel edge.**
  - Benign labels pile up 11–20 bp into introns, but the model's predicted probability shows no step at 20 bp.
  - Leaving those rows out helps the public model more than AVI.
- **Tuning and two design checks barely matter.**
  - The median grid setting is within 0.014 of the best.
  - Adding trinucleotide context costs 0.007.
  - Class weighting adds 0.001 but inflates the mean predicted probability to 0.244, against a prevalence of 0.208.
- **Public models transfer poorly across genes for upstream variants.** All 20 upstream pathogenic SNVs are in HBB. The gap to AVI is 0.452 pooled, but 0.005 within HBB's fold.

**Caveats.**
- **AVI isn't only AlphaGenome.**
  - Its 18 inputs include AlphaMissense, phyloP, phastCons and VEP loss-of-function consequences.
  - So the missense gap may owe much to AlphaMissense. The deep intronic gap is the result most plausibly owed to AlphaGenome's splicing predictions.
  - The feature attributions that would split AVI's lead are in the non-commercial tier and weren't used.
- **Thin subsets.** The deep intronic result rests on 22 pathogenic SNVs in 7 genes, too few in any fold for a per-fold check.
- **Five folds, two of them single genes (BRCA1, COL3A1).** No significance tests are run; the notebook reports per-fold consistency instead.

## Other caveats
- **Gene selection:** the loci favour clinically well-tested, shorter genes.
- **One transcript per gene:** isoforms aren't modelled.
- **Labels track coding consequence:** nonsense variants are 99.9% P/LP, synonymous 0.2%.
- **Ascertainment:** benign labels pile up 11–20 bp into introns, where clinical panels stop sequencing.
- **Label concentration:** BRCA1 holds 43% of labels, so cross-validation is grouped by gene.
- **Labels share evidence with the features:** ClinVar curators use population frequency (ACMG BA1/BS1) and computational evidence including conservation (PP3/BP4). So every ranker here is scored against labels built partly from similar evidence.

## Status
- [x] Data pipeline and exploration
- [x] HW1: unsupervised structure (PCA, k-means, Ward, HDBSCAN, UMAP). Does it follow function, or only genomic region?
- [x] HW2: supervised (grouped nested CV, AUPRC). AVI alone vs public features.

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
jupyter nbconvert --to notebook --execute --inplace notebooks/hw2_supervised.ipynb     # HW2, 16–23 min on 14 cores
```
