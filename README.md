# AVI-AlphaGenome-ML

**How much of AlphaGenome's variant-prioritisation signal can public, non-deep-learning features recover?**

AlphaGenome Variant Impact (AVI) scores every possible human SNV with a linear hypernetwork over 18 features, ten of them from AlphaGenome's deep-learning predictions (AlphaGenome Atlas, Google DeepMind, medRxiv preprint, 2026). This project compares AVI with conservation, annotation, sequence context and allele frequency at ranking ClinVar pathogenic above benign variants in 16 gene loci. It's an external version of the paper's ablation (Table S2), built as coursework for Imperial's *Machine Learning with Python* (scikit-learn).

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

### HW2: supervised
In progress.

## Other caveats
- **Gene selection:** the loci favour clinically well-tested, shorter genes.
- **One transcript per gene:** isoforms aren't modelled.
- **Labels track coding consequence:** nonsense variants are 99.9% P/LP, synonymous 0.2%.
- **Ascertainment:** benign labels pile up 11–20 bp into introns, where clinical panels stop sequencing.
- **Label concentration:** BRCA1 holds 43% of labels, so cross-validation is grouped by gene.

## Status
- [x] Data pipeline and exploration
- [x] HW1: unsupervised structure (PCA, k-means, Ward, HDBSCAN, UMAP). Does it follow function, or only genomic region?
- [ ] HW2: supervised (grouped nested CV, AUPRC). AVI alone vs public features.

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
```
