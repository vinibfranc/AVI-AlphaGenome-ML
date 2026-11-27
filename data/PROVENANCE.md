# Data provenance

Every data artefact used in this project, with where it came from and how to verify it.
Bulk data live in `data/` and are not committed (see `.gitignore`).
Rows for files fetched by `scripts/00_fetch_references.sh` are appended automatically.
Rows marked *manual* were added by hand.
Remote region queries (gnomAD, UCSC bigWigs, hg38.2bit) are documented with `scripts/02_extract_slices.sh`.

| File | Source URL | Version | Server date | Downloaded | Checksum | Licence / tier |
|---|---|---|---|---|---|---|
| `alphagenome_variant_impact_score_snvs.tsv.gz` (+ `.tbi`) | https://deepmind.google.com/science/alphagenome/_/download/atlas/avi_scores_snvs_tabix.zip (listed at https://alphagenome.google/downloads as "AVI SNV scores") | AlphaGenome 1, AlphaGenome Atlas | n/a (browser download) | 2026-11-26 | CRC-32 `6c6c1d44` (zip member; 88,470,182,310 bytes) | **Permissive Use Downloadable Artifact** (AlphaGenome Services Additional Terms, modified 6 Nov 2026). *Manual*: needs a signed-in browser; the zip was extracted with Python `zipfile` and then deleted |
| `gencode.v46.annotation.gtf.gz` | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz | GENCODE release 46 | 2024-05-13 | 2026-11-26 | MD5 `68070e3c87f6a0e70af6e4ff4d55f61c` | public, no use restrictions. *Manual* (fetched during Stage 0 checks) |
| `clinvar.vcf.gz` | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz | clinvar_20261122 (weekly release) | 2026-11-24 | 2026-11-27 | MD5 `540346003685c8bb4e89577f9b905aa6` | public (NCBI), no use restrictions |
| `gnomad.joint.v4.1.sites.<chrom>.vcf.bgz` (remote region queries; `.tbi` saved in `data/raw/gnomad_tbi/`) | https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/gnomad.joint.v4.1.sites.<chrom>.vcf.bgz | gnomAD v4.1 joint (exomes + genomes) | 2024-05-01 | 2026-11-27 (queried) | none (version-pinned path) | CC0 1.0 (https://gnomad.broadinstitute.org/terms). Only FILTER, AC/AN/AF_joint, fafmax_faf95_max_joint extracted; the SpliceAI/Pangolin INFO fields are CC BY-NC and not used |
| `hg38.phastCons470way.bw` (remote region queries) | https://hgdownload.soe.ucsc.edu/goldenpath/hg38/phastCons470way/hg38.phastCons470way.bw | UCSC hg38 phastCons 470-way | 2023-09-30 | 2026-11-27 (queried) | published MD5 `b3b0faf07848d905540a2ab161a95cd2` (whole file, md5sum.txt; not checked, region queries only) | UCSC: "freely available for any use" (https://genome.ucsc.edu/conditions.html); per-track restrictions are listed on track pages, which were not script-readable |
| `cactus241way.phyloP.bw` (remote region queries) | https://hgdownload.soe.ucsc.edu/goldenpath/hg38/cactus241way/cactus241way.phyloP.bw | Zoonomia Cactus 241-way phyloP, via UCSC hg38 | 2021-05-10 | 2026-11-27 (queried) | published MD5 `fffa7057e9afa1e177090108775d6418` (listed as hg38.cactus241way.phyloP.bw in md5sum.txt; not checked, region queries only) | UCSC: "freely available for any use" (https://genome.ucsc.edu/conditions.html); per-track restrictions are listed on track pages, which were not script-readable |
