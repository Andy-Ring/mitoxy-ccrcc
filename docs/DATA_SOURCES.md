# Public data sources

`config/public_sources.json` contains the exact URLs, byte counts, and SHA-256 values. Downloads reject HTML responses and checksum mismatches. Public matrices and author-processed data are the starting points; this workflow does not realign sequencing reads where the paper used deposited matrices.

| Cohort/reference | Public source | Role |
|---|---|---|
| GSE235046 | NCBI GEO count table and sample annotations | Source scores, DE and GSEA |
| TCGA-KIRC | UCSC Xena HiSeqV2, GDC primary clinical records, PanCanAtlas ABSOLUTE | Clinical and comparator models |
| TCGA immune composition | GDC PanImmune publication files | CIBERSORT and leukocyte fractions |
| TCGA STAR TPM | GDC Xena release metadata and GENCODE v36 probe map | EPIC linear-TPM input |
| CPTAC ccRCC | LinkedOmics RNA/protein matrices; Clark 2019 Tables S1/S7 via PubMed Central (PMC7331093) | Expression, clinical data, published immune subtypes |
| CPTAC phosphoproteome/TPM | Public Zenodo record 8394329, UMich and Broad exports | Phosphosites and EPIC |
| E-MTAB-1980 | BioStudies matrix and Sato clinical supplement | Independent array cohort |
| TRACERx Renal | Version-pinned `sanroman-24/tx100_rna_2024` deposit | Primary regions, clinical and evolution annotations |
| GSE159115 | GEO 10x matrices and author ccRCC annotations | Patient pseudobulks, UMAP and communication |
| GSE210041 | GEO GSM6415705 and GSM6415706 | Spatial counts and coordinates |
| JAVELIN Renal 101 | Motzer 2020 Nature Medicine publisher supplementary workbook | Clinical and molecular trial data |
| CheckMate 025 | Braun public supplementary workbook | Clinical and molecular trial data |
| ClearCode34 | Commit-pinned `aedin/KidneyCancerSubtypes` | Training matrix and scaling factors; publisher Table S3 supplies benchmark labels |
| EPIC | Commit-pinned `GfellerLab/EPIC` source archive | TRef reference and deconvolution implementation |
| UniProt/OmniPath | Checksum-locked sequence and curated phosphorylation downloads | Canonical peptide/site mapping and kinase scores |
| Pathway sets | MSigDB v2024.1 human GMTs and explicit custom/mouse definitions | Comparator and enrichment tests |

Run notebook 00 or `python scripts/reproduce.py --fetch-only` for the complete set of required downloads. A stage run with `--download` retrieves the subset it needs. The primary manifest covers 72 files totaling 908,732,091 bytes. The package also contains fixed definitions, the clinical projection, the LIANA interaction resource, the published ClearCode34 reference columns and the comparison archive described below and in [R2](R2.md).

The original publisher links to Clark Tables S1 and S7 were inaccessible during validation. Their replacements are the deposited workbooks from [PubMed Central](https://pmc.ncbi.nlm.nih.gov/articles/PMC7331093/). The public OmniPath response also differed in its bytes. Each of these three manifest entries identifies the new edition and the accepted prior edition separately. The downloader rejects any other digest or size. The observed edition is recorded in `results/download_manifest.json`. A successful download alone does not demonstrate numerical equivalence.

The workflow can start from a checkout without previously generated data. It does not require the user's historical ZIP, an HPC scratch directory, or a CPTAC API token. Original notebook path aliases are created by matching public-source hashes in `config/original_public_source_manifest.csv`.

The public TCGA-KIRC clinical input is a fixed projection of GDC release 46.0. See config/clinical/provenance.json for the API query, release, retrieval date and digest. Each clinical workflow verifies the projection against this digest and the original input manifest, then stages it under a release-specific name. Earlier caches cannot substitute for this file. A future update requires a new projection and an explicit review of the manifests and downstream results.

Use `python scripts/verify_gdc.py` for an independent live reconstruction of all 537 clinical records. The script checks pagination, unique case identifiers, and the exact bytes of the designated fields, including follow-up.

The optional files are GEO family SOFT, the E-MTAB platform ADF, IDF and SDRF, the additional TRACERx supplementary workbook and the original Brooks Table S3 DOC. These six downloads are excluded from the main analysis. The original standalone GEO audit needs the full SOFT. To request extras with strict verification, use `download_public(include_ancillary=True)` from `mitoxy.data`. External access to these optional files can vary.

For the ClearCode34 benchmark the repository includes a checksum-locked extract of the published Table S3 reference columns from Brooks et al. The source is the dated November 23, 2026 reconstruction of the publisher table. Only the patient ID, published probabilities and published class are retained. No calculated classifications or comparison results are imported. When the original DOC is present, the workflow verifies its SHA-256 and checks every extracted row against it. The publisher URL and both digests are in config/public_sources.json. The original DOC is optional for routine runs.

Downloaded data and third-party reference resources retain their originating terms. Cite the primary studies and software as well as the manuscript.
