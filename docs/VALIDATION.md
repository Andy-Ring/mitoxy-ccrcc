# Validation of version 2.2.0

## December 15, 2026

The revision checks below extend the full public-data run recorded on December 14. They cover the updated figures, downloadable inputs, data handling and source package.

- All 72 required public input files were retrieved and matched the manifest by file size and SHA-256 (908,732,091 bytes). Notebook 00 verified the cache. The clinical API check matched the pinned GDC release 46.0 projection for all 537 records.
- All 38 notebooks passed structural and Python syntax checks. Only the Figure 8 notebook differs from the 38 in the preceding full run. The new version rendered the manuscript figure from the computed results. The example notebook ran and both score columns agreed with the companion CSV to three decimal places.
- All 42 unit tests passed with no skips after the required stages had been run. The two new tests cover isolation of concurrent temporary writes and retention of prior output on failure. Separate writers were seen to collide during verification. Standard downloads, the download inventory and single-cell matrix exports now use unique temporary paths and replace complete files atomically. This protects individual files. Run one workflow per checkout to avoid mixing stages.
- The 18 reference PNGs matched the redraws byte for byte and the corresponding PDF page renders matched. The current figures include the q-value reporting change in 1F, the six-panel Figure 5 and the illustrated Figure 8. For Figures 6 and S8 the interaction summaries were carried forward from the earlier run. Cell counts, expression summaries, the shared UMAP, the macrophage split, ligand differences and patient T-cell programs were recalculated.
- The four workbooks were exported again and checked against all 80 scientific sections. Fresh calculations covered 73 sections. Seven used archived comparison tables for LIANA, CellChat and EPIC (S2.16–18, S2.21–22 and S3.07–08). None of the 62,903 data cells differed beyond the stated numerical tolerances. The gzip container for S1.28 can have a different checksum on export because of the compression timestamp. Its table values agreed.
- The input preparation, R2 model and display checks were run in separate clean or staged working directories. The complete 54-stage execution belongs to the earlier record below. The December 15 checks did not repeat the full communication or EPIC analysis.

## Previous full run

Checked on December 14, 2026 against [the public repository](https://github.com/Andy-Ring/mitoxy-ccrcc/commit/ffeb09ffc964822ca757f51846ee1a6f31f42c2b) and the R2 review copy. The public parent was committed on November 25, 2026. This check covers the revised source in this package.

### Results

| Check | Observed result |
|---|---|
| Public download, notebook 00 | 72 of 72 required files in an initially empty data directory. All 908,732,091 bytes were covered by file size and SHA-256 checks. |
| GDC clinical data | The live query reproduced the pinned release 46.0 projection byte for byte for 537 unique cases. |
| Full workflow, notebook 10 | 54 of 54 stages completed in a single run. All stages recorded the same code digest. Total recorded stage time was approximately 39 minutes on the test machine. |
| All notebooks | 11 numbered entry points, 8 internal cohort notebooks, 18 figure notebooks and the scoring example passed. |
| Tests and coverage | 35 tests passed after computation, with no skips. All 22 declared outputs were present. |
| Graphics | 8 main and 10 supplementary PDF/PNG pairs. Each PDF opened as a one-page document. All 18 independent redraws matched the corresponding newly generated PNGs and rasterized PDFs. |
| Workbooks | Four workbooks with 80 labelled scientific sections, 5,142 data rows and 62,903 data cells. All cells agreed with their source CSVs. |
| Review copy comparison | 37 source CSVs were byte-identical. The other 43 matched in structure and content within numerical tolerance. |

Notebook 00 fetched the current primary versions. The full run began in a separate source checkout with only those 72 verified study downloads under `data/raw/`. There were no processed inputs, prior result directories, figures or supplementary workbooks in the checkout. The pipeline ran the actual code cells using its headless IPython runner. The per-topic entry points ran separately. Plotting notebooks use newly computed analyses as their inputs. The synthetic example uses the included toy data. The surrounding workflow prepares the paths for the internal cohort notebooks.

The environment used Linux, Python 3.12.16, R 4.4.3, Inkscape 1.4, and the Python dependencies specified in `requirements.txt`. The full test used three analysis threads and one OpenBLAS thread. Earlier attempts to run overlapping workflows on a shared 10 GB machine exhausted memory. The revised runner isolates costly stages. Run one full analysis at a time and allow 32 GB where available. These are local execution checks. No Sapelo2 Slurm job or hosted GitHub workflow was tested.

### What changed for this run

- Notebook 00 now verifies all required downloads, stages the notebook input paths and supports a fetch-only preflight. Published alternate file editions must match their own recorded size and digest. Source aliases are refreshed when the verified edition changes.
- Figure 2 now declares TRACERx as an input. JAVELIN analysis starts from the downloaded workbook, and the treatment model uses a faster initialization while retaining unpenalized final inference.
- EPIC now loads both the reference and default RNA content from the verified public source archive. Large analyses run in separate processes to release memory.
- A live GDC verification script and additional input, dependency and stage-failure tests accompany the R2 survival and sensitivity analyses.

### Numerical checks

The four workbook indexes were checked against all 80 section names, row and column counts and underlying file digests. Non-numeric entries were compared as text with empty values handled separately. The numerical workbook check used relative tolerance 2 × 10⁻¹³ and absolute tolerance 10⁻¹⁶ to account for Excel serialization. For comparisons with the previous review CSVs the tolerances were 10⁻⁶ relative and 10⁻⁸ absolute, with matching missing values. The maximum absolute change was 2.905e-07 across all comparable numeric cells.

The primary TCGA survival analysis retained 529 patients and 173 events. With age, sex, grade and stage included, the recomputation retained 518 patients and 171 deaths. The hazard ratio per SD was 1.223574 (95% CI 1.039778–1.439858, P = 0.0151109). The revision includes the follow-up audit in S4.07.

Among the seven figures available for direct comparison with the review copy, Figure 6 differed in its first two panels. The same UMAP data feed Figure 6A–B and Figure S7. All 20,748 cell IDs and their order, cell annotations, expression scores, 2,000 variable genes, and all 30 principal components agreed. The archived two-dimensional coordinates differed. Four new calculations on the test machine gave the same coordinate table. Use both regenerated figures together. Treat UMAP position as a visualization.

EPIC converged for 501 of 533 TCGA profiles and 105 of 110 CPTAC profiles. The matched analyses used 501 and 98 profiles, respectively, consistent with the R2 comparison. The newer OmniPath response reproduced all 3,470 peptide mapping rows, the 56 used sites, coverage and all four kinase model rows. The source GSEA warned about tied ranks. The result tables still matched the review copy within tolerance.

### Scope and limitations

- Public processed matrices, deposited study supplements and documented annotations are the starting point. The workflow does not align raw sequencing reads.
- The fixed configuration includes the independently verified GDC projection, prespecified gene sets and the LIANA consensus resource. The two Clark CPTAC supplements were acquired from PubMed Central. Unrecognized checksum changes stop the downloader.
- The ClearCode34 validation uses the 380 published reference rows recovered from the dated comparison export. Direct access to the original Brooks DOC could not be confirmed. The classifier is refit using public training and scaling data. The benchmark extract only evaluates agreement. The classifier agreed on 376 of the 380 calls (98.9%). The original DOC remains optional and is checked when present.
- S4.04 uses archived summaries and membership information for the historical comparison. Reproducing the current models does not recreate all original historical software or treatment coding. Figure 8 combines illustrative schematics and plots derived from the study data.
- The verification tested the package locally. A public push, release tag and archived DOI are separate steps.

## Repeat the check

After installing the README dependencies, run from the repository root.

```bash
python -m mitoxy.notebooks 00_Public_Data.ipynb
python scripts/verify_gdc.py
python -m mitoxy.notebooks 10_All_Outputs.ipynb
python -m unittest discover -s tests -v
python scripts/reproduce.py --check-coverage
```

The GDC query checks whether the live service still reproduces this release. It leaves the pinned projection intact. Use the [data source notes](DATA_SOURCES.md) and [R2 notes](R2.md) to interpret the benchmark and historical records.
