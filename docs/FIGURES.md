# Manuscript output map

Run a single stage with `python scripts/reproduce.py --download --stages STAGE`. The runner resolves upstream inputs. Use `python scripts/render_figures.py --figures 3 5 6 7 8 S7 S9 S10` when the numerical results are already present. Figure notebooks are under `notebooks/figures/`.

| Output | Stage | File |
|---|---|---|
| Figure 1 | figure1 | figures/Figure_1.pdf |
| Figure 2 | figure2 | figures/Figure_2.pdf |
| Figure 3 | figure3 | figures/Figure_3.pdf |
| Figure 4 | figure4 | figures/Figure_4.pdf |
| Figure 5 | figure5 | figures/Figure_5.pdf |
| Figure 6 | figure6 | figures/Figure_6.pdf |
| Figure 7 | figure7 | figures/Figure_7.pdf |
| Figure 8 | figure8 | figures/Figure_8.pdf |
| Figure S1 | supplement1 | figures/Figure_S1.pdf |
| Figure S2 | supplement2 | figures/Figure_S2.pdf |
| Figure S3 | supplement3 | figures/Figure_S3.pdf |
| Figure S4 | supplement4 | figures/Figure_S4.pdf |
| Figure S5 | cellular_plots | figures/Figure_S5.pdf |
| Figure S6 | supplement6 | figures/Figure_S6.pdf |
| Figure S7 | umap_plots | figures/Figure_S7.pdf |
| Figure S8 | supplement8 | figures/Figure_S8.pdf |
| Figure S9 | supplement9 | figures/Figure_S9.pdf |
| Figure S10 | supplement10 | figures/Figure_S10.pdf |
| Table S1 | tables | tables/Supplementary_Table_S1.xlsx |
| Table S2 | tables | tables/Supplementary_Table_S2.xlsx |
| Table S3 | tables | tables/Supplementary_Table_S3.xlsx |
| Table S4 | tables | tables/Supplementary_Table_S4.xlsx |

Figure 3G separates adjusted patient-level residual permutations from competitive GSEA. Figure 5A uses the TCGA SD. Figure 5B, D and E use log-scale TRACERx scores. C compares the same patients on both scales and F uses raw TPM. The earlier regional panel set is S9.

Figure 6 combines the shared embedding, paired samples, immune models and macrophage-to-T-cell predictions. Numbers in G count evaluable patients for each pair. Hatching identifies loss of consistency in the original direction after the adjusted split. S8D displays the primary differences. The JAVELIN context panels are S10. Figure 7D and E have separate odds and hazard ratio axes. Figure 8 shows the source mechanism, human observations and testable hypotheses in separate columns. The illustrations are conceptual and AI-assisted. Review the narrative against the analysis if the input data change.

The four workbooks use numbered sections from config/table_sources.json. S4.04 explicitly compares archived estimates and current model outputs. The full export writes a combined index and checksums. A selected workbook can be rebuilt with the export_tables.py --only option.

## Display changes for Figures 1, 5 and 8

- Figure 1F reports empirical GSEApy FDR estimates below 0.001 as “q < 0.001”. The cutoff is a display convention. Table S1.13 and the CSV retain the original values. The pooled permutation distribution gives a pathway-specific step size for empirical FDR estimates.
- Figure 5 displays the six panels without the omnibus-test footer. The tests remain in Table S4.05 and in the figure legend.
- Figure 8C returns to the three questions and proposed tests in the original R2 layout. Figure 8B reads the cohort-specific correlations and intervals from the Figure 2 results and the paired compartment scores from the Figure 6 results. Numeric evolution and subtype summaries use the R2 results. The interpretation of the findings is fixed text.

To regenerate the three figures after the analysis, run `python scripts/render_figures.py --figures 1 5 8`.

## Rebuilding Figure 8

On a new checkout, run `python scripts/reproduce.py --download --stages figure8`. With the analysis outputs available, run `python scripts/render_figures.py --figures 8` or use `notebooks/figures/figure8.ipynb`. The SVG embeds the fixed illustration plate in `config/figure8_illustrations.png` and retains live text and editable vector charts. Only the selected conceptual illustrations from this plate appear on the page. The data visualizations are computed from numerical source files. Each compartment pair represents an individual patient.

OpenAI ChatGPT image generation was used for the original 2D conceptual icons on December 15, 2026. The run did not expose a version identifier for the image model. The artwork does not represent tissue imaging, cell microscopy or patient observations. The source plate is required for rendering and no image-generation service is called at runtime.
