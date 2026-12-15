# A Mitoxyperiosis Mechanism-Informed Four-Gene Expression Score Is Associated with Higher Grade in Clear Cell Renal Cell Carcinoma

Reproducible analysis code for the Mitoxy ccRCC manuscript, based on the [submitted repository](https://github.com/Andy-Ring/mitoxy-ccrcc), supplied revision code, and documented reconstructed methods. The workflow downloads public study data and computes the statistics, eight main figures, ten supplementary figures, and Tables S1–S4.

This version documents the analysis reconstructed from public inputs. Its estimates follow the specifications below and may differ from earlier versions. See [Methods](docs/METHODS.md) for score units and the spatial and phosphosite specifications.

## Second revision

The [R2 analysis notes](docs/R2.md) describe the grade sensitivities, gene models, matched TRACERx analyses, and audit of earlier estimates. Run the full workflow once with the command below or open [10_All_Outputs.ipynb](notebooks/10_All_Outputs.ipynb). Individual entry points recompute their dependencies. The synthetic [scoring example](notebooks/examples/score_samples.ipynb) is independent of the cohort workflow.

The update is based on [public commit ffeb09f](https://github.com/Andy-Ring/mitoxy-ccrcc/commit/ffeb09ffc964822ca757f51846ee1a6f31f42c2b). This revision uses software version 2.2.0. See the [scoring guide](docs/SCORING.md) for formulas and a worked CSV example.

## Install and run

Use Linux, Python 3.12, and R 4.4 (base R is sufficient), and Inkscape 1.x on PATH for Figure 8. A 32 GB compute node is recommended. Public inputs are cached locally. Leave at least 20 GB free for inputs and intermediate files.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install -e .

# Full public-data workflow, including figures and tables.
python scripts/reproduce.py --download --all

# Or run one figure and its scientific dependencies.
python scripts/reproduce.py --download --stages figure4

python -m unittest discover -s tests -v
python scripts/reproduce.py --check-coverage
```

### Notebook entry points

Launch from this checkout. Use the environment above as the Python kernel. To run without a Jupyter server use the same IPython cell runner used by the workflow.

```bash
# Optional preflight for a connected login node
python -m mitoxy.notebooks 00_Public_Data.ipynb

# One complete run. This also fetches any missing public study files.
python -m mitoxy.notebooks 10_All_Outputs.ipynb
```

Notebook 00 or `python scripts/reproduce.py --fetch-only` downloads and verifies the 72 required files. For a node without internet access, keep the verified data folder in place and run `python scripts/reproduce.py --all` from the same checkout. The clinical projection and reference extracts ship under `config/`. Use `python scripts/verify_gdc.py` to compare the pinned clinical projection to the live GDC query without overwriting it.

Notebooks 01–09 each run a topic with its dependencies. Run one workflow per checkout. Simultaneous jobs can repeat work, compete for shared outputs and exhaust memory. Use separate working directories for independent jobs. The notebooks in `notebooks/cohorts/` are internal analysis stages that expect prepared paths. The 18 notebooks in `notebooks/figures/` redraw the computed results. See [data sources](docs/DATA_SOURCES.md) and [validation](docs/VALIDATION.md) for the input boundaries and checks.

Alternatively, create the combined Python/R environment from the repository root with `micromamba create -f environment.yml` and activate `mitoxy-ccrcc`.

If `Rscript` is not on PATH, set `MITOXY_RSCRIPT` to its full path. The EPIC source release is downloaded with a fixed checksum and loaded by the R script; no R package installation is performed during analysis. Set `MITOXY_THREADS` to the allocated CPU count. A Slurm template is provided in `scripts/run_slurm.sh`.

The runner lists available stages with `--list`, resolves dependencies, and reports failed branches. `--all` also builds the labelled supplementary workbooks and checks declared output coverage. A selected-stage run certifies only that selection. Current fits are computed from the study data. Table S4.04 uses archived values only in its historical comparison columns. Figure 8 combines illustrative schematics and plots derived from the study data.

## Repository and outputs

| Location | Contents |
|---|---|
| `notebooks/` | Ordered entry points and portable analytical notebooks |
| `src/mitoxy/` | Cohort construction, statistics, figures, and workflow |
| `scripts/cell_communication/` | Patient-level LIANA and CellChat-method analyses |
| `config/` | Public URLs/checksums, fixed definitions, figure/table mapping, code provenance |
| `docs/` | Methods, data sources, and validation |
| `tests/` | Statistical and data-integrity checks |
| `figures/` | Generated PDF/PNG Figures 1–8 and S1–S10 |
| `tables/` | Generated Tables S1–S4, section index, and source checksums |
| `results/`, `data/derived/` | Numerical results and analysis-ready data |

Generated outputs and downloaded data are excluded from Git. Full differential-expression tables are under `results/source_de/`; complete spatial definitions and ligand–receptor results remain available as CSV files alongside the supplementary summaries. [Figure mapping](docs/FIGURES.md) connects outputs to commands and source tables.

The input studies are GSE235046, TCGA-KIRC, CPTAC ccRCC, E-MTAB-1980, TRACERx Renal, GSE159115, GSE210041, JAVELIN Renal 101, and CheckMate 025. Consult [Data sources](docs/DATA_SOURCES.md) and cite the originating studies and software. Code provenance is recorded in `config/code_sources.json`; the submitted base commit is `fce9ade29ef6de731407a7fcf14098f30a272cd3`.

## Plotting only

Use `notebooks/figures/` or `python scripts/render_figures.py` to render current
computed results in the restored manuscript style. See `docs/FIGURES.md` for
the output map and dependencies.

## Clinical records and score example

The TCGA clinical input in config/clinical is pinned to GDC release 46.0 and verified before use. [Data sources](docs/DATA_SOURCES.md) describes the projection and the distinction between analytical and ancillary inputs. See [R2](docs/R2.md) for the survival audit and TRACERx sensitivity analyses.

The scoring command reads CSV or tab-delimited expression with sample_id or sample in the first column. This example fits a toy reference, then reuses it to check projection. Run it from the repository root after installation.

~~~bash
python -m mitoxy.score_sample --input examples/Mitoxy_Example_Input.csv --scale synthetic --fit-reference results/example_reference.json --output results/example_scores.csv
python -m mitoxy.score_sample --input examples/Mitoxy_Example_Input.csv --scale synthetic --reference results/example_reference.json --output results/example_projection.csv
~~~

Equal4 and Core3 are mean gene z scores. Compare them at three decimal places with the example output. The additional per_SD columns use the cohort score SD. Use a compatible frozen reference for new samples. The toy reference serves only to demonstrate the calculation.
