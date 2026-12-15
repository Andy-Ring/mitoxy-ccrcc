# Reproducibility

Run `python scripts/reproduce.py --download --all` from an installed checkout. The dependency graph builds analysis-ready data, model tables, figures, and labelled supplementary workbooks. Failed dependencies block downstream branches and cause a nonzero exit. `--check-coverage` verifies that all declared reconstructed outputs exist; it does not assert equality to an earlier manuscript.

The source manifest locks fixed public files. Each stage records its status, runtime, Python version, and code hash in `results/run_records.json`. Original notebook executions are retained under `results/notebooks/`. Supplementary table indexes link each sheet to the numerical source file and its checksum.

Reproducible here means recomputation from the documented deposited matrices and annotations. It does not imply raw-read realignment, reconstruction of unavailable experimental metadata, or identical rendering across software versions. Seeds and package versions are fixed where supported. Floating-point/optimizer differences and finite-permutation resolution can affect final digits.

The reconstructed spatial comparison, current phosphosite panel, exact trial missing-category handling, and tumor-only broad compartments are specified in [Methods](METHODS.md). Their results should be interpreted with those definitions. In particular, the old undocumented submitted spatial definition and the absent MTOR T2474 measurement are not silently recreated from retained numerical estimates.

The historical columns of S4.04 use archived aggregate estimates and a separate hashed profile membership file. Their provenance and limits are described in [R2 analysis notes](R2.md). Figure 8 combines a fixed conceptual illustration plate with reproducible charts and live text. Its input hashes are exported alongside the figure.

## Input and execution checks

Notebook 00 works with an empty data directory. Record each original download's path, byte count and observed SHA-256 in `results/download_manifest.json`. Notebook 10 resolves the same sources, verifies any cached files and runs the analysis stages serially. New processes release large matrices between stages. The individual topic notebooks call the same code. Avoid concurrent runs within a checkout because they write to the same output paths.

The clinical snapshot can be checked independently with `python scripts/verify_gdc.py`. The optional original ClearCode34 validation document can be placed at its manifest path. When present it must match the recorded digest and agree with every row of the benchmark extract. The published benchmark supports a concordance check. Its labels do not train the classifier or enter the clinical fits.

A clean replication starts with a new source checkout, including its versioned configuration. Check the process exit code, inspect every stage in `results/run_records.json`, run the unit tests after the analyses, and use `--check-coverage`. Compare the numerical sources and regenerated workbooks against the intended manuscript version before updating a release.
