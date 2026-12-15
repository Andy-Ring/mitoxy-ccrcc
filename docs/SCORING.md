# Calculating the Mitoxy score

Equal4 is the arithmetic mean of the gene z scores for BAK1, BAX, BID and SLC7A11. Core3 uses the first three genes. Use a common, predefined reference population. For each gene, subtract its reference mean from the processed expression value and divide by its reference standard deviation. The bulk scoring tool uses the population SD (ddof = 0). The manuscript’s primary patient-by-cell-type pseudobulk analysis uses the sample SD (ddof = 1) in its own workflow.

## Worked example

Install the repository as described in the [README](../README.md). From the repository root run the following command.

~~~bash
python -m mitoxy.score_sample --input examples/Mitoxy_Example_Input.csv --scale synthetic --fit-reference results/example_reference.json --output results/example_scores.csv
~~~

Round the Equal4 and Core3 columns to three decimals and compare them with [the example output](../examples/Mitoxy_Example_Output.csv). The additional per_SD columns center and scale the completed scores using the same reference. The three example rows illustrate the arithmetic only.

## Using a new cohort

Use normalized expression on a compatible scale, for example log2(TPM + 1) for appropriately processed bulk RNA-seq. Use a unique sample identifier per row, the required gene symbols as headers, finite values and nonzero reference variation. Define the reference on the same platform with the same normalization. Fit on the reference cohort with `--fit-reference`, then use `--reference` and the saved JSON for compatible samples. Specify the same scale identifier both times. Do not use the synthetic reference for real data or fit a reference to one patient.

Report the platform, processing scale, gene mapping, reference population, SD convention, missing-data handling, sample size, score units and model covariates. Scores standardized separately in two cohorts cannot be compared as absolute levels. A higher score was associated with higher histologic grade. It does not establish active cell death, treatment benefit or clinical utility. Use these scores for research only.
