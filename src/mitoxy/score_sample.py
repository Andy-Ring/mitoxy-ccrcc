"""Project compatible bulk expression onto a frozen population-SD reference."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .analysis import GENES, zscore

SETS = {"Equal4": GENES, "Core3": GENES[:3]}


def read_expression(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        header = handle.readline()
        sep = "\t" if "\t" in header else ","
        columns = next(csv.reader([header], delimiter=sep))
        if (not columns or columns[0] not in {"sample", "sample_id"}
                or len(set(columns)) != len(columns) or not all(columns)):
            raise ValueError("Use CSV or TSV with sample or sample_id followed by unique genes")
        if any(len(row) != len(columns) for row in csv.reader(handle, delimiter=sep) if row):
            raise ValueError("Inconsistent number of expression columns")
    frame = pd.read_csv(path, sep=sep, dtype={columns[0]: str}, encoding="utf-8-sig").set_index(columns[0])
    if frame.empty or frame.index.hasnans or not frame.index.is_unique:
        raise ValueError("Samples must have distinct, nonmissing IDs")
    return frame


def components(frame, genes):
    values = frame.loc[:, genes].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(values.to_numpy()).all():
        raise ValueError("Missing or nonfinite gene expression")
    return values


def fit_reference(frame, scale):
    values = components(frame, GENES)
    standardized = zscore(values)
    means = pd.DataFrame({name: standardized[genes].mean(axis=1) for name, genes in SETS.items()})
    zscore(means)  # Validate the final SDs as well as the component SDs.
    return dict(
        schema=1,
        expression_scale=scale,
        n=len(values),
        ddof=0,
        gene_mean=values.mean().to_dict(),
        gene_sd=values.std(ddof=0).to_dict(),
        score_mean=means.mean().to_dict(),
        score_sd=means.std(ddof=0).to_dict(),
    )


def project(frame, reference, scale, names):
    if reference["schema"] != 1 or reference["ddof"] != 0 or scale != reference["expression_scale"]:
        raise ValueError("Incompatible reference format, SD convention or expression scale")
    out = pd.DataFrame(index=frame.index)
    for name in names:
        genes = SETS[name]
        values = components(frame, genes)
        mu, sd = (pd.Series(reference[key]).loc[genes] for key in ["gene_mean", "gene_sd"])
        center, spread = (reference[key][name] for key in ["score_mean", "score_sd"])
        if not np.isfinite([*mu, *sd, center, spread]).all() or (sd <= 0).any() or spread <= 0:
            raise ValueError("Invalid frozen reference moments")
        out[name] = ((values - mu) / sd).mean(axis=1)
        out[name + "_per_SD"] = (out[name] - center) / spread
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    refs = parser.add_mutually_exclusive_group(required=True)
    refs.add_argument("--reference", type=Path, help="Read a fitted reference JSON")
    refs.add_argument("--fit-reference", type=Path, help="Fit on the input cohort and save reference JSON")
    parser.add_argument("--scale", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--scores", nargs="+", choices=list(SETS), default=list(SETS))
    args = parser.parse_args()
    frame = read_expression(args.input)
    target = args.fit_reference or args.reference
    if len({p.resolve() for p in (target, args.input, args.output)}) != 3:
        parser.error("Expression, reference and output must have distinct paths")
    if args.fit_reference:
        reference = fit_reference(frame, args.scale)
    else:
        reference = json.loads(target.read_text())
    scored = project(frame, reference, args.scale, args.scores)
    if args.fit_reference:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(reference, indent=2, allow_nan=False) + "\n")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    scored.to_csv(args.output, sep="," if args.output.suffix.lower() == ".csv" else "\t")


if __name__ == "__main__":
    main()
