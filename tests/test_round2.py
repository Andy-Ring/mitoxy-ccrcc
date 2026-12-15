"""Structural checks using independent calculations and artificial inputs."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
import pandas as pd
from mitoxy.analysis import GENES
from mitoxy.round2 import regional_scores, score_frame, components, evolution, ordinal_fit
from mitoxy.workflow import STAGES, order, ROOT
from mitoxy.checkmate import historical_counts
from mitoxy.score_sample import fit_reference, project


class RevisionTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(711)

    def test_grade_order_reversal(self):
        d = pd.DataFrame(self.rng.normal(size=(300, 2)), columns=["Equal4", "age"])
        d["grade"] = pd.qcut(d.Equal4 + self.rng.logistic(size=len(d)), 4, labels=False) + 1
        thresholds = []
        a = ordinal_fit(d, ["age"], "forward", thresholds)
        b = ordinal_fit(d.assign(grade=5 - d.grade), ["age"], "reverse", [])
        self.assertEqual(len(thresholds), d.grade.nunique() - 1)
        self.assertAlmostEqual(a["OR"], 1 / b["OR"], places=5)
        self.assertAlmostEqual(a["po_score_p"], b["po_score_p"], places=5)

    def test_reference_population_and_region_order(self):
        x = pd.DataFrame(self.rng.lognormal(size=(30, 4)), columns=GENES)
        pt = pd.Series(np.arange(len(x)) // 4)
        outputs = regional_scores(x, pt)
        for scale, frame in [("TPM", x), ("log2p1", np.log2(1 + x))]:
            for name, genes in [("Equal4", GENES), ("Core3", GENES[:3])]:
                data = frame[genes].to_numpy()
                rg = ((data - data.mean(axis=0)) / data.std(axis=0)).mean(axis=1)
                m = np.array([rg[pt == g].mean() for g in sorted(set(pt))])
                np.testing.assert_allclose(outputs[scale][name], (m - m.mean()) / m.std())
        with self.assertRaises(ValueError):
            regional_scores(x, pt.iloc[1:])

    def test_missing_case_cannot_change_scale_membership(self):
        d = pd.DataFrame(
            np.ones((15, 9)),
            columns=[
                "grade",
                "age",
                "stage",
                "purity",
                "wgi",
                "ith",
                "Equal4",
                "Core3",
                "punctuated",
            ],
        )
        d["condition"] = "Punctuated"
        d["EvoType"] = "a"
        other = d.copy()
        other.loc[0, "age"] = np.nan
        with self.assertRaisesRegex(ValueError, "sample mismatch"):
            evolution({"TRACERx_TPM": d, "TRACERx_log2p1": other})

    def test_increment_agrees_with_common_case_least_squares(self):
        d = score_frame(pd.DataFrame(self.rng.normal(size=(80, 4)), columns=GENES))
        for k in ["age", "male", "purity", "PC1", "grade", "stage"]:
            d[k] = self.rng.normal(size=len(d))
        d.loc[:4, "purity"] = np.nan
        rows = components(d)
        for row in rows.itertuples():
            if row.term != row.increment:
                continue
            subset = d[[row.outcome] + row.covariates.split(";")].dropna()
            y = subset.pop(row.outcome).values

            def rss(x):
                a = np.column_stack((np.ones(len(x)), x))
                return np.sum((y - a @ np.linalg.lstsq(a, y, rcond=None)[0]) ** 2)

            diff = rss(subset.drop(columns=row.increment)) - rss(subset)
            self.assertEqual(len(y), row.n)
            self.assertAlmostEqual(row.delta_r2, diff / np.sum((y - y.mean()) ** 2))

    def test_archived_membership_checks_and_order(self):
        d = pd.DataFrame({"RNA_ID": ["X-0", "Y-2", "Z-3"], "OS_CNSR": [1, 1, 0]})

        def key(v):
            return hashlib.sha256(v.encode()).hexdigest()

        with TemporaryDirectory() as td:
            f = Path(td) / "mask.csv"
            pd.DataFrame(
                {"rna_key": [key("Z3"), key("X0")], "previous_corrected_OS": [False, True]}
            ).to_csv(f, index=False)
            a = historical_counts(d, f)
            self.assertEqual(a, historical_counts(d.iloc[::-1], f))
            self.assertEqual(a["deaths"], a["interim_deaths"])
            self.assertEqual(a["deaths"] + a["censored"], a["original_profiles"])
            with self.assertRaises(ValueError):
                historical_counts(d.iloc[:-1], f)
            with self.assertRaises(ValueError):
                historical_counts(d.assign(OS_CNSR=2), f)

    def test_synthetic_guide_examples(self):
        x = pd.read_csv(ROOT / "examples/Mitoxy_Example_Input.csv", index_col=0)
        y = pd.read_csv(ROOT / "examples/Mitoxy_Example_Output.csv", index_col=0)
        r = project(x, fit_reference(x, "example"), "example", list(y))
        pd.testing.assert_frame_equal(y, r[list(y)].round(3))

    def test_documented_stages_and_table_inputs(self):
        outputs = json.loads((ROOT / "config/manuscript_outputs.json").read_text())
        keys = order(["tables"])
        self.assertEqual(set(keys), set(STAGES))
        for item in outputs:
            self.assertTrue(set(item["stages"]) <= set(keys))
        sections = json.loads((ROOT / "config/table_sources.json").read_text())
        for item in sections:
            row = next(x for x in outputs if x["output"] == "Table " + item["table"])
            self.assertIn(item["path"], row["files"])
            self.assertLessEqual(len(item["sheet"]), 31)
