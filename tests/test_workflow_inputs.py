"""Exercise public-input validation and independent notebook entry points."""
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import nbformat

from mitoxy.data import ROOT, check_source, staged_path
from mitoxy.recovered_inputs import prepare
from mitoxy.workflow import STAGES, order


def digest(data):
    return hashlib.sha256(data).hexdigest()


class SourceChecks(TestCase):
    def test_atomic_replacement(self):
        with TemporaryDirectory() as name:
            output = Path(name) / 'input.tsv.gz'
            output.write_bytes(b'prior')
            with staged_path(output) as a:
                a.write_bytes(b'complete')
                self.assertEqual(a.name, output.name)
                self.assertEqual(output.read_bytes(), b'prior')
                with staged_path(output) as b:
                    self.assertNotEqual(a, b)
                    b.write_bytes(b'complete')
                self.assertTrue(a.is_file())
            self.assertEqual(output.read_bytes(), b'complete')
            self.assertEqual(list(output.parent.iterdir()), [output])

    def test_failed_write_preserves_cache(self):
        with TemporaryDirectory() as name:
            output = Path(name) / 'counts.npz'
            output.write_bytes(b'prior')
            with self.assertRaises(ValueError):
                with staged_path(output) as tmp:
                    tmp.write_bytes(b'incomplete')
                    raise ValueError('rejected by input checks')
            self.assertEqual(output.read_bytes(), b'prior')
            self.assertEqual(list(output.parent.iterdir()), [output])

    def test_manifest_coverage(self):
        entries = json.loads((ROOT / "config/public_sources.json").read_text())
        paths = [s["path"] for s in entries]
        self.assertEqual(len(set(paths)), len(paths))
        groups = set()
        for s in entries:
            path = Path(s["path"])
            self.assertFalse(path.is_absolute() or ".." in path.parts)
            for version in (s, *s.get("previous_versions", [])):
                self.assertRegex(version["sha256"], r"^[a-f0-9]{64}$")
                self.assertGreater(version["bytes"], 0)
                self.assertTrue(version["url"].startswith("https://"))
            if not s.get("ancillary"):
                groups.add(s.get("group", path.parts[0]))
        requested = {g for spec in STAGES.values() for g in spec.get("groups", [])}
        self.assertEqual(groups, requested)

    def test_alternative_edition_requires_exact_hash_and_size(self):
        old, new = b"old", b"newer"
        spec = {"bytes":len(new), "sha256":digest(new),
                "previous_versions":[{"bytes":len(old), "sha256":digest(old)}]}
        with TemporaryDirectory() as d:
            f = Path(d) / "source"
            for payload in old, new:
                f.write_bytes(payload)
                self.assertEqual(check_source(f, spec)["sha256"], digest(payload))
            for payload in b"bad", b"", b"<html>download page":
                f.write_bytes(payload)
                with self.assertRaises(ValueError):
                    check_source(f, spec)
            f.write_bytes(new)
            with self.assertRaises(ValueError):
                check_source(f, {**spec, "bytes": len(old)})

    def test_stale_notebook_alias_and_historical_input(self):
        with TemporaryDirectory() as d, patch("mitoxy.recovered_inputs.ROOT", Path(d)):
            root = Path(d)
            (root / "config").mkdir()
            raw = root / "data/raw"
            raw.mkdir(parents=True)
            new, old = b"new", b"old bytes"
            spec = dict(path="current", url="https://example.org/current", sha256=digest(new),
                        bytes=len(new), previous_versions=[
                            dict(url="https://example.org/old",sha256=digest(old),bytes=len(old))])
            (root / "config/public_sources.json").write_text(json.dumps([spec]))
            with (root / "config/original_public_source_manifest.csv").open("w") as handle:
                writer = csv.writer(handle)
                writer.writerow(["relative_path", "sha256", "source_url", "size_bytes"])
                writer.writerow(["data/raw/alias", spec["sha256"], spec["url"], len(new)])
            (raw / "alias").write_bytes(b"stale")
            for payload in old, new:
                (raw / "current").write_bytes(payload)
                row, = prepare()
                self.assertEqual((raw / "alias").read_bytes(), payload)
                self.assertEqual(row["sha256"], digest(payload))
                self.assertEqual(int(row["size_bytes"]), len(payload))

    def test_notebook_source_integrity(self):
        for f in (ROOT / "notebooks").rglob("*.ipynb"):
            with self.subTest(notebook=f.name):
                nb = nbformat.read(f, as_version=4)
                nbformat.validate(nb)
                for c in nb.cells:
                    if c.cell_type == "code":
                        compile(c.source, str(f), "exec")
                        self.assertFalse(c.outputs)
                        self.assertNotIn("/workspace/scratch/", c.source)

    def test_independent_figure2_and_r2(self):
        self.assertTrue({"tracerx", "clinical"}.issubset(order(["figure2"])))
        upstream = set(order(["round2_revision"]))
        self.assertTrue({"survival", "tcga_sensitivities", "checkmate", "spatial",
                         "tracerx", "cptac"}.issubset(upstream))
        for stage, spec in STAGES.items():
            if "notebook" in spec:
                self.assertTrue((ROOT / "notebooks/cohorts" / spec["notebook"] / "analysis.ipynb").is_file(), stage)

    def test_stage_execution_and_error_record(self):
        from mitoxy.workflow import execute
        from subprocess import CalledProcessError
        with TemporaryDirectory() as tmp, patch("mitoxy.workflow.ROOT", Path(tmp)), \
                patch("mitoxy.workflow.subprocess.run") as run:
            execute("source_de")
            self.assertEqual(run.call_args.args[0][-1], "source_de")
            self.assertTrue(run.call_args.kwargs["check"])
            run.side_effect = CalledProcessError(1, ["python"])
            with self.assertRaises(CalledProcessError):
                execute("source_de")
            recs = json.loads((Path(tmp) / "results/run_records.json").read_text())
            self.assertEqual([r["status"] for r in recs], ["computed", "failed"])

    def test_notebook_delegation(self):
        from mitoxy.workflow import execute
        with TemporaryDirectory() as tmp, patch("mitoxy.workflow.ROOT", Path(tmp)), \
                patch("mitoxy.workflow.run") as run:
            execute("source_scores")
            run.assert_called_once_with("source_scores")
