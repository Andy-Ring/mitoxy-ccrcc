#!/usr/bin/env python3
"""Rebuild the frozen clinical projection from the public GDC API without changing it."""
from pathlib import Path
import hashlib
import json
import sys
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mitoxy.clinical import primary_diagnoses


def select(record, keys):
    return {k: record[k] for k in keys.split() if record.get(k) is not None}


def projection(payload):
    cases = payload["data"]["hits"]
    if len(cases) != payload["data"]["pagination"]["total"]:
        raise ValueError("Incomplete GDC response. Check query pagination.")
    rows = []
    seen = set()
    for case in sorted(cases, key=lambda x: x["submitter_id"]):
        patient = case["submitter_id"]
        if patient in seen:
            raise ValueError("Duplicate GDC patient")
        seen.add(patient)
        visits = [select(v, "days_to_follow_up timepoint_category") for v in case.get("follow_ups", [])
                  if v.get("days_to_follow_up") is not None]
        rows.append({
            "submitter_id": patient,
            "demographic": select(case["demographic"], "vital_status days_to_death age_at_index sex_at_birth gender"),
            "diagnoses": [select(d, "classification_of_tumor tumor_grade ajcc_pathologic_stage "
                                 "age_at_diagnosis days_to_last_follow_up") for d in primary_diagnoses(case)],
            "follow_ups": sorted(visits, key=lambda v: (v["days_to_follow_up"], v.get("timepoint_category", ""))),
        })
    obj = {"data": {"hits": rows, "pagination": {"total": len(rows)}}}
    return (json.dumps(obj, separators=(",", ":"), sort_keys=True) + "\n").encode()


def main():
    folder = ROOT / "config" / "clinical"
    meta = json.loads((folder / "provenance.json").read_text())
    response = requests.get(meta["source"], params=meta["query"], timeout=(20, 120))
    response.raise_for_status()
    data = projection(response.json())
    digest = hashlib.sha256(data).hexdigest()
    print(f"Live projection SHA-256 {digest}")
    if digest != meta["sha256"] or data != (folder / "TCGA-KIRC_clinical.json").read_bytes():
        raise SystemExit("The live GDC records or local snapshot differ from this release. Review before changing any source.")
    print(f"Verified {meta['cases']} records against the pinned GDC projection.")


if __name__ == "__main__":
    main()
