#!/usr/bin/env python3
"""Build labelled manuscript tables from workflow results and the documented historical audit."""

from pathlib import Path
import json, hashlib
import pandas as pd
from openpyxl.styles import Font, PatternFill

ROOT = Path(__file__).resolve().parents[1]
rows = json.loads((ROOT / "config/table_sources.json").read_text())
out = ROOT / "tables"
out.mkdir(exist_ok=True)
import argparse
from openpyxl.styles import Alignment

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--only", choices=["S1", "S2", "S3", "S4"])
only = parser.parse_args().only
if only:
    rows = [r for r in rows if r["table"] == only]
missing = [r["path"] for r in rows if not (ROOT / r["path"]).is_file()]
if missing:
    raise FileNotFoundError("Compute table dependencies first: " + ", ".join(missing))
index = []
for table in sorted(set(r["table"] for r in rows)):
    selected = [r for r in rows if r["table"] == table]
    records = []
    for i, r in enumerate(selected, 1):
        f = ROOT / r["path"]
        records.append(
            dict(
                table=table,
                section=f"{table}.{i:02}",
                sheet=r["sheet"],
                source=r["path"],
                sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
            )
        )
    target = out / f"Supplementary_Table_{table}.xlsx"
    temp = target.with_suffix(".partial.xlsx")
    with pd.ExcelWriter(temp, engine="openpyxl") as writer:
        notes = [
            "See Table index for section numbers, CSV sources and SHA-256 checksums.",
            "Model rows give sample sizes, effects and uncertainty. Details are in the Supplementary Methods and repository documentation.",
        ]
        if table == "S1":
            notes.append("S1.25 uses the revised epithelial definition selected during exploration. S1.26 uses hypoxia targets. S1.32 uses GDC release 46.0 with follow-up visits. See S4.07 for cohort flow.")
        if table == "S2":
            notes.append("S2.01 reports both coefficients for proliferation models. S2.11 labels the MAPKAP1, MLST8, MTOR and RICTOR composite as the mTORC2 component score.")
        if table == "S4":
            notes += [
                "S4.01 | Odds of higher grade per cohort SD of Equal4. Clinical TRACERx uses log2(TPM+1), age and purity. TPM and sex-adjusted fits assess sensitivity. CI limits are 95%.",
                "S4.02 | Joint linear models with HC3 robust inference. Each pair of rows describes one model. The change in R² and its Wald P refer to the named increment on identical cases.",
                "Rest3 averages standardized BAX, BID and SLC7A11. Core3 averages standardized BAK1, BAX and BID. Both scores were standardized across TCGA tumors before filtering.",
                "S4.03 | Punctuated versus remaining tumors. Clinical adjustment includes age, purity, grade and stage. The expanded model adds weighted genome instability (WGI) and genomic intratumoral heterogeneity (ITH).",
                "S4.04 | Original submission (September 30, 2026) and first revision (November 25, 2026), retained for R2. Archived results supply the earlier spatial and trial estimates and interim fit. The last two rows compare model choices calculated by this workflow.",
                "The original CheckMate model code was unavailable. Current treatment coding is nivolumab = 1 and everolimus = 0. No treatment interaction survived correction. Spatial results are exploratory.",
                "S4.05 | Joint HC3 Wald tests of all condition or subtype indicators with clinical, WGI and ITH adjustment. Evolutionary P values are nominal.",
                "S4.06 | Binary logits above each grade cut point. Unstable fits are excluded only from the diagnostic. Global and score-specific slope equality tests appear in S4.01.",
                "S4.07 | TCGA overall survival by time definition. Only the first three rows are primary. Event counts are deaths. Missing covariates are counted after restricting to eligible times and known vital status.",
                "S4.08 | TRACERx linear grade models. Deleted estimates omit the patient with the greatest leverage in that model. The loo columns summarize all single-patient deletions with fixed standardization.",
                "log2p1 denotes log2(TPM+1). PC1 is the first global expression principal component. Patient hashes permit complete-case comparisons within a cohort.",
            ]
        pd.DataFrame({"Supplementary Table " + table: notes}).to_excel(
            writer, sheet_name="Read me", index=False
        )
        pd.DataFrame(records).to_excel(writer, sheet_name="Table index", index=False)
        for r, record in zip(selected, records):
            d = pd.read_csv(ROOT / r["path"])
            if len(d) > 1048575:
                raise ValueError("Excel row limit exceeded: " + r["path"])
            d.to_excel(writer, sheet_name=r["sheet"], index=False)
            record["rows"] = len(d)
        for ws in writer.book:
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = ws.dimensions
            for cell in ws[1]:
                cell.font = Font(bold=True, color="FFFFFF")
                cell.fill = PatternFill("solid", fgColor="27313D")
            for cells in ws.iter_cols():
                width = max(len(str(c.value or "")) for c in list(cells)[:80])
                ws.column_dimensions[cells[0].column_letter].width = min(55, max(12, width + 2))
            if (
                ws.title == "Read me"
                or ws.title.startswith("S4.04")
                or ws.title.startswith("S4.06")
            ):
                note = ws.title == "Read me"
                widths = (
                    [108]
                    if note
                    else (
                        [25, 38, 44, 56]
                        if ws.title.startswith("S4.04")
                        else [32, 14, 14, 14, 19, 54]
                    )
                )
                for col, w in zip(ws.iter_cols(), widths):
                    ws.column_dimensions[col[0].column_letter].width = w
                for row in ws.iter_rows(min_row=2):
                    ws.row_dimensions[row[0].row].height = (
                        69 if note else (167 if len(widths) == 4 else 47)
                    )
                    for cell in row:
                        cell.alignment = Alignment(wrap_text=True, vertical="center")
                        if cell.row % 2 == 0:
                            cell.fill = PatternFill("solid", fgColor="EFF5F9")
            if ws.title == "Read me":
                ws.auto_filter.ref = None
            if table == "S4" and ws.title.startswith("S4."):
                for col in ws.iter_cols():
                    header = col[0].value
                    letter = col[0].column_letter
                    if header in ["p", "po_global_p", "po_score_p", "incremental_p"]:
                        for cell in col[1:]:
                            cell.number_format = (
                                "0.0000E+00"
                                if isinstance(cell.value, float) and cell.value < 0.001
                                else "0.00000"
                            )
                    elif header in [
                        "OR",
                        "beta",
                        "ci_low",
                        "ci_high",
                        "r2",
                        "delta_r2",
                        "se_HC3",
                        "chi2",
                        "score_beta",
                    ]:
                        for cell in col[1:]:
                            cell.number_format = "0.000000"
                    elif header == "patient_sha256":
                        ws.column_dimensions[letter].width = 73
                    elif header == "model_id":
                        ws.column_dimensions[letter].width = 48
                    elif header == "status":
                        ws.column_dimensions[letter].width = 57
            if ws.title == "Table index":
                for i, width in enumerate([14, 14, 38, 65, 74], 1):
                    ws.column_dimensions[ws.cell(1, i).column_letter].width = width
    temp.replace(target)
    index.extend(records)
if not only:
    pd.DataFrame(index).to_csv(out / "Table_index.csv", index=False)
if not only:
    (out / "table_sources.json").write_text(json.dumps(index, indent=2) + "\n")
print("Exported", only or "S1–S4", len(index), "labelled scientific tables.")
