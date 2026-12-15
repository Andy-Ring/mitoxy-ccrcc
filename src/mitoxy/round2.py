"""Second-revision analyses. Inputs are computed by the public cohort workflow."""

import hashlib
import json
import warnings
import numpy as np
import pandas as pd
from scipy.stats import chi2
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import PerfectSeparationError
from statsmodels.miscmodels.ordinal_model import OrderedModel
from .data import ROOT
from .analysis import GENES, zscore, model

OUT = ROOT / "results/round2_revision"


def score_frame(x):
    """Bulk reference population precedes clinical exclusions."""
    if not x.index.is_unique or not np.isfinite(x[GENES].values).all():
        raise ValueError("Sample identifiers and all four expression values are required")
    g = zscore(x[GENES])
    for name, genes in [("Equal4", GENES), ("Core3", GENES[:3]), ("Rest3", GENES[1:])]:
        g[name] = zscore(g[genes].mean(axis=1))
    return g


def regional_scores(tpm, patient):
    """Aggregate gene z scores by region and then patient, before final standardization."""
    if not tpm.index.is_unique or patient.reindex(tpm.index).isna().any():
        raise ValueError("Check regional identifiers")
    if not np.isfinite(tpm[GENES].values).all() or (tpm[GENES] < 0).any().any():
        raise ValueError("Invalid TPM")
    out = {}
    for scale, mat in [("TPM", tpm), ("log2p1", np.log2(1 + tpm))]:
        g = zscore(mat[GENES])
        scores = pd.DataFrame(
            {s: g[genes].mean(axis=1) for s, genes in [("Equal4", GENES), ("Core3", GENES[:3])]}
        )
        out[scale] = zscore(scores.groupby(patient).mean()).join(zscore(g.groupby(patient).mean()))
    return out


def cohorts():
    tc = pd.read_csv(ROOT / "results/TCGA_sensitivities/analysis_patients.csv", index_col=0)
    tc["Equal4"] = tc.Mitoxy
    tc["Core3"] = zscore(tc[GENES[:3]].mean(axis=1))
    tc["Rest3"] = zscore(tc[GENES[1:]].mean(axis=1))
    # Verify consistency across two independently constructed scores.
    np.testing.assert_allclose(tc.Equal4, zscore(tc[GENES].mean(axis=1)), atol=1e-10)
    cp = pd.read_csv(ROOT / "data/derived/CPTAC_analysis_patients.csv", index_col="Case_ID")
    cp = cp[["grade_num", "stage_num", "Age_lower_bound", "Male", "Mitoxy"]].rename(
        columns=dict(
            grade_num="grade",
            stage_num="stage",
            Age_lower_bound="age",
            Male="male",
            Mitoxy="Equal4",
        )
    )
    em = pd.read_csv(ROOT / "data/derived/EMTAB_R2.csv", index_col="sample_id")
    em = em[["grade", "stage", "age", "male"]].join(score_frame(em))
    out = dict(TCGA=tc, CPTAC=cp, EMTAB=em)
    for scale in ("TPM", "log2p1"):
        out["TRACERx_" + scale] = pd.read_csv(
            ROOT / f"data/derived/TRACERx_{scale}_R2.csv", index_col=0
        )
    return out


def fingerprint(d):
    return hashlib.sha256("\n".join(sorted(map(str, d.index))).encode()).hexdigest()


def z(x):
    return zscore(x)


def diagnostics(y, x, cohort, thresholds):
    # Covariance across nested dichotomies via per-patient influence functions.
    slopes = []
    influence = []
    k = x.shape[1]
    total = y.nunique() - 1
    for level in sorted(y.unique())[:-1]:
        binary = y.gt(level).astype(int)
        X = sm.add_constant(x)
        info = dict(
            cohort=cohort,
            threshold=level,
            n_above=int(binary.sum()),
            n_below=int((1 - binary).sum()),
        )
        try:
            with warnings.catch_warnings(record=True) as ws:
                fit = sm.Logit(binary, X).fit(disp=False, maxiter=200)
            if (
                not fit.mle_retvals["converged"]
                or not np.isfinite(fit.bse).all()
                or fit.bse.max() > 1000
                or ws
            ):
                raise ValueError("Unstable binary fit. Excluded from slope diagnostic.")
            H = -fit.model.hessian(fit.params)
            influence.append((fit.model.score_obs(fit.params) @ np.linalg.inv(H))[:, 1:])
            slopes.append(fit.params.iloc[1:].values)
            info.update(score_beta=fit.params.Equal4, status="estimated")
        except (ValueError, np.linalg.LinAlgError, PerfectSeparationError) as exc:
            info["status"] = str(exc)
        thresholds.append(info)
    if len(slopes) < 2:
        return dict(po_status="insufficient estimable thresholds")
    A = np.kron(np.diff(np.eye(len(slopes)), axis=0), np.eye(k))
    b = A @ np.concatenate(slopes)
    v = np.concatenate(influence, axis=1) @ A.T

    def test(b, v):
        rank = np.linalg.matrix_rank(v)
        return chi2.sf(b @ np.linalg.pinv(v.T @ v) @ b, rank)

    return dict(
        po_status="all thresholds" if len(slopes) == total else "partial thresholds",
        po_global_p=test(b, v),
        po_score_p=test(b[::k], v[:, ::k]),
    )


def ordinal_fit(d, cov, label, thresholds):
    use = d.dropna(subset=["grade", "Equal4"] + cov)
    if use.empty or not use.grade.isin([1, 2, 3, 4]).all() or use.grade.nunique() < 3:
        raise ValueError("Check ordered grade categories in " + label)
    x = use[["Equal4"] + cov].copy()
    x[cov] = z(x[cov])
    fit = OrderedModel(use.grade.astype(int), x, distr="logit").fit(
        method="bfgs", disp=False, maxiter=1500, gtol=1e-8
    )
    if not fit.mle_retvals["converged"] or not np.isfinite(fit.bse).all():
        raise RuntimeError("Unstable proportional-odds model for " + label)
    lo, hi = np.exp(fit.conf_int().loc["Equal4"])
    return dict(
        cohort=label,
        n=len(use),
        covariates=", ".join(cov),
        OR=np.exp(fit.params.Equal4),
        ci_low=lo,
        ci_high=hi,
        p=fit.pvalues.Equal4,
        **diagnostics(use.grade, x, label, thresholds),
        counts=json.dumps(
            {int(k): int(v) for k, v in use.grade.value_counts().sort_index().items()}
        ),
        patient_sha256=fingerprint(use),
    )


def components(tc):
    rows = []
    full = ["age", "male", "purity", "PC1"]
    for outcome, cov, terms in [
        ("grade", full, ["BAK1", "Rest3"]),
        ("grade", full, ["Core3", "SLC7A11"]),
        ("grade", full[:2], ["BAK1", "Rest3"]),
        ("stage", full, ["BAK1", "Rest3"]),
    ]:
        d = tc.dropna(subset=[outcome] + cov + terms)
        base = sm.OLS(d[outcome], sm.add_constant(d[[terms[0]] + cov])).fit()
        for t in terms:
            row, fit, used = model(d, outcome, terms + cov, t, ".".join([outcome, *terms, *cov]))
            rows.append(
                dict(
                    adjustment=", ".join(cov),
                    increment=terms[1],
                    delta_r2=fit.rsquared - base.rsquared,
                    incremental_p=fit.pvalues[terms[1]],
                    r2=fit.rsquared,
                    **row,
                )
            )
    return pd.DataFrame(rows)


def evolution(frames):
    rows, omni, points = [], [], []
    cov = ["grade", "stage", "age", "purity", "wgi", "ith"]
    prepared = {}
    for scale in ["TPM", "log2p1"]:
        ref = frames["TRACERx_" + scale]
        d = ref.dropna(
            subset=["Equal4", "Core3", "condition", "EvoType", "punctuated"] + cov
        ).copy()
        if scale == "TPM":
            reference_ids = set(ref.index)
            ids = set(d.index)
        elif set(ref.index) != reference_ids or set(d.index) != ids:
            raise ValueError("TRACERx expression or complete-case sample mismatch")
        if not d.punctuated.eq(d.condition.eq("Punctuated").astype(int)).all():
            raise ValueError("Punctuated label mismatch")
        prepared[scale] = d
    for scale, d in prepared.items():
        points.append(
            d.assign(scale=scale)[["scale", "condition", "Equal4", "Core3", "wgi", "ith"]]
        )
        for outcome in ["Equal4", "Core3"]:
            for name, x in [("Clinical", cov[:4]), ("Clinical + WGI and ITH", cov)]:
                row, fit, used = model(
                    d, outcome, ["punctuated"] + x, "punctuated", scale + "." + outcome + "." + name
                )
                rows.append(
                    dict(
                        scale=scale,
                        score=outcome,
                        adjustment=name,
                        punctuated_n=int(d.punctuated.sum()),
                        other_n=int((1 - d.punctuated).sum()),
                        **row,
                    )
                )
        for col in ["condition", "EvoType"]:
            dummy = pd.get_dummies(d[col], drop_first=True, dtype=float)
            X = sm.add_constant(pd.concat([dummy, d[cov]], axis=1))
            if np.linalg.matrix_rank(X) < X.shape[1]:
                raise ValueError("Non-estimable omnibus model")
            f = sm.OLS(d.Equal4, X).fit(cov_type="HC3", use_t=False)
            R = np.eye(len(f.params))[1 : 1 + dummy.shape[1]]
            w = f.wald_test(R, scalar=True)
            omni.append(
                dict(
                    scale=scale,
                    classification=col,
                    reference=sorted(d[col].unique())[0],
                    n=len(d),
                    df=len(R),
                    chi2=float(w.statistic),
                    p=float(w.pvalue),
                    patient_sha256=fingerprint(d),
                )
            )
    return (
        pd.DataFrame(rows),
        pd.DataFrame(omni),
        pd.concat(points).rename_axis("patient").reset_index(),
    )


def tracerx_influence(frames):
    """Repeat Figure 4 grade fits on fixed complete cases and fixed reference moments."""
    rows = []
    patients = None
    for scale in ("TPM", "log2p1"):
        data = frames["TRACERx_" + scale]
        data = data.dropna(subset=["age", "purity", "stage", "grade", "wgi", "ith"])
        for term in ("SLC7A11", "Equal4"):
            def refit(d):
                return model(d, "grade", [term, "purity", "age"], term, f"TRACERx.{scale}.{term}")
            result, fit, used = refit(data)
            if patients is not None and set(used.index) != patients:
                raise ValueError("TRACERx influence comparisons require identical patients")
            patients = set(used.index)
            influence = fit.get_influence()
            leverage = influence.hat_matrix_diag
            highest = int(np.argmax(leverage))
            loo = pd.DataFrame([refit(used.drop(index=i))[0] for i in used.index])
            deleted = loo.iloc[highest]
            rows.append(dict(scale=scale, **result, max_leverage=leverage[highest],
                             cooks_d_at_max_leverage=influence.cooks_distance[0][highest],
                             deleted_n=int(deleted.n), deleted_beta=deleted.beta,
                             deleted_ci_low=deleted.ci_low, deleted_ci_high=deleted.ci_high,
                             deleted_p=deleted.p, loo_beta_min=loo.beta.min(),
                             loo_beta_max=loo.beta.max(), loo_min_p=loo.p.min()))
    return pd.DataFrame(rows)


def fit_all(frames):
    for name, d in frames.items():
        if not d.index.is_unique or d.index.hasnans:
            raise ValueError("Invalid patient keys: " + name)
    thresholds = []
    grade = []
    for name, key, cov in [
        ("TCGA-KIRC", "TCGA", ["age", "male", "purity", "PC1"]),
        ("CPTAC", "CPTAC", ["age", "male"]),
        ("E-MTAB-1980", "EMTAB", ["age", "male"]),
        ("TRACERx log2(TPM+1)", "TRACERx_log2p1", ["age", "purity"]),
        ("TRACERx TPM + sex", "TRACERx_TPM", ["age", "male", "purity"]),
        ("TRACERx log2(TPM+1) + sex", "TRACERx_log2p1", ["age", "male", "purity"]),
        ("TRACERx TPM", "TRACERx_TPM", ["age", "purity"]),
    ]:
        grade.append(ordinal_fit(frames[key], cov, name, thresholds))
    evo, omni, points = evolution(frames)
    return dict(
        ordinal_grade=pd.DataFrame(grade),
        tcga_component_models=components(frames["TCGA"]),
        tracerx_matched_models=evo,
        tracerx_omnibus=omni,
        tracerx_points=points,
        ordinal_grade_thresholds=pd.DataFrame(thresholds),
    )


def history(tables):
    from .checkmate import historical_counts

    old = ROOT / "config/history"
    original = pd.read_csv(old / "original_checkmate.csv").set_index("outcome").loc["OS"]
    interim = pd.read_csv(old / "interim_checkmate.csv").iloc[0]
    trace = historical_counts(pd.read_csv(ROOT / "data/derived/CheckMate025/patient_scores.csv"))
    new = pd.read_csv(ROOT / "results/CheckMate025/interaction_models.csv")
    new = new.loc[(new.score == "Equal4") & (new.endpoint == "OS")]
    if len(new) != 1 or new.iloc[0].treatment_reference != "everolimus":
        raise ValueError("Check overall survival interaction row or treatment reference")
    new = new.iloc[0]
    if new.n != trace["original_profiles"] + trace["additional_profiles"]:
        raise ValueError("CheckMate OS interaction population differs from RNA matches")
    oldsp = pd.read_csv(old / "original_spatial.csv").set_index("sample")
    spatial = pd.read_csv(ROOT / "results/GSE210041/revised_epithelial.csv").set_index("sample")
    if (
        trace["original_profiles"],
        trace["censored"],
        trace["interim_profiles"],
        trace["interim_deaths"],
    ) != (original.n, original.events, interim.n, interim.events):
        raise ValueError("Historical case reconciliation has changed. Review before release.")
    rows = []
    for sample in oldsp.index:
        a = oldsp.loc[sample]
        b = spatial.loc[sample]
        rows.append(
            dict(
                analysis="Spatial " + sample,
                earlier=f"ρ = {a.neighbor_rho:.3f}, permutation P = {a.permutation_p:.4g}. Spots: {int(a.n_malignant)} malignant, {int(a.n_myeloid)} myeloid.",
                current=f"ρ = {b.rho:.3f}, permutation P = {b.p_two_sided:.4g}. Spots: {int(b.n_tumor)} malignant, {int(b.n_myeloid)} myeloid.",
                explanation="The revised epithelial definition was selected during exploratory analysis. Spot selection and implementation changed from the original submission, whose marker set remains uncertain. Figure S6 compares the revised epithelial and hypoxia definitions.",
            )
        )
    rows.append(
        dict(
            analysis="CheckMate 025 overall survival interaction",
            earlier=f'n = {int(original.n)}, HR = {original.effect:.3f} (95% CI {original.ci_low:.3f} to {original.ci_high:.3f}), P = {original.p_value:.4g}, q = {original.fdr:.4g}. The archived event count ({int(original.events)}) matches the censored observations. The recovered set included {trace["deaths"]} deaths.',
            current=f'n = {new.n}, {new.events_or_responses} deaths. HR = {new.HR:.3f} (95% CI {new.ci_low:.3f} to {new.ci_high:.3f}), P = {new.p:.4g}, BH q = {new.q_BH_24:.3f}. Nivolumab versus everolimus. All prior profiles plus {trace["additional_profiles"]} additional matches.',
            explanation=f'Counts support reversed event coding in the original plot. Interim age- and sex-adjusted fit with corrected coding included {int(interim.events)} deaths in {int(interim.n)} patients (HR {interim.HR:.3f}) after excluding {trace["interim_age_exclusions"]} for missing age. Current coding uses 1 for death and 0 for censoring. Preprocessing, covariates, ties and sample selection also differed. Historical treatment coding remains unverified.',
        )
    )
    gm = pd.read_csv(ROOT / "results/bulk/TCGA_models.csv")
    linear = gm.query("outcome=='grade' and variant=='main' and comparison=='base'").iloc[0]
    ordinal = tables["ordinal_grade"].set_index("cohort").loc["TCGA-KIRC"]
    if linear.patient_sha256 != ordinal.patient_sha256:
        raise ValueError("Linear and ordinal TCGA cases differ")
    rows.append(
        dict(
            analysis="TCGA grade, model form",
            earlier=f"Linear β = {linear.beta:.3f} (95% CI {linear.ci_low:.3f} to {linear.ci_high:.3f}), P = {linear.p:.3g}.",
            current=f"Proportional-odds OR = {ordinal.OR:.2f} (95% CI {ordinal.ci_low:.2f} to {ordinal.ci_high:.2f}), P = {ordinal.p:.3g}.",
            explanation="The added sensitivity treats grade as ordered categories. The two models use the same patients and covariates. Their measures of association differ.",
        )
    )
    effects = tables["tracerx_matched_models"].query("score=='Equal4'")

    def estimates(scale):
        subset = effects.loc[effects.scale == scale]
        return " ".join(
            f"{v.adjustment}, β = {v.beta:.3f} SD, P = {v.p:.4g}." for v in subset.itertuples()
        )

    rows.append(
        dict(
            analysis="TRACERx punctuated versus other tumors",
            earlier="TPM. " + estimates("TPM"),
            current="log2(TPM+1). " + estimates("log2p1"),
            explanation="The added transformation aligns the focused contrast with the clinical score. Both scales use identical patients. See S4.05 for omnibus tests.",
        )
    )
    return pd.DataFrame(rows)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    frames = cohorts()
    tables = fit_all(frames)
    tables["tracerx_influence"] = tracerx_influence(frames)
    tables["estimate_history"] = history(tables)
    for key, frame in tables.items():
        frame.to_csv(OUT / f"{key}.csv", index=False)
    print(
        tables["ordinal_grade"][["cohort", "n", "OR", "ci_low", "ci_high", "p"]].to_string(
            index=False
        )
    )
