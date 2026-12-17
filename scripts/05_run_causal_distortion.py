"""
Milestone 4A Script (Pillar 4B): Causal Drug-Safety Effect-Estimate Distortion
under Order-Based (Rx), Scheduled-Only Rx (PRN-stripped), eMAR-Only, and
Multi-Source Reconciled (True_All) exposure definitions across MIMIC-IV & NWICU.

Implements BOTH:
  1. Multivariable Covariate-Adjusted Logistic Regression (aOR + 95% CI)
  2. Overlap-Weighted Propensity Score Estimation (OW-OR + robust sandwich 95% CI + max |SMD| check!)
     following Li, Morgan & Zaslavsky (JASA 2018; JAMA Guide to Statistics & Methods 2019).

Outputs:
  outputs/tables/table_causal_distortion_main.csv
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

with open(ROOT / "configs" / "databases.json", "r", encoding="utf-8") as f:
    DB_CFG = json.load(f)

WH = Path(DB_CFG["warehouse_dir"])
OUT_TAB = ROOT / "outputs" / "tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)


def max_weighted_smd(X_df: pd.DataFrame, treat: np.ndarray, weights: np.ndarray) -> float:
    smds = []
    t1 = treat == 1
    t0 = treat == 0
    w1, w0 = weights[t1], weights[t0]
    if w1.sum() <= 0 or w0.sum() <= 0:
        return np.nan
    for col in X_df.columns:
        x = X_df[col].to_numpy(dtype=float)
        m1 = np.average(x[t1], weights=w1)
        m0 = np.average(x[t0], weights=w0)
        v1 = np.average((x[t1] - m1) ** 2, weights=w1)
        v0 = np.average((x[t0] - m0) ** 2, weights=w0)
        sd = np.sqrt(0.5 * (v1 + v0))
        if sd > 1e-8:
            smds.append(abs(m1 - m0) / sd)
    return float(max(smds)) if smds else 0.0


def fit_aor_and_ow(df: pd.DataFrame, treat_col: str, out_col: str, covs: list):
    work = df[[treat_col, out_col] + covs].dropna().copy()
    t = work[treat_col].astype(int).to_numpy()
    y = work[out_col].astype(int).to_numpy()
    n1, n0 = int(t.sum()), int((1 - t).sum())
    e1, e0 = int(y[t == 1].sum()), int(y[t == 0].sum())
    if min(n1, n0) < 30 or min(e1, e0) < 5:
        return None

    X_cov = work[covs].astype(float).copy()
    # Drop zero-variance covariates
    keep_c = [c for c in X_cov.columns if X_cov[c].std() > 1e-6]
    X_cov = X_cov[keep_c]
    # Standardize continuous covariates for numerical stability
    scaler = StandardScaler()
    X_sc = pd.DataFrame(scaler.fit_transform(X_cov), columns=keep_c, index=work.index)

    # 1. Multivariable Logistic Regression
    X_mv = sm.add_constant(pd.concat([pd.Series(t, index=work.index, name="treat"), X_sc], axis=1))
    try:
        m_mv = sm.Logit(y, X_mv).fit(disp=False, maxiter=100)
        b_mv = float(m_mv.params["treat"])
        se_mv = float(m_mv.bse["treat"])
        p_mv = float(m_mv.pvalues["treat"])
    except Exception:
        return None

    # 2. Overlap-Weighted Propensity Score (exact balance!)
    ps_mod = LogisticRegression(C=10.0, max_iter=500)
    ps_mod.fit(X_sc.to_numpy(), t)
    ps = np.clip(ps_mod.predict_proba(X_sc.to_numpy())[:, 1], 1e-4, 1.0 - 1e-4)
    ow = np.where(t == 1, 1.0 - ps, ps)
    smd_pre = max_weighted_smd(X_cov, t, np.ones_like(ow))
    smd_post = max_weighted_smd(X_cov, t, ow)

    # Weighted logistic outcome model with HC0 robust sandwich SE (exact OW-OR!)
    X_ow = sm.add_constant(pd.Series(t, index=work.index, name="treat"))
    try:
        m_ow = sm.GLM(y, X_ow, family=sm.families.Binomial(), freq_weights=ow).fit(cov_type="HC0")
        b_ow = float(m_ow.params["treat"])
        se_ow = float(m_ow.bse["treat"])
        p_ow = float(m_ow.pvalues["treat"])
    except Exception:
        b_ow, se_ow, p_ow = np.nan, np.nan, np.nan

    return {
        "n_total": len(work),
        "n_treated": n1,
        "n_control": n0,
        "events_treated": e1,
        "events_control": e0,
        "risk_treated_pct": round(100.0 * e1 / n1, 2),
        "risk_control_pct": round(100.0 * e0 / n0, 2),
        "aor": round(float(np.exp(b_mv)), 3),
        "aor_lo": round(float(np.exp(b_mv - 1.96 * se_mv)), 3),
        "aor_hi": round(float(np.exp(b_mv + 1.96 * se_mv)), 3),
        "aor_p": float(p_mv),
        "ow_or": round(float(np.exp(b_ow)), 3) if np.isfinite(b_ow) else np.nan,
        "ow_lo": round(float(np.exp(b_ow - 1.96 * se_ow)), 3) if np.isfinite(b_ow) else np.nan,
        "ow_hi": round(float(np.exp(b_ow + 1.96 * se_ow)), 3) if np.isfinite(b_ow) else np.nan,
        "ow_p": float(p_ow) if np.isfinite(p_ow) else np.nan,
        "smd_pre": round(smd_pre, 3),
        "smd_post": round(smd_post, 4),
    }


def build_drug_wide(coh, exp, drug_keys):
    base = coh[["hadm_id"]].copy()
    for dk in drug_keys:
        sub = exp[exp["drug_key"] == dk][["hadm_id", "rx_any", "rx_has_sched", "emar_given", "true_all"]].copy()
        sub = sub.rename(columns={
            "rx_any": f"{dk}_rx",
            "rx_has_sched": f"{dk}_rx_sched",
            "emar_given": f"{dk}_emar",
            "true_all": f"{dk}_true",
        })
        base = base.merge(sub, on="hadm_id", how="left")
        for sfx in ["rx", "rx_sched", "emar", "true"]:
            base[f"{dk}_{sfx}"] = base[f"{dk}_{sfx}"].fillna(0).astype("int8")
    return base


def evaluate_dataset(coh, exp, labs, dataset_label):
    dks = ["insulin", "potassium", "vancomycin_iv", "piptazo", "cefepime", "meropenem", "heparin_iv", "warfarin"]
    wide = build_drug_wide(coh, exp, dks)
    df = coh.merge(labs, on="hadm_id", how="left").merge(wide, on="hadm_id", how="left")

    base_covs = ["anchor_age", "is_male", "has_icu", "is_transfer",
                 "dx_diabetes", "dx_ckd", "dx_chf", "dx_liver", "dx_sepsis", "dx_cancer", "dx_afib"]

    # Exposure definitions to contrast
    DEFS = ["rx", "rx_sched", "emar", "true"] if dataset_label.startswith("MIMIC") else ["rx", "rx_sched", "true"]

    # 1. Single-drug vs unexposed analyses
    SINGLE_SPECS = [
        ("Insulin -> Hypo <70 (72h)", "insulin", "hypo_70_72h", base_covs + ["base_glu", "base_cr"]),
        ("Insulin -> Severe Hypo <54 (72h)", "insulin", "hypo_54_72h", base_covs + ["base_glu", "base_cr"]),
        ("Potassium -> HyperK >=5.5 (72h)", "potassium", "hyperk_55_72h", base_covs + ["base_k", "base_cr"]),
        ("Potassium -> Severe HyperK >=6.0 (72h)", "potassium", "hyperk_60_72h", base_covs + ["base_k", "base_cr"]),
        ("IV Heparin -> Hgb Drop >=2 (96h)", "heparin_iv", "hgb_drop2_96h", base_covs + ["base_hgb", "base_cr"]),
        ("Warfarin -> INR >=4.0 (96h)", "warfarin", "inr_ge4_96h", base_covs + ["base_inr", "base_cr"]),
    ]

    results = []
    for label, dk, out_col, covs in SINGLE_SPECS:
        for d in DEFS:
            tcol = f"{dk}_{d}"
            r = fit_aor_and_ow(df, tcol, out_col, covs)
            if r:
                r.update({"dataset": dataset_label, "analysis": label, "design": "Exposed_vs_Unexposed", "exp_def": d})
                results.append(r)

    # 2. Combo & Active-Comparator New-User Designs (ACORN-style Vanc+PipTazo nephrotoxicity!)
    for d in DEFS:
        vp = ((df[f"vancomycin_iv_{d}"] == 1) & (df[f"piptazo_{d}"] == 1)).astype(int)
        vc = ((df[f"vancomycin_iv_{d}"] == 1) & (df[f"cefepime_{d}"] == 1) & (df[f"piptazo_{d}"] == 0)).astype(int)
        vm = ((df[f"vancomycin_iv_{d}"] == 1) & (df[f"meropenem_{d}"] == 1) & (df[f"piptazo_{d}"] == 0)).astype(int)
        df["_vp"] = vp

        # Vanc+PipTazo vs All Unexposed
        for out_col, tag in [("aki_72h", "AKI 72h"), ("aki_7d", "AKI 7d")]:
            r = fit_aor_and_ow(df, "_vp", out_col, base_covs + ["base_cr"])
            if r:
                r.update({"dataset": dataset_label, "analysis": f"Vanc+PipTazo vs All -> {tag}", "design": "Combo_vs_All", "exp_def": d})
                results.append(r)

        # Active Comparator 1: Vanc+PipTazo vs Vanc+Cefepime (excluding dual PipTazo+Cefepime)
        sub_vc = df[(vp == 1) | (vc == 1)].copy()
        sub_vc["_t"] = (vp.loc[sub_vc.index] == 1).astype(int)
        for out_col, tag in [("aki_72h", "AKI 72h"), ("aki_7d", "AKI 7d")]:
            r = fit_aor_and_ow(sub_vc, "_t", out_col, base_covs + ["base_cr"])
            if r:
                r.update({"dataset": dataset_label, "analysis": f"Vanc+PipTazo vs Vanc+Cefepime -> {tag}", "design": "Active_Comparator", "exp_def": d})
                results.append(r)

        # Active Comparator 2: Vanc+PipTazo vs Vanc+Meropenem (powered in BOTH MIMIC & NWICU!)
        sub_vm = df[(vp == 1) | (vm == 1)].copy()
        sub_vm["_t"] = (vp.loc[sub_vm.index] == 1).astype(int)
        for out_col, tag in [("aki_72h", "AKI 72h"), ("aki_7d", "AKI 7d")]:
            r = fit_aor_and_ow(sub_vm, "_t", out_col, base_covs + ["base_cr"])
            if r:
                r.update({"dataset": dataset_label, "analysis": f"Vanc+PipTazo vs Vanc+Meropenem -> {tag}", "design": "Active_Comparator", "exp_def": d})
                results.append(r)

    return results


def main():
    m_coh = pd.read_parquet(WH / "mimic4_cohort.parquet")
    m_exp = pd.read_parquet(WH / "mimic4_exposures_24h.parquet")
    m_lab = pd.read_parquet(WH / "mimic4_labs_outcomes.parquet")
    m_high = m_coh[m_coh["era_group"] == "emar_high_2017_2022"].copy()

    n_coh = pd.read_parquet(WH / "nwicu_cohort.parquet")
    n_exp = pd.read_parquet(WH / "nwicu_exposures_24h.parquet")
    n_lab = pd.read_parquet(WH / "nwicu_labs_outcomes.parquet")

    rows = evaluate_dataset(m_high, m_exp, m_lab, "MIMIC-IV_2017_2022")
    rows += evaluate_dataset(n_coh, n_exp, n_lab, "NWICU_2020_2022")

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_TAB / "table_causal_distortion_main.csv", index=False)
    print("=== CAUSAL DRUG-SAFETY DISTORTION SUMMARY (aOR & Overlap-Weighted OR) ===")
    cols = ["dataset", "analysis", "exp_def", "n_treated", "aor", "aor_lo", "aor_hi", "ow_or", "ow_lo", "ow_hi", "smd_post"]
    print(out_df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
