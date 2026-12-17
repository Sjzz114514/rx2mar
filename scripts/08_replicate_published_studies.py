"""
Milestone 4C Script: Stress-Testing Real Published MIMIC-IV Drug-Effect Paradigms
under Prescriptions-Only (Rx) vs Reconciled Multi-Source Administration (True_All).

Tests 3 canonical published MIMIC-IV observational drug-cohort paradigms:
  1. Early Prophylactic SubQ Heparin in ICU/Sepsis -> In-Hospital Mortality
     (e.g., dozens of 2023-2026 MIMIC-IV PSM papers reporting strong protective OR ~0.65-0.75!)
  2. Early Inpatient Statin Use in Sepsis -> In-Hospital Mortality
     (e.g., PMC13782197, PMC13375620 — explicitly extracted from `prescriptions`!)
  3. Empiric Vancomycin + Pip-Tazo vs Vancomycin + Cefepime in Sepsis -> 7-Day KDIGO AKI
     (classic ICU nephrotoxicity observational cohorts vs ACORN JAMA 2023 RCT!)

Demonstrates whether switching from `prescriptions` to reconciled bedside administration
alters point estimates, flips significance, or reveals immortal-time / differential bias!

Outputs:
  outputs/tables/table_published_replications.csv
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.audit import exposure_confusion_metrics, differential_misclassification_test

with open(ROOT / "configs" / "databases.json", "r", encoding="utf-8") as f:
    DB_CFG = json.load(f)

WH = Path(DB_CFG["warehouse_dir"])
OUT_TAB = ROOT / "outputs" / "tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)


def fit_ow_and_aor(df, treat_col, out_col, covs):
    w = df[[treat_col, out_col] + covs].dropna().copy()
    t = w[treat_col].astype(int).to_numpy()
    y = w[out_col].astype(int).to_numpy()
    X_cov = w[covs].astype(float)
    keep = [c for c in X_cov.columns if X_cov[c].std() > 1e-6]
    X_sc = pd.DataFrame(StandardScaler().fit_transform(X_cov[keep]), columns=keep, index=w.index)
    # Multivariable aOR
    X_mv = sm.add_constant(pd.concat([pd.Series(t, index=w.index, name="t"), X_sc], axis=1))
    m_mv = sm.Logit(y, X_mv).fit(disp=False, maxiter=100)
    b, se, p = float(m_mv.params["t"]), float(m_mv.bse["t"]), float(m_mv.pvalues["t"])
    # Overlap-Weighted OR
    ps_m = LogisticRegression(max_iter=500)
    ps_m.fit(X_sc.to_numpy(), t)
    ps = np.clip(ps_m.predict_proba(X_sc.to_numpy())[:, 1], 1e-4, 1.0 - 1e-4)
    ow = np.where(t == 1, 1.0 - ps, ps)
    X_ow = sm.add_constant(pd.Series(t, index=w.index, name="t"))
    m_ow = sm.GLM(y, X_ow, family=sm.families.Binomial(), freq_weights=ow).fit(cov_type="HC0")
    bo, seo, po = float(m_ow.params["t"]), float(m_ow.bse["t"]), float(m_ow.pvalues["t"])
    return {
        "n_total": len(w),
        "n_treated": int(t.sum()),
        "events_treated": int(y[t == 1].sum()),
        "risk_treated_pct": round(100.0 * y[t == 1].mean(), 2),
        "risk_control_pct": round(100.0 * y[t == 0].mean(), 2),
        "aor": round(float(np.exp(b)), 3),
        "aor_lo": round(float(np.exp(b - 1.96 * se)), 3),
        "aor_hi": round(float(np.exp(b + 1.96 * se)), 3),
        "aor_p": p,
        "ow_or": round(float(np.exp(bo)), 3),
        "ow_lo": round(float(np.exp(bo - 1.96 * seo)), 3),
        "ow_hi": round(float(np.exp(bo + 1.96 * seo)), 3),
        "ow_p": po,
    }


def extract_statins_mimic(hadm_ids):
    """Fast index-accelerated extraction of inpatient statin Rx vs eMAR in [0, 24h] for Sepsis replication."""
    cfg = DB_CFG["mimic4"]
    conn = psycopg2.connect(host=cfg["host"], port=cfg["port"], dbname=cfg["dbname"], user=cfg["user"])
    cur = conn.cursor()
    cur.execute("DROP TABLE IF EXISTS tmp_st_h; CREATE TEMP TABLE tmp_st_h (hadm_id INT PRIMARY KEY);")
    cur.executemany("INSERT INTO tmp_st_h VALUES (%s)", [(int(h),) for h in hadm_ids])
    cur.execute("ANALYZE tmp_st_h;")
    conn.commit()

    statin_re = "atorvastatin|simvastatin|rosuvastatin|pravastatin|lovastatin|fluvastatin|pitavastatin"
    cur.execute("SELECT DISTINCT drug FROM mimiciv_hosp.prescriptions WHERE drug_type='MAIN' AND drug ~* %s", (statin_re,))
    rx_names = [r[0] for r in cur.fetchall()]
    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication ~* %s", (statin_re,))
    em_names = [r[0] for r in cur.fetchall()]

    rx = pd.read_sql("""
        SELECT DISTINCT r.hadm_id FROM mimiciv_hosp.prescriptions r
        JOIN tmp_st_h h ON r.hadm_id=h.hadm_id
        JOIN mimiciv_hosp.admissions a ON r.hadm_id=a.hadm_id
        WHERE r.drug_type='MAIN' AND r.drug = ANY(%s)
          AND r.starttime >= a.admittime - INTERVAL '6 hours'
          AND r.starttime <= a.admittime + INTERVAL '24 hours'
    """, conn, params=(rx_names,))
    em = pd.read_sql("""
        SELECT DISTINCT e.hadm_id FROM mimiciv_hosp.emar e
        JOIN tmp_st_h h ON e.hadm_id=h.hadm_id
        JOIN mimiciv_hosp.admissions a ON e.hadm_id=a.hadm_id
        WHERE e.medication = ANY(%s)
          AND e.event_txt IN ('Administered','Applied','Started','Restarted','Confirmed','Delayed Administered','Partial Administered')
          AND e.charttime >= a.admittime - INTERVAL '6 hours'
          AND e.charttime <= a.admittime + INTERVAL '24 hours'
    """, conn, params=(em_names,))
    conn.close()
    return set(rx["hadm_id"]), set(em["hadm_id"])


def main():
    coh = pd.read_parquet(WH / "mimic4_cohort.parquet")
    exp = pd.read_parquet(WH / "mimic4_exposures_24h.parquet")
    lab = pd.read_parquet(WH / "mimic4_labs_outcomes.parquet")

    # Full 2017-2022 eMAR high-coverage cohort
    c = coh[coh["era_group"] == "emar_high_2017_2022"].merge(lab, on="hadm_id", how="left")
    covs_mort = ["anchor_age", "is_male", "is_transfer", "dx_diabetes", "dx_ckd", "dx_chf", "dx_liver", "dx_cancer", "dx_afib", "base_cr", "base_hgb"]

    rows = []

    # REPLICATION 1: Early Prophylactic SubQ Heparin in ICU -> In-Hospital Mortality (excluding therapeutic IV Heparin!)
    icu = c[c["has_icu"] == 1].copy()
    sub_hsq = exp[exp["drug_key"] == "heparin_subq"][["hadm_id", "rx_any", "true_all"]]
    sub_hiv = exp[exp["drug_key"] == "heparin_iv"][["hadm_id", "true_all"]].rename(columns={"true_all": "iv_hep"})
    r1 = icu.merge(sub_hsq, on="hadm_id", how="left").merge(sub_hiv, on="hadm_id", how="left")
    r1 = r1[r1["iv_hep"].fillna(0) == 0].copy()
    r1["rx_any"] = r1["rx_any"].fillna(0).astype(int)
    r1["true_all"] = r1["true_all"].fillna(0).astype(int)
    cm1 = exposure_confusion_metrics(r1["true_all"], r1["rx_any"])
    dm1 = differential_misclassification_test(r1["true_all"], r1["rx_any"], r1["hospital_expire_flag"])
    print(f"[Rep 1: Prophylactic SubQ Heparin in ICU] Order-not-given={100*cm1['order_not_given_rate']:.1f}%, Diff Sp p={dm1['p_diff_sp']:.2e} (Sp_dead={dm1['sp_cases']:.3f} vs Sp_alive={dm1['sp_controls']:.3f})", flush=True)
    for col, lbl in [("rx_any", "Prescriptions_Only"), ("true_all", "Reconciled_True_All")]:
        res = fit_ow_and_aor(r1, col, "hospital_expire_flag", covs_mort + ["dx_sepsis"])
        res.update({"paradigm": "1. ICU Prophylactic SubQ Heparin -> Mortality", "exp_def": lbl, "order_not_given_pct": round(100*cm1["order_not_given_rate"], 1)})
        rows.append(res)

    # REPLICATION 2: Early Inpatient Statin in Sepsis -> In-Hospital Mortality (e.g., PMC13782197, PMC13375620!)
    sep = c[c["dx_sepsis"] == 1].copy()
    st_rx, st_em = extract_statins_mimic(sep["hadm_id"].tolist())
    sep["rx_any"] = sep["hadm_id"].isin(st_rx).astype(int)
    sep["true_all"] = sep["hadm_id"].isin(st_em).astype(int)
    cm2 = exposure_confusion_metrics(sep["true_all"], sep["rx_any"])
    dm2 = differential_misclassification_test(sep["true_all"], sep["rx_any"], sep["hospital_expire_flag"])
    print(f"[Rep 2: Early Statin in Sepsis] Order-not-given={100*cm2['order_not_given_rate']:.1f}%, Unordered={100*cm2['unordered_admin_rate']:.1f}%, Diff Sp p={dm2['p_diff_sp']:.2e} (Sp_dead={dm2['sp_cases']:.3f} vs Sp_alive={dm2['sp_controls']:.3f})", flush=True)
    for col, lbl in [("rx_any", "Prescriptions_Only"), ("true_all", "Reconciled_True_All")]:
        res = fit_ow_and_aor(sep, col, "hospital_expire_flag", covs_mort + ["has_icu"])
        res.update({"paradigm": "2. Sepsis Early Statin -> Mortality", "exp_def": lbl, "order_not_given_pct": round(100*cm2["order_not_given_rate"], 1)})
        rows.append(res)

    # REPLICATION 3: Empiric Vanc+PipTazo vs Vanc+Cefepime in Sepsis -> 7-Day KDIGO AKI (ACORN paradigm!)
    for dk in ["vancomycin_iv", "piptazo", "cefepime"]:
        s = exp[exp["drug_key"] == dk][["hadm_id", "rx_any", "true_all"]].rename(columns={"rx_any": f"{dk}_rx", "true_all": f"{dk}_tr"})
        sep = sep.merge(s, on="hadm_id", how="left")
        sep[f"{dk}_rx"] = sep[f"{dk}_rx"].fillna(0).astype(int)
        sep[f"{dk}_tr"] = sep[f"{dk}_tr"].fillna(0).astype(int)
    for sfx, lbl in [("rx", "Prescriptions_Only"), ("tr", "Reconciled_True_All")]:
        vp = (sep[f"vancomycin_iv_{sfx}"] == 1) & (sep[f"piptazo_{sfx}"] == 1)
        vc = (sep[f"vancomycin_iv_{sfx}"] == 1) & (sep[f"cefepime_{sfx}"] == 1) & (sep[f"piptazo_{sfx}"] == 0)
        sub3 = sep[vp | vc].copy()
        sub3["treat"] = vp.loc[sub3.index].astype(int)
        res = fit_ow_and_aor(sub3, "treat", "aki_7d", ["anchor_age", "is_male", "has_icu", "is_transfer", "dx_diabetes", "dx_ckd", "dx_chf", "dx_liver", "dx_cancer", "base_cr"])
        res.update({"paradigm": "3. Sepsis Vanc+PipTazo vs Vanc+Cefepime -> AKI 7d", "exp_def": lbl, "order_not_given_pct": np.nan})
        rows.append(res)

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_TAB / "table_published_replications.csv", index=False)
    print("\n=== PUBLISHED MIMIC-IV PARADIGM STRESS-TEST RESULTS ===")
    print(out_df[["paradigm", "exp_def", "n_treated", "risk_treated_pct", "aor", "aor_lo", "aor_hi", "ow_or", "ow_lo", "ow_hi", "ow_p"]].to_string(index=False))


if __name__ == "__main__":
    main()
