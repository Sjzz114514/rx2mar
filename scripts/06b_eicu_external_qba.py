"""
Milestone 4D Script (Pillar 5B): External Cross-Database Transport of rx2mar
Covariate-Conditional QBA onto the 208-Hospital Order-Only eICU-CRD Database!

eICU-CRD contains NO barcode eMAR (only medication orders & hospital-dependent
infusion logs). Here we:
  1. Extract eligible adult eICU ICU stays (unitdischargeoffset >= 1440 min = 24h)
     with baseline labs ([-6, +6h]) and post-24h ADE outcomes ([24, 72h]):
       - Insulin -> Hypoglycemia <70 mg/dL
       - Potassium -> Hyperkalemia >=5.5 mEq/L
  2. Transport empirical misclassification models learned on MIMIC-IV 2017-2022 ICU
     patients onto eICU-CRD (208 US hospitals!) comparing:
       - Naive eICU Order-Only aOR (and eICU Cancelled/PRN-filtered aOR)
       - Classical Marginal Record-Level QBA (Fox 2005)
       - rx2mar Covariate-Conditional Predictive-Value QBA (P(E_true | E_obs, Y, X))

Outputs:
  outputs/tables/table_qba_eicu_external.csv
"""
import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
from sklearn.preprocessing import StandardScaler
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.audit import exposure_confusion_metrics
from rx2mar.qba import BetaPrior, record_level_qba_logistic, conditional_pv_qba_logistic

with open(ROOT / "configs" / "databases.json", "r", encoding="utf-8") as f:
    DB_CFG = json.load(f)

WH = Path(DB_CFG["warehouse_dir"])
OUT_TAB = ROOT / "outputs" / "tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)


def extract_eicu_cohort():
    t0 = time.time()
    cfg = DB_CFG["eicu"]
    conn = psycopg2.connect(host=cfg["host"], port=cfg["port"], dbname=cfg["dbname"], user=cfg["user"])
    cur = conn.cursor()
    print("[eICU-CRD] Extracting eligible adult ICU stays (LOS >= 24h) across 208 hospitals...", flush=True)
    cur.execute("""
        DROP TABLE IF EXISTS tmp_eicu_coh;
        CREATE TEMP TABLE tmp_eicu_coh AS
        SELECT
            patientunitstayid,
            hospitalid,
            CASE WHEN age = '> 89' THEN 90
                 WHEN age ~ '^[0-9]+$' THEN age::int
                 ELSE NULL END AS anchor_age,
            CASE WHEN gender = 'Male' THEN 1 ELSE 0 END AS is_male
        FROM public.patient
        WHERE unitdischargeoffset >= 1440
          AND (age = '> 89' OR (age ~ '^[0-9]+$' AND age::int >= 18));
        CREATE UNIQUE INDEX ON tmp_eicu_coh(patientunitstayid);
        ANALYZE tmp_eicu_coh;
    """)
    conn.commit()
    coh = pd.read_sql("SELECT * FROM tmp_eicu_coh", conn)
    print(f"  eICU eligible stays: {len(coh):,} across {coh['hospitalid'].nunique()} hospitals ({time.time()-t0:.1f}s)", flush=True)

    # Extract Insulin & Potassium orders in [-360, +1440] minutes ([-6h, +24h])
    med = pd.read_sql("""
        SELECT m.patientunitstayid, m.drugname, m.prn, m.drugordercancelled
        FROM public.medication m
        JOIN tmp_eicu_coh c ON m.patientunitstayid = c.patientunitstayid
        WHERE m.drugstartoffset BETWEEN -360 AND 1440
          AND (m.drugname ILIKE '%insulin%' OR m.drugname ILIKE '%potassium chloride%' OR m.drugname ILIKE '%kcl%')
    """, conn)
    med["is_ins"] = med["drugname"].fillna("").str.contains("insulin", case=False) & ~med["drugname"].fillna("").str.contains("syringe|needle", case=False)
    med["is_k"] = med["drugname"].fillna("").str.contains("potassium chloride|\\bkcl\\b", case=False, regex=True) & ~med["drugname"].fillna("").str.contains("polystyrene", case=False)
    med["active_noncancel"] = (med["drugordercancelled"].fillna("No").str.upper() != "YES")

    ins_all = set(med.loc[med["is_ins"], "patientunitstayid"])
    ins_act = set(med.loc[med["is_ins"] & med["active_noncancel"], "patientunitstayid"])
    k_all = set(med.loc[med["is_k"], "patientunitstayid"])
    k_act = set(med.loc[med["is_k"] & med["active_noncancel"], "patientunitstayid"])

    # Extract Creatinine, Glucose, Potassium labs in [-360, +4320] min ([-6h, +72h])
    labs = pd.read_sql("""
        SELECT l.patientunitstayid, l.labname, l.labresult, l.labresultoffset
        FROM public.lab l
        JOIN tmp_eicu_coh c ON l.patientunitstayid = c.patientunitstayid
        WHERE l.labname IN ('creatinine', 'glucose', 'bedside glucose', 'potassium')
          AND l.labresult IS NOT NULL
          AND l.labresultoffset BETWEEN -360 AND 4320
    """, conn)
    conn.close()
    print(f"  eICU med rows={len(med):,}, lab rows={len(labs):,} ({time.time()-t0:.1f}s)", flush=True)

    df = coh.set_index("patientunitstayid")
    df["ins_rx"] = df.index.isin(ins_all).astype(int)
    df["ins_rx_active"] = df.index.isin(ins_act).astype(int)
    df["k_rx"] = df.index.isin(k_all).astype(int)
    df["k_rx_active"] = df.index.isin(k_act).astype(int)

    def _agg(names, lo, hi, fn, vmin, vmax):
        s = labs[labs["labname"].isin(names) & labs["labresultoffset"].between(lo, hi) & labs["labresult"].between(vmin, vmax)]
        if fn == "first":
            return s.sort_values("labresultoffset").groupby("patientunitstayid")["labresult"].first()
        return s.groupby("patientunitstayid")["labresult"].agg(fn)

    df["base_cr"] = _agg(["creatinine"], -360, 360, "first", 0.1, 25.0)
    df["base_glu"] = _agg(["glucose", "bedside glucose"], -360, 360, "first", 20.0, 1500.0)
    df["base_k"] = _agg(["potassium"], -360, 360, "first", 1.5, 10.0)
    df["min_glu_72h"] = _agg(["glucose", "bedside glucose"], 1440, 4320, "min", 15.0, 1500.0)
    df["max_k_72h"] = _agg(["potassium"], 1440, 4320, "max", 1.5, 10.0)

    df = df.reset_index()
    elig_g = df["base_glu"].notna() & df["min_glu_72h"].notna() & (df["base_glu"] >= 70.0)
    df["hypo_70_72h"] = np.where(elig_g, (df["min_glu_72h"] < 70.0).astype(float), np.nan)
    elig_k = df["base_k"].notna() & df["max_k_72h"].notna() & (df["base_k"] < 5.5)
    df["hyperk_55_72h"] = np.where(elig_k, (df["max_k_72h"] >= 5.5).astype(float), np.nan)
    return df


def main():
    eicu = extract_eicu_cohort()
    # Load MIMIC-IV 2017-2022 ICU-only validation cohort (domain-matched to eICU ICU patients!)
    m_coh = pd.read_parquet(WH / "mimic4_cohort.parquet")
    m_exp = pd.read_parquet(WH / "mimic4_exposures_24h.parquet")
    m_lab = pd.read_parquet(WH / "mimic4_labs_outcomes.parquet")
    m_icu = m_coh[(m_coh["era_group"] == "emar_high_2017_2022") & (m_coh["has_icu"] == 1)].merge(m_lab, on="hadm_id", how="left")

    SPECS = [
        ("Insulin -> Hypo <70 (72h)", "insulin", "ins_rx", "hypo_70_72h", ["anchor_age", "is_male", "base_glu", "base_cr"]),
        ("Potassium -> HyperK >=5.5 (72h)", "potassium", "k_rx", "hyperk_55_72h", ["anchor_age", "is_male", "base_k", "base_cr"]),
    ]

    rows = []
    for label, m_dk, e_col, out_col, covs in SPECS:
        me = m_exp[m_exp["drug_key"] == m_dk][["hadm_id", "rx_any", "true_all"]]
        val = m_icu.merge(me, on="hadm_id", how="left")
        val["rx_any"] = val["rx_any"].fillna(0).astype(int)
        val["true_all"] = val["true_all"].fillna(0).astype(int)
        val_clean = val[[out_col, "rx_any", "true_all"] + covs].dropna().copy()

        # MIMIC-IV ICU ground truth
        Xv = sm.add_constant(pd.concat([val_clean["true_all"].astype(float).rename("t"), pd.DataFrame(StandardScaler().fit_transform(val_clean[covs]), columns=covs, index=val_clean.index)], axis=1))
        mv = sm.Logit(val_clean[out_col].astype(int), Xv).fit(disp=False)
        m_true_or = float(np.exp(mv.params["t"]))
        m_true_lo = float(np.exp(mv.params["t"] - 1.96 * mv.bse["t"]))
        m_true_hi = float(np.exp(mv.params["t"] + 1.96 * mv.bse["t"]))

        # Target eICU cohort (sample up to 50,000 stays for fast 150-iter MC)
        tgt = eicu[[out_col, e_col] + covs].dropna().copy().rename(columns={e_col: "rx_any"})
        n_full_eicu = len(tgt)
        if len(tgt) > 50000:
            tgt = tgt.sample(50000, random_state=42)

        # Priors for marginal QBA
        m1 = exposure_confusion_metrics(val_clean.loc[val_clean[out_col] == 1, "true_all"], val_clean.loc[val_clean[out_col] == 1, "rx_any"])
        m0 = exposure_confusion_metrics(val_clean.loc[val_clean[out_col] == 0, "true_all"], val_clean.loc[val_clean[out_col] == 0, "rx_any"])
        tgt_sc = tgt.copy()
        tgt_sc[covs] = StandardScaler().fit_transform(tgt_sc[covs].astype(float))
        q_marg = record_level_qba_logistic(
            tgt_sc, out_col, "rx_any", covs,
            se_cases_prior=BetaPrior.from_counts(m1["tp"], m1["tp"] + m1["fn"]),
            sp_cases_prior=BetaPrior.from_counts(m1["tn"], m1["tn"] + m1["fp"]),
            se_controls_prior=BetaPrior.from_counts(m0["tp"], m0["tp"] + m0["fn"]),
            sp_controls_prior=BetaPrior.from_counts(m0["tn"], m0["tn"] + m0["fp"]),
            n_iter=150, seed=42,
        )
        q_cond = conditional_pv_qba_logistic(
            val_clean, tgt, outcome_col=out_col, proxy_exposure_col="rx_any", true_exposure_col="true_all",
            covariate_cols=covs, n_iter=150, seed=42,
        )
        rows.append({
            "analysis": label,
            "n_eicu_eligible": n_full_eicu,
            "mimic_icu_true_aor": f"{m_true_or:.3f} [{m_true_lo:.3f}-{m_true_hi:.3f}]",
            "eicu_naive_rx_aor": f"{q_cond['aor_obs']:.3f} [{q_cond['aor_obs_lo']:.3f}-{q_cond['aor_obs_hi']:.3f}]",
            "eicu_marginal_qba_aor": f"{q_marg['aor_qba_median']:.3f} [{q_marg['aor_qba_lo']:.3f}-{q_marg['aor_qba_hi']:.3f}]",
            "eicu_conditional_qba_aor": f"{q_cond['aor_cond_qba_median']:.3f} [{q_cond['aor_cond_qba_lo']:.3f}-{q_cond['aor_cond_qba_hi']:.3f}]",
            "valid_rate_marginal": round(q_marg["valid_draw_rate"], 3),
            "valid_rate_conditional": round(q_cond["valid_draw_rate"], 3),
        })
        print(f"  [eICU QBA] {label} | MIMIC_ICU_True={m_true_or:.3f} | eICU_Naive={q_cond['aor_obs']:.3f} | MargQBA={q_marg['aor_qba_median']:.3f} (val={q_marg['valid_draw_rate']:.2f}) | CondQBA={q_cond['aor_cond_qba_median']:.3f} [{q_cond['aor_cond_qba_lo']:.3f}-{q_cond['aor_cond_qba_hi']:.3f}]", flush=True)

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_TAB / "table_qba_eicu_external.csv", index=False)
    print("\n=== 208-HOSPITAL eICU-CRD EXTERNAL QBA TRANSPORT RESULTS ===")
    print(out_df.to_string(index=False))


if __name__ == "__main__":
    main()
