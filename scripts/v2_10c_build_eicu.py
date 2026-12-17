"""
rx2mar v2.0 Production Warehouse Builder — eICU-CRD (Supplementary Transportability Stress Test)
Implements all senior-editor eICU safeguards:
  1. Hospital-level audit across all 208 hospitals (recording exact medication & infusiondrug
     completeness per hospital — NOT blindly claiming 174 "active-interface" hospitals!).
  2. ICU-admission-aligned covariates (`age`, `is_male`, `base_cr`, `base_glu`, `base_k`, `base_mg`),
     `medication` orders (`drugordercancelled`, `prn`) + `infusiondrug` positive corroboration
     (never classifying absent infusiondrug as non-administration!).
  3. Clean post-24h outcomes (`hypo70_72`, `hypo54_72`, `hyperk55_72`, `hypermg26_72`, `hyperglu200_72`,
     and exact Decimal KDIGO AKI `[24, 168h]`) with hospitalid preserved for hospital-clustered CIs!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.outcomes import compute_kdigo_creatinine_aki_decimal

OUT_DIR = ROOT / "outputs" / "warehouse_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    t0 = time.time()
    conn = psycopg2.connect(host="localhost", port=5432, dbname="eicu", user="postgres")
    cur = conn.cursor()
    print("[eICU v2] Step 1: Extracting adult >=24h ICU stays & hospital-level coverage audit...", flush=True)
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.eicu_coh;
        CREATE TEMP TABLE eicu_coh AS
        SELECT
            patientunitstayid,
            uniquepid,
            hospitalid,
            CASE WHEN age = '> 89' THEN 90.0
                 WHEN age ~ '^[0-9]+$' THEN age::float
                 ELSE NULL END AS age_at_adm,
            CASE WHEN gender = 'Male' THEN 1 ELSE 0 END AS is_male,
            unitdischargeoffset / 60.0 AS icu_los_hours,
            hospitaldischargeoffset / 60.0 AS hosp_los_hours,
            CASE WHEN hospitaldischargeoffset > 0 THEN LEAST(unitdischargeoffset, hospitaldischargeoffset) / 60.0
                 ELSE unitdischargeoffset / 60.0 END AS exit_hr,
            CASE WHEN hospitaldischargestatus = 'Expired' THEN 1 ELSE 0 END AS died_in_hosp
        FROM public.patient
        WHERE unitdischargeoffset >= 1440
          AND (hospitaldischargeoffset IS NULL OR hospitaldischargeoffset <= 0 OR hospitaldischargeoffset >= 1440)
          AND (age = '> 89' OR (age ~ '^[0-9]+$' AND age::int >= 18));
        CREATE UNIQUE INDEX idx_ec ON pg_temp.eicu_coh(patientunitstayid);
        ANALYZE pg_temp.eicu_coh;
    """)
    conn.commit()
    coh = pd.read_sql("SELECT * FROM pg_temp.eicu_coh", conn)

    # Hospital-level medication & infusion completeness audit
    hosp_audit = pd.read_sql("""
        WITH h_stays AS (
            SELECT hospitalid, COUNT(*) AS n_stays FROM pg_temp.eicu_coh GROUP BY 1
        ),
        h_med AS (
            SELECT c.hospitalid, COUNT(DISTINCT m.patientunitstayid) AS n_stays_with_med, COUNT(*) AS n_med_rows
            FROM public.medication m JOIN pg_temp.eicu_coh c ON m.patientunitstayid = c.patientunitstayid
            GROUP BY 1
        ),
        h_inf AS (
            SELECT c.hospitalid, COUNT(DISTINCT i.patientunitstayid) AS n_stays_with_inf, COUNT(*) AS n_inf_rows
            FROM public.infusiondrug i JOIN pg_temp.eicu_coh c ON i.patientunitstayid = c.patientunitstayid
            GROUP BY 1
        )
        SELECT
            s.hospitalid, s.n_stays,
            COALESCE(m.n_stays_with_med, 0) AS n_stays_with_med,
            ROUND(100.0 * COALESCE(m.n_stays_with_med, 0) / s.n_stays, 1) AS pct_stays_with_med,
            COALESCE(m.n_med_rows, 0) AS n_med_rows,
            COALESCE(i.n_stays_with_inf, 0) AS n_stays_with_inf,
            ROUND(100.0 * COALESCE(i.n_stays_with_inf, 0) / s.n_stays, 1) AS pct_stays_with_inf
        FROM h_stays s
        LEFT JOIN h_med m ON s.hospitalid = m.hospitalid
        LEFT JOIN h_inf i ON s.hospitalid = i.hospitalid
        ORDER BY pct_stays_with_med DESC, n_stays DESC;
    """, conn)
    hosp_audit.to_csv(OUT_DIR / "eicu_v2_hospital_coverage_audit.csv", index=False)
    n_ge50 = int((hosp_audit["pct_stays_with_med"] >= 50.0).sum())
    n_ge80 = int((hosp_audit["pct_stays_with_med"] >= 80.0).sum())
    print(f"  eICU stays={len(coh):,} across {len(hosp_audit)} hospitals "
          f"(>=1 med row: {(hosp_audit['n_med_rows']>0).sum()}, >=50% stays w/ med: {n_ge50}, >=80% stays w/ med: {n_ge80})", flush=True)

    # Extract showcase medication orders in [-360, 1440) min (active or started)
    med = pd.read_sql("""
        SELECT m.patientunitstayid, m.drugname, m.routeadmin, m.prn, m.drugordercancelled,
               m.drugstartoffset / 60.0 AS start_hr, m.drugstopoffset / 60.0 AS stop_hr
        FROM public.medication m
        JOIN pg_temp.eicu_coh c ON m.patientunitstayid = c.patientunitstayid
        WHERE m.drugstartoffset < 1440
          AND (m.drugstopoffset IS NULL OR m.drugstopoffset = 0 OR m.drugstopoffset >= -360)
          AND m.drugname ~* 'insulin|humalog|novolog|lantus|glargine|lispro|aspart|potassium chloride|\\ykcl\\y|magnesium sulfate|methylprednisolone|solu-?medrol|vancomycin|piperacillin|zosyn|cefepime|meropenem|heparin|warfarin';
    """, conn)
    # Infusiondrug positive corroboration
    inf = pd.read_sql("""
        SELECT i.patientunitstayid, i.drugname, i.infusionoffset / 60.0 AS inf_hr
        FROM public.infusiondrug i
        JOIN pg_temp.eicu_coh c ON i.patientunitstayid = c.patientunitstayid
        WHERE i.infusionoffset BETWEEN -360 AND 1439
          AND i.drugname ~* 'insulin|potassium|magnesium|heparin|vancomycin|piperacillin|cefepime|meropenem';
    """, conn)

    # Labs in [-360, 10080] min ([-6h, 168h])
    labs = pd.read_sql("""
        SELECT l.patientunitstayid, l.labname, l.labresult, l.labresultoffset / 60.0 AS hrs
        FROM public.lab l
        JOIN pg_temp.eicu_coh c ON l.patientunitstayid = c.patientunitstayid
        WHERE l.labname IN ('creatinine', 'glucose', 'bedside glucose', 'potassium', 'magnesium', 'PTT', 'PT - INR', 'Hgb')
          AND l.labresult IS NOT NULL
          AND l.labresultoffset BETWEEN -360 AND 10080;
    """, conn)
    conn.close()
    print(f"  Loaded eICU med={len(med):,}, inf={len(inf):,}, labs={len(labs):,} ({time.time()-t0:.1f}s)", flush=True)

    df = coh.set_index("patientunitstayid")
    # Attach hospital med coverage tier
    df["hosp_pct_med"] = df["hospitalid"].map(hosp_audit.set_index("hospitalid")["pct_stays_with_med"])

    med["non_cancel"] = med["drugordercancelled"].fillna("No").str.upper() != "YES"
    med["d_low"] = med["drugname"].fillna("").str.lower()
    med["r_low"] = med["routeadmin"].fillna("").str.lower()
    inf["d_low"] = inf["drugname"].fillna("").str.lower()

    drug_rules = {
        "insulin": (med["d_low"].str.contains(r"insulin|humalog|novolog|lantus|glargine|lispro|\baspart\b(?!ame)", regex=True) & ~med["d_low"].str.contains("syringe|needle|glucagon|aspartame", regex=True)),
        "potassium_chloride_replacement": (med["d_low"].str.contains(r"potassium chloride|\bkcl\b", regex=True) & ~med["d_low"].str.contains(r"polystyrene|0\.9%|0\.45%|d5|1000\s*ml", regex=True)),
        "magnesium_sulfate_iv": (med["d_low"].str.contains("magnesium sulfate", regex=False) & ~med["d_low"].str.contains("oral|oxide|citrate", regex=True)),
        "methylprednisolone_iv": (med["d_low"].str.contains(r"methylprednisolone|solu-?medrol", regex=True) & ~med["d_low"].str.contains("oral|tablet|acetate", regex=True)),
        "vancomycin_iv": (med["d_low"].str.contains("vancomycin", regex=False) & ~med["d_low"].str.contains("oral|capsule", regex=True) & ~med["r_low"].str.contains(r"\bpo\b|oral", regex=True)),
        "piperacillin_tazobactam": med["d_low"].str.contains(r"piperacillin|zosyn", regex=True),
        "cefepime": med["d_low"].str.contains("cefepime", regex=False),
        "meropenem": med["d_low"].str.contains("meropenem", regex=False),
        "heparin_iv_therapeutic": (med["d_low"].str.contains("heparin", regex=False) & ~med["d_low"].str.contains(r"flush|lock|enoxaparin|subq|5000", regex=True) & med["r_low"].str.contains(r"\biv\b|intravenous", regex=True)),
        "warfarin": med["d_low"].str.contains(r"warfarin|coumadin", regex=True),
    }
    for dk, mask in drug_rules.items():
        df[f"{dk}_rx_all"] = df.index.isin(set(med.loc[mask, "patientunitstayid"])).astype(np.int8)
        df[f"{dk}_rx_act"] = df.index.isin(set(med.loc[mask & med["non_cancel"], "patientunitstayid"])).astype(np.int8)
    df["insulin_inf_pos"] = df.index.isin(set(inf.loc[inf["d_low"].str.contains("insulin", regex=False), "patientunitstayid"])).astype(np.int8)
    df["heparin_inf_pos"] = df.index.isin(set(inf.loc[inf["d_low"].str.contains("heparin", regex=False), "patientunitstayid"])).astype(np.int8)

    # Labs & outcomes
    def get_lab(names, lo, hi):
        return labs[labs["labname"].isin(names) & (labs["labresult"] >= lo) & (labs["labresult"] <= hi)]

    cr = get_lab(["creatinine"], 0.1, 30.0)
    glu = get_lab(["glucose", "bedside glucose"], 15.0, 1500.0)
    k = get_lab(["potassium"], 1.5, 12.0)
    mg = get_lab(["magnesium"], 0.3, 15.0)
    inr = get_lab(["PT - INR"], 0.5, 20.0)

    df["base_cr"] = cr[cr["hrs"].between(-6, 6)].groupby("patientunitstayid")["labresult"].min()
    df["base_glu"] = glu[glu["hrs"].between(-6, 6)].sort_values("hrs").groupby("patientunitstayid")["labresult"].first()
    df["base_k"] = k[k["hrs"].between(-6, 6)].sort_values("hrs").groupby("patientunitstayid")["labresult"].first()
    df["base_mg"] = mg[mg["hrs"].between(-6, 6)].sort_values("hrs").groupby("patientunitstayid")["labresult"].first()
    df["base_inr"] = inr[inr["hrs"].between(-6, 6)].sort_values("hrs").groupby("patientunitstayid")["labresult"].first()

    # Outcomes (strictly <= reconciled exit_hr = min(icu_los, positive hosp_los), zero post-hospital-exit events!)
    exit_eicu = df["exit_hr"]
    for ldf, pref, op, th, w_hi in [
        (glu, "hypo70_72", "<", 70.0, 72.0),
        (glu, "hypo54_72", "<", 54.0, 72.0),
        (glu, "hyperglu200_72", ">=", 200.0, 72.0),
        (k, "hyperk55_72", ">=", 5.5, 72.0),
        (mg, "hypermg26_72", ">=", 2.6, 72.0),
    ]:
        in_stay = ldf["hrs"] <= (ldf["patientunitstayid"].map(exit_eicu) + 1e-9)
        pre = ldf[(ldf["hrs"] < 24.0) & in_stay]
        post = ldf[(ldf["hrs"] >= 24.0) & (ldf["hrs"] <= w_hi) & in_stay]
        pre_h = set(pre.loc[pre["labresult"] < th if op == "<" else pre["labresult"] >= th, "patientunitstayid"])
        ev_h = set(post.loc[post["labresult"] < th if op == "<" else post["labresult"] >= th, "patientunitstayid"])
        df[f"pre_{pref}"] = df.index.isin(pre_h).astype(np.int8)
        df[f"ev_{pref}"] = df.index.isin(ev_h).astype(np.int8)
        df[f"ntest_{pref}"] = post.groupby("patientunitstayid").size().reindex(df.index).fillna(0).astype(np.int16)

    aki = compute_kdigo_creatinine_aki_decimal(
        cr.rename(columns={"patientunitstayid": "hadm_id", "labresult": "valuenum"}),
        exit_hr_series=exit_eicu, window_lo=24.0, window_hi=168.0,
    )
    df["pre24_aki"] = aki["pre_landmark_aki"].reindex(df.index).fillna(0).astype(np.int8)
    df["ev_aki_s1_24_168"] = aki["aki_stage1_plus"].reindex(df.index).fillna(0).astype(np.int8)
    df["ntest_cr_24_168"] = aki["n_post_cr"].reindex(df.index).fillna(0).astype(np.int16)

    out_df = df.reset_index()
    out_df.to_parquet(OUT_DIR / "eicu_v2_cohort.parquet", index=False)
    print(f"[eICU v2] COMPLETE! Saved {len(out_df):,} rows in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
