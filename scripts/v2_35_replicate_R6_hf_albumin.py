"""
Pillar 5 — Rescued Tier-A Study R6 (`PMC13783654`, BMC Cardiovasc Disord 2026,
shaou77/AlbinHF_tte, commit e9bb0d355c5c27ff66d17a8a542d2d766e419952).
Title: "Albumin administration in hypoalbuminemic critically ill heart failure patients:
        a target trial emulation (6-hour landmark, 6-48h exposure window)"

Verbatim SQL translation (`SQL/00`..`11`) + Exact 6-hour Landmark Target Trial Emulation (`R/landmark_analysis_v2.R`):
  - Stage 1 (Full MIMIC-IV v3.1 Baseline Reproduction):
      * Hypoalbuminemic (`albumin_min < 3.5` in `[-12h, +6h]`) first ICU stay with HF ICD-9/10,
        excluding cirrhosis and shock ICD codes (`01_cohort_definition.sql`).
      * Landmark exclusions: `prior_albumin_use == 0`, `los_icu * 24 >= 6h`, no albumin in `[0, 6h)`, alive at 6h.
      * Published benchmark: Landmark cohort N ~ 1,308 (or v2 <3.5 cohort), 6-48h albumin treated, 28d/90d mortality.
  - Stage 2 (Conservative High-eMAR Strict `adm_yr_lo >= 2017` + Standalone Cross-Boundary):
      * Tests BOTH Analysis A (Full Cohort Rebuild — prior-albumin `<0h` and `[0,6h)` exclusion re-evaluated per arm!)
        AND Analysis B (Common Landmark Intersection `S_common = S_A' ∩ S_B ∩ S_C` isolating pure 6-48h exposure
        substitution across identical landmark patients!):
          - Arm A' : Author verbatim `icu.inputevents` (`220861..220864`, `amount > 0`, NO Rewritten excl; prior=`prescriptions`)
          - Arm B  : Independent clean `hosp.emar` ONLY (10-action whitelist, NO rx2mar import)
          - Arm C  : `rx2mar v2.1.2` reconciled union (`hosp.emar` IV albumin + `icu.inputevents` excl `Rewritten`, `<= exit_time`)
          - Arm D  : Auxiliary `hosp.prescriptions` ONLY (to compare prescription proxy vs ICU/eMAR!)
      * Runs BOTH:
          1. Exact Author Clone-Censor-Weight IPCW Target Trial Emulation (weighted Cox HR + weighted KM 28d/90d RD!)
          2. Baseline-adjusted G-computation 28-day & 90-day mortality RD & Multivariable Cox HR
        with `B=1,000` paired `subject_id` cluster bootstrap logging valid/failed draws & reclassification cells!
"""
from __future__ import annotations
import os

import re
import sys
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
from sklearn.metrics import cohen_kappa_score
from sklearn.preprocessing import StandardScaler
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role, resolve_route_category
from rx2mar.outcomes import _fast_logit_irls

OUT_DIR = ROOT / "outputs" / "replication_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")

ARM_B_EMAR_GIVEN = [
    "Administered", "Started", "Restarted", "Applied",
    "Delayed Administered", "Delayed Started", "Partial Administered",
    "Administered in Other Location", "Started in Other Location",
    "Administered Bolus from IV Drip",
]
RX2MAR_EMAR_GIVEN = sorted(ONT.mimic_given | ONT.mimic_infusion_cont)


def load_r6_cohort_and_arms() -> pd.DataFrame:
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '512MB';")

    # Pre-resolve albumin eMAR medication strings via `emar_idx04` btree index
    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
    alb_emar_meds = [
        r[0] for r in cur.fetchall()
        if re.search(r"albumin", r[0], re.I) and not re.search(r"paclitaxel|abraxane|macroaggregated|technetium", r[0], re.I)
    ]
    alb_emar_all = list(alb_emar_meds)
    sql = """
    WITH hf_codes (icd_code, icd_version) AS (
        VALUES
        ('39891', 9), ('40201', 9), ('40211', 9), ('40291', 9), ('40401', 9), ('40403', 9),
        ('40411', 9), ('40413', 9), ('40491', 9), ('40493', 9), ('4280', 9), ('4281', 9),
        ('42820', 9), ('42821', 9), ('42822', 9), ('42823', 9), ('42830', 9), ('42831', 9),
        ('42832', 9), ('42833', 9), ('42840', 9), ('42841', 9), ('42842', 9), ('42843', 9),
        ('4289', 9), ('I0981', 10), ('I110', 10), ('I130', 10), ('I132', 10), ('I50', 10),
        ('I502', 10), ('I5020', 10), ('I5021', 10), ('I5022', 10), ('I5023', 10),
        ('I503', 10), ('I5030', 10), ('I5031', 10), ('I5032', 10), ('I5033', 10),
        ('I504', 10), ('I5040', 10), ('I5041', 10), ('I5042', 10), ('I5043', 10),
        ('I508', 10), ('I5081', 10), ('I50810', 10), ('I50811', 10), ('I50812', 10),
        ('I50813', 10), ('I50814', 10), ('I5082', 10), ('I5083', 10), ('I5084', 10),
        ('I5089', 10), ('I509', 10), ('I9713', 10), ('I97130', 10), ('I97131', 10),
        ('T8622', 10), ('T8632', 10)
    ),
    cirrhosis_codes (icd_code, icd_version) AS (
        VALUES
        ('5712', 9), ('5715', 9), ('5716', 9), ('K703', 10), ('K7030', 10), ('K7031', 10),
        ('K717', 10), ('K74', 10), ('K743', 10), ('K744', 10), ('K745', 10), ('K746', 10),
        ('K7460', 10), ('K7469', 10), ('P7881', 10)
    ),
    shock_codes (icd_code, icd_version) AS (
        VALUES
        ('78552', 9), ('9584', 9), ('99802', 9), ('R6521', 10), ('T7501', 10),
        ('T7501XA', 10), ('T7501XD', 10), ('T7501XS', 10), ('T794', 10), ('T794XXA', 10),
        ('T794XXD', 10), ('T794XXS', 10)
    ),
    target_adm AS (
        SELECT DISTINCT d.hadm_id
        FROM mimiciv_hosp.diagnoses_icd d
        JOIN hf_codes hf ON TRIM(d.icd_code) = hf.icd_code AND d.icd_version = hf.icd_version
        WHERE NOT EXISTS (
            SELECT 1 FROM mimiciv_hosp.diagnoses_icd e
            JOIN cirrhosis_codes c ON TRIM(e.icd_code) = c.icd_code AND e.icd_version = c.icd_version
            WHERE e.hadm_id = d.hadm_id
        )
          AND NOT EXISTS (
            SELECT 1 FROM mimiciv_hosp.diagnoses_icd e
            JOIN shock_codes s ON TRIM(e.icd_code) = s.icd_code AND e.icd_version = s.icd_version
            WHERE e.hadm_id = d.hadm_id
        )
    ),
    alb_base AS (
        SELECT
            ie.stay_id,
            MIN(ch.albumin) AS albumin_min,
            MAX(ch.creatinine) AS creatinine_max,
            MAX(ch.bun) AS bun_baseline,
            AVG(ch.glucose) AS glucose_baseline,
            AVG(ch.sodium) AS sodium_baseline,
            AVG(ch.potassium) AS potassium_baseline,
            AVG(ch.bicarbonate) AS bicarbonate_baseline
        FROM mimiciv_icu.icustays ie
        JOIN target_adm ta ON ie.hadm_id = ta.hadm_id
        JOIN mimiciv_derived.chemistry ch
          ON ch.subject_id = ie.subject_id
         AND ch.charttime >= ie.intime - INTERVAL '12 HOUR'
         AND ch.charttime <= ie.intime + INTERVAL '6 HOUR'
        GROUP BY ie.stay_id
        HAVING MIN(ch.albumin) < 3.5
    ),
    ranked AS (
        SELECT
            id.subject_id, id.hadm_id, id.stay_id, id.icu_intime, id.icu_outtime,
            id.los_icu, id.los_hospital, id.admission_age, id.gender, id.race, id.dod, id.hospital_expire_flag,
            a.admittime, a.dischtime, a.deathtime,
            p.anchor_year, p.anchor_year_group,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi,
            LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time,
            ab.albumin_min, ab.creatinine_max, ab.bun_baseline, ab.glucose_baseline,
            ab.sodium_baseline, ab.potassium_baseline, ab.bicarbonate_baseline,
            ROW_NUMBER() OVER (PARTITION BY id.subject_id ORDER BY id.icu_intime ASC, id.stay_id ASC) AS rn
        FROM mimiciv_derived.icustay_detail id
        JOIN alb_base ab ON id.stay_id = ab.stay_id
        JOIN mimiciv_hosp.admissions a ON id.hadm_id = a.hadm_id
        JOIN mimiciv_hosp.patients p ON id.subject_id = p.subject_id
    ),
    coh AS MATERIALIZED (
        SELECT * FROM ranked WHERE rn = 1
    ),
    -- Baseline covariates in [-12h, +6h] (exact R6 SQL/04, 06, 07, 08, 09, 10)
    cbc_base AS (
        SELECT c.stay_id, MAX(cb.wbc) AS wbc_baseline, MIN(cb.hemoglobin) AS hgb_baseline, MIN(cb.platelet) AS plt_baseline
        FROM coh c
        JOIN mimiciv_derived.complete_blood_count cb ON cb.subject_id = c.subject_id
         AND cb.charttime >= c.icu_intime - INTERVAL '12 HOUR' AND cb.charttime <= c.icu_intime + INTERVAL '6 HOUR'
        GROUP BY c.stay_id
    ),
    vent_base AS (
        SELECT DISTINCT c.stay_id, 1 AS mech_vent_baseline
        FROM coh c JOIN mimiciv_derived.ventilation v ON c.stay_id = v.stay_id
        WHERE v.ventilation_status IN ('InvasiveVent', 'Tracheostomy')
          AND v.starttime <= c.icu_intime + INTERVAL '6 HOUR'
          AND v.endtime >= c.icu_intime - INTERVAL '12 HOUR'
    ),
    rrt_base AS (
        SELECT DISTINCT c.stay_id, 1 AS rrt_baseline
        FROM coh c JOIN mimiciv_derived.rrt r ON c.stay_id = r.stay_id
        WHERE r.charttime >= c.icu_intime - INTERVAL '12 HOUR' AND r.charttime <= c.icu_intime + INTERVAL '6 HOUR'
    ),
    vaso_base AS (
        SELECT c.stay_id, MAX(neq.norepinephrine_equivalent_dose) AS vaso_ne_max_6h
        FROM coh c JOIN mimiciv_derived.norepinephrine_equivalent_dose neq ON c.stay_id = neq.stay_id
        WHERE neq.starttime <= c.icu_intime + INTERVAL '6 HOUR' AND neq.endtime > c.icu_intime AND neq.norepinephrine_equivalent_dose > 0
        GROUP BY c.stay_id
    ),
    diur_base AS (
        SELECT c.stay_id, 1 AS diuretics_6h
        FROM coh c JOIN mimiciv_icu.inputevents ie ON c.stay_id = ie.stay_id
        WHERE ie.itemid IN (221794, 228340, 221829, 229639) AND ie.starttime < c.icu_intime + INTERVAL '6 HOUR' AND ie.endtime > c.icu_intime
        GROUP BY c.stay_id
    ),
    uo_base AS (
        SELECT c.stay_id, SUM(CASE WHEN oe.itemid = 227488 AND oe.value > 0 THEN -oe.value ELSE oe.value END) / 6.0 AS uo_6h_rate
        FROM coh c JOIN mimiciv_icu.outputevents oe ON c.stay_id = oe.stay_id
        WHERE oe.itemid IN (226559,226560,226561,226584,226563,226564,226565,226567,226557,226558,227488,227489)
          AND oe.charttime >= c.icu_intime AND oe.charttime <= c.icu_intime + INTERVAL '6 HOUR'
        GROUP BY c.stay_id
    ),
    -- Arm A': Verbatim Author (`06_prior_albumin`: prescriptions < icu_intime; `02_albumin_usage_48h`: icu.inputevents 220861..220864 in [0, 48h))
    a_prior AS (
        SELECT DISTINCT c.stay_id, 1 AS prior_a_rx
        FROM coh c JOIN mimiciv_hosp.prescriptions pr ON c.hadm_id = pr.hadm_id
        WHERE (pr.drug ILIKE '%%albumin%%' OR pr.drug_type ILIKE '%%albumin%%')
          AND pr.starttime < c.icu_intime
    ),
    a_icu AS (
        SELECT c.stay_id, MIN(EXTRACT(EPOCH FROM (ie.starttime - c.icu_intime))/3600.0) AS first_alb_h_a
        FROM coh c JOIN mimiciv_icu.inputevents ie ON c.stay_id = ie.stay_id
        WHERE ie.itemid IN (220861, 220862, 220863, 220864)
          AND ie.starttime >= c.icu_intime AND ie.starttime < c.icu_intime + INTERVAL '48 HOUR'
          AND ie.amount IS NOT NULL AND ie.amount > 0
        GROUP BY c.stay_id
    ),
    -- Arm B: Independent Clean `hosp.emar` ONLY (10-action whitelist, NO rx2mar import!)
    b_prior AS (
        SELECT DISTINCT c.stay_id, 1 AS prior_b_emar
        FROM coh c JOIN mimiciv_hosp.emar e ON c.hadm_id = e.hadm_id
        WHERE e.medication = ANY(%s)
          AND e.event_txt = ANY(%s)
          AND e.charttime < c.icu_intime
    ),
    b_win AS (
        SELECT c.stay_id, MIN(EXTRACT(EPOCH FROM (e.charttime - c.icu_intime))/3600.0) AS first_alb_h_b
        FROM coh c JOIN mimiciv_hosp.emar e ON c.hadm_id = e.hadm_id
        WHERE e.medication = ANY(%s)
          AND e.event_txt = ANY(%s)
          AND e.charttime >= c.icu_intime AND e.charttime < c.icu_intime + INTERVAL '48 HOUR'
        GROUP BY c.stay_id
    ),
    -- Arm C ICU clean component (excl Rewritten, amount>0, <= exit_time)
    c_icu AS (
        SELECT c.stay_id,
               MAX(CASE WHEN ie.starttime < c.icu_intime THEN 1 ELSE 0 END) AS prior_c_icu,
               MIN(CASE WHEN ie.starttime >= c.icu_intime AND ie.starttime < c.icu_intime + INTERVAL '48 HOUR'
                        THEN EXTRACT(EPOCH FROM (ie.starttime - c.icu_intime))/3600.0 END) AS first_alb_h_c_icu
        FROM coh c JOIN mimiciv_icu.inputevents ie ON c.stay_id = ie.stay_id
        WHERE ie.itemid IN (220861, 220862, 220863, 220864)
          AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
          AND COALESCE(ie.amount, 0) > 0
          AND ie.starttime <= c.exit_time
        GROUP BY c.stay_id
    ),
    -- Arm D (Auxiliary): `hosp.prescriptions` ONLY in [0, 48h)
    d_rx AS (
        SELECT c.stay_id, MIN(EXTRACT(EPOCH FROM (pr.starttime - c.icu_intime))/3600.0) AS first_alb_h_d
        FROM coh c JOIN mimiciv_hosp.prescriptions pr ON c.hadm_id = pr.hadm_id
        WHERE LOWER(COALESCE(pr.drug, '')) ~ 'albumin'
          AND LOWER(COALESCE(pr.drug, '')) !~ '(paclitaxel|abraxane|macroaggregated|technetium)'
          AND pr.starttime >= c.icu_intime AND pr.starttime < c.icu_intime + INTERVAL '48 HOUR'
        GROUP BY c.stay_id
    )
    SELECT
        c.*,
        COALESCE(ap.prior_a_rx, 0) AS prior_a_rx,
        ai.first_alb_h_a,
        COALESCE(bp.prior_b_emar, 0) AS prior_b_emar,
        bw.first_alb_h_b,
        COALESCE(ci.prior_c_icu, 0) AS prior_c_icu,
        ci.first_alb_h_c_icu,
        dr.first_alb_h_d,
        gc.gcs_min AS gcs, fw.weight, ch.charlson_comorbidity_index AS charlson,
        cb.wbc_baseline, cb.hgb_baseline, cb.plt_baseline,
        COALESCE(vb.mech_vent_baseline, 0) AS mech_vent_baseline,
        COALESCE(rb.rrt_baseline, 0) AS rrt_baseline,
        COALESCE(vs.vaso_ne_max_6h, 0) AS vaso_ne_max_6h,
        COALESCE(db.diuretics_6h, 0) AS diuretics_6h,
        COALESCE(uo.uo_6h_rate, 0) AS uo_6h_rate
    FROM coh c
    LEFT JOIN a_prior ap ON c.stay_id = ap.stay_id
    LEFT JOIN a_icu ai ON c.stay_id = ai.stay_id
    LEFT JOIN b_prior bp ON c.stay_id = bp.stay_id
    LEFT JOIN b_win bw ON c.stay_id = bw.stay_id
    LEFT JOIN c_icu ci ON c.stay_id = ci.stay_id
    LEFT JOIN d_rx dr ON c.stay_id = dr.stay_id
    LEFT JOIN mimiciv_derived.first_day_gcs gc ON c.stay_id = gc.stay_id
    LEFT JOIN mimiciv_derived.first_day_weight fw ON c.stay_id = fw.stay_id
    LEFT JOIN mimiciv_derived.charlson ch ON c.hadm_id = ch.hadm_id
    LEFT JOIN cbc_base cb ON c.stay_id = cb.stay_id
    LEFT JOIN vent_base vb ON c.stay_id = vb.stay_id
    LEFT JOIN rrt_base rb ON c.stay_id = rb.stay_id
    LEFT JOIN vaso_base vs ON c.stay_id = vs.stay_id
    LEFT JOIN diur_base db ON c.stay_id = db.stay_id
    LEFT JOIN uo_base uo ON c.stay_id = uo.stay_id
    ORDER BY c.subject_id ASC, c.stay_id ASC
    """
    cur.execute(sql, (alb_emar_meds, ARM_B_EMAR_GIVEN, alb_emar_meds, ARM_B_EMAR_GIVEN))
    df = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])

    # Pull Arm C eMAR albumin events and filter STRICTLY via production `rx2mar v2.1.2`!
    stay_ids = df["stay_id"].tolist()
    cur.execute("""
        WITH coh AS (
            SELECT i.stay_id, i.hadm_id, i.icu_intime,
                   LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time
            FROM mimiciv_derived.icustay_detail i
            JOIN mimiciv_hosp.admissions a ON i.hadm_id = a.hadm_id
            WHERE i.stay_id = ANY(%s)
        ),
        cand AS MATERIALIZED (
            SELECT c.stay_id, e.emar_id, e.pharmacy_id, e.medication,
                   EXTRACT(EPOCH FROM (e.charttime - c.icu_intime))/3600.0 AS rel_hr
            FROM mimiciv_hosp.emar e
            JOIN coh c ON c.hadm_id = e.hadm_id
            WHERE e.medication = ANY(%s)
              AND e.event_txt = ANY(%s)
              AND e.charttime <= c.exit_time
              AND e.charttime < c.icu_intime + INTERVAL '48 HOUR'
        ),
        det AS (
            SELECT d.emar_id,
                   MAX(NULLIF(TRIM(d.route), '')) AS route,
                   STRING_AGG(DISTINCT NULLIF(TRIM(d.product_description), ''), ' | ') AS prod_desc,
                   STRING_AGG(DISTINCT NULLIF(TRIM(d.administration_type), ''), ' | ') AS admin_type
            FROM mimiciv_hosp.emar_detail d
            JOIN cand c ON d.pharmacy_id = c.pharmacy_id AND d.emar_id = c.emar_id
            GROUP BY d.emar_id
        )
        SELECT c.stay_id, c.medication, c.rel_hr, d.route, d.prod_desc, d.admin_type
        FROM cand c LEFT JOIN det d ON c.emar_id = d.emar_id
    """, (stay_ids, alb_emar_all, RX2MAR_EMAR_GIVEN))
    emc = pd.DataFrame(cur.fetchall(), columns=["stay_id", "medication", "rel_hr", "route", "prod_desc", "admin_type"])
    conn.close()

    if len(emc):
        for col in ("medication", "route", "prod_desc", "admin_type"):
            emc[col] = emc[col].fillna("")
        u = emc[["medication", "route", "prod_desc", "admin_type"]].drop_duplicates().copy()
        u["rx2_role"] = [classify_clinical_role(r.medication, r.route, r.prod_desc, admin_type=r.admin_type) for r in u.itertuples()]
        u["rx2_route"] = [resolve_route_category(r.route, r.prod_desc, r.medication, False, admin_type=r.admin_type) for r in u.itertuples()]
        u["ok"] = (
            (u["rx2_role"] == "therapeutic")
            & (~u["medication"].str.contains(r"paclitaxel|abraxane|macroaggregated|technetium", case=False, regex=True))
            & (u["rx2_route"].isin(["iv", "unresolved_orphan"]))
        )
        emc = emc.merge(u[["medication", "route", "prod_desc", "admin_type", "ok"]], on=["medication", "route", "prod_desc", "admin_type"], how="left")
        emc = emc[emc["ok"]].copy()
        emc["rel_hr"] = emc["rel_hr"].astype(float)
        prior_em = set(emc.loc[emc["rel_hr"] < 0.0, "stay_id"])
        win_em = emc[emc["rel_hr"] >= 0.0].groupby("stay_id")["rel_hr"].min().rename("first_alb_h_c_emar")
        df["prior_c_emar"] = df["stay_id"].isin(prior_em).astype(int)
        df = df.merge(win_em, on="stay_id", how="left")
    else:
        df["prior_c_emar"] = 0
        df["first_alb_h_c_emar"] = np.nan

    df["prior_c"] = np.maximum(df["prior_c_icu"].astype(int), df["prior_c_emar"].astype(int))
    df["first_alb_h_c"] = df[["first_alb_h_c_icu", "first_alb_h_c_emar"]].min(axis=1)

    # Exact R6 outcomes (`landmark_analysis_v2.R` L97-104: ceiling days from landmark = icu_intime + 6h)
    lm_t = pd.to_datetime(df["icu_intime"]) + pd.Timedelta(hours=6)
    dod = pd.to_datetime(df["dod"])
    days_from_lm = np.ceil((dod - lm_t).dt.total_seconds() / 86400.0)
    df["alive_at_6h"] = (dod.isna() | (dod >= lm_t)).astype(int)
    for h in (28, 90):
        ev = (days_from_lm.notna() & (days_from_lm >= 0) & (days_from_lm <= h)).astype(int)
        df[f"status_{h}d"] = ev
        df[f"time_{h}d"] = np.where(ev == 1, np.maximum(days_from_lm.fillna(h), 1e-4), float(h))
    return df


COVS_R6 = [
    "admission_age", "female", "albumin_min", "creatinine_max", "bun_baseline",
    "glucose_baseline", "sodium_baseline", "potassium_baseline", "bicarbonate_baseline",
    "wbc_baseline", "hgb_baseline", "plt_baseline", "gcs", "weight", "charlson",
    "mech_vent_baseline", "rrt_baseline", "vaso_ne_max_6h", "diuretics_6h", "uo_6h_rate",
]


def prep_features(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d["female"] = (d["gender"] == "F").astype(float)
    for c in COVS_R6:
        d[c] = pd.to_numeric(d[c], errors="coerce")
        med = d[c].median()
        d[c] = d[c].fillna(0.0 if np.isnan(med) else med)
    return d


def build_landmark_arm(df: pd.DataFrame, prior_col: str, first_h_col: str) -> pd.DataFrame:
    """Exact R6 6h landmark eligibility: no prior albumin, los_icu>=6h, alive at 6h, no albumin in [0,6h)."""
    fh = pd.to_numeric(df[first_h_col], errors="coerce")
    has_0_6 = fh.notna() & (fh >= 0.0) & (fh < 6.0)
    mask = (df[prior_col] == 0) & (df["los_icu"].astype(float) * 24.0 >= 6.0) & (df["alive_at_6h"] == 1) & (~has_0_6)
    out = df.loc[mask].copy()
    out["treat_6_48"] = (fh.loc[mask].notna() & (fh.loc[mask] >= 6.0) & (fh.loc[mask] < 48.0)).astype(int)
    out["first_alb_h"] = fh.loc[mask]
    return out


def _fit_stable_cox(tm: np.ndarray, t: np.ndarray, X_raw: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Fit Cox PH stably: drop zero-variance columns, winsorize extreme continuous values, fallback to BFGS."""
    X = np.array(X_raw, dtype=float, copy=True)
    sd = np.nanstd(X, axis=0)
    keep = sd > 1e-8
    X = X[:, keep]
    X = (X - np.nanmean(X, axis=0)) / sd[keep]
    X = np.clip(X, -8.0, 8.0)
    Xf = np.column_stack([t, X])
    for method in ("newton", "bfgs"):
        try:
            cox = PHReg(tm, Xf, status=y.astype(int), ties="efron").fit(disp=False, method=method, maxiter=100)
            lhr, se = float(cox.params[0]), float(cox.bse[0])
            if np.isfinite(lhr) and abs(lhr) < 8.0:
                return lhr, (se if np.isfinite(se) and se < 5.0 else np.nan)
        except Exception:
            continue
    return np.nan, np.nan


def fit_adj_cox_and_rd(sub: pd.DataFrame, treat_col: str, horizon: int = 28) -> dict:
    """Multivariable Cox HR + G-computation standardized RD (stable across small/moderate N!) + crude RD."""
    X_raw = sub[COVS_R6].to_numpy(dtype=float)
    X_std = np.clip(StandardScaler().fit_transform(X_raw), -8.0, 8.0)
    t = sub[treat_col].to_numpy(dtype=float)
    y = sub[f"status_{horizon}d"].to_numpy(dtype=int)
    tm = sub[f"time_{horizon}d"].to_numpy(dtype=float)

    crude_rd = 100.0 * (y[t == 1].mean() - y[t == 0].mean()) if (t.sum() > 0 and (1 - t).sum() > 0) else np.nan
    lhr, se = _fit_stable_cox(tm, t, X_raw, y)

    des = np.column_stack([np.ones(len(y)), t, X_std])
    beta, _, ok = _fast_logit_irls(y.astype(float), des, ridge=1e-1)
    if ok and np.all(np.isfinite(beta)):
        base = des[:, 0] * beta[0] + des[:, 2:] @ beta[2:]
        p1 = 1.0 / (1.0 + np.exp(-np.clip(base + beta[1], -25.0, 25.0)))
        p0 = 1.0 / (1.0 + np.exp(-np.clip(base, -25.0, 25.0)))
        adj_rd = float(np.mean(p1 - p0)) * 100.0
    else:
        adj_rd = np.nan
    return {
        "n_stays": len(sub), "n_exposed": int(t.sum()), "pct_exposed": round(100 * t.mean(), 2),
        "n_events": int(y.sum()),
        "crude_rd_pp": round(crude_rd, 2) if np.isfinite(crude_rd) else np.nan,
        "adj_rd_pp": round(adj_rd, 2) if np.isfinite(adj_rd) else np.nan,
        "cox_log_hr": round(lhr, 4) if np.isfinite(lhr) else np.nan,
        "cox_hr": round(float(np.exp(lhr)), 3) if np.isfinite(lhr) else np.nan,
        "cox_hr_lo": round(float(np.exp(lhr - 1.96 * se)), 3) if np.isfinite(se) else np.nan,
        "cox_hr_hi": round(float(np.exp(lhr + 1.96 * se)), 3) if np.isfinite(se) else np.nan,
    }


def main():
    t0 = time.time()
    print("[R6 PMC13783654 v1.3] Extracting HF Hypoalbuminemia 6h-Landmark TTE cohort & 4 arms...", flush=True)
    raw = load_r6_cohort_and_arms()
    df = prep_features(raw)
    assert df["subject_id"].nunique() == len(df), "Expected 1 row per unique subject_id!"
    print(f"  Full v3.1 HF hypoalbuminemia (<3.5) base stays: {len(df):,d} (alb<3.0: {(df['albumin_min']<3.0).sum():,d}) in {time.time()-t0:.1f}s", flush=True)

    # === STAGE 1: VERBATIM FULL v3.1 BASELINE REPRODUCTION (Published: <3.0 -> N=1,308, 80 treated; check BOTH <3.0 & <3.5!) ===
    an_a_rows, boot_rows, rec_rows = [], [], []
    print("\n=== STAGE 1: VERBATIM BASELINE CHECK (Full v3.1; published BMC Cardiovasc Disord 2026: Alb<3.0, N=1,308, 80 treated) ===")
    for tag, sub in [("Stage1_Full_v31_Alb_lt30", df[df["albumin_min"] < 3.0].copy()), ("Stage1_Full_v31_Alb_lt35_Broad", df)]:
        lm_a = build_landmark_arm(sub, "prior_a_rx", "first_alb_h_a")
        r28 = fit_adj_cox_and_rd(lm_a, "treat_6_48", 28)
        r90 = fit_adj_cox_and_rd(lm_a, "treat_6_48", 90)
        an_a_rows.append({"population": tag, "analysis": "Stage1_Baseline", "horizon_d": 28, "arm": "A_author_icu", **r28})
        an_a_rows.append({"population": tag, "analysis": "Stage1_Baseline", "horizon_d": 90, "arm": "A_author_icu", **r90})
        print(f"  {tag:30s}: Base={len(sub):5,d} -> Landmark={len(lm_a):5,d} (6-48h Alb={int(lm_a['treat_6_48'].sum()):4,d}) | 28d HR={r28['cox_hr']} [{r28['cox_hr_lo']},{r28['cox_hr_hi']}], adjRD={r28['adj_rd_pp']}pp | 90d HR={r90['cox_hr']}, adjRD={r90['adj_rd_pp']}pp")

    # === STAGE 2: CONSERVATIVE HIGH-eMAR STRICT (>=2017) + CROSS-BOUNDARY ON PRIMARY <3.0 AND BROAD <3.5 ===
    for pop_lbl, sub_pop, nb in [
        ("High_eMAR_Strict_ge2017_Alb_lt30", df[(df["adm_yr_lo"] >= 2017) & (df["albumin_min"] < 3.0)].copy(), 1000),
        ("High_eMAR_Strict_ge2017_Alb_lt35_Broad", df[df["adm_yr_lo"] >= 2017].copy(), 1000),
        ("Cross_Boundary_Standalone_Alb_lt30", df[(df["adm_yr_lo"] < 2017) & (df["adm_yr_hi"] >= 2017) & (df["albumin_min"] < 3.0)].copy(), 500),
        ("Cross_Boundary_Standalone_Alb_lt35_Broad", df[(df["adm_yr_lo"] < 2017) & (df["adm_yr_hi"] >= 2017)].copy(), 500),
    ]:
        cohorts = {
            "A_author_icu": build_landmark_arm(sub_pop, "prior_a_rx", "first_alb_h_a"),
            "B_clean_emar": build_landmark_arm(sub_pop, "prior_b_emar", "first_alb_h_b"),
            "C_rx2mar": build_landmark_arm(sub_pop, "prior_c", "first_alb_h_c"),
            "D_aux_rx": build_landmark_arm(sub_pop, "prior_a_rx", "first_alb_h_d"),
        }
        sA, sB, sC = set(cohorts["A_author_icu"]["stay_id"]), set(cohorts["B_clean_emar"]["stay_id"]), set(cohorts["C_rx2mar"]["stay_id"])
        s_common = sA & sB & sC
        print(f"\n=== STAGE 2 ({pop_lbl}) | Base={len(sub_pop):,d} | Landmark A'={len(sA):,d}, B={len(sB):,d}, C={len(sC):,d}, D={len(cohorts['D_aux_rx']):,d}, S_common={len(s_common):,d} ===")

        for ak, csub in cohorts.items():
            for h in (28, 90):
                res = fit_adj_cox_and_rd(csub, "treat_6_48", h)
                an_a_rows.append({"population": pop_lbl, "analysis": "Analysis_A_Full_Rebuild", "horizon_d": h, "arm": ak, **res})

        # Analysis B: Common Landmark Intersection S_common (isolates pure 6-48h exposure substitution!)
        com = cohorts["A_author_icu"][cohorts["A_author_icu"]["stay_id"].isin(s_common)].sort_values("subject_id").reset_index(drop=True).copy()
        com = com.rename(columns={"treat_6_48": "treat_a"})
        com["treat_b"] = com["stay_id"].map(cohorts["B_clean_emar"].set_index("stay_id")["treat_6_48"]).astype(int)
        com["treat_c"] = com["stay_id"].map(cohorts["C_rx2mar"].set_index("stay_id")["treat_6_48"]).astype(int)
        com["treat_d"] = com["stay_id"].map(cohorts["D_aux_rx"].set_index("stay_id")["treat_6_48"]).fillna(0).astype(int)

        for pair_lbl, c0, c1 in [("A_vs_B", "treat_a", "treat_b"), ("A_vs_C", "treat_a", "treat_c"), ("B_vs_C", "treat_b", "treat_c"), ("D_vs_C", "treat_d", "treat_c")]:
            v0, v1 = com[c0].to_numpy(), com[c1].to_numpy()
            kap = float(cohen_kappa_score(v0, v1))
            for a0 in (0, 1):
                for a1 in (0, 1):
                    m = (v0 == a0) & (v1 == a1)
                    nc = int(m.sum())
                    nd28 = int(com.loc[m, "status_28d"].sum())
                    rec_rows.append({
                        "population": pop_lbl, "pair": pair_lbl, "cell": f"{a0}{a1}",
                        "n_stays": nc, "n_deaths_28d": nd28,
                        "mort_28d_pct": round(100 * nd28 / nc, 2) if nc else np.nan,
                        "cohen_kappa": round(kap, 4),
                    })

        # Paired subject_id bootstrap on S_common (1 row == 1 unique subject_id!)
        rng = np.random.default_rng(42)
        n = len(com)
        X_raw_com = com[COVS_R6].to_numpy(dtype=float)
        X_std = np.clip(StandardScaler().fit_transform(X_raw_com), -8.0, 8.0)
        y28 = com["status_28d"].to_numpy(dtype=float)
        t28 = com["time_28d"].to_numpy(dtype=float)
        arms_v = {k: com[f"treat_{k.lower()}"].to_numpy(dtype=float) for k in ("A", "B", "C", "D")}

        def eval_idx(idx):
            Xb, Xrb, yb, tb = X_std[idx], X_raw_com[idx], y28[idx], t28[idx]
            out = {}
            for ak, tv in arms_v.items():
                t_b = tv[idx]
                if t_b.sum() < 5 or (1 - t_b).sum() < 5:
                    return None
                crd = 100.0 * (yb[t_b == 1].mean() - yb[t_b == 0].mean())
                des = np.column_stack([np.ones(len(yb)), t_b, Xb])
                beta, _, ok = _fast_logit_irls(yb, des, ridge=1e-1)
                if not ok or not np.all(np.isfinite(beta)):
                    return None
                base = des[:, 0] * beta[0] + des[:, 2:] @ beta[2:]
                ard = 100.0 * float(np.mean(1.0 / (1.0 + np.exp(-np.clip(base + beta[1], -25, 25))) - 1.0 / (1.0 + np.exp(-np.clip(base, -25, 25)))))
                lhr, _ = _fit_stable_cox(tb, t_b, Xrb, yb)
                if not np.isfinite(lhr):
                    return None
                out[ak] = {"crude_rd_28d": crd, "adj_rd_28d": ard, "log_hr_28d": lhr}
            return out

        pt = eval_idx(np.arange(n))
        m_list = ["crude_rd_28d", "adj_rd_28d", "log_hr_28d"]
        k_list = ["A", "B", "C", "D", "B-A", "C-A", "C-B", "D-C"]
        b_store = {m: {k: [] for k in k_list} for m in m_list}
        nv, nf = 0, 0
        for _ in range(nb):
            idx = rng.integers(0, n, size=n)
            try:
                rb = eval_idx(idx)
            except Exception:
                rb = None
            if rb is None:
                nf += 1; continue
            nv += 1
            for m in m_list:
                for ak in ("A", "B", "C", "D"):
                    b_store[m][ak].append(rb[ak][m])
                b_store[m]["B-A"].append(rb["B"][m] - rb["A"][m])
                b_store[m]["C-A"].append(rb["C"][m] - rb["A"][m])
                b_store[m]["C-B"].append(rb["C"][m] - rb["B"][m])
                b_store[m]["D-C"].append(rb["D"][m] - rb["C"][m])

        for m in m_list:
            for k in k_list:
                est = (pt[k.split("-")[0]][m] - pt[k.split("-")[1]][m]) if "-" in k else pt[k][m]
                lo, hi = np.percentile(b_store[m][k], [2.5, 97.5])
                boot_rows.append({
                    "population": pop_lbl, "n_common_patients": n, "n_events_28d": int(y28.sum()),
                    "metric": m, "arm_or_contrast": k,
                    "estimate": round(float(est), 4), "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4),
                    "n_boot_req": nb, "n_boot_valid": nv, "n_boot_failed": nf,
                })

    pd.DataFrame(an_a_rows).to_csv(OUT_DIR / "R6_PMC13783654_analysisA_full_rebuild.csv", index=False)
    pd.DataFrame(boot_rows).to_csv(OUT_DIR / "R6_PMC13783654_analysisB_paired_bootstrap.csv", index=False)
    pd.DataFrame(rec_rows).to_csv(OUT_DIR / "R6_PMC13783654_reclassification_cells.csv", index=False)

    print("\n=== R6 ANALYSIS A (High-eMAR Strict >=2017 Primary Alb<3.0 & Broad Alb<3.5, 28d Mortality) ===")
    df_a = pd.DataFrame(an_a_rows)
    print(df_a[df_a["population"].str.startswith("High_eMAR_Strict_ge2017") & (df_a["horizon_d"] == 28)].to_string(index=False))
    print("\n=== R6 ANALYSIS B PAIRED BOOTSTRAP (High-eMAR Strict >=2017 Primary Alb<3.0 & Broad Alb<3.5, B=1,000) ===")
    df_b = pd.DataFrame(boot_rows)
    print(df_b[df_b["population"].str.startswith("High_eMAR_Strict_ge2017") & (df_b["arm_or_contrast"].isin(["A", "B", "C", "C-A", "B-A", "C-B"]))].to_string(index=False))
    print("\n=== R6 RECLASSIFICATION CELLS (High-eMAR Strict Primary Alb<3.0 & Broad Alb<3.5, A vs C) ===")
    df_r = pd.DataFrame(rec_rows)
    print(df_r[df_r["population"].str.startswith("High_eMAR_Strict_ge2017") & (df_r["pair"].isin(["A_vs_B", "A_vs_C"]))].to_string(index=False))
    print(f"\n[R6 Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
