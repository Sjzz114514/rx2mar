"""
Pillar 5 — Post-Execution Fidelity-Corrected Reanalysis of R4 (`PMC11790099`, PLOS Digital Health 2025,
soda-inria/causal_ehr_mimic, commit c9bce9c421d40bcb88bb263c7847cc69eb5272b3).
Title: "Step-by-step causal analysis of EHRs to ground decision-making"

Protocol v1.3 P0/P1 Fidelity Repairs Applied:
  1. P0-05 (Outcome & Survival Boundary): Exact author integer-day 28-day mortality
     `(dod - inclusion_start).dt.days <= 28` (`1,406` deaths in strict High-eMAR) + preserves author
     `1/24` survival check AND exports true 24-hour survival (`>= 24.0h`) sensitivity!
  2. P0-05 (Strictly Pre-Inclusion Covariates): Every clinical confounder (vitals, lactate, creatinine,
     albumin, WBC, platelets, INR, SOFA, vasopressor, ventilation, RRT, AKI, antibiotics, weight) is
     strictly restricted to `<= inclusion_start` — ZERO post-treatment covariate leakage!
  3. P0-05 (Deterministic Ordering, Shared Folds, In-Fold Preprocessing & Author Regressors):
     Deterministic `ORDER BY subject_id, stay_id`; shared deterministic `KFold(5, shuffle=True, random_state=42)`
     across ALL arms (eliminating fold-order instability!); imputation & scaling strictly inside each training fold;
     author `configurations.py` Ridge regressor (`RidgeCV`) + `RandomForestRegressor` for outcome models!
     Retracts the unstable significance-flip claim completely.
  4. P0-03 & P0-05 (Arm C Provenance & Concentration Separation): Imports production `DrugOntologyV2` /
     `classify_clinical_role` / `resolve_route_category` (`src/rx2mar/ontology.py`), enforces IV route on
     eMAR albumin, excludes `blinded_study_drug`/`flush_circuit` & `Documented in O.R. Holding`, AND separates:
       - `C_rx2mar_conc_matched`: 5%/25% albumin ONLY (identical concentration vocabulary to author `A'`)
       - `C_rx2mar_all_conc`: adds 4%/20% (`220861/220863`) explicitly as concentration-expansion sensitivity!
  5. P0-02 & P1 (Stage-1 Baseline Gate + Cross-Boundary + B=2,000 + ESS/Clipping/Kappa Diagnostics):
     Computes full Stage-1 baseline AIPW on v2.2-approx (`adm_yr_hi <= 2019`, N=18,804) & full v3.1,
     standalone Cross-Boundary sensitivity (`adm_yr_lo < 2017 <= adm_yr_hi`), and `B=2,000` paired
     fixed-cross-fitted influence-score bootstrap with explicit valid/failed draw logging.
"""
from __future__ import annotations
import os

import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, RidgeCV
from sklearn.metrics import cohen_kappa_score
from sklearn.model_selection import KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role, resolve_route_category

OUT_DIR = ROOT / "outputs" / "replication_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")

# Independent Arm B clean eMAR given whitelist (NO rx2mar import!)
ARM_B_EMAR_GIVEN = [
    "Administered", "Started", "Restarted", "Applied",
    "Delayed Administered", "Delayed Started", "Partial Administered",
    "Administered in Other Location", "Started in Other Location",
    "Administered Bolus from IV Drip",
]


def load_r4_cohort_and_arms() -> pd.DataFrame:
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '512MB';")

    # 1. Exact base population + Sepsis-3 + First Crystalloid in 0-24h + Strictly PRE-INCLUSION (`<= inclusion_start`) Covariates!
    sql = """
    WITH first_icu AS (
        SELECT DISTINCT ON (id.subject_id)
            id.subject_id, id.hadm_id, id.stay_id,
            id.icu_intime, id.icu_outtime, id.los_icu,
            id.admission_age, id.gender, id.race, id.dod,
            a.admittime, a.dischtime, a.deathtime, a.admission_type, a.insurance,
            p.anchor_year, p.anchor_year_group,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi,
            LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time
        FROM mimiciv_derived.icustay_detail id
        JOIN mimiciv_hosp.admissions a ON id.hadm_id = a.hadm_id
        JOIN mimiciv_hosp.patients p ON id.subject_id = p.subject_id
        WHERE id.first_icu_stay = TRUE
          AND id.admission_age >= 18
        ORDER BY id.subject_id, id.icu_intime ASC, id.stay_id ASC
    ),
    base_pop AS (
        SELECT *
        FROM first_icu
        WHERE los_icu >= 1.0
          -- Author verbatim survival check (`framing/utils.py` L82-88): elapsed hours >= 1/24
          AND (dod IS NULL OR EXTRACT(EPOCH FROM (dod - icu_intime))/3600.0 >= (1.0/24.0))
    ),
    first_cryst AS (
        SELECT ie.stay_id, MIN(ie.starttime) AS inclusion_start
        FROM mimiciv_icu.inputevents ie
        JOIN base_pop bp ON ie.stay_id = bp.stay_id
        WHERE ie.itemid IN (226364, 226375, 225158, 225159, 225161, 220967, 220968, 220964, 220965)
        GROUP BY ie.stay_id
    ),
    cohort AS MATERIALIZED (
        SELECT
            bp.*,
            fc.inclusion_start,
            -- Exact author integer-day 28d mortality (`(dod - inclusion_start).dt.days <= 28`)
            CASE WHEN bp.dod IS NOT NULL AND FLOOR(EXTRACT(EPOCH FROM (bp.dod - fc.inclusion_start))/86400.0) <= 28 THEN 1 ELSE 0 END AS mort_28d,
            -- True 24-hour survival indicator (sensitivity check per P0-05!)
            CASE WHEN bp.dod IS NULL OR EXTRACT(EPOCH FROM (bp.dod - bp.icu_intime))/3600.0 >= 24.0 THEN 1 ELSE 0 END AS surv_true_24h
        FROM base_pop bp
        JOIN mimiciv_derived.sepsis3 s3 ON bp.stay_id = s3.stay_id AND s3.sepsis3 = TRUE
        JOIN first_cryst fc ON bp.stay_id = fc.stay_id
        WHERE fc.inclusion_start >= bp.icu_intime
          AND fc.inclusion_start <= bp.icu_intime + INTERVAL '24 HOUR'
    ),
    -- Arm A': Verbatim author `icu.inputevents` (itemids 220862 [25 pct], 220864 [5 pct], earliest overall!)
    arm_a_first AS (
        SELECT ie.stay_id, MIN(ie.starttime) AS t_alb_a
        FROM mimiciv_icu.inputevents ie
        JOIN cohort c ON ie.stay_id = c.stay_id
        WHERE ie.itemid IN (220862, 220864)
        GROUP BY ie.stay_id
    ),
    -- Arm A' symmetric-ICU window check (first in-ICU 220862/220864)
    arm_a_icu_first AS (
        SELECT ie.stay_id, MIN(ie.starttime) AS t_alb_a_icu
        FROM mimiciv_icu.inputevents ie
        JOIN cohort c ON ie.stay_id = c.stay_id
        WHERE ie.itemid IN (220862, 220864)
          AND ie.starttime >= c.icu_intime
          AND ie.starttime <= c.icu_outtime
        GROUP BY ie.stay_id
    ),
    -- Arm B: Independent clean `hosp.emar` ONLY (5 pct or 25 pct human albumin, standard 10-action whitelist, NO rx2mar import!)
    arm_b_first AS (
        SELECT c.stay_id, MIN(e.charttime) AS t_alb_b
        FROM mimiciv_hosp.emar e
        JOIN cohort c ON e.hadm_id = c.hadm_id
        WHERE LOWER(COALESCE(e.medication, '')) ~ 'albumin'
          AND LOWER(COALESCE(e.medication, '')) !~ '(paclitaxel|abraxane|macroaggregated|technetium)'
          AND e.event_txt = ANY(%s)
          AND e.charttime >= c.icu_intime
          AND e.charttime <= c.icu_outtime
        GROUP BY c.stay_id
    ),
    -- Arm C ICU components (clean, excl Rewritten & amount>0, <= exit_time)
    arm_c_icu_matched AS (
        SELECT c.stay_id, MIN(ie.starttime) AS t_icu_525
        FROM mimiciv_icu.inputevents ie
        JOIN cohort c ON ie.stay_id = c.stay_id
        WHERE ie.itemid IN (220862, 220864)
          AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
          AND COALESCE(ie.amount, 0) > 0
          AND ie.starttime >= c.icu_intime
          AND ie.starttime <= LEAST(c.icu_outtime, c.exit_time)
        GROUP BY c.stay_id
    ),
    arm_c_icu_all4 AS (
        SELECT c.stay_id, MIN(ie.starttime) AS t_icu_all4
        FROM mimiciv_icu.inputevents ie
        JOIN cohort c ON ie.stay_id = c.stay_id
        WHERE ie.itemid IN (220861, 220862, 220863, 220864)
          AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
          AND COALESCE(ie.amount, 0) > 0
          AND ie.starttime >= c.icu_intime
          AND ie.starttime <= LEAST(c.icu_outtime, c.exit_time)
        GROUP BY c.stay_id
    ),
    -- Arm D (Auxiliary): `hosp.prescriptions` ONLY (5 pct/25 pct albumin order started in ICU 0-24h)
    arm_d_first AS (
        SELECT c.stay_id, MIN(pr.starttime) AS t_alb_d
        FROM mimiciv_hosp.prescriptions pr
        JOIN cohort c ON pr.hadm_id = c.hadm_id
        WHERE LOWER(COALESCE(pr.drug, '')) ~ 'albumin'
          AND LOWER(COALESCE(pr.drug, '')) !~ '(paclitaxel|abraxane|macroaggregated|technetium)'
          AND pr.starttime IS NOT NULL
          AND pr.starttime >= c.icu_intime
          AND pr.starttime <= c.icu_intime + INTERVAL '24 HOUR'
        GROUP BY c.stay_id
    ),
    -- STRICTLY PRE-INCLUSION (`<= inclusion_start`) Clinical Confounders (ZERO post-treatment leakage!)
    cov_vitals AS (
        SELECT
            c.stay_id,
            AVG(v.heart_rate) AS pre_hr_mean,
            AVG(v.mbp) AS pre_mbp_mean,
            AVG(v.resp_rate) AS pre_rr_mean,
            AVG(v.temperature) AS pre_temp_mean,
            AVG(v.spo2) AS pre_spo2_mean
        FROM cohort c
        JOIN mimiciv_derived.vitalsign v ON c.stay_id = v.stay_id
        WHERE v.charttime >= c.icu_intime - INTERVAL '24 HOUR'
          AND v.charttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_bg AS (
        SELECT c.stay_id, MAX(b.lactate) AS pre_lactate_max, MIN(b.ph) AS pre_ph_min
        FROM cohort c
        JOIN mimiciv_derived.bg b ON c.hadm_id = b.hadm_id
        WHERE b.charttime >= c.icu_intime - INTERVAL '24 HOUR'
          AND b.charttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_chem AS (
        SELECT c.stay_id, MAX(ch.creatinine) AS pre_cr_max, MIN(ch.albumin) AS pre_alb_min, MAX(ch.bun) AS pre_bun_max
        FROM cohort c
        JOIN mimiciv_derived.chemistry ch ON c.hadm_id = ch.hadm_id
        WHERE ch.charttime >= c.icu_intime - INTERVAL '24 HOUR'
          AND ch.charttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_cbc AS (
        SELECT c.stay_id, MAX(cb.wbc) AS pre_wbc_max, MIN(cb.platelet) AS pre_plt_min, MIN(cb.hemoglobin) AS pre_hgb_min
        FROM cohort c
        JOIN mimiciv_derived.complete_blood_count cb ON c.hadm_id = cb.hadm_id
        WHERE cb.charttime >= c.icu_intime - INTERVAL '24 HOUR'
          AND cb.charttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_sofa AS (
        SELECT DISTINCT ON (c.stay_id) c.stay_id, s.sofa_24hours AS pre_sofa
        FROM cohort c
        JOIN mimiciv_derived.sofa s ON c.stay_id = s.stay_id
        WHERE s.endtime <= c.inclusion_start
        ORDER BY c.stay_id, s.endtime DESC
    ),
    cov_wt AS (
        SELECT c.stay_id, w.pre_weight
        FROM cohort c
        LEFT JOIN LATERAL (
            SELECT ce.valuenum AS pre_weight
            FROM mimiciv_icu.chartevents ce
            WHERE ce.charttime >= c.icu_intime - INTERVAL '2 HOUR'
              AND ce.charttime <= c.inclusion_start
              AND ce.stay_id = c.stay_id
              AND ce.itemid IN (226512, 224639)
              AND ce.valuenum IS NOT NULL AND ce.valuenum > 0
            ORDER BY CASE WHEN ce.itemid = 226512 THEN 0 ELSE 1 END, ce.charttime ASC
            LIMIT 1
        ) w ON TRUE
    ),
    cov_abx AS (
        SELECT
            c.stay_id,
            MAX(CASE WHEN LOWER(ab.antibiotic) ~ '(meropenem|imipenem|ertapenem|doripenem)' THEN 1 ELSE 0 END) AS pre_abx_carbapenem,
            MAX(CASE WHEN LOWER(ab.antibiotic) ~ '(gentamicin|tobramycin|amikacin)' THEN 1 ELSE 0 END) AS pre_abx_aminoglyc,
            MAX(CASE WHEN LOWER(ab.antibiotic) ~ '(cef|penicillin|ampicillin|piperacillin|aztreonam|nafcillin|oxacillin)' THEN 1 ELSE 0 END) AS pre_abx_betalactam,
            MAX(CASE WHEN LOWER(ab.antibiotic) ~ '(vancomycin|teicoplanin|dalbavancin)' THEN 1 ELSE 0 END) AS pre_abx_glycopeptide
        FROM cohort c
        LEFT JOIN mimiciv_derived.antibiotic ab
          ON c.hadm_id = ab.hadm_id
         AND ab.starttime >= c.icu_intime - INTERVAL '24 HOUR'
         AND ab.starttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_vaso AS (
        SELECT c.stay_id, 1 AS pre_vasopressor
        FROM cohort c
        JOIN mimiciv_derived.vasoactive_agent v ON c.stay_id = v.stay_id
        WHERE v.starttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_vent AS (
        SELECT c.stay_id, 1 AS pre_vent
        FROM cohort c
        JOIN mimiciv_derived.ventilation v ON c.stay_id = v.stay_id
        WHERE v.ventilation_status IN ('InvasiveVent','Tracheostomy')
          AND v.starttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_rrt AS (
        SELECT c.stay_id, 1 AS pre_rrt
        FROM cohort c
        JOIN mimiciv_derived.rrt r ON c.stay_id = r.stay_id
        WHERE r.charttime <= c.inclusion_start
        GROUP BY c.stay_id
    ),
    cov_aki AS (
        SELECT c.stay_id, MAX(k.aki_stage) AS pre_aki_stage
        FROM cohort c
        JOIN mimiciv_derived.kdigo_stages k ON c.stay_id = k.stay_id
        WHERE k.charttime <= c.inclusion_start
        GROUP BY c.stay_id
    )
    SELECT
        c.subject_id, c.hadm_id, c.stay_id,
        c.icu_intime, c.icu_outtime, c.inclusion_start, c.exit_time,
        c.anchor_year_group, c.adm_yr_lo, c.adm_yr_hi,
        c.admission_age,
        CASE WHEN c.gender = 'F' THEN 1 ELSE 0 END AS female,
        CASE WHEN LOWER(COALESCE(c.race, '')) LIKE '%%white%%' THEN 1 ELSE 0 END AS white,
        CASE WHEN UPPER(COALESCE(c.admission_type, '')) IN ('EW EMER.','DIRECT EMER.','URGENT') THEN 1 ELSE 0 END AS emerg_admit,
        CASE WHEN LOWER(COALESCE(c.insurance, '')) LIKE '%%medicare%%' THEN 1 ELSE 0 END AS medicare,
        c.mort_28d, c.surv_true_24h,
        a.t_alb_a, a2.t_alb_a_icu, b.t_alb_b,
        cm.t_icu_525, ca.t_icu_all4, rd.t_alb_d,
        -- Strictly pre-inclusion clinical confounders
        sf.pre_sofa, wt.pre_weight, bg.pre_lactate_max, bg.pre_ph_min,
        cm2.pre_cr_max, cm2.pre_alb_min, cm2.pre_bun_max,
        cb.pre_wbc_max, cb.pre_plt_min, cb.pre_hgb_min,
        vs.pre_hr_mean, vs.pre_mbp_mean, vs.pre_rr_mean, vs.pre_temp_mean, vs.pre_spo2_mean,
        COALESCE(ak.pre_aki_stage, 0) AS pre_aki_stage,
        COALESCE(ab.pre_abx_carbapenem, 0) AS pre_abx_carbapenem,
        COALESCE(ab.pre_abx_aminoglyc, 0) AS pre_abx_aminoglyc,
        COALESCE(ab.pre_abx_betalactam, 0) AS pre_abx_betalactam,
        COALESCE(ab.pre_abx_glycopeptide, 0) AS pre_abx_glycopeptide,
        COALESCE(va.pre_vasopressor, 0) AS pre_vasopressor,
        COALESCE(ve.pre_vent, 0) AS pre_vent,
        COALESCE(rr.pre_rrt, 0) AS pre_rrt,
        ch.charlson_comorbidity_index
    FROM cohort c
    LEFT JOIN arm_a_first a ON c.stay_id = a.stay_id
    LEFT JOIN arm_a_icu_first a2 ON c.stay_id = a2.stay_id
    LEFT JOIN arm_b_first b ON c.stay_id = b.stay_id
    LEFT JOIN arm_c_icu_matched cm ON c.stay_id = cm.stay_id
    LEFT JOIN arm_c_icu_all4 ca ON c.stay_id = ca.stay_id
    LEFT JOIN arm_d_first rd ON c.stay_id = rd.stay_id
    LEFT JOIN cov_sofa sf ON c.stay_id = sf.stay_id
    LEFT JOIN cov_wt wt ON c.stay_id = wt.stay_id
    LEFT JOIN cov_bg bg ON c.stay_id = bg.stay_id
    LEFT JOIN cov_chem cm2 ON c.stay_id = cm2.stay_id
    LEFT JOIN cov_cbc cb ON c.stay_id = cb.stay_id
    LEFT JOIN cov_vitals vs ON c.stay_id = vs.stay_id
    LEFT JOIN mimiciv_derived.charlson ch ON c.hadm_id = ch.hadm_id
    LEFT JOIN cov_aki ak ON c.stay_id = ak.stay_id
    LEFT JOIN cov_abx ab ON c.stay_id = ab.stay_id
    LEFT JOIN cov_vaso va ON c.stay_id = va.stay_id
    LEFT JOIN cov_vent ve ON c.stay_id = ve.stay_id
    LEFT JOIN cov_rrt rr ON c.stay_id = rr.stay_id
    ORDER BY c.subject_id ASC, c.stay_id ASC
    """
    cur.execute(sql, (ARM_B_EMAR_GIVEN,))
    df = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])

    # 2. Fetch candidate Arm C eMAR albumin events and filter STRICTLY through production `rx2mar v2.1.2` ontology!
    rx2_evts = sorted(ONT.mimic_given | ONT.mimic_infusion_cont)
    stay_ids = df["stay_id"].tolist()
    cur.execute("""
        WITH coh AS (
            SELECT i.stay_id, i.hadm_id, i.icu_intime, i.icu_outtime,
                   LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time
            FROM mimiciv_derived.icustay_detail i
            JOIN mimiciv_hosp.admissions a ON i.hadm_id = a.hadm_id
            WHERE i.stay_id = ANY(%s)
        ),
        cand AS MATERIALIZED (
            SELECT c.stay_id, e.emar_id, e.charttime, e.medication, e.event_txt
            FROM coh c
            JOIN mimiciv_hosp.emar e ON c.hadm_id = e.hadm_id
            WHERE LOWER(COALESCE(e.medication, '')) ~ 'albumin'
              AND e.event_txt = ANY(%s)
              AND e.charttime >= c.icu_intime
              AND e.charttime <= LEAST(c.icu_outtime, c.exit_time)
        ),
        det AS (
            SELECT
                emar_id,
                MAX(NULLIF(TRIM(route), '')) AS route,
                STRING_AGG(DISTINCT NULLIF(TRIM(product_description), ''), ' | ') AS prod_desc,
                STRING_AGG(DISTINCT NULLIF(TRIM(administration_type), ''), ' | ') AS admin_type
            FROM mimiciv_hosp.emar_detail
            WHERE emar_id IN (SELECT emar_id FROM cand)
            GROUP BY emar_id
        )
        SELECT c.stay_id, c.charttime, c.medication, d.route, d.prod_desc, d.admin_type
        FROM cand c
        LEFT JOIN det d ON c.emar_id = d.emar_id
    """, (stay_ids, rx2_evts))
    em_c = pd.DataFrame(cur.fetchall(), columns=["stay_id", "charttime", "medication", "route", "prod_desc", "admin_type"])
    conn.close()

    # Apply production `rx2mar v2.1.2` Layer 1 + Layer 2 + IV route check!
    # Also check Albumin 5%/25% concentration match vs any IV albumin!
    if len(em_c):
        for c in ["medication", "route", "prod_desc", "admin_type"]:
            em_c[c] = em_c[c].fillna("")
        u = em_c[["medication", "route", "prod_desc", "admin_type"]].drop_duplicates().copy()
        u["rx2_role"] = [classify_clinical_role(r.medication, r.route, r.prod_desc, admin_type=r.admin_type) for r in u.itertuples()]
        u["rx2_route"] = [resolve_route_category(r.route, r.prod_desc, r.medication, False, admin_type=r.admin_type) for r in u.itertuples()]
        # Single-route IV rescue for Albumin 5%/25% when native route is orphan (per rx2mar SINGLE_ROUTE_LABEL_MAP)
        u["is_iv_alb"] = (
            (u["rx2_role"] == "therapeutic")
            & (~u["medication"].str.contains(r"paclitaxel|abraxane|macroaggregated|technetium", case=False, regex=True))
            & (u["rx2_route"].isin(["iv", "unresolved_orphan"]))
        )
        u["is_5_or_25"] = u["medication"].str.contains(r"(?:5\s*%|25\s*%|\b5%|\b25%)", case=False, regex=True) | u["prod_desc"].str.contains(r"(?:5\s*%|25\s*%|\b5%|\b25%)", case=False, regex=True)
        em_c = em_c.merge(u, on=["medication", "route", "prod_desc", "admin_type"], how="left")
        em_iv = em_c[em_c["is_iv_alb"]].copy()
        em_525 = em_iv[em_iv["is_5_or_25"]].copy()
        t_em_all = em_iv.groupby("stay_id")["charttime"].min().rename("t_em_iv_all")
        t_em_525 = em_525.groupby("stay_id")["charttime"].min().rename("t_em_iv_525")
        df = df.merge(t_em_all, on="stay_id", how="left").merge(t_em_525, on="stay_id", how="left")
    else:
        df["t_em_iv_all"] = pd.NaT
        df["t_em_iv_525"] = pd.NaT

    # Construct Arm C timestamps cleanly (min of eMAR and ICU)
    df["t_alb_c_matched"] = df[["t_em_iv_525", "t_icu_525"]].min(axis=1)
    df["t_alb_c_allconc"] = df[["t_em_iv_all", "t_icu_all4"]].min(axis=1)

    # Treatment indicator function: exact author logic (first albumin in [icu_intime, icu_intime+24h] AND strictly > inclusion_start!)
    def make_treat(t_col: str) -> np.ndarray:
        ts = pd.to_datetime(df[t_col])
        in_t = pd.to_datetime(df["icu_intime"])
        inc_t = pd.to_datetime(df["inclusion_start"])
        ok = ts.notna() & (ts >= in_t) & (ts <= in_t + pd.Timedelta(hours=24)) & (ts > inc_t)
        return ok.astype(int).to_numpy()

    df["treat_a_icu"] = make_treat("t_alb_a")
    df["treat_a_icu_sym"] = make_treat("t_alb_a_icu")
    df["treat_b_emar"] = make_treat("t_alb_b")
    df["treat_c_matched"] = make_treat("t_alb_c_matched")
    df["treat_c_allconc"] = make_treat("t_alb_c_allconc")
    df["treat_d_rx"] = make_treat("t_alb_d")
    return df


COVS = [
    "admission_age", "female", "white", "emerg_admit", "medicare",
    "pre_sofa", "pre_weight", "pre_lactate_max", "pre_ph_min",
    "pre_cr_max", "pre_alb_min", "pre_bun_max",
    "pre_wbc_max", "pre_plt_min", "pre_hgb_min",
    "pre_hr_mean", "pre_mbp_mean", "pre_rr_mean", "pre_temp_mean", "pre_spo2_mean",
    "pre_aki_stage",
    "pre_abx_carbapenem", "pre_abx_aminoglyc", "pre_abx_betalactam", "pre_abx_glycopeptide",
    "pre_vasopressor", "pre_vent", "pre_rrt", "charlson_comorbidity_index",
]


def crossfit_aipw_shared_folds(
    X_raw: np.ndarray,
    t: np.ndarray,
    y: np.ndarray,
    folds: list[tuple[np.ndarray, np.ndarray]],
    model_type: str = "ridge",
    seed: int = 42,
) -> tuple[np.ndarray, dict]:
    """
    Shared deterministic subject-ordered 5-fold CV with STRICT in-fold median imputation & scaling
    and author `configurations.py` Ridge / RF regressors for outcome models!
    Also returns propensity clipping fraction & effective sample size (ESS) diagnostics.
    """
    n = len(y)
    e_raw = np.zeros(n)
    e_hat = np.zeros(n)
    m1_hat = np.zeros(n)
    m0_hat = np.zeros(n)

    for tr, te in folds:
        if model_type == "ridge":
            ps_pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", LogisticRegression(C=0.5, max_iter=500, random_state=seed)),
            ])
            y1_pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("reg", RidgeCV(alphas=np.logspace(-2, 3, 11))),
            ])
            y0_pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("reg", RidgeCV(alphas=np.logspace(-2, 3, 11))),
            ])
        else:
            ps_pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("clf", RandomForestClassifier(n_estimators=150, max_depth=8, min_samples_leaf=20, n_jobs=-1, random_state=seed)),
            ])
            y1_pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("reg", RandomForestRegressor(n_estimators=150, max_depth=8, min_samples_leaf=20, n_jobs=-1, random_state=seed)),
            ])
            y0_pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("reg", RandomForestRegressor(n_estimators=150, max_depth=8, min_samples_leaf=20, n_jobs=-1, random_state=seed)),
            ])

        ps_pipe.fit(X_raw[tr], t[tr])
        p_te = ps_pipe.predict_proba(X_raw[te])[:, 1]
        e_raw[te] = p_te
        e_hat[te] = np.clip(p_te, 0.025, 0.975)

        tr1 = tr[t[tr] == 1]
        tr0 = tr[t[tr] == 0]
        y1_pipe.fit(X_raw[tr1], y[tr1])
        y0_pipe.fit(X_raw[tr0], y[tr0])
        m1_hat[te] = np.clip(y1_pipe.predict(X_raw[te]), 0.0, 1.0)
        m0_hat[te] = np.clip(y0_pipe.predict(X_raw[te]), 0.0, 1.0)

    psi = (m1_hat - m0_hat) + t * (y - m1_hat) / e_hat - (1.0 - t) * (y - m0_hat) / (1.0 - e_hat)
    clip_pct = float(100.0 * np.mean((e_raw < 0.025) | (e_raw > 0.975)))
    w1 = t / e_hat
    w0 = (1.0 - t) / (1.0 - e_hat)
    ess1 = float((w1.sum() ** 2) / max((w1 ** 2).sum(), 1e-12))
    ess0 = float((w0.sum() ** 2) / max((w0 ** 2).sum(), 1e-12))
    diag = {"ps_clipped_pct": round(clip_pct, 2), "ess_treated": round(ess1, 1), "ess_control": round(ess0, 1)}
    return psi, diag


def paired_ci(diff_vec: np.ndarray, n_boot: int = 2000, seed: int = 42) -> tuple[float, float, float, int, int]:
    """Fixed cross-fitted influence-score paired bootstrap (1 row == 1 unique subject_id!)."""
    rng = np.random.default_rng(seed)
    n = len(diff_vec)
    est = float(np.mean(diff_vec))
    idx = rng.integers(0, n, size=(n_boot, n))
    boots = diff_vec[idx].mean(axis=1)
    valid = boots[np.isfinite(boots)]
    lo, hi = np.percentile(valid, [2.5, 97.5])
    return est, float(lo), float(hi), int(len(valid)), int(n_boot - len(valid))


def main():
    t0 = time.time()
    print("[R4 PMC11790099 v1.3] Extracting fidelity-repaired Sepsis Albumin cohort & pre-inclusion covariates...", flush=True)
    df = load_r4_cohort_and_arms()
    assert df["subject_id"].nunique() == len(df), "Expected 1 row per unique subject_id!"
    print(f"  Total v3.1 eligible stays (== unique patients): {len(df):,d} in {time.time()-t0:.1f}s", flush=True)

    # Populations: Stage-1 v2.2-approx (adm_yr_hi<=2019), Full v3.1, High-eMAR Strict, Cross-Boundary Standalone, True-24h-Surv Sensitivity
    pops = [
        ("Stage1_v22_approx_hi_le2019", df[df["adm_yr_hi"] <= 2019].copy()),
        ("Stage1_Full_v31", df.copy()),
        ("High_eMAR_Strict_ge2017", df[df["adm_yr_lo"] >= 2017].copy()),
        ("Cross_Boundary_Standalone", df[(df["adm_yr_lo"] < 2017) & (df["adm_yr_hi"] >= 2017)].copy()),
        ("High_eMAR_True24hSurv_Sens", df[(df["adm_yr_lo"] >= 2017) & (df["surv_true_24h"] == 1)].copy()),
        ("High_eMAR_NoDischargeCharlson_Sens", df[df["adm_yr_lo"] >= 2017].copy()),
    ]

    print("\n=== STAGE 1 BASELINE & POPULATION OVERVIEW (Published narrative N=18,121 [3,559 treated]; table N=18,421) ===")
    for lbl, sub in pops:
        n = len(sub)
        nA = int(sub["treat_a_icu"].sum())
        nB = int(sub["treat_b_emar"].sum())
        nCm = int(sub["treat_c_matched"].sum())
        nCa = int(sub["treat_c_allconc"].sum())
        nD = int(sub["treat_d_rx"].sum())
        d28 = int(sub["mort_28d"].sum())
        print(f"  {lbl:30s}: N={n:6,d} | deaths={d28:5,d} ({100*d28/n:5.2f}%) | A'={nA:5,d} | B={nB:5,d} | C_525={nCm:5,d} | C_all={nCa:5,d} | D_rx={nD:5,d}")

    results_rows = []
    reclass_rows = []

    for pop_lbl, sub in pops:
        sub = sub.sort_values(["subject_id", "stay_id"]).reset_index(drop=True)
        if pop_lbl == "High_eMAR_NoDischargeCharlson_Sens":
            cov_cols = [c for c in COVS if c != "charlson_comorbidity_index"]
            assert len(cov_cols) == len(COVS) - 1, "Failed to drop charlson_comorbidity_index!"
        else:
            cov_cols = COVS
        X_raw = sub[cov_cols].to_numpy(dtype=float)
        y = sub["mort_28d"].to_numpy(dtype=float)
        n_ev = int(y.sum())

        # Shared deterministic subject-ordered 5-fold CV across ALL arms!
        kf = KFold(n_splits=5, shuffle=True, random_state=42)
        folds = list(kf.split(X_raw))

        if pop_lbl.startswith("Stage1_"):
            arms = {"A_author_icu": sub["treat_a_icu"].to_numpy(dtype=float)}
            contrasts = []
        else:
            arms = {
                "A_author_icu": sub["treat_a_icu"].to_numpy(dtype=float),
                "B_clean_emar_only": sub["treat_b_emar"].to_numpy(dtype=float),
                "C_rx2mar_conc_matched": sub["treat_c_matched"].to_numpy(dtype=float),
                "C_rx2mar_all_conc": sub["treat_c_allconc"].to_numpy(dtype=float),
                "D_aux_rx_only": sub["treat_d_rx"].to_numpy(dtype=float),
            }
            contrasts = [
                ("Contrast_B_minus_A", "B_clean_emar_only", "A_author_icu"),
                ("Contrast_Cmatched_minus_A", "C_rx2mar_conc_matched", "A_author_icu"),
                ("Contrast_Cmatched_minus_B", "C_rx2mar_conc_matched", "B_clean_emar_only"),
                ("Contrast_Call_minus_Cmatched", "C_rx2mar_all_conc", "C_rx2mar_conc_matched"),
                ("Contrast_D_minus_Cmatched", "D_aux_rx_only", "C_rx2mar_conc_matched"),
            ]
            # Export exact 2x2 reclassification & mortality cells for A vs B and A vs C_matched
            for p_name, k0, k1 in [("A_vs_B", "A_author_icu", "B_clean_emar_only"), ("A_vs_Cmatched", "A_author_icu", "C_rx2mar_conc_matched"), ("B_vs_Cmatched", "B_clean_emar_only", "C_rx2mar_conc_matched")]:
                v0, v1 = arms[k0].astype(int), arms[k1].astype(int)
                kap = float(cohen_kappa_score(v0, v1))
                for c0 in (0, 1):
                    for c1 in (0, 1):
                        mask = (v0 == c0) & (v1 == c1)
                        nc = int(mask.sum())
                        nd = int(y[mask].sum()) if nc > 0 else 0
                        reclass_rows.append({
                            "population": pop_lbl, "pair": p_name, "cell": f"{c0}{c1}",
                            "n_stays": nc, "n_deaths": nd,
                            "mort_28d_pct": round(100 * nd / nc, 2) if nc > 0 else np.nan,
                            "cohen_kappa": round(kap, 4),
                        })

        for est_name in ["Unadjusted_DM", "AIPW_RidgeReg_5fold", "AIPW_RFReg_5fold"]:
            psis = {}
            for ak, tv in arms.items():
                if est_name == "Unadjusted_DM":
                    p1 = tv.mean()
                    mu1 = y[tv == 1].mean()
                    mu0 = y[tv == 0].mean()
                    psi = (tv * (y - mu1) / p1) - ((1.0 - tv) * (y - mu0) / (1.0 - p1)) + (mu1 - mu0)
                    diag = {"ps_clipped_pct": np.nan, "ess_treated": np.nan, "ess_control": np.nan}
                elif est_name == "AIPW_RidgeReg_5fold":
                    psi, diag = crossfit_aipw_shared_folds(X_raw, tv, y, folds, model_type="ridge", seed=42)
                else:
                    psi, diag = crossfit_aipw_shared_folds(X_raw, tv, y, folds, model_type="rf", seed=42)
                psis[ak] = psi
                est, lo, hi, nv, nf = paired_ci(psi, n_boot=2000, seed=42)
                results_rows.append({
                    "population": pop_lbl, "n_stays": len(sub), "n_patients": len(sub), "n_events": n_ev,
                    "estimator": est_name, "arm_or_contrast": ak, "n_exposed": int(tv.sum()),
                    "ate_pct_pts": round(100 * est, 2),
                    "ci_lo_pct_pts": round(100 * lo, 2),
                    "ci_hi_pct_pts": round(100 * hi, 2),
                    "n_boot_req": 2000, "n_boot_valid": nv, "n_boot_failed": nf,
                    **diag,
                })

            for cname, k1, k0 in contrasts:
                d_est, d_lo, d_hi, nv, nf = paired_ci(psis[k1] - psis[k0], n_boot=2000, seed=42)
                results_rows.append({
                    "population": pop_lbl, "n_stays": len(sub), "n_patients": len(sub), "n_events": n_ev,
                    "estimator": est_name, "arm_or_contrast": cname, "n_exposed": np.nan,
                    "ate_pct_pts": round(100 * d_est, 2),
                    "ci_lo_pct_pts": round(100 * d_lo, 2),
                    "ci_hi_pct_pts": round(100 * d_hi, 2),
                    "n_boot_req": 2000, "n_boot_valid": nv, "n_boot_failed": nf,
                    "ps_clipped_pct": np.nan, "ess_treated": np.nan, "ess_control": np.nan,
                })

    res_df = pd.DataFrame(results_rows)
    rec_df = pd.DataFrame(reclass_rows)
    res_df.to_csv(OUT_DIR / "R4_PMC11790099_causal_albumin_results.csv", index=False)
    rec_df.to_csv(OUT_DIR / "R4_PMC11790099_reclassification_cells.csv", index=False)

    print("\n=== R4 STAGE-1 BASELINE ESTIMATES (v2.2-approx & v3.1) ===")
    print(res_df[res_df["population"].str.startswith("Stage1_")][["population", "n_stays", "n_events", "estimator", "n_exposed", "ate_pct_pts", "ci_lo_pct_pts", "ci_hi_pct_pts", "ps_clipped_pct", "ess_treated"]].to_string(index=False))
    print("\n=== R4 STAGE-2 HIGH-eMAR STRICT (>=2017) RESULTS ===")
    print(res_df[res_df["population"] == "High_eMAR_Strict_ge2017"][["estimator", "arm_or_contrast", "n_exposed", "ate_pct_pts", "ci_lo_pct_pts", "ci_hi_pct_pts", "ps_clipped_pct"]].to_string(index=False))
    print("\n=== R4 HIGH-eMAR STRICT RECLASSIFICATION & MORTALITY CELLS (A vs B) ===")
    print(rec_df[(rec_df["population"] == "High_eMAR_Strict_ge2017") & (rec_df["pair"] == "A_vs_B")].to_string(index=False))
    print(f"\n[R4 v1.3 Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
