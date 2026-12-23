"""
Pillar 5 — Post-Execution Fidelity-Corrected Reconstructed-ICD Reanalysis of R5 (`PMC11167871`,
BMC Infectious Diseases 2024, simpleseasalt/sepsis_P2Y12, commit 361c6613bfbea41fe4b9f4fe3d48e5f9cf1f380b).
Title: "Association between P2Y12 inhibitors and clinical outcomes in patients with sepsis-3:
        a retrospective cohort study based on MIMIC-IV"

Epistemic Classification (Protocol v1.3 P0-06):
  Because the author's original `1_data_extraction.R` selects comorbidities/outcomes via physical row
  indices (`slice(...)`) of MIMIC-IV v2.2 `d_icd_diagnoses` (which maps to unrelated codes in v3.1),
  contains a malformed pipe at L354 (`% >%`), and reports an internal funnel arithmetic jump at L570-574
  (9,132 -> 0 -> -4 -> 8,389), this script is transparently classified as a **reconstructed-ICD reanalysis**
  (NOT an exact replication of the original matched treatment effect).

Protocol v1.3 P0/P1 Fidelity Repairs Applied:
  1. P0-01: Exact frozen ledger Commit SHA (`361c6613bfbea41fe4b9f4fe3d48e5f9cf1f380b`).
  2. P0-03: Arm C imports production `DrugOntologyV2` & `classify_clinical_role` (`src/rx2mar/ontology.py`),
     excluding `Documented in O.R. Holding` and Layer-1 `blinded_study_drug` (`INV-ClopidogreL`, `/Placebo`).
  3. P0-06: Fixes PostgreSQL skin-infection regex (`~ '^L0[0-8]'` instead of broken `LIKE 'L0[0-8]%'`);
     fixes `C24` 2-stay membership bug (excludes `p2y12_sum == 2` from C24 contrast rather than coercing to 0);
     uses patient-cluster bootstrap (`B=1,000`) with explicit `n_boot_req / n_boot_valid / n_boot_failed` logging
     and patient-cluster SEs in Analysis A; reports BOTH author verbatim in-hospital `deathtime` (`status_30`)
     AND 30-day all-cause `dod` (`status_30_dod`) mortality; adds temporally valid `<= 24h` landmark exposure
     sensitivity (guarding against immortal-time bias) and standalone Cross-Boundary sensitivity (`lo < 2017 <= hi`)!
"""
from __future__ import annotations
import os

import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
from scipy.optimize import linear_sum_assignment
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import cohen_kappa_score
from sklearn.preprocessing import StandardScaler
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role
from rx2mar.outcomes import _fast_logit_irls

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
RX2MAR_EMAR_GIVEN = sorted(ONT.mimic_given | ONT.mimic_infusion_cont)


def load_r5_base_and_arms() -> pd.DataFrame:
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '512MB';")

    sql = """
    WITH sepsis_base AS (
        SELECT DISTINCT ON (s.subject_id, i.hadm_id, s.stay_id)
            s.subject_id, i.hadm_id, s.stay_id, s.sofa_time,
            i.icu_intime, i.icu_outtime, i.los_icu, i.los_hospital,
            i.admission_age, i.gender, i.race, i.first_icu_stay, i.dod,
            a.admittime, a.dischtime, a.deathtime,
            p.anchor_year, p.anchor_year_group,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi,
            LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time
        FROM mimiciv_derived.sepsis3 s
        JOIN mimiciv_derived.icustay_detail i ON s.stay_id = i.stay_id
        JOIN mimiciv_hosp.admissions a ON i.hadm_id = a.hadm_id
        JOIN mimiciv_hosp.patients p ON s.subject_id = p.subject_id
        WHERE s.sepsis3 = TRUE
        ORDER BY s.subject_id, i.hadm_id, s.stay_id
    ),
    -- Arm A': Author verbatim case-sensitive `hosp.prescriptions` (`stoptime >= icu_intime AND stoptime > starttime`)
    arm_a_drugs AS (
        SELECT
            sb.stay_id,
            MAX(CASE WHEN pr.drug LIKE '%%Aspirin%%' THEN 1 ELSE 0 END) AS a_asp,
            MAX(CASE WHEN pr.drug LIKE '%%Clopidogrel%%' THEN 1 ELSE 0 END) AS a_clop,
            MAX(CASE WHEN pr.drug LIKE '%%TiCAGRELOR%%' THEN 1 ELSE 0 END) AS a_tica,
            MAX(CASE WHEN pr.drug LIKE '%%Prasugrel%%' THEN 1 ELSE 0 END) AS a_pras,
            MAX(CASE WHEN pr.drug LIKE '%%cangrelor%%' THEN 1 ELSE 0 END) AS a_cang,
            -- Temporally valid <=24h landmark sensitivity (active/started <= icu_intime + 24h)
            MAX(CASE WHEN pr.starttime <= sb.icu_intime + INTERVAL '24 HOUR' AND pr.drug LIKE '%%Aspirin%%' THEN 1 ELSE 0 END) AS a_lm24_asp,
            MAX(CASE WHEN pr.starttime <= sb.icu_intime + INTERVAL '24 HOUR' AND (pr.drug LIKE '%%Clopidogrel%%' OR pr.drug LIKE '%%TiCAGRELOR%%' OR pr.drug LIKE '%%Prasugrel%%' OR pr.drug LIKE '%%cangrelor%%') THEN 1 ELSE 0 END) AS a_lm24_p2y12
        FROM sepsis_base sb
        JOIN mimiciv_hosp.prescriptions pr ON sb.hadm_id = pr.hadm_id
        WHERE pr.stoptime >= sb.icu_intime
          AND pr.stoptime > pr.starttime
          AND (
              pr.drug LIKE '%%Aspirin%%' OR pr.drug LIKE '%%Clopidogrel%%'
              OR pr.drug LIKE '%%TiCAGRELOR%%' OR pr.drug LIKE '%%Prasugrel%%'
              OR pr.drug LIKE '%%cangrelor%%'
          )
        GROUP BY sb.stay_id
    ),
    -- Arm B: Independent clean `hosp.emar` ONLY (10-action whitelist, charttime >= icu_intime, NO rx2mar import)
    arm_b_drugs AS (
        SELECT
            sb.stay_id,
            MAX(CASE WHEN LOWER(e.medication) ~ 'aspirin' THEN 1 ELSE 0 END) AS b_asp,
            MAX(CASE WHEN LOWER(e.medication) ~ 'clopidogrel' THEN 1 ELSE 0 END) AS b_clop,
            MAX(CASE WHEN LOWER(e.medication) ~ 'ticagrelor' THEN 1 ELSE 0 END) AS b_tica,
            MAX(CASE WHEN LOWER(e.medication) ~ 'prasugrel' THEN 1 ELSE 0 END) AS b_pras,
            MAX(CASE WHEN LOWER(e.medication) ~ 'cangrelor' THEN 1 ELSE 0 END) AS b_cang
        FROM sepsis_base sb
        JOIN mimiciv_hosp.emar e ON sb.hadm_id = e.hadm_id
        WHERE e.event_txt = ANY(%s)
          AND e.charttime >= sb.icu_intime
          AND LOWER(COALESCE(e.medication, '')) ~ '(aspirin|clopidogrel|ticagrelor|prasugrel|cangrelor)'
        GROUP BY sb.stay_id
    ),
    -- Candidate Arm C rows (filtered in Python via production `rx2mar v2.1.2` `classify_clinical_role`!)
    arm_c_raw AS (
        SELECT
            sb.stay_id,
            e.medication,
            (e.charttime >= sb.icu_intime) AS ge_icu,
            (e.charttime >= sb.icu_intime AND e.charttime <= sb.icu_intime + INTERVAL '24 HOUR') AS in_lm24
        FROM sepsis_base sb
        JOIN mimiciv_hosp.emar e ON sb.hadm_id = e.hadm_id
        WHERE e.event_txt = ANY(%s)
          AND e.charttime >= sb.icu_intime - INTERVAL '24 HOUR'
          AND e.charttime <= sb.exit_time
          AND LOWER(COALESCE(e.medication, '')) ~ '(aspirin|clopidogrel|ticagrelor|prasugrel|cangrelor)'
    ),
    arm_c_clean_meds AS (
        SELECT DISTINCT medication FROM arm_c_raw
    ),
    cand_pre AS (
        SELECT DISTINCT stay_id FROM arm_a_drugs WHERE a_asp = 1
        UNION
        SELECT DISTINCT stay_id FROM arm_b_drugs WHERE b_asp = 1
        UNION
        SELECT DISTINCT stay_id FROM arm_c_raw WHERE LOWER(medication) ~ 'aspirin'
    ),
    cand AS MATERIALIZED (
        SELECT
            sb.*,
            COALESCE(a.a_asp, 0) AS a_asp,
            COALESCE(a.a_clop, 0) AS a_clop, COALESCE(a.a_tica, 0) AS a_tica,
            COALESCE(a.a_pras, 0) AS a_pras, COALESCE(a.a_cang, 0) AS a_cang,
            COALESCE(a.a_lm24_asp, 0) AS a_lm24_asp, COALESCE(a.a_lm24_p2y12, 0) AS a_lm24_p2y12,
            COALESCE(b.b_asp, 0) AS b_asp,
            COALESCE(b.b_clop, 0) AS b_clop, COALESCE(b.b_tica, 0) AS b_tica,
            COALESCE(b.b_pras, 0) AS b_pras, COALESCE(b.b_cang, 0) AS b_cang
        FROM sepsis_base sb
        JOIN cand_pre cp ON sb.stay_id = cp.stay_id
        LEFT JOIN arm_a_drugs a ON sb.stay_id = a.stay_id
        LEFT JOIN arm_b_drugs b ON sb.stay_id = b.stay_id
    ),
    cov_sofa AS (
        SELECT sf.stay_id, MAX(sf.sofa_24hours) AS sofa_max
        FROM mimiciv_derived.sofa sf
        JOIN cand ON sf.stay_id = cand.stay_id
        GROUP BY sf.stay_id
    ),
    cov_concom AS (
        SELECT
            cand.stay_id,
            MAX(CASE WHEN pr.drug LIKE '%%Heparin%%' AND pr.drug NOT LIKE '%%Flush%%' AND pr.stoptime >= cand.icu_intime AND pr.stoptime > pr.starttime
                     THEN GREATEST(0, EXTRACT(EPOCH FROM (pr.stoptime - pr.starttime))/86400.0) ELSE 0 END) AS dur_heparin,
            MAX(CASE WHEN LOWER(pr.drug) ~ '(warfarin|apixaban|rivaroxaban|edoxaban|dabigatran)' THEN 1 ELSE 0 END) AS anticoagulants,
            MAX(CASE WHEN LOWER(pr.drug) ~ '(atorvastatin|fluvastatin|lovastatin|pravastatin|rosuvastatin|simvastatin)' THEN 1 ELSE 0 END) AS statin,
            MAX(CASE WHEN LOWER(pr.drug) ~ '(mycophenolate|tacrolimus|cyclosporine|leflunomide|hydroxychloroquine)' THEN 1 ELSE 0 END) AS immunomodulator
        FROM cand
        LEFT JOIN mimiciv_hosp.prescriptions pr ON cand.hadm_id = pr.hadm_id
        GROUP BY cand.stay_id
    ),
    cov_vent AS (
        SELECT DISTINCT v.stay_id, 1 AS ventilation
        FROM mimiciv_derived.ventilation v
        JOIN cand ON v.stay_id = cand.stay_id
        WHERE v.ventilation_status = 'InvasiveVent'
    ),
    cov_crrt AS (
        SELECT DISTINCT r.stay_id, 1 AS crrt
        FROM mimiciv_derived.crrt r
        JOIN cand ON r.stay_id = cand.stay_id
    ),
    cov_coag AS (
        SELECT DISTINCT ON (co.hadm_id) co.hadm_id, co.inr, co.pt
        FROM mimiciv_derived.coagulation co
        JOIN (SELECT DISTINCT hadm_id FROM cand) ch ON co.hadm_id = ch.hadm_id
        ORDER BY co.hadm_id, co.charttime ASC
    ),
    dx_tagged AS (
        SELECT
            d.hadm_id, d.seq_num, TRIM(d.icd_code) AS code, d.icd_version,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) LIKE '250%%') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^E1[0-4]') THEN 1 ELSE 0 END AS is_dm,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^40[1-5]') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^I1[0-5]') THEN 1 ELSE 0 END AS is_htn,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(1[4-9]|2[0-3])') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(C|D[0-4])') THEN 1 ELSE 0 END AS is_neo,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(491|492|496)') OR (d.icd_version=10 AND TRIM(d.icd_code) LIKE 'J44%%') THEN 1 ELSE 0 END AS is_copd,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) IN ('V4581','V4582')) OR (d.icd_version=10 AND TRIM(d.icd_code) IN ('Z951','Z955','Z9861')) THEN 1 ELSE 0 END AS is_cas,
            CASE WHEN TRIM(d.icd_code) IN ('V1251','V1253','V1254','V1255','V171','Z8671','Z86711','Z86718','Z8673','Z8674') THEN 1 ELSE 0 END AS is_thromb_hx,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) IN ('3051','V1582')) OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(F17|Z87891)') THEN 1 ELSE 0 END AS is_smoke,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(303|3050)') OR (d.icd_version=10 AND TRIM(d.icd_code) LIKE 'F10%%') THEN 1 ELSE 0 END AS is_alc,
            CASE WHEN (d.icd_version=9 AND (TRIM(d.icd_code) IN ('4560','45620','5780','5781','5789') OR TRIM(d.icd_code) ~ '^53[1-4][0246]'))
                   OR (d.icd_version=10 AND (TRIM(d.icd_code) IN ('I8501','I8511','K920','K921','K922') OR TRIM(d.icd_code) ~ '^K2[5-8][0246]')) THEN 1 ELSE 0 END AS is_gi,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^43[0-2]') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^I6[0-2]') THEN 1 ELSE 0 END AS is_ich,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(4151|4534|4538|4539)') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(I26|I824|I826|I829)') THEN 1 ELSE 0 END AS is_vte,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^43[34][0-9]1') OR (d.icd_version=10 AND TRIM(d.icd_code) LIKE 'I63%%') THEN 1 ELSE 0 END AS is_ci,
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(410|4111)') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(I200|I21|I22)') THEN 1 ELSE 0 END AS is_acs,
            -- P0-06 FIXED: PostgreSQL regex `~ '^L0[0-8]'` (replaces broken `LIKE 'L0[0-8]%%'`)!
            CASE WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(48[0-6]|507)') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(J1[2-8]|J69)') THEN 'Respiratory'
                 WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(590|5990)') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(N10|N390)') THEN 'Genitourinary'
                 WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(038|7907|99591|99592)') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(A40|A41|R652)') THEN 'Bloodstream'
                 WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^(00[1-9]|567|574|575|576)') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^(A0[0-9]|K65|K80|K81)') THEN 'Abdomen_GI'
                 WHEN (d.icd_version=9 AND TRIM(d.icd_code) ~ '^68[0-6]') OR (d.icd_version=10 AND TRIM(d.icd_code) ~ '^L0[0-8]') THEN 'Skin'
                 ELSE NULL END AS inf_site
        FROM mimiciv_hosp.diagnoses_icd d
        JOIN (SELECT DISTINCT hadm_id FROM cand) ch ON d.hadm_id = ch.hadm_id
    ),
    cov_dx AS (
        SELECT
            hadm_id, 1 AS has_dx,
            MAX(is_dm) AS co_diabetes, MAX(is_htn) AS co_hypertension, MAX(is_neo) AS co_neoplasm,
            MAX(is_copd) AS co_copd, MAX(is_cas) AS co_cas, MAX(is_thromb_hx) AS co_thromb_hx,
            MAX(is_smoke) AS co_smoke, MAX(is_alc) AS co_alc,
            MAX(CASE WHEN is_gi=1 AND seq_num >= 3 THEN 1 ELSE 0 END) AS outcome_gi,
            MAX(CASE WHEN is_ich=1 AND seq_num >= 3 THEN 1 ELSE 0 END) AS outcome_ich,
            MAX(CASE WHEN is_vte=1 AND seq_num >= 3 THEN 1 ELSE 0 END) AS outcome_vte,
            MAX(CASE WHEN is_ci=1 AND seq_num >= 3 THEN 1 ELSE 0 END) AS outcome_ci,
            MAX(CASE WHEN is_acs=1 AND seq_num > 7 THEN 1 ELSE 0 END) AS outcome_acs
        FROM dx_tagged
        GROUP BY hadm_id
    ),
    cov_inf AS (
        SELECT DISTINCT ON (hadm_id) hadm_id, inf_site
        FROM dx_tagged WHERE inf_site IS NOT NULL
        ORDER BY hadm_id, seq_num ASC
    )
    SELECT
        c.*,
        COALESCE(sf.sofa_max, 0) AS sofa,
        COALESCE(cc.dur_heparin, 0) AS dur_heparin,
        COALESCE(cc.anticoagulants, 0) AS anticoagulants,
        COALESCE(cc.statin, 0) AS statin,
        COALESCE(cc.immunomodulator, 0) AS immunomodulator,
        wt.weight, ht.height,
        COALESCE(ve.ventilation, 0) AS ventilation,
        COALESCE(cr.crrt, 0) AS crrt,
        cg.inr, cg.pt,
        COALESCE(dx.has_dx, 0) AS has_dx,
        COALESCE(dx.co_diabetes, 0) AS co_diabetes, COALESCE(dx.co_hypertension, 0) AS co_hypertension,
        COALESCE(dx.co_neoplasm, 0) AS co_neoplasm, COALESCE(dx.co_copd, 0) AS co_copd,
        COALESCE(dx.co_cas, 0) AS co_cas, COALESCE(dx.co_thromb_hx, 0) AS co_thromb_hx,
        COALESCE(dx.co_smoke, 0) AS co_smoke, COALESCE(dx.co_alc, 0) AS co_alc,
        COALESCE(dx.outcome_gi, 0) AS outcome_gi, COALESCE(dx.outcome_ich, 0) AS outcome_ich,
        COALESCE(dx.outcome_vte, 0) AS outcome_vte, COALESCE(dx.outcome_ci, 0) AS outcome_ci,
        COALESCE(dx.outcome_acs, 0) AS outcome_acs,
        COALESCE(inf.inf_site, 'Other') AS infect_location
    FROM cand c
    LEFT JOIN cov_sofa sf ON c.stay_id = sf.stay_id
    LEFT JOIN cov_concom cc ON c.stay_id = cc.stay_id
    LEFT JOIN mimiciv_derived.first_day_weight wt ON c.stay_id = wt.stay_id
    LEFT JOIN mimiciv_derived.first_day_height ht ON c.stay_id = ht.stay_id
    LEFT JOIN cov_vent ve ON c.stay_id = ve.stay_id
    LEFT JOIN cov_crrt cr ON c.stay_id = cr.stay_id
    LEFT JOIN cov_coag cg ON c.hadm_id = cg.hadm_id
    LEFT JOIN cov_dx dx ON c.hadm_id = dx.hadm_id
    LEFT JOIN cov_inf inf ON c.hadm_id = inf.hadm_id
    ORDER BY c.subject_id ASC, c.stay_id ASC
    """
    cur.execute(sql, (ARM_B_EMAR_GIVEN, RX2MAR_EMAR_GIVEN))
    df = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])

    # Now pull Arm C raw antiplatelet eMAR rows for candidate stays and filter via production `rx2mar v2.1.2` `classify_clinical_role`!
    stay_ids = df["stay_id"].tolist()
    cur.execute("""
        WITH coh AS (
            SELECT i.stay_id, i.hadm_id, i.icu_intime,
                   LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time
            FROM mimiciv_derived.icustay_detail i
            JOIN mimiciv_hosp.admissions a ON i.hadm_id = a.hadm_id
            WHERE i.stay_id = ANY(%s)
        )
        SELECT DISTINCT
            c.stay_id, e.medication,
            (e.charttime >= c.icu_intime) AS ge_icu,
            (e.charttime >= c.icu_intime AND e.charttime <= c.icu_intime + INTERVAL '24 HOUR') AS in_lm24
        FROM coh c
        JOIN mimiciv_hosp.emar e ON c.hadm_id = e.hadm_id
        WHERE e.event_txt = ANY(%s)
          AND e.charttime >= c.icu_intime - INTERVAL '24 HOUR'
          AND e.charttime <= c.exit_time
          AND LOWER(COALESCE(e.medication, '')) ~ '(aspirin|clopidogrel|ticagrelor|prasugrel|cangrelor)'
    """, (stay_ids, RX2MAR_EMAR_GIVEN))
    emc = pd.DataFrame(cur.fetchall(), columns=["stay_id", "medication", "ge_icu", "in_lm24"])
    conn.close()

    # Apply production `rx2mar v2.1.2` Layer-1 guard (`blinded_study_drug` & `flush_circuit`)!
    u_meds = pd.DataFrame({"medication": emc["medication"].dropna().unique()})
    u_meds["rx2_role"] = [classify_clinical_role(m) for m in u_meds["medication"]]
    dropped_study = u_meds[u_meds["rx2_role"] != "therapeutic"]["medication"].tolist()
    print(f"  rx2mar v2.1.2 Layer-1 excluded Arm C non-therapeutic/study strings ({len(dropped_study)}): {dropped_study[:8]}", flush=True)
    emc = emc.merge(u_meds, on="medication", how="left")
    emc = emc[emc["rx2_role"] == "therapeutic"].copy()
    low = emc["medication"].str.lower()
    emc["is_asp"] = low.str.contains("aspirin").astype(int)
    emc["is_clop"] = low.str.contains("clopidogrel").astype(int)
    emc["is_tica"] = low.str.contains("ticagrelor").astype(int)
    emc["is_pras"] = low.str.contains("prasugrel").astype(int)
    emc["is_cang"] = low.str.contains("cangrelor").astype(int)
    emc["is_any_p2y12"] = ((emc["is_clop"] + emc["is_tica"] + emc["is_pras"] + emc["is_cang"]) > 0).astype(int)

    g_c = emc[emc["ge_icu"]].groupby("stay_id")[["is_asp", "is_clop", "is_tica", "is_pras", "is_cang"]].max()
    g_c.columns = ["c_asp", "c_clop", "c_tica", "c_pras", "c_cang"]
    g_c24 = emc.groupby("stay_id")[["is_asp", "is_clop", "is_tica", "is_pras", "is_cang"]].max()
    g_c24.columns = ["c24_asp", "c24_clop", "c24_tica", "c24_pras", "c24_cang"]
    g_clm = emc[emc["in_lm24"]].groupby("stay_id")[["is_asp", "is_any_p2y12"]].max()
    g_clm.columns = ["c_lm24_asp", "c_lm24_p2y12"]

    df = df.merge(g_c, on="stay_id", how="left").merge(g_c24, on="stay_id", how="left").merge(g_clm, on="stay_id", how="left")
    for col in ["c_asp", "c_clop", "c_tica", "c_pras", "c_cang", "c24_asp", "c24_clop", "c24_tica", "c24_pras", "c24_cang", "c_lm24_asp", "c_lm24_p2y12"]:
        df[col] = df[col].fillna(0).astype(int)
    return df


def prepare_features(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d["female"] = (d["gender"] == "F").astype(float)
    r = d["race"].fillna("").str.upper()
    d["race_black"] = r.str.contains("BLACK").astype(float)
    d["race_asian"] = r.str.contains("ASIAN").astype(float)
    d["race_hisp"] = r.str.contains("HISPANIC").astype(float)
    d["race_other"] = (~(r.str.contains("WHITE") | r.str.contains("BLACK") | r.str.contains("ASIAN") | r.str.contains("HISPANIC"))).astype(float)
    d["inf_resp"] = (d["infect_location"] == "Respiratory").astype(float)
    d["inf_gu"] = (d["infect_location"] == "Genitourinary").astype(float)
    d["inf_bsi"] = (d["infect_location"] == "Bloodstream").astype(float)
    d["inf_abd"] = (d["infect_location"] == "Abdomen_GI").astype(float)
    d["inf_skin"] = (d["infect_location"] == "Skin").astype(float)

    # 1. Author verbatim survival (`deathtime - sofa_time` in days, in-hospital 30d mortality)
    surv_days = (pd.to_datetime(d["deathtime"]) - pd.to_datetime(d["sofa_time"])).dt.total_seconds() / 86400.0
    d["surv_30"] = np.where(surv_days.isna() | (surv_days >= 30.0), 30.0, np.maximum(surv_days, 0.01))
    d["status_30"] = np.where(surv_days.isna() | (surv_days >= 30.0), 0, 1).astype(int)

    # 2. All-cause 30-day mortality (`dod - sofa_time`, sensitivity check capturing post-discharge deaths!)
    dod_days = (pd.to_datetime(d["dod"]) - pd.to_datetime(d["sofa_time"])).dt.total_seconds() / 86400.0
    d["surv_30_dod"] = np.where(dod_days.isna() | (dod_days >= 30.0), 30.0, np.maximum(dod_days, 0.01))
    d["status_30_dod"] = np.where(dod_days.isna() | (dod_days >= 30.0), 0, 1).astype(int)

    # 3. Landmark 24h survival indicator (survived past icu_intime + 24h for immortal-time sensitivity)
    d_from_icu = (pd.to_datetime(d["deathtime"]) - pd.to_datetime(d["icu_intime"])).dt.total_seconds() / 3600.0
    d["surv_past_24h"] = (d_from_icu.isna() | (d_from_icu > 24.0)).astype(int)

    for c in ["admission_age", "weight", "height", "sofa", "dur_heparin", "inr", "pt"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
        med = d[c].median()
        d[c] = d[c].fillna(0.0 if np.isnan(med) else med)
    return d


COV_COLS = [
    "admission_age", "female", "race_black", "race_asian", "race_hisp", "race_other",
    "weight", "height", "co_smoke", "co_alc", "sofa",
    "inf_resp", "inf_gu", "inf_bsi", "inf_abd", "inf_skin",
    "immunomodulator", "co_hypertension", "co_diabetes", "co_neoplasm", "co_copd",
    "co_cas", "co_thromb_hx", "dur_heparin", "anticoagulants", "statin",
    "ventilation", "crrt", "inr", "pt",
]


def _fast_gcomp_rd(X_std: np.ndarray, t: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    n = len(y)
    des = np.column_stack([np.ones(n), t, X_std])
    beta, _, ok = _fast_logit_irls(y.astype(float), des, ridge=1e-2)
    if not ok or not np.all(np.isfinite(beta)):
        return np.nan, np.nan
    base = des[:, 0] * beta[0] + des[:, 2:] @ beta[2:]
    p1 = 1.0 / (1.0 + np.exp(-np.clip(base + beta[1], -25.0, 25.0)))
    p0 = 1.0 / (1.0 + np.exp(-np.clip(base, -25.0, 25.0)))
    return float(np.mean(p1 - p0)) * 100.0, float(np.exp(beta[1]))


_R5_SE_STATE = {}


def _init_r5_se_worker(state: dict) -> None:
    global _R5_SE_STATE
    _R5_SE_STATE = state


def _r5_se_one(idx: np.ndarray) -> tuple[float, float] | None:
    st = _R5_SE_STATE
    X_b = st["X_full"][idx]
    keep = np.std(X_b[:, 1:], axis=0) > 1e-8
    Xf = np.column_stack([X_b[:, 0], X_b[:, 1:][:, keep]])
    try:
        v_dt = float(PHReg(st["s_dt"][idx], Xf, status=st["st_dt"][idx], ties="efron").fit(disp=False, maxiter=40).params[0])
        v_dod = float(PHReg(st["s_dod"][idx], Xf, status=st["st_dod"][idx], ties="efron").fit(disp=False, maxiter=40).params[0])
        if np.isfinite(v_dt) and np.isfinite(v_dod) and abs(v_dt) < 6.0 and abs(v_dod) < 6.0:
            return v_dt, v_dod
    except Exception:
        pass
    return None


def fit_cox_and_gcomp_clustered(sub: pd.DataFrame, treat_col: str, n_boot_se: int = 200) -> dict:
    """Multivariable Cox PH (both deathtime & dod) with 12-core patient-cluster bootstrap SEs + G-comp adjusted RDs."""
    X_raw = sub[COV_COLS].astype(float).to_numpy()
    sd0 = np.std(X_raw, axis=0)
    keep0 = sd0 > 1e-8
    X_std = np.clip((X_raw[:, keep0] - np.mean(X_raw[:, keep0], axis=0)) / sd0[keep0], -8.0, 8.0)
    t = sub[treat_col].astype(float).to_numpy()
    X_full = np.column_stack([t, X_std])

    s_dt = sub["surv_30"].to_numpy(dtype=float)
    st_dt = sub["status_30"].to_numpy(dtype=int)
    s_dod = sub["surv_30_dod"].to_numpy(dtype=float)
    st_dod = sub["status_30_dod"].to_numpy(dtype=int)

    lhr_dt = float(PHReg(s_dt, X_full, status=st_dt, ties="efron").fit(disp=False, maxiter=50).params[0])
    lhr_dod = float(PHReg(s_dod, X_full, status=st_dod, ties="efron").fit(disp=False, maxiter=50).params[0])

    # Patient-cluster bootstrap SE for Analysis A (12-core parallelized, handles repeated subjects cleanly!)
    rng = np.random.default_rng(42)
    sgrp = sub.reset_index(drop=True).groupby("subject_id").indices
    s_list = [sgrp[s] for s in sorted(sgrp.keys())]
    n_s = len(s_list)
    all_idx = [np.concatenate([s_list[i] for i in rng.integers(0, n_s, size=n_s)]) for _ in range(n_boot_se)]
    se_state = {"X_full": X_full, "s_dt": s_dt, "st_dt": st_dt, "s_dod": s_dod, "st_dod": st_dod}
    b_dt, b_dod = [], []
    with ProcessPoolExecutor(max_workers=12, initializer=_init_r5_se_worker, initargs=(se_state,)) as ex:
        for res in ex.map(_r5_se_one, all_idx, chunksize=8):
            if res is not None:
                b_dt.append(res[0]); b_dod.append(res[1])
    lo_dt, hi_dt = np.percentile(b_dt, [2.5, 97.5])
    lo_dod, hi_dod = np.percentile(b_dod, [2.5, 97.5])

    out = {
        "n_stays": len(sub), "n_patients": n_s, "n_t": int(t.sum()), "pct_t": round(100.0 * t.mean(), 2),
        "events_deathtime30": int(st_dt.sum()), "events_dod30": int(st_dod.sum()),
        "cox_log_hr": round(lhr_dt, 4), "cox_hr": round(float(np.exp(lhr_dt)), 3),
        "cox_hr_lo_clust": round(float(np.exp(lo_dt)), 3), "cox_hr_hi_clust": round(float(np.exp(hi_dt)), 3),
        "cox_dod_hr": round(float(np.exp(lhr_dod)), 3),
        "cox_dod_lo_clust": round(float(np.exp(lo_dod)), 3), "cox_dod_hi_clust": round(float(np.exp(hi_dod)), 3),
    }
    for ycol, tag in [("status_30", "mort30_dt"), ("status_30_dod", "mort30_dod"), ("outcome_gi", "gi"), ("outcome_ci", "stroke")]:
        y = sub[ycol].astype(int).to_numpy()
        rd, aor = _fast_gcomp_rd(X_std, t, y) if y.sum() >= 5 else (np.nan, np.nan)
        out[f"{tag}_adj_rd_pp"] = round(rd, 2) if np.isfinite(rd) else np.nan
        out[f"{tag}_aor"] = round(aor, 3) if np.isfinite(aor) else np.nan
    return out


def optimal_psm_1to1(sub: pd.DataFrame, treat_col: str, caliper_sd: float = 0.5) -> dict:
    X_cov = StandardScaler().fit_transform(sub[COV_COLS].astype(float).to_numpy())
    t = sub[treat_col].astype(int).to_numpy()
    lr = LogisticRegression(C=10.0, max_iter=500, random_state=42)
    lr.fit(X_cov, t)
    ps = np.clip(lr.predict_proba(X_cov)[:, 1], 1e-5, 1 - 1e-5)
    logit_ps = np.log(ps / (1 - ps))
    cal = caliper_sd * np.std(logit_ps)
    idx1, idx0 = np.where(t == 1)[0], np.where(t == 0)[0]
    if len(idx1) <= len(idx0) and len(idx1) <= 700:
        dist = np.abs(logit_ps[idx1, None] - logit_ps[None, idx0])
        cost = np.where(dist <= cal, dist, 1e6)
        r_ind, c_ind = linear_sum_assignment(cost)
        keep = cost[r_ind, c_ind] < 1e6
        m1, m0 = idx1[r_ind[keep]], idx0[c_ind[keep]]
    else:
        avail = set(idx0.tolist())
        m1, m0 = [], []
        for i1 in idx1:
            best_j, best_d = None, cal + 1.0
            for j0 in avail:
                d = abs(logit_ps[i1] - logit_ps[j0])
                if d < best_d:
                    best_d, best_j = d, j0
            if best_j is not None and best_d <= cal:
                m1.append(i1); m0.append(best_j); avail.remove(best_j)
        m1, m0 = np.array(m1), np.array(m0)

    matched = sub.iloc[np.concatenate([m1, m0])].copy()
    cox = PHReg(matched["surv_30"].to_numpy(dtype=float), matched[[treat_col]].to_numpy(dtype=float),
                status=matched["status_30"].to_numpy(dtype=int), ties="efron").fit(disp=False)
    lhr, se = float(cox.params[0]), float(cox.bse[0])
    return {
        "n_pairs": len(m1),
        "psm_cox_hr": round(float(np.exp(lhr)), 3),
        "psm_cox_lo": round(float(np.exp(lhr - 1.96 * se)), 3),
        "psm_cox_hi": round(float(np.exp(lhr + 1.96 * se)), 3),
        "psm_mort30_rd_pp": round(100.0 * (sub.iloc[m1]["status_30"].mean() - sub.iloc[m0]["status_30"].mean()), 2),
    }


def build_arm_cohort(df: pd.DataFrame, prefix: str) -> pd.DataFrame:
    p2y12_sum = df[f"{prefix}_clop"] + df[f"{prefix}_tica"] + df[f"{prefix}_pras"] + df[f"{prefix}_cang"]
    mask = (
        (df[f"{prefix}_asp"] == 1)
        & (df["admission_age"] >= 18)
        & (df["los_icu"] > 2.0)
        & (df["first_icu_stay"] == True)
        & (p2y12_sum != 2)
        & (df["has_dx"] == 1)
    )
    out = df.loc[mask].copy()
    out["treat"] = (p2y12_sum.loc[mask] == 1).astype(int)
    return out


_R5_BOOT_STATE = {}


def _init_r5_worker(state: dict) -> None:
    global _R5_BOOT_STATE
    _R5_BOOT_STATE = state


def _r5_eval_one(idx: np.ndarray) -> dict[str, dict[str, float]] | None:
    st = _R5_BOOT_STATE
    X_b = st["X_std"][idx]
    s_dt, st_dt = st["s_dt"][idx], st["st_dt"][idx]
    s_dod, st_dod = st["s_dod"][idx], st["st_dod"][idx]
    y_gi, y_ci = st["y_gi"][idx], st["y_ci"][idx]
    # Drop near-zero-variance covariate columns inside this bootstrap draw so PHReg never stalls
    keep = np.std(X_b, axis=0) > 1e-8
    X_cox = X_b[:, keep]
    res = {}
    try:
        for k, tv in st["t_arms"].items():
            t_b = tv[idx]
            Xf = np.column_stack([t_b, X_cox])
            lhr_dt = float(PHReg(s_dt, Xf, status=st_dt, ties="efron").fit(disp=False, maxiter=50).params[0])
            lhr_dod = float(PHReg(s_dod, Xf, status=st_dod, ties="efron").fit(disp=False, maxiter=50).params[0])
            rd_dt, _ = _fast_gcomp_rd(X_b, t_b, st_dt)
            rd_dod, _ = _fast_gcomp_rd(X_b, t_b, st_dod)
            rd_gi, _ = _fast_gcomp_rd(X_b, t_b, y_gi)
            rd_ci, _ = _fast_gcomp_rd(X_b, t_b, y_ci)
            if not all(np.isfinite(v) for v in (lhr_dt, lhr_dod, rd_dt, rd_dod, rd_gi, rd_ci)):
                return None
            res[k] = {
                "log_hr_deathtime": lhr_dt, "log_hr_dod": lhr_dod,
                "mort30_dt_rd": rd_dt, "mort30_dod_rd": rd_dod, "gi_rd": rd_gi, "stroke_rd": rd_ci,
            }
        return res
    except Exception:
        return None


def paired_bootstrap_common(common_df: pd.DataFrame, pop_label: str, n_boot: int = 1000, seed: int = 42) -> list[dict]:
    """B=1,000 paired subject_id cluster bootstrap on Common Aspirin Intersection (parallelized across 12 CPU cores, bitwise deterministic draws)."""
    rng = np.random.default_rng(seed)
    sub = common_df.sort_values(["subject_id", "stay_id"]).reset_index(drop=True)
    n = len(sub)
    sgrp = sub.groupby("subject_id").indices
    s_list = [sgrp[s] for s in sorted(sgrp.keys())]
    n_subj = len(s_list)

    X_std = StandardScaler().fit_transform(sub[COV_COLS].astype(float).to_numpy())
    s_dt, st_dt = sub["surv_30"].to_numpy(dtype=float), sub["status_30"].to_numpy(dtype=int)
    s_dod, st_dod = sub["surv_30_dod"].to_numpy(dtype=float), sub["status_30_dod"].to_numpy(dtype=int)
    y_gi, y_ci = sub["outcome_gi"].to_numpy(dtype=int), sub["outcome_ci"].to_numpy(dtype=int)

    t_arms = {
        "A": sub["treat_a"].to_numpy(dtype=float),
        "B": sub["treat_b"].to_numpy(dtype=float),
        "C": sub["treat_c"].to_numpy(dtype=float),
    }
    state = {
        "X_std": X_std, "s_dt": s_dt, "st_dt": st_dt,
        "s_dod": s_dod, "st_dod": st_dod, "y_gi": y_gi, "y_ci": y_ci, "t_arms": t_arms,
    }
    _init_r5_worker(state)
    pt = _r5_eval_one(np.arange(n))
    assert pt is not None, f"Point estimate failed for {pop_label}"

    # Pre-generate all deterministic subject-cluster resamples upfront
    all_idx = [np.concatenate([s_list[i] for i in rng.integers(0, n_subj, size=n_subj)]) for _ in range(n_boot)]

    metrics = ["log_hr_deathtime", "log_hr_dod", "mort30_dt_rd", "mort30_dod_rd", "gi_rd", "stroke_rd"]
    keys = ["A", "B", "C", "B-A", "C-A", "C-B"]
    boots = {m: {k: [] for k in keys} for m in metrics}
    n_valid = 0
    n_failed = 0

    with ProcessPoolExecutor(max_workers=12, initializer=_init_r5_worker, initargs=(state,)) as ex:
        for rb in ex.map(_r5_eval_one, all_idx, chunksize=8):
            if rb is None:
                n_failed += 1
                continue
            n_valid += 1
            for m in metrics:
                for k in ("A", "B", "C"):
                    boots[m][k].append(rb[k][m])
                boots[m]["B-A"].append(rb["B"][m] - rb["A"][m])
                boots[m]["C-A"].append(rb["C"][m] - rb["A"][m])
                boots[m]["C-B"].append(rb["C"][m] - rb["B"][m])

    rows = []
    for m in metrics:
        for k in keys:
            est = (pt[k.split("-")[0]][m] - pt[k.split("-")[1]][m]) if "-" in k else pt[k][m]
            arr = np.asarray(boots[m][k], dtype=float)
            lo, hi = np.percentile(arr, [2.5, 97.5])
            row = {
                "population": pop_label, "n_common_stays": n, "n_unique_patients": n_subj,
                "events_deathtime30": int(st_dt.sum()), "events_dod30": int(st_dod.sum()),
                "metric": m, "arm_or_contrast": k,
                "estimate": round(float(est), 4), "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4),
                "hr_or_ratio": round(float(np.exp(est)), 3) if "log_hr" in m else np.nan,
                "hr_lo": round(float(np.exp(lo)), 3) if "log_hr" in m else np.nan,
                "hr_hi": round(float(np.exp(hi)), 3) if "log_hr" in m else np.nan,
                "n_boot_req": n_boot, "n_boot_valid": n_valid, "n_boot_failed": n_failed,
            }
            rows.append(row)
    return rows


def main():
    t0 = time.time()
    print("[R5 PMC11167871 v1.3] Extracting fidelity-repaired Sepsis-3 Antiplatelet cohort...", flush=True)
    raw = load_r5_base_and_arms()
    df = prepare_features(raw)
    print(f"  Loaded {len(df):,d} candidate aspirin sepsis stays in {time.time()-t0:.1f}s (Skin infections found: {int((df['infect_location']=='Skin').sum())})", flush=True)

    # === STAGE 1: BASELINE FUNNEL CHECK (persisted into analysisA CSV so v2_38 has ZERO hardcodes!) ===
    an_a_rows = []
    an_b_rows = []
    reclass_rows = []
    print("\n=== STAGE 1: RECONSTRUCTED-ICD BASELINE FUNNEL (Published v2.2: 8,389; PSM 1,701 pairs, HR 1.14 [0.95-1.36]) ===")
    for pop_key, lbl, sub in [
        ("Stage1_v22_approx_hi_le2019", "v2.2-approx (adm_yr_hi<=2019)", df[df["adm_yr_hi"] <= 2019]),
        ("Stage1_Full_v31", "Full v3.1 (2008-2022)", df),
    ]:
        s4 = build_arm_cohort(sub, "a")
        st1_c = fit_cox_and_gcomp_clustered(s4, "treat", n_boot_se=100)
        st1_p = optimal_psm_1to1(s4, "treat")
        an_a_rows.append({"population": pop_key, "analysis": "Stage1_Baseline", "arm": "A_author_rx", **st1_c, **st1_p})
        print(f"  {lbl:32s}: N={len(s4):,d} (pat={s4['subject_id'].nunique():,d}, P2Y12={int(s4['treat'].sum()):,d}) | Cox dt HR={st1_c['cox_hr']} [{st1_c['cox_hr_lo_clust']},{st1_c['cox_hr_hi_clust']}] | Cox dod HR={st1_c['cox_dod_hr']} | PSM ({st1_p['n_pairs']} pairs) HR={st1_p['psm_cox_hr']}", flush=True)

    # === STAGE 2: HIGH-eMAR STRICT (>=2017) + CROSS-BOUNDARY STANDALONE ===

    for pop_lbl, sub_pop, nb in [
        ("High_eMAR_Strict_ge2017", df[df["adm_yr_lo"] >= 2017].copy(), 1000),
        ("Cross_Boundary_Standalone", df[(df["adm_yr_lo"] < 2017) & (df["adm_yr_hi"] >= 2017)].copy(), 500),
    ]:
        cohorts = {
            "A_author_rx": build_arm_cohort(sub_pop, "a"),
            "B_clean_emar": build_arm_cohort(sub_pop, "b"),
            "C_rx2mar": build_arm_cohort(sub_pop, "c"),
            "C24_rx2mar_pre24h": build_arm_cohort(sub_pop, "c24"),
        }
        sA, sB, sC, sC24 = (set(cohorts[k]["stay_id"]) for k in ("A_author_rx", "B_clean_emar", "C_rx2mar", "C24_rx2mar_pre24h"))
        s_common = sA & sB & sC
        print(f"\n=== STAGE 2 ({pop_lbl}) | A'={len(sA):,d}, B={len(sB):,d}, C={len(sC):,d}, C24={len(sC24):,d}, S_common(ABC)={len(s_common):,d}, excl_from_C24_in_Scommon={len(s_common - sC24)} ===", flush=True)

        for ak, csub in cohorts.items():
            c_res = fit_cox_and_gcomp_clustered(csub, "treat", n_boot_se=200)
            p_res = optimal_psm_1to1(csub, "treat")
            an_a_rows.append({"population": pop_lbl, "analysis": "Analysis_A_Full_Rebuild", "arm": ak, **c_res, **p_res})

        # Also run temporally valid <=24h landmark sensitivity on High-eMAR Strict (follow-up restarted strictly at icu_intime + 24h!)
        if pop_lbl == "High_eMAR_Strict_ge2017":
            lm_base = sub_pop[(sub_pop["admission_age"] >= 18) & (sub_pop["los_icu"] > 2.0) & (sub_pop["first_icu_stay"] == True) & (sub_pop["has_dx"] == 1) & (sub_pop["surv_past_24h"] == 1)].copy()
            lm_t0 = pd.to_datetime(lm_base["icu_intime"]) + pd.Timedelta(hours=24)
            dt_lm = (pd.to_datetime(lm_base["deathtime"]) - lm_t0).dt.total_seconds() / 86400.0
            dod_lm = (pd.to_datetime(lm_base["dod"]) - lm_t0).dt.total_seconds() / 86400.0
            lm_base["surv_30"] = np.where(dt_lm.isna() | (dt_lm >= 30.0), 30.0, np.maximum(dt_lm, 0.01))
            lm_base["status_30"] = np.where(dt_lm.isna() | (dt_lm >= 30.0), 0, 1).astype(int)
            lm_base["surv_30_dod"] = np.where(dod_lm.isna() | (dod_lm >= 30.0), 30.0, np.maximum(dod_lm, 0.01))
            lm_base["status_30_dod"] = np.where(dod_lm.isna() | (dod_lm >= 30.0), 0, 1).astype(int)
            for lm_lbl, asp_c, p2_c in [("Landmark24h_A_rx", "a_lm24_asp", "a_lm24_p2y12"), ("Landmark24h_C_rx2mar", "c_lm24_asp", "c_lm24_p2y12")]:
                lm_sub = lm_base[lm_base[asp_c] == 1].copy()
                lm_sub["treat"] = lm_sub[p2_c].astype(int)
                c_res = fit_cox_and_gcomp_clustered(lm_sub, "treat", n_boot_se=200)
                an_a_rows.append({"population": pop_lbl, "analysis": "Sensitivity_24h_Landmark", "arm": lm_lbl, **c_res, "n_pairs": np.nan, "psm_cox_hr": np.nan, "psm_cox_lo": np.nan, "psm_cox_hi": np.nan, "psm_mort30_rd_pp": np.nan})

        # Analysis B: Strict 3-arm Common Intersection S_common (A ∩ B ∩ C)
        common_df = cohorts["A_author_rx"][cohorts["A_author_rx"]["stay_id"].isin(s_common)].copy()
        common_df = common_df.rename(columns={"treat": "treat_a"})
        common_df["treat_b"] = common_df["stay_id"].map(cohorts["B_clean_emar"].set_index("stay_id")["treat"]).astype(int)
        common_df["treat_c"] = common_df["stay_id"].map(cohorts["C_rx2mar"].set_index("stay_id")["treat"]).astype(int)

        kap_ac = float(cohen_kappa_score(common_df["treat_a"], common_df["treat_c"]))
        for c0 in (0, 1):
            for c1 in (0, 1):
                m = (common_df["treat_a"] == c0) & (common_df["treat_c"] == c1)
                nc = int(m.sum())
                reclass_rows.append({
                    "population": pop_lbl, "pair": "A_vs_C", "cell": f"{c0}{c1}",
                    "n_stays": nc, "n_deathtime30": int(common_df.loc[m, "status_30"].sum()),
                    "n_dod30": int(common_df.loc[m, "status_30_dod"].sum()),
                    "cohen_kappa": round(kap_ac, 4),
                })

        print(f"  Running B={nb} paired subject_id cluster bootstraps on {pop_lbl} S_common (N={len(common_df):,d}, pat={common_df['subject_id'].nunique():,d})...", flush=True)
        an_b_rows.extend(paired_bootstrap_common(common_df, pop_lbl, n_boot=nb, seed=42))

    an_a_df = pd.DataFrame(an_a_rows)
    an_b_df = pd.DataFrame(an_b_rows)
    rec_df = pd.DataFrame(reclass_rows)
    an_a_df.to_csv(OUT_DIR / "R5_PMC11167871_analysisA_full_rebuild.csv", index=False)
    an_b_df.to_csv(OUT_DIR / "R5_PMC11167871_analysisB_common_paired_bootstrap.csv", index=False)
    rec_df.to_csv(OUT_DIR / "R5_PMC11167871_reclassification_cells.csv", index=False)

    print("\n--- R5 Analysis A (High-eMAR Strict + 24h Landmark Sensitivity) ---")
    print(an_a_df[an_a_df["population"] == "High_eMAR_Strict_ge2017"][["analysis", "arm", "n_stays", "n_patients", "n_t", "events_deathtime30", "events_dod30", "cox_hr", "cox_hr_lo_clust", "cox_hr_hi_clust", "cox_dod_hr"]].to_string(index=False))
    print("\n--- R5 Analysis B (High-eMAR Strict, B=1,000 Paired Subject-Cluster Bootstrap) ---")
    print(an_b_df[(an_b_df["population"] == "High_eMAR_Strict_ge2017") & (an_b_df["arm_or_contrast"].isin(["A", "B", "C", "C-A", "B-A", "C-B"]))][["metric", "arm_or_contrast", "estimate", "ci_lo", "ci_hi", "hr_or_ratio", "n_boot_valid", "n_boot_failed"]].to_string(index=False))
    print(f"\n[R5 v1.3 Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
