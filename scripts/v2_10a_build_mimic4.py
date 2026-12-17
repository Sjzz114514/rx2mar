"""
rx2mar v2.0 Production Warehouse Builder — MIMIC-IV v3.1
Fixes EVERY verified v1.0 & senior-editor audit finding:
  1. Inferred calendar periods using admission-shifted anchor years (separating low-eMAR <=2013,
     transition 2014-2016, and high-eMAR >=2017: 2017-2019 vs 2020-2022 for patient-disjoint QBA).
  2. Strictly pre-landmark covariates (`icu_before_24h`, `icu_before_6h`, admitting `OBS`/`SURG` service,
     strictly PRIOR-admission historical comorbidities — zero index discharge ICD leakage!).
  3. Real recovery of uniquely attributable `NULL hadm_id` ED baseline laboratories!
  4. Hemolyzed potassium exclusion (`comments NOT ILIKE '%hemol%'`).
  5. Exact Decimal rolling 48-hour KDIGO 2012 Creatinine AKI (Stage 1+ & Stage 2+, pre-24h & pre-48h).
  6. Active-order intervals vs newly started prescriptions (`rx_active_24h` vs `rx_new_24h`),
     source-native route resolution via `emar_detail` + `poe_detail.Route` (zero future-Rx leakage,
     explicit `route_unresolved` tracking), ALL 5 extraction paradigms (P1-P5), and `ed.medrecon` home meds!
  7. First abnormality timestamps (`*_first_hr`), follow-up testing counts (`*_n_post`), and hospital exit
     times (`exit_hr`, `died_in_hosp`) for Aalen-Johansen competing-risk CIF & ascertainment audits!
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

from rx2mar.ontology import DrugOntologyV2, resolve_route_category, is_hemolyzed_comment, resolve_route_category
from rx2mar.episodes import compute_active_order_flag, classify_five_states
from rx2mar.outcomes import compute_kdigo_creatinine_aki_decimal

OUT_DIR = ROOT / "outputs" / "warehouse_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")
SHOWCASE_KEYS = ONT.showcase_keys


def main() -> None:
    t0 = time.time()
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '256MB'; SET max_parallel_workers_per_gather = 4;")

    print("[MIMIC-IV v2] Step 1: Building adult >=24h cohort with inferred calendar periods & strictly pre-landmark covariates...", flush=True)
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.m4_coh;
        CREATE TEMP TABLE m4_coh AS
        WITH base AS (
            SELECT
                a.hadm_id,
                a.subject_id,
                a.admittime,
                a.dischtime,
                a.deathtime,
                a.edregtime,
                a.hospital_expire_flag,
                a.admission_location,
                CASE WHEN LOWER(COALESCE(a.admission_location, '')) LIKE '%transfer%' THEN 1 ELSE 0 END AS is_transfer_admit,
                p.gender,
                (p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS age_at_adm,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi,
                EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 AS los_hours
            FROM mimiciv_hosp.admissions a
            JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
            WHERE EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 >= 24.0
              AND (p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) >= 18
        ),
        admit_srv AS (
            SELECT DISTINCT ON (s.hadm_id) s.hadm_id, s.curr_service
            FROM mimiciv_hosp.services s
            JOIN base b ON s.hadm_id = b.hadm_id
            WHERE s.transfertime <= b.admittime + INTERVAL '6 hours'
            ORDER BY s.hadm_id, s.transfertime ASC
        ),
        icu_agg AS (
            SELECT
                i.hadm_id,
                MIN(EXTRACT(EPOCH FROM (i.intime - b.admittime))/3600.0) AS first_icu_hr
            FROM mimiciv_icu.icustays i
            JOIN base b ON i.hadm_id = b.hadm_id
            GROUP BY i.hadm_id
        )
        SELECT
            b.*,
            CASE WHEN b.gender = 'M' THEN 1 ELSE 0 END AS is_male,
            CASE WHEN b.edregtime IS NOT NULL THEN 1 ELSE 0 END AS is_ed_admit,
            CASE WHEN srv.curr_service = 'OBS' THEN 1 ELSE 0 END AS is_obs_service,
            CASE WHEN srv.curr_service IN ('SURG','CSURG','VSURG','TSURG','ORTHO','NSURG','PSURG','TRAUM','GU','GYN') THEN 1 ELSE 0 END AS is_surg_service,
            COALESCE(srv.curr_service, 'UNKNOWN') AS admit_service,
            CASE WHEN ic.first_icu_hr IS NOT NULL AND ic.first_icu_hr < 24.0 THEN 1 ELSE 0 END AS icu_before_24h,
            CASE WHEN ic.first_icu_hr IS NOT NULL AND ic.first_icu_hr < 6.0 THEN 1 ELSE 0 END AS icu_before_6h,
            CASE WHEN ic.first_icu_hr IS NOT NULL THEN 1 ELSE 0 END AS icu_any_stay_audit_only,
            LEAST(b.los_hours, COALESCE(EXTRACT(EPOCH FROM (b.deathtime - b.admittime))/3600.0, b.los_hours)) AS exit_hr,
            CASE
                WHEN b.adm_yr_hi <= 2013 THEN 'low_emar_le2013'
                WHEN b.adm_yr_lo >= 2020 AND b.adm_yr_hi <= 2022 THEN 'emar_2020_2022_strict'
                WHEN b.adm_yr_lo >= 2020 THEN 'emar_2020_plus_overflow'
                WHEN b.adm_yr_lo >= 2017 AND b.adm_yr_hi <= 2019 THEN 'emar_2017_2019'
                WHEN b.adm_yr_lo >= 2017 THEN 'emar_high_span'
                ELSE 'transition_2014_2016'
            END AS era_group,
            CASE WHEN b.adm_yr_lo >= 2017 THEN 1 ELSE 0 END AS in_high_emar_era,
            CASE WHEN b.adm_yr_lo >= 2020 AND b.adm_yr_hi <= 2022 THEN 1 ELSE 0 END AS in_holdout_2020_2022_strict,
            CASE WHEN b.adm_yr_hi <= 2013 THEN 1 ELSE 0 END AS in_low_emar_le2013
        FROM base b
        LEFT JOIN admit_srv srv ON b.hadm_id = srv.hadm_id
        LEFT JOIN icu_agg ic ON b.hadm_id = ic.hadm_id
        WHERE LEAST(b.los_hours, COALESCE(EXTRACT(EPOCH FROM (b.deathtime - b.admittime))/3600.0, b.los_hours)) >= 24.0;
        CREATE UNIQUE INDEX idx_m4_coh ON pg_temp.m4_coh(hadm_id);
        CREATE INDEX idx_m4_subj ON pg_temp.m4_coh(subject_id, admittime);
        ANALYZE pg_temp.m4_coh;
    """)
    conn.commit()
    coh = pd.read_sql("SELECT * FROM pg_temp.m4_coh", conn)
    print(f"  Total eligible adult >=24h admissions: {len(coh):,} ({coh['subject_id'].nunique():,} patients) in {time.time()-t0:.1f}s", flush=True)
    print("  Era breakdown:", coh["era_group"].value_counts().to_dict(), flush=True)

    # Step 2: Strictly PRIOR-admission historical comorbidities (ZERO index discharge ICD leakage!)
    print("[MIMIC-IV v2] Step 2: Extracting strictly PRIOR-admission historical comorbidities + ED medrecon home meds...", flush=True)
    hx = pd.read_sql("""
        WITH prior_adms AS (
            SELECT c.hadm_id, p.hadm_id AS prev_hadm_id
            FROM pg_temp.m4_coh c
            JOIN mimiciv_hosp.admissions p
              ON p.subject_id = c.subject_id
             AND p.dischtime < c.admittime
        ),
        prior_cnt AS (
            SELECT hadm_id, COUNT(DISTINCT prev_hadm_id) AS hx_prior_adm_cnt
            FROM prior_adms GROUP BY hadm_id
        ),
        prior_dx AS (
            SELECT
                pa.hadm_id,
                MAX(CASE WHEN (d.icd_version=9 AND d.icd_code LIKE '250%') OR (d.icd_version=10 AND (d.icd_code LIKE 'E08%' OR d.icd_code LIKE 'E09%' OR d.icd_code LIKE 'E10%' OR d.icd_code LIKE 'E11%' OR d.icd_code LIKE 'E13%')) THEN 1 ELSE 0 END) AS hx_diabetes,
                MAX(CASE WHEN (d.icd_version=9 AND (d.icd_code IN ('5855','5856','V4511') OR d.icd_code LIKE '585%')) OR (d.icd_version=10 AND (d.icd_code LIKE 'N18%' OR d.icd_code = 'Z992')) THEN 1 ELSE 0 END) AS hx_ckd,
                MAX(CASE WHEN (d.icd_version=9 AND d.icd_code IN ('5856','V4511')) OR (d.icd_version=10 AND d.icd_code IN ('N186','Z992')) THEN 1 ELSE 0 END) AS hx_esrd,
                MAX(CASE WHEN (d.icd_version=9 AND (d.icd_code LIKE '571%' OR d.icd_code LIKE '572%')) OR (d.icd_version=10 AND (d.icd_code LIKE 'K70%' OR d.icd_code LIKE 'K72%' OR d.icd_code LIKE 'K74%')) THEN 1 ELSE 0 END) AS hx_liver,
                MAX(CASE WHEN (d.icd_version=9 AND d.icd_code LIKE '4273%') OR (d.icd_version=10 AND d.icd_code LIKE 'I48%') THEN 1 ELSE 0 END) AS hx_afib,
                MAX(CASE WHEN (d.icd_version=9 AND d.icd_code LIKE '428%') OR (d.icd_version=10 AND d.icd_code LIKE 'I50%') THEN 1 ELSE 0 END) AS hx_hf
            FROM prior_adms pa
            JOIN mimiciv_hosp.diagnoses_icd d ON pa.prev_hadm_id = d.hadm_id
            GROUP BY pa.hadm_id
        )
        SELECT pc.hadm_id, pc.hx_prior_adm_cnt,
               COALESCE(pd.hx_diabetes,0) AS hx_diabetes,
               COALESCE(pd.hx_ckd,0) AS hx_ckd,
               COALESCE(pd.hx_esrd,0) AS hx_esrd,
               COALESCE(pd.hx_liver,0) AS hx_liver,
               COALESCE(pd.hx_afib,0) AS hx_afib,
               COALESCE(pd.hx_hf,0) AS hx_hf
        FROM prior_cnt pc
        LEFT JOIN prior_dx pd ON pc.hadm_id = pd.hadm_id;
    """, conn)

    # ED medrecon home medications
    mr = pd.read_sql("""
        SELECT
            e.hadm_id,
            MAX(CASE WHEN LOWER(m.name) ~ 'warfarin|coumadin|jantoven' THEN 1 ELSE 0 END) AS home_warfarin,
            MAX(CASE WHEN LOWER(m.name) ~ 'insulin|humalog|novolog|lantus|glargine|lispro|detemir|levemir|humulin|novolin|tresiba|toujeo|basaglar' AND LOWER(m.name) !~ 'syringe|needle|glucagon' THEN 1 ELSE 0 END) AS home_insulin,
            MAX(CASE WHEN LOWER(m.name) ~ 'prednisone|prednisolone|methylprednisolone|dexamethasone|hydrocortisone' THEN 1 ELSE 0 END) AS home_steroid,
            MAX(CASE WHEN LOWER(m.name) ~ 'lisinopril|enalapril|ramipril|captopril|benazepril|losartan|valsartan|irbesartan|olmesartan|candesartan|sacubitril' THEN 1 ELSE 0 END) AS home_raas,
            MAX(CASE WHEN LOWER(m.name) ~ 'spironolactone|eplerenone|amiloride|triamterene' THEN 1 ELSE 0 END) AS home_k_sparing
        FROM mimiciv_ed.medrecon m
        JOIN mimiciv_ed.edstays e ON m.stay_id = e.stay_id
        JOIN pg_temp.m4_coh c ON e.hadm_id = c.hadm_id
        WHERE m.charttime IS NOT NULL AND m.charttime < c.admittime + INTERVAL '24 hours'
        GROUP BY e.hadm_id;
    """, conn)

    coh = coh.merge(hx, on="hadm_id", how="left").merge(mr, on="hadm_id", how="left")
    for col in ["hx_prior_adm_cnt", "hx_diabetes", "hx_ckd", "hx_esrd", "hx_liver", "hx_afib", "hx_hf",
                "home_warfarin", "home_insulin", "home_steroid", "home_raas", "home_k_sparing"]:
        coh[col] = coh[col].fillna(0).astype(int)
    print(f"  Merged prior comorbidities & ED medrecon ({time.time()-t0:.1f}s)", flush=True)

    # Step 3: Extract 6-source showcase drug events (strictly within high_emar OR low_emar_le2013 to keep speed & cleanliness!)
    print("[MIMIC-IV v2] Step 3: Restricting extraction to primary analysis eras (high-eMAR >=2017 + low-eMAR <=2013)...", flush=True)
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.m4_active;
        CREATE TEMP TABLE m4_active AS
        SELECT hadm_id, subject_id, admittime, dischtime, edregtime, in_high_emar_era, in_low_emar_le2013
        FROM pg_temp.m4_coh
        WHERE in_high_emar_era = 1 OR in_low_emar_le2013 = 1;
        CREATE UNIQUE INDEX idx_m4_act ON pg_temp.m4_active(hadm_id);
        CREATE INDEX idx_m4_act_s ON pg_temp.m4_active(subject_id, admittime);
        ANALYZE pg_temp.m4_active;
    """)
    conn.commit()
    coh = coh[(coh["in_high_emar_era"] == 1) | (coh["in_low_emar_le2013"] == 1)].copy()
    print(f"  Analysis eras cohort size: {len(coh):,} (high-eMAR={coh['in_high_emar_era'].sum():,}, low-eMAR<=2013={coh['in_low_emar_le2013'].sum():,})", flush=True)

    # Combined SQL pre-filter regex covering all 11 showcase drugs + rescue/confounder drugs
    sql_rx_pat = (
        r"magnesium\s+sulfate|mgso4|methylprednisolone|solu-?medrol|warfarin|coumadin|jantoven|"
        r"heparin|vancomycin|piperacillin|zosyn|cefepime|maxipime|meropenem|merrem|"
        r"insulin|humalog|novolog|lantus|glargine|lispro|aspart|detemir|levemir|humulin|novolin|degludec|tresiba|toujeo|basaglar|"
        r"potassium\s+chloride|\ykcl\y|k-?dur|klor-?con|micro-?k|k-?tab|"
        r"phytonadione|vitamin\s*k|hydrocortisone|dexamethasone|prednisone|prednisolone|dextrose\s*50|d50"
    )

    # 3A. Prescriptions (include MAIN & ADDITIVE, active-order intervals up to 168h, capture start & stop!)
    print("  [3A] Querying hosp.prescriptions (active intervals & new starts)...", flush=True)
    rx_raw = pd.read_sql(f"""
        SELECT
            r.hadm_id,
            r.pharmacy_id,
            r.poe_id,
            r.drug_type,
            r.drug,
            r.route,
            r.prod_strength,
            EXTRACT(EPOCH FROM (r.starttime - c.admittime))/3600.0 AS start_hr,
            EXTRACT(EPOCH FROM (r.stoptime - c.admittime))/3600.0 AS stop_hr
        FROM mimiciv_hosp.prescriptions r
        JOIN pg_temp.m4_active c ON r.hadm_id = c.hadm_id
        WHERE r.drug ~* '{sql_rx_pat}'
          AND r.starttime IS NOT NULL
          AND r.starttime < c.admittime + INTERVAL '120 hours'
          AND (r.stoptime IS NULL OR r.stoptime >= c.admittime - INTERVAL '6 hours');
    """, conn)
    print(f"    Loaded {len(rx_raw):,} prescription rows ({time.time()-t0:.1f}s)", flush=True)

    # 3B. Upstream POE + poe_detail.Route + Pharmacy (independent order evidence!)
    print("  [3B] Querying hosp.pharmacy + hosp.poe + hosp.poe_detail (Route)...", flush=True)
    pharm_raw = pd.read_sql(f"""
        SELECT
            ph.hadm_id,
            ph.pharmacy_id,
            ph.poe_id,
            ph.medication AS drug,
            ph.route,
            EXTRACT(EPOCH FROM (ph.starttime - c.admittime))/3600.0 AS start_hr,
            EXTRACT(EPOCH FROM (ph.stoptime - c.admittime))/3600.0 AS stop_hr
        FROM mimiciv_hosp.pharmacy ph
        JOIN pg_temp.m4_active c ON ph.hadm_id = c.hadm_id
        WHERE c.in_high_emar_era = 1
          AND ph.medication ~* '{sql_rx_pat}'
          AND ph.starttime < c.admittime + INTERVAL '48 hours'
          AND ph.starttime <= c.dischtime
          AND ph.entertime IS NOT NULL AND ph.entertime < c.admittime + INTERVAL '24 hours'
          AND (ph.stoptime IS NULL OR ph.stoptime >= c.admittime - INTERVAL '6 hours');
    """, conn)

    # Also pull POE orders linked via poe_id from emar/pharmacy + poe_detail Route!
    # Materialize em_sub ONCE as an indexed TEMP TABLE so Postgres uses existing indexes on emar_detail/poe/poe_detail!
    print("  [3C] Materializing pg_temp.em_sub & joining emar_detail + poe_detail.Route + poe (high-eMAR >=2017)...", flush=True)
    cur.execute(f"""
        DROP TABLE IF EXISTS pg_temp.em_sub;
        CREATE TEMP TABLE em_sub AS
        SELECT
            e.hadm_id,
            e.emar_id,
            e.emar_seq,
            e.poe_id,
            e.pharmacy_id,
            e.medication AS drug,
            e.event_txt,
            e.charttime,
            c.admittime,
            EXTRACT(EPOCH FROM (e.charttime - c.admittime))/3600.0 AS chart_hr,
            EXTRACT(EPOCH FROM (e.scheduletime - c.admittime))/3600.0 AS sched_hr
        FROM mimiciv_hosp.emar e
        JOIN pg_temp.m4_active c ON e.hadm_id = c.hadm_id
        WHERE c.in_high_emar_era = 1
          AND e.medication ~* '{sql_rx_pat}'
          AND e.charttime >= c.admittime - INTERVAL '6 hours'
          AND e.charttime < c.admittime + INTERVAL '120 hours'
          AND e.charttime <= c.dischtime;
        CREATE INDEX idx_ems_ek ON pg_temp.em_sub(emar_id, emar_seq);
        CREATE INDEX idx_ems_poe ON pg_temp.em_sub(poe_id) WHERE poe_id IS NOT NULL;
        CREATE INDEX idx_ems_ph ON pg_temp.em_sub(pharmacy_id) WHERE pharmacy_id IS NOT NULL;
        ANALYZE pg_temp.em_sub;
    """)
    conn.commit()
    print(f"    Materialized pg_temp.em_sub ({time.time()-t0:.1f}s); joining emar_detail & strictly causal as-of poe/pharmacy routes...", flush=True)
    em_raw = pd.read_sql("""
        WITH ed_agg AS (
            SELECT
                ed.emar_id,
                ed.emar_seq,
                MAX(NULLIF(TRIM(ed.route), '')) AS ed_route,
                STRING_AGG(DISTINCT NULLIF(TRIM(ed.administration_type), ''), ' | ') AS admin_type,
                STRING_AGG(DISTINCT NULLIF(TRIM(ed.product_description), ''), ' | ') AS prod_desc
            FROM mimiciv_hosp.emar_detail ed
            WHERE EXISTS (SELECT 1 FROM pg_temp.em_sub s WHERE s.emar_id = ed.emar_id AND s.emar_seq = ed.emar_seq)
            GROUP BY ed.emar_id, ed.emar_seq
        ),
        poe_rt AS (
            SELECT
                p.poe_id,
                MIN(p.ordertime) AS poe_ordertime,
                MAX(NULLIF(TRIM(pd.field_value), '')) AS poe_route
            FROM mimiciv_hosp.poe p
            LEFT JOIN mimiciv_hosp.poe_detail pd
              ON pd.poe_id = p.poe_id AND pd.field_name = 'Route'
            WHERE p.poe_id IN (SELECT DISTINCT poe_id FROM pg_temp.em_sub WHERE poe_id IS NOT NULL)
            GROUP BY p.poe_id
        ),
        pharm_rt AS (
            SELECT
                ph.pharmacy_id,
                MIN(COALESCE(ph.entertime, ph.starttime)) AS pharm_time,
                MAX(NULLIF(TRIM(ph.route), '')) AS pharm_route
            FROM mimiciv_hosp.pharmacy ph
            WHERE ph.pharmacy_id IN (SELECT DISTINCT pharmacy_id FROM pg_temp.em_sub WHERE pharmacy_id IS NOT NULL)
            GROUP BY ph.pharmacy_id
        )
        SELECT
            s.hadm_id,
            s.emar_id,
            s.emar_seq,
            s.poe_id,
            s.pharmacy_id,
            s.drug,
            s.event_txt,
            s.chart_hr,
            s.sched_hr,
            COALESCE(
                ea.ed_route,
                CASE WHEN pr.poe_ordertime IS NOT NULL AND pr.poe_ordertime <= s.charttime THEN pr.poe_route END,
                CASE WHEN ph_r.pharm_time IS NOT NULL AND ph_r.pharm_time <= s.charttime THEN ph_r.pharm_route END
            ) AS resolved_route,
            COALESCE(ea.admin_type, '') AS admin_type,
            COALESCE(ea.prod_desc, '') AS prod_desc,
            CASE WHEN pr.poe_id IS NOT NULL AND pr.poe_ordertime IS NOT NULL AND pr.poe_ordertime <= s.charttime AND pr.poe_ordertime < s.admittime + INTERVAL '24 hours' THEN 1 ELSE 0 END AS has_linked_poe
        FROM pg_temp.em_sub s
        LEFT JOIN ed_agg ea ON s.emar_id = ea.emar_id AND s.emar_seq = ea.emar_seq
        LEFT JOIN poe_rt pr ON s.poe_id = pr.poe_id
        LEFT JOIN pharm_rt ph_r ON s.pharmacy_id = ph_r.pharmacy_id;
    """, conn)
    print(f"    Loaded {len(em_raw):,} eMAR rows with emar_detail & poe_detail.Route ({time.time()-t0:.1f}s)", flush=True)

    # 3D. ICU inputevents (both high-eMAR & low-eMAR eras, preserving itemid & ordercomponent for exact KCl bolus vs additive!)
    print("  [3D] Querying icu.inputevents & ed.pyxis...", flush=True)
    inp_raw = pd.read_sql(f"""
        SELECT
            i.hadm_id,
            i.itemid,
            d.label AS drug,
            COALESCE(i.ordercategoryname, '') AS ordercategoryname,
            COALESCE(i.ordercomponenttypedescription, '') AS ordercomponent,
            EXTRACT(EPOCH FROM (i.starttime - c.admittime))/3600.0 AS start_hr,
            EXTRACT(EPOCH FROM (i.endtime - c.admittime))/3600.0 AS end_hr,
            i.amount
        FROM mimiciv_icu.inputevents i
        JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
        JOIN pg_temp.m4_active c ON i.hadm_id = c.hadm_id
        WHERE d.label ~* '{sql_rx_pat}'
          AND COALESCE(i.amount, 0) > 0
          AND i.statusdescription <> 'Rewritten'
          AND i.starttime < c.admittime + INTERVAL '120 hours'
          AND i.starttime <= c.dischtime
          AND i.endtime >= c.admittime - INTERVAL '6 hours';
    """, conn)

    pyx_raw = pd.read_sql(f"""
        SELECT
            e.hadm_id,
            px.name AS drug,
            EXTRACT(EPOCH FROM (px.charttime - c.admittime))/3600.0 AS chart_hr
        FROM mimiciv_ed.pyxis px
        JOIN mimiciv_ed.edstays e ON px.stay_id = e.stay_id
        JOIN pg_temp.m4_active c ON e.hadm_id = c.hadm_id
        WHERE c.in_high_emar_era = 1
          AND px.name ~* '{sql_rx_pat}'
          AND px.charttime >= c.admittime - INTERVAL '12 hours'
          AND px.charttime < c.admittime + INTERVAL '24 hours';
    """, conn)
    print(f"    Loaded {len(inp_raw):,} ICU inputevents & {len(pyx_raw):,} ED Pyxis rows ({time.time()-t0:.1f}s)", flush=True)

    # Enforce unified temporal exit_hr cap across ALL medication sources (C1: zero post-discharge/post-death leakage!)
    coh_idx = coh.set_index("hadm_id")
    exit_map = coh_idx["exit_hr"]
    rx_raw = rx_raw[rx_raw["start_hr"] <= (rx_raw["hadm_id"].map(exit_map) + 1e-9)].copy()
    pharm_raw = pharm_raw[pharm_raw["start_hr"] <= (pharm_raw["hadm_id"].map(exit_map) + 1e-9)].copy()
    em_raw = em_raw[em_raw["chart_hr"] <= (em_raw["hadm_id"].map(exit_map) + 1e-9)].copy()
    inp_raw = inp_raw[inp_raw["start_hr"] <= (inp_raw["hadm_id"].map(exit_map) + 1e-9)].copy()

    # Classify eMAR event_txt categories strictly per DrugOntologyV2 (v2.1.1: separates Stopped/Paused from Not Given!)
    em_raw["is_given_bolus"] = em_raw["event_txt"].isin(ONT.mimic_given)
    em_raw["is_inf_cont"] = em_raw["event_txt"].isin(ONT.mimic_infusion_cont)
    em_raw["is_explicit_ng"] = em_raw["event_txt"].isin(ONT.mimic_not_given)
    em_raw["is_stopped_paused"] = em_raw["event_txt"].isin(ONT.mimic_stopped_paused)
    em_raw["is_sliding_ng"] = em_raw["event_txt"].isin({"Not Given per Sliding Scale", "Not Started per Sliding Scale"})
    # Validated clean given: bolus/start OR active infusion continuation (strictly excluding Flushed/Not Given/Stopped)
    em_raw["is_clean_given"] = em_raw["is_given_bolus"] | em_raw["is_inf_cont"]

    # Pre-compute Rx active/new flags for 24h and 48h windows
    rx_raw["new_24h"], rx_raw["act_24h"] = compute_active_order_flag(rx_raw, "start_hr", "stop_hr", -6.0, 24.0)
    _, rx_raw["act_48h"] = compute_active_order_flag(rx_raw, "start_hr", "stop_hr", -6.0, 48.0)
    _, pharm_raw["act_24h"] = compute_active_order_flag(pharm_raw, "start_hr", "stop_hr", -6.0, 24.0)

    # Extract co-medications / rescue confounders (from clean eMAR + ICU inputevents, strictly L1/L2 route-guarded!)
    print("  [3E] Computing drug-specific episode features & co-medication guards across all 11 showcase drugs...", flush=True)

    em_clean_all = em_raw[em_raw["is_clean_given"]]
    # Rescue / confounder flags (C2: exact D50%; C10: systemic steroids only via L1/L2; C3: exact KCl maint vs CRRT!)
    vitk_h = set(em_clean_all[em_clean_all["drug"].str.contains(r"phytonadione|vitamin\s*k", case=False, na=False)]["hadm_id"])

    st_cand = em_clean_all[
        (em_clean_all["chart_hr"] < 72.0)
        & em_clean_all["drug"].str.contains(r"hydrocortisone|dexamethasone|prednisone|prednisolone", case=False, na=False)
        & ~em_clean_all["drug"].str.contains("methylpred", case=False, na=False)
    ]
    st_sys_routes = {"iv", "im", "enteral", "sc", "parenteral_unspecified"}
    st_keep = [
        resolve_route_category(r.resolved_route, r.prod_desc, r.drug, admin_type=r.admin_type) in st_sys_routes
        for r in st_cand.itertuples(index=False)
    ]
    other_st_h = set(st_cand.loc[st_keep, "hadm_id"])

    d50_re = r"\bdextrose\s*50\s*%|\bd50w?\b"
    d50_h = (
        set(em_clean_all[(em_clean_all["chart_hr"] < 24.0) & em_clean_all["drug"].str.contains(d50_re, case=False, na=False, regex=True)]["hadm_id"])
        | set(inp_raw[(inp_raw["start_hr"] < 24.0) & inp_raw["drug"].str.contains(d50_re, case=False, na=False, regex=True)]["hadm_id"])
    )
    # Strictly Rx-only D50W flag (ZERO eMAR access — for Pillar 4 masked temporal holdout!)
    d50_rx_h = set(rx_raw[rx_raw["act_24h"] & rx_raw["drug"].str.contains(d50_re, case=False, na=False, regex=True)]["hadm_id"])

    kcl_maint_em_txt = (em_clean_all["drug"].fillna("") + " " + em_clean_all["prod_desc"].fillna(""))
    kcl_maint_re = r"w/\s*kcl|with\s+kcl|0\.45\s*%|0\.2\d?\s*%|dextrose\s*5\s*%|\bd5\b|\bd5w\b|lact(?:ated)?\s*ring|1,?000\s*ml|(?:10|20|30|40)\s*meq\s*/\s*l\b|maintenance\s+(?:iv|fluid|infusion|solution)"
    kcl_maint_h = (
        set(em_clean_all[
            (em_clean_all["chart_hr"] < 72.0)
            & kcl_maint_em_txt.str.contains(r"potassium\s+chloride|\bkcl\b", case=False, regex=True)
            & kcl_maint_em_txt.str.contains(kcl_maint_re, case=False, regex=True)
            & ~kcl_maint_em_txt.str.contains(r"crrt|dialys", case=False, regex=True)
        ]["hadm_id"])
        # C3: MIMIC ICU 225166 is 100% `Additives Ampoule` maintenance additive; NEVER include 227536 CRRT or 227522 Bolus!
        | set(inp_raw[(inp_raw["start_hr"] < 72.0) & (inp_raw["itemid"] == 225166)]["hadm_id"])
    )

    coh_idx["vitk_given_120h"] = coh_idx.index.isin(vitk_h).astype(np.int8)
    coh_idx["other_steroid_72h"] = coh_idx.index.isin(other_st_h).astype(np.int8)
    coh_idx["d50w_given_24h"] = coh_idx.index.isin(d50_h).astype(np.int8)
    coh_idx["d50w_rx_24h"] = coh_idx.index.isin(d50_rx_h).astype(np.int8)
    coh_idx["kcl_maint_iv_72h"] = coh_idx.index.isin(kcl_maint_h).astype(np.int8)

    # Also store compact Clock A event timing table for all 11 showcase drugs (high-eMAR only)
    clocka_parts = []
    route_audit_rows = []

    for dk in SHOWCASE_KEYS:
        spec = ONT.drugs[dk]
        # Match Rx (v2.1.0 Universal 5-Layer: passes drug_type for BASE/ADDITIVE L1 guard!)
        m_rx, rs_rx = spec.match_with_route_status(
            rx_raw["drug"], rx_raw["route"], rx_raw["prod_strength"],
            drug_types=rx_raw["drug_type"],
        )
        sub_rx = rx_raw.loc[m_rx]

        # Match Pharmacy
        m_ph, _ = spec.match_with_route_status(pharm_raw["drug"], pharm_raw["route"])
        sub_ph = pharm_raw.loc[m_ph & pharm_raw["act_24h"]]

        # Match eMAR (v2.1.0: strictly as-of route + emar_detail.administration_type for IV Flush/TPN/PCA!)
        m_em, rs_em = spec.match_with_route_status(
            em_raw["drug"], em_raw["resolved_route"], em_raw["prod_desc"],
            admin_types=em_raw["admin_type"],
        )
        sub_em = em_raw.loc[m_em]
        # Track unresolved routes explicitly (both orphan & ambiguous)!
        unres_em = em_raw.loc[rs_em.str.startswith("unresolved") & em_raw["is_clean_given"] & (em_raw["chart_hr"] < 24.0)]

        # Match ICU inputevents (v2.1.1: ordercategoryname + C3 strict KCl bolus-only exclusion of 225166 additive & 227536 CRRT!)
        m_inp, rs_inp = spec.match_with_route_status(
            inp_raw["drug"],
            is_icu_input=pd.Series(True, index=inp_raw.index),
            icu_ordercats=inp_raw["ordercategoryname"],
        )
        if dk == "potassium_chloride_replacement":
            m_inp &= ~inp_raw["itemid"].isin([225166, 227536])
        sub_inp = inp_raw.loc[m_inp]

        # Match Pyxis (ED dispensing — use L1/L2 route guard on Heparin IV vs SC to prevent State 5a cross-contamination!)
        if dk in {"heparin_iv_therapeutic", "heparin_subq_prophylactic"}:
            m_px, _ = spec.match_with_route_status(pyx_raw["drug"])
        else:
            m_px = pyx_raw["drug"].fillna("").str.contains(spec.include_regex, case=False, regex=True)
            if spec.exclude_regex:
                m_px &= ~pyx_raw["drug"].fillna("").str.contains(spec.exclude_regex, case=False, regex=True)
        sub_px = pyx_raw.loc[m_px]

        # Aggregate binary switches per hadm_id
        rx_new24 = set(sub_rx.loc[sub_rx["new_24h"], "hadm_id"])
        rx_act24 = set(sub_rx.loc[sub_rx["act_24h"], "hadm_id"])
        rx_act48 = set(sub_rx.loc[sub_rx["act_48h"], "hadm_id"])

        em_24 = sub_em[sub_em["chart_hr"] < 24.0]
        em_raw24 = set(em_24["hadm_id"])
        em_cln24 = set(em_24.loc[em_24["is_clean_given"], "hadm_id"])
        em_cln48 = set(sub_em.loc[(sub_em["chart_hr"] < 48.0) & sub_em["is_clean_given"], "hadm_id"])
        em_ng24 = set(em_24.loc[em_24["is_explicit_ng"], "hadm_id"])
        em_ss24 = set(em_24.loc[em_24["is_sliding_ng"], "hadm_id"])

        # Upstream order evidence: pharmacy active in 24h OR linked POE on eMAR in 24h
        up_ord24 = set(sub_ph["hadm_id"]) | set(em_24.loc[em_24["has_linked_poe"] == 1, "hadm_id"])

        inp_24 = set(sub_inp.loc[(sub_inp["start_hr"] < 24.0) & (sub_inp["end_hr"] >= -6.0), "hadm_id"])
        inp_48 = set(sub_inp.loc[(sub_inp["start_hr"] < 48.0) & (sub_inp["end_hr"] >= -6.0), "hadm_id"])
        pyx_24 = set(sub_px["hadm_id"])
        unres_24 = set(unres_em["hadm_id"])

        coh_idx[f"{dk}_rx_new24"] = coh_idx.index.isin(rx_new24).astype(np.int8)
        coh_idx[f"{dk}_rx_act24"] = coh_idx.index.isin(rx_act24).astype(np.int8)
        coh_idx[f"{dk}_rx_act48"] = coh_idx.index.isin(rx_act48).astype(np.int8)
        coh_idx[f"{dk}_upord24"] = coh_idx.index.isin(up_ord24).astype(np.int8)
        coh_idx[f"{dk}_emar_raw24"] = coh_idx.index.isin(em_raw24).astype(np.int8)
        coh_idx[f"{dk}_emar_cln24"] = coh_idx.index.isin(em_cln24).astype(np.int8)
        coh_idx[f"{dk}_emar_ng24"] = coh_idx.index.isin(em_ng24).astype(np.int8)
        coh_idx[f"{dk}_emar_ss24"] = coh_idx.index.isin(em_ss24).astype(np.int8)
        coh_idx[f"{dk}_icu24"] = coh_idx.index.isin(inp_24).astype(np.int8)
        coh_idx[f"{dk}_pyxis24"] = coh_idx.index.isin(pyx_24).astype(np.int8)
        coh_idx[f"{dk}_admin24"] = np.maximum(coh_idx[f"{dk}_emar_cln24"], coh_idx[f"{dk}_icu24"]).astype(np.int8)
        coh_idx[f"{dk}_admin48"] = np.maximum(
            coh_idx.index.isin(em_cln48).astype(np.int8),
            coh_idx.index.isin(inp_48).astype(np.int8),
        ).astype(np.int8)
        coh_idx[f"{dk}_unres_rt24"] = coh_idx.index.isin(unres_24).astype(np.int8)
        coh_idx[f"{dk}_state24"] = classify_five_states(
            coh_idx[f"{dk}_rx_act24"], coh_idx[f"{dk}_admin24"],
            coh_idx[f"{dk}_upord24"], coh_idx[f"{dk}_emar_ng24"], coh_idx[f"{dk}_pyxis24"],
        ).astype(np.int8)

        # For Methylprednisolone secondary care-process outcome: new insulin admin in [24, 72h]
        if dk == "insulin":
            ins_24_72 = set(sub_em.loc[(sub_em["chart_hr"] >= 24.0) & (sub_em["chart_hr"] <= 72.0) & sub_em["is_clean_given"], "hadm_id"]) | set(sub_inp.loc[(sub_inp["start_hr"] >= 24.0) & (sub_inp["start_hr"] <= 72.0), "hadm_id"])
            coh_idx["insulin_admin_24_72h"] = coh_idx.index.isin(ins_24_72).astype(np.int8)
            # Also flag IV insulin in [-6, 24h) for hyperkalemia rescue exclusion using full L2 structured route resolver (+ ICU IV drips)!
            iv_em_mask = (rs_em.loc[sub_em.index] == "iv") & (sub_em["chart_hr"] < 24.0) & sub_em["is_clean_given"]
            iv_inp_mask = (rs_inp.loc[sub_inp.index] == "iv") & (sub_inp["start_hr"] < 24.0) & (sub_inp["end_hr"] >= -6.0)
            iv_reg_ins = set(sub_em.loc[iv_em_mask, "hadm_id"]) | set(sub_inp.loc[iv_inp_mask, "hadm_id"])
            iv_rx_mask = (rs_rx.loc[sub_rx.index] == "iv") & sub_rx["act_24h"]
            iv_reg_ins_rx = set(sub_rx.loc[iv_rx_mask, "hadm_id"])
            coh_idx["insulin_iv_24h"] = coh_idx.index.isin(iv_reg_ins).astype(np.int8)
            coh_idx["insulin_iv_rx_24h"] = coh_idx.index.isin(iv_reg_ins_rx).astype(np.int8)

        # Build Clock A timing rows for high-eMAR admissions exposed to this drug
        hi_ids = set(coh_idx.index[coh_idx["in_high_emar_era"] == 1])
        r_t0 = sub_rx[sub_rx["hadm_id"].isin(hi_ids) & sub_rx["act_24h"]].groupby("hadm_id")["start_hr"].min().rename("rx_start_hr")
        em_g24 = sub_em[sub_em["hadm_id"].isin(hi_ids) & (sub_em["chart_hr"] < 24.0) & sub_em["is_clean_given"]]
        e_t0 = em_g24.groupby("hadm_id")["chart_hr"].min().rename("emar_given_hr")
        e_sch = sub_em[sub_em["hadm_id"].isin(hi_ids) & (sub_em["chart_hr"] < 24.0) & sub_em["sched_hr"].notna() & (sub_em["sched_hr"] <= sub_em["hadm_id"].map(exit_map) + 1e-9)].groupby("hadm_id")["sched_hr"].min().rename("emar_sched_hr")
        e_ng_t0 = sub_em[sub_em["hadm_id"].isin(hi_ids) & (sub_em["chart_hr"] < 24.0) & sub_em["is_explicit_ng"]].groupby("hadm_id")["chart_hr"].min().rename("emar_ng_hr")
        i_t0 = sub_inp[sub_inp["hadm_id"].isin(hi_ids) & (sub_inp["start_hr"] < 24.0) & (sub_inp["end_hr"] >= -6.0)].groupby("hadm_id")["start_hr"].min().rename("icu_given_hr")
        # First admin across full [-6, 120h) for symmetric post-dose / rescue tracking
        e_120 = sub_em[sub_em["hadm_id"].isin(hi_ids) & sub_em["is_clean_given"]].groupby("hadm_id")["chart_hr"].min().rename("first_admin_120h")
        i_120 = sub_inp[sub_inp["hadm_id"].isin(hi_ids)].groupby("hadm_id")["start_hr"].min().rename("first_icu_120h")
        # Second admin time for multi-dose tracking
        e_cnt24 = em_g24.groupby("hadm_id").size().rename("n_given_24h")

        ca = pd.concat([r_t0, e_t0, e_sch, e_ng_t0, i_t0, e_120, i_120, e_cnt24], axis=1)
        if len(ca):
            ca["drug_key"] = dk
            ca["hadm_id"] = ca.index
            ca["first_admin_24h"] = np.fmin(ca["emar_given_hr"], ca["icu_given_hr"])
            ca["first_admin_any120"] = np.fmin(ca["first_admin_120h"], ca["first_icu_120h"])
            ca["rx_act24"] = ca["rx_start_hr"].notna().astype(np.int8)
            ca["admin24"] = ca["first_admin_24h"].notna().astype(np.int8)
            clocka_parts.append(ca.reset_index(drop=True))

        route_audit_rows.append({
            "drug_key": dk,
            "hi_emar_rx_new24": int(coh_idx.loc[coh_idx["in_high_emar_era"] == 1, f"{dk}_rx_new24"].sum()),
            "hi_emar_rx_act24": int(coh_idx.loc[coh_idx["in_high_emar_era"] == 1, f"{dk}_rx_act24"].sum()),
            "hi_emar_admin24": int(coh_idx.loc[coh_idx["in_high_emar_era"] == 1, f"{dk}_admin24"].sum()),
            "hi_emar_unres_rt24": int(coh_idx.loc[coh_idx["in_high_emar_era"] == 1, f"{dk}_unres_rt24"].sum()),
        })

    route_audit_df = pd.DataFrame(route_audit_rows)
    route_audit_df.to_csv(OUT_DIR / "mimic4_v2_route_audit.csv", index=False)
    print("  Showcase drug 24h counts (high-eMAR >=2017):\n" + route_audit_df.to_string(index=False), flush=True)

    clocka_ev = pd.concat(clocka_parts, ignore_index=True)
    clocka_ev.to_parquet(OUT_DIR / "mimic4_v2_clockA_events.parquet", index=False)

    # Step 4: Laboratories — WITH negation-aware hemolysis filter & strictly unique ED NULL-hadm_id recovery across ALL admissions!
    print(f"[MIMIC-IV v2] Step 4: Extracting labs WITH negation-aware hemolysis & cross-admission-unique ED recovery ({time.time()-t0:.1f}s)...", flush=True)
    # Itemids: Cr=50912, Mg=50960, Glu=50931/50809, K=50971/50822, INR=51237, aPTT=51275, Hgb=51222/50811, Vanc=51009, Heparin Anti-Xa=51228
    lab_itemids = "(50912, 50960, 50931, 50809, 50971, 50822, 51237, 51275, 51222, 50811, 51009, 51228)"
    # Pull K+ comments directly so exact sentence-level `is_hemolyzed_comment()` guarantees 100% SQL/Python parity!
    labs = pd.read_sql(f"""
        WITH direct_labs AS (
            SELECT
                l.hadm_id,
                l.itemid,
                EXTRACT(EPOCH FROM (l.charttime - c.admittime))/3600.0 AS hrs,
                l.valuenum,
                CASE WHEN l.itemid IN (50971, 50822) AND l.comments ~* 'hemol[yz]' THEN l.comments END AS k_hemol_cmt,
                0 AS is_recovered_ed_lab
            FROM mimiciv_hosp.labevents l
            JOIN pg_temp.m4_active c ON l.hadm_id = c.hadm_id
            WHERE l.itemid IN {lab_itemids}
              AND l.valuenum IS NOT NULL
              AND l.charttime >= c.admittime - INTERVAL '24 hours'
              AND l.charttime <= c.admittime + INTERVAL '168 hours'
        ),
        active_subjs AS (
            SELECT DISTINCT subject_id FROM pg_temp.m4_active
        ),
        ed_all_matches AS (
            SELECT
                l.labevent_id,
                a.hadm_id,
                l.itemid,
                EXTRACT(EPOCH FROM (l.charttime - a.admittime))/3600.0 AS hrs,
                l.valuenum,
                CASE WHEN l.itemid IN (50971, 50822) AND l.comments ~* 'hemol[yz]' THEN l.comments END AS k_hemol_cmt,
                COUNT(*) OVER (PARTITION BY l.labevent_id) AS n_all_matched_hadms
            FROM mimiciv_hosp.labevents l
            JOIN active_subjs s ON l.subject_id = s.subject_id
            JOIN mimiciv_hosp.admissions a ON l.subject_id = a.subject_id
            WHERE l.hadm_id IS NULL
              AND a.edregtime IS NOT NULL
              AND l.itemid IN {lab_itemids}
              AND l.valuenum IS NOT NULL
              AND l.charttime >= a.edregtime - INTERVAL '1 hour'
              AND l.charttime <= a.admittime
        ),
        recovered_ed AS (
            SELECT e.hadm_id, e.itemid, e.hrs, e.valuenum, e.k_hemol_cmt, 1 AS is_recovered_ed_lab
            FROM ed_all_matches e
            JOIN pg_temp.m4_active c ON e.hadm_id = c.hadm_id
            WHERE e.n_all_matched_hadms = 1
        )
        SELECT * FROM direct_labs
        UNION ALL
        SELECT * FROM recovered_ed;
    """, conn)
    # Apply exact sentence-level negation-aware hemolysis filter on K+ comments
    has_k_cmt = labs["k_hemol_cmt"].notna()
    if has_k_cmt.any():
        drop_hemol = pd.Series(False, index=labs.index)
        drop_hemol.loc[has_k_cmt] = labs.loc[has_k_cmt, "k_hemol_cmt"].apply(is_hemolyzed_comment)
        n_hemol_dropped = int(drop_hemol.sum())
        labs = labs.loc[~drop_hemol].drop(columns=["k_hemol_cmt"]).copy()
    else:
        n_hemol_dropped = 0
        labs = labs.drop(columns=["k_hemol_cmt"])
    n_rec = int(labs["is_recovered_ed_lab"].sum())
    print(f"  Loaded {len(labs):,} clean lab rows (dropped {n_hemol_dropped:,} genuinely hemolyzed K+; recovered {n_rec:,} unique ED baseline labs) in {time.time()-t0:.1f}s", flush=True)

    # Map itemids to canonical lab types and apply physiological bounds
    LAB_MAP = {
        50912: ("cr", 0.1, 30.0),
        50960: ("mg", 0.3, 15.0),
        50931: ("glu", 15.0, 1500.0),
        50809: ("glu", 15.0, 1500.0),
        50971: ("k", 1.5, 12.0),
        50822: ("k", 1.5, 12.0),
        51237: ("inr", 0.5, 20.0),
        51275: ("aptt", 10.0, 250.0),
        51222: ("hgb", 2.0, 25.0),
        50811: ("hgb", 2.0, 25.0),
        51009: ("vanc_tdm", 0.5, 120.0),
        51228: ("heparin_antixa", 0.01, 5.0),
    }
    labs["lab_type"] = labs["itemid"].map({k: v[0] for k, v in LAB_MAP.items()})
    lo_b = labs["itemid"].map({k: v[1] for k, v in LAB_MAP.items()})
    hi_b = labs["itemid"].map({k: v[2] for k, v in LAB_MAP.items()})
    labs = labs[(labs["valuenum"] >= lo_b) & (labs["valuenum"] <= hi_b)].copy()

    # Also pull ICU bedside fingerstick glucose (itemid 225664) for hypoglycemia sensitivity / Clock B!
    print("  [4B] Querying ICU point-of-care glucose (chartevents 225664)...", flush=True)
    poc_glu = pd.read_sql("""
        SELECT
            ce.hadm_id,
            EXTRACT(EPOCH FROM (ce.charttime - c.admittime))/3600.0 AS hrs,
            ce.valuenum
        FROM mimiciv_icu.chartevents ce
        JOIN pg_temp.m4_active c ON ce.hadm_id = c.hadm_id
        WHERE ce.itemid = 225664
          AND ce.valuenum IS NOT NULL AND ce.valuenum BETWEEN 15.0 AND 1500.0
          AND ce.charttime >= c.admittime - INTERVAL '6 hours'
          AND ce.charttime <= c.admittime + INTERVAL '72 hours';
    """, conn)
    conn.close()
    print(f"    Loaded {len(poc_glu):,} ICU POC glucose rows ({time.time()-t0:.1f}s)", flush=True)

    # Save compact Clock A lab table for high-eMAR stays (hrs in [-24, 120] AND strictly <= exit_hr!)
    hi_set = set(coh_idx.index[coh_idx["in_high_emar_era"] == 1])
    labs_ca = labs[
        labs["hadm_id"].isin(hi_set)
        & (labs["hrs"] <= 120.0)
        & (labs["hrs"] <= labs["hadm_id"].map(exit_map) + 1e-9)
    ][["hadm_id", "lab_type", "hrs", "valuenum"]].copy()
    labs_ca.to_parquet(OUT_DIR / "mimic4_v2_clockA_labs.parquet", index=False)

    # Combine blood + POC glucose for comprehensive inpatient hypoglycemia/hyperglycemia ascertainment
    glu_all = pd.concat([
        labs[labs["lab_type"] == "glu"][["hadm_id", "hrs", "valuenum"]],
        poc_glu[["hadm_id", "hrs", "valuenum"]],
    ], ignore_index=True)

    # Step 5: Compute baseline labs + Clock B incident outcomes with timestamps, test counts, and 26h washouts!
    print(f"[MIMIC-IV v2] Step 5: Computing baseline labs, exact Decimal KDIGO AKI & all Clock B outcomes ({time.time()-t0:.1f}s)...", flush=True)

    def add_baseline(df_l: pd.DataFrame, col_name: str, lo: float = -6.0, hi: float = 6.0, agg: str = "first") -> None:
        sub = df_l[(df_l["hrs"] >= lo) & (df_l["hrs"] <= hi)]
        if agg == "first":
            s = sub.sort_values("hrs").groupby("hadm_id")["valuenum"].first()
        elif agg == "min":
            s = sub.groupby("hadm_id")["valuenum"].min()
        else:
            s = sub.groupby("hadm_id")["valuenum"].max()
        coh_idx[col_name] = s

    exit_map = coh_idx["exit_hr"]

    def add_threshold_outcome(
        df_l: pd.DataFrame, prefix: str, op: str, thresh: float,
        w_lo: float, w_hi: float, wash_lo: float = 26.0,
    ) -> None:
        ex = df_l["hadm_id"].map(exit_map)
        in_hosp = df_l["hrs"] <= (ex + 1e-9)
        pre = df_l[(df_l["hrs"] >= -24.0) & (df_l["hrs"] < w_lo) & in_hosp]
        pre_wash = df_l[(df_l["hrs"] >= -24.0) & (df_l["hrs"] < wash_lo) & in_hosp]
        post = df_l[(df_l["hrs"] >= w_lo) & (df_l["hrs"] <= w_hi) & in_hosp]
        if op == ">=":
            pre_hit = set(pre.loc[pre["valuenum"] >= thresh, "hadm_id"])
            pre_wash_hit = set(pre_wash.loc[pre_wash["valuenum"] >= thresh, "hadm_id"])
            post_ev = post[post["valuenum"] >= thresh]
        elif op == ">":
            pre_hit = set(pre.loc[pre["valuenum"] > thresh, "hadm_id"])
            pre_wash_hit = set(pre_wash.loc[pre_wash["valuenum"] > thresh, "hadm_id"])
            post_ev = post[post["valuenum"] > thresh]
        else:  # "<"
            pre_hit = set(pre.loc[pre["valuenum"] < thresh, "hadm_id"])
            pre_wash_hit = set(pre_wash.loc[pre_wash["valuenum"] < thresh, "hadm_id"])
            post_ev = post[post["valuenum"] < thresh]

        first_hr = post_ev.groupby("hadm_id")["hrs"].min()
        n_tests = post.groupby("hadm_id").size()
        wash_hit = set(post_ev.loc[post_ev["hrs"] >= wash_lo, "hadm_id"])

        coh_idx[f"pre_{prefix}"] = coh_idx.index.isin(pre_hit).astype(np.int8)
        coh_idx[f"pre26_{prefix}"] = coh_idx.index.isin(pre_wash_hit).astype(np.int8)
        coh_idx[f"ev_{prefix}"] = coh_idx.index.isin(set(first_hr.index)).astype(np.int8)
        coh_idx[f"ev_{prefix}_wash"] = coh_idx.index.isin(wash_hit).astype(np.int8)
        coh_idx[f"hr_{prefix}"] = first_hr
        coh_idx[f"ntest_{prefix}"] = n_tests.reindex(coh_idx.index).fillna(0).astype(np.int16)

    # Baselines strictly <= +6h (INR [-24, +6h])
    cr_df = labs[labs["lab_type"] == "cr"]
    mg_df = labs[labs["lab_type"] == "mg"]
    k_df = labs[labs["lab_type"] == "k"]
    inr_df = labs[labs["lab_type"] == "inr"]
    aptt_df = labs[labs["lab_type"] == "aptt"]
    hgb_df = labs[labs["lab_type"] == "hgb"]

    add_baseline(cr_df, "base_cr", -6.0, 6.0, "min")
    add_baseline(mg_df, "base_mg", -6.0, 6.0, "first")
    add_baseline(glu_all, "base_glu", -6.0, 6.0, "first")
    add_baseline(k_df, "base_k", -6.0, 6.0, "first")
    add_baseline(inr_df, "base_inr", -24.0, 6.0, "first")
    add_baseline(aptt_df, "base_aptt", -6.0, 6.0, "first")
    add_baseline(hgb_df, "base_hgb", -6.0, 6.0, "first")

    # 1. Exact Decimal KDIGO 2012 AKI (strictly prior rolling 48h & 7d baseline + <= exit_hr, ZERO future leakage!)
    print("  Computing exact Decimal strictly-prior KDIGO AKI (24-168h and 48-168h)...", flush=True)
    aki24 = compute_kdigo_creatinine_aki_decimal(cr_df, exit_hr_series=exit_map, window_lo=24.0, window_hi=168.0)
    coh_idx["pre24_aki"] = aki24["pre_landmark_aki"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["ev_aki_s1_24_168"] = aki24["aki_stage1_plus"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["ev_aki_s2_24_168"] = aki24["aki_stage2_plus"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["hr_aki_s1_24_168"] = aki24["aki_first_time_hr"].reindex(coh_idx.index)
    coh_idx["ntest_cr_24_168"] = aki24["n_post_cr"].reindex(coh_idx.index).fillna(0).astype(np.int16)

    aki48 = compute_kdigo_creatinine_aki_decimal(cr_df, exit_hr_series=exit_map, window_lo=48.0, window_hi=168.0)
    coh_idx["pre48_aki"] = aki48["pre_landmark_aki"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["ev_aki_s1_48_168"] = aki48["aki_stage1_plus"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["hr_aki_s1_48_168"] = aki48["aki_first_time_hr"].reindex(coh_idx.index)

    # 2. IV MgSO4 -> [24, 72h] Hypermagnesemia >=2.6 & >=3.0
    add_threshold_outcome(mg_df, "hypermg26_72", ">=", 2.6, 24.0, 72.0, 26.0)
    add_threshold_outcome(mg_df, "hypermg30_72", ">=", 3.0, 24.0, 72.0, 26.0)

    # 3. IV Methylpred -> [24, 72h] Hyperglycemia >=200 & >=250
    add_threshold_outcome(glu_all, "hyperglu200_72", ">=", 200.0, 24.0, 72.0, 26.0)
    add_threshold_outcome(glu_all, "hyperglu250_72", ">=", 250.0, 24.0, 72.0, 26.0)

    # 4. Warfarin -> [24, 120h] INR >=4.0 & >=4.5 (plus [48, 168h] sensitivity!)
    add_threshold_outcome(inr_df, "inr40_120", ">=", 4.0, 24.0, 120.0, 26.0)
    add_threshold_outcome(inr_df, "inr45_120", ">=", 4.5, 24.0, 120.0, 26.0)
    add_threshold_outcome(inr_df, "inr40_48_168", ">=", 4.0, 48.0, 168.0, 50.0)

    # 5. IV Heparin -> [24, 96h] aPTT >100s + Hgb drop >=2.0 g/dL (<= exit_hr!)
    add_threshold_outcome(aptt_df, "aptt100_96", ">", 100.0, 24.0, 96.0, 26.0)
    hgb_post = hgb_df[(hgb_df["hrs"] >= 24.0) & (hgb_df["hrs"] <= 96.0) & (hgb_df["hrs"] <= hgb_df["hadm_id"].map(exit_map) + 1e-9)].copy()
    hgb_post = hgb_post.merge(coh_idx[["base_hgb"]], left_on="hadm_id", right_index=True, how="inner")
    hgb_post["drop2"] = (hgb_post["base_hgb"] - hgb_post["valuenum"]) >= 2.0
    hgb_ev = hgb_post[hgb_post["drop2"]].groupby("hadm_id")["hrs"].min()
    coh_idx["ev_hgbdrop2_96"] = coh_idx.index.isin(set(hgb_ev.index)).astype(np.int8)
    coh_idx["hr_hgbdrop2_96"] = hgb_ev
    coh_idx["ntest_hgb_96"] = hgb_post.groupby("hadm_id").size().reindex(coh_idx.index).fillna(0).astype(np.int16)

    # 6. Insulin -> [24, 72h] Any biochemical hypoglycemia <70 & ADA Level 2 <54
    add_threshold_outcome(glu_all, "hypo70_72", "<", 70.0, 24.0, 72.0, 26.0)
    add_threshold_outcome(glu_all, "hypo54_72", "<", 54.0, 24.0, 72.0, 26.0)
    # Flag hyperkalemia rescue in [-6, 24h): BOTH full (Admin+Rx) and strictly Rx-only (zero eMAR leakage for Pillar 4 holdout!)
    max_k24 = k_df[(k_df["hrs"] >= -6.0) & (k_df["hrs"] < 24.0)].groupby("hadm_id")["valuenum"].max()
    coh_idx["hyperk_ins_rescue_24h"] = (
        (max_k24.reindex(coh_idx.index).fillna(0) >= 5.5)
        & ((coh_idx["d50w_given_24h"] == 1) | (coh_idx["insulin_iv_24h"] == 1))
    ).astype(np.int8)
    coh_idx["hyperk_ins_rescue_rx_24h"] = (
        (max_k24.reindex(coh_idx.index).fillna(0) >= 5.5)
        & ((coh_idx["d50w_rx_24h"] == 1) | (coh_idx["insulin_iv_rx_24h"] == 1))
    ).astype(np.int8)

    # 7. KCl Replacement -> [24, 72h] KDIGO Hyperkalemia >=5.5 & >=6.0
    add_threshold_outcome(k_df, "hyperk55_72", ">=", 5.5, 24.0, 72.0, 26.0)
    add_threshold_outcome(k_df, "hyperk60_72", ">=", 6.0, 24.0, 72.0, 26.0)

    out_df = coh_idx.reset_index()
    out_path = OUT_DIR / "mimic4_v2_cohort.parquet"
    out_df.to_parquet(out_path, index=False)

    meta = {
        "build_version": "2.1.2",
        "n_rows": len(out_df),
        "n_patients": int(out_df["subject_id"].nunique()),
        "n_high_emar_2017_plus": int(out_df["in_high_emar_era"].sum()),
        "n_holdout_2020_2022_strict": int(out_df["in_holdout_2020_2022_strict"].sum()),
        "n_low_emar_le2013": int(out_df["in_low_emar_le2013"].sum()),
        "n_recovered_null_hadm_ed_labs": n_rec,
        "n_kcl_maint_iv_72h_hi": int(out_df.loc[out_df["in_high_emar_era"] == 1, "kcl_maint_iv_72h"].sum()),
        "min_exit_hr": round(float(out_df["exit_hr"].min()), 3),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (OUT_DIR / "mimic4_v2_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"[MIMIC-IV v2] COMPLETE! Saved {out_path} ({len(out_df):,} rows, {out_df.shape[1]} cols) in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
