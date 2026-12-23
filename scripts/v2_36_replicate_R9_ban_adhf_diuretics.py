"""
Pillar 5 — Rescued Tier-A Study R9 (`PMC13445343`, Am Heart J Plus 2026,
nuel-otabormd/BAN-ADHF-Validation, commit 4579d77ef309b8086cd0bcff27f2975592976f45).
Title: "Predicting diuretic efficiency in critically ill patients with acute decompensated heart failure:
        External validation of the BAN-ADHF score"

Verbatim SQL translation (`sql/01`..`09`):
  - Stage 1 (Full MIMIC-IV v3.1 Baseline Reproduction):
      * Exact 7-step funnel (`14,614 -> 12,766 -> 4,103 -> 2,862 -> 2,364 -> 1,692 -> 1,505` first ICU stay/hadm_id)!
      * Exact 8-component BAN-ADHF score (0-26 pts: Creatinine, BUN, NT-proBNP, DBP, Home Diuretic NLP,
        AFib [ICD+ED+ICU], HTN, Prior 12m HF Hospitalization).
      * Published outcomes: Diuretic Resistance (24h UOP <= 3,000 mL), 24h & 72h Diuretic Efficiency (mL / mg IV loop diuretic),
        BAN-ADHF AUROC for Diuretic Resistance & Spearman rho with Diuretic Efficiency!
  - Stage 2 (Conservative High-eMAR Strict `adm_yr_lo >= 2017` + Standalone Cross-Boundary):
      * Starting from exposure-independent Step 5 ADHF ICU population (`med_section` + `NT-proBNP` + `top-5 ADHF dx`):
          - Arm A' : Author verbatim `icu.inputevents` ONLY (`221794 Furosemide`, `228340 Furosemide Conc`, `229639 Bumetanide`,
                     NO Rewritten exclusion, misses ALL IV-push loop diuretics charted only in `hosp.emar`!)
          - Arm B  : Independent clean `hosp.emar` ONLY (IV Furosemide/Bumetanide, 10-action whitelist, `emar_detail.dose_given`)
          - Arm C  : `rx2mar v2.1.2` reconciled union (`icu.inputevents` excl `Rewritten` UNION non-duplicated `hosp.emar` IV push
                     doses where `emar` event is >15 min from any `inputevents` start, `<= exit_time`, excl L1 noise!)
          - Arm D  : Auxiliary `hosp.prescriptions` IV loop diuretics ONLY (cohort eligibility check!)
      * Quantifies:
          1. Step-6 Cohort Eligibility Churn (how many IV-diuretic-treated ADHF ICU stays are MISSED by `icu.inputevents`-only `Arm A'` vs `Arm B` / `Arm C` / `Arm D`!)
          2. 24h & 72h IV Furosemide-Equivalent Dose & Diuretic Efficiency (`mL / mg`) Shift on `S_common`!
          3. BAN-ADHF Score AUROC (Diuretic Resistance) & Spearman rho (Diuretic Efficiency) with `B=1,000` paired `subject_id` cluster bootstrap!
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
from scipy import stats
from sklearn.metrics import roc_auc_score, cohen_kappa_score

warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role, resolve_route_category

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


def extract_home_diuretic_mg(med_sec: str) -> float:
    if not isinstance(med_sec, str) or not med_sec.strip():
        return 0.0
    low = med_sec.lower()
    tot = 0.0
    m_f = re.search(r"(?:furosemide|lasix)\s*(\d+)\s*mg", low)
    if m_f:
        mult = 2.0 if re.search(r"(?:furosemide|lasix)\s*\d+\s*mg[^.]{0,30}(?:bid|twice|2\s*times)", low) else 1.0
        tot += float(m_f.group(1)) * mult
    m_t = re.search(r"torsemide\s*(\d+)\s*mg", low)
    if m_t:
        mult = 2.0 if re.search(r"torsemide\s*\d+\s*mg[^.]{0,30}(?:bid|twice|2\s*times)", low) else 1.0
        tot += float(m_t.group(1)) * mult * 4.0
    m_b = re.search(r"(?:bumetanide|bumex)\s*(\d+(?:\.\d+)?)\s*mg", low)
    if m_b:
        mult = 2.0 if re.search(r"(?:bumetanide|bumex)\s*\d+(?:\.\d+)?\s*mg[^.]{0,30}(?:bid|twice|2\s*times)", low) else 1.0
        tot += float(m_b.group(1)) * mult * 80.0
    return tot


def load_r9_step5_and_arms():
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '512MB';")

    # 1. Exact Steps 1-5 materialized cleanly in TEMP TABLEs (avoids 3.3GB TOAST scan on discharge & rows=1 nested loops!)
    cur.execute("""
        DROP TABLE IF EXISTS tmp_r9_step3;
        CREATE TEMP TABLE tmp_r9_step3 AS
        WITH step1 AS (
            SELECT DISTINCT
                i.stay_id, i.hadm_id, i.subject_id, i.first_careunit,
                i.intime AS icu_intime, i.outtime AS icu_outtime,
                a.admittime, a.dischtime, a.deathtime, a.hospital_expire_flag,
                LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time,
                p.gender, p.anchor_age, p.anchor_year, p.anchor_year_group,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi
            FROM mimiciv_icu.icustays i
            JOIN mimiciv_hosp.admissions a ON i.hadm_id = a.hadm_id
            JOIN mimiciv_hosp.patients p ON i.subject_id = p.subject_id
            JOIN mimiciv_hosp.diagnoses_icd dx ON a.hadm_id = dx.hadm_id
            WHERE i.first_careunit IN (
                'Coronary Care Unit (CCU)', 'Cardiac Vascular Intensive Care Unit (CVICU)',
                'Medical Intensive Care Unit (MICU)', 'Medical/Surgical Intensive Care Unit (MICU/SICU)'
            )
              AND dx.seq_num <= 5
              AND (
                  (TRIM(dx.icd_code) IN ('I5021','I5023','I5031','I5033','I5041','I5043','J810') AND dx.icd_version = 10)
                  OR (TRIM(dx.icd_code) IN ('42821','42823','42831','42833','42841','42843') AND dx.icd_version = 9)
              )
        )
        SELECT DISTINCT s.*
        FROM step1 s
        JOIN mimiciv_derived.cardiac_marker cm ON s.hadm_id = cm.hadm_id
        WHERE cm.ntprobnp IS NOT NULL;
        ANALYZE tmp_r9_step3;
    """)
    cur.execute("""
        DROP TABLE IF EXISTS tmp_r9_step5;
        CREATE TEMP TABLE tmp_r9_step5 AS
        SELECT DISTINCT ON (s.stay_id)
            s.*,
            d.text AS discharge_text
        FROM tmp_r9_step3 s
        JOIN mimiciv_note.discharge d ON s.hadm_id = d.hadm_id
        ORDER BY s.stay_id, d.charttime ASC;
        ANALYZE tmp_r9_step5;
    """)

    sql = """
    WITH step5 AS (SELECT * FROM tmp_r9_step5),
    -- First admission labs (Cr, BUN, NT-proBNP)
    f_cr AS (
        SELECT DISTINCT ON (c.hadm_id) c.hadm_id, ch.creatinine
        FROM (SELECT DISTINCT hadm_id FROM step5) c
        JOIN mimiciv_derived.chemistry ch ON c.hadm_id = ch.hadm_id
        WHERE ch.creatinine IS NOT NULL ORDER BY c.hadm_id, ch.charttime ASC
    ),
    f_bun AS (
        SELECT DISTINCT ON (c.hadm_id) c.hadm_id, ch.bun
        FROM (SELECT DISTINCT hadm_id FROM step5) c
        JOIN mimiciv_derived.chemistry ch ON c.hadm_id = ch.hadm_id
        WHERE ch.bun IS NOT NULL ORDER BY c.hadm_id, ch.charttime ASC
    ),
    f_bnp AS (
        SELECT DISTINCT ON (c.hadm_id) c.hadm_id, cm.ntprobnp
        FROM (SELECT DISTINCT hadm_id FROM step5) c
        JOIN mimiciv_derived.cardiac_marker cm ON c.hadm_id = cm.hadm_id
        WHERE cm.ntprobnp IS NOT NULL ORDER BY c.hadm_id, cm.charttime ASC
    ),
    dbp_ed_t AS (
        SELECT DISTINCT ON (s.stay_id) s.stay_id, t.dbp
        FROM step5 s
        JOIN mimiciv_ed.edstays e ON s.subject_id = e.subject_id AND s.hadm_id = e.hadm_id
        JOIN mimiciv_ed.triage t ON e.stay_id = t.stay_id
        WHERE t.dbp BETWEEN 20 AND 200 ORDER BY s.stay_id, e.intime ASC
    ),
    dbp_ed_v AS (
        SELECT DISTINCT ON (s.stay_id) s.stay_id, v.dbp
        FROM step5 s
        JOIN mimiciv_ed.edstays e ON s.subject_id = e.subject_id AND s.hadm_id = e.hadm_id
        JOIN mimiciv_ed.vitalsign v ON e.stay_id = v.stay_id
        WHERE v.dbp BETWEEN 20 AND 200 ORDER BY s.stay_id, v.charttime ASC
    ),
    dbp_icu AS (
        SELECT DISTINCT ON (s.stay_id) s.stay_id, vs.dbp
        FROM step5 s JOIN mimiciv_derived.vitalsign vs ON s.stay_id = vs.stay_id
        WHERE vs.dbp BETWEEN 20 AND 200 ORDER BY s.stay_id, vs.charttime ASC
    ),
    htn AS (
        SELECT DISTINCT d.hadm_id, 1 AS hx_htn
        FROM mimiciv_hosp.diagnoses_icd d
        JOIN (SELECT DISTINCT hadm_id FROM step5) s ON d.hadm_id = s.hadm_id
        WHERE TRIM(d.icd_code) ~ '^(I1[012356]|40[1-5])'
    ),
    afib_icd AS (
        SELECT DISTINCT d.hadm_id, 1 AS af_icd
        FROM mimiciv_hosp.diagnoses_icd d
        JOIN (SELECT DISTINCT hadm_id FROM step5) s ON d.hadm_id = s.hadm_id
        WHERE (TRIM(d.icd_code) LIKE 'I48%%' AND d.icd_version = 10) OR (TRIM(d.icd_code) LIKE '4273%%' AND d.icd_version = 9)
    ),
    afib_ed AS (
        SELECT DISTINCT e.hadm_id, 1 AS af_ed
        FROM mimiciv_ed.vitalsign v JOIN mimiciv_ed.edstays e ON v.stay_id = e.stay_id
        JOIN (SELECT DISTINCT hadm_id FROM step5) s ON e.hadm_id = s.hadm_id
        WHERE LOWER(COALESCE(v.rhythm, '')) IN ('atrial fibrillation','afib','af','atrial flutter')
    ),
    afib_icu AS (
        SELECT DISTINCT s.hadm_id, 1 AS af_icu
        FROM step5 s JOIN mimiciv_derived.rhythm r ON s.subject_id = r.subject_id
        WHERE r.charttime BETWEEN s.icu_intime AND s.icu_outtime
          AND (LOWER(COALESCE(r.heart_rhythm, '')) LIKE '%%af (%%' OR LOWER(COALESCE(r.heart_rhythm, '')) LIKE '%%atrial fib%%')
    ),
    prior_hf AS (
        SELECT DISTINCT s.hadm_id, 1 AS prior_hf_12m
        FROM step5 s
        JOIN mimiciv_hosp.admissions prev ON s.subject_id = prev.subject_id AND prev.hadm_id <> s.hadm_id
         AND prev.dischtime < s.admittime AND prev.dischtime >= s.admittime - INTERVAL '365 DAY'
        JOIN mimiciv_hosp.diagnoses_icd dx ON prev.hadm_id = dx.hadm_id
        WHERE (TRIM(dx.icd_code) LIKE 'I50%%' AND dx.icd_version = 10) OR (TRIM(dx.icd_code) LIKE '428%%' AND dx.icd_version = 9)
    ),
    uop72 AS (
        SELECT s.stay_id, SUM(uo.urineoutput) AS uo_72h
        FROM step5 s JOIN mimiciv_derived.urine_output uo ON s.stay_id = uo.stay_id
        WHERE uo.charttime >= s.icu_intime AND uo.charttime < s.icu_intime + INTERVAL '72 HOUR'
        GROUP BY s.stay_id
    )
    SELECT
        s.*,
        cr.creatinine, bn.bun, bnp.ntprobnp,
        COALESCE(dt.dbp, dv.dbp, di.dbp) AS dbp,
        COALESCE(ht.hx_htn, 0) AS hx_htn,
        CASE WHEN COALESCE(ai.af_icd,0)=1 OR COALESCE(ae.af_ed,0)=1 OR COALESCE(ac.af_icu,0)=1 THEN 1 ELSE 0 END AS hx_afib,
        COALESCE(ph.prior_hf_12m, 0) AS prior_hf_12m,
        COALESCE(u24.urineoutput, 0) AS uo_24h,
        COALESCE(u72.uo_72h, 0) AS uo_72h,
        EXTRACT(EPOCH FROM (s.icu_outtime - s.icu_intime))/3600.0 AS icu_los_hr
    FROM step5 s
    LEFT JOIN f_cr cr ON s.hadm_id = cr.hadm_id
    LEFT JOIN f_bun bn ON s.hadm_id = bn.hadm_id
    LEFT JOIN f_bnp bnp ON s.hadm_id = bnp.hadm_id
    LEFT JOIN dbp_ed_t dt ON s.stay_id = dt.stay_id
    LEFT JOIN dbp_ed_v dv ON s.stay_id = dv.stay_id
    LEFT JOIN dbp_icu di ON s.stay_id = di.stay_id
    LEFT JOIN htn ht ON s.hadm_id = ht.hadm_id
    LEFT JOIN afib_icd ai ON s.hadm_id = ai.hadm_id
    LEFT JOIN afib_ed ae ON s.hadm_id = ae.hadm_id
    LEFT JOIN afib_icu ac ON s.hadm_id = ac.hadm_id
    LEFT JOIN prior_hf ph ON s.hadm_id = ph.hadm_id
    LEFT JOIN mimiciv_derived.first_day_urine_output u24 ON s.stay_id = u24.stay_id
    LEFT JOIN uop72 u72 ON s.stay_id = u72.stay_id
    ORDER BY s.subject_id ASC, s.hadm_id ASC, s.icu_intime ASC
    """
    cur.execute(sql)
    df = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])
    # Extract verbatim `med_section` (0-1000 chars after header, split before 'Discharge Medications') in Python!
    def _extract_med_sec(txt):
        if not isinstance(txt, str):
            return None
        m = re.search(r"Medications on Admission[:\s]*(.{0,1000})", txt, re.I | re.S)
        if not m:
            m = re.search(r"Preadmission Medication[^\n]*[:\s]*(.{0,1000})", txt, re.I | re.S)
        if not m:
            return None
        return m.group(1).split("Discharge Medications")[0]
    df["med_section"] = df["discharge_text"].apply(_extract_med_sec)
    df = df.dropna(subset=["med_section"]).drop(columns=["discharge_text"]).reset_index(drop=True)
    # Compute BAN-ADHF total score (exact 0-26 pts!)
    df["home_diur_furo_eq"] = df["med_section"].apply(extract_home_diuretic_mg)
    pts_cr = np.where(df["creatinine"].isna() | (df["creatinine"] < 1.2), 0, np.where(df["creatinine"] < 1.6, 2, 4))
    pts_bun = np.where(df["bun"].isna() | (df["bun"] < 20), 0, np.where(df["bun"] < 40, 2, 3))
    pts_bnp = np.where(df["ntprobnp"].isna() | (df["ntprobnp"] < 5000), 0, np.where(df["ntprobnp"] <= 12000, 2, 4))
    pts_dbp = np.where(df["dbp"].isna() | (df["dbp"] >= 60), 0, np.where(df["dbp"] >= 50, 1, 3))
    pts_hd = np.where(df["home_diur_furo_eq"] < 120, 0, np.where(df["home_diur_furo_eq"] < 250, 3, 6))
    df["ban_adhf_score"] = pts_cr + pts_bun + pts_bnp + pts_dbp + pts_hd + 2 * df["hx_afib"] + 3 * df["hx_htn"] + df["prior_hf_12m"]
    df["diuretic_resistance"] = (df["uo_24h"] <= 3000.0).astype(int)

    stay_ids = df["stay_id"].tolist()
    hadm_ids = df["hadm_id"].unique().tolist()

    # 2. Extract IV Loop Diuretic Events across ALL 4 sources (ICU inputevents, eMAR, Prescriptions)!
    # (a) ICU inputevents (`221794, 228340` Furosemide, `229639` Bumetanide x40) — include endtime for boundary proration!
    cur.execute("""
        SELECT ie.stay_id, ie.hadm_id, ie.itemid, ie.starttime, ie.endtime, ie.amount, ie.amountuom,
               COALESCE(ie.statusdescription, '') AS statusdescription
        FROM mimiciv_icu.inputevents ie
        WHERE ie.stay_id = ANY(%s)
          AND ie.itemid IN (221794, 228340, 229639)
    """, (stay_ids,))
    icu_ev = pd.DataFrame(cur.fetchall(), columns=["stay_id", "hadm_id", "itemid", "ev_time", "end_time", "amount", "amountuom", "statusdescription"])
    icu_ev["furo_eq_mg"] = np.where(icu_ev["itemid"] == 229639, pd.to_numeric(icu_ev["amount"], errors="coerce") * 40.0, pd.to_numeric(icu_ev["amount"], errors="coerce"))
    icu_ev["furo_eq_mg"] = icu_ev["furo_eq_mg"].fillna(0.0)

    # (b) eMAR IV Furosemide / Bumetanide (index-backed via emar_idx04 & emar_detail_idx01!)
    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
    diur_meds = [r[0] for r in cur.fetchall() if re.search(r"furosemide|lasix|bumetanide|bumex", r[0], re.I)]
    union_evts = sorted(set(ARM_B_EMAR_GIVEN) | set(RX2MAR_EMAR_GIVEN))
    cur.execute("""
        WITH cand AS MATERIALIZED (
            SELECT e.hadm_id, e.emar_id, e.charttime, e.medication, e.event_txt, e.pharmacy_id
            FROM mimiciv_hosp.emar e
            WHERE e.medication = ANY(%s)
              AND e.hadm_id = ANY(%s)
              AND e.event_txt = ANY(%s)
        ),
        det AS (
            SELECT
                d.emar_id,
                MAX(NULLIF(TRIM(d.route), '')) AS d_route,
                STRING_AGG(DISTINCT NULLIF(TRIM(d.product_description), ''), ' | ') AS prod_desc,
                STRING_AGG(DISTINCT NULLIF(TRIM(d.administration_type), ''), ' | ') AS admin_type,
                SUM(CASE WHEN d.dose_given ~ '^[0-9]+(\\.[0-9]+)?$' AND LOWER(COALESCE(d.dose_given_unit, '')) = 'mg' THEN d.dose_given::numeric ELSE 0 END) AS sum_mg
            FROM mimiciv_hosp.emar_detail d
            JOIN cand c ON d.pharmacy_id = c.pharmacy_id AND d.emar_id = c.emar_id
            GROUP BY d.emar_id
        )
        SELECT c.hadm_id, c.emar_id, c.charttime, c.medication, c.event_txt,
               COALESCE(d.d_route, ph.route, '') AS route,
               COALESCE(d.prod_desc, '') AS prod_desc,
               COALESCE(d.admin_type, '') AS admin_type,
               COALESCE(d.sum_mg, 0) AS dose_mg
        FROM cand c
        LEFT JOIN det d ON c.emar_id = d.emar_id
        LEFT JOIN mimiciv_hosp.pharmacy ph ON c.pharmacy_id = ph.pharmacy_id
    """, (diur_meds, hadm_ids, union_evts))
    em_ev = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "emar_id", "ev_time", "medication", "event_txt", "route", "prod_desc", "admin_type", "dose_mg"])

    # (c) Auxiliary `hosp.prescriptions` IV loop diuretics
    cur.execute("""
        SELECT DISTINCT pr.hadm_id, pr.starttime, pr.stoptime, pr.drug, pr.route
        FROM mimiciv_hosp.prescriptions pr
        WHERE pr.hadm_id = ANY(%s)
          AND LOWER(COALESCE(pr.drug, '')) ~ '(furosemide|lasix|bumetanide|bumex)'
          AND UPPER(COALESCE(pr.route, '')) IN ('IV', 'IV DRIP', 'IV BOLUS', 'IVP', 'IVPB')
    """, (hadm_ids,))
    rx_ev = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "starttime", "stoptime", "drug", "route"])
    conn.close()

    # Classify eMAR rows via production `rx2mar v2.1.2`!
    if len(em_ev):
        for col in ("medication", "route", "prod_desc", "admin_type"):
            em_ev[col] = em_ev[col].fillna("")
        u = em_ev[["medication", "route", "prod_desc", "admin_type"]].drop_duplicates().copy()
        u["rx2_role"] = [classify_clinical_role(r.medication, r.route, r.prod_desc, admin_type=r.admin_type) for r in u.itertuples()]
        u["rx2_route"] = [resolve_route_category(r.route, r.prod_desc, r.medication, False, admin_type=r.admin_type) for r in u.itertuples()]
        em_ev = em_ev.merge(u, on=["medication", "route", "prod_desc", "admin_type"], how="left")
        em_ev["dose_mg"] = em_ev["dose_mg"].astype(float)
        em_ev["is_bumex"] = em_ev["medication"].str.lower().str.contains("bumetanide|bumex")
        em_ev["furo_eq_mg"] = np.where(em_ev["is_bumex"], em_ev["dose_mg"] * 40.0, em_ev["dose_mg"])
        em_ev["is_arm_b"] = em_ev["event_txt"].isin(set(ARM_B_EMAR_GIVEN)) & em_ev["route"].str.upper().isin(["IV", "IV DRIP", "IV BOLUS", "IVP", "IVPB"])
        em_ev["is_arm_c_iv"] = em_ev["event_txt"].isin(set(RX2MAR_EMAR_GIVEN)) & (em_ev["rx2_role"] == "therapeutic") & (em_ev["rx2_route"] == "iv")
    return df, icu_ev, em_ev, rx_ev


def _sum_window_prorated(ev: pd.DataFrame, win_hr: float) -> pd.Series:
    """Prorate continuous infusions (`end_rel_h > rel_h`) linearly across [0, win_hr); point doses use start time."""
    if ev.empty:
        return pd.Series(dtype=float)
    s = ev["rel_h"].to_numpy(dtype=float)
    e = ev["end_rel_h"].to_numpy(dtype=float) if "end_rel_h" in ev.columns else s.copy()
    e = np.where(np.isfinite(e) & (e > s), e, s)
    amt = ev["furo_eq_mg"].to_numpy(dtype=float)
    is_inf = (e - s) > 1e-6
    ov = np.maximum(0.0, np.minimum(e, win_hr) - np.maximum(s, 0.0))
    frac = np.where(is_inf, ov / np.maximum(e - s, 1e-9), np.where((s >= 0.0) & (s < win_hr), 1.0, 0.0))
    contrib = amt * frac
    tmp = pd.DataFrame({"stay_id": ev["stay_id"].to_numpy(), "mg": contrib})
    tmp = tmp[tmp["mg"] > 0]
    return tmp.groupby("stay_id")["mg"].sum()


def attach_diuretic_arms(df: pd.DataFrame, icu_ev: pd.DataFrame, em_ev: pd.DataFrame, rx_ev: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Computes stay-level any-IV-diuretic flags AND 24h/72h furosemide-equivalent doses (both start-attributed and boundary-prorated) for Arms A', B, C, and D."""
    d = df.copy()
    stay_meta = d[["stay_id", "hadm_id", "icu_intime", "icu_outtime", "exit_time"]].copy()

    # Arm A': Author verbatim `icu.inputevents` (any stay_id match, NO Rewritten excl!)
    m_a = icu_ev.merge(stay_meta[["stay_id", "icu_intime"]], on="stay_id", how="inner")
    m_a["rel_h"] = (pd.to_datetime(m_a["ev_time"]) - pd.to_datetime(m_a["icu_intime"])).dt.total_seconds() / 3600.0
    m_a["end_rel_h"] = (pd.to_datetime(m_a["end_time"]) - pd.to_datetime(m_a["icu_intime"])).dt.total_seconds() / 3600.0
    any_a = set(m_a["stay_id"])
    d24_a = m_a[(m_a["rel_h"] >= 0) & (m_a["rel_h"] < 24)].groupby("stay_id")["furo_eq_mg"].sum()
    d72_a = m_a[(m_a["rel_h"] >= 0) & (m_a["rel_h"] < 72)].groupby("stay_id")["furo_eq_mg"].sum()
    d24_a_pr = _sum_window_prorated(m_a, 24.0)
    d72_a_pr = _sum_window_prorated(m_a, 72.0)

    # Arm B: Independent clean `hosp.emar` ONLY (in ICU stay [icu_intime, icu_outtime])
    m_b = em_ev[em_ev["is_arm_b"]].merge(stay_meta, on="hadm_id", how="inner")
    m_b = m_b[(m_b["ev_time"] >= m_b["icu_intime"]) & (m_b["ev_time"] <= m_b["icu_outtime"])].copy()
    m_b["rel_h"] = (pd.to_datetime(m_b["ev_time"]) - pd.to_datetime(m_b["icu_intime"])).dt.total_seconds() / 3600.0
    any_b = set(m_b["stay_id"])
    d24_b = m_b[(m_b["rel_h"] >= 0) & (m_b["rel_h"] < 24)].groupby("stay_id")["furo_eq_mg"].sum()
    d72_b = m_b[(m_b["rel_h"] >= 0) & (m_b["rel_h"] < 72)].groupby("stay_id")["furo_eq_mg"].sum()

    # Arm C: rx2mar v2.1.2 reconciled union (`icu.inputevents` clean excl Rewritten & amount>0 + non-duplicated `hosp.emar` IV events >15 min from same-ingredient ICU event, <= exit_time!)
    m_c_icu = m_a[(m_a["statusdescription"] != "Rewritten") & (m_a["furo_eq_mg"] > 0)].copy()
    m_c_icu = m_c_icu.merge(stay_meta[["stay_id", "exit_time"]], on="stay_id", how="left")
    m_c_icu = m_c_icu[m_c_icu["ev_time"] <= m_c_icu["exit_time"]].copy()
    m_c_icu["is_bumex"] = (m_c_icu["itemid"] == 229639)

    m_c_em = em_ev[em_ev["is_arm_c_iv"]].merge(stay_meta, on="hadm_id", how="inner")
    m_c_em = m_c_em[(m_c_em["ev_time"] >= m_c_em["icu_intime"]) & (m_c_em["ev_time"] <= m_c_em["icu_outtime"]) & (m_c_em["ev_time"] <= m_c_em["exit_time"])].copy()
    m_c_em["rel_h"] = (pd.to_datetime(m_c_em["ev_time"]) - pd.to_datetime(m_c_em["icu_intime"])).dt.total_seconds() / 3600.0
    m_c_em["end_rel_h"] = m_c_em["rel_h"]

    # Deduplicate eMAR doses that echo a same-ingredient ICU inputevents timestamp within ±15 minutes on the same stay!
    # Also log exact dose-agreement diagnostics across echo candidates!
    icu_by_key = {}
    for (sid, ib), grp in m_c_icu.groupby(["stay_id", "is_bumex"]):
        icu_by_key[(sid, bool(ib))] = (grp["rel_h"].to_numpy(dtype=float), grp["furo_eq_mg"].to_numpy(dtype=float))
    keep_em = []
    n_echo_tot, n_echo_pos_dose, n_echo_gt10pct = 0, 0, 0
    for r in m_c_em.itertuples(index=False):
        tup = icu_by_key.get((r.stay_id, bool(r.is_bumex)))
        if tup is None or len(tup[0]) == 0:
            keep_em.append(True)
        else:
            dt = np.abs(tup[0] - r.rel_h)
            j = int(np.argmin(dt))
            if dt[j] <= 0.25:
                n_echo_tot += 1
                if r.furo_eq_mg > 0 and tup[1][j] > 0:
                    n_echo_pos_dose += 1
                    if abs(r.furo_eq_mg - tup[1][j]) / tup[1][j] > 0.10:
                        n_echo_gt10pct += 1
                keep_em.append(False)
            else:
                keep_em.append(True)
    m_c_em_uniq = m_c_em[keep_em].copy()

    any_c = set(m_c_icu["stay_id"]) | set(m_c_em_uniq["stay_id"])
    m_c_all = pd.concat([m_c_icu[["stay_id", "rel_h", "end_rel_h", "furo_eq_mg"]], m_c_em_uniq[["stay_id", "rel_h", "end_rel_h", "furo_eq_mg"]]], ignore_index=True)
    d24_c = m_c_all[(m_c_all["rel_h"] >= 0) & (m_c_all["rel_h"] < 24)].groupby("stay_id")["furo_eq_mg"].sum()
    d72_c = m_c_all[(m_c_all["rel_h"] >= 0) & (m_c_all["rel_h"] < 72)].groupby("stay_id")["furo_eq_mg"].sum()
    d24_c_pr = _sum_window_prorated(m_c_all, 24.0)
    d72_c_pr = _sum_window_prorated(m_c_all, 72.0)

    # Arm D (Auxiliary): `hosp.prescriptions` IV loop diuretics overlapping ICU stay
    m_d = rx_ev.merge(stay_meta, on="hadm_id", how="inner")
    m_d = m_d[(m_d["starttime"] <= m_d["icu_outtime"]) & (m_d["stoptime"].fillna(m_d["starttime"]) >= m_d["icu_intime"])]
    any_d = set(m_d["stay_id"])

    d["has_iv_A"] = d["stay_id"].isin(any_a).astype(int)
    d["has_iv_B"] = d["stay_id"].isin(any_b).astype(int)
    d["has_iv_C"] = d["stay_id"].isin(any_c).astype(int)
    d["has_iv_D"] = d["stay_id"].isin(any_d).astype(int)
    for tag, s24, s72 in [
        ("A", d24_a, d72_a), ("B", d24_b, d72_b), ("C", d24_c, d72_c),
        ("A_prorated", d24_a_pr, d72_a_pr), ("C_prorated", d24_c_pr, d72_c_pr),
    ]:
        d[f"dose24_{tag}"] = d["stay_id"].map(s24).fillna(0.0)
        d[f"dose72_{tag}"] = d["stay_id"].map(s72).fillna(0.0)
        d[f"de24_{tag}"] = np.where(d[f"dose24_{tag}"] > 0, d["uo_24h"] / d[f"dose24_{tag}"], np.nan)
        d[f"de72_{tag}"] = np.where(d[f"dose72_{tag}"] > 0, d["uo_72h"] / d[f"dose72_{tag}"], np.nan)
    diag = {
        "n_echo_total": n_echo_tot,
        "n_echo_pos_dose": n_echo_pos_dose,
        "n_echo_dose_gt10pct_diff": n_echo_gt10pct,
        "n_icu_cross_24h": int(((m_c_icu["rel_h"] < 24.0) & (m_c_icu["end_rel_h"] > 24.0)).sum()),
        "n_icu_cross_72h": int(((m_c_icu["rel_h"] < 72.0) & (m_c_icu["end_rel_h"] > 72.0)).sum()),
    }
    return d, diag


def _q1_auroc(scores: np.ndarray, de_vals: np.ndarray) -> float:
    if len(de_vals) < 20:
        return np.nan
    q20 = np.percentile(de_vals, 20.0)
    y_q1 = (de_vals <= q20).astype(int)
    if y_q1.sum() <= 0 or y_q1.sum() >= len(y_q1):
        return np.nan
    return float(roc_auc_score(y_q1, scores))


def eval_ban_adhf_cohort(sub: pd.DataFrame, arm_tag: str) -> dict:
    # Deduplicate to first ICU stay per hadm_id (exact `07_final_cohort_complete.sql` L640!)
    c = sub.sort_values(["hadm_id", "icu_intime"]).drop_duplicates("hadm_id", keep="first").copy()
    score = c["ban_adhf_score"].to_numpy(dtype=float)
    y_dr = c["diuretic_resistance"].to_numpy(dtype=int)
    auc = float(roc_auc_score(y_dr, score)) if (y_dr.sum() > 0 and y_dr.sum() < len(y_dr)) else np.nan
    has_dose = f"de24_{arm_tag}" in c.columns
    if has_dose:
        de24_col, de72_col = f"de24_{arm_tag}", f"de72_{arm_tag}"
        m24 = c[de24_col].notna()
        m72 = c[de72_col].notna() & (c["icu_los_hr"] >= 72.0)
        rho24 = float(stats.spearmanr(c.loc[m24, "ban_adhf_score"], c.loc[m24, de24_col]).statistic) if m24.sum() >= 10 else np.nan
        rho72 = float(stats.spearmanr(c.loc[m72, "ban_adhf_score"], c.loc[m72, de72_col]).statistic) if m72.sum() >= 10 else np.nan
        auc_q24 = _q1_auroc(c.loc[m24, "ban_adhf_score"].to_numpy(dtype=float), c.loc[m24, de24_col].to_numpy(dtype=float))
        auc_q72 = _q1_auroc(c.loc[m72, "ban_adhf_score"].to_numpy(dtype=float), c.loc[m72, de72_col].to_numpy(dtype=float))
        med_d24 = round(float(c[f"dose24_{arm_tag}"].median()), 1)
        med_de24 = round(float(c.loc[m24, de24_col].median()), 2) if m24.sum() else np.nan
        med_de72 = round(float(c.loc[m72, de72_col].median()), 2) if m72.sum() else np.nan
        n_c24, n_c72 = int(m24.sum()), int(m72.sum())
    else:
        # Arm_D (prescriptions) has order eligibility only — never silently borrow Arm_A doses!
        rho24 = rho72 = auc_q24 = auc_q72 = med_d24 = med_de24 = med_de72 = np.nan
        n_c24, n_c72 = 0, 0
    return {
        "n_stays_step6": len(sub), "n_adm_final": len(c), "n_patients": int(c["subject_id"].nunique()),
        "n_calc_de24": n_c24, "n_calc_de72": n_c72,
        "de_unit": "mL/mg",
        "dr_rate_pct": round(100 * y_dr.mean(), 2),
        "auroc_dr_uo3000": round(auc, 4) if np.isfinite(auc) else np.nan,
        "auroc_q1_de24": round(auc_q24, 4) if np.isfinite(auc_q24) else np.nan,
        "auroc_q1_de72": round(auc_q72, 4) if np.isfinite(auc_q72) else np.nan,
        "median_dose24_mg": med_d24,
        "median_de24_ml_per_mg": med_de24,
        "spearman_rho_de24": round(rho24, 4) if np.isfinite(rho24) else np.nan,
        "median_de72_ml_per_mg": med_de72,
        "spearman_rho_de72": round(rho72, 4) if np.isfinite(rho72) else np.nan,
    }


def main():
    t0 = time.time()
    print("[R9 PMC13445343 v1.5] Extracting BAN-ADHF Step-5 base cohort & 4 IV diuretic arms (+ boundary-prorated sensitivity)...", flush=True)
    raw, icu_ev, em_ev, rx_ev = load_r9_step5_and_arms()
    df, diag = attach_diuretic_arms(raw, icu_ev, em_ev, rx_ev)
    print(f"  Full v3.1 Step-5 ADHF ICU stays: {len(df):,d} (Published Step-5: 2,364) in {time.time()-t0:.1f}s", flush=True)
    print(f"  [R9 Dose Diagnostics] ICU crossing 24h={diag['n_icu_cross_24h']}, 72h={diag['n_icu_cross_72h']} | eMAR-ICU ±15m echoes={diag['n_echo_total']} (pos_dose={diag['n_echo_pos_dose']}, >10% diff={diag['n_echo_dose_gt10pct_diff']})", flush=True)

    # === STAGE 1: VERBATIM FULL v3.1 BASELINE REPRODUCTION (Published: Step-6=1,692, Final=1,505, DE24=1,019, DE72=781) ===
    st1_a = df[df["has_iv_A"] == 1].copy()
    st1_res = eval_ban_adhf_cohort(st1_a, "A")
    print(f"\n=== STAGE 1: BAN-ADHF VERBATIM BASELINE (Published: Step-6=1,692 -> Final=1,505 adm, DE24=1,019, DE72=781) ===")
    print(f"  Reproduced: Step-6={st1_res['n_stays_step6']:,d} -> Final={st1_res['n_adm_final']:,d} adm ({st1_res['n_patients']:,d} pat; calcDE24={st1_res['n_calc_de24']:,d}, calcDE72={st1_res['n_calc_de72']:,d}) | AUROC_Q1(24h/72h)={st1_res['auroc_q1_de24']}/{st1_res['auroc_q1_de72']} | Med DE24={st1_res['median_de24_ml_per_mg']} mL/mg (rho={st1_res['spearman_rho_de24']}) | Med DE72={st1_res['median_de72_ml_per_mg']} mL/mg (rho={st1_res['spearman_rho_de72']})")

    # === STAGE 2: HIGH-eMAR STRICT (>=2017) + CROSS-BOUNDARY STANDALONE ===
    an_a_rows = [{"population": "Stage1_Full_v31", "step5_base_adm": int(df["hadm_id"].nunique()), "arm": "Arm_A", **st1_res}]
    boot_rows, rec_rows = [], []
    for pop_lbl, sub_pop, nb in [
        ("High_eMAR_Strict_ge2017", df[df["adm_yr_lo"] >= 2017].copy(), 1000),
        ("Cross_Boundary_Standalone", df[(df["adm_yr_lo"] < 2017) & (df["adm_yr_hi"] >= 2017)].copy(), 500),
    ]:
        base_adm = sub_pop.sort_values(["hadm_id", "icu_intime"]).drop_duplicates("hadm_id", keep="first").reset_index(drop=True)
        for ak in ("A", "B", "C", "D"):
            res = eval_ban_adhf_cohort(sub_pop[sub_pop[f"has_iv_{ak}"] == 1], ak)
            an_a_rows.append({"population": pop_lbl, "step5_base_adm": len(base_adm), "arm": f"Arm_{ak}", **res})
        # Also export boundary-prorated infusion sensitivity for Arms A & C!
        for ak in ("A", "C"):
            res_pr = eval_ban_adhf_cohort(sub_pop[sub_pop[f"has_iv_{ak}"] == 1], f"{ak}_prorated")
            an_a_rows.append({"population": f"{pop_lbl}_ProratedInfusion_Sens", "step5_base_adm": len(base_adm), "arm": f"Arm_{ak}", **res_pr})

        for plbl, c0, c1 in [("A_vs_B", "has_iv_A", "has_iv_B"), ("A_vs_C", "has_iv_A", "has_iv_C"), ("B_vs_C", "has_iv_B", "has_iv_C"), ("D_vs_C", "has_iv_D", "has_iv_C")]:
            v0, v1 = base_adm[c0].to_numpy(), base_adm[c1].to_numpy()
            kap = float(cohen_kappa_score(v0, v1))
            for a0 in (0, 1):
                for a1 in (0, 1):
                    m = (v0 == a0) & (v1 == a1)
                    rec_rows.append({
                        "population": pop_lbl, "population_scope": "First_Step5_Qualifying_ICU_Stay_Per_Admission", "pair": plbl, "cell": f"{a0}{a1}",
                        "n_adm": int(m.sum()), "dr_pct": round(100 * base_adm.loc[m, "diuretic_resistance"].mean(), 2) if m.sum() else np.nan,
                        "cohen_kappa": round(kap, 4),
                    })

        # STRICT COMMON CALCULABLE-ENDPOINT PAIRED BOOTSTRAP (both author start-attributed AND boundary-prorated infusion sensitivity!)
        for scope_lbl, com, hor, sfx in [
            ("Strict_Common_CalcDE24", base_adm[base_adm["de24_A"].notna() & base_adm["de24_B"].notna() & base_adm["de24_C"].notna()].copy().reset_index(drop=True), 24, ""),
            ("Strict_Common_CalcDE72", base_adm[base_adm["de72_A"].notna() & base_adm["de72_B"].notna() & base_adm["de72_C"].notna() & (base_adm["icu_los_hr"] >= 72.0)].copy().reset_index(drop=True), 72, ""),
            ("Strict_Common_CalcDE24_Prorated", base_adm[base_adm["de24_A_prorated"].notna() & base_adm["de24_B"].notna() & base_adm["de24_C_prorated"].notna()].copy().reset_index(drop=True), 24, "_prorated"),
            ("Strict_Common_CalcDE72_Prorated", base_adm[base_adm["de72_A_prorated"].notna() & base_adm["de72_B"].notna() & base_adm["de72_C_prorated"].notna() & (base_adm["icu_los_hr"] >= 72.0)].copy().reset_index(drop=True), 72, "_prorated"),
        ]:
            if len(com) < 30:
                continue
            sgrp = com.groupby("subject_id").indices
            s_list = [sgrp[s] for s in sorted(sgrp.keys())]
            n_s = len(s_list)
            rng = np.random.default_rng(42)
            de_pfx = f"de{hor}"
            col_a = f"{de_pfx}_A{sfx}"
            col_b = f"{de_pfx}_B"
            col_c = f"{de_pfx}_C{sfx}"

            col_map = {"A": col_a, "B": col_b, "C": col_c}

            def metrics_on_idx(idx):
                sub_b = com.iloc[idx]
                sc = sub_b["ban_adhf_score"].to_numpy(dtype=float)
                out = {}
                for ak in ("A", "B", "C"):
                    dv = sub_b[col_map[ak]].to_numpy(dtype=float)
                    out[f"med_de_{ak}"] = float(np.median(dv))
                    out[f"rho_{ak}"] = float(stats.spearmanr(sc, dv).statistic)
                    out[f"auc_q1_{ak}"] = _q1_auroc(sc, dv)
                return out

            pt = metrics_on_idx(np.arange(len(com)))
            contrasts = [
                (f"Delta_MedDE{hor}_B_minus_A_ml_per_mg", "med_de_B", "med_de_A"),
                (f"Delta_MedDE{hor}_C_minus_A_ml_per_mg", "med_de_C", "med_de_A"),
                (f"Delta_MedDE{hor}_C_minus_B_ml_per_mg", "med_de_C", "med_de_B"),
                (f"Delta_Rho{hor}_B_minus_A", "rho_B", "rho_A"),
                (f"Delta_Rho{hor}_C_minus_A", "rho_C", "rho_A"),
                (f"Delta_Rho{hor}_C_minus_B", "rho_C", "rho_B"),
                (f"Delta_Q1AUC{hor}_B_minus_A", "auc_q1_B", "auc_q1_A"),
                (f"Delta_Q1AUC{hor}_C_minus_A", "auc_q1_C", "auc_q1_A"),
                (f"Delta_Q1AUC{hor}_C_minus_B", "auc_q1_C", "auc_q1_B"),
            ]
            b_store = {c[0]: [] for c in contrasts}
            nv, nf = 0, 0
            for _ in range(nb):
                idx = np.concatenate([s_list[i] for i in rng.integers(0, n_s, size=n_s)])
                rb = metrics_on_idx(idx)
                if not all(np.isfinite(rb[k1]) and np.isfinite(rb[k0]) for _, k1, k0 in contrasts):
                    nf += 1; continue
                nv += 1
                for cname, k1, k0 in contrasts:
                    b_store[cname].append(rb[k1] - rb[k0])

            for cname, k1, k0 in contrasts:
                est = pt[k1] - pt[k0]
                lo, hi = np.percentile(b_store[cname], [2.5, 97.5])
                boot_rows.append({
                    "population": pop_lbl, "endpoint_scope": scope_lbl, "n_common_adm": len(com), "n_common_patients": n_s,
                    "contrast": cname, "estimate": round(float(est), 4), "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4),
                    "n_boot_req": nb, "n_boot_valid": nv, "n_boot_failed": nf,
                })

    df_a = pd.DataFrame(an_a_rows)
    df_b = pd.DataFrame(boot_rows)
    df_r = pd.DataFrame(rec_rows)
    df_a.to_csv(OUT_DIR / "R9_PMC13445343_ban_adhf_results.csv", index=False)
    df_b.to_csv(OUT_DIR / "R9_PMC13445343_paired_bootstrap.csv", index=False)
    df_r.to_csv(OUT_DIR / "R9_PMC13445343_reclassification_cells.csv", index=False)

    print("\n=== R9 STAGE 2 RESULTS (High-eMAR Strict >=2017) ===")
    print(df_a[df_a["population"] == "High_eMAR_Strict_ge2017"].to_string(index=False))
    print("\n=== R9 ELIGIBILITY RECLASSIFICATION (High-eMAR Strict, A vs B & A vs C) ===")
    print(df_r[(df_r["population"] == "High_eMAR_Strict_ge2017") & (df_r["pair"].isin(["A_vs_B", "A_vs_C", "B_vs_C"]))].to_string(index=False))
    print("\n=== R9 COMMON-COHORT PAIRED BOOTSTRAP (High-eMAR Strict, B=1,000) ===")
    print(df_b[df_b["population"] == "High_eMAR_Strict_ge2017"].to_string(index=False))
    print(f"\n[R9 Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
