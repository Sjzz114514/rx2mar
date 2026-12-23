"""
Pillar 5 — Post-Execution Fidelity-Corrected Reanalysis of R2 (`PMC13635169`, Nature Communications 2026,
SAFEHR-data/ivos-model-public, commit 6060771ee3a2644f63e75fa5604ee7e6e162c28f).
Title: "Probabilistic forecasting of patient physiology for antibiotic stewardship"

Epistemic Classification (Protocol v1.3 P0-07):
  Stewardship eligibility & tabular LightGBM reanalysis (the published system's primary contribution is
  probabilistic physiological forecasting; LightGBM corresponds to the published tabular comparator).
  Mandatory operational caveat: Prescription-based eligibility incorporates recorded order duration
  (`t_start <= t < t_stop + 36h`), whereas administration-based eligibility reflects time since documented
  administration or infusion completion (`t_dose <= t < t_dose + 36h`). Disagreement therefore combines
  documentation, dosing schedules, initiation/discontinuation, and operational definition of ongoing therapy;
  administration-based eligibility was not independently adjudicated as clinical ground truth.

Protocol v1.3 P0/P1 Fidelity Repairs Applied:
  1. P0-01: Exact frozen ledger Commit SHA (`6060771ee3a2644f63e75fa5604ee7e6e162c28f`).
  2. P0-03: Arm C imports production `DrugOntologyV2` & `classify_clinical_role` (`src/rx2mar/ontology.py`),
     excluding `Documented in O.R. Holding`, Layer-1 `blinded_study_drug` (`Ceftriaxone/Placebo`, `INV-*`),
     and `flush_circuit` (`Vancomycin-Heparin Lock`). Arm B extraction is 100% decoupled from Arm C!
  3. P0-07: Matches verbatim `preprocess.py` L655-829 `antibiotic.sql` vocabulary (including `amphotericin`,
     `anidulafungin`, `bactroban`, `bicillin l-a`, `mupirocin`, `nicazel doxy 30`; excluding non-author additions
     from Arm A'/B/C so source reconciliation is NEVER confounded by vocabulary expansion!); preserves verbatim
     unmodified reversed intervals alongside clamped-interval sensitivity; reproduces author's exact temporal
     test cutoff (`min_real_admittime >= 2019-01-01` -> `adm_yr_lo >= 2019`); decomposes `A+/C-` into 4
     mutually exclusive buckets and `C+/B-` into ICU-required vs eMAR-expansion buckets!
  4. P0-08: Separates Deployment Worklist audit into its own clean CSV (`R2_PMC13635169_ivos_worklist_audit.csv`),
     reports `B48` alongside `C48`, exports standalone Cross-Boundary sensitivity (`adm_yr_lo < 2017 <= adm_yr_hi`),
     runs `B=1,000` paired `subject_id` cluster bootstrap with valid/failed counts, Brier contrasts, and Cohen's kappa!
"""
from __future__ import annotations
import os

import sys
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
import lightgbm as lgb
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, cohen_kappa_score

warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role

OUT_DIR = ROOT / "outputs" / "replication_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")

# EXACT VERBATIM `preprocess.py` L660-815 antibiotic vocabulary (zero omissions, zero extra non-author additions!)
AUTHOR_ABX_REGEX = (
    "(adoxa|ala-tet|alodox|amikacin|amikin|amoxicill|amphotericin|anidulafungin|ancef|clavulanate|"
    "ampicillin|augmentin|avelox|avidoxy|azactam|azithromycin|aztreonam|axetil|bactocill|bactrim|"
    "bactroban|bethkis|biaxin|bicillin l-a|cayston|cefazolin|cedax|cefoxitin|ceftazidime|cefaclor|"
    "cefadroxil|cefdinir|cefditoren|cefepime|cefotan|cefotetan|cefotaxime|ceftaroline|cefpodoxime|"
    "cefpirome|cefprozil|ceftibuten|ceftin|ceftriaxone|cefuroxime|cephalexin|cephalothin|cephapririn|"
    "chloramphenicol|cipro|ciprofloxacin|claforan|clarithromycin|cleocin|clindamycin|cubicin|"
    "dicloxacillin|dirithromycin|doryx|doxycy|duricef|dynacin|ery-tab|eryped|eryc|erythrocin|"
    "erythromycin|factive|flagyl|fortaz|furadantin|garamycin|gentamicin|kanamycin|keflex|kefzol|"
    "ketek|levaquin|levofloxacin|lincocin|linezolid|macrobid|macrodantin|maxipime|mefoxin|"
    "metronidazole|meropenem|methicillin|minocin|minocycline|monodox|monurol|morgidox|moxatag|"
    "moxifloxacin|mupirocin|myrac|nafcillin|neomycin|nicazel doxy 30|nitrofurantoin|norfloxacin|"
    "noroxin|ocudox|ofloxacin|omnicef|oracea|oraxyl|oxacillin|pc pen vk|pce dispertab|panixine|"
    "pediazole|penicillin|periostat|pfizerpen|piperacillin|tazobactam|primsol|proquin|raniclor|"
    "rifadin|rifampin|rocephin|smz-tmp|septra|solodyn|spectracef|streptomycin|sulfadiazine|"
    "sulfamethoxazole|trimethoprim|sulfatrim|sulfisoxazole|suprax|synercid|tazicef|tetracycline|"
    "timentin|tobramycin|unasyn|vancocin|vancomycin|vantin|vibativ|vibra-tabs|vibramycin|zinacef|"
    "zithromax|zosyn|zyvox)"
)

# Strictly IV-only agents within the exact author vocabulary (for rx2mar NULL-pharmacy route resolution)
IV_ONLY_AUTHOR_ABX_REGEX = (
    "(cefepime|piperacillin|tazobactam|zosyn|ceftriaxone|rocephin|cefazolin|ancef|kefzol|"
    "meropenem|aztreonam|ceftazidime|fortaz|cefotaxime|cefoxitin|cefotetan|ceftaroline|"
    "cubicin|gentamicin|tobramycin|amikacin|nafcillin|oxacillin|unasyn|timentin|synercid|"
    "vibativ|amphotericin|anidulafungin)"
)

# Exact ICU inputevents IV antimicrobial itemids matching AUTHOR_ABX_REGEX (excluding Colistin/Ertapenem/Imipenem/Tigecycline/Daptomycin-non-cubicin unless in author list!)
ICU_IV_AUTHOR_ABX_ITEMIDS = [
    225798,  # Vancomycin
    225840,  # Amikacin
    225842,  # Ampicillin
    225843,  # Ampicillin/Sulbactam (Unasyn)
    225845,  # Azithromycin
    225847,  # Aztreonam
    225850,  # Cefazolin
    225851,  # Cefepime
    225853,  # Ceftazidime
    225855,  # Ceftriaxone
    225859,  # Ciprofloxacin
    225860,  # Clindamycin
    225865,  # Doxycycline
    225866,  # Erythromycin
    225875,  # Gentamicin
    225879,  # Levofloxacin
    225881,  # Linezolid
    225883,  # Meropenem
    225884,  # Metronidazole
    225886,  # Moxifloxacin
    225888,  # Nafcillin
    225889,  # Oxacillin
    225890,  # Penicillin G potassium
    225892,  # Piperacillin
    225893,  # Piperacillin/Tazobactam (Zosyn)
    225898,  # Rifampin
    225899,  # Bactrim (SMX/TMP)
    225900,  # Synercid
    225902,  # Tobramycin
    229059,  # Chloramphenicol
    229587,  # Ceftaroline
    225844,  # Amphotericin B
    225848,  # Anidulafungin (if present)
]

ARM_B_EMAR_GIVEN = [
    "Administered", "Started", "Restarted", "Applied",
    "Delayed Administered", "Delayed Started", "Partial Administered",
    "Administered in Other Location", "Started in Other Location",
    "Administered Bolus from IV Drip",
]
RX2MAR_EMAR_GIVEN = sorted(ONT.mimic_given | ONT.mimic_infusion_cont)

TIGHT_CRITERIA = {
    "temp": (96.8, 100.4), "pulse": (41.0, 90.0), "resp_rate": (9.0, 20.0),
    "systolic_bp": (101.0, 219.0), "spo2": (94.0, np.inf),
}
REASONABLE_BOUNDS = {
    "pulse": (10.0, 400.0), "systolic_bp": (0.0, 400.0), "spo2": (60.0, 100.0),
    "resp_rate": (1.0, 99.0), "temp": (50.0, 120.0),
}
VITAL_LABELS = {
    "Temperature Fahrenheit": "temp",
    "Non Invasive Blood Pressure systolic": "systolic_bp",
    "O2 saturation pulseoxymetry": "spo2",
    "Respiratory Rate": "resp_rate",
    "Heart Rate": "pulse",
}


def stage1_temporal_cohort_check(cur) -> dict:
    """Exact Stage-1 verification of author's `min_real_admittime >= 2019-01-01` temporal test cutoff (published: 6,333 test encounters!)."""
    cur.execute("""
        WITH rx_abx_drugs AS MATERIALIZED (
            SELECT drug FROM (SELECT DISTINCT drug FROM mimiciv_hosp.prescriptions WHERE drug IS NOT NULL) d
            WHERE LOWER(drug) ~ %s
              AND LOWER(drug) !~ '(cream|desensitization|ophth oint|gel)'
        ),
        icu_adm AS (
            SELECT
                a.subject_id, a.hadm_id, a.admittime, a.dischtime,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi
            FROM mimiciv_hosp.admissions a
            JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
            WHERE a.hadm_id IN (SELECT DISTINCT hadm_id FROM mimiciv_icu.icustays)
              AND p.anchor_age IS NOT NULL
        ),
        iv_rx AS (
            SELECT DISTINCT pr.hadm_id
            FROM mimiciv_hosp.prescriptions pr
            JOIN rx_abx_drugs rd ON pr.drug = rd.drug
            JOIN icu_adm ia ON pr.hadm_id = ia.hadm_id
            WHERE pr.drug_type <> 'BASE'
              AND pr.route = 'IV'
        )
        SELECT
            COUNT(*) AS total_icu_adm,
            SUM(CASE WHEN ir.hadm_id IS NOT NULL THEN 1 ELSE 0 END) AS iv_rx_all,
            SUM(CASE WHEN ia.adm_yr_lo >= 2019 AND ir.hadm_id IS NOT NULL THEN 1 ELSE 0 END) AS iv_rx_temporal_ge2019,
            SUM(CASE WHEN ia.adm_yr_lo >= 2017 AND ir.hadm_id IS NOT NULL THEN 1 ELSE 0 END) AS iv_rx_hi_strict_ge2017,
            SUM(CASE WHEN ia.adm_yr_lo < 2017 AND ia.adm_yr_hi >= 2017 AND ir.hadm_id IS NOT NULL THEN 1 ELSE 0 END) AS iv_rx_cross_boundary
        FROM icu_adm ia
        LEFT JOIN iv_rx ir ON ia.hadm_id = ir.hadm_id
    """, (AUTHOR_ABX_REGEX,))
    tot, iv_all, iv_ge19, iv_hi, iv_cb = cur.fetchone()
    print(f"\n=== STAGE 1: AUTHOR TEMPORAL COHORT VERIFICATION (Published Nat Commun 2026: 6,333 test encounters >=2019-01-01) ===")
    print(f"  Full v3.1 ICU adm={tot:,d} | IV abx (author vocab)={iv_all:,d} | Temporal test (adm_yr_lo>=2019)={iv_ge19:,d} | High-eMAR Strict (>=2017)={iv_hi:,d} | Cross-Boundary={iv_cb:,d}")
    return {"total_icu_adm": tot, "iv_rx_all": iv_all, "iv_rx_ge2019": iv_ge19, "iv_rx_hi2017": iv_hi, "iv_rx_cb": iv_cb}


def extract_stage2_data():
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '512MB';")

    st1_counts = stage1_temporal_cohort_check(cur)

    # Materialize ALL adm_yr_hi >= 2017 ICU admissions (covers BOTH High-eMAR Strict >=2017 AND Cross-Boundary AND >=2019 temporal test!)
    print("\n[R2 PMC13635169 v1.3] Extracting High-eMAR + Cross-Boundary ICU admissions, decoupled 3 arms, and 5 vital signs...", flush=True)
    cur.execute("""
        CREATE TEMP TABLE tmp_r2_adm AS
        SELECT
            a.subject_id, a.hadm_id, a.admittime, a.dischtime, a.deathtime,
            LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time,
            p.anchor_age, p.gender, a.race,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi
        FROM mimiciv_hosp.admissions a
        JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
        WHERE a.hadm_id IN (SELECT DISTINCT hadm_id FROM mimiciv_icu.icustays)
          AND p.anchor_age IS NOT NULL
          AND (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) >= 2017;
        CREATE UNIQUE INDEX idx_tmp_r2_adm ON tmp_r2_adm (hadm_id);
        ANALYZE tmp_r2_adm;
    """)
    cur.execute("SELECT subject_id, hadm_id, admittime, dischtime, deathtime, exit_time, anchor_age, gender, race, adm_yr_lo, adm_yr_hi FROM tmp_r2_adm ORDER BY subject_id, hadm_id")
    adm_df = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])
    print(f"  Loaded adm_yr_hi>=2017 ICU admissions: {len(adm_df):,d} (Strict>=2017: {(adm_df['adm_yr_lo']>=2017).sum():,d}, Cross-Boundary: {(adm_df['adm_yr_lo']<2017).sum():,d})", flush=True)

    # Arm A': Verbatim author `hosp.prescriptions` (`AUTHOR_ABX_REGEX`, `route='IV'`, preserving raw stoptime for reversed-interval honesty!)
    cur.execute("""
        WITH rx_abx_drugs AS MATERIALIZED (
            SELECT drug FROM (SELECT DISTINCT drug FROM mimiciv_hosp.prescriptions WHERE drug IS NOT NULL) d
            WHERE LOWER(drug) ~ %s
              AND LOWER(drug) !~ '(cream|desensitization|ophth oint|gel)'
        )
        SELECT
            pr.hadm_id, pr.route,
            EXTRACT(EPOCH FROM (pr.starttime - aw.admittime))/3600.0 AS start_hr,
            EXTRACT(EPOCH FROM (pr.stoptime - aw.admittime))/3600.0 AS stop_hr_raw
        FROM mimiciv_hosp.prescriptions pr
        JOIN tmp_r2_adm aw ON pr.hadm_id = aw.hadm_id
        JOIN rx_abx_drugs rd ON pr.drug = rd.drug
        WHERE pr.drug_type <> 'BASE'
          AND pr.route IN ('IV', 'IV DRIP', 'IV BOLUS')
          AND pr.starttime IS NOT NULL
    """, (AUTHOR_ABX_REGEX,))
    abx_a_all = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "route", "start_hr", "stop_hr_raw"])
    abx_a_all["start_hr"] = abx_a_all["start_hr"].astype(np.float64)
    abx_a_all["stop_hr_raw"] = pd.to_numeric(abx_a_all["stop_hr_raw"], errors="coerce").astype(np.float64)
    abx_a = abx_a_all[abx_a_all["route"] == "IV"][["hadm_id", "start_hr", "stop_hr_raw"]].copy()
    n_rev = int((abx_a["stop_hr_raw"].notna() & (abx_a["stop_hr_raw"] < abx_a["start_hr"])).sum())
    n_null_stop = int(abx_a["stop_hr_raw"].isna().sum())
    print(f"  Arm A' (verbatim author vocab, route='IV'): {len(abx_a):,d} rows ({abx_a['hadm_id'].nunique():,d} adm) | reversed intervals={n_rev:,d}, NULL stoptime={n_null_stop:,d}", flush=True)

    # DECOUPLED Arm B: Independent clean `hosp.emar` ONLY (10-action whitelist, verbatim author vocab, pharmacy.route='IV', NO Arm C coupling!)
    cur.execute("""
        WITH b_meds AS MATERIALIZED (
            SELECT medication FROM (SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL) m
            WHERE LOWER(medication) ~ %s
              AND LOWER(medication) !~ '(cream|desensitization|ophth oint|gel)'
        )
        SELECT
            e.hadm_id,
            EXTRACT(EPOCH FROM (e.charttime - aw.admittime))/3600.0 AS start_hr
        FROM mimiciv_hosp.emar e
        JOIN tmp_r2_adm aw ON e.hadm_id = aw.hadm_id
        JOIN b_meds bm ON e.medication = bm.medication
        JOIN mimiciv_hosp.pharmacy ph ON e.pharmacy_id = ph.pharmacy_id
        WHERE e.event_txt = ANY(%s)
          AND UPPER(COALESCE(ph.route, '')) = 'IV'
    """, (AUTHOR_ABX_REGEX, ARM_B_EMAR_GIVEN))
    abx_b = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "start_hr"])
    abx_b["start_hr"] = abx_b["start_hr"].astype(np.float64)
    abx_b["stop_hr"] = abx_b["start_hr"]
    print(f"  Arm B (DECOUPLED clean eMAR ONLY, 10-action, pharmacy='IV'): {len(abx_b):,d} rows ({abx_b['hadm_id'].nunique():,d} adm)", flush=True)

    # Arm C (rx2mar v2.1.2-informed reconciliation, matched to exact AUTHOR_ABX_REGEX, excluding O.R. Holding & L1 blinded_study_drug/flush_circuit!)
    cur.execute("""
        WITH c_meds AS MATERIALIZED (
            SELECT medication FROM (SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL) m
            WHERE LOWER(medication) ~ %s
              AND LOWER(medication) !~ '(cream|desensitization|ophth oint|gel|ophth|otic|topical|neb|inhal|lock|irrig|eye|ear)'
        )
        SELECT
            e.hadm_id,
            e.medication,
            EXTRACT(EPOCH FROM (e.charttime - aw.admittime))/3600.0 AS start_hr,
            UPPER(COALESCE(ph.route, '')) AS ph_route
        FROM mimiciv_hosp.emar e
        JOIN tmp_r2_adm aw ON e.hadm_id = aw.hadm_id
        JOIN c_meds cm ON e.medication = cm.medication
        LEFT JOIN mimiciv_hosp.pharmacy ph ON e.pharmacy_id = ph.pharmacy_id
        WHERE e.event_txt = ANY(%s)
          AND e.charttime >= aw.admittime - INTERVAL '24 HOUR'
          AND e.charttime <= aw.exit_time
    """, (AUTHOR_ABX_REGEX, RX2MAR_EMAR_GIVEN))
    c_em_raw = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "medication", "start_hr", "ph_route"])
    c_em_raw["start_hr"] = c_em_raw["start_hr"].astype(np.float64)
    c_em_raw["medication"] = c_em_raw["medication"].fillna("")
    u_cm = c_em_raw[["medication", "ph_route"]].drop_duplicates().copy()
    u_cm["rx2_role"] = [classify_clinical_role(r.medication, r.ph_route) for r in u_cm.itertuples()]
    u_cm["is_iv_only"] = u_cm["medication"].str.lower().str.contains(IV_ONLY_AUTHOR_ABX_REGEX, regex=True)
    c_em_raw = c_em_raw.merge(u_cm, on=["medication", "ph_route"], how="left")
    n_c_l1_drop = int((c_em_raw["rx2_role"] != "therapeutic").sum())
    c_em_ok = (c_em_raw["rx2_role"] == "therapeutic") & (
        c_em_raw["ph_route"].isin(["IV", "IV DRIP", "IV BOLUS", "IVPCA"])
        | ((c_em_raw["ph_route"] == "") & c_em_raw["is_iv_only"])
    )
    abx_c_em = c_em_raw.loc[c_em_ok, ["hadm_id", "start_hr"]].copy()
    abx_c_em["stop_hr"] = abx_c_em["start_hr"]

    # Arm C ICU inputevents (exact author vocabulary IV antimicrobials, excl Rewritten & amount<=0, <= exit_time)
    cur.execute("""
        SELECT
            ie.hadm_id,
            EXTRACT(EPOCH FROM (ie.starttime - aw.admittime))/3600.0 AS start_hr,
            EXTRACT(EPOCH FROM (COALESCE(ie.endtime, ie.starttime) - aw.admittime))/3600.0 AS stop_hr
        FROM mimiciv_icu.inputevents ie
        JOIN tmp_r2_adm aw ON ie.hadm_id = aw.hadm_id
        WHERE ie.itemid = ANY(%s)
          AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
          AND COALESCE(ie.amount, 0) > 0
          AND ie.starttime <= aw.exit_time
    """, (ICU_IV_AUTHOR_ABX_ITEMIDS,))
    abx_c_icu = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "start_hr", "stop_hr"])
    abx_c_icu["start_hr"] = abx_c_icu["start_hr"].astype(np.float64)
    abx_c_icu["stop_hr"] = np.maximum(abx_c_icu["stop_hr"].astype(np.float64), abx_c_icu["start_hr"])
    abx_c = pd.concat([abx_c_em, abx_c_icu], ignore_index=True)
    print(f"  Arm C (rx2mar v2.1.2 matched vocab, L1 dropped={n_c_l1_drop:,d} study/lock rows): {len(abx_c):,d} rows (eMAR={len(abx_c_em):,d}, ICU={len(abx_c_icu):,d})", flush=True)

    # Pull 5 vital signs (<= 14 days) for all admissions having IV abx in at least one arm
    union_hadms = set(abx_a["hadm_id"]) | set(abx_b["hadm_id"]) | set(abx_c["hadm_id"])
    cur.execute("SELECT itemid, label FROM mimiciv_icu.d_items WHERE label = ANY(%s)", (list(VITAL_LABELS.keys()),))
    vital_item_map = {r[0]: VITAL_LABELS[r[1]] for r in cur.fetchall()}

    cur.execute("""
        SELECT
            ce.hadm_id, ce.itemid,
            EXTRACT(EPOCH FROM (ce.charttime - aw.admittime))/3600.0 AS hr,
            ce.valuenum
        FROM mimiciv_icu.chartevents ce
        JOIN tmp_r2_adm aw ON ce.hadm_id = aw.hadm_id
        WHERE ce.itemid = ANY(%s)
          AND ce.valuenum IS NOT NULL
          AND ce.charttime >= aw.admittime
          AND ce.charttime <= aw.admittime + INTERVAL '336 HOUR'
    """, (list(vital_item_map.keys()),))
    vitals = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "itemid", "hr", "val"])
    conn.close()

    vitals = vitals[vitals["hadm_id"].isin(union_hadms)].copy()
    vitals["name"] = vitals["itemid"].map(vital_item_map)
    vitals["hr"] = vitals["hr"].astype(np.float32)
    vitals["val"] = vitals["val"].astype(np.float32)
    keep_mask = np.zeros(len(vitals), dtype=bool)
    for vn, (lo, hi) in REASONABLE_BOUNDS.items():
        keep_mask |= ((vitals["name"] == vn) & (vitals["val"] >= lo) & (vitals["val"] <= hi)).to_numpy()
    vitals = vitals.loc[keep_mask, ["hadm_id", "hr", "val", "name"]].copy()

    max_hr = vitals.groupby("hadm_id")["hr"].max()
    elig_hadms = set(max_hr[max_hr >= 24.0].index)
    adm_df = adm_df[adm_df["hadm_id"].isin(elig_hadms)].copy().reset_index(drop=True)
    vitals = vitals[vitals["hadm_id"].isin(elig_hadms)].copy()
    print(f"  Eligible >=24h-vitals admissions: {len(adm_df):,d} | Vital rows: {len(vitals):,d}", flush=True)
    return st1_counts, adm_df, abx_a, abx_b, abx_c_em, abx_c, vitals


def build_daily_periods(adm_df: pd.DataFrame, day_start_hour: int = 9, lookback_hours: float = 48.0, forecast_hours: float = 12.0, max_hr: float = 336.0) -> pd.DataFrame:
    rows = []
    for r in adm_df.itertuples(index=False):
        t_adm = pd.Timestamp(r.admittime)
        t_dis = pd.Timestamp(r.dischtime)
        p0 = t_adm.replace(hour=day_start_hour, minute=0, second=0, microsecond=0)
        if t_adm.hour < day_start_hour:
            p0 -= pd.Timedelta(days=1)
        p_end_adm = t_dis.replace(hour=day_start_hour, minute=0, second=0, microsecond=0)
        if t_dis.hour < day_start_hour:
            p_end_adm -= pd.Timedelta(days=1)
        n_days = int((p_end_adm - p0).total_seconds() // 86400) + 1
        for d in range(n_days):
            ps = (p0 + pd.Timedelta(hours=24 * d) - t_adm).total_seconds() / 3600.0
            pe = ps + forecast_hours
            if ps >= lookback_hours and pe <= max_hr:
                rows.append((r.subject_id, r.hadm_id, r.adm_yr_lo, r.adm_yr_hi, d, ps, pe, f"{r.hadm_id}n{d}"))
    return pd.DataFrame(rows, columns=["subject_id", "hadm_id", "adm_yr_lo", "adm_yr_hi", "day", "period_start", "period_end", "task_name"])


def flag_on_iv(periods: pd.DataFrame, abx_df: pd.DataFrame, max_hours_since_iv: float = 36.0, clamp_reversed: bool = False) -> pd.Series:
    """Exact R2 `criteria.py` L83-112 rule; verbatim keeps unmodified reversed intervals unless `clamp_reversed=True`!"""
    scol = "stop_hr_raw" if "stop_hr_raw" in abx_df.columns else "stop_hr"
    abx_clean = abx_df.dropna(subset=["start_hr", scol]).copy()
    abx_clean["start_hr"] = abx_clean["start_hr"].astype(np.float64)
    stop_v = abx_clean[scol].astype(np.float64)
    abx_clean["stop_hr"] = np.maximum(stop_v, abx_clean["start_hr"]) if clamp_reversed else stop_v
    first_iv = abx_clean.groupby("hadm_id")["start_hr"].min()

    m = periods[["task_name", "hadm_id", "period_start"]].merge(abx_clean[["hadm_id", "start_hr", "stop_hr"]], on="hadm_id", how="inner")
    m["first_iv"] = m["hadm_id"].map(first_iv)
    active = (
        (m["period_start"] >= m["start_hr"])
        & (m["period_start"] < (m["stop_hr"] + max_hours_since_iv))
        & ((m["period_start"] - m["first_iv"]) >= 24.0)
    )
    return periods["task_name"].isin(set(m.loc[active, "task_name"]))


def compute_labels_and_features(periods: pd.DataFrame, vitals: pd.DataFrame, lookback_hours: float = 48.0, grid_size: float = 3.0, min_meas: int = 10) -> pd.DataFrame:
    vitals_by_adm = {}
    for hadm_id, grp in vitals.groupby("hadm_id", sort=False):
        sub = {}
        for vn, vg in grp.groupby("name", sort=False):
            order = np.argsort(vg["hr"].to_numpy())
            sub[vn] = (vg["hr"].to_numpy()[order], vg["val"].to_numpy()[order])
        vitals_by_adm[hadm_id] = sub

    vital_names = ["temp", "pulse", "resp_rate", "systolic_bp", "spo2"]
    feat_rows, valid_tasks, labels = [], [], []
    for r in periods.itertuples(index=False):
        vdict = vitals_by_adm.get(r.hadm_id)
        if not vdict:
            continue
        ps, pe = r.period_start, r.period_end
        lb_start = ps - lookback_hours
        has_future_obs, meets_all = False, True
        for vn in vital_names:
            pair = vdict.get(vn)
            if pair is None:
                continue
            hrs, vals = pair
            i0 = np.searchsorted(hrs, ps, side="left")
            i1 = np.searchsorted(hrs, pe, side="left")
            if i1 <= i0:
                continue
            has_future_obs = True
            f_hrs, f_vals = hrs[i0:i1], vals[i0:i1]
            bins = np.floor((f_hrs - ps) / grid_size).astype(int)
            lo, hi = TIGHT_CRITERIA[vn]
            for b in np.unique(bins):
                med = float(np.median(f_vals[bins == b]))
                if med < lo or med > hi:
                    meets_all = False
                    break
            if not meets_all:
                break
        if not has_future_obs:
            continue

        total_ctx, missing_types, row_feats = 0, 0, {}
        for vn in vital_names:
            pair = vdict.get(vn)
            if pair is None:
                c_hrs = np.empty(0, dtype=np.float32); c_vals = np.empty(0, dtype=np.float32)
            else:
                hrs, vals = pair
                i0 = np.searchsorted(hrs, lb_start, side="left")
                i1 = np.searchsorted(hrs, ps, side="left")
                c_hrs, c_vals = hrs[i0:i1], vals[i0:i1]
            cnt = len(c_vals)
            total_ctx += cnt
            p = f"{vn}_"
            if cnt == 0:
                missing_types += 1
                for sf in ("mean","std","min","max","median","count","p25","p75","time_span","freq","slope_mean","slope_std","final_change","pos_chg","neg_chg"):
                    row_feats[p+sf] = 0.0
                row_feats[p+"time_since_last"] = 999.0
            else:
                row_feats[p+"mean"] = float(np.mean(c_vals))
                row_feats[p+"std"] = float(np.std(c_vals)) if cnt > 1 else 0.0
                row_feats[p+"min"] = float(np.min(c_vals))
                row_feats[p+"max"] = float(np.max(c_vals))
                row_feats[p+"median"] = float(np.median(c_vals))
                row_feats[p+"count"] = float(cnt)
                q25, q75 = np.percentile(c_vals, [25, 75])
                row_feats[p+"p25"] = float(q25); row_feats[p+"p75"] = float(q75)
                tspan = float(c_hrs[-1] - c_hrs[0])
                row_feats[p+"time_since_last"] = float(ps - c_hrs[-1])
                row_feats[p+"time_span"] = tspan
                row_feats[p+"freq"] = float(cnt / max(tspan, 1e-6))
                if cnt > 1:
                    dt, dv = np.diff(c_hrs), np.diff(c_vals)
                    if np.sum(np.abs(dt)) > 0:
                        sl = dv / (dt + 1e-6)
                        row_feats[p+"slope_mean"] = float(np.mean(sl)); row_feats[p+"slope_std"] = float(np.std(sl))
                    else:
                        row_feats[p+"slope_mean"] = 0.0; row_feats[p+"slope_std"] = 0.0
                    row_feats[p+"final_change"] = float(c_vals[-1] - c_vals[0])
                    row_feats[p+"pos_chg"] = float(np.sum(dv > 0))
                    row_feats[p+"neg_chg"] = float(np.sum(dv < 0))
                else:
                    for sf in ("slope_mean","slope_std","final_change","pos_chg","neg_chg"):
                        row_feats[p+sf] = 0.0
        if total_ctx < min_meas:
            continue
        row_feats["missing_types"] = float(missing_types)
        row_feats["completeness"] = float((5 - missing_types) / 5.0)
        valid_tasks.append(r.task_name); labels.append(int(meets_all)); feat_rows.append(row_feats)

    out = pd.DataFrame(feat_rows)
    out.insert(0, "task_name", valid_tasks)
    out.insert(1, "label", labels)
    return out


def top_k_precision(y_true: np.ndarray, y_score: np.ndarray, frac: float = 0.10) -> float:
    k = max(1, int(round(len(y_true) * frac)))
    return float(np.mean(y_true[np.argsort(y_score)[::-1][:k]]))


def eval_metrics(y: np.ndarray, p: np.ndarray) -> dict:
    return {
        "pos_rate_pct": round(100.0 * float(np.mean(y)), 2),
        "auroc": round(float(roc_auc_score(y, p)), 4),
        "auprc": round(float(average_precision_score(y, p)), 4),
        "brier": round(float(brier_score_loss(y, p)), 4),
        "prec_top10_pct": round(100.0 * top_k_precision(y, p, 0.10), 2),
        "prec_top5_pct": round(100.0 * top_k_precision(y, p, 0.05), 2),
    }


def summarize_queue_churn(sub: pd.DataFrame, first_c_map: pd.Series, pop_label: str) -> dict:
    a1 = sub["on_iv_A"].to_numpy()
    a_cl = sub["on_iv_A_clamped"].to_numpy()
    b1 = sub["on_iv_B"].to_numpy()
    b48 = sub["on_iv_B_48h"].to_numpy()
    c1 = sub["on_iv_C"].to_numpy()
    c48 = sub["on_iv_C_48h"].to_numpy()
    c_em1 = sub["on_iv_C_emar_only"].to_numpy()

    # Exact mutually exclusive 4-way decomposition of A+/C- (@36h)!
    ac_neg = a1 & (~c1)
    fc = sub["hadm_id"].map(first_c_map).to_numpy(dtype=float)
    ps = sub["period_start"].to_numpy(dtype=float)
    m_never_c = ac_neg & np.isnan(fc)
    m_future_c = ac_neg & (~np.isnan(fc)) & (fc > ps)
    m_lt24_c = ac_neg & (~np.isnan(fc)) & (fc <= ps) & ((ps - fc) < 24.0)
    m_ge24_norecent_c = ac_neg & (~np.isnan(fc)) & ((ps - fc) >= 24.0)
    assert int(m_never_c.sum() + m_future_c.sum() + m_lt24_c.sum() + m_ge24_norecent_c.sum()) == int(ac_neg.sum())

    # Exact mutually exclusive 2-way deletion decomposition of C+/B- (@36h)!
    cb_pos = c1 & (~b1)
    m_cb_requires_icu = cb_pos & (~c_em1)
    m_cb_from_c_emar = cb_pos & c_em1
    assert int(m_cb_requires_icu.sum() + m_cb_from_c_emar.sum()) == int(cb_pos.sum())

    return {
        "population": pop_label,
        "n_unique_patients": int(sub["subject_id"].nunique()),
        "n_unique_adm": int(sub["hadm_id"].nunique()),
        "n_days_A_verbatim": int(a1.sum()),
        "n_days_A_clamped_sens": int(a_cl.sum()),
        "n_days_B_36h": int(b1.sum()),
        "n_days_B_48h": int(b48.sum()),
        "n_days_C_36h": int(c1.sum()),
        "n_days_C_48h": int(c48.sum()),
        "n_common_ABC_36h": int((a1 & b1 & c1).sum()),
        "kappa_A_vs_C_36h": round(float(cohen_kappa_score(a1.astype(int), c1.astype(int))), 4),
        "A_pos_C_neg_36h": int(ac_neg.sum()),
        "A_pos_C_neg_pct_of_A": round(100.0 * ac_neg.sum() / max(a1.sum(), 1), 2),
        "A_pos_C_neg_1_no_C_in_adm": int(m_never_c.sum()),
        "A_pos_C_neg_2_first_C_in_future": int(m_future_c.sum()),
        "A_pos_C_neg_3_first_C_within_lt24h": int(m_lt24_c.sum()),
        "A_pos_C_neg_4_first_C_ge24h_no_recent_36h": int(m_ge24_norecent_c.sum()),
        "A_pos_C_neg_48h": int((a1 & (~c48)).sum()),
        "A_pos_C_neg_48h_pct_of_A": round(100.0 * (a1 & (~c48)).sum() / max(a1.sum(), 1), 2),
        "C_pos_A_neg_36h": int(((~a1) & c1).sum()),
        "C_pos_A_neg_pct_of_C": round(100.0 * ((~a1) & c1).sum() / max(c1.sum(), 1), 2),
        "C_pos_B_neg_36h": int(cb_pos.sum()),
        "C_pos_B_neg_requires_icu_pump": int(m_cb_requires_icu.sum()),
        "C_pos_B_neg_from_C_emar_route_or_status": int(m_cb_from_c_emar.sum()),
        "switch_ready_A_pos_C_neg_pct": round(100.0 * sub.loc[ac_neg, "label"].mean(), 2) if ac_neg.sum() else np.nan,
        "switch_ready_C_pos_pct": round(100.0 * sub.loc[c1, "label"].mean(), 2) if c1.sum() else np.nan,
    }


def main():
    t0 = time.time()
    st1_counts, adm_df, abx_a, abx_b, abx_c_em, abx_c, vitals = extract_stage2_data()

    print("\n  Building 9am morning-round grid & evaluating all arm flags (36h verbatim + 48h sensitivity)...", flush=True)
    periods = build_daily_periods(adm_df)
    periods["on_iv_A"] = flag_on_iv(periods, abx_a, 36.0, clamp_reversed=False)
    periods["on_iv_A_clamped"] = flag_on_iv(periods, abx_a, 36.0, clamp_reversed=True)
    periods["on_iv_B"] = flag_on_iv(periods, abx_b, 36.0, clamp_reversed=False)
    periods["on_iv_B_48h"] = flag_on_iv(periods, abx_b, 48.0, clamp_reversed=False)
    periods["on_iv_C"] = flag_on_iv(periods, abx_c, 36.0, clamp_reversed=False)
    periods["on_iv_C_48h"] = flag_on_iv(periods, abx_c, 48.0, clamp_reversed=False)
    periods["on_iv_C_emar_only"] = flag_on_iv(periods, abx_c_em, 36.0, clamp_reversed=False)

    any_iv = periods["on_iv_A"] | periods["on_iv_A_clamped"] | periods["on_iv_B"] | periods["on_iv_B_48h"] | periods["on_iv_C"] | periods["on_iv_C_48h"]
    cand_periods = periods.loc[any_iv].copy().reset_index(drop=True)
    print(f"  Candidate IV morning-round patient-days: {len(cand_periods):,d}", flush=True)

    feat_df = compute_labels_and_features(cand_periods, vitals)
    full_all = cand_periods.merge(feat_df, on="task_name", how="inner")
    feat_cols = [c for c in feat_df.columns if c not in ("task_name", "label")]

    first_c_map = abx_c.groupby("hadm_id")["start_hr"].min()

    hi_strict = full_all[full_all["adm_yr_lo"] >= 2017].copy().reset_index(drop=True)
    cross_bnd = full_all[(full_all["adm_yr_lo"] < 2017) & (full_all["adm_yr_hi"] >= 2017)].copy().reset_index(drop=True)

    churn_rows = [
        summarize_queue_churn(hi_strict, first_c_map, "High_eMAR_Strict_ge2017"),
        summarize_queue_churn(cross_bnd, first_c_map, "Cross_Boundary_Standalone"),
    ]
    churn_df = pd.DataFrame(churn_rows)
    churn_df.to_csv(OUT_DIR / "R2_PMC13635169_ivos_queue_churn.csv", index=False)
    print("\n=== R2 QUEUE CHURN & MUTUALLY EXCLUSIVE MECHANISM DECOMPOSITION ===")
    print(churn_df.T.to_string())

    # === MODEL EVALUATION: (1) AUTHOR TEMPORAL SPLIT (test: adm_yr_lo>=2019, train: 2017-2018) + (2) HIGH-eMAR PATIENT-DISJOINT 70/30 ===
    rows_out = []
    worklist_rows = []
    boot_rows = []

    X_hi = hi_strict[feat_cols].to_numpy(dtype=np.float32)
    y_hi = hi_strict["label"].to_numpy(dtype=int)

    # Split 1: Author Temporal Split inside High-eMAR (`train: adm_yr_lo in {2017,2018}`, `test: adm_yr_lo >= 2019`)
    tr_temp = (hi_strict["adm_yr_lo"] < 2019).to_numpy()
    te_temp = (hi_strict["adm_yr_lo"] >= 2019).to_numpy()
    # Split 2: Patient-disjoint 70/30 random split inside High-eMAR Strict
    rng_sp = np.random.default_rng(42)
    uniq_s = np.array(sorted(hi_strict["subject_id"].unique()))
    rng_sp.shuffle(uniq_s)
    tr_s = set(uniq_s[:int(0.70 * len(uniq_s))])
    tr_rand = hi_strict["subject_id"].isin(tr_s).to_numpy()
    te_rand = ~tr_rand

    for split_lbl, tr_m, te_m, do_boot in [
        ("Author_Temporal_Split_ge2019_Test", tr_temp, te_temp, True),
        ("High_eMAR_PatientDisjoint_70_30", tr_rand, te_rand, True),
    ]:
        models = {}
        for arm_name, col in [("A_author_rx", "on_iv_A"), ("B_clean_emar", "on_iv_B"), ("B48_clean_emar", "on_iv_B_48h"), ("C_rx2mar", "on_iv_C"), ("C48_rx2mar", "on_iv_C_48h")]:
            m_tr = tr_m & hi_strict[col].to_numpy()
            clf = lgb.LGBMClassifier(n_estimators=100, max_depth=6, learning_rate=0.1, random_state=42, verbose=-1, force_col_wise=True, n_jobs=-1)
            clf.fit(X_hi[m_tr], y_hi[m_tr])
            models[arm_name] = clf

        te_df = hi_strict.loc[te_m, ["subject_id", "hadm_id", "task_name", "label", "on_iv_A", "on_iv_B", "on_iv_B_48h", "on_iv_C", "on_iv_C_48h"]].copy().reset_index(drop=True)
        for k, m in models.items():
            te_df[f"p_{k}"] = m.predict_proba(X_hi[te_m])[:, 1]

        # Analysis A: Arm-specific queues (clean classification metrics ONLY!)
        for arm_name, col in [("A_author_rx", "on_iv_A"), ("B_clean_emar", "on_iv_B"), ("B48_clean_emar", "on_iv_B_48h"), ("C_rx2mar", "on_iv_C"), ("C48_rx2mar", "on_iv_C_48h")]:
            sub = te_df[te_df[col]]
            rows_out.append({
                "split": split_lbl, "analysis": "Analysis_A_Arm_Specific_Queue", "arm": arm_name,
                "n_test_days": len(sub), "n_test_adm": int(sub["hadm_id"].nunique()), "n_test_patients": int(sub["subject_id"].nunique()),
                **eval_metrics(sub["label"].to_numpy(), sub[f"p_{arm_name}"].to_numpy()),
            })

        # Analysis B: Common Test Intersection (A & B & C)
        te_common = te_df[te_df["on_iv_A"] & te_df["on_iv_B"] & te_df["on_iv_C"]].copy().reset_index(drop=True)
        for arm_name in ("A_author_rx", "B_clean_emar", "C_rx2mar"):
            rows_out.append({
                "split": split_lbl, "analysis": "Analysis_B_Common_Test", "arm": arm_name,
                "n_test_days": len(te_common), "n_test_adm": int(te_common["hadm_id"].nunique()), "n_test_patients": int(te_common["subject_id"].nunique()),
                **eval_metrics(te_common["label"].to_numpy(), te_common[f"p_{arm_name}"].to_numpy()),
            })

        # Dedicated Clean Deployment Worklist Audit CSV (P0-08!)
        sub_a = te_df[te_df["on_iv_A"]].copy().reset_index(drop=True)
        y_app = sub_a["label"].to_numpy()
        p_a = sub_a["p_A_author_rx"].to_numpy()
        c36, c48 = sub_a["on_iv_C"].to_numpy(), sub_a["on_iv_C_48h"].to_numpy()
        b36, b48 = sub_a["on_iv_B"].to_numpy(), sub_a["on_iv_B_48h"].to_numpy()
        y_joint36 = (y_app == 1) & c36
        y_joint48 = (y_app == 1) & c48
        for frac, flbl in [(0.05, "Top-5%"), (0.10, "Top-10%"), (0.20, "Top-20%")]:
            k = max(1, int(round(len(sub_a) * frac)))
            top = np.argsort(p_a)[::-1][:k]
            worklist_rows.append({
                "split": split_lbl, "worklist_tier": flbl, "n_ranked_days": k,
                "n_unique_adm": int(sub_a.iloc[top]["hadm_id"].nunique()),
                "n_unique_patients": int(sub_a.iloc[top]["subject_id"].nunique()),
                "apparent_readiness_pct": round(100.0 * y_app[top].mean(), 2),
                "joint_readiness_and_C36_pct": round(100.0 * y_joint36[top].mean(), 2),
                "joint_readiness_and_C48_pct": round(100.0 * y_joint48[top].mean(), 2),
                "C36_ineligible_share_pct": round(100.0 * (~c36[top]).mean(), 2),
                "C48_ineligible_share_pct": round(100.0 * (~c48[top]).mean(), 2),
                "B36_ineligible_share_pct": round(100.0 * (~b36[top]).mean(), 2),
                "B48_ineligible_share_pct": round(100.0 * (~b48[top]).mean(), 2),
            })

        # B=1,000 paired subject_id cluster bootstrap (logging valid & failed draws!)
        if do_boot:
            rng = np.random.default_rng(42)
            # (a) Common test paired bootstrap (AUROC, AUPRC, Brier across ALL pairs!)
            sgrp = te_common.groupby("subject_id").indices
            s_list = [sgrp[s] for s in sorted(sgrp.keys())]
            n_s = len(s_list)
            yc = te_common["label"].to_numpy()
            pA, pB, pC = te_common["p_A_author_rx"].to_numpy(), te_common["p_B_clean_emar"].to_numpy(), te_common["p_C_rx2mar"].to_numpy()
            c_keys = ["B-A_auroc", "C-A_auroc", "C-B_auroc", "B-A_auprc", "C-A_auprc", "C-B_auprc", "B-A_brier", "C-A_brier", "C-B_brier"]
            diffs = {k: [] for k in c_keys}
            nv, nf = 0, 0
            for _ in range(1000):
                idx = np.concatenate([s_list[i] for i in rng.integers(0, n_s, size=n_s)])
                yb = yc[idx]
                if yb.sum() == 0 or yb.sum() == len(yb):
                    nf += 1; continue
                nv += 1
                rA, rB, rC = roc_auc_score(yb, pA[idx]), roc_auc_score(yb, pB[idx]), roc_auc_score(yb, pC[idx])
                apA, apB, apC = average_precision_score(yb, pA[idx]), average_precision_score(yb, pB[idx]), average_precision_score(yb, pC[idx])
                brA, brB, brC = brier_score_loss(yb, pA[idx]), brier_score_loss(yb, pB[idx]), brier_score_loss(yb, pC[idx])
                diffs["B-A_auroc"].append(rB - rA); diffs["C-A_auroc"].append(rC - rA); diffs["C-B_auroc"].append(rC - rB)
                diffs["B-A_auprc"].append(apB - apA); diffs["C-A_auprc"].append(apC - apA); diffs["C-B_auprc"].append(apC - apB)
                diffs["B-A_brier"].append(brB - brA); diffs["C-A_brier"].append(brC - brA); diffs["C-B_brier"].append(brC - brB)
            pt_v = {
                "B-A_auroc": roc_auc_score(yc, pB) - roc_auc_score(yc, pA),
                "C-A_auroc": roc_auc_score(yc, pC) - roc_auc_score(yc, pA),
                "C-B_auroc": roc_auc_score(yc, pC) - roc_auc_score(yc, pB),
                "B-A_auprc": average_precision_score(yc, pB) - average_precision_score(yc, pA),
                "C-A_auprc": average_precision_score(yc, pC) - average_precision_score(yc, pA),
                "C-B_auprc": average_precision_score(yc, pC) - average_precision_score(yc, pB),
                "B-A_brier": brier_score_loss(yc, pB) - brier_score_loss(yc, pA),
                "C-A_brier": brier_score_loss(yc, pC) - brier_score_loss(yc, pA),
                "C-B_brier": brier_score_loss(yc, pC) - brier_score_loss(yc, pB),
            }
            for k in c_keys:
                lo, hi = np.percentile(diffs[k], [2.5, 97.5])
                boot_rows.append({"split": split_lbl, "scope": "Analysis_B_Common_Test", "contrast": k, "estimate": round(float(pt_v[k]), 4), "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4), "n_boot_req": 1000, "n_boot_valid": nv, "n_boot_failed": nf})

            # (b) Worklist Top-10% paired subject_id cluster bootstrap
            sgrp_a = sub_a.groupby("subject_id").indices
            sa_list = [sgrp_a[s] for s in sorted(sgrp_a.keys())]
            n_sa = len(sa_list)
            dep_d = {"Top10_Joint36_minus_Apparent_pp": [], "Top10_Joint48_minus_Apparent_pp": [], "Top10_C36_Ineligible_pct": [], "Top10_C48_Ineligible_pct": []}
            for _ in range(1000):
                idx = np.concatenate([sa_list[i] for i in rng.integers(0, n_sa, size=n_sa)])
                k10 = max(1, int(round(len(idx) * 0.10)))
                top = idx[np.argsort(p_a[idx])[::-1][:k10]]
                app = 100.0 * y_app[top].mean()
                dep_d["Top10_Joint36_minus_Apparent_pp"].append(100.0 * y_joint36[top].mean() - app)
                dep_d["Top10_Joint48_minus_Apparent_pp"].append(100.0 * y_joint48[top].mean() - app)
                dep_d["Top10_C36_Ineligible_pct"].append(100.0 * (~c36[top]).mean())
                dep_d["Top10_C48_Ineligible_pct"].append(100.0 * (~c48[top]).mean())
            k10_pt = max(1, int(round(len(sub_a) * 0.10)))
            top_pt = np.argsort(p_a)[::-1][:k10_pt]
            pt_dep = {
                "Top10_Joint36_minus_Apparent_pp": 100.0 * (y_joint36[top_pt].mean() - y_app[top_pt].mean()),
                "Top10_Joint48_minus_Apparent_pp": 100.0 * (y_joint48[top_pt].mean() - y_app[top_pt].mean()),
                "Top10_C36_Ineligible_pct": 100.0 * (~c36[top_pt]).mean(),
                "Top10_C48_Ineligible_pct": 100.0 * (~c48[top_pt]).mean(),
            }
            for k, arr in dep_d.items():
                lo, hi = np.percentile(arr, [2.5, 97.5])
                boot_rows.append({"split": split_lbl, "scope": "Worklist_Discordance_ArmA_Queue", "contrast": k, "estimate": round(float(pt_dep[k]), 2), "ci_lo": round(float(lo), 2), "ci_hi": round(float(hi), 2), "n_boot_req": 1000, "n_boot_valid": 1000, "n_boot_failed": 0})

    res_df = pd.DataFrame(rows_out)
    wl_df = pd.DataFrame(worklist_rows)
    boot_df = pd.DataFrame(boot_rows)
    res_df.to_csv(OUT_DIR / "R2_PMC13635169_ivos_results.csv", index=False)
    wl_df.to_csv(OUT_DIR / "R2_PMC13635169_ivos_worklist_audit.csv", index=False)
    boot_df.to_csv(OUT_DIR / "R2_PMC13635169_ivos_paired_bootstrap.csv", index=False)

    print("\n=== R2 CLEAN MODEL PERFORMANCE CSV (NO WORKLIST SCHEMA COLLISION!) ===")
    print(res_df.to_string(index=False))
    print("\n=== R2 DEDICATED WORKLIST DISCORDANCE AUDIT CSV ===")
    print(wl_df.to_string(index=False))
    print("\n=== R2 PAIRED SUBJECT-CLUSTER BOOTSTRAP (B=1,000) ===")
    print(boot_df[boot_df["split"] == "Author_Temporal_Split_ge2019_Test"].to_string(index=False))
    print(f"\n[R2 v1.3 Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
