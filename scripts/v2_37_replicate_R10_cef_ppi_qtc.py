"""
Pillar 5 — Rescued Tier-A Study R10 (`PMC13547183`, Cardiovasc Toxicol 2026)
Repo: `family3253/mimic-ecg` (Commit `14cedf7344da47f0116492df6b04c6f6b62a3949`)
Title: Ceftriaxone + Lansoprazole vs Other PPIs (Omeprazole/Pantoprazole) and
       28-Day ECG QT/Ventricular-Arrhythmia Composite (QVC) Outcome.

Transparent Fidelity Classification: **Source-Informed DDI Reanalysis**
  - Adapts the published SQL/R workflow (`00_project_config.sql`, `01_cohort_exposure_windows.sql`,
    `02_ecg_window_extraction.sql`, `03_qvc_outcome_definitions.sql`,
    `05_model_dataset_export.sql`, and `R/01_descriptive_survival_models.R`) with standard
    interval-overlap episode matching (including enclosing PPI episodes).
  - Because the public repo redacted `icd_risk_factors` and `qt_risk_drugs` to CSV
    templates (`04_baseline_covariates_public.sql`), standard clinical ICD-9/10 prefixes
    and CredibleMeds known/possible QT-prolonging drug patterns are transparently
    implemented here and explicitly documented.
  - Automatically loads official Open-Access MIMIC-IV-ECG v1.0 `machine_measurements.csv`
    into Postgres `mimiciv_ecg.machine_measurements` (idempotent) if not yet loaded.

Four-Arm Comparison on Conservative High-eMAR Strict (`adm_yr_lo >= 2017`) +
Standalone Cross-Boundary Sensitivity (`adm_yr_lo < 2017 AND adm_yr_hi >= 2017`):
  - Arm A' (Verbatim Author `hosp.prescriptions` intervals, 24h grace merge)
  - Arm B  (Independent Clean `hosp.emar` ONLY, 10-action whitelist, NO `rx2mar` import,
            24h discrete-dose coverage window)
  - Arm C  (`rx2mar v2.1.2` reconciled `hosp.emar` + `icu.inputevents` excl Rewritten,
            `<= exit_time`, L1 drops `Ceftriaxone/Placebo` / blinded study drugs,
            24h discrete-dose coverage window — PLUS `C_12h` 12h-window sensitivity!)

Reports:
  - Stage-1 Verbatim Full v3.1 Baseline Check (all overlapping admissions + baseline-ECG complete cases)
  - Analysis A (Full Cohort Rebuild per Arm: N, Lansoprazole %, QVC events, crude RD, adjusted Cox HR)
  - Analysis B (Common Admission Intersection `S_common`: arm flips, `index_time` shift >1h,
                QVC outcome flips across `index_time` boundary, `B=1,000` paired `subject_id`-cluster
                bootstrap with explicit `n_boot_req / n_boot_valid / n_boot_failed`).
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
from sklearn.metrics import cohen_kappa_score
from sklearn.preprocessing import StandardScaler
from statsmodels.base.model import LikelihoodModel
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role

OUT_DIR = ROOT / "outputs" / "replication_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ECG_CSV = Path(os.environ.get("MIMIC_ECG_CSV", "data/mimic-iv-ecg/machine_measurements.csv"))
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")

# Frozen Independent Arm B 10-action whitelist (P0-G repaired: exact match to frozen protocol, NO Confirmed/Infusion Reconciliation!)
ARM_B_EMAR_GIVEN = [
    "Administered", "Started", "Restarted", "Applied",
    "Delayed Administered", "Delayed Started", "Partial Administered",
    "Administered in Other Location", "Started in Other Location",
    "Administered Bolus from IV Drip",
]
RX2MAR_EMAR_GIVEN = sorted(ONT.mimic_given | ONT.mimic_infusion_cont)

# CredibleMeds Known & Possible QT-prolonging drug patterns (transparent public-template completion)
QT_KNOWN_RE = (
    r"(amiodarone|sotalol|dofetilide|ibutilide|dronedarone|procainamide|quinidine|disopyramide|"
    r"flecainide|haloperidol|droperidol|chlorpromazine|thioridazine|pimozide|citalopram|escitalopram|"
    r"azithromycin|clarithromycin|erythromycin|levofloxacin|moxifloxacin|ciprofloxacin|fluconazole|"
    r"pentamidine|ondansetron|methadone|donepezil|cilostazol|anagrelide|propofol)"
)
QT_POSSIBLE_RE = (
    r"(quetiapine|olanzapine|risperidone|ziprasidone|aripiprazole|clozapine|trazodone|venlafaxine|"
    r"mirtazapine|sertraline|fluoxetine|paroxetine|amitriptyline|nortriptyline|lithium|famotidine|"
    r"granisetron|metoclopramide|promethazine|hydroxyzine|diphenhydramine|tacrolimus|voriconazole|"
    r"posaconazole|loperamide|tramadol|buprenorphine|nicardipine|furosemide|hydrochlorothiazide)"
)

PPI_MAP_SQL = """
CASE
    WHEN {col} ~* 'esomeprazole|nexium' THEN 'Esomeprazole'
    WHEN {col} ~* 'dexlansoprazole|dexilant|kapidex' THEN 'Dexlansoprazole'
    WHEN {col} ~* 'rabeprazole|aciphex|pariet' THEN 'Rabeprazole'
    WHEN {col} ~* 'lansoprazole|prevacid|zoton|takepron' THEN 'Lansoprazole'
    WHEN {col} ~* 'omeprazole|prilosec|losec' THEN 'Omeprazole'
    WHEN {col} ~* 'pantoprazole|protonix|pantoloc|pantoprazole sodium' THEN 'Pantoprazole'
    ELSE NULL
END
"""

COVS_R10 = [
    "age", "female", "charlson_comorbidity_index",
    "prior_myocardial_infarction", "heart_failure", "cardiomyopathy",
    "prior_ventricular_arrhythmia_or_cardiac_arrest", "chronic_kidney_disease",
    "hypertension", "potassium_abnormal", "qt_known_risk_drug",
    "qt_possible_risk_drug", "baseline_qtc_ms",
]


def ensure_mimic_ecg_loaded(conn, overwrite_ecg_table: bool = False) -> int:
    """Idempotently load official Open-Access MIMIC-IV-ECG machine_measurements.csv into Postgres."""
    cur = conn.cursor()
    cur.execute("SELECT to_regclass('mimiciv_ecg.machine_measurements')")
    exists = cur.fetchone()[0] is not None
    if exists:
        cur.execute("SELECT COUNT(*) FROM mimiciv_ecg.machine_measurements")
        cnt = int(cur.fetchone()[0])
        if cnt >= 750_000:
            print(f"  [ECG DB] mimiciv_ecg.machine_measurements already loaded ({cnt:,d} rows).", flush=True)
            return cnt
        if not overwrite_ecg_table:
            raise RuntimeError(
                f"mimiciv_ecg.machine_measurements already exists with {cnt:,d} rows (<750,000 expected). "
                f"Refusing to drop an existing table; pass --overwrite-ecg-table explicitly to recreate it from {ECG_CSV}."
            )

    if not ECG_CSV.exists():
        raise FileNotFoundError(f"Missing {ECG_CSV}! Complete Open-Access download first.")
    fsize = ECG_CSV.stat().st_size
    if fsize < 170_000_000:
        raise RuntimeError(f"ECG CSV incomplete ({fsize:,d} bytes < 170MB)!")

    t0 = time.time()
    print(f"  [ECG DB] Creating & loading mimiciv_ecg.machine_measurements from {ECG_CSV} ({fsize/1e6:.1f} MB)...", flush=True)
    cur.execute("CREATE SCHEMA IF NOT EXISTS mimiciv_ecg;")
    if exists and overwrite_ecg_table:
        cur.execute("DROP TABLE IF EXISTS mimiciv_ecg.machine_measurements CASCADE;")
    cur.execute("""
        CREATE TABLE mimiciv_ecg.machine_measurements (
            subject_id INT,
            study_id INT,
            cart_id INT,
            ecg_time TIMESTAMP,
            report_0 TEXT, report_1 TEXT, report_2 TEXT, report_3 TEXT, report_4 TEXT, report_5 TEXT,
            report_6 TEXT, report_7 TEXT, report_8 TEXT, report_9 TEXT, report_10 TEXT, report_11 TEXT,
            report_12 TEXT, report_13 TEXT, report_14 TEXT, report_15 TEXT, report_16 TEXT, report_17 TEXT,
            bandwidth TEXT,
            filtering TEXT,
            rr_interval DOUBLE PRECISION,
            p_onset DOUBLE PRECISION,
            p_end DOUBLE PRECISION,
            qrs_onset DOUBLE PRECISION,
            qrs_end DOUBLE PRECISION,
            t_end DOUBLE PRECISION,
            p_axis DOUBLE PRECISION,
            qrs_axis DOUBLE PRECISION,
            t_axis DOUBLE PRECISION
        );
    """)
    with open(ECG_CSV, "r", encoding="utf-8", errors="replace") as f:
        cur.copy_expert(
            "COPY mimiciv_ecg.machine_measurements FROM STDIN WITH (FORMAT csv, HEADER true, NULL '')",
            f,
        )
    cur.execute("CREATE INDEX idx_ecg_mm_subj_time ON mimiciv_ecg.machine_measurements (subject_id, ecg_time);")
    conn.commit()
    cur.execute("SELECT COUNT(*) FROM mimiciv_ecg.machine_measurements")
    cnt = int(cur.fetchone()[0])
    print(f"  [ECG DB] Loaded {cnt:,d} ECG records + indexed in {time.time()-t0:.1f}s!", flush=True)
    return cnt


def merge_episodes_python(df_int: pd.DataFrame, grace_hr: float = 24.0) -> pd.DataFrame:
    """Exact gaps-and-islands merge matching `01_cohort_exposure_windows.sql` lines 62-108."""
    if df_int.empty:
        return pd.DataFrame(columns=["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"])
    d = df_int.sort_values(["hadm_id", "drug_key", "start_t", "stop_t"]).reset_index(drop=True)
    same_grp = (d["hadm_id"] == d["hadm_id"].shift(1)) & (d["drug_key"] == d["drug_key"].shift(1))
    # Running max of prior stoptime inside group handles nested intervals cleanly!
    # Wait: author SQL uses `LAG(stoptime) + 24h`, let's use exact cumulative max stoptime (or LAG) —
    # compute running max per group for robust episode merging:
    prev_stop = d["stop_t"].shift(1)
    # Use exact LAG(stoptime) + grace_hr as in author `01_cohort_exposure_windows.sql` L67!
    new_ep = (~same_grp) | (d["start_t"] > (prev_stop + pd.Timedelta(hours=grace_hr)))
    d["ep_id"] = new_ep.cumsum()
    ep = d.groupby("ep_id", as_index=False).agg(
        subject_id=("subject_id", "min"),
        hadm_id=("hadm_id", "first"),
        drug_key=("drug_key", "first"),
        start_t=("start_t", "min"),
        stop_t=("stop_t", "max"),
    )
    return ep[["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"]]


def build_overlapping_ddi_episodes(cef_ep: pd.DataFrame, ppi_ep: pd.DataFrame) -> pd.DataFrame:
    """Build overlapping ceftriaxone-PPI episodes using standard interval overlap (adapting 01_cohort_exposure_windows.sql)."""
    if cef_ep.empty or ppi_ep.empty:
        return pd.DataFrame(columns=["subject_id", "hadm_id", "ppi_generic", "lansoprazole_group", "index_time", "overlap_endtime"])
    c = cef_ep.rename(columns={"start_t": "cef_start", "stop_t": "cef_stop"})[["subject_id", "hadm_id", "cef_start", "cef_stop"]]
    p = ppi_ep.rename(columns={"drug_key": "ppi_generic", "start_t": "ppi_start", "stop_t": "ppi_stop"})[["hadm_id", "ppi_generic", "ppi_start", "ppi_stop"]]
    p = p[p["ppi_generic"].isin(["Lansoprazole", "Omeprazole", "Pantoprazole"])].copy()
    m = c.merge(p, on="hadm_id", how="inner")
    m["index_time"] = m[["cef_start", "ppi_start"]].max(axis=1)
    m["overlap_endtime"] = m[["cef_stop", "ppi_stop"]].min(axis=1)
    m = m[m["overlap_endtime"] >= m["index_time"]].copy()
    if m.empty:
        return pd.DataFrame(columns=["subject_id", "hadm_id", "ppi_generic", "lansoprazole_group", "index_time", "overlap_endtime"])
    m["prio"] = np.where(m["ppi_generic"] == "Lansoprazole", 0, 1)
    m = m.sort_values(["hadm_id", "prio", "index_time", "overlap_endtime"]).drop_duplicates("hadm_id", keep="first").reset_index(drop=True)
    m["lansoprazole_group"] = (m["ppi_generic"] == "Lansoprazole").astype(int)
    return m[["subject_id", "hadm_id", "ppi_generic", "lansoprazole_group", "index_time", "overlap_endtime"]]


def extract_all_arms_and_outcomes(conn):
    cur = conn.cursor()
    cur.execute("SET work_mem = '512MB';")

    # 1. Admission metadata + admission-level conservative year bounds
    cur.execute("""
        SELECT
            a.subject_id, a.hadm_id, a.admittime, a.dischtime, a.deathtime, a.race,
            LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time,
            p.gender,
            COALESCE(ag.age, p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS age,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi
        FROM mimiciv_hosp.admissions a
        JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
        LEFT JOIN mimiciv_derived.age ag ON a.hadm_id = ag.hadm_id
    """)
    adm_meta = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])
    for col in ("admittime", "dischtime", "deathtime", "exit_time"):
        adm_meta[col] = pd.to_datetime(adm_meta[col])
    exit_map = adm_meta.set_index("hadm_id")["exit_time"].to_dict()

    # 2. Arm A' (Verbatim Author `hosp.prescriptions` Ceftriaxone + PPI)
    print("  [Arm A'] Extracting verbatim `hosp.prescriptions` Ceftriaxone & PPI...", flush=True)
    cur.execute("""
        SELECT subject_id, hadm_id, 'CEFTRIAXONE' AS drug_key, starttime AS start_t, stoptime AS stop_t
        FROM mimiciv_hosp.prescriptions
        WHERE drug IN ('CefTRIAXone', 'CeftriaXONE', 'Ceftriaxone')
          AND starttime IS NOT NULL AND stoptime IS NOT NULL AND starttime <= stoptime
    """)
    cef_a_raw = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"])

    cur.execute(f"""
        SELECT subject_id, hadm_id, {PPI_MAP_SQL.format(col='drug')} AS drug_key, starttime AS start_t, stoptime AS stop_t
        FROM mimiciv_hosp.prescriptions
        WHERE drug ~* 'razole|nexium|protonix|prevacid|prilosec|losec|aciphex|pariet|dexilant'
          AND starttime IS NOT NULL AND stoptime IS NOT NULL AND starttime <= stoptime
    """)
    ppi_a_raw = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"])
    ppi_a_raw = ppi_a_raw[ppi_a_raw["drug_key"].notna()].copy()

    for df_x in (cef_a_raw, ppi_a_raw):
        df_x["start_t"] = pd.to_datetime(df_x["start_t"])
        df_x["stop_t"] = pd.to_datetime(df_x["stop_t"])

    ep_a = build_overlapping_ddi_episodes(merge_episodes_python(cef_a_raw, 24.0), merge_episodes_python(ppi_a_raw, 24.0))
    print(f"    Arm A' Full v3.1 overlapping episodes: {len(ep_a):,d} (Lansoprazole={int(ep_a['lansoprazole_group'].sum()):,d})", flush=True)

    # 3. Pre-resolve Ceftriaxone & PPI eMAR medication strings via `emar_idx04` index-only scan!
    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
    all_emar_meds = [r[0] for r in cur.fetchall()]
    cef_emar_meds = [m for m in all_emar_meds if re.search(r"ceftriaxone", m, re.I)]
    # Exclude esomeprazole/rabeprazole/dexlansoprazole strictly (matches author `00_project_config.sql`!)
    ppi_emar_meds = [
        m for m in all_emar_meds
        if re.search(r"lansoprazole|prevacid|zoton|takepron|(?<!es)omeprazole|prilosec|losec|pantoprazole|protonix|pantoloc", m, re.I)
        and not re.search(r"esomeprazole|nexium|rabeprazole|aciphex|pariet|dexlansoprazole|dexilant|kapidex", m, re.I)
    ]
    print(f"  [eMAR vocab] Index-matched Ceftriaxone={len(cef_emar_meds)} strings, PPI={len(ppi_emar_meds)} strings", flush=True)

    # Pull all candidate eMAR rows for Ceftriaxone & PPI (index scan on `emar_idx04`, very fast!)
    union_evts = sorted(set(ARM_B_EMAR_GIVEN) | set(RX2MAR_EMAR_GIVEN))
    cur.execute("""
        SELECT e.subject_id, e.hadm_id, e.medication, e.event_txt, e.charttime
        FROM mimiciv_hosp.emar e
        WHERE e.medication = ANY(%s)
          AND e.event_txt = ANY(%s)
          AND e.hadm_id IS NOT NULL AND e.charttime IS NOT NULL
    """, (cef_emar_meds + ppi_emar_meds, union_evts))
    em_all = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "medication", "event_txt", "charttime"])
    em_all["charttime"] = pd.to_datetime(em_all["charttime"])
    em_all["exit_time"] = em_all["hadm_id"].map(exit_map)

    # Classify medication string cleanly (P0-G: explicitly reject esomeprazole/rabeprazole/dexlansoprazole BEFORE omeprazole!)
    def map_em_drug(m: str) -> str | None:
        ml = m.lower()
        if "ceftriaxone" in ml:
            return "CEFTRIAXONE"
        if re.search(r"esomeprazole|nexium|rabeprazole|aciphex|pariet|dexlansoprazole|dexilant|kapidex", ml):
            return None
        if re.search(r"lansoprazole|prevacid|zoton|takepron", ml):
            return "Lansoprazole"
        if re.search(r"(?<!es)omeprazole|prilosec|losec", ml):
            return "Omeprazole"
        if re.search(r"pantoprazole|protonix|pantoloc", ml):
            return "Pantoprazole"
        return None

    u_m = pd.DataFrame({"medication": em_all["medication"].unique()})
    u_m["drug_key"] = u_m["medication"].apply(map_em_drug)
    u_m["rx2_role"] = [classify_clinical_role(m) for m in u_m["medication"]]
    em_all = em_all.merge(u_m, on="medication", how="left")
    em_all = em_all[em_all["drug_key"].notna()].copy()

    n_l1_study = int((em_all["rx2_role"] == "blinded_study_drug").sum())
    l1_examples = sorted(em_all.loc[em_all["rx2_role"] != "therapeutic", "medication"].unique().tolist())
    print(f"  [rx2mar v2.1.2 L1] Non-therapeutic / blinded-study eMAR rows flagged: {int((em_all['rx2_role']!='therapeutic').sum()):,d} (blinded={n_l1_study:,d}; examples={l1_examples[:6]})", flush=True)

    # Arm B: Independent Clean `hosp.emar` ONLY (10-action whitelist, NO rx2mar import, 24h discrete coverage)
    em_b = em_all[em_all["event_txt"].isin(ARM_B_EMAR_GIVEN)].copy()
    em_b["start_t"] = em_b["charttime"]
    em_b["stop_t"] = em_b["charttime"] + pd.Timedelta(hours=24)
    ep_b = build_overlapping_ddi_episodes(
        merge_episodes_python(em_b[em_b["drug_key"] == "CEFTRIAXONE"][["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"]], 24.0),
        merge_episodes_python(em_b[em_b["drug_key"] != "CEFTRIAXONE"][["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"]], 24.0),
    )

    # Arm C ICU `inputevents` component (Ceftriaxone + Pantoprazole/PPI infusions, excl Rewritten, amount>0, <= exit_time)
    cur.execute("""
        SELECT itemid, label FROM mimiciv_icu.d_items
        WHERE LOWER(label) ~ '(ceftriaxone|pantoprazole|protonix|lansoprazole|omeprazole|esomeprazole)'
    """)
    icu_items = cur.fetchall()
    icu_map = {}
    for iid, lbl in icu_items:
        dk = map_em_drug(lbl)
        if dk is not None:
            icu_map[iid] = dk
    print(f"  [ICU inputevents] Matched itemids: {icu_map}", flush=True)

    if icu_map:
        cur.execute("""
            SELECT ie.subject_id, ie.hadm_id, ie.itemid, ie.starttime, COALESCE(ie.endtime, ie.starttime) AS endtime
            FROM mimiciv_icu.inputevents ie
            WHERE ie.itemid = ANY(%s)
              AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
              AND COALESCE(ie.amount, 0) > 0
              AND ie.hadm_id IS NOT NULL AND ie.starttime IS NOT NULL
        """, (list(icu_map.keys()),))
        ic_df = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "itemid", "start_t", "stop_t"])
        ic_df["drug_key"] = ic_df["itemid"].map(icu_map)
        ic_df["start_t"] = pd.to_datetime(ic_df["start_t"])
        ic_df["stop_t"] = pd.to_datetime(ic_df["stop_t"])
        ic_df["exit_time"] = ic_df["hadm_id"].map(exit_map)
        ic_df = ic_df[ic_df["exit_time"].notna() & (ic_df["start_t"] <= ic_df["exit_time"])].copy()
    else:
        ic_df = pd.DataFrame(columns=["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"])

    def build_arm_c(cov_hr: float) -> pd.DataFrame:
        emc = em_all[
            em_all["event_txt"].isin(RX2MAR_EMAR_GIVEN)
            & (em_all["rx2_role"] == "therapeutic")
            & em_all["exit_time"].notna()
            & (em_all["charttime"] <= em_all["exit_time"])
        ].copy()
        emc["start_t"] = emc["charttime"]
        emc["stop_t"] = emc["charttime"] + pd.Timedelta(hours=cov_hr)
        ic_c = ic_df.copy()
        if len(ic_c):
            ic_c["stop_t"] = pd.concat([ic_c["stop_t"], ic_c["start_t"] + pd.Timedelta(hours=cov_hr)], axis=1).max(axis=1)
        comb = pd.concat([
            emc[["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"]],
            ic_c[["subject_id", "hadm_id", "drug_key", "start_t", "stop_t"]],
        ], ignore_index=True)
        return build_overlapping_ddi_episodes(
            merge_episodes_python(comb[comb["drug_key"] == "CEFTRIAXONE"], 24.0),
            merge_episodes_python(comb[comb["drug_key"] != "CEFTRIAXONE"], 24.0),
        )

    ep_c24 = build_arm_c(24.0)
    ep_c12 = build_arm_c(12.0)
    print(f"    Arm B (clean eMAR 24h)={len(ep_b):,d} | Arm C (rx2mar 24h)={len(ep_c24):,d} | Arm C_12h={len(ep_c12):,d}", flush=True)

    # 4. Pull ECG records + Baseline Covariates ONCE for all union `subject_id` / `hadm_id` across ALL 4 arms!
    all_hadms = sorted(set(ep_a["hadm_id"]) | set(ep_b["hadm_id"]) | set(ep_c24["hadm_id"]) | set(ep_c12["hadm_id"]))
    all_subjs = sorted(set(ep_a["subject_id"]) | set(ep_b["subject_id"]) | set(ep_c24["subject_id"]) | set(ep_c12["subject_id"]))
    print(f"  [Shared ECG + Covariates] Union hadm_ids={len(all_hadms):,d}, subjects={len(all_subjs):,d}...", flush=True)

    # ECG records with exact Bazett QTc (guarding 29999 MIMIC-IV-ECG missing sentinel!)
    cur.execute("""
        SELECT
            subject_id, study_id, ecg_time,
            CASE
                WHEN qrs_onset IS NOT NULL AND t_end IS NOT NULL
                 AND qrs_onset >= 0 AND qrs_onset < 2000 AND t_end > qrs_onset AND (t_end - qrs_onset) < 1000
                 AND (rr_interval IS NULL OR rr_interval = 0 OR (rr_interval > 100 AND rr_interval < 5000))
                THEN ROUND(
                    (10.0 * SQRT(10.0) * (t_end - qrs_onset) / SQRT(COALESCE(NULLIF(rr_interval, 0), 1000.0)))::numeric,
                    3
                )::double precision
                ELSE NULL
            END AS qtc_ms,
            CASE WHEN CONCAT_WS(' ', report_0, report_1, report_2, report_3, report_4, report_5,
                                report_6, report_7, report_8, report_9, report_10, report_11,
                                report_12, report_13, report_14, report_15, report_16, report_17)
                      ~* 'prolonged qt interval|long qt|qt interval abnormal'
                 THEN 1 ELSE 0 END AS qt_txt,
            CASE WHEN CONCAT_WS(' ', report_0, report_1, report_2, report_3, report_4, report_5,
                                report_6, report_7, report_8, report_9, report_10, report_11,
                                report_12, report_13, report_14, report_15, report_16, report_17)
                      ~* 'pvc|premature ventricular|ventricular ectop'
                 THEN 1 ELSE 0 END AS pvc_txt
        FROM mimiciv_ecg.machine_measurements
        WHERE subject_id = ANY(%s)
          AND ecg_time IS NOT NULL
    """, (all_subjs,))
    ecg_df = pd.DataFrame(cur.fetchall(), columns=["subject_id", "study_id", "ecg_time", "qtc_ms", "qt_txt", "pvc_txt"])
    ecg_df["ecg_time"] = pd.to_datetime(ecg_df["ecg_time"])
    # Additional physiologic sanity check: drop impossible QTc < 200 or > 900
    ecg_df.loc[(ecg_df["qtc_ms"] < 200) | (ecg_df["qtc_ms"] > 900), "qtc_ms"] = np.nan
    print(f"    Loaded {len(ecg_df):,d} ECGs for {ecg_df['subject_id'].nunique():,d} union subjects", flush=True)

    # Static admission-level covariates (Charlson + ICD risk factors)
    cur.execute("""
        WITH ch AS (
            SELECT hadm_id,
                   (COALESCE(age_score,0) + COALESCE(peripheral_vascular_disease,0) + COALESCE(cerebrovascular_disease,0)
                    + COALESCE(dementia,0) + COALESCE(chronic_pulmonary_disease,0) + COALESCE(rheumatic_disease,0)
                    + COALESCE(peptic_ulcer_disease,0) + COALESCE(mild_liver_disease,0) + COALESCE(diabetes_without_cc,0)
                    + COALESCE(diabetes_with_cc,0) + COALESCE(paraplegia,0) + COALESCE(malignant_cancer,0)
                    + COALESCE(severe_liver_disease,0) + COALESCE(metastatic_solid_tumor,0) + COALESCE(aids,0)) AS charlson_comorbidity_index
            FROM mimiciv_derived.charlson
            WHERE hadm_id = ANY(%s)
        ),
        dx AS (
            SELECT
                hadm_id,
                MAX(CASE WHEN (icd_version=10 AND TRIM(icd_code) ~ '^(I21|I22|I252)') OR (icd_version=9 AND TRIM(icd_code) ~ '^(410|412)') THEN 1 ELSE 0 END) AS prior_myocardial_infarction,
                MAX(CASE WHEN (icd_version=10 AND TRIM(icd_code) ~ '^I50') OR (icd_version=9 AND TRIM(icd_code) ~ '^428') THEN 1 ELSE 0 END) AS heart_failure,
                MAX(CASE WHEN (icd_version=10 AND TRIM(icd_code) ~ '^I42') OR (icd_version=9 AND TRIM(icd_code) ~ '^425') THEN 1 ELSE 0 END) AS cardiomyopathy,
                MAX(CASE WHEN (icd_version=10 AND TRIM(icd_code) ~ '^(I46|I472|I490)') OR (icd_version=9 AND TRIM(icd_code) ~ '^(4271|4274|4275)') THEN 1 ELSE 0 END) AS prior_ventricular_arrhythmia_or_cardiac_arrest,
                MAX(CASE WHEN (icd_version=10 AND TRIM(icd_code) ~ '^N18') OR (icd_version=9 AND TRIM(icd_code) ~ '^585') THEN 1 ELSE 0 END) AS chronic_kidney_disease,
                MAX(CASE WHEN (icd_version=10 AND TRIM(icd_code) ~ '^I1[0-5]') OR (icd_version=9 AND TRIM(icd_code) ~ '^40[1-5]') THEN 1 ELSE 0 END) AS hypertension
            FROM mimiciv_hosp.diagnoses_icd
            WHERE hadm_id = ANY(%s)
            GROUP BY hadm_id
        )
        SELECT
            h.hadm_id,
            COALESCE(ch.charlson_comorbidity_index, 0) AS charlson_comorbidity_index,
            COALESCE(dx.prior_myocardial_infarction, 0) AS prior_myocardial_infarction,
            COALESCE(dx.heart_failure, 0) AS heart_failure,
            COALESCE(dx.cardiomyopathy, 0) AS cardiomyopathy,
            COALESCE(dx.prior_ventricular_arrhythmia_or_cardiac_arrest, 0) AS prior_ventricular_arrhythmia_or_cardiac_arrest,
            COALESCE(dx.chronic_kidney_disease, 0) AS chronic_kidney_disease,
            COALESCE(dx.hypertension, 0) AS hypertension
        FROM UNNEST(%s::int[]) AS h(hadm_id)
        LEFT JOIN ch ON h.hadm_id = ch.hadm_id
        LEFT JOIN dx ON h.hadm_id = dx.hadm_id
    """, (all_hadms, all_hadms, all_hadms))
    cov_static = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])

    # Potassium labs & QT-risk Rx (for time-relative indexing per arm!)
    cur.execute("""
        SELECT hadm_id, charttime,
               CASE WHEN valuenum < ref_range_lower OR valuenum > ref_range_upper THEN 1 ELSE 0 END AS k_abn
        FROM mimiciv_hosp.labevents
        WHERE hadm_id = ANY(%s)
          AND itemid IN (50822, 50971, 52452, 52610)
          AND valuenum IS NOT NULL AND charttime IS NOT NULL
    """, (all_hadms,))
    k_labs = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "charttime", "k_abn"])
    k_labs["charttime"] = pd.to_datetime(k_labs["charttime"])

    cur.execute("""
        SELECT hadm_id, starttime, stoptime,
               CASE WHEN drug ~* %s THEN 1 ELSE 0 END AS is_known,
               CASE WHEN drug ~* %s THEN 1 ELSE 0 END AS is_poss
        FROM mimiciv_hosp.prescriptions
        WHERE hadm_id = ANY(%s)
          AND starttime IS NOT NULL AND stoptime IS NOT NULL AND starttime <= stoptime
          AND (drug ~* %s OR drug ~* %s)
    """, (QT_KNOWN_RE, QT_POSSIBLE_RE, all_hadms, QT_KNOWN_RE, QT_POSSIBLE_RE))
    qt_rx = pd.DataFrame(cur.fetchall(), columns=["hadm_id", "starttime", "stoptime", "is_known", "is_poss"])
    qt_rx["starttime"] = pd.to_datetime(qt_rx["starttime"])
    qt_rx["stoptime"] = pd.to_datetime(qt_rx["stoptime"])

    return adm_meta, cov_static, ecg_df, k_labs, qt_rx, {
        "A_author_rx": ep_a,
        "B_clean_emar_24h": ep_b,
        "C_rx2mar_24h": ep_c24,
        "C_rx2mar_12h_sens": ep_c12,
    }


def assemble_arm_dataset(
    ep: pd.DataFrame,
    adm_meta: pd.DataFrame,
    cov_static: pd.DataFrame,
    ecg_df: pd.DataFrame,
    k_labs: pd.DataFrame,
    qt_rx: pd.DataFrame,
) -> pd.DataFrame:
    """Attach exact 72h baseline ECG, 28d follow-up QVC composite, baseline K+, and concomitant QT drugs."""
    d = ep.merge(adm_meta, on=["subject_id", "hadm_id"], how="inner").merge(cov_static, on="hadm_id", how="left")
    d["female"] = (d["gender"] == "F").astype(float)
    d = d.reset_index(drop=True)
    d["exposure_id"] = np.arange(len(d))

    # 1. Baseline ECG: single latest complete row in [index_time - 72h, index_time] (deterministic study_id tie-break)
    em = d[["exposure_id", "subject_id", "index_time"]].merge(ecg_df, on="subject_id", how="inner")
    base_cand = em[(em["ecg_time"] <= em["index_time"]) & (em["ecg_time"] >= em["index_time"] - pd.Timedelta(hours=72))]
    base_ecg = (
        base_cand.sort_values(["exposure_id", "ecg_time", "study_id"], kind="mergesort")
        .drop_duplicates("exposure_id", keep="last")
        .rename(columns={"qtc_ms": "baseline_qtc_ms", "qt_txt": "base_qt_txt", "pvc_txt": "base_pvc_txt"})[
            ["exposure_id", "baseline_qtc_ms", "base_qt_txt", "base_pvc_txt"]
        ]
    )

    # 2. Follow-up ECGs: (index_time, index_time + 28d]
    fu = em[(em["ecg_time"] > em["index_time"]) & (em["ecg_time"] <= em["index_time"] + pd.Timedelta(days=28))].copy()
    fu = fu.merge(base_ecg[["exposure_id", "baseline_qtc_ms", "base_qt_txt", "base_pvc_txt"]], on="exposure_id", how="left")
    fu["ev_qt_txt"] = (fu["base_qt_txt"].fillna(0) == 0) & (fu["qt_txt"] == 1)
    fu["ev_pvc_txt"] = (fu["base_pvc_txt"].fillna(0) == 0) & (fu["pvc_txt"] == 1)
    fu["ev_qtc500"] = fu["qtc_ms"].notna() & (fu["qtc_ms"] > 500.0)
    fu["ev_dqtc60"] = fu["qtc_ms"].notna() & fu["baseline_qtc_ms"].notna() & ((fu["qtc_ms"] - fu["baseline_qtc_ms"]) > 60.0)
    fu["any_qvc"] = fu["ev_qt_txt"] | fu["ev_pvc_txt"] | fu["ev_qtc500"] | fu["ev_dqtc60"]

    fu_has_ecg = set(fu["exposure_id"].unique())
    fu_pos = (
        fu[fu["any_qvc"]].sort_values(["exposure_id", "ecg_time", "study_id"], kind="mergesort")
        .drop_duplicates("exposure_id", keep="first")
        .copy()
    )
    fu_pos["days_to_qvc"] = (fu_pos["ecg_time"] - fu_pos["index_time"]).dt.total_seconds() / 86400.0
    fu_comp = fu.groupby("exposure_id").agg(
        new_qt_prolongation_text=("ev_qt_txt", "max"),
        new_pvc_text=("ev_pvc_txt", "max"),
        qtc_gt_500_ms=("ev_qtc500", "max"),
        delta_qtc_gt_60_ms=("ev_dqtc60", "max"),
    ).reset_index()

    d = d.merge(base_ecg, on="exposure_id", how="left")
    d = d.merge(fu_comp, on="exposure_id", how="left")
    d = d.merge(fu_pos[["exposure_id", "days_to_qvc"]], on="exposure_id", how="left")
    d["has_followup_ecg"] = d["exposure_id"].isin(fu_has_ecg).astype(int)
    for col in ("new_qt_prolongation_text", "new_pvc_text", "qtc_gt_500_ms", "delta_qtc_gt_60_ms"):
        d[col] = d[col].fillna(False).astype(int)
    d["qvc_event"] = ((d["new_qt_prolongation_text"] + d["new_pvc_text"] + d["qtc_gt_500_ms"] + d["delta_qtc_gt_60_ms"]) > 0).astype(int)

    death_days = (d["deathtime"] - d["index_time"]).dt.total_seconds() / 86400.0
    d["death_28d"] = (d["deathtime"].notna() & (death_days >= 0) & (death_days <= 28.0)).astype(int)
    d["followup_days"] = np.where(
        d["days_to_qvc"].notna(),
        np.maximum(d["days_to_qvc"], 1e-4),
        np.where(d["death_28d"] == 1, np.maximum(death_days.fillna(28.0), 1e-4), 28.0),
    )

    # 3. Baseline potassium within [index_time - 72h, index_time)
    km = d[["exposure_id", "hadm_id", "index_time"]].merge(k_labs, on="hadm_id", how="inner")
    km = km[(km["charttime"] < km["index_time"]) & (km["charttime"] >= km["index_time"] - pd.Timedelta(hours=72))]
    k_last = (
        km.sort_values(["exposure_id", "charttime"], kind="mergesort")
        .drop_duplicates("exposure_id", keep="last")[["exposure_id", "k_abn"]]
        .rename(columns={"k_abn": "potassium_abnormal"})
    )
    d = d.merge(k_last, on="exposure_id", how="left")
    d["potassium_abnormal"] = d["potassium_abnormal"].fillna(0).astype(int)

    # 4. Concomitant QT-risk drugs in [index_time - 24h, overlap_endtime + 24h]
    qm = d[["exposure_id", "hadm_id", "index_time", "overlap_endtime"]].merge(qt_rx, on="hadm_id", how="inner")
    w_lo = qm["index_time"] - pd.Timedelta(hours=24)
    w_hi = qm["overlap_endtime"] + pd.Timedelta(hours=24)
    qm = qm[((qm["starttime"] >= w_lo) & (qm["starttime"] <= w_hi)) | ((qm["stoptime"] >= w_lo) & (qm["stoptime"] <= w_hi))]
    q_agg = qm.groupby("exposure_id").agg(qt_known_risk_drug=("is_known", "max"), qt_possible_risk_drug=("is_poss", "max")).reset_index()
    d = d.merge(q_agg, on="exposure_id", how="left")
    d["qt_known_risk_drug"] = d["qt_known_risk_drug"].fillna(0).astype(int)
    d["qt_possible_risk_drug"] = d["qt_possible_risk_drug"].fillna(0).astype(int)

    d["overlap_hr"] = (d["overlap_endtime"] - d["index_time"]).dt.total_seconds() / 3600.0
    return d


def _fit_phreg_checked(tm: np.ndarray, Xf: np.ndarray, y: np.ndarray, need_se: bool = False):
    """Fit PHReg via LikelihoodModel.fit(full_output=True) so optimizer `mle_retvals['converged']` is strictly enforced.

    In statsmodels 0.14.x, `PHReg.fit()` discards `fit_rslts.mle_retvals` when wrapping `PHRegResults`.
    Calling `LikelihoodModel.fit(mod, ..., full_output=True)` directly preserves the exact optimizer return
    dictionary (`converged` and `warnflag`) so any non-converged Newton fit triggers BFGS fallback (and any
    still non-converged fit is rejected).
    """
    mod = PHReg(tm, Xf, status=y, ties="efron")
    for method in ("newton", "bfgs"):
        try:
            r_raw = LikelihoodModel.fit(mod, disp=False, method=method, maxiter=100, full_output=True)
            ret = getattr(r_raw, "mle_retvals", None)
            if not isinstance(ret, dict) or not bool(ret.get("converged", False)) or int(ret.get("warnflag", 1)) != 0:
                continue
            v_lhr = float(r_raw.params[0])
            if not (np.isfinite(v_lhr) and abs(v_lhr) < 8.0):
                continue
            if need_se:
                v_se = float(r_raw.bse[0])
                v_se = v_se if (np.isfinite(v_se) and v_se < 5.0) else np.nan
                return v_lhr, v_se, method
            return v_lhr, np.nan, method
        except Exception:
            continue
    return np.nan, np.nan, None


def fit_cox_r10(sub: pd.DataFrame) -> dict:
    """Exact R `coxph(Surv(followup_days, qvc_event) ~ lansoprazole_group + COVS_R10)` on complete baseline QTc cases."""
    cc = sub[sub["baseline_qtc_ms"].notna()].copy()
    for c in COVS_R10:
        cc[c] = pd.to_numeric(cc[c], errors="coerce").fillna(0.0)
    t = cc["lansoprazole_group"].to_numpy(dtype=float)
    y = cc["qvc_event"].to_numpy(dtype=int)
    tm = cc["followup_days"].to_numpy(dtype=float)
    n_lan, n_oth = int(t.sum()), int((1 - t).sum())
    ev_lan = int(y[t == 1].sum()) if n_lan else 0
    ev_oth = int(y[t == 0].sum()) if n_oth else 0
    crd = 100.0 * (ev_lan / n_lan - ev_oth / n_oth) if (n_lan > 0 and n_oth > 0) else np.nan

    lhr, se = np.nan, np.nan
    if n_lan >= 5 and n_oth >= 5 and y.sum() >= 10:
        X = cc[COVS_R10].to_numpy(dtype=float)
        sd = np.nanstd(X, axis=0)
        keep = sd > 1e-8
        Xs = np.clip((X[:, keep] - np.nanmean(X[:, keep], axis=0)) / sd[keep], -8.0, 8.0)
        Xf = np.column_stack([t, Xs])
        lhr, se, _ = _fit_phreg_checked(tm, Xf, y, need_se=True)
    return {
        "n_episodes_all": len(sub),
        "n_unique_subjects_all": int(sub["subject_id"].nunique()),
        "n_complete_base_ecg": len(cc),
        "n_unique_subjects_base_ecg": int(cc["subject_id"].nunique()),
        "n_with_fu_ecg": int(cc["has_followup_ecg"].sum()),
        "n_unique_subjects_fu_ecg": int(cc.loc[cc["has_followup_ecg"] == 1, "subject_id"].nunique()),
        "n_lansoprazole": n_lan,
        "n_other_ppi": n_oth,
        "n_qvc_events": int(y.sum()),
        "lan_qvc_pct": round(100.0 * ev_lan / max(n_lan, 1), 2),
        "oth_qvc_pct": round(100.0 * ev_oth / max(n_oth, 1), 2),
        "crude_rd_pp": round(crd, 2) if np.isfinite(crd) else np.nan,
        "cox_log_hr": round(lhr, 4) if np.isfinite(lhr) else np.nan,
        "cox_hr": round(float(np.exp(lhr)), 3) if np.isfinite(lhr) else np.nan,
        "cox_hr_lo": round(float(np.exp(lhr - 1.96 * se)), 3) if np.isfinite(se) else np.nan,
        "cox_hr_hi": round(float(np.exp(lhr + 1.96 * se)), 3) if np.isfinite(se) else np.nan,
    }


_R10_BOOT_STATE = {}


def _r10_boot_init(arm_idx_by_s, arm_np):
    _R10_BOOT_STATE["arm_idx_by_s"] = arm_idx_by_s
    _R10_BOOT_STATE["arm_np"] = arm_np


def _eval_r10_boot_draw(sampled_s_idx, arm_idx_by_s, arm_np):
    res = {}
    for ak in ("A_author_rx", "B_clean_emar_24h", "C_rx2mar_24h"):
        buckets = arm_idx_by_s[ak]
        rows = []
        for si in sampled_s_idx:
            b = buckets[si]
            if b:
                rows.extend(b)
        if len(rows) < 50:
            return None
        idx = np.asarray(rows, dtype=np.intp)
        t0_v, y0_v, tm0_v, X0_v = arm_np[ak]
        t, y, tm, X = t0_v[idx], y0_v[idx], tm0_v[idx], X0_v[idx]
        n_lan, n_oth = int(t.sum()), int((1 - t).sum())
        if n_lan < 5 or n_oth < 5 or y.sum() < 10:
            return None
        crd = 100.0 * (y[t == 1].mean() - y[t == 0].mean())
        sd = np.nanstd(X, axis=0)
        keep = sd > 1e-8
        Xs = np.clip((X[:, keep] - np.nanmean(X[:, keep], axis=0)) / sd[keep], -8.0, 8.0)
        Xf = np.column_stack([t, Xs])
        lhr, _, _ = _fit_phreg_checked(tm, Xf, y, need_se=False)
        if not np.isfinite(lhr):
            return None
        res[ak] = {"crude_rd_pp": crd, "cox_log_hr": lhr}
    return res


def _r10_boot_chunk(draw_list):
    warnings.filterwarnings("ignore")
    arm_idx_by_s = _R10_BOOT_STATE["arm_idx_by_s"]
    arm_np = _R10_BOOT_STATE["arm_np"]
    out = []
    for s_draw in draw_list:
        out.append(_eval_r10_boot_draw(s_draw, arm_idx_by_s, arm_np))
    return out


def main():
    parser = argparse.ArgumentParser(description="R10 (Chen et al., 2026) Ceftriaxone + PPI -> 28d ECG QVC reanalysis.")
    parser.add_argument(
        "--overwrite-ecg-table",
        action="store_true",
        help="Allow dropping and recreating an existing under-populated mimiciv_ecg.machine_measurements table.",
    )
    args = parser.parse_args()
    t0 = time.time()
    print("[R10 PMC13547183 v1.3] Ceftriaxone + Lansoprazole vs Other PPI -> 28d ECG QVC (Source-Informed DDI Reanalysis)...", flush=True)
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    ensure_mimic_ecg_loaded(conn, overwrite_ecg_table=args.overwrite_ecg_table)
    adm_meta, cov_static, ecg_df, k_labs, qt_rx, ep_dict = extract_all_arms_and_outcomes(conn)
    conn.close()

    ds_dict = {}
    for ak, ep in ep_dict.items():
        ds_dict[ak] = assemble_arm_dataset(ep, adm_meta, cov_static, ecg_df, k_labs, qt_rx)

    # === STAGE 1: VERBATIM FULL v3.1 BASELINE CHECK (consistent PPI dictionary + >=24h overlap sensitivity) ===
    d_a_full = ds_dict["A_author_rx"]
    r_full_all = fit_cox_r10(d_a_full)
    r_full_fu = fit_cox_r10(d_a_full[d_a_full["has_followup_ecg"] == 1])
    r_full_ge24_all = fit_cox_r10(d_a_full[d_a_full["overlap_hr"] >= 24.0])
    r_full_ge24_fu = fit_cox_r10(d_a_full[(d_a_full["has_followup_ecg"] == 1) & (d_a_full["overlap_hr"] >= 24.0)])
    print("\n=== STAGE 1: CONSISTENT-DICTIONARY FULL v3.1 BASELINE CHECK (Published Cardiovasc Toxicol 2026: 5,594 patients) ===")
    print(f"  Full v3.1 All Overlapping (Base ECG): adm={r_full_all['n_complete_base_ecg']:,d}, pat={r_full_all['n_unique_subjects_base_ecg']:,d} | HR={r_full_all['cox_hr']} [{r_full_all['cox_hr_lo']}, {r_full_all['cox_hr_hi']}]")
    print(f"  Full v3.1 Base+FuECG (>=0h SQL)     : adm={r_full_fu['n_complete_base_ecg']:,d}, pat={r_full_fu['n_unique_subjects_base_ecg']:,d} | HR={r_full_fu['cox_hr']} [{r_full_fu['cox_hr_lo']}, {r_full_fu['cox_hr_hi']}]")
    print(f"  Full v3.1 Base+FuECG (>=24h prose)  : adm={r_full_ge24_fu['n_complete_base_ecg']:,d}, pat={r_full_ge24_fu['n_unique_subjects_base_ecg']:,d} | HR={r_full_ge24_fu['cox_hr']} [{r_full_ge24_fu['cox_hr_lo']}, {r_full_ge24_fu['cox_hr_hi']}]")

    # === STAGE 2: HIGH-eMAR STRICT (>=2017) + STANDALONE CROSS-BOUNDARY ===
    an_a_rows, churn_rows, boot_rows = [], [], []
    an_a_rows.append({"population": "Stage1_Full_v31_All_BaseECG", "analysis": "Stage1_Baseline", "arm": "A_author_rx", **r_full_all})
    an_a_rows.append({"population": "Stage1_Full_v31_BaseAndFuECG", "analysis": "Stage1_Baseline", "arm": "A_author_rx", **r_full_fu})
    an_a_rows.append({"population": "Stage1_Full_v31_Overlap_ge24h_AllBase", "analysis": "Stage1_Overlap_ge24h_Sens", "arm": "A_author_rx", **r_full_ge24_all})
    an_a_rows.append({"population": "Stage1_Full_v31_Overlap_ge24h_BaseAndFu", "analysis": "Stage1_Overlap_ge24h_Sens", "arm": "A_author_rx", **r_full_ge24_fu})

    for pop_lbl, mask_fn, nb in [
        ("High_eMAR_Strict_ge2017", lambda d: d["adm_yr_lo"] >= 2017, 1000),
        ("Cross_Boundary_Standalone", lambda d: (d["adm_yr_lo"] < 2017) & (d["adm_yr_hi"] >= 2017), 500),
    ]:
        subs = {ak: ds[mask_fn(ds)].copy() for ak, ds in ds_dict.items()}
        for ak, sub in subs.items():
            an_a_rows.append({"population": pop_lbl, "analysis": "Analysis_A_All_BaseECG", "arm": ak, **fit_cox_r10(sub)})
            an_a_rows.append({"population": pop_lbl, "analysis": "Analysis_A_BaseAndFuECG", "arm": ak, **fit_cox_r10(sub[sub["has_followup_ecg"] == 1])})
            an_a_rows.append({"population": pop_lbl, "analysis": "Analysis_A_Overlap_ge24h_AllBase", "arm": ak, **fit_cox_r10(sub[sub["overlap_hr"] >= 24.0])})
            an_a_rows.append({"population": pop_lbl, "analysis": "Analysis_A_Overlap_ge24h_BaseAndFu", "arm": ak, **fit_cox_r10(sub[(sub["has_followup_ecg"] == 1) & (sub["overlap_hr"] >= 24.0)])})

        # Cohort-level DDI overlap churn & `index_time` shift audit (A' vs B vs C vs C_12h)
        hA = set(subs["A_author_rx"]["hadm_id"])
        hB = set(subs["B_clean_emar_24h"]["hadm_id"])
        hC = set(subs["C_rx2mar_24h"]["hadm_id"])
        hC12 = set(subs["C_rx2mar_12h_sens"]["hadm_id"])
        h_com = hA & hB & hC
        print(f"\n=== STAGE 2 ({pop_lbl}) | DDI Overlap hadms: A'={len(hA):,d}, B={len(hB):,d}, C(24h)={len(hC):,d}, C(12h)={len(hC12):,d} | "
              f"A' not in C={len(hA-hC):,d} ({100*len(hA-hC)/max(len(hA),1):.1f}%), C not in A'={len(hC-hA):,d}, NetExp={(len(hC)-len(hA))/max(len(hA),1)*100:+.2f}% | Common={len(h_com):,d} ===", flush=True)

        # Compare `index_time` shift and QVC outcome shift on `h_com`
        mA = subs["A_author_rx"][subs["A_author_rx"]["hadm_id"].isin(h_com)].set_index("hadm_id")
        mB = subs["B_clean_emar_24h"][subs["B_clean_emar_24h"]["hadm_id"].isin(h_com)].set_index("hadm_id").reindex(mA.index)
        mC = subs["C_rx2mar_24h"][subs["C_rx2mar_24h"]["hadm_id"].isin(h_com)].set_index("hadm_id").reindex(mA.index)

        dt_ac = (mC["index_time"] - mA["index_time"]).dt.total_seconds() / 3600.0
        dt_bc = (mC["index_time"] - mB["index_time"]).dt.total_seconds() / 3600.0
        churn_rows.append({
            "population": pop_lbl,
            "n_hadm_A": len(hA), "n_hadm_B": len(hB), "n_hadm_C_24h": len(hC), "n_hadm_C_12h": len(hC12),
            "net_cohort_expansion_C_over_A_n": len(hC) - len(hA),
            "net_cohort_expansion_C_over_A_pct": round(100.0 * (len(hC) - len(hA)) / max(len(hA), 1), 2),
            "n_A_not_in_C": len(hA - hC), "pct_A_not_in_C": round(100.0 * len(hA - hC) / max(len(hA), 1), 2),
            "n_C_not_in_A": len(hC - hA), "pct_C_only_share_of_C": round(100.0 * len(hC - hA) / max(len(hC), 1), 2),
            "n_A_not_in_C12h": len(hA - hC12), "pct_A_not_in_C12h": round(100.0 * len(hA - hC12) / max(len(hA), 1), 2),
            "n_common_ABC": len(h_com),
            "common_lan_arm_flips_AC": int((mA["lansoprazole_group"] != mC["lansoprazole_group"]).sum()),
            "common_index_shift_gt1h_AC": int((dt_ac.abs() > 1.0).sum()),
            "common_index_shift_gt6h_AC": int((dt_ac.abs() > 6.0).sum()),
            "common_index_shift_median_hr_AC": round(float(dt_ac.median()), 2) if len(dt_ac) else np.nan,
            "common_index_shift_iqr_lo_hr_AC": round(float(dt_ac.quantile(0.25)), 2) if len(dt_ac) else np.nan,
            "common_index_shift_iqr_hi_hr_AC": round(float(dt_ac.quantile(0.75)), 2) if len(dt_ac) else np.nan,
            "common_base_ecg_elig_flips_AC": int((mA["baseline_qtc_ms"].notna() != mC["baseline_qtc_ms"].notna()).sum()),
            "common_qvc_outcome_flips_AC": int((mA["qvc_event"] != mC["qvc_event"]).sum()),
            "common_index_shift_gt1h_BC": int((dt_bc.abs() > 1.0).sum()),
        })

        # Analysis B: Paired subject_id-cluster bootstrap across BOTH Union Subjects AND Strict Common BaseECG Intersection!
        h_com_base_ecg = (
            set(subs["A_author_rx"].loc[subs["A_author_rx"]["baseline_qtc_ms"].notna(), "hadm_id"])
            & set(subs["B_clean_emar_24h"].loc[subs["B_clean_emar_24h"]["baseline_qtc_ms"].notna(), "hadm_id"])
            & set(subs["C_rx2mar_24h"].loc[subs["C_rx2mar_24h"]["baseline_qtc_ms"].notna(), "hadm_id"])
        )
        for boot_scope, hadm_filter in [
            ("Union_All_BaseECG", None),
            ("Strict_Common_BaseECG", h_com_base_ecg),
            ("Union_BaseAndFuECG", "fu_only"),
        ]:
            arm_cc = {}
            for ak in ("A_author_rx", "B_clean_emar_24h", "C_rx2mar_24h"):
                cc = subs[ak][subs[ak]["baseline_qtc_ms"].notna()].copy()
                if hadm_filter == "fu_only":
                    cc = cc[cc["has_followup_ecg"] == 1].copy()
                elif hadm_filter is not None:
                    cc = cc[cc["hadm_id"].isin(hadm_filter)].copy()
                for c in COVS_R10:
                    cc[c] = pd.to_numeric(cc[c], errors="coerce").fillna(0.0)
                arm_cc[ak] = cc
            sub_ids = sorted(set(arm_cc["A_author_rx"]["subject_id"]) | set(arm_cc["B_clean_emar_24h"]["subject_id"]) | set(arm_cc["C_rx2mar_24h"]["subject_id"]))
            if len(sub_ids) < 50:
                continue
            s2i = {s: i for i, s in enumerate(sub_ids)}
            arm_idx_by_s = {}
            for ak, cc in arm_cc.items():
                buckets = [[] for _ in range(len(sub_ids))]
                for ridx, sid in enumerate(cc["subject_id"].to_numpy()):
                    buckets[s2i[int(sid)]].append(ridx)
                arm_idx_by_s[ak] = buckets
            arm_np = {}
            for ak, cc in arm_cc.items():
                arm_np[ak] = (
                    cc["lansoprazole_group"].to_numpy(dtype=float),
                    cc["qvc_event"].to_numpy(dtype=int),
                    cc["followup_days"].to_numpy(dtype=float),
                    cc[COVS_R10].to_numpy(dtype=float),
                )

            pt = _eval_r10_boot_draw(np.arange(len(sub_ids)), arm_idx_by_s, arm_np)
            if pt is not None:
                rng = np.random.default_rng(42)
                m_list = ["crude_rd_pp", "cox_log_hr"]
                k_list = ["A", "B", "C", "B-A", "C-A", "C-B"]
                b_store = {m: {k: [] for k in k_list} for m in m_list}
                all_draws = [rng.integers(0, len(sub_ids), size=len(sub_ids)) for _ in range(nb)]
                n_workers = min(12, max(1, (os.cpu_count() or 4) // 2))
                chunk_size = max(1, (nb + n_workers * 4 - 1) // (n_workers * 4))
                chunks = [all_draws[i:i + chunk_size] for i in range(0, nb, chunk_size)]
                nv, nf = 0, 0
                with ProcessPoolExecutor(max_workers=n_workers, initializer=_r10_boot_init, initargs=(arm_idx_by_s, arm_np)) as ex:
                    for ch_res in ex.map(_r10_boot_chunk, chunks):
                        for rb in ch_res:
                            if rb is None:
                                nf += 1
                                continue
                            nv += 1
                            for m in m_list:
                                va, vb, vc = rb["A_author_rx"][m], rb["B_clean_emar_24h"][m], rb["C_rx2mar_24h"][m]
                                b_store[m]["A"].append(va); b_store[m]["B"].append(vb); b_store[m]["C"].append(vc)
                                b_store[m]["B-A"].append(vb - va); b_store[m]["C-A"].append(vc - va); b_store[m]["C-B"].append(vc - vb)
                for m in m_list:
                    va0, vb0, vc0 = pt["A_author_rx"][m], pt["B_clean_emar_24h"][m], pt["C_rx2mar_24h"][m]
                    est_map = {"A": va0, "B": vb0, "C": vc0, "B-A": vb0 - va0, "C-A": vc0 - va0, "C-B": vc0 - vb0}
                    for k in k_list:
                        lo, hi = np.percentile(b_store[m][k], [2.5, 97.5]) if nv >= 20 else (np.nan, np.nan)
                        boot_rows.append({
                            "population": pop_lbl, "boot_scope": boot_scope, "n_subjects": len(sub_ids),
                            "metric": m, "arm_or_contrast": k,
                            "estimate": round(float(est_map[k]), 4),
                            "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4),
                            "n_boot_req": nb, "n_boot_valid": nv, "n_boot_failed": nf,
                        })

    df_a = pd.DataFrame(an_a_rows)
    df_ch = pd.DataFrame(churn_rows)
    df_b = pd.DataFrame(boot_rows)
    df_a.to_csv(OUT_DIR / "R10_PMC13547183_analysisA_full_rebuild.csv", index=False)
    df_ch.to_csv(OUT_DIR / "R10_PMC13547183_ddi_overlap_and_index_shift.csv", index=False)
    df_b.to_csv(OUT_DIR / "R10_PMC13547183_paired_subject_bootstrap.csv", index=False)

    print("\n=== R10 ANALYSIS A (ALL POPULATIONS) ===")
    print(df_a.to_string(index=False))
    print("\n=== R10 DDI OVERLAP CHURN & INDEX-TIME SHIFT ===")
    print(df_ch.T.to_string())
    print("\n=== R10 PAIRED SUBJECT-CLUSTER BOOTSTRAP (High-eMAR Strict >=2017) ===")
    print(df_b[df_b["population"] == "High_eMAR_Strict_ge2017"].to_string(index=False))
    print(f"\n[R10 Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
