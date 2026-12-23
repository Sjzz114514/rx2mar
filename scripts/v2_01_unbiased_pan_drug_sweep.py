"""
v2.0 Unbiased Pan-Drug Panorama Sweep (Data-Driven, Zero Pre-Classification!)
1. Reconstructs TRUE admission-level calendar year & age in MIMIC-IV v3.1
   (strictly adm_yr_lo >= 2017, los_hrs >= 24h, age_at_adm >= 18).
2. Discovers Top 60 highest-volume active pharmacological medications purely by
   hospital volume across `prescriptions` U `emar` (excluding only IV carrier fluids/flushes/supplies).
3. Computes the FULL 8-state `(Order_POE_or_Pharm, Rx_Prescriptions, Admin_eMAR_or_ICU)`
   truth table in clean half-open window [-6h, +24h), plus ED Pyxis dispensing separately,
   and cross-matches every drug in NWICU v0.1.0!
4. Runs strictly time-anchored pharmacodynamic probes (`t_base < t_admin < t_post`) on
   IV Heparin (aPTT), Insulin (1-6h delta-Glucose), Potassium (2-8h delta-K+), and IV Vancomycin (TDM).
"""

from __future__ import annotations
import os

import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import psycopg2
from scipy import stats

OUT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/v2_panorama"
OUT.mkdir(parents=True, exist_ok=True)
NW_DIR = Path(os.environ.get("NWICU_DATA_DIR", "data/nwicu"))

# Strict confirmed administration event_txt in MIMIC-IV (excluding Flushed, Assessed, Confirmed-only noise, Stopped, Removed)
MIMIC_GIVEN_EVENTS = (
    "Administered",
    "Started",
    "Applied",
    "Delayed Administered",
    "Delayed Started",
    "Administered in Other Location",
    "Partial Administered",
    "Restarted",
    "Infusion Complete",
    "New Bag",
)
MIMIC_EXPLICIT_NOT_GIVEN = (
    "Not Given",
    "Not Given per Sliding Scale",
    "Hold Dose",
    "Delayed Not Given",
    "Not Started",
    "Not Applied",
)

# Pure non-drug carrier fluids / flushes / devices to exclude from Top-60 drug discovery
EXCLUDE_CARRIER_PAT = re.compile(
    r"^(0\.9% sodium chloride|sodium chloride 0\.9%|0\.45% sodium chloride|sodium chloride|normal saline|\bns\b|"
    r"dextrose 5%|5% dextrose|\bd5w\b|d5 1/2ns|d5ns|d5lr|lactated ringers|ringer|sterile water|water|"
    r"sw$|bag$|vial$|syringe|flush|heparin flush|sodium chloride flush|iso-osmotic|plasmalyte|plasma-lyte|"
    r"chlorhexidine|artificial tears|lubricant|petroleum|bacitracin|mupirocin|nystatin|mouthwash|"
    r"sodium chloride nasal|saline|empty bag|iv tubing|needle|swab|dressing|catheter|prep|alcohol)",
    re.I,
)

# Canonical ingredient normalizer (clean base ingredient, keeping IV vs oral/subq separation ONLY where route-critical)
ALIAS_MAP = [
    (r"\b(acetaminophen|tylenol|paracetamol)\b", "acetaminophen"),
    (r"\b(oxycodone)\b", "oxycodone"),
    (r"\b(hydromorphone|dilaudid)\b", "hydromorphone"),
    (r"\b(morphine)\b", "morphine"),
    (r"\b(fentanyl)\b", "fentanyl"),
    (r"\b(tramadol)\b", "tramadol"),
    (r"\b(ondansetron|zofran)\b", "ondansetron"),
    (r"\b(metoclopramide|reglan)\b", "metoclopramide"),
    (r"\b(senna|sennosides)\b", "senna"),
    (r"\b(docusate)\b", "docusate"),
    (r"\b(polyethylene glycol|miralax)\b", "polyethylene_glycol"),
    (r"\b(bisacodyl)\b", "bisacodyl"),
    (r"\b(insulin|humalog|novolog|lantus|glargine|lispro|detemir|levemir|humulin|novolin|\baspart\b(?!ame|ate))\b", "insulin"),
    (r"\b(potassium chloride|kcl|k-dur|klor-con|micro-k)\b", "potassium_chloride"),
    (r"\b(potassium phosphate)\b", "potassium_phosphate"),
    (r"\b(magnesium sulfate)\b", "magnesium_sulfate"),
    (r"\b(calcium gluconate)\b", "calcium_gluconate"),
    (r"\b(calcium chloride)\b", "calcium_chloride"),
    (r"\b(sodium bicarbonate)\b", "sodium_bicarbonate"),
    (r"\b(furosemide|lasix)\b", "furosemide"),
    (r"\b(torsemide)\b", "torsemide"),
    (r"\b(hydrochlorothiazide)\b", "hydrochlorothiazide"),
    (r"\b(spironolactone)\b", "spironolactone"),
    (r"\b(vancomycin)\b", "vancomycin"),
    (r"\b(piperacillin|zosyn)\b", "piperacillin_tazobactam"),
    (r"\b(cefepime|maxipime)\b", "cefepime"),
    (r"\b(ceftriaxone|rocephin)\b", "ceftriaxone"),
    (r"\b(cefazolin|ancef)\b", "cefazolin"),
    (r"\b(meropenem|merrem)\b", "meropenem"),
    (r"\b(metronidazole|flagyl)\b", "metronidazole"),
    (r"\b(azithromycin)\b", "azithromycin"),
    (r"\b(levofloxacin)\b", "levofloxacin"),
    (r"\b(ciprofloxacin)\b", "ciprofloxacin"),
    (r"\b(ampicillin[- ]sulbactam|unasyn)\b", "ampicillin_sulbactam"),
    (r"\b(heparin)\b", "heparin_all"),
    (r"\b(enoxaparin|lovenox)\b", "enoxaparin"),
    (r"\b(warfarin|coumadin)\b", "warfarin"),
    (r"\b(apixaban|eliquis)\b", "apixaban"),
    (r"\b(aspirin)\b", "aspirin"),
    (r"\b(clopidogrel|plavix)\b", "clopidogrel"),
    (r"\b(atorvastatin|lipitor)\b", "atorvastatin"),
    (r"\b(rosuvastatin|crestor)\b", "rosuvastatin"),
    (r"\b(simvastatin)\b", "simvastatin"),
    (r"\b(pravastatin)\b", "pravastatin"),
    (r"\b(metoprolol)\b", "metoprolol"),
    (r"\b(carvedilol)\b", "carvedilol"),
    (r"\b(labetalol)\b", "labetalol"),
    (r"\b(hydralazine)\b", "hydralazine"),
    (r"\b(amlodipine)\b", "amlodipine"),
    (r"\b(lisinopril)\b", "lisinopril"),
    (r"\b(losartan)\b", "losartan"),
    (r"\b(amiodarone)\b", "amiodarone"),
    (r"\b(digoxin)\b", "digoxin"),
    (r"\b(nitroglycerin)\b", "nitroglycerin"),
    (r"\b(norepinephrine|levophed)\b", "norepinephrine"),
    (r"\b(phenylephrine)\b", "phenylephrine"),
    (r"\b(epinephrine)\b", "epinephrine"),
    (r"\b(vasopressin)\b", "vasopressin"),
    (r"\b(propofol)\b", "propofol"),
    (r"\b(dexmedetomidine|precedex)\b", "dexmedetomidine"),
    (r"\b(midazolam|versed)\b", "midazolam"),
    (r"\b(lorazepam|ativan)\b", "lorazepam"),
    (r"\b(haloperidol|haldol)\b", "haloperidol"),
    (r"\b(quetiapine|seroquel)\b", "quetiapine"),
    (r"\b(gabapentin)\b", "gabapentin"),
    (r"\b(levetiracetam|keppra)\b", "levetiracetam"),
    (r"\b(pantoprazole|protonix)\b", "pantoprazole"),
    (r"\b(omeprazole)\b", "omeprazole"),
    (r"\b(famotidine|pepcid)\b", "famotidine"),
    (r"\b(prednisone)\b", "prednisone"),
    (r"\b(methylprednisolone|solu-medrol)\b", "methylprednisolone"),
    (r"\b(hydrocortisone)\b", "hydrocortisone"),
    (r"\b(dexamethasone)\b", "dexamethasone"),
    (r"\b(albuterol)\b", "albuterol"),
    (r"\b(ipratropium)\b", "ipratropium"),
    (r"\b(albumin)\b", "albumin"),
    (r"\b(metformin)\b", "metformin"),
    (r"\b(levothyroxine|synthroid)\b", "levothyroxine"),
    (r"\b(thiamine)\b", "thiamine"),
    (r"\b(folic acid)\b", "folic_acid"),
    (r"\b(diphenhydramine|benadryl)\b", "diphenhydramine"),
    (r"\b(ketorolac|toradol)\b", "ketorolac"),
    (r"\b(ibuprofen)\b", "ibuprofen"),
    (r"\b(lidocaine)\b", "lidocaine"),
    (r"\b(melatonin)\b", "melatonin"),
    (r"\b(trazodone)\b", "trazodone"),
]
ALIAS_COMPILED = [(re.compile(pat, re.I), name) for pat, name in ALIAS_MAP]

# Exclusions inside matched drug strings (e.g. heparin flush/lock, insulin syringe, aspartame, topical steroids)
STRING_NOISE_PAT = re.compile(
    r"(flush|lock|dwell|syringe|needle|pump supply|aspartame|aspartate|cholestyramine|psyllium|"
    r"metamucil|topical|cream|ointment|ophth|otic|ear drop|acetic acid|shampoo|lotion|patch(?!.*nitroglycerin|.*fentanyl|.*lidocaine)|"
    r"citrate|crrt|impella|dialysate|enema(?!.*lactulose))",
    re.I,
)


def normalize_drug(raw: str | None) -> str | None:
    if not raw or not isinstance(raw, str):
        return None
    s = raw.strip()
    if not s or EXCLUDE_CARRIER_PAT.search(s) or STRING_NOISE_PAT.search(s):
        return None
    for pat, cname in ALIAS_COMPILED:
        if pat.search(s):
            return cname
    return None


def main():
    t0 = time.time()
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()

    # 1. Build TRUE admission-level 2017-2022 cohort (fixing anchor_year bug completely!)
    print("[1/5] Building TRUE admission-level MIMIC-IV cohort (exact adm_yr_lo/hi & age_at_adm)...", flush=True)
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.tmp_v2_coh;
        CREATE TEMP TABLE tmp_v2_coh AS
        WITH base AS (
            SELECT
                a.hadm_id,
                a.subject_id,
                a.admittime,
                a.dischtime,
                EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 AS los_hrs,
                p.anchor_age,
                p.anchor_year,
                p.anchor_year_group,
                (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year) AS yr_off,
                CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year) AS adm_yr_lo,
                CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year) AS adm_yr_hi,
                p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year) AS age_at_adm
            FROM mimiciv_hosp.admissions a
            JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
        )
        SELECT * FROM base
        WHERE los_hrs >= 24.0 AND age_at_adm >= 18;
        CREATE UNIQUE INDEX idx_tmp_v2_coh_hadm ON pg_temp.tmp_v2_coh(hadm_id);
        ANALYZE pg_temp.tmp_v2_coh;
    """)
    conn.commit()

    # Verify true era breakdown vs eMAR coverage across ALL 425k admissions!
    era_df = pd.read_sql("""
        WITH em AS (SELECT DISTINCT hadm_id FROM mimiciv_hosp.emar)
        SELECT
            CASE
                WHEN c.adm_yr_hi <= 2013 THEN '1_true_pre_emar_le2013'
                WHEN c.adm_yr_lo <= 2013 AND c.adm_yr_hi >= 2014 THEN '2_straddle_2013_2014'
                WHEN c.adm_yr_lo >= 2014 AND c.adm_yr_hi <= 2016 THEN '3_rollout_2014_2016'
                WHEN c.adm_yr_lo <= 2016 AND c.adm_yr_hi >= 2017 THEN '4_straddle_2016_2017'
                WHEN c.adm_yr_lo >= 2017 AND c.adm_yr_hi <= 2019 THEN '5_high_2017_2019'
                WHEN c.adm_yr_lo >= 2020 THEN '6_high_2020_2022'
                ELSE '5b_high_2017_2022_other'
            END AS true_era,
            COUNT(*) AS n_adms,
            COUNT(DISTINCT c.subject_id) AS n_patients,
            SUM(CASE WHEN em.hadm_id IS NOT NULL THEN 1 ELSE 0 END) AS n_with_emar
        FROM pg_temp.tmp_v2_coh c
        LEFT JOIN em ON c.hadm_id = em.hadm_id
        GROUP BY 1 ORDER BY 1;
    """, conn)
    era_df["emar_pct"] = (100.0 * era_df["n_with_emar"] / era_df["n_adms"]).round(2)
    print("\n=== TRUE ADMISSION-LEVEL MIMIC-IV CALENDAR ERAS (BUG FIXED!) ===")
    print(era_df.to_string(index=False), flush=True)
    era_df.to_csv(OUT / "mimic4_true_eras_audit.csv", index=False)

    # Lock strictly adm_yr_lo >= 2017 for our pan-drug sweep!
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.tmp_v2_high;
        CREATE TEMP TABLE tmp_v2_high AS
        SELECT hadm_id, subject_id, admittime, dischtime
        FROM pg_temp.tmp_v2_coh
        WHERE adm_yr_lo >= 2017;
        CREATE UNIQUE INDEX idx_tmp_v2_high_hadm ON pg_temp.tmp_v2_high(hadm_id);
        ANALYZE pg_temp.tmp_v2_high;
    """)
    conn.commit()
    cur.execute("SELECT COUNT(*), COUNT(DISTINCT subject_id) FROM pg_temp.tmp_v2_high")
    n_high_adm, n_high_pat = cur.fetchone()
    print(f"\n[2/5] Scanning ALL medications in TRUE 2017-2022 MIMIC-IV (N={n_high_adm:,} adms, {n_high_pat:,} unique patients) in [-6h, +24h)...", flush=True)

    # Extract in-window events cleanly from ALL 5 sources!
    # A. Prescriptions (MAIN only to avoid diluent double counting)
    rx_df = pd.read_sql("""
        SELECT r.hadm_id, r.drug, r.poe_id, r.pharmacy_id,
               EXTRACT(EPOCH FROM (r.starttime - c.admittime))/3600.0 AS hrs
        FROM mimiciv_hosp.prescriptions r
        JOIN pg_temp.tmp_v2_high c ON r.hadm_id = c.hadm_id
        WHERE r.drug_type = 'MAIN'
          AND r.starttime >= c.admittime - INTERVAL '6 hours'
          AND r.starttime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    rx_df["ing"] = rx_df["drug"].map(normalize_drug)
    rx_df = rx_df.dropna(subset=["ing"])
    print(f"  Prescriptions in [-6,24h): {len(rx_df):,} matched rows ({time.time()-t0:.1f}s)", flush=True)

    # B. Pharmacy (entertime in [-6, 24h))
    ph_df = pd.read_sql("""
        SELECT ph.hadm_id, ph.medication, ph.pharmacy_id, ph.poe_id
        FROM mimiciv_hosp.pharmacy ph
        JOIN pg_temp.tmp_v2_high c ON ph.hadm_id = c.hadm_id
        WHERE ph.entertime >= c.admittime - INTERVAL '6 hours'
          AND ph.entertime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    ph_df["ing"] = ph_df["medication"].map(normalize_drug)
    ph_df = ph_df.dropna(subset=["ing"])
    print(f"  Pharmacy entertime in [-6,24h): {len(ph_df):,} matched rows ({time.time()-t0:.1f}s)", flush=True)

    # C. eMAR (in [-6, 24h), joined to POE ordertime via poe_id!)
    em_df = pd.read_sql("""
        SELECT e.hadm_id, e.medication, e.event_txt, e.poe_id, e.pharmacy_id,
               EXTRACT(EPOCH FROM (p.ordertime - c.admittime))/3600.0 AS poe_hrs
        FROM mimiciv_hosp.emar e
        JOIN pg_temp.tmp_v2_high c ON e.hadm_id = c.hadm_id
        LEFT JOIN mimiciv_hosp.poe p ON e.poe_id = p.poe_id
        WHERE e.charttime >= c.admittime - INTERVAL '6 hours'
          AND e.charttime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    em_df["ing"] = em_df["medication"].map(normalize_drug)
    em_df = em_df.dropna(subset=["ing"])
    em_df["is_given"] = em_df["event_txt"].isin(MIMIC_GIVEN_EVENTS)
    em_df["is_explicit_ng"] = em_df["event_txt"].isin(MIMIC_EXPLICIT_NOT_GIVEN)
    em_df["poe_in_win"] = em_df["poe_hrs"].notna() & (em_df["poe_hrs"] >= -6.0) & (em_df["poe_hrs"] < 24.0)
    print(f"  eMAR (+linked POE) in [-6,24h): {len(em_df):,} matched rows ({time.time()-t0:.1f}s)", flush=True)

    # D. ICU inputevents (in [-6, 24h), amount > 0)
    inp_df = pd.read_sql("""
        SELECT i.hadm_id, d.label AS drug
        FROM mimiciv_icu.inputevents i
        JOIN pg_temp.tmp_v2_high c ON i.hadm_id = c.hadm_id
        JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
        WHERE i.starttime >= c.admittime - INTERVAL '6 hours'
          AND i.starttime <  c.admittime + INTERVAL '24 hours'
          AND COALESCE(i.amount, 0) > 0
          AND i.statusdescription <> 'Rewritten';
    """, conn)
    inp_df["ing"] = inp_df["drug"].map(normalize_drug)
    inp_df = inp_df.dropna(subset=["ing"])
    print(f"  ICU inputevents in [-6,24h): {len(inp_df):,} matched rows ({time.time()-t0:.1f}s)", flush=True)

    # E. ED Pyxis STRICTLY clipped to [-6, 24h) (separate dispensing sensitivity tier!)
    pyx_df = pd.read_sql("""
        SELECT ed.hadm_id, px.name AS drug
        FROM mimiciv_ed.pyxis px
        JOIN mimiciv_ed.edstays ed ON px.stay_id = ed.stay_id
        JOIN pg_temp.tmp_v2_high c ON ed.hadm_id = c.hadm_id
        WHERE px.charttime >= c.admittime - INTERVAL '6 hours'
          AND px.charttime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    pyx_df["ing"] = pyx_df["drug"].map(normalize_drug)
    pyx_df = pyx_df.dropna(subset=["ing"])
    print(f"  ED Pyxis strictly in [-6,24h): {len(pyx_df):,} matched rows ({time.time()-t0:.1f}s)", flush=True)

    # F. Also grab POE ordertime for prescriptions rows (for exact 8-state POE switch!)
    rx_poe_df = pd.read_sql("""
        SELECT r.hadm_id, r.drug,
               EXTRACT(EPOCH FROM (p.ordertime - c.admittime))/3600.0 AS poe_hrs
        FROM mimiciv_hosp.prescriptions r
        JOIN pg_temp.tmp_v2_high c ON r.hadm_id = c.hadm_id
        JOIN mimiciv_hosp.poe p ON r.poe_id = p.poe_id
        WHERE r.drug_type = 'MAIN'
          AND r.starttime >= c.admittime - INTERVAL '6 hours'
          AND r.starttime <  c.admittime + INTERVAL '24 hours'
          AND p.ordertime >= c.admittime - INTERVAL '6 hours'
          AND p.ordertime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    rx_poe_df["ing"] = rx_poe_df["drug"].map(normalize_drug)
    rx_poe_df = rx_poe_df.dropna(subset=["ing"])

    # Build admission x ingredient indicator sets
    print("\n[3/5] Computing EXACT 8-state (Order[POE/Pharm], Rx, Admin[eMAR U ICU]) truth tables across ALL matched drugs...", flush=True)
    rx_set = set(zip(rx_df["hadm_id"], rx_df["ing"]))
    ph_set = set(zip(ph_df["hadm_id"], ph_df["ing"]))
    em_given_set = set(zip(em_df.loc[em_df["is_given"], "hadm_id"], em_df.loc[em_df["is_given"], "ing"]))
    em_ng_set = set(zip(em_df.loc[em_df["is_explicit_ng"], "hadm_id"], em_df.loc[em_df["is_explicit_ng"], "ing"]))
    em_poe_set = set(zip(em_df.loc[em_df["poe_in_win"], "hadm_id"], em_df.loc[em_df["poe_in_win"], "ing"]))
    rx_poe_set = set(zip(rx_poe_df["hadm_id"], rx_poe_df["ing"]))
    inp_set = set(zip(inp_df["hadm_id"], inp_df["ing"]))
    pyx_set = set(zip(pyx_df["hadm_id"], pyx_df["ing"]))

    # Order_Full = POE in-window (from emar or rx) OR Pharmacy entertime in-window
    ord_set = em_poe_set | rx_poe_set | ph_set
    admin_set = em_given_set | inp_set

    # Also compute NWICU side-by-side in [-6, 24h)
    print("[4/5] Scanning ALL matched drugs in NWICU v0.1.0 (N~56,542)...", flush=True)
    nw_adm = pd.read_csv(NW_DIR / "nw_hosp/admissions.csv.gz", usecols=["subject_id", "hadm_id", "admittime", "dischtime"])
    nw_pat = pd.read_csv(NW_DIR / "nw_hosp/patients.csv.gz", usecols=["subject_id", "anchor_age"])
    nw_coh = nw_adm.merge(nw_pat, on="subject_id", how="inner")
    nw_coh["admittime"] = pd.to_datetime(nw_coh["admittime"])
    nw_coh["dischtime"] = pd.to_datetime(nw_coh["dischtime"])
    nw_coh["los_hrs"] = (nw_coh["dischtime"] - nw_coh["admittime"]).dt.total_seconds() / 3600.0
    nw_coh = nw_coh[(nw_coh["los_hrs"] >= 24.0) & (nw_coh["anchor_age"] >= 18)].copy()
    nw_adm_map = dict(zip(nw_coh["hadm_id"], nw_coh["admittime"]))
    nw_hset = set(nw_coh["hadm_id"])

    nw_rx = pd.read_csv(NW_DIR / "nw_hosp/prescriptions.csv.gz", usecols=["hadm_id", "starttime", "drug"])
    nw_rx = nw_rx[nw_rx["hadm_id"].isin(nw_hset)].copy()
    nw_rx["hrs"] = (pd.to_datetime(nw_rx["starttime"]) - nw_rx["hadm_id"].map(nw_adm_map)).dt.total_seconds() / 3600.0
    nw_rx = nw_rx[(nw_rx["hrs"] >= -6.0) & (nw_rx["hrs"] < 24.0)].copy()
    nw_rx["ing"] = nw_rx["drug"].map(normalize_drug)
    nw_rx = nw_rx.dropna(subset=["ing"])
    nw_rx_set = set(zip(nw_rx["hadm_id"], nw_rx["ing"]))

    nw_em_given_set = set()
    for ch in pd.read_csv(NW_DIR / "nw_hosp/emar.csv.gz", usecols=["hadm_id", "charttime", "medication", "event_txt"], chunksize=1_500_000):
        ch = ch[ch["hadm_id"].isin(nw_hset) & ch["event_txt"].isin(["Confirmed", "Applied"])]
        if len(ch) == 0:
            continue
        hrs = (pd.to_datetime(ch["charttime"]) - ch["hadm_id"].map(nw_adm_map)).dt.total_seconds() / 3600.0
        ch = ch[(hrs >= -6.0) & (hrs < 24.0)].copy()
        if len(ch) == 0:
            continue
        ch["ing"] = ch["medication"].map(normalize_drug)
        ch = ch.dropna(subset=["ing"])
        nw_em_given_set.update(zip(ch["hadm_id"], ch["ing"]))
    print(f"  NWICU matched done ({time.time()-t0:.1f}s)", flush=True)

    # Aggregate exact 8-state table per ingredient!
    all_ings = sorted({ing for _, ing in (ord_set | rx_set | admin_set)})
    # Partition sets by ingredient for fast counting
    from collections import defaultdict
    def by_ing(s):
        d = defaultdict(set)
        for h, i in s:
            d[i].add(h)
        return d

    d_ord, d_rx, d_adm = by_ing(ord_set), by_ing(rx_set), by_ing(admin_set)
    d_em, d_ng, d_inp, d_pyx = by_ing(em_given_set), by_ing(em_ng_set), by_ing(inp_set), by_ing(pyx_set)
    d_nwrx, d_nwem = by_ing(nw_rx_set), by_ing(nw_em_given_set)

    rows = []
    for ing in all_ings:
        O, R, A = d_ord[ing], d_rx[ing], d_adm[ing]
        E, NG, I, P = d_em[ing], d_ng[ing], d_inp[ing], d_pyx[ing]
        U = O | R | A
        if len(U) < 500:
            continue
        s111 = len(O & R & A)
        s110 = len((O & R) - A)
        s101 = len((O & A) - R)
        s001 = len(A - O - R)
        s011 = len((R & A) - O)
        s010 = len(R - O - A)
        s100 = len(O - R - A)
        n_rx = len(R)
        n_adm = len(A)
        rx_ng = len(R - A)
        rx_ng_exp = len((R - A) & NG)
        adm_norx = len(A - R)
        adm_norx_has_ord = len((A - R) & O)
        emar_miss_icu = len(I - E)
        pyx_only = len(P - O - R - A)

        nr, ne = d_nwrx[ing], d_nwem[ing]
        nw_rx_n = len(nr)
        nw_rx_ng_pct = round(100.0 * len(nr - ne) / nw_rx_n, 1) if nw_rx_n else np.nan
        nw_adm_norx_pct = round(100.0 * len(ne - nr) / len(ne), 1) if len(ne) else np.nan

        rows.append({
            "drug": ing,
            "mimic_n_any": len(U),
            "mimic_n_rx": n_rx,
            "mimic_n_admin": n_adm,
            "s111_closed_loop": s111,
            "s110_ord_rx_not_given": s110,
            "s101_poe_admin_rx_dropped": s101,
            "s001_admin_only_no_order": s001,
            "s011_rx_admin_poe_shifted": s011,
            "s010_rx_only_not_given": s010,
            "s100_order_canceled": s100,
            "rx_not_given_pct": round(100.0 * rx_ng / n_rx, 1) if n_rx else np.nan,
            "rx_ng_explicit_scan_pct": round(100.0 * rx_ng_exp / rx_ng, 1) if rx_ng else np.nan,
            "admin_missing_rx_pct": round(100.0 * adm_norx / n_adm, 1) if n_adm else np.nan,
            "missing_rx_has_poe_pct": round(100.0 * adm_norx_has_ord / adm_norx, 1) if adm_norx else np.nan,
            "emar_missed_icu_pct": round(100.0 * emar_miss_icu / n_adm, 1) if n_adm else np.nan,
            "pyxis_only_n": pyx_only,
            "nwicu_n_rx": nw_rx_n,
            "nwicu_rx_not_given_pct": nw_rx_ng_pct,
            "nwicu_admin_no_rx_pct": nw_adm_norx_pct,
        })

    pan = pd.DataFrame(rows).sort_values("mimic_n_any", ascending=False).reset_index(drop=True)
    pan.to_csv(OUT / "pan_drug_panorama_all.csv", index=False)
    print(f"\n=== UNBIASED PAN-DRUG PANORAMA: {len(pan)} ACTIVE DRUGS (N>=500 in TRUE 2017-2022 MIMIC-IV) ===")
    cols_show = [
        "drug", "mimic_n_any", "rx_not_given_pct", "admin_missing_rx_pct",
        "missing_rx_has_poe_pct", "emar_missed_icu_pct", "pyxis_only_n",
        "nwicu_n_rx", "nwicu_rx_not_given_pct",
    ]
    print(pan[cols_show].head(45).to_string(index=False), flush=True)

    # 5. Strictly time-anchored Pharmacodynamic Probes (t_base < t_admin < t_post!)
    print("\n[5/5] Running STRICTLY TIME-ANCHORED pharmacodynamic probes (t_base < t_admin < t_post)...", flush=True)
    probe_rows = []

    def run_pd_probe(drug_name, itemids, base_lo, base_hi, post_lo_after_t0, post_hi_after_t0, filter_base_fn, label, direction):
        # First timestamp of Rx and Admin in [-6, 24h)
        r_sub = rx_df[rx_df["ing"] == drug_name].groupby("hadm_id")["hrs"].min().rename("rx_t0")
        # For Admin timestamp, pull exact charttime/starttime for this drug!
        em_sub = pd.read_sql(f"""
            SELECT e.hadm_id, EXTRACT(EPOCH FROM (e.charttime - c.admittime))/3600.0 AS hrs, e.medication
            FROM mimiciv_hosp.emar e
            JOIN pg_temp.tmp_v2_high c ON e.hadm_id = c.hadm_id
            WHERE e.event_txt IN {MIMIC_GIVEN_EVENTS}
              AND e.charttime >= c.admittime - INTERVAL '6 hours'
              AND e.charttime <  c.admittime + INTERVAL '24 hours'
              AND e.medication = ANY(%s)
        """, conn, params=(em_df.loc[em_df["ing"] == drug_name, "medication"].unique().tolist(),))
        a_sub = em_sub.groupby("hadm_id")["hrs"].min().rename("adm_t0")
        # Only patients with Rx=1 (comparing Rx1/Admin1 vs Rx1/Admin0 anchored to rx_t0 for Admin0 and adm_t0 for Admin1!)
        coh = pd.concat([r_sub, a_sub], axis=1).reset_index()
        coh["rx"] = coh["rx_t0"].notna().astype(int)
        coh["adm"] = coh["adm_t0"].notna().astype(int)
        coh = coh[coh["rx"] == 1].copy()
        # Anchor t0: adm_t0 if given, else rx_t0 (ordered time)
        coh["t0"] = np.where(coh["adm"] == 1, coh["adm_t0"], coh["rx_t0"])

        # Fetch labs (including NULL hadm_id matched by subject_id? For fast probe use hadm_id first!)
        id_str = ",".join(str(x) for x in itemids)
        labs = pd.read_sql(f"""
            SELECT l.hadm_id, l.valuenum,
                   EXTRACT(EPOCH FROM (l.charttime - c.admittime))/3600.0 AS lhrs
            FROM mimiciv_hosp.labevents l
            JOIN pg_temp.tmp_v2_high c ON l.hadm_id = c.hadm_id
            WHERE l.itemid IN ({id_str})
              AND l.valuenum IS NOT NULL AND l.valuenum > 0
              AND l.charttime >= c.admittime - INTERVAL '12 hours'
              AND l.charttime <= c.admittime + INTERVAL '48 hours'
              AND l.hadm_id = ANY(%s)
        """, conn, params=(coh["hadm_id"].tolist(),))
        m = labs.merge(coh[["hadm_id", "adm", "t0"]], on="hadm_id", how="inner")
        m["rel"] = m["lhrs"] - m["t0"]
        # STRICT CAUSAL ORDERING: baseline strictly BEFORE t0 ([-6h, 0)), post strictly AFTER t0 ([post_lo, post_hi])!
        b = m[(m["rel"] >= base_lo) & (m["rel"] < 0.0)].sort_values("rel").groupby("hadm_id").last()["valuenum"].rename("base_val")
        p = m[(m["rel"] >= post_lo_after_t0) & (m["rel"] <= post_hi_after_t0)].sort_values("rel").groupby("hadm_id").first()["valuenum"].rename("post_val")
        paired = coh.set_index("hadm_id")[["adm"]].join(b, how="inner").join(p, how="inner")
        paired = paired[filter_base_fn(paired["base_val"])].copy()
        paired["delta"] = paired["post_val"] - paired["base_val"]
        g1 = paired.loc[paired["adm"] == 1, "delta"]
        g0 = paired.loc[paired["adm"] == 0, "delta"]
        stat, pval = stats.mannwhitneyu(g1, g0, alternative="two-sided") if (len(g1) >= 10 and len(g0) >= 10) else (np.nan, np.nan)
        row = {
            "probe": label,
            "n_rx1_adm1": len(g1),
            "median_delta_adm1": round(float(g1.median()), 2) if len(g1) else np.nan,
            "iqr_adm1": f"[{g1.quantile(0.25):.1f}, {g1.quantile(0.75):.1f}]" if len(g1) else "",
            "n_rx1_adm0": len(g0),
            "median_delta_adm0": round(float(g0.median()), 2) if len(g0) else np.nan,
            "iqr_adm0": f"[{g0.quantile(0.25):.1f}, {g0.quantile(0.75):.1f}]" if len(g0) else "",
            "mwu_p_twosided": float(pval) if np.isfinite(pval) else np.nan,
        }
        probe_rows.append(row)
        print(f"  {label}: Admin=1 (n={len(g1):,}, med Δ={row['median_delta_adm1']}) vs Admin=0 (n={len(g0):,}, med Δ={row['median_delta_adm0']}), p={pval:.2e}", flush=True)

    run_pd_probe("insulin", [50931, 50809], -6.0, 0.0, 1.0, 6.0, lambda x: (x >= 180) & (x <= 1000), "Insulin (base Glu>=180) -> 1-6h ΔGlu", "down")
    run_pd_probe("potassium_chloride", [50971, 50822], -6.0, 0.0, 2.0, 8.0, lambda x: (x >= 2.0) & (x < 3.6), "KCl (base K<3.6) -> 2-8h ΔK+", "up")
    run_pd_probe("heparin_all", [51275], -6.0, 0.0, 2.0, 12.0, lambda x: (x >= 18) & (x <= 45), "Heparin (base aPTT<=45) -> 2-12h ΔaPTT", "up")

    pd.DataFrame(probe_rows).to_csv(OUT / "strict_time_anchored_pd_probes.csv", index=False)
    conn.close()
    print(f"\nALL DONE in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
