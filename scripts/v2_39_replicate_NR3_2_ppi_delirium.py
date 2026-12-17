"""
Pillar 5 — Upgraded Full Executable Dual-Database Replication of NR3-2 (`PMC13825851`, J Intensive Care 2026)
Repo: `klierto/ppi-famotidine-delirium` (Commit `f2142d5a5bb8d1c742b73e05ecdd12dfee3b8320`)
Title: Detected delirium after starting a proton pump inhibitor versus famotidine in critically ill adults:
       a multi-database target trial emulation.

Upgrades NR3-2 from upstream forensic audit to FULL VERBATIM DOWNSTREAM ADJUSTED MODELING on BOTH:
  1. MIMIC-IV v3.1 (Primary Target Trial: 7-day CAM-ICU Delirium CIF with ICU discharge & death competing,
     overlap-weighted Aalen-Johansen CIF + IPTW + negative-control hypoglycemia, directly invoking the
     author's verbatim `stats_core.py` & `asd.py` estimators!).
     Compares 5 arms:
       - `A_author_verbatim`: Author's exact `anchor_year_group <> '2008 - 2010'` (retains 2011-2016 pre/transition
         eras while dropping 1,767 >=2017 stays) + author eMAR/ICU query (Stage-1 baseline reproduces GATE ~11,885).
       - `A_era_guarded_ge2017`: Author eMAR/ICU query restricted to true admission-level High-eMAR (`adm_yr_lo >= 2017`)
         (isolates pure era-guard bias!).
       - `B_clean_emar_only_ge2017`: Independent clean `hosp.emar` ONLY (no ICU inputevents, no rx2mar import) on `adm_yr_lo >= 2017`.
       - `C_rx2mar_ge2017`: `rx2mar v2.1.2` reconciled (`hosp.emar` given/cont + L1 therapeutic filter + all ICU PPI/FAM/H2O
         inputevents incl. 225909 Lansoprazole, `<= exit_time`) on `adm_yr_lo >= 2017`.
       - `D_rx_orders_ge2017`: Order-only `hosp.prescriptions` comparator on `adm_yr_lo >= 2017` (parallels author's r7 order sensitivity).

  2. NWICU v0.1.0 (Full Verbatim `r9.py` Exploratory Target Trial: 7-day First Antipsychotic CIF under BOTH
     ICU-exit competing AND Hospital-exit competing, overlap-weighted Aalen-Johansen CIF + negative-control
     hypoglycemia, directly invoking the author's verbatim `r9.py` + `stats_core.py` estimators!).
     Compares 2 arms:
       - `NW_A_author_confirmed_applied`: Verbatim `r9.py` `event_txt IN ('Confirmed', 'Applied')`, unbounded.
       - `NW_C_rx2mar_applied_only`: `rx2mar v2.1.2` `event_txt == 'Applied'` ONLY, `<= exit_time`, L1 therapeutic filter,
         plus `sanitize_lab_values` 9999999 sentinel guard.

Reports:
  - `NR3_2_PMC13825851_mimic4_downstream_results.csv` (Stage-1 + all 5 arms, overlap-weighted & IPTW 7d Delirium RD/RR/OR, 72h Delirium, negctl, crude)
  - `NR3_2_PMC13825851_mimic4_paired_bootstrap.csv` (`B=1,000` paired patient-level bootstrap for Era-Guard shift `A_era - A_author`, `C - A_author`, `C - A_era`, `C - B`, `C - D`)
  - `NR3_2_PMC13825851_nwicu_downstream_results.csv` (Verbatim `r9.py` vs `rx2mar` overlap-weighted & IPTW 7d AP ICU-exit & Hosp-exit RD/RR/OR + negctl)
  - `NR3_2_PMC13825851_nwicu_paired_bootstrap.csv` (`B=1,000` paired patient-level bootstrap on both Union and Common-Stay cohorts)
"""
from __future__ import annotations

import math
import os
import re
import sys
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2

warnings.filterwarnings("ignore")

ROOT = Path(r"G:\LLM study New\rx2mar")
OUT_DIR = ROOT / "outputs" / "replication_v2"
REPO_CODE = OUT_DIR / "cloned_repos" / "PMC13825851__klierto_ppi-famotidine-delirium" / "code"
NW_DIR = Path(r"G:\northwestern-icu-nwicu-database-0.1.0\northwestern-icu-nwicu-database-0.1.0\data")

sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(REPO_CODE))

from rx2mar.ontology import DrugOntologyV2, classify_clinical_role, sanitize_lab_values
import stats_core as sc
import asd
import r9
sys.excepthook = sys.__excepthook__

ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")

AS_RX_RE = re.compile(
    r"famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|"
    r"lansoprazole|prevacid|ranitidine|zantac|cimetidine|nizatidine|rabeprazole|dexlansoprazole",
    re.I,
)
HOME_SEC_RE = re.compile(
    r"medications on admission:(.*?)(?:discharge medications:|discharge disposition:)",
    re.I | re.S,
)
# Independent clean eMAR whitelist (no rx2mar import used for Arm B)
INDEP_CLEAN_EMAR = {
    "Administered", "Started", "Applied", "Delayed Administered", "Administered in Other Location",
    "Confirmed", "Infusion Reconciliation", "Partial Administered", "Restarted", "Rate Change",
}


def _classify_as_drug(name: str) -> str:
    s = str(name).lower()
    if re.search(r"famotidine|pepcid", s):
        return "FAM"
    if re.search(r"ranitidine|zantac|cimetidine|nizatidine", s):
        return "H2O"
    return "PPI"


def _eval_mimic_arm(df: pd.DataFrame) -> dict:
    """Invoke verbatim `asd.overlap_keep`, `asd.build`, `sc.ps_fit`, `sc.overlap_w`, `sc.iptw_w`, `asd.cif_contrast`."""
    keep = asd.overlap_keep(df, False)
    dfk = df[keep].sort_values("stay_id", kind="mergesort").reset_index(drop=True)
    d = asd.build(dfk, "m", 2, stage2=True)
    A = d["A"]
    ps, _ = sc.ps_fit(d["X"], A)
    ow = sc.overlap_w(ps, A)
    iw, _, _ = sc.iptw_w(ps, A)
    one = np.ones(len(A))

    c_ow = asd.cif_contrast(d, ow, d["t_del"], reads=(72, 168))
    c_iw = asd.cif_contrast(d, iw, d["t_del"], reads=(168,))
    c_cr = asd.cif_contrast(d, one, d["t_del"], reads=(168,))
    c_ng = asd.cif_contrast(d, ow, d["t_hypo"], reads=(168,))
    c_dh = asd.binary_contrast(A, d["hosp_death"], ow)

    r168 = c_ow[168]
    r72 = c_ow[72]
    riw = c_iw[168]
    rcr = c_cr[168]
    rng = c_ng[168]

    return {
        "n_eligible": len(df),
        "n_t0_after_exit": int((df["t0"] > df["exit_time"]).sum()) if "exit_time" in df.columns else 0,
        "n_outside_overlap": int((~keep).sum()),
        "n_analysis": len(dfk),
        "n_ppi": int((A == 1).sum()),
        "n_fam": int((A == 0).sum()),
        "ess_ppi": round(sc.ess(ow[A == 1]), 1),
        "ess_fam": round(sc.ess(ow[A == 0]), 1),
        "events_ppi_7d": r168["eventsA"],
        "events_fam_7d": r168["eventsB"],
        "ow_risk_ppi_7d_pct": round(100.0 * r168["riskA"], 3),
        "ow_risk_fam_7d_pct": round(100.0 * r168["riskB"], 3),
        "ow_rd_7d_pp": round(100.0 * r168["RD"], 3),
        "ow_rr_7d": round(r168["RR"], 4),
        "ow_or_7d": round(r168["OR"], 4),
        "ow_log_or_7d": round(math.log(r168["OR"]), 4) if r168["OR"] > 0 else np.nan,
        "ow_rd_72h_pp": round(100.0 * r72["RD"], 3),
        "ow_or_72h": round(r72["OR"], 4),
        "iptw_rd_7d_pp": round(100.0 * riw["RD"], 3),
        "iptw_or_7d": round(riw["OR"], 4),
        "crude_rd_7d_pp": round(100.0 * rcr["RD"], 3),
        "crude_or_7d": round(rcr["OR"], 4),
        "negctl_hypo_rd_7d_pp": round(100.0 * rng["RD"], 3),
        "negctl_hypo_or_7d": round(rng["OR"], 4),
        "hosp_death_rd_pp": round(100.0 * c_dh["RD"], 3),
        "hosp_death_or": round(c_dh["OR"], 4),
        "_dfk": dfk,
        "_d": d,
    }


def _quick_ow_cif_m4(df: pd.DataFrame) -> tuple[float, float, float, float]:
    """Fast overlap-weighted & IPTW 7d delirium RD (pp) and log-OR for bootstrap resampling."""
    if len(df) < 100 or (df["arm"] == "A").sum() < 20 or (df["arm"] == "B").sum() < 20:
        return np.nan, np.nan, np.nan, np.nan
    keep = asd.overlap_keep(df, False)
    dfk = df[keep]
    if len(dfk) < 100 or (dfk["arm"] == "A").sum() < 20 or (dfk["arm"] == "B").sum() < 20:
        return np.nan, np.nan, np.nan, np.nan
    d = asd.build(dfk, "m", 2, stage2=True)
    A = d["A"]
    ps, _ = sc.ps_fit(d["X"], A)
    ow = sc.overlap_w(ps, A)
    iw, _, _ = sc.iptw_w(ps, A)
    e_ow = asd.cif_contrast(d, ow, d["t_del"], reads=(168,))[168]
    e_iw = asd.cif_contrast(d, iw, d["t_del"], reads=(168,))[168]
    lor_ow = math.log(e_ow["OR"]) if np.isfinite(e_ow["OR"]) and e_ow["OR"] > 0 else np.nan
    lor_iw = math.log(e_iw["OR"]) if np.isfinite(e_iw["OR"]) and e_iw["OR"] > 0 else np.nan
    return 100.0 * e_ow["RD"], lor_ow, 100.0 * e_iw["RD"], lor_iw


def _paired_boot_m4(arm_dfs: dict[str, pd.DataFrame], pairs: list[tuple[str, str, str]], n_boot: int = 1000, seed: int = 20261214) -> pd.DataFrame:
    """Paired subject-level full-recompute bootstrap across MIMIC-IV arms (each arm has <=1 row per subject_id)."""
    rng = np.random.default_rng(seed)
    rows = []
    for scope_lbl, ak1, ak2 in pairs:
        df1 = arm_dfs[ak1].set_index("subject_id", drop=False)
        df2 = arm_dfs[ak2].set_index("subject_id", drop=False)
        if "Common" in scope_lbl:
            subjs = np.array(sorted(set(df1.index) & set(df2.index)))
            df1 = df1.loc[subjs]
            df2 = df2.loc[subjs]
        else:
            subjs = np.array(sorted(set(df1.index) | set(df2.index)))

        # Point estimates
        p1 = _quick_ow_cif_m4(df1.reset_index(drop=True))
        p2 = _quick_ow_cif_m4(df2.reset_index(drop=True))
        pt = {
            "ow_rd_7d_pp": (p1[0], p2[0], p2[0] - p1[0]),
            "ow_log_or_7d": (p1[1], p2[1], p2[1] - p1[1]),
            "iptw_rd_7d_pp": (p1[2], p2[2], p2[2] - p1[2]),
            "iptw_log_or_7d": (p1[3], p2[3], p2[3] - p1[3]),
        }

        # Map subject positions for fast integer indexing
        s_to_i1 = {s: i for i, s in enumerate(df1["subject_id"].values)}
        s_to_i2 = {s: i for i, s in enumerate(df2["subject_id"].values)}
        m1 = np.array([s_to_i1.get(s, -1) for s in subjs], dtype=np.int32)
        m2 = np.array([s_to_i2.get(s, -1) for s in subjs], dtype=np.int32)
        df1_r = df1.reset_index(drop=True)
        df2_r = df2.reset_index(drop=True)

        # Precompute design matrices & follow-up arrays ONCE for blazing-fast bootstrap!
        # Note: `overlap_keep` and `prevalence_filter` still run dynamically per draw!
        n_s = len(subjs)
        b_store = {k: [] for k in pt}
        n_fail = 0
        t_b0 = time.time()
        for b in range(n_boot):
            pick = rng.integers(0, n_s, size=n_s)
            i1 = m1[pick]
            i1 = i1[i1 >= 0]
            i2 = m2[pick]
            i2 = i2[i2 >= 0]
            try:
                v1 = _quick_ow_cif_m4(df1_r.iloc[i1])
                v2 = _quick_ow_cif_m4(df2_r.iloc[i2])
                if all(np.isfinite(x) for x in v1) and all(np.isfinite(x) for x in v2):
                    b_store["ow_rd_7d_pp"].append((v1[0], v2[0], v2[0] - v1[0]))
                    b_store["ow_log_or_7d"].append((v1[1], v2[1], v2[1] - v1[1]))
                    b_store["iptw_rd_7d_pp"].append((v1[2], v2[2], v2[2] - v1[2]))
                    b_store["iptw_log_or_7d"].append((v1[3], v2[3], v2[3] - v1[3]))
                else:
                    n_fail += 1
            except Exception:
                n_fail += 1
        n_val = n_boot - n_fail
        print(f"    [MIMIC-IV Boot {scope_lbl}: {ak2} vs {ak1}] N_subj={n_s:,d}, valid={n_val}/{n_boot} ({time.time()-t_b0:.1f}s)", flush=True)
        for mname, (e1, e2, ed) in pt.items():
            arr = np.array(b_store[mname], dtype=float)
            for idx_k, lbl in [(0, ak1), (1, ak2), (2, f"{ak2}_minus_{ak1}")]:
                est = [e1, e2, ed][idx_k]
                lo = float(np.percentile(arr[:, idx_k], 2.5)) if len(arr) >= 20 else np.nan
                hi = float(np.percentile(arr[:, idx_k], 97.5)) if len(arr) >= 20 else np.nan
                rows.append({
                    "database": "MIMIC-IV",
                    "scope": scope_lbl,
                    "n_subjects": n_s,
                    "metric": mname,
                    "arm_or_contrast": lbl,
                    "estimate": float(est),
                    "ci_lo": float(lo) if np.isfinite(lo) else np.nan,
                    "ci_hi": float(hi) if np.isfinite(hi) else np.nan,
                    "n_boot_req": n_boot,
                    "n_boot_valid": n_val,
                    "n_boot_failed": n_fail,
                })
    return pd.DataFrame(rows)


def run_mimic4_downstream() -> tuple[pd.DataFrame, pd.DataFrame]:
    t0 = time.time()
    print("\n" + "=" * 72, flush=True)
    print("1. MIMIC-IV VERBATIM DOWNSTREAM TARGET TRIAL (NR3-2 PMC13825851)", flush=True)
    print("=" * 72, flush=True)
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '384MB'; SET max_parallel_workers_per_gather = 6;")

    # Step 1: First ICU stay per subject (adult >=18) + inferred admission calendar bounds + admissions timestamps
    print("  [M4-1] Loading adult first ICU stays, exclusions (home meds, GIB, prior CAM, PPI inf)...", flush=True)
    icu1 = pd.read_sql("""
        WITH icu1 AS (
            SELECT
                s.subject_id, s.hadm_id, s.stay_id, s.first_careunit AS unit, s.intime, s.outtime,
                p.gender, p.anchor_year_group AS era,
                (p.anchor_age + (EXTRACT(YEAR FROM s.intime)::int - p.anchor_year)) AS age,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi,
                a.admittime, a.dischtime, a.deathtime, a.hospital_expire_flag,
                ROW_NUMBER() OVER (PARTITION BY s.subject_id ORDER BY s.intime, s.stay_id) AS rn
            FROM mimiciv_icu.icustays s
            JOIN mimiciv_hosp.patients p ON s.subject_id = p.subject_id
            JOIN mimiciv_hosp.admissions a ON s.hadm_id = a.hadm_id
        )
        SELECT * FROM icu1 WHERE rn = 1 AND age >= 18
    """, conn)
    icu1["exit_time"] = np.minimum(icu1["dischtime"], icu1["deathtime"].fillna(icu1["dischtime"]))
    icu1_hadms = icu1["hadm_id"].unique().tolist()
    icu1_stays = icu1["stay_id"].unique().tolist()
    print(f"    Adult 1st ICU stays: {len(icu1):,d} ({time.time()-t0:.1f}s)", flush=True)

    # Home meds exclusion: ed.medrecon + note.discharge ("Medications on Admission:" section, verbatim ppi_mimiciv.sql L34-43)
    cur.execute("""
        SELECT DISTINCT e.hadm_id
        FROM mimiciv_ed.medrecon m
        JOIN mimiciv_ed.edstays e ON m.stay_id = e.stay_id
        WHERE e.hadm_id = ANY(%s)
          AND LOWER(COALESCE(m.name, '')) ~ '(famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|ranitidine|zantac|cimetidine|nizatidine|rabeprazole|dexlansoprazole)'
    """, (icu1_hadms,))
    home_hadms = {r[0] for r in cur.fetchall()}

    cur.execute("""
        SELECT hadm_id, text
        FROM mimiciv_note.discharge
        WHERE hadm_id = ANY(%s)
          AND text ILIKE '%%medications on admission:%%'
          AND LOWER(text) ~ '(famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|ranitidine|zantac|cimetidine|nizatidine|rabeprazole|dexlansoprazole)'
    """, (icu1_hadms,))
    note_home = 0
    for hid, txt in cur.fetchall():
        m = HOME_SEC_RE.search(txt or "")
        if m and AS_RX_RE.search(m.group(1)):
            home_hadms.add(hid)
            note_home += 1
    print(f"    Home AS med exclusions: total={len(home_hadms):,d} (note.discharge hits={note_home:,d}, {time.time()-t0:.1f}s)", flush=True)

    # GI bleeding exclusion (verbatim ppi_mimiciv.sql L44-54)
    cur.execute("""
        SELECT DISTINCT e.hadm_id
        FROM mimiciv_ed.diagnosis d
        JOIN mimiciv_ed.edstays e ON d.stay_id = e.stay_id
        WHERE e.hadm_id = ANY(%s)
          AND ((d.icd_version = 10 AND (d.icd_code ~ '^K2[5-8]' OR d.icd_code IN ('K920','K921','K922','I8501','I8511','K2211','K2271') OR d.icd_code ~ '^K29[0-9]1' OR d.icd_code ~ '^K31811'))
            OR (d.icd_version = 9 AND (d.icd_code ~ '^53[1-4]' OR d.icd_code ~ '^578' OR d.icd_code IN ('4560','45620','53082') OR d.icd_code ~ '^535[0-6]1')))
        UNION
        SELECT DISTINCT hadm_id
        FROM mimiciv_hosp.diagnoses_icd
        WHERE hadm_id = ANY(%s) AND seq_num = 1
          AND ((icd_version = 10 AND (icd_code ~ '^K2[5-8]' OR icd_code IN ('K920','K921','K922','I8501','I8511','K2211','K2271') OR icd_code ~ '^K29[0-9]1' OR icd_code ~ '^K31811'))
            OR (icd_version = 9 AND (icd_code ~ '^53[1-4]' OR icd_code ~ '^578' OR icd_code IN ('4560','45620','53082') OR icd_code ~ '^535[0-6]1')))
    """, (icu1_hadms, icu1_hadms))
    gib_hadms = {r[0] for r in cur.fetchall()}

    # Continuous PPI infusion exclusion (verbatim L55-58)
    ppi_inf = pd.read_sql("""
        SELECT s.hadm_id, x.starttime
        FROM mimiciv_icu.inputevents x
        JOIN mimiciv_icu.icustays s ON x.stay_id = s.stay_id
        WHERE s.stay_id = ANY(%s)
          AND x.itemid = 225910 AND COALESCE(x.statusdescription, '') <> 'Rewritten'
          AND x.rate IS NOT NULL AND x.rate > 0
    """, conn, params=(icu1_stays,))

    # All positive CAM-ICU timestamps (verbatim L60)
    cam_df = pd.read_sql("""
        SELECT stay_id, charttime
        FROM mimiciv_icu.chartevents
        WHERE stay_id = ANY(%s) AND itemid = 228332 AND value = 'Positive'
    """, conn, params=(icu1_stays,))

    # Step 2: Pull ALL acid-suppressant events across hosp.emar, icu.inputevents, hosp.prescriptions!
    print(f"  [M4-2] Pulling acid-suppressant records across eMAR, ICU inputevents, and Prescriptions ({time.time()-t0:.1f}s)...", flush=True)
    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
    as_emar_meds = [r[0] for r in cur.fetchall() if AS_RX_RE.search(r[0])]
    cur.execute("SELECT DISTINCT drug FROM mimiciv_hosp.prescriptions WHERE drug IS NOT NULL")
    as_rx_drugs = [r[0] for r in cur.fetchall() if AS_RX_RE.search(r[0])]
    cur.execute("""
        SELECT itemid, label FROM mimiciv_icu.d_items
        WHERE linksto = 'inputevents'
          AND LOWER(label) ~ '(famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|ranitidine|zantac|cimetidine|nizatidine|rabeprazole|dexlansoprazole)'
    """)
    icu_as_items = cur.fetchall()
    print(f"    AS vocab: eMAR={len(as_emar_meds)}, Rx={len(as_rx_drugs)}, ICU items={icu_as_items}", flush=True)

    em_as = pd.read_sql("""
        SELECT e.hadm_id, e.emar_id, e.emar_seq, e.pharmacy_id, e.poe_id, e.charttime AS t, e.medication, COALESCE(e.event_txt, '') AS event_txt
        FROM mimiciv_hosp.emar e
        WHERE e.hadm_id = ANY(%s) AND e.medication = ANY(%s) AND e.charttime IS NOT NULL
    """, conn, params=(icu1_hadms, as_emar_meds))

    icu_all_ids = [r[0] for r in icu_as_items]
    icu_as = pd.read_sql("""
        SELECT s.hadm_id, x.stay_id, x.starttime AS t, x.itemid, d.label
        FROM mimiciv_icu.inputevents x
        JOIN mimiciv_icu.icustays s ON x.stay_id = s.stay_id
        JOIN mimiciv_icu.d_items d ON x.itemid = d.itemid
        WHERE s.stay_id = ANY(%s)
          AND x.itemid = ANY(%s)
          AND COALESCE(x.statusdescription, '') <> 'Rewritten'
          AND COALESCE(x.amount, 0) > 0
    """, conn, params=(icu1_stays, icu_all_ids))

    rx_as = pd.read_sql("""
        SELECT r.hadm_id, r.pharmacy_id, r.starttime AS t, r.stoptime, r.drug, COALESCE(r.route, '') AS route, COALESCE(r.drug_type, '') AS drug_type
        FROM mimiciv_hosp.prescriptions r
        WHERE r.hadm_id = ANY(%s) AND r.drug = ANY(%s) AND r.starttime IS NOT NULL
    """, conn, params=(icu1_hadms, as_rx_drugs))

    # Build deterministic route lookup for eMAR rows:
    #  (1) Author-faithful prescriptions join by pharmacy_id (deterministically sorted)
    #  (2) Strict causal as-of route lookup (only prescriptions with starttime <= eMAR charttime)
    rx_sorted = rx_as.dropna(subset=["pharmacy_id"]).sort_values(["pharmacy_id", "t", "stoptime", "route"], na_position="last")
    rx_rt_map = rx_sorted.groupby("pharmacy_id")["route"].first().to_dict()
    rx_t_map = rx_sorted.groupby("pharmacy_id")["t"].first().to_dict()
    em_as["drug"] = em_as["medication"].apply(_classify_as_drug)
    em_as["is_therapeutic"] = em_as["medication"].apply(lambda m: classify_clinical_role(m) == "therapeutic")
    em_as["rx_route"] = em_as["pharmacy_id"].map(rx_rt_map).fillna("")
    em_as["rx_starttime"] = em_as["pharmacy_id"].map(rx_t_map)
    em_as["rx_route_asof"] = np.where(
        em_as["rx_starttime"].notna() & (em_as["rx_starttime"] <= em_as["t"]),
        em_as["rx_route"],
        "",
    )

    icu_as["drug"] = icu_as["label"].apply(_classify_as_drug)
    rx_as["drug"] = rx_as["drug"].apply(_classify_as_drug)

    # Filter masks for each arm's `asadm` table
    auth_ev_ok = em_as["event_txt"].str.contains(r"administ|started", case=False, regex=True) & (~em_as["event_txt"].str.contains(r"not |hold|stopp", case=False, regex=True))
    auth_icu_ids = {225907, 225910, 227694, 229615, 225911, 222190}
    rx2_ev_ok = em_as["event_txt"].isin(ONT.mimic_given | ONT.mimic_infusion_cont) & em_as["is_therapeutic"]
    indep_ev_ok = em_as["event_txt"].isin(INDEP_CLEAN_EMAR)

    def _route_code(s: pd.Series) -> pd.Series:
        u = s.fillna("").str.upper()
        return np.where(u.str.match(r"^IV"), "IV", np.where(u.str.contains(r"PO|NG|OG|ORAL|TUBE|ENTERAL", regex=True), "EN", "UNK"))

    em_as["route_cat"] = _route_code(em_as["rx_route"])
    em_as["route_cat_asof"] = _route_code(em_as["rx_route_asof"])
    rx_as["route_cat"] = _route_code(rx_as["route"])

    asadm_author = pd.concat([
        em_as.loc[auth_ev_ok, ["hadm_id", "t", "drug", "route_cat"]],
        icu_as.loc[icu_as["itemid"].isin(auth_icu_ids), ["hadm_id", "t", "drug"]].assign(route_cat="IV"),
    ], ignore_index=True)

    asadm_B = em_as.loc[indep_ev_ok, ["hadm_id", "t", "drug", "route_cat"]].copy()

    # For Arm C (`rx2mar v2.1.2`): strictly `<= exit_time`, L1 therapeutic, ALL ICU AS itemids (incl. Lansoprazole 225909 if any)
    exit_map = icu1.set_index("hadm_id")["exit_time"]
    em_c = em_as.loc[rx2_ev_ok, ["hadm_id", "t", "drug", "route_cat"]].copy()
    em_c = em_c[em_c["t"] <= em_c["hadm_id"].map(exit_map)]
    em_c_asof = em_as.loc[rx2_ev_ok, ["hadm_id", "t", "drug", "route_cat_asof"]].rename(columns={"route_cat_asof": "route_cat"}).copy()
    em_c_asof = em_c_asof[em_c_asof["t"] <= em_c_asof["hadm_id"].map(exit_map)]
    ic_c = icu_as[["hadm_id", "t", "drug"]].assign(route_cat="IV")
    ic_c = ic_c[ic_c["t"] <= ic_c["hadm_id"].map(exit_map)]
    asadm_C = pd.concat([em_c, ic_c], ignore_index=True)
    asadm_C_strict = pd.concat([em_c_asof, ic_c], ignore_index=True)

    rx_d = rx_as[(rx_as["stoptime"].isna() | (rx_as["stoptime"] >= rx_as["t"])) & (rx_as["drug_type"] != "BASE")][["hadm_id", "t", "drug", "route_cat"]].copy()
    asadm_D = rx_d[rx_d["t"] <= rx_d["hadm_id"].map(exit_map)]

    # Helper to construct exact `ppi_mimiciv.sql` cohort for any `(asadm_df, era_mask, ppi_inf_lookahead_hr)`!
    cam_by_stay = cam_df.groupby("stay_id")["charttime"].apply(np.array).to_dict()
    ppi_inf_by_hadm = ppi_inf.groupby("hadm_id")["starttime"].apply(np.array).to_dict()

    def build_m4_cohort(asadm_df: pd.DataFrame, era_filter: str, ppi_inf_lookahead_hr: int = 1) -> pd.DataFrame:
        if era_filter == "author_anchor":
            base = icu1[icu1["era"] != "2008 - 2010"].copy()
        elif era_filter == "high_emar_ge2017":
            base = icu1[icu1["adm_yr_lo"] >= 2017].copy()
        else:
            raise ValueError(era_filter)
        m = base[["subject_id", "hadm_id", "stay_id", "intime", "outtime"]].merge(asadm_df, on="hadm_id", how="inner")
        in_icu = m[(m["t"] >= m["intime"]) & (m["t"] <= m["outtime"])]
        ft = in_icu.groupby("stay_id")["t"].min().rename("t0").reset_index()
        at_t0 = in_icu.merge(ft, on="stay_id", how="inner")
        at_t0 = at_t0[at_t0["t"] == at_t0["t0"]]
        fa = at_t0.groupby("stay_id").agg(
            t0=("t0", "first"),
            n_drugs=("drug", "nunique"),
            drug=("drug", "min"),
            has_iv=("route_cat", lambda s: (s == "IV").any()),
            has_en=("route_cat", lambda s: (s == "EN").any()),
        ).reset_index()
        fa["drug"] = np.where(fa["n_drugs"] == 1, fa["drug"], None)
        fa["route"] = np.where(fa["has_iv"], "IV", np.where(fa["has_en"], "EN", "UNK"))
        coh = base.merge(fa[["stay_id", "t0", "drug", "route"]], on="stay_id", how="inner")
        coh = coh[coh["drug"].isin(["PPI", "FAM"])].copy()

        # Exclusions: home meds, GIB, prior 24h AS, prior CAM <= t0, PPI infusion [t0-24h, t0+lookahead_hr]
        coh = coh[~coh["hadm_id"].isin(home_hadms) & ~coh["hadm_id"].isin(gib_hadms)].copy()
        # Prior 24h AS check
        prior_m = coh[["stay_id", "hadm_id", "t0"]].merge(asadm_df[["hadm_id", "t"]], on="hadm_id", how="inner")
        prior_hit = set(prior_m[(prior_m["t"] < prior_m["t0"]) & (prior_m["t"] >= prior_m["t0"] - pd.Timedelta(hours=24))]["stay_id"])
        coh = coh[~coh["stay_id"].isin(prior_hit)].copy()
        # Prior CAM <= t0 & PPI infusion [t0-24h, t0+ppi_inf_lookahead_hr]
        keep_mask = []
        for r in coh.itertuples():
            c_arr = cam_by_stay.get(r.stay_id)
            if c_arr is not None and np.any(c_arr <= r.t0.to_datetime64()):
                keep_mask.append(False)
                continue
            p_arr = ppi_inf_by_hadm.get(r.hadm_id)
            if p_arr is not None:
                lo_t = (r.t0 - pd.Timedelta(hours=24)).to_datetime64()
                hi_t = (r.t0 + pd.Timedelta(hours=ppi_inf_lookahead_hr)).to_datetime64()
                if np.any((p_arr >= lo_t) & (p_arr <= hi_t)):
                    keep_mask.append(False)
                    continue
            keep_mask.append(True)
        coh = coh[keep_mask].copy()
        coh["arm"] = np.where(coh["drug"] == "PPI", "A", "B")
        return coh.reset_index(drop=True)

    cohs = {
        "A_author_verbatim": build_m4_cohort(asadm_author, "author_anchor", ppi_inf_lookahead_hr=1),
        "A_era_guarded_ge2017": build_m4_cohort(asadm_author, "high_emar_ge2017", ppi_inf_lookahead_hr=1),
        "B_clean_emar_only_ge2017": build_m4_cohort(asadm_B, "high_emar_ge2017", ppi_inf_lookahead_hr=1),
        "C_rx2mar_ge2017": build_m4_cohort(asadm_C, "high_emar_ge2017", ppi_inf_lookahead_hr=1),
        "C_rx2mar_strict_baseline_ge2017": build_m4_cohort(asadm_C_strict, "high_emar_ge2017", ppi_inf_lookahead_hr=0),
        "D_rx_orders_ge2017": build_m4_cohort(asadm_D, "high_emar_ge2017", ppi_inf_lookahead_hr=1),
    }
    for ak, dfc in cohs.items():
        print(f"    Built cohort [{ak}]: N={len(dfc):,d} (PPI={(dfc['arm']=='A').sum():,d}, FAM={(dfc['arm']=='B').sum():,d})", flush=True)

    # Step 3: Batch-extract ALL verbatim `M_COVARS`, `M_FOLLOW`, `M_OUTCOME` for union of `(stay_id, t0)` pairs in Postgres!
    union_pairs = pd.concat([c[["subject_id", "hadm_id", "stay_id", "intime", "outtime", "t0"]] for c in cohs.values()], ignore_index=True).drop_duplicates(subset=["stay_id", "t0"]).copy()
    print(f"  [M4-3] Extracting verbatim M_COVARS / M_FOLLOW / M_OUTCOME for {len(union_pairs):,d} unique (stay_id, t0) pairs...", flush=True)
    cur.execute("DROP TABLE IF EXISTS pg_temp.nr32_u; CREATE TEMP TABLE nr32_u (subject_id BIGINT, hadm_id BIGINT, stay_id BIGINT, intime TIMESTAMP, outtime TIMESTAMP, t0 TIMESTAMP);")
    from io import StringIO
    buf = StringIO()
    union_pairs.to_csv(buf, index=False, header=False)
    buf.seek(0)
    cur.copy_from(buf, "nr32_u", sep=",")
    cur.execute("CREATE INDEX idx_nr32u_st ON pg_temp.nr32_u(stay_id, t0); CREATE INDEX idx_nr32u_h ON pg_temp.nr32_u(hadm_id); CREATE INDEX idx_nr32u_s ON pg_temp.nr32_u(subject_id); ANALYZE pg_temp.nr32_u;")
    conn.commit()

    u_cov = pd.read_sql("""
        WITH base AS (SELECT * FROM pg_temp.nr32_u),
        sofa AS (
            SELECT b.stay_id, b.t0, MAX(s.sofa_24hours) AS sofa
            FROM base b JOIN mimiciv_derived.sofa s ON s.stay_id = b.stay_id AND b.t0 >= s.starttime AND b.t0 < s.endtime
            GROUP BY 1, 2
        ),
        sofa_strict AS (
            SELECT DISTINCT ON (b.stay_id, b.t0) b.stay_id, b.t0, s.sofa_24hours AS sofa_strict
            FROM base b JOIN mimiciv_derived.sofa s ON s.stay_id = b.stay_id
             AND s.endtime <= b.t0 AND s.endtime >= b.t0 - INTERVAL '24 hours'
            ORDER BY b.stay_id, b.t0, s.endtime DESC, s.starttime DESC, s.sofa_24hours DESC
        ),
        rt AS (
            SELECT b.stay_id, b.t0, c.charttime, c.valuenum
            FROM base b JOIN mimiciv_icu.chartevents c ON c.stay_id = b.stay_id AND c.itemid = 228096
             AND c.charttime BETWEEN b.t0 - INTERVAL '12 hours' AND b.t0
            WHERE c.valuenum BETWEEN -5 AND 4
        ),
        rass AS (
            SELECT stay_id, t0, MIN(valuenum) AS rass
            FROM (SELECT stay_id, t0, charttime, valuenum, MAX(charttime) OVER (PARTITION BY stay_id, t0) AS tm FROM rt) q
            WHERE charttime = tm GROUP BY 1, 2
        ),
        vent AS (
            SELECT DISTINCT b.stay_id, b.t0
            FROM base b JOIN mimiciv_derived.ventilation v ON v.stay_id = b.stay_id AND b.t0 >= v.starttime AND b.t0 < v.endtime
            WHERE v.ventilation_status IN ('InvasiveVent', 'Tracheostomy')
        ),
        vaso AS (
            SELECT DISTINCT b.stay_id, b.t0
            FROM base b JOIN mimiciv_derived.vasoactive_agent v ON v.stay_id = b.stay_id AND b.t0 >= v.starttime AND b.t0 < v.endtime
            WHERE COALESCE(v.norepinephrine, 0) > 0 OR COALESCE(v.epinephrine, 0) > 0 OR COALESCE(v.phenylephrine, 0) > 0
               OR COALESCE(v.vasopressin, 0) > 0 OR COALESCE(v.dopamine, 0) > 0
        ),
        inf AS (
            SELECT b.stay_id, b.t0,
                   MAX(CASE WHEN x.itemid IN (222168, 221668, 221385, 225150, 229420, 221712) THEN 1 ELSE 0 END) AS sed_inf,
                   MAX(CASE WHEN x.itemid IN (221744, 225942, 221833, 225154) THEN 1 ELSE 0 END) AS opi_inf
            FROM base b JOIN mimiciv_icu.inputevents x ON x.stay_id = b.stay_id AND x.starttime <= b.t0 AND x.endtime > b.t0
            WHERE x.itemid IN (222168, 221668, 221385, 225150, 229420, 221712, 221744, 225942, 221833, 225154)
              AND COALESCE(x.rate, 0) > 0 AND COALESCE(x.statusdescription, '') <> 'Rewritten'
            GROUP BY 1, 2
        ),
        lab AS (
            SELECT b.stay_id, b.t0,
                   MAX(CASE WHEN l.itemid = 51237 THEN l.valuenum END) AS inr_max,
                   MIN(CASE WHEN l.itemid = 51265 THEN l.valuenum END) AS plt_min
            FROM base b JOIN mimiciv_hosp.labevents l ON l.subject_id = b.subject_id
             AND l.charttime BETWEEN b.t0 - INTERVAL '24 hours' AND b.t0
            WHERE l.itemid IN (51237, 51265) AND l.valuenum IS NOT NULL
            GROUP BY 1, 2
        ),
        scr_l AS (
            SELECT DISTINCT ON (b.stay_id, b.t0) b.stay_id, b.t0, l.valuenum AS scr
            FROM base b JOIN mimiciv_hosp.labevents l ON l.subject_id = b.subject_id
             AND l.itemid = 50912 AND l.valuenum > 0
             AND l.charttime BETWEEN b.t0 - INTERVAL '24 hours' AND b.t0
            ORDER BY b.stay_id, b.t0, l.charttime DESC, l.labevent_id DESC
        ),
        svc AS (
            SELECT DISTINCT ON (b.stay_id, b.t0) b.stay_id, b.t0, s.curr_service AS service
            FROM base b JOIN mimiciv_hosp.services s ON s.hadm_id = b.hadm_id AND s.transfertime <= b.t0
            ORDER BY b.stay_id, b.t0, s.transfertime DESC, s.curr_service
        ),
        prior_dx AS (
            SELECT DISTINCT b.stay_id, d.icd_code, d.icd_version
            FROM (SELECT DISTINCT subject_id, hadm_id, stay_id FROM base) b
            JOIN mimiciv_hosp.admissions a0 ON a0.hadm_id = b.hadm_id
            JOIN mimiciv_hosp.admissions a ON a.subject_id = b.subject_id AND a.admittime < a0.admittime
            JOIN mimiciv_hosp.diagnoses_icd d ON d.hadm_id = a.hadm_id
            UNION ALL
            SELECT DISTINCT b.stay_id, d.icd_code, d.icd_version
            FROM (SELECT DISTINCT hadm_id, stay_id FROM base) b
            JOIN mimiciv_ed.edstays e ON e.hadm_id = b.hadm_id
            JOIN mimiciv_ed.diagnosis d ON d.stay_id = e.stay_id
        ),
        como AS (
            SELECT stay_id,
                   MAX(CASE WHEN (icd_version = 10 AND icd_code ~ '^(F01|F02|F03|G30|G310|G311|G3183)')
                              OR (icd_version = 9 AND icd_code ~ '^(290|2941|2942|3310|3311|3312|33182)') THEN 1 ELSE 0 END) AS dementia,
                   MAX(CASE WHEN (icd_version = 10 AND icd_code ~ '^F10')
                              OR (icd_version = 9 AND icd_code ~ '^(291|303|3050)') THEN 1 ELSE 0 END) AS alcohol,
                   MAX(CASE WHEN (icd_version = 10 AND icd_code ~ '^(K70|K73|K74|K766|I85)')
                              OR (icd_version = 9 AND icd_code ~ '^(571|5723|4560|4561|4562)') THEN 1 ELSE 0 END) AS liver
            FROM prior_dx GROUP BY 1
        ),
        fu AS (
            SELECT b.stay_id, b.t0, b.subject_id, b.hadm_id, b.outtime,
                   LEAST(b.outtime, b.t0 + INTERVAL '168 hours') AS fu_end,
                   (a.deathtime IS NOT NULL AND a.deathtime <= b.outtime + INTERVAL '24 hours') AS end_death,
                   a.deathtime,
                   (a.deathtime IS NOT NULL OR COALESCE(a.hospital_expire_flag, 0) = 1) AS hosp_death
            FROM base b LEFT JOIN mimiciv_hosp.admissions a ON b.hadm_id = a.hadm_id
        ),
        dl AS (
            SELECT f.stay_id, f.t0,
                   EXTRACT(EPOCH FROM (MIN(c.charttime) - f.t0)) / 3600.0 AS t_del
            FROM fu f JOIN mimiciv_icu.chartevents c ON c.stay_id = f.stay_id
             AND c.itemid = 228332 AND c.value = 'Positive'
             AND c.charttime > f.t0 AND c.charttime <= f.fu_end
            GROUP BY 1, 2
        ),
        glu_all AS (
            SELECT f.stay_id, f.t0, l.charttime
            FROM fu f JOIN mimiciv_hosp.labevents l ON l.subject_id = f.subject_id
             AND l.itemid IN (50931, 50809) AND l.valuenum > 0 AND l.valuenum < 70
             AND l.charttime > f.t0 AND l.charttime <= f.fu_end
            UNION ALL
            SELECT f.stay_id, f.t0, c.charttime
            FROM fu f JOIN mimiciv_icu.chartevents c ON c.stay_id = f.stay_id
             AND c.itemid IN (225664, 220621, 226537) AND c.valuenum > 0 AND c.valuenum < 70
             AND c.charttime > f.t0 AND c.charttime <= f.fu_end
        ),
        hy AS (
            SELECT stay_id, t0, EXTRACT(EPOCH FROM (MIN(charttime) - t0)) / 3600.0 AS t_hypo
            FROM glu_all GROUP BY 1, 2
        )
        SELECT
            b.stay_id, b.t0,
            s.sofa, ss.sofa_strict, r.rass, (v.stay_id IS NOT NULL)::int AS vent, (va.stay_id IS NOT NULL)::int AS vaso,
            COALESCE(i.sed_inf, 0) AS sed_inf, COALESCE(i.opi_inf, 0) AS opi_inf,
            lb.inr_max, lb.plt_min, sc.scr, sv.service,
            EXTRACT(EPOCH FROM (b.t0 - b.intime)) / 3600.0 AS h_icu,
            COALESCE(cm.dementia, 0) AS dementia, COALESCE(cm.alcohol, 0) AS alcohol, COALESCE(cm.liver, 0) AS liver,
            GREATEST(EXTRACT(EPOCH FROM (CASE WHEN COALESCE(f.end_death, FALSE) THEN LEAST(f.outtime, f.deathtime) ELSE f.outtime END - b.t0)) / 3600.0, 0.0) AS t_end,
            COALESCE(f.end_death, FALSE) AS end_death,
            dl.t_del, hy.t_hypo, COALESCE(f.hosp_death, FALSE) AS hosp_death
        FROM base b
        LEFT JOIN sofa s ON s.stay_id = b.stay_id AND s.t0 = b.t0
        LEFT JOIN sofa_strict ss ON ss.stay_id = b.stay_id AND ss.t0 = b.t0
        LEFT JOIN rass r ON r.stay_id = b.stay_id AND r.t0 = b.t0
        LEFT JOIN vent v ON v.stay_id = b.stay_id AND v.t0 = b.t0
        LEFT JOIN vaso va ON va.stay_id = b.stay_id AND va.t0 = b.t0
        LEFT JOIN inf i ON i.stay_id = b.stay_id AND i.t0 = b.t0
        LEFT JOIN lab lb ON lb.stay_id = b.stay_id AND lb.t0 = b.t0
        LEFT JOIN scr_l sc ON sc.stay_id = b.stay_id AND sc.t0 = b.t0
        LEFT JOIN svc sv ON sv.stay_id = b.stay_id AND sv.t0 = b.t0
        LEFT JOIN como cm ON cm.stay_id = b.stay_id
        LEFT JOIN fu f ON f.stay_id = b.stay_id AND f.t0 = b.t0
        LEFT JOIN dl ON dl.stay_id = b.stay_id AND dl.t0 = b.t0
        LEFT JOIN hy ON hy.stay_id = b.stay_id AND hy.t0 = b.t0
    """, conn)
    conn.close()
    print(f"    Extracted covariates & outcomes for {len(u_cov):,d} pairs in {time.time()-t0:.1f}s", flush=True)

    # Assemble per-arm full datasets with exact CKD-EPI eGFR
    arm_dfs = {}
    res_rows = []
    for ak, dfc in cohs.items():
        m = dfc.merge(u_cov, on=["stay_id", "t0"], how="left")
        if ak == "C_rx2mar_strict_baseline_ge2017":
            m["sofa"] = m["sofa_strict"]
        m["t_dev"] = np.nan
        m["site"] = np.nan
        female = m["gender"].astype(str).str.upper().str[:1] == "F"
        scr = pd.to_numeric(m["scr"], errors="coerce").to_numpy(dtype=float)
        age = pd.to_numeric(m["age"], errors="coerce").to_numpy(dtype=float)
        k = np.where(female, 0.7, 0.9)
        a = np.where(female, -0.241, -0.302)
        with np.errstate(invalid="ignore", divide="ignore"):
            egfr = 142.0 * np.minimum(scr / k, 1.0) ** a * np.maximum(scr / k, 1.0) ** -1.2 * (0.9938 ** age) * np.where(female, 1.012, 1.0)
        m["egfr"] = np.where(np.isfinite(scr), egfr, np.nan)
        arm_dfs[ak] = m
        ev = _eval_mimic_arm(m)
        res_rows.append({"database": "MIMIC-IV", "arm": ak, **{k_: v_ for k_, v_ in ev.items() if not k_.startswith("_")}})

    m4_res_df = pd.DataFrame(res_rows)
    print("\n--- MIMIC-IV VERBATIM TARGET TRIAL DOWNSTREAM RESULTS (Overlap-Weighted Aalen-Johansen 7d Delirium CIF) ---")
    print(m4_res_df[["arm", "n_analysis", "n_ppi", "n_fam", "ow_risk_ppi_7d_pct", "ow_risk_fam_7d_pct", "ow_rd_7d_pp", "ow_or_7d", "iptw_or_7d", "crude_or_7d", "negctl_hypo_or_7d"]].to_string(index=False))

    # Paired bootstrap (`B=1,000`) covering:
    #  1) Era-guard shift (`A_era_guarded_ge2017` vs `A_author_verbatim`)
    #  2) Combined Era-guard + rx2mar shift (`C_rx2mar_ge2017` vs `A_author_verbatim`)
    #  3) High-eMAR pure reconciliation (`C_rx2mar_ge2017` vs `A_era_guarded_ge2017`, Union & Common)
    #  4) High-eMAR ICU-pump omission (`C_rx2mar_ge2017` vs `B_clean_emar_only_ge2017`, Union)
    #  5) High-eMAR Order-only vs Reconciled (`C_rx2mar_ge2017` vs `D_rx_orders_ge2017`, Union & Common)
    pairs = [
        ("Union_EraGuard_Shift", "A_author_verbatim", "A_era_guarded_ge2017"),
        ("Union_Combined_rx2mar_vs_Author", "A_author_verbatim", "C_rx2mar_ge2017"),
        ("Union_Combined_C_strict_vs_Author", "A_author_verbatim", "C_rx2mar_strict_baseline_ge2017"),
        ("Union_High_eMAR_C_strict_vs_C", "C_rx2mar_ge2017", "C_rx2mar_strict_baseline_ge2017"),
        ("Union_High_eMAR_C_vs_A_era", "A_era_guarded_ge2017", "C_rx2mar_ge2017"),
        ("Union_High_eMAR_C_vs_B_eMARonly", "B_clean_emar_only_ge2017", "C_rx2mar_ge2017"),
        ("Union_High_eMAR_C_vs_D_RxOnly", "D_rx_orders_ge2017", "C_rx2mar_ge2017"),
        ("Common_High_eMAR_C_vs_D_RxOnly", "D_rx_orders_ge2017", "C_rx2mar_ge2017"),
    ]
    m4_boot_df = _paired_boot_m4(arm_dfs, pairs, n_boot=1000, seed=20261214)
    m4_res_df.to_csv(OUT_DIR / "NR3_2_PMC13825851_mimic4_downstream_results.csv", index=False)
    m4_boot_df.to_csv(OUT_DIR / "NR3_2_PMC13825851_mimic4_paired_bootstrap.csv", index=False)
    print("\n--- MIMIC-IV PAIRED SUBJECT BOOTSTRAP (B=1,000) ---")
    print(m4_boot_df[m4_boot_df["arm_or_contrast"].str.contains("_minus_") & m4_boot_df["metric"].isin(["ow_rd_7d_pp", "ow_log_or_7d"])].to_string(index=False))
    return m4_res_df, m4_boot_df


# ==============================================================================
# 2. NWICU FULL VERBATIM `r9.py` DOWNSTREAM TARGET TRIAL (7-Day Antipsychotic CIF)
# ==============================================================================
ICU_UNITS_NW = {"ICU", "MICU", "NSICU", "CICU", "CCU", "SICU", "CTICU", "ICU OVERFLOW"}
N_ALL_RE = re.compile(r9.N_ALL, re.I)
PPI_RE_N = re.compile(r9.PPI_N, re.I)
FAM_RE_N = re.compile(r9.FAM, re.I)
H2O_RE_N = re.compile(r9.H2O_N, re.I)
HAL_RE_N = re.compile(r9.HAL, re.I)
OQ_RE_N = re.compile(r9.OQ, re.I)
APO_RE_N = re.compile(r9.APO, re.I)
LAI_RE_N = re.compile(r9.LAI, re.I)
SED_RE_N = re.compile(r9.SED_N, re.I)
OPI_RE_N = re.compile(r9.OPI, re.I)
PRES_RE_N = re.compile(r9.PRES, re.I)
PRES_NOT_RE_N = re.compile(r9.PRES_NOT, re.I)
ROUTE_IV_RE = re.compile(r9.ROUTE_IV, re.I)
ROUTE_EN_RE = re.compile(r9.ROUTE_EN, re.I)
GI_RE_N = re.compile(r"^(?:K2[5-8]|K920$|K921$|K922$|I8501$|I8511$|K2211$|K2271$|K29\d1|K31811)")
PSY_RE_N = re.compile(r"^(?:F2\d|F31)")
DEM_RE_N = re.compile(r"^(?:F01|F02|F03|G30|G310|G311|G3183)")
ALC_RE_N = re.compile(r"^F10")
LIV_RE_N = re.compile(r"^(?:K70|K73|K74|K766|I85)")


def _cls_nw_med(m: str) -> str | None:
    s = str(m).lower()
    if PPI_RE_N.search(s):
        return "PPI"
    if FAM_RE_N.search(s):
        return "FAM"
    if H2O_RE_N.search(s):
        return "OTH"
    if HAL_RE_N.search(s):
        return None if LAI_RE_N.search(s) else "HAL"
    if OQ_RE_N.search(s):
        return None if LAI_RE_N.search(s) else "OQ"
    if APO_RE_N.search(s):
        return None if LAI_RE_N.search(s) else "APO"
    if SED_RE_N.search(s):
        return "SED"
    if OPI_RE_N.search(s):
        return "OPI"
    if PRES_RE_N.search(s) and not PRES_NOT_RE_N.search(s):
        return "PRES"
    return None


def _eval_nw_arm(df: pd.DataFrame) -> dict:
    """Invoke verbatim `r9.build`, `sc.ps_fit`, `sc.overlap_w`, `sc.iptw_w`, `asd.cif_contrast`."""
    d = r9.build(df, "n", outcome=True)
    A = d["A"]
    ps, _ = sc.ps_fit(d["X"], A)
    ow = sc.overlap_w(ps, A)
    iw, _, _ = sc.iptw_w(ps, A)
    one = np.ones(len(A))
    di = dict(d, t_end=d["t_end_icu"], end_death=d["end_death_icu"])
    dh = dict(d, t_end=d["t_end_hosp"], end_death=d["end_death_hosp"])

    c_icu = asd.cif_contrast(di, ow, d["t_ap"], reads=(168,))[168]
    c_hosp = asd.cif_contrast(dh, ow, d["t_ap"], reads=(168,))[168]
    c_icu_iw = asd.cif_contrast(di, iw, d["t_ap"], reads=(168,))[168]
    c_hosp_iw = asd.cif_contrast(dh, iw, d["t_ap"], reads=(168,))[168]
    c_icu_cr = asd.cif_contrast(di, one, d["t_ap"], reads=(168,))[168]
    c_hosp_cr = asd.cif_contrast(dh, one, d["t_ap"], reads=(168,))[168]
    c_ng = asd.cif_contrast(di, ow, d["t_hypo"], reads=(168,))[168]

    return {
        "n_analysis": len(df),
        "n_curr_adm_dx_used": int(df["has_curr_adm_dx"].sum()) if "has_curr_adm_dx" in df.columns else 0,
        "n_ppi": int((A == 1).sum()),
        "n_fam": int((A == 0).sum()),
        "ess_ppi": round(sc.ess(ow[A == 1]), 1),
        "ess_fam": round(sc.ess(ow[A == 0]), 1),
        "icu_events_ppi": c_icu["eventsA"],
        "icu_events_fam": c_icu["eventsB"],
        "icu_ow_risk_ppi_pct": round(100.0 * c_icu["riskA"], 3),
        "icu_ow_risk_fam_pct": round(100.0 * c_icu["riskB"], 3),
        "icu_ow_rd_pp": round(100.0 * c_icu["RD"], 3),
        "icu_ow_or": round(c_icu["OR"], 4),
        "icu_ow_log_or": round(math.log(c_icu["OR"]), 4) if c_icu["OR"] > 0 else np.nan,
        "icu_iptw_or": round(c_icu_iw["OR"], 4),
        "icu_crude_or": round(c_icu_cr["OR"], 4),
        "hosp_events_ppi": c_hosp["eventsA"],
        "hosp_events_fam": c_hosp["eventsB"],
        "hosp_ow_risk_ppi_pct": round(100.0 * c_hosp["riskA"], 3),
        "hosp_ow_risk_fam_pct": round(100.0 * c_hosp["riskB"], 3),
        "hosp_ow_rd_pp": round(100.0 * c_hosp["RD"], 3),
        "hosp_ow_or": round(c_hosp["OR"], 4),
        "hosp_ow_log_or": round(math.log(c_hosp["OR"]), 4) if c_hosp["OR"] > 0 else np.nan,
        "hosp_iptw_or": round(c_hosp_iw["OR"], 4),
        "hosp_crude_or": round(c_hosp_cr["OR"], 4),
        "negctl_hypo_ow_rd_pp": round(100.0 * c_ng["RD"], 3),
        "negctl_hypo_ow_or": round(c_ng["OR"], 4),
    }


def _quick_ow_cif_nw(df: pd.DataFrame) -> tuple[float, float, float, float]:
    if len(df) < 100 or (df["arm"] == "A").sum() < 20 or (df["arm"] == "B").sum() < 20:
        return np.nan, np.nan, np.nan, np.nan
    d = r9.build(df, "n", outcome=True)
    A = d["A"]
    ps, _ = sc.ps_fit(d["X"], A)
    ow = sc.overlap_w(ps, A)
    di = dict(d, t_end=d["t_end_icu"], end_death=d["end_death_icu"])
    dh = dict(d, t_end=d["t_end_hosp"], end_death=d["end_death_hosp"])
    ei = asd.cif_contrast(di, ow, d["t_ap"], reads=(168,))[168]
    eh = asd.cif_contrast(dh, ow, d["t_ap"], reads=(168,))[168]
    li = math.log(ei["OR"]) if np.isfinite(ei["OR"]) and ei["OR"] > 0 else np.nan
    lh = math.log(eh["OR"]) if np.isfinite(eh["OR"]) and eh["OR"] > 0 else np.nan
    return 100.0 * ei["RD"], li, 100.0 * eh["RD"], lh


def run_nwicu_downstream() -> tuple[pd.DataFrame, pd.DataFrame]:
    t0 = time.time()
    print("\n" + "=" * 72, flush=True)
    print("2. NWICU FULL VERBATIM `r9.py` DOWNSTREAM TARGET TRIAL (NR3-2 PMC13825851)", flush=True)
    print("=" * 72, flush=True)

    icu = pd.read_csv(NW_DIR / "nw_icu/icustays.csv.gz", usecols=["subject_id", "hadm_id", "stay_id", "first_careunit", "intime", "outtime"])
    pat = pd.read_csv(NW_DIR / "nw_hosp/patients.csv.gz", usecols=["subject_id", "gender", "anchor_age", "anchor_year", "anchor_year_group"])
    adm = pd.read_csv(NW_DIR / "nw_hosp/admissions.csv.gz", usecols=["subject_id", "hadm_id", "admittime", "dischtime", "deathtime", "admission_type", "admission_location", "discharge_location", "hospital_expire_flag"])
    for c in ("intime", "outtime"):
        icu[c] = pd.to_datetime(icu[c], errors="coerce")
    for c in ("admittime", "dischtime", "deathtime"):
        adm[c] = pd.to_datetime(adm[c], errors="coerce")

    icu = icu[icu["first_careunit"].isin(ICU_UNITS_NW) & icu["intime"].notna() & (icu["outtime"] > icu["intime"])].copy()
    icu = icu.merge(pat, on="subject_id", how="inner")
    icu["age"] = icu["anchor_age"] + (icu["intime"].dt.year - icu["anchor_year"])
    icu = icu.rename(columns={"first_careunit": "unit", "anchor_year_group": "era"})
    icu1 = icu.sort_values(["subject_id", "intime", "stay_id"]).drop_duplicates("subject_id", keep="first").copy()

    adm["died"] = adm["discharge_location"].fillna("").str.upper().str.startswith("EXPIRED") | (adm["hospital_expire_flag"].astype(str) == "1")
    adm["t_death"] = pd.NaT
    dm = adm["died"]
    adm.loc[dm, "t_death"] = np.minimum(adm.loc[dm, "deathtime"].fillna(adm.loc[dm, "dischtime"]), adm.loc[dm, "dischtime"])
    adm["exit_t"] = adm["t_death"].fillna(adm["dischtime"])

    icu1 = icu1.merge(adm[["hadm_id", "admittime", "dischtime", "admission_type", "admission_location", "died", "t_death", "exit_t"]], on="hadm_id", how="inner")
    icu1_hadms = set(icu1["hadm_id"])
    icu1_subjs = set(icu1["subject_id"])
    exit_map = icu1.set_index("hadm_id")["exit_t"]

    # Diagnoses (for x_psy, x_gib, dementia, alcohol, liver)
    dx = pd.read_csv(NW_DIR / "nw_hosp/diagnoses_icd.csv.gz", usecols=["subject_id", "hadm_id", "seq_num", "icd_code"])
    dx = dx[dx["subject_id"].isin(icu1_subjs) & dx["icd_code"].notna()].copy()
    dx["code"] = dx["icd_code"].astype(str).str.strip().str.replace(".", "", regex=False).str.upper()
    dx = dx.merge(adm[["hadm_id", "admittime"]], on="hadm_id", how="left")
    gib_h = set(dx[(dx["seq_num"] == 1) & dx["code"].str.match(GI_RE_N)]["hadm_id"])

    # Subject-level comorbidities: (1) verbatim r9.py admittime <= idx_adm; (2) strict prior-admission-only admittime < idx_adm
    dx_j_all = dx.merge(icu1[["subject_id", "stay_id", "admittime"]].rename(columns={"admittime": "idx_adm"}), on="subject_id", how="inner")
    dx_j = dx_j_all[dx_j_all["admittime"] <= dx_j_all["idx_adm"]]
    dx_prior = dx_j_all[dx_j_all["admittime"] < dx_j_all["idx_adm"]]
    dx_curr_qual = dx_j_all[
        (dx_j_all["admittime"] == dx_j_all["idx_adm"])
        & (dx_j_all["code"].str.match(DEM_RE_N) | dx_j_all["code"].str.match(ALC_RE_N) | dx_j_all["code"].str.match(LIV_RE_N))
    ]
    curr_adm_dx_stays = set(dx_curr_qual["stay_id"])
    psy_stays = set(dx_j[dx_j["code"].str.match(PSY_RE_N)]["stay_id"])
    dem_stays = set(dx_j[dx_j["code"].str.match(DEM_RE_N)]["stay_id"])
    alc_stays = set(dx_j[dx_j["code"].str.match(ALC_RE_N)]["stay_id"])
    liv_stays = set(dx_j[dx_j["code"].str.match(LIV_RE_N)]["stay_id"])
    psy_stays_prior = set(dx_prior[dx_prior["code"].str.match(PSY_RE_N)]["stay_id"])
    dem_stays_prior = set(dx_prior[dx_prior["code"].str.match(DEM_RE_N)]["stay_id"])
    alc_stays_prior = set(dx_prior[dx_prior["code"].str.match(ALC_RE_N)]["stay_id"])
    liv_stays_prior = set(dx_prior[dx_prior["code"].str.match(LIV_RE_N)]["stay_id"])

    # Procedures (vent/niv)
    proc = pd.read_csv(NW_DIR / "nw_icu/procedureevents.csv.gz", usecols=["hadm_id", "starttime", "itemid"])
    proc = proc[proc["hadm_id"].isin(icu1_hadms) & proc["itemid"].isin([787541, 753461, 763189, 792843])].copy()
    proc["t"] = pd.to_datetime(proc["starttime"], errors="coerce")

    # Labs (creatinine 100002, inr 100030, plt 100014, lac 100031, glu 100001/100045)
    lab_chunks = []
    for ch in pd.read_csv(NW_DIR / "nw_hosp/labevents.csv.gz", usecols=["subject_id", "itemid", "charttime", "valuenum"], chunksize=2_000_000):
        s = ch[ch["subject_id"].isin(icu1_subjs) & ch["itemid"].isin([100001, 100045, 100002, 100030, 100014, 100031]) & ch["valuenum"].notna()].copy()
        if len(s):
            lab_chunks.append(s)
    labs = pd.concat(lab_chunks, ignore_index=True)
    labs["t"] = pd.to_datetime(labs["charttime"], errors="coerce")
    labs["v_raw"] = pd.to_numeric(labs["valuenum"], errors="coerce")
    # Also compute sanitized labs (`9999999` sentinel stripped) for Arm C!
    labs["v_clean"], _ = sanitize_lab_values(labs["v_raw"])

    # Stream NWICU eMAR matching ALL N_ALL classes (PPI, FAM, OTH, HAL, OQ, APO, SED, OPI, PRES)
    em_chunks = []
    for ch in pd.read_csv(NW_DIR / "nw_hosp/emar.csv.gz", usecols=["hadm_id", "charttime", "medication", "event_txt"], chunksize=2_000_000):
        s = ch[ch["hadm_id"].isin(icu1_hadms) & ch["event_txt"].isin(["Confirmed", "Applied"]) & ch["medication"].notna()].copy()
        if not len(s):
            continue
        s = s[s["medication"].str.contains(N_ALL_RE, na=False)]
        if len(s):
            em_chunks.append(s)
    em = pd.concat(em_chunks, ignore_index=True)
    em["t"] = pd.to_datetime(em["charttime"], errors="coerce")
    em = em[em["t"].notna()].copy()
    uniq_m = em["medication"].unique()
    cls_map = {m: _cls_nw_med(m) for m in uniq_m}
    ther_map = {m: (classify_clinical_role(m) == "therapeutic") for m in uniq_m}
    em["cls"] = em["medication"].map(cls_map)
    em["is_ther"] = em["medication"].map(ther_map)
    em = em[em["cls"].notna()].copy()
    em["is_iv"] = em["medication"].str.contains(ROUTE_IV_RE, na=False)
    em["is_en"] = em["medication"].str.contains(ROUTE_EN_RE, na=False)
    em["le_exit"] = em["t"] <= em["hadm_id"].map(exit_map)
    print(f"    Loaded NWICU eMAR N_ALL={len(em):,d}, labs={len(labs):,d}, proc={len(proc):,d} ({time.time()-t0:.1f}s)", flush=True)

    def build_nw_arm(em_sub: pd.DataFrame, lab_col: str, strict_prior_dx: bool = False) -> pd.DataFrame:
        _psy = psy_stays_prior if strict_prior_dx else psy_stays
        _dem = dem_stays_prior if strict_prior_dx else dem_stays
        _alc = alc_stays_prior if strict_prior_dx else alc_stays
        _liv = liv_stays_prior if strict_prior_dx else liv_stays
        asx = em_sub[em_sub["cls"].isin(["PPI", "FAM", "OTH"])]
        m = icu1[["stay_id", "hadm_id", "intime", "outtime"]].merge(asx[["hadm_id", "t", "cls", "is_iv", "is_en"]], on="hadm_id", how="inner")
        in_icu = m[(m["t"] >= m["intime"]) & (m["t"] <= m["outtime"])]
        ft = in_icu.groupby("stay_id")["t"].min().rename("t0").reset_index()
        at0 = in_icu.merge(ft, on="stay_id").query("t == t0")
        fa = at0.groupby("stay_id").agg(
            t0=("t0", "first"),
            n_cls=("cls", "nunique"),
            first_cls=("cls", "min"),
            has_iv=("is_iv", "any"),
            has_en=("is_en", "any"),
        ).reset_index()
        fa["first_cls"] = np.where(fa["n_cls"] == 1, fa["first_cls"], "MIX")
        fa["route0"] = np.where(fa["has_iv"], "IV", np.where(fa["has_en"], "EN", "UNK"))

        coh = icu1.merge(fa[["stay_id", "t0", "first_cls", "route0"]], on="stay_id", how="inner")
        coh = coh[(coh["age"] >= 18) & coh["first_cls"].isin(["PPI", "FAM"]) & (coh["t0"] < coh["exit_t"])].copy()
        coh = coh[~coh["hadm_id"].isin(gib_h) & ~coh["stay_id"].isin(_psy)].copy()

        # Prior 24h AS & prior AP <= t0
        pr_m = coh[["stay_id", "hadm_id", "t0"]].merge(asx[["hadm_id", "t"]], on="hadm_id")
        pr_hit = set(pr_m[(pr_m["t"] < pr_m["t0"]) & (pr_m["t"] >= pr_m["t0"] - pd.Timedelta(hours=24))]["stay_id"])
        ap_em = em_sub[em_sub["cls"].isin(["HAL", "OQ", "APO"])]
        ap_m = coh[["stay_id", "hadm_id", "t0"]].merge(ap_em[["hadm_id", "t", "cls"]], on="hadm_id")
        prior_ap = set(ap_m[ap_m["t"] <= ap_m["t0"]]["stay_id"])
        coh = coh[~coh["stay_id"].isin(pr_hit | prior_ap)].copy()
        coh["arm"] = np.where(coh["first_cls"] == "PPI", "A", "B")

        # Covariates (exact r9.py N_COV)
        lb_j = coh[["stay_id", "subject_id", "t0"]].merge(labs[["subject_id", "itemid", "t", lab_col]].rename(columns={lab_col: "v"}), on="subject_id")
        lb_j = lb_j[lb_j["v"].notna()]
        lb_pre = lb_j[(lb_j["t"] >= lb_j["t0"] - pd.Timedelta(hours=24)) & (lb_j["t"] <= lb_j["t0"])]
        scr_s = lb_pre[(lb_pre["itemid"] == 100002) & lb_pre["v"].between(0.1, 25.0)].sort_values(["stay_id", "t", "v"]).groupby("stay_id")["v"].last()
        inr_s = lb_pre[lb_pre["itemid"] == 100030].groupby("stay_id")["v"].max()
        plt_s = lb_pre[lb_pre["itemid"] == 100014].groupby("stay_id")["v"].min()
        lac_s = lb_pre[lb_pre["itemid"] == 100031].groupby("stay_id")["v"].max()

        # Vent / NIV in [t0-24h, t0]
        p_j = coh[["stay_id", "hadm_id", "t0"]].merge(proc, on="hadm_id")
        p_pre = p_j[(p_j["t"] >= p_j["t0"] - pd.Timedelta(hours=24)) & (p_j["t"] <= p_j["t0"])]
        niv_s = set(p_pre[p_pre["itemid"] == 792843]["stay_id"])
        v_in = p_pre[p_pre["itemid"].isin([787541, 753461])].groupby("stay_id")["t"].max()
        v_ex = p_j[(p_j["itemid"] == 763189) & (p_j["t"] <= p_j["t0"])].groupby("stay_id")["t"].max()
        vent_s = {sid for sid, tin in v_in.items() if (sid not in v_ex) or (v_ex[sid] <= tin)}

        # SED/OPI/PRES in [t0-6h, t0]
        sop = em_sub[em_sub["cls"].isin(["SED", "OPI", "PRES"])]
        s_j = coh[["stay_id", "hadm_id", "t0"]].merge(sop[["hadm_id", "t", "cls"]], on="hadm_id")
        s_j = s_j[(s_j["t"] >= s_j["t0"] - pd.Timedelta(hours=6)) & (s_j["t"] <= s_j["t0"])]
        sed6_s = set(s_j[s_j["cls"] == "SED"]["stay_id"])
        opi6_s = set(s_j[s_j["cls"] == "OPI"]["stay_id"])
        pres6_s = set(s_j[s_j["cls"] == "PRES"]["stay_id"])

        # Outcomes (exact r9.py N_OUT: 168h AP, OQ, Hypoglycemia)
        ap_post = ap_m[(ap_m["t"] > ap_m["t0"]) & (ap_m["t"] <= ap_m["t0"] + pd.Timedelta(hours=168))].copy()
        ap_post["dt"] = (ap_post["t"] - ap_post["t0"]).dt.total_seconds() / 3600.0
        t_ap = ap_post.groupby("stay_id")["dt"].min()
        t_oq = ap_post[ap_post["cls"] == "OQ"].groupby("stay_id")["dt"].min()

        hy_post = lb_j[lb_j["itemid"].isin([100001, 100045]) & (lb_j["v"] > 0) & (lb_j["v"] < 70) & (lb_j["t"] > lb_j["t0"]) & (lb_j["t"] <= lb_j["t0"] + pd.Timedelta(hours=168))].copy()
        hy_post["dt"] = (hy_post["t"] - hy_post["t0"]).dt.total_seconds() / 3600.0
        t_hypo = hy_post.groupby("stay_id")["dt"].min()

        coh["scr"] = coh["stay_id"].map(scr_s)
        coh["inr_max"] = coh["stay_id"].map(inr_s)
        coh["plt_min"] = coh["stay_id"].map(plt_s)
        coh["lac_max"] = coh["stay_id"].map(lac_s)
        coh["vent"] = coh["stay_id"].isin(vent_s)
        coh["niv"] = coh["stay_id"].isin(niv_s)
        coh["sed6"] = coh["stay_id"].isin(sed6_s)
        coh["opi6"] = coh["stay_id"].isin(opi6_s)
        coh["pres6"] = coh["stay_id"].isin(pres6_s)
        coh["dementia"] = coh["stay_id"].isin(_dem).astype(int)
        coh["alcohol"] = coh["stay_id"].isin(_alc).astype(int)
        coh["liver"] = coh["stay_id"].isin(_liv).astype(int)
        coh["has_curr_adm_dx"] = False if strict_prior_dx else coh["stay_id"].isin(curr_adm_dx_stays)
        coh["h_icu"] = (coh["t0"] - coh["intime"]).dt.total_seconds() / 3600.0
        coh["t_end_icu"] = (np.minimum(coh["outtime"], coh["t_death"].fillna(coh["outtime"])) - coh["t0"]).dt.total_seconds() / 3600.0
        coh["end_death_icu"] = coh["died"] & (coh["t_death"] <= coh["outtime"])
        coh["t_end_hosp"] = (coh["exit_t"] - coh["t0"]).dt.total_seconds() / 3600.0
        coh["end_death_hosp"] = coh["died"]
        coh["t_ap"] = coh["stay_id"].map(t_ap)
        coh["t_oq"] = coh["stay_id"].map(t_oq)
        coh["t_hypo"] = coh["stay_id"].map(t_hypo)
        return coh.sort_values("stay_id").reset_index(drop=True)

    nw_A = build_nw_arm(em, "v_raw", strict_prior_dx=False)
    nw_C = build_nw_arm(em[(em["event_txt"] == "Applied") & em["le_exit"] & em["is_ther"]], "v_clean", strict_prior_dx=False)
    nw_C_strict = build_nw_arm(em[(em["event_txt"] == "Applied") & em["le_exit"] & em["is_ther"]], "v_clean", strict_prior_dx=True)

    r_nwA = _eval_nw_arm(nw_A)
    r_nwC = _eval_nw_arm(nw_C)
    r_nwC_strict = _eval_nw_arm(nw_C_strict)
    nw_res_df = pd.DataFrame([
        {"database": "NWICU", "arm": "NW_A_author_confirmed_applied", **r_nwA},
        {"database": "NWICU", "arm": "NW_C_rx2mar_applied_only", **r_nwC},
        {"database": "NWICU", "arm": "NW_C_rx2mar_strict_prior_dx", **r_nwC_strict},
    ])
    print("\n--- NWICU VERBATIM `r9.py` DOWNSTREAM RESULTS (Overlap-Weighted Aalen-Johansen 7d Antipsychotic CIF) ---")
    print(nw_res_df[["arm", "n_analysis", "n_curr_adm_dx_used", "n_ppi", "n_fam", "icu_events_ppi", "icu_events_fam", "icu_ow_rd_pp", "icu_ow_or", "hosp_events_ppi", "hosp_events_fam", "hosp_ow_rd_pp", "hosp_ow_or"]].to_string(index=False))

    # Paired bootstrap (`B=1,000`) on Union, Common-Stay, and Strict-Prior-Dx cohorts
    rng = np.random.default_rng(20261214)
    boot_rows = []
    for scope_lbl, left_df, right_df, lbl1, lbl2, c_lbl in [
        ("Union_NWICU_C_vs_A", nw_A, nw_C, "NW_A_author", "NW_C_rx2mar", "C_minus_A"),
        ("Common_NWICU_C_vs_A", nw_A, nw_C, "NW_A_author", "NW_C_rx2mar", "C_minus_A"),
        ("Union_NWICU_C_strict_vs_A", nw_A, nw_C_strict, "NW_A_author", "NW_C_strict_prior_dx", "C_strict_minus_A"),
    ]:
        df1 = left_df.set_index("subject_id", drop=False)
        df2 = right_df.set_index("subject_id", drop=False)
        if "Common" in scope_lbl:
            subjs = np.array(sorted(set(df1.index) & set(df2.index)))
            df1, df2 = df1.loc[subjs], df2.loc[subjs]
        else:
            subjs = np.array(sorted(set(df1.index) | set(df2.index)))
        p1 = _quick_ow_cif_nw(df1.reset_index(drop=True))
        p2 = _quick_ow_cif_nw(df2.reset_index(drop=True))
        pt = {
            "icu_ow_rd_pp": (p1[0], p2[0], p2[0] - p1[0]),
            "icu_ow_log_or": (p1[1], p2[1], p2[1] - p1[1]),
            "hosp_ow_rd_pp": (p1[2], p2[2], p2[2] - p1[2]),
            "hosp_ow_log_or": (p1[3], p2[3], p2[3] - p1[3]),
        }
        s_to_i1 = {s: i for i, s in enumerate(df1["subject_id"].values)}
        s_to_i2 = {s: i for i, s in enumerate(df2["subject_id"].values)}
        m1 = np.array([s_to_i1.get(s, -1) for s in subjs], dtype=np.int32)
        m2 = np.array([s_to_i2.get(s, -1) for s in subjs], dtype=np.int32)
        df1_r, df2_r = df1.reset_index(drop=True), df2.reset_index(drop=True)
        n_s = len(subjs)
        b_store = {k: [] for k in pt}
        n_fail = 0
        tb = time.time()
        for _ in range(1000):
            pick = rng.integers(0, n_s, size=n_s)
            i1, i2 = m1[pick], m2[pick]
            i1, i2 = i1[i1 >= 0], i2[i2 >= 0]
            try:
                v1, v2 = _quick_ow_cif_nw(df1_r.iloc[i1]), _quick_ow_cif_nw(df2_r.iloc[i2])
                if all(np.isfinite(x) for x in v1) and all(np.isfinite(x) for x in v2):
                    b_store["icu_ow_rd_pp"].append((v1[0], v2[0], v2[0] - v1[0]))
                    b_store["icu_ow_log_or"].append((v1[1], v2[1], v2[1] - v1[1]))
                    b_store["hosp_ow_rd_pp"].append((v1[2], v2[2], v2[2] - v1[2]))
                    b_store["hosp_ow_log_or"].append((v1[3], v2[3], v2[3] - v1[3]))
                else:
                    n_fail += 1
            except Exception:
                n_fail += 1
        n_val = 1000 - n_fail
        print(f"    [NWICU Boot {scope_lbl}] N_subj={n_s:,d}, valid={n_val}/1000 ({time.time()-tb:.1f}s)", flush=True)
        for mname, (e1, e2, ed) in pt.items():
            arr = np.array(b_store[mname], dtype=float)
            for idx_k, lbl in [(0, lbl1), (1, lbl2), (2, c_lbl)]:
                est = [e1, e2, ed][idx_k]
                lo = float(np.percentile(arr[:, idx_k], 2.5)) if len(arr) >= 20 else np.nan
                hi = float(np.percentile(arr[:, idx_k], 97.5)) if len(arr) >= 20 else np.nan
                boot_rows.append({
                    "database": "NWICU",
                    "scope": scope_lbl,
                    "n_subjects": n_s,
                    "metric": mname,
                    "arm_or_contrast": lbl,
                    "estimate": float(est),
                    "ci_lo": float(lo) if np.isfinite(lo) else np.nan,
                    "ci_hi": float(hi) if np.isfinite(hi) else np.nan,
                    "n_boot_req": 1000,
                    "n_boot_valid": n_val,
                    "n_boot_failed": n_fail,
                })
    nw_boot_df = pd.DataFrame(boot_rows)
    nw_res_df.to_csv(OUT_DIR / "NR3_2_PMC13825851_nwicu_downstream_results.csv", index=False)
    nw_boot_df.to_csv(OUT_DIR / "NR3_2_PMC13825851_nwicu_paired_bootstrap.csv", index=False)
    print("\n--- NWICU PAIRED SUBJECT BOOTSTRAP (B=1,000) ---")
    print(nw_boot_df[nw_boot_df["arm_or_contrast"] == "C_minus_A"].to_string(index=False))
    return nw_res_df, nw_boot_df


def main():
    t0 = time.time()
    run_mimic4_downstream()
    run_nwicu_downstream()
    print(f"\n[NR3-2 PMC13825851 Full Dual-DB Downstream Replication Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
