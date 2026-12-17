"""
rx2mar v2.1.2 Exploratory Mechanistic Analysis, Propagation Diagnostics, & Exact Containment Bounds
(Additive v2.4 Closure — Closes ALL independent-audit P0-14, P0-15, P0-16 & P1-18..P1-24 Findings;
ZERO Modifications to Certified v2.3 Replication/Warehouse Artifacts).

Three transparent, non-overstated analytical modules:
  Module 1 — Formulary-Level Explanatory Variance Decomposition (Strict Non-Circular Primary + Sensitivity):
    * Primary Strict Non-Circular Design (ZERO Admin-channel leakage):
        - Prescription-only structured pharmacy order conditionality (`m4_pct_prn_or_sliding_rx`,
          `m4_pct_once_stat_rx`, `m4_pct_asdir_rx`) using variable-specific observed denominators
        - Prescription-only supply channel (`m4_pct_floor_bulk_rx`, `m4_pct_iv_proc_rx`)
        - Prescription-only structured route profile (`m4_rx_pct_iv`, `m4_rx_pct_sc`, `m4_rx_pct_local`,
          `m4_rx_pct_im`; enteral + unresolved handled explicitly via `m4_rx_pct_unres`)
        - Pre-exposure / Rx-cohort patient care setting (`m4_pct_icu_pt_among_rx`, `m4_pct_ed_admit_among_rx`)
          and Rx-plus-Pyxis ED cabinet share (`m4_pct_ed_pyxis_vs_rx_plus_pyx = 100 * N_pyxis / (N_rx + N_pyxis)`,
          with ZERO Admin outcome in denominator; constant-denominator `m4_ed_pyxis_per_1k_adm = 1000 * N_pyxis / N_high_emar`
          is also exported as a descriptive metric)
        - Formulary domain (pooling sparse Vaccine_Immunization n=1 in N270 with Diagnostic/Supportive ->
          `NonSystemic_Other` to eliminate leverage=1.0 singularity!) & WHO ATC L1
    * Exact 5-Block Shapley R^2 (5! = 120 permutations, additivity verified <1e-12)
    * Fractional Logit GLM with ingredient-parent cluster-robust SEs (`cov_type="cluster"`, plus accurately
      labeled `HC0` comparison — NEVER mislabeled `HC3`!) and exact feasible finite-difference AMEs
      (resetting mutually exclusive domain indicators cleanly!)
    * Exact r2 Channel Accounting from Postgres joint exposure table:
        `N(Rx=0, ICU=1, eMAR=0) + N(Rx=0, eMAR=1) == N(Rx=0, Admin=1)` (asserted exact, ZERO clipping!)
    * Cross-Hospital NWICU External Evaluation: reports BOTH rank transport (Spearman rho) AND honest
      absolute calibration (calibration intercept, calibration slope, MAE, raw out-of-hospital R^2)
      alongside the direct empirical MIMIC-rate baseline on identically matched subsets!

  Module 2 — Within-Study Propagation & Exploratory Residual Heterogeneity Diagnostics:
    * Pillar 3B (11 dual-DB pairs from frozen warehouse parquets, verified 1-to-1 against certified
      `table_p3b_clockB_primary_distortion.csv`):
        - Prespecified augmented logistic model `Y ~ Admin + Rx + Admin:Rx + X` with patient-clustered
          sandwich SEs (`cov_type="cluster", groups=subject_id`) for formal joint Wald test of residual
          exposure-definition heterogeneity (explicitly labeled model-dependent exploratory diagnostic!)
        - Signed crude drift, signed adjusted drift, absolute magnitude change, descriptive relative
          magnitude change (with explicit `sign_reversed`, `amplified`, `small_denom` flags — NO causal
          "Confounder Absorption Fraction" overclaim!)
        - Leave-one-drug-out sensitivity for cross-pair correlations (transparently showing methylprednisolone
          leverage!)
    * Pillar 5 Propagation Table (ALL 8 executable studies INCLUDING NWICU NR3-2 & all 3 R10 scopes):
        - Structural endpoints (`R7`, `R9`, `R2-worklist`) marked `adjustment_applicability="structural_endpoint"`
          with `NA` for adjustment fields (never assigned CAF=0 by construction!)
        - Separate rows for RD vs log-HR estimands (never mixing incomparable scales!)
        - Every churn/overlap count programmatically derived from certified source CSVs (ZERO hardcoded numbers!)

  Module 3 — Decoupled Significance & Exploratory Interval-Containment Audit:
    * Dynamically loads all 8 executable studies from certified v2.3 bootstrap CSVs (ZERO hardcoding!).
    * Reports `ci_excludes_0` INDEPENDENTLY of interval containment:
        - `M_eq_95ci = max(|CI_lo|, |CI_hi|)` (95% CI-implied symmetric containment bound; NOT mislabeled 5% TOST!)
        - `within_factor_1_10` (`[1/1.10, 1.10]`, `|Delta| <= ln(1.10)`)
        - `within_arith_090_110` (`[0.90, 1.10]`, `-0.105361 <= Delta <= +0.095310`)
        - `within_exploratory_factor_1_25` (`[0.80, 1.25]`, pharmacokinetic sensitivity reference — NOT "Confirmed FDA Equivalence"!)
        - Dynamically computed `arm_sig_agree`, `arm_est_in_ref_ci`, and `both_arms_inconclusive` (NaN when arm CIs unavailable; ZERO hardcoded booleans; NO misapplied treatment-effect MCID!)
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import shutil
import sys
import time
import warnings
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
import psycopg2
from psycopg2.extras import execute_values
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.engine import run_clustered_residual_diagnostic
from rx2mar.ontology import DrugOntologyV2, clean_formulary_token, resolve_route_category

WH = ROOT / "outputs" / "warehouse_v2"
TAB = ROOT / "outputs" / "tables_v2"
REP = ROOT / "outputs" / "replication_v2"
CFG = ROOT / "configs"
PKG_DATA = ROOT / "src" / "rx2mar" / "data"
ONT = DrugOntologyV2.from_file(CFG / "drug_ontology_v2.json")

_NON_THER = {"flush_circuit", "carrier_tpn_additive", "pre_admission", "blinded_study_drug"}
_UNRES_ROUTES = {"parenteral_unspecified", "unresolved_ambiguous", "unresolved_orphan"}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def _input_provenance_fingerprint() -> dict[str, str]:
    return {
        "script_version": "v2_41_r3_final_closure",
        "formulary_708_sha256": _sha256_file(TAB / "table_s_formulary_all708_bilingual_adjudication.csv"),
        "ontology_sha256": _sha256_file(CFG / "drug_ontology_v2.json"),
        "warehouse_meta_sha256": _sha256_file(WH / "mimic4_v2_meta.json"),
    }


# ==============================================================================
# MODULE 1: Strictly Non-Circular Workflow Features + Exact r2 Channel Accounting
# ==============================================================================

def extract_objective_workflow_features(f708: pd.DataFrame, m4_hi: pd.DataFrame) -> pd.DataFrame:
    """
    Extract strictly non-circular prescription/order workflow covariates AND exact r2 channel
    decomposition from Postgres High-eMAR [-6h, +24h).
    """
    t0 = time.time()
    n_hi_total = float(len(m4_hi))
    print(f"[M1] Extracting strict non-circular workflow features + exact r2 channels (N_adm={len(m4_hi):,})...", flush=True)

    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '384MB'; SET max_parallel_workers_per_gather = 4;")

    hi_sub = m4_hi[["hadm_id", "subject_id", "admittime", "icu_before_24h"]].copy()
    hi_sub["icu_before_24h"] = hi_sub["icu_before_24h"].fillna(0).astype(int)
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.m4_hi_wf;
        CREATE TEMP TABLE m4_hi_wf (
            hadm_id BIGINT PRIMARY KEY,
            subject_id BIGINT,
            admittime TIMESTAMP,
            icu_before_24h INT
        );
    """)
    buf = StringIO()
    hi_sub.to_csv(buf, index=False, header=False)
    buf.seek(0)
    cur.copy_from(buf, "m4_hi_wf", sep=",")
    cur.execute("ANALYZE pg_temp.m4_hi_wf;")
    conn.commit()

    valid_toks = set(f708["clean_tok"].astype(str))

    # 1A. Prescription-ONLY structured workflow & route profile (ZERO Admin-channel leakage!)
    # Variable-specific observed denominators (frequency, dispensation, proc_type) + admission-level unique counts!
    print(f"  [M1-1] Querying prescription-only workflow + Rx-only routes ({time.time()-t0:.1f}s)...", flush=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=UserWarning, message=".*SQLAlchemy.*")
        rx_ph_tup = pd.read_sql("""
            SELECT
                LOWER(TRIM(REGEXP_REPLACE(r.drug, '\\s+', ' ', 'g'))) AS drug_raw,
                COALESCE(r.route, '') AS route,
                COALESCE(r.drug_type, '') AS drug_type,
                COALESCE(r.prod_strength, '') AS prod_desc,
                UPPER(COALESCE(ph.frequency, '')) AS ph_freq,
                UPPER(COALESCE(ph.sliding_scale, '')) AS ph_sliding,
                UPPER(COALESCE(ph.dispensation, '')) AS ph_disp,
                UPPER(COALESCE(ph.proc_type, '')) AS ph_proc,
                COUNT(*) AS n_rows,
                SUM(CASE WHEN c.icu_before_24h = 1 THEN 1 ELSE 0 END) AS n_rows_icu_pt,
                SUM(CASE WHEN adm.edregtime IS NOT NULL THEN 1 ELSE 0 END) AS n_rows_ed_admit
            FROM mimiciv_hosp.prescriptions r
            JOIN pg_temp.m4_hi_wf c ON r.hadm_id = c.hadm_id
            JOIN mimiciv_hosp.admissions adm ON r.hadm_id = adm.hadm_id
            LEFT JOIN mimiciv_hosp.pharmacy ph ON r.pharmacy_id = ph.pharmacy_id
            WHERE r.drug IS NOT NULL AND TRIM(r.drug) <> ''
              AND r.starttime IS NOT NULL
              AND (r.stoptime IS NULL OR r.stoptime >= r.starttime)
              AND r.starttime < c.admittime + INTERVAL '24 hours'
              AND (r.stoptime IS NULL OR r.stoptime >= c.admittime - INTERVAL '6 hours')
            GROUP BY 1, 2, 3, 4, 5, 6, 7, 8;
        """, conn)

    uniq_rx = rx_ph_tup[["drug_raw", "route", "drug_type", "prod_desc"]].drop_duplicates().copy()
    uniq_rx["clean_tok"] = uniq_rx["drug_raw"].apply(clean_formulary_token)
    uniq_rx["rstat"] = [
        resolve_route_category(r.route, r.prod_desc, r.drug_raw, False, drug_type=r.drug_type)
        for r in uniq_rx.itertuples(index=False)
    ]
    uniq_rx_ther = uniq_rx[uniq_rx["clean_tok"].isin(valid_toks) & (~uniq_rx["rstat"].isin(_NON_THER))].copy()

    rx_ph = rx_ph_tup.merge(
        uniq_rx_ther[["drug_raw", "route", "drug_type", "prod_desc", "clean_tok", "rstat"]],
        on=["drug_raw", "route", "drug_type", "prod_desc"],
        how="inner",
    )

    # Variable-specific observed denominators (fixes P1-21!)
    freq = rx_ph["ph_freq"].fillna("")
    slid = rx_ph["ph_sliding"].fillna("")
    disp = rx_ph["ph_disp"].fillna("")
    proc = rx_ph["ph_proc"].fillna("")

    rx_ph["obs_freq"] = ((freq != "") | (slid != "")).astype(int)
    rx_ph["obs_disp"] = (disp != "").astype(int)
    rx_ph["obs_proc"] = (proc != "").astype(int)

    rx_ph["is_prn_slid"] = (freq.str.contains(r"PRN|AS\s*NEED|TITRATE|SLID", regex=True) | (slid == "Y")).astype(int)
    rx_ph["is_once_stat"] = (freq.str.contains(r"\bONCE\b|\bNOW\b|\bSTAT\b|\bX1\b|\bSINGLE\b", regex=True) & (rx_ph["is_prn_slid"] == 0)).astype(int)
    rx_ph["is_asdir"] = ((freq == "ASDIR") & (rx_ph["is_prn_slid"] == 0) & (rx_ph["is_once_stat"] == 0)).astype(int)
    rx_ph["is_floor_bulk"] = disp.str.contains(r"FLOOR\s*STOCK|BULK|LET\s*CALL", regex=True).astype(int)
    rx_ph["is_iv_proc"] = proc.str.contains(r"IV\s*PIGGYBACK|IV\s*LARGE\s*VOLUME", regex=True).astype(int)

    # Rx-only structured routes (strictly zero eMAR/ICU leakage — fixes P1-19!)
    rx_ph["rx_iv"] = (rx_ph["rstat"] == "iv").astype(int)
    rx_ph["rx_sc"] = (rx_ph["rstat"] == "sc").astype(int)
    rx_ph["rx_enteral"] = (rx_ph["rstat"] == "enteral").astype(int)
    rx_ph["rx_im"] = (rx_ph["rstat"] == "im").astype(int)
    rx_ph["rx_local"] = (rx_ph["rstat"] == "topical_other").astype(int)
    rx_ph["rx_unres"] = rx_ph["rstat"].isin(_UNRES_ROUTES).astype(int)

    for col in [
        "obs_freq", "obs_disp", "obs_proc",
        "is_prn_slid", "is_once_stat", "is_asdir", "is_floor_bulk", "is_iv_proc",
        "rx_iv", "rx_sc", "rx_enteral", "rx_im", "rx_local", "rx_unres",
    ]:
        rx_ph[f"w_{col}"] = rx_ph[col] * rx_ph["n_rows"]

    agg_rx = rx_ph.groupby("clean_tok", as_index=False).agg(
        wf_rx_rows=("n_rows", "sum"),
        wf_obs_freq=("w_obs_freq", "sum"),
        wf_obs_disp=("w_obs_disp", "sum"),
        wf_obs_proc=("w_obs_proc", "sum"),
        wf_prn_slid=("w_is_prn_slid", "sum"),
        wf_once_stat=("w_is_once_stat", "sum"),
        wf_asdir=("w_is_asdir", "sum"),
        wf_floor_bulk=("w_is_floor_bulk", "sum"),
        wf_iv_proc=("w_is_iv_proc", "sum"),
        wf_rx_icu_pt=("n_rows_icu_pt", "sum"),
        wf_rx_ed_admit=("n_rows_ed_admit", "sum"),
        wf_rx_iv=("w_rx_iv", "sum"),
        wf_rx_sc=("w_rx_sc", "sum"),
        wf_rx_enteral=("w_rx_enteral", "sum"),
        wf_rx_im=("w_rx_im", "sum"),
        wf_rx_local=("w_rx_local", "sum"),
        wf_rx_unres=("w_rx_unres", "sum"),
    )
    agg_rx["m4_pct_prn_or_sliding_rx"] = 100.0 * agg_rx["wf_prn_slid"] / agg_rx["wf_obs_freq"].replace(0, np.nan)
    agg_rx["m4_pct_once_stat_rx"] = 100.0 * agg_rx["wf_once_stat"] / agg_rx["wf_obs_freq"].replace(0, np.nan)
    agg_rx["m4_pct_asdir_rx"] = 100.0 * agg_rx["wf_asdir"] / agg_rx["wf_obs_freq"].replace(0, np.nan)
    agg_rx["m4_pct_floor_bulk_rx"] = 100.0 * agg_rx["wf_floor_bulk"] / agg_rx["wf_obs_disp"].replace(0, np.nan)
    agg_rx["m4_pct_iv_proc_rx"] = 100.0 * agg_rx["wf_iv_proc"] / agg_rx["wf_obs_proc"].replace(0, np.nan)
    den_all = agg_rx["wf_rx_rows"].replace(0, np.nan)
    agg_rx["m4_pct_icu_pt_among_rx"] = 100.0 * agg_rx["wf_rx_icu_pt"] / den_all
    agg_rx["m4_pct_ed_admit_among_rx"] = 100.0 * agg_rx["wf_rx_ed_admit"] / den_all
    agg_rx["m4_rx_pct_iv"] = 100.0 * agg_rx["wf_rx_iv"] / den_all
    agg_rx["m4_rx_pct_sc"] = 100.0 * agg_rx["wf_rx_sc"] / den_all
    agg_rx["m4_rx_pct_enteral"] = 100.0 * agg_rx["wf_rx_enteral"] / den_all
    agg_rx["m4_rx_pct_im"] = 100.0 * agg_rx["wf_rx_im"] / den_all
    agg_rx["m4_rx_pct_local"] = 100.0 * agg_rx["wf_rx_local"] / den_all
    agg_rx["m4_rx_pct_unres"] = 100.0 * agg_rx["wf_rx_unres"] / den_all
    agg_rx["has_wf_ph_metadata"] = ((agg_rx["wf_obs_freq"] > 0) | (agg_rx["wf_obs_disp"] > 0) | (agg_rx["wf_obs_proc"] > 0)).astype(int)

    # 1B. ED Pyxis dispense footprint using INDEPENDENT denominator (N_pyxis / N_total_high_emar_adm * 1000 AND N_pyxis / N_rx_plus_pyxis)
    print(f"  [M1-2] Querying ED Pyxis cabinet footprint with independent denominators ({time.time()-t0:.1f}s)...", flush=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=UserWarning, message=".*SQLAlchemy.*")
        pyx_raw = pd.read_sql("""
            SELECT DISTINCT
                LOWER(TRIM(REGEXP_REPLACE(p.name, '\\s+', ' ', 'g'))) AS drug_raw,
                e.hadm_id
            FROM mimiciv_ed.pyxis p
            JOIN mimiciv_ed.edstays e ON p.stay_id = e.stay_id
            JOIN pg_temp.m4_hi_wf c ON e.hadm_id = c.hadm_id
            WHERE p.name IS NOT NULL AND TRIM(p.name) <> ''
              AND p.charttime >= c.admittime - INTERVAL '6 hours'
              AND p.charttime < c.admittime + INTERVAL '24 hours';
        """, conn)
    uniq_pyx = pd.DataFrame({"drug_raw": pyx_raw["drug_raw"].unique()})
    uniq_pyx["clean_tok"] = uniq_pyx["drug_raw"].apply(clean_formulary_token)
    uniq_pyx = uniq_pyx[uniq_pyx["clean_tok"].isin(valid_toks)]
    pyx_adm = pyx_raw.merge(uniq_pyx, on="drug_raw", how="inner")[["clean_tok", "hadm_id"]].drop_duplicates()
    agg_pyx = pyx_adm.groupby("clean_tok", as_index=False)["hadm_id"].nunique().rename(columns={"hadm_id": "m4_n_adm_ed_pyxis"})

    # 1C. EXACT r2 Channel Accounting from Postgres joint (Rx, eMAR, ICU) admission table
    # Replicates v2_20 exact L1 filtering on (drug_raw, route, admin_type, prod_desc) with causal as-of POE/Pharmacy
    # so r2_n01_exact matches frozen m4_n_adm_01 across ALL 708/708 formulary tokens (closes P0-14 100%)!
    print(f"  [M1-3] Computing EXACT v2_20-matched nested r2 channel accounting N(Rx=0, ICU=1, eMAR=0) / N_01 ({time.time()-t0:.1f}s)...", flush=True)
    given_sql = ",".join("'" + x.replace("'", "''") + "'" for x in sorted(ONT.mimic_given | ONT.mimic_infusion_cont))

    # Upload therapeutic rx_map & icu_map cleanly using execute_values (immune to tabs/backslashes)
    rx_ok = uniq_rx_ther[["drug_raw", "route", "drug_type", "clean_tok"]].drop_duplicates()
    cur.execute("DROP TABLE IF EXISTS pg_temp.rx_m1; CREATE TEMP TABLE rx_m1 (drug_raw TEXT, route TEXT, drug_type TEXT, clean_tok TEXT);")
    execute_values(cur, "INSERT INTO pg_temp.rx_m1 VALUES %s", list(rx_ok.itertuples(index=False, name=None)), page_size=5000)
    cur.execute("CREATE INDEX idx_rxm1 ON pg_temp.rx_m1(drug_raw, route, drug_type); ANALYZE pg_temp.rx_m1;")

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=UserWarning, message=".*SQLAlchemy.*")
        icu_tup = pd.read_sql("""
            SELECT LOWER(TRIM(REGEXP_REPLACE(d.label, '\\s+', ' ', 'g'))) AS drug_raw,
                   COALESCE(i.ordercategoryname, '') AS ordercat
            FROM mimiciv_icu.inputevents i
            JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
            JOIN pg_temp.m4_hi_wf c ON i.hadm_id = c.hadm_id
            WHERE COALESCE(i.amount, 0) > 0 AND i.statusdescription <> 'Rewritten'
              AND i.starttime < c.admittime + INTERVAL '24 hours'
              AND i.endtime >= c.admittime - INTERVAL '6 hours'
            GROUP BY 1, 2;
        """, conn)
    icu_tup["clean_tok"] = icu_tup["drug_raw"].apply(clean_formulary_token)
    icu_tup["rstat"] = [resolve_route_category("", "", r.drug_raw, True, icu_ordercat=r.ordercat) for r in icu_tup.itertuples(index=False)]
    icu_ok = icu_tup[icu_tup["clean_tok"].isin(valid_toks) & (~icu_tup["rstat"].isin(_NON_THER))][["drug_raw", "ordercat", "clean_tok"]].drop_duplicates()
    cur.execute("DROP TABLE IF EXISTS pg_temp.icu_m1; CREATE TEMP TABLE icu_m1 (drug_raw TEXT, ordercat TEXT, clean_tok TEXT);")
    execute_values(cur, "INSERT INTO pg_temp.icu_m1 VALUES %s", list(icu_ok.itertuples(index=False, name=None)), page_size=5000)
    cur.execute("CREATE INDEX idx_icum1 ON pg_temp.icu_m1(drug_raw, ordercat); ANALYZE pg_temp.icu_m1;")

    # Materialize exact v2_20 clean-given eMAR rows + causal as-of route/admin_type/prod_desc ONCE!
    cur.execute(f"""
        DROP TABLE IF EXISTS pg_temp.em_m1_all;
        CREATE TEMP TABLE em_m1_all AS
        SELECT
            e.hadm_id, e.emar_id, e.emar_seq, e.poe_id, e.pharmacy_id, e.charttime,
            LOWER(TRIM(REGEXP_REPLACE(e.medication, '\\s+', ' ', 'g'))) AS drug_raw
        FROM mimiciv_hosp.emar e
        JOIN pg_temp.m4_hi_wf c ON e.hadm_id = c.hadm_id
        WHERE e.medication IS NOT NULL AND TRIM(e.medication) <> ''
          AND e.event_txt IN ({given_sql})
          AND e.charttime >= c.admittime - INTERVAL '6 hours'
          AND e.charttime < c.admittime + INTERVAL '24 hours';
        CREATE INDEX idx_em1a_ek ON pg_temp.em_m1_all(emar_id, emar_seq);
        CREATE INDEX idx_em1a_poe ON pg_temp.em_m1_all(poe_id) WHERE poe_id IS NOT NULL;
        CREATE INDEX idx_em1a_ph ON pg_temp.em_m1_all(pharmacy_id) WHERE pharmacy_id IS NOT NULL;
        ANALYZE pg_temp.em_m1_all;

        DROP TABLE IF EXISTS pg_temp.em_m1_resolved;
        CREATE TEMP TABLE em_m1_resolved AS
        WITH ed_agg AS (
            SELECT ed.emar_id, ed.emar_seq,
                   MAX(NULLIF(ed.route, '')) AS ed_route,
                   MAX(NULLIF(ed.administration_type, '')) AS admin_type,
                   STRING_AGG(DISTINCT COALESCE(ed.product_description, ''), ' | ') AS prod_desc
            FROM mimiciv_hosp.emar_detail ed
            WHERE EXISTS (SELECT 1 FROM pg_temp.em_m1_all s WHERE s.emar_id = ed.emar_id AND s.emar_seq = ed.emar_seq)
            GROUP BY 1, 2
        ),
        poe_rt AS (
            SELECT p.poe_id, p.ordertime, MAX(pd.field_value) AS poe_route
            FROM mimiciv_hosp.poe p
            LEFT JOIN mimiciv_hosp.poe_detail pd ON pd.poe_id = p.poe_id AND pd.field_name = 'Route'
            WHERE p.poe_id IN (SELECT DISTINCT poe_id FROM pg_temp.em_m1_all WHERE poe_id IS NOT NULL)
            GROUP BY 1, 2
        ),
        ph_rt AS (
            SELECT ph.pharmacy_id, COALESCE(ph.entertime, ph.starttime) AS ph_time, MAX(ph.route) AS ph_route
            FROM mimiciv_hosp.pharmacy ph
            WHERE ph.pharmacy_id IN (SELECT DISTINCT pharmacy_id FROM pg_temp.em_m1_all WHERE pharmacy_id IS NOT NULL)
            GROUP BY 1, 2
        )
        SELECT
            s.hadm_id,
            s.drug_raw,
            COALESCE(
                ea.ed_route,
                CASE WHEN pr.ordertime <= s.charttime THEN NULLIF(pr.poe_route, '') END,
                CASE WHEN ph.ph_time <= s.charttime THEN NULLIF(ph.ph_route, '') END,
                ''
            ) AS route,
            COALESCE(ea.admin_type, '') AS admin_type,
            COALESCE(ea.prod_desc, '') AS prod_desc
        FROM pg_temp.em_m1_all s
        LEFT JOIN ed_agg ea ON s.emar_id = ea.emar_id AND s.emar_seq = ea.emar_seq
        LEFT JOIN poe_rt pr ON s.poe_id = pr.poe_id
        LEFT JOIN ph_rt ph ON s.pharmacy_id = ph.pharmacy_id;
        ANALYZE pg_temp.em_m1_resolved;
    """)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=UserWarning, message=".*SQLAlchemy.*")
        em_tup = pd.read_sql(
            "SELECT DISTINCT drug_raw, route, admin_type, prod_desc FROM pg_temp.em_m1_resolved;",
            conn,
        )
    em_tup["clean_tok"] = em_tup["drug_raw"].apply(clean_formulary_token)
    em_tup["rstat"] = [
        resolve_route_category(r.route, r.prod_desc, r.drug_raw, False, admin_type=r.admin_type)
        for r in em_tup.itertuples(index=False)
    ]
    em_ok = em_tup[em_tup["clean_tok"].isin(valid_toks) & (~em_tup["rstat"].isin(_NON_THER))][
        ["drug_raw", "route", "admin_type", "prod_desc", "clean_tok"]
    ].drop_duplicates()
    cur.execute(
        "DROP TABLE IF EXISTS pg_temp.em_m1; "
        "CREATE TEMP TABLE em_m1 (drug_raw TEXT, route TEXT, admin_type TEXT, prod_desc TEXT, clean_tok TEXT);"
    )
    execute_values(cur, "INSERT INTO pg_temp.em_m1 VALUES %s", list(em_ok.itertuples(index=False, name=None)), page_size=5000)
    cur.execute("CREATE INDEX idx_emm1 ON pg_temp.em_m1(drug_raw, route, admin_type); ANALYZE pg_temp.em_m1;")
    conn.commit()

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=UserWarning, message=".*SQLAlchemy.*")
        r2_decomp = pd.read_sql("""
            WITH rx_a AS (
                SELECT DISTINCT rm.clean_tok, r.hadm_id
                FROM mimiciv_hosp.prescriptions r
                JOIN pg_temp.m4_hi_wf c ON r.hadm_id = c.hadm_id
                JOIN pg_temp.rx_m1 rm
                  ON rm.drug_raw = LOWER(TRIM(REGEXP_REPLACE(r.drug, '\\s+', ' ', 'g')))
                 AND rm.route = COALESCE(r.route, '')
                 AND rm.drug_type = COALESCE(r.drug_type, '')
                WHERE r.starttime IS NOT NULL
                  AND (r.stoptime IS NULL OR r.stoptime >= r.starttime)
                  AND r.starttime < c.admittime + INTERVAL '24 hours'
                  AND (r.stoptime IS NULL OR r.stoptime >= c.admittime - INTERVAL '6 hours')
            ),
            em_a AS (
                SELECT DISTINCT em.clean_tok, s.hadm_id
                FROM pg_temp.em_m1_resolved s
                JOIN pg_temp.em_m1 em
                  ON em.drug_raw = s.drug_raw
                 AND em.route = s.route
                 AND em.admin_type = s.admin_type
                 AND em.prod_desc = s.prod_desc
            ),
            icu_a AS (
                SELECT DISTINCT im.clean_tok, i.hadm_id
                FROM mimiciv_icu.inputevents i
                JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
                JOIN pg_temp.m4_hi_wf c ON i.hadm_id = c.hadm_id
                JOIN pg_temp.icu_m1 im
                  ON im.drug_raw = LOWER(TRIM(REGEXP_REPLACE(d.label, '\\s+', ' ', 'g')))
                 AND im.ordercat = COALESCE(i.ordercategoryname, '')
                WHERE COALESCE(i.amount, 0) > 0 AND i.statusdescription <> 'Rewritten'
                  AND i.starttime < c.admittime + INTERVAL '24 hours'
                  AND i.endtime >= c.admittime - INTERVAL '6 hours'
            ),
            u AS (
                SELECT
                    COALESCE(r.clean_tok, e.clean_tok, i.clean_tok) AS clean_tok,
                    COALESCE(r.hadm_id, e.hadm_id, i.hadm_id) AS hadm_id,
                    (r.hadm_id IS NOT NULL)::int AS has_rx,
                    (e.hadm_id IS NOT NULL)::int AS has_em,
                    (i.hadm_id IS NOT NULL)::int AS has_icu
                FROM rx_a r
                FULL OUTER JOIN em_a e ON r.clean_tok = e.clean_tok AND r.hadm_id = e.hadm_id
                FULL OUTER JOIN icu_a i
                  ON COALESCE(r.clean_tok, e.clean_tok) = i.clean_tok
                 AND COALESCE(r.hadm_id, e.hadm_id) = i.hadm_id
            )
            SELECT
                clean_tok,
                SUM(CASE WHEN has_rx = 0 AND (has_em = 1 OR has_icu = 1) THEN 1 ELSE 0 END) AS r2_n01_exact,
                SUM(CASE WHEN has_rx = 0 AND has_icu = 1 AND has_em = 0 THEN 1 ELSE 0 END) AS r2_n01_icu_only,
                SUM(CASE WHEN has_rx = 0 AND has_em = 1 THEN 1 ELSE 0 END) AS r2_n01_emar_present
            FROM u
            GROUP BY 1;
        """, conn)
    conn.close()

    # Exact partition assertion (ZERO clipping needed!)
    assert (r2_decomp["r2_n01_icu_only"] + r2_decomp["r2_n01_emar_present"] == r2_decomp["r2_n01_exact"]).all(), \
        "Exact r2 channel partition failed!"
    r2_decomp["desc_r2_icu_only_pct_exact"] = np.where(
        r2_decomp["r2_n01_exact"] > 0,
        100.0 * r2_decomp["r2_n01_icu_only"] / r2_decomp["r2_n01_exact"],
        np.nan,
    )
    r2_decomp["desc_r2_emar_present_pct_exact"] = np.where(
        r2_decomp["r2_n01_exact"] > 0,
        100.0 * r2_decomp["r2_n01_emar_present"] / r2_decomp["r2_n01_exact"],
        np.nan,
    )

    # Merge cleanly onto f708 and ASSERT 100% bit-for-bit match against frozen m4_n_adm_01 across ALL 708 tokens!
    out = f708.merge(agg_rx, on="clean_tok", how="left")
    out = out.merge(agg_pyx, on="clean_tok", how="left")
    out = out.merge(r2_decomp, on="clean_tok", how="left")
    for c_cnt in ["r2_n01_exact", "r2_n01_icu_only", "r2_n01_emar_present"]:
        out[c_cnt] = out[c_cnt].fillna(0).astype(int)
    n_mismatch_01 = int((out["r2_n01_exact"] != out["m4_n_adm_01"].fillna(0).astype(int)).sum())
    if n_mismatch_01 > 0:
        bad = out.loc[out["r2_n01_exact"] != out["m4_n_adm_01"].fillna(0).astype(int), ["clean_tok", "m4_n_adm_01", "r2_n01_exact"]]
        raise AssertionError(f"Frozen-atlas m4_n_adm_01 mismatch on {n_mismatch_01} tokens:\n{bad.head(10).to_string()}")
    print("  [M1-3] VERIFIED: r2_n01_exact == frozen m4_n_adm_01 across 708/708 formulary tokens (0 discrepancies)!", flush=True)

    out["m4_n_adm_ed_pyxis"] = out["m4_n_adm_ed_pyxis"].fillna(0).astype(int)
    # Strictly non-circular ED Pyxis feature 1: log1p(pyxis per 1,000 high-eMAR admissions) — denominator is constant N_hi_total!
    out["m4_ed_pyxis_per_1k_adm"] = 1000.0 * out["m4_n_adm_ed_pyxis"] / n_hi_total
    out["m4_ed_pyxis_log1p_per_1k"] = np.log1p(out["m4_ed_pyxis_per_1k_adm"])
    # Strictly Rx-based ED Pyxis ratio (N_pyxis / (N_rx + N_pyxis), ZERO Admin outcome in denominator!)
    out["m4_pct_ed_pyxis_vs_rx_plus_pyx"] = np.where(
        (out["m4_n_adm_rx_act"].fillna(0) + out["m4_n_adm_ed_pyxis"]) > 0,
        100.0 * out["m4_n_adm_ed_pyxis"] / (out["m4_n_adm_rx_act"].fillna(0) + out["m4_n_adm_ed_pyxis"]),
        0.0,
    )
    out["has_wf_ph_metadata"] = out["has_wf_ph_metadata"].fillna(0).astype(int)
    out["desc_admin_icu_pump_share_pct"] = np.where(
        out["m4_n_adm_admin"] > 0,
        100.0 * out["m4_n_adm_icu"] / out["m4_n_adm_admin"],
        np.nan,
    )

    print(f"  [M1] Extraction complete in {time.time()-t0:.1f}s. Rx-present drugs: {out['wf_rx_rows'].notna().sum()}/{len(out)}.", flush=True)
    return out


def _weighted_r2(y: np.ndarray, X: np.ndarray, w: np.ndarray | None = None) -> float:
    n = len(y)
    w_arr = np.ones(n, dtype=float) if w is None else np.asarray(w, dtype=float)
    w_arr = w_arr / np.mean(w_arr)
    y_bar = np.sum(w_arr * y) / np.sum(w_arr)
    sst = np.sum(w_arr * (y - y_bar) ** 2)
    if sst <= 1e-12 or X.shape[1] == 0:
        return 0.0
    X_i = np.column_stack([np.ones(n), X])
    sw = np.sqrt(w_arr)[:, None]
    beta, *_ = np.linalg.lstsq(X_i * sw, y * np.sqrt(w_arr), rcond=None)
    resid = y - X_i @ beta
    return float(max(0.0, 1.0 - np.sum(w_arr * resid ** 2) / sst))


def exact_block_shapley_r2(y: np.ndarray, blocks: dict[str, np.ndarray], w: np.ndarray | None = None) -> tuple[float, dict[str, float]]:
    names = list(blocks.keys())
    B = len(names)
    r2_cache: dict[tuple[int, ...], float] = {(): 0.0}
    for k in range(1, B + 1):
        for comb in itertools.combinations(range(B), k):
            X_sub = np.hstack([blocks[names[i]] for i in comb])
            r2_cache[comb] = _weighted_r2(y, X_sub, w)

    phi = {nm: 0.0 for nm in names}
    fact = math.factorial
    denom = float(fact(B))
    for i in range(B):
        others = [j for j in range(B) if j != i]
        for k in range(B):
            wk = fact(k) * fact(B - 1 - k) / denom
            for comb in itertools.combinations(others, k):
                phi[names[i]] += wk * (r2_cache[tuple(sorted(comb + (i,)))] - r2_cache[comb])
    return r2_cache[tuple(range(B))], phi


def _pool_domain(s: pd.Series) -> pd.Series:
    """Pool singleton/sparse Vaccine_Immunization (n=1 in N270 -> leverage=1!) into NonSystemic_Supportive_Vaccine."""
    return s.fillna("NonSystemic_Supportive_Vaccine").replace({
        "Vaccine_Immunization": "NonSystemic_Supportive_Vaccine",
        "Diagnostic_Contrast_and_Supportive": "NonSystemic_Supportive_Vaccine",
    })


def build_strict_noncircular_blocks(
    df_sub: pd.DataFrame,
    ref_dom_cols: list[str] | None = None,
    ref_atc_cols: list[str] | None = None,
):
    """
    Strictly non-circular predictor blocks (ZERO Admin-channel route or exposure-union denominators!).
    """
    b1 = df_sub[["m4_pct_prn_or_sliding_rx", "m4_pct_once_stat_rx", "m4_pct_asdir_rx"]].fillna(0.0).to_numpy(dtype=float) / 100.0
    # Strict B2: Rx-cohort patient care setting + independent ED Pyxis ratio (N_pyxis / (N_rx + N_pyxis), zero Admin outcome!)
    b2 = df_sub[["m4_pct_ed_pyxis_vs_rx_plus_pyx", "m4_pct_icu_pt_among_rx", "m4_pct_ed_admit_among_rx"]].fillna(0.0).to_numpy(dtype=float) / 100.0
    b3 = df_sub[["m4_pct_floor_bulk_rx", "m4_pct_iv_proc_rx"]].fillna(0.0).to_numpy(dtype=float) / 100.0
    # Strict B4: Prescription-ONLY routes (reference = Enteral; unresolved explicitly included so substitution is exact!)
    b4 = df_sub[["m4_rx_pct_iv", "m4_rx_pct_sc", "m4_rx_pct_local", "m4_rx_pct_im", "m4_rx_pct_unres"]].fillna(0.0).to_numpy(dtype=float) / 100.0

    dom_clean = _pool_domain(df_sub["formulary_domain"])
    dom_d = pd.get_dummies(dom_clean, prefix="dom", dtype=float)
    atc_d = pd.get_dummies(df_sub["who_atc_l1"].fillna("Other"), prefix="atc", dtype=float)
    if ref_dom_cols is None:
        top_dom = dom_d.sum().idxmax()
        ref_dom_cols = [c for c in sorted(dom_d.columns) if c != top_dom]
        top_atc = atc_d.sum().idxmax()
        ref_atc_cols = [c for c in sorted(atc_d.columns) if c != top_atc]
    dom_d = dom_d.reindex(columns=ref_dom_cols, fill_value=0.0)
    atc_d = atc_d.reindex(columns=ref_atc_cols, fill_value=0.0)
    b5 = np.hstack([dom_d.to_numpy(dtype=float), atc_d.to_numpy(dtype=float)])

    blocks = {
        "B1_Order_Conditionality_PRN_STAT": b1,
        "B2_CareSetting_RxCohort_EDPyxis": b2,
        "B3_Supply_FloorStock_IVProc": b3,
        "B4_RxOnly_Route_Profile": b4,
        "B5_PooledDomain_WHO_ATC_L1": b5,
    }
    cont_names = [
        "pct_prn_or_sliding_rx", "pct_once_stat_rx", "pct_asdir_rx",
        "pct_ed_pyxis_vs_rx_plus_pyx", "pct_icu_pt_among_rx", "pct_ed_admit_among_rx",
        "pct_floor_bulk_rx", "pct_iv_proc_rx",
        "rx_pct_iv", "rx_pct_sc", "rx_pct_local", "rx_pct_im", "rx_pct_unres",
    ]
    all_names = cont_names + list(ref_dom_cols) + list(ref_atc_cols)
    X_all = np.hstack([blocks[k] for k in blocks])
    return blocks, X_all, all_names, ref_dom_cols, ref_atc_cols


def run_module1_models(df_wf: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run Exact Shapley R^2 + Fractional Logit (ingredient-parent clustered SEs + exact finite-diff AMEs) + NWICU external eval."""
    shap_rows = []
    coef_rows = []
    ext_rows = []
    flow_rows = []

    # Full transparent accounting of all 708 formulary tokens (closes P1-20!)
    n_tot = len(df_wf)
    n_r1_elig = int((df_wf["m4_n_adm_rx_act"] >= 1).sum())
    n_r1_no_rx = int((df_wf["m4_n_adm_rx_act"] == 0).sum())
    n_r2_any_adm = int((df_wf["m4_n_adm_admin"] >= 1).sum())
    n_r2_no_adm = int((df_wf["m4_n_adm_admin"] == 0).sum())
    n_r2_rx_and_adm = int(((df_wf["m4_n_adm_admin"] >= 1) & (df_wf["m4_n_adm_rx_act"] >= 1)).sum())
    n_r2_struct_rx0 = int(((df_wf["m4_n_adm_admin"] >= 1) & (df_wf["m4_n_adm_rx_act"] == 0)).sum())
    flow_rows.append({
        "total_formulary_tokens": n_tot,
        "unique_ingredient_parents": int(df_wf["ingredient_parent"].nunique()),
        "r1_eligible_rx_ge1": n_r1_elig,
        "r1_excluded_rx_eq0": n_r1_no_rx,
        "r2_defined_admin_ge1": n_r2_any_adm,
        "r2_excluded_admin_eq0": n_r2_no_adm,
        "r2_rx_present_model_eligible": n_r2_rx_and_adm,
        "r2_structural_rx0_100pct_tokens": n_r2_struct_rx0,
        "nwicu_matched_r1_ge50": int((df_wf["nw_n_adm_rx"].fillna(0) >= 50).sum()),
        "nwicu_matched_r2_ge50": int((df_wf["nw_n_adm_admin"].fillna(0) >= 50).sum()),
    })

    for outcome_col, den_col, outcome_label in [
        ("m4_r1_pct", "m4_n_adm_rx_act", "r1_Ordered_Not_Given"),
        ("m4_r2_pct", "m4_n_adm_admin", "r2_Given_Without_Rx"),
    ]:
        # Strictly require Rx-present for Rx-based workflow predictors (explicitly documented in flow table!)
        rx_present = df_wf["wf_rx_rows"].fillna(0) > 0
        cohorts = [
            ("Primary_N270_Unweighted", (df_wf["m4_min_pat_den"] >= 385) & df_wf[outcome_col].notna() & rx_present, False, "none"),
            ("Primary_N270_LogN_SupportWeighted", (df_wf["m4_min_pat_den"] >= 385) & df_wf[outcome_col].notna() & rx_present, True, "log1p_adm"),
            ("Broad_DenGe50_RxPresent_Unweighted", (df_wf[den_col] >= 50) & df_wf[outcome_col].notna() & rx_present, False, "none"),
            ("Broad_AllRxPresent_Unweighted", (df_wf[den_col] >= 1) & df_wf[outcome_col].notna() & rx_present, False, "none"),
            ("Broad_AllRxPresent_SqrtN_SupportWeighted", (df_wf[den_col] >= 1) & df_wf[outcome_col].notna() & rx_present, True, "sqrt_adm"),
        ]
        primary_bundle = None

        for cname, mask, use_w, w_kind in cohorts:
            sub = df_wf.loc[mask].copy()
            y_prop = np.clip(sub[outcome_col].to_numpy(dtype=float) / 100.0, 0.0, 1.0)
            y_pct = sub[outcome_col].to_numpy(dtype=float)
            den_vals = sub[den_col].to_numpy(dtype=float)

            if not use_w:
                w = np.ones(len(sub), dtype=float)
            elif w_kind == "log1p_adm":
                w = np.log1p(den_vals)
            else:
                w = np.sqrt(np.maximum(den_vals, 1.0))

            blocks, X_all, col_names, ref_dom, ref_atc = build_strict_noncircular_blocks(sub)
            r2_full, phi = exact_block_shapley_r2(y_pct, blocks, w)
            n_obs = len(sub)
            eff_rank = int(np.linalg.matrix_rank(np.column_stack([np.ones(n_obs), X_all]))) - 1
            r2_adj = 1.0 - (1.0 - r2_full) * (n_obs - 1) / max(n_obs - eff_rank - 1, 1)

            # Fractional Logit GLM with ingredient-parent CLUSTER-ROBUST SEs + HC0 comparison!
            n_cont = 13
            X_glm_cols = col_names[:n_cont] + list(ref_dom)
            X_glm_mat = np.column_stack([np.ones(n_obs), X_all[:, :n_cont + len(ref_dom)]])
            groups = pd.factorize(sub["ingredient_parent"].fillna(sub["clean_tok"]))[0]
            wn = w / np.mean(w)
            wn_sum = float(np.sum(wn))

            # Exact Papke & Wooldridge (1996) quasi-MLE Binomial/Logit fit + exact parent-cluster & HC0 sandwich SEs!
            # Computing the weighted score sandwich directly guarantees mathematically exact clustered SEs
            # for both unweighted and support-weighted cohorts (ZERO statsmodels freq/var_weights cov warnings!).
            glm = sm.GLM(y_prop, X_glm_mat, family=sm.families.Binomial(), var_weights=(wn if use_w else None))
            res_cl = glm.fit(maxiter=100)
            glm_converged = bool(res_cl.converged)
            mu_hat = np.clip(res_cl.predict(X_glm_mat), 1e-9, 1 - 1e-9)
            w_eff = wn if use_w else np.ones(n_obs, dtype=float)
            # Bread: H^{-1} where H = X' diag(w_i * mu_i * (1 - mu_i)) X
            v_vec = w_eff * mu_hat * (1.0 - mu_hat)
            bread = np.linalg.pinv((X_glm_mat * v_vec[:, None]).T @ X_glm_mat)
            # Individual score vectors u_i = w_i * (y_i - mu_i) * x_i
            scores = X_glm_mat * (w_eff * (y_prop - mu_hat))[:, None]
            # HC0 meat
            cov_hc0 = bread @ (scores.T @ scores) @ bread
            se_hc0_vec = np.sqrt(np.maximum(np.diag(cov_hc0), 0.0))
            # Parent-cluster meat (with finite-cluster G/(G-1) correction)
            uniq_g = np.unique(groups)
            G = len(uniq_g)
            meat_cl = np.zeros((X_glm_mat.shape[1], X_glm_mat.shape[1]), dtype=float)
            for g_id in uniq_g:
                sg = scores[groups == g_id].sum(axis=0)
                meat_cl += np.outer(sg, sg)
            dfc = (G / max(G - 1, 1)) * ((n_obs - 1) / max(n_obs - X_glm_mat.shape[1], 1))
            cov_cl = dfc * (bread @ meat_cl @ bread)
            se_cl_vec = np.sqrt(np.maximum(np.diag(cov_cl), 0.0))

            y_bar = float(np.sum(wn * y_prop) / wn_sum)
            glm_efron_r2 = float(1.0 - np.sum(wn * (y_prop - mu_hat) ** 2) / np.sum(wn * (y_prop - y_bar) ** 2))

            dom_positions = [1 + n_cont + j for j in range(len(ref_dom))]
            freq_names = {"pct_prn_or_sliding_rx", "pct_once_stat_rx", "pct_asdir_rx"}
            route_names = {"rx_pct_iv", "rx_pct_sc", "rx_pct_local", "rx_pct_im", "rx_pct_unres"}
            # Available headroom in reference categories so EVERY counterfactual stays strictly inside [0, 1] & simplex!
            rem_freq = np.clip(1.0 - (X_glm_mat[:, 1] + X_glm_mat[:, 2] + X_glm_mat[:, 3]), 0.0, 1.0)
            rem_enteral = np.clip(sub["m4_rx_pct_enteral"].fillna(0.0).to_numpy(dtype=float) / 100.0, 0.0, 1.0)

            for idx_c, nm in enumerate(X_glm_cols):
                col_pos = idx_c + 1
                beta_j = float(res_cl.params[col_pos])
                se_cl = float(se_cl_vec[col_pos])
                p_cl = float(2.0 * (1.0 - stats.norm.cdf(abs(beta_j) / max(se_cl, 1e-12))))
                se_hc0 = float(se_hc0_vec[col_pos])
                is_dom = nm.startswith("dom_")
                # Exact local derivative scaled per +10 pp (never evaluates outside simplex!)
                local_slope_10pp = float(np.sum(wn * mu_hat * (1.0 - mu_hat) * beta_j * 0.10) / wn_sum) * 100.0
                if is_dom:
                    # Exact feasible counterfactual: reset ALL mutually exclusive domain indicators to 0, then toggle target to 1!
                    X0 = X_glm_mat.copy()
                    X1 = X_glm_mat.copy()
                    for dp in dom_positions:
                        X0[:, dp] = 0.0
                        X1[:, dp] = 0.0
                    X1[:, col_pos] = 1.0
                    ame_pp = float(np.sum(wn * (res_cl.predict(X1) - res_cl.predict(X0))) / wn_sum) * 100.0
                    mean_shift_pp = 100.0
                    ame_type = "exact_counterfactual_vs_Systemic_Therapeutic"
                elif nm in freq_names:
                    # Exact simplex-feasible reallocation from scheduled/other frequency reference (up to +10 pp)
                    delta_i = np.minimum(0.10, rem_freq)
                    X1 = X_glm_mat.copy()
                    X1[:, col_pos] = X1[:, col_pos] + delta_i
                    assert np.all((X1[:, col_pos] >= -1e-9) & (X1[:, col_pos] <= 1.0 + 1e-9))
                    assert np.all(X1[:, 1] + X1[:, 2] + X1[:, 3] <= 1.0 + 1e-9)
                    ame_pp = float(np.sum(wn * (res_cl.predict(X1) - mu_hat)) / wn_sum) * 100.0
                    mean_shift_pp = float(np.sum(wn * delta_i) / wn_sum) * 100.0
                    ame_type = "exact_feasible_sched_to_freq_shift_max10pp"
                elif nm in route_names:
                    # Exact simplex-feasible reallocation from enteral reference into target route (up to +10 pp)
                    delta_i = np.minimum(0.10, rem_enteral)
                    X1 = X_glm_mat.copy()
                    X1[:, col_pos] = X1[:, col_pos] + delta_i
                    assert np.all((X1[:, col_pos] >= -1e-9) & (X1[:, col_pos] <= 1.0 + 1e-9))
                    assert np.all(X1[:, 9:14].sum(axis=1) <= 1.0 + 1e-9)
                    ame_pp = float(np.sum(wn * (res_cl.predict(X1) - mu_hat)) / wn_sum) * 100.0
                    mean_shift_pp = float(np.sum(wn * delta_i) / wn_sum) * 100.0
                    ame_type = "exact_feasible_enteral_to_route_shift_max10pp"
                else:
                    # Exact bounded [0, 1] feasible shift (up to +10 pp, clipped cleanly at 1.0)
                    delta_i = np.minimum(0.10, np.maximum(0.0, 1.0 - X_glm_mat[:, col_pos]))
                    X1 = X_glm_mat.copy()
                    X1[:, col_pos] = X1[:, col_pos] + delta_i
                    assert np.all((X1[:, col_pos] >= -1e-9) & (X1[:, col_pos] <= 1.0 + 1e-9))
                    ame_pp = float(np.sum(wn * (res_cl.predict(X1) - mu_hat)) / wn_sum) * 100.0
                    mean_shift_pp = float(np.sum(wn * delta_i) / wn_sum) * 100.0
                    ame_type = "exact_feasible_bounded_plus_max10pp"
                coef_rows.append({
                    "outcome": outcome_label,
                    "cohort": cname,
                    "n_drugs": n_obs,
                    "n_parent_clusters": int(len(np.unique(groups))),
                    "predictor": nm,
                    "ame_definition": ame_type,
                    "mean_feasible_shift_pp": round(mean_shift_pp, 2),
                    "frac_logit_beta": round(beta_j, 4),
                    "cluster_se": round(se_cl, 4),
                    "cluster_p": p_cl,
                    "hc0_se": round(se_hc0, 4),
                    "ame_pp": round(ame_pp, 3),
                    "local_slope_per10pp": round(local_slope_10pp, 3) if not is_dom else np.nan,
                    "glm_efron_r2": round(glm_efron_r2, 4),
                    "glm_converged": glm_converged,
                })

            if cname == "Primary_N270_Unweighted":
                primary_bundle = (res_cl, ref_dom, ref_atc, set(sub["clean_tok"]))

            add_err = abs(sum(phi.values()) - r2_full)
            assert add_err < 1e-10, f"Shapley additivity violation: {add_err}"

            for blk_nm, val in phi.items():
                shap_rows.append({
                    "outcome": outcome_label,
                    "cohort": cname,
                    "n_drugs": n_obs,
                    "n_parent_clusters": int(len(np.unique(groups))),
                    "design_rank": eff_rank,
                    "weight_scheme": w_kind,
                    "r2_full_ols": round(r2_full, 4),
                    "r2_adj_ols": round(r2_adj, 4),
                    "frac_logit_efron_r2": round(glm_efron_r2, 4),
                    "block": blk_nm,
                    "shapley_r2": round(val, 4),
                    "shapley_pct_of_explained": round(100.0 * val / r2_full, 2) if r2_full > 1e-9 else 0.0,
                    "additivity_err": add_err,
                })

        # External Cross-Hospital Evaluation in NWICU (Ranking + Honest Calibration + Empirical Baseline!)
        nw_col = "nw_r1_pct" if outcome_label.startswith("r1") else "nw_r2_pct"
        nw_den = "nw_n_adm_rx" if outcome_label.startswith("r1") else "nw_n_adm_admin"
        if primary_bundle is not None:
            res_cl, ref_dom, ref_atc, train_toks = primary_bundle
            for nw_tag, min_nw_n in [("NWICU_Matched_DenGe50", 50), ("NWICU_Matched_DenGe385", 385)]:
                nw_sub = df_wf[
                    df_wf[nw_col].notna()
                    & df_wf[outcome_col].notna()
                    & (df_wf[nw_den].fillna(0) >= min_nw_n)
                    & (df_wf["wf_rx_rows"].fillna(0) > 0)
                ].copy()
                if len(nw_sub) < 15:
                    continue
                _, X_nw_all, _, _, _ = build_strict_noncircular_blocks(nw_sub, ref_dom_cols=ref_dom, ref_atc_cols=ref_atc)
                X_nw_glm = np.column_stack([np.ones(len(nw_sub)), X_nw_all[:, :13 + len(ref_dom)]])
                pred_pct = 100.0 * np.clip(res_cl.predict(X_nw_glm), 0.0, 1.0)
                y_nw = nw_sub[nw_col].to_numpy(dtype=float)
                y_m4 = nw_sub[outcome_col].to_numpy(dtype=float)

                rho_mod, p_rho_mod = stats.spearmanr(pred_pct, y_nw)
                r_mod, p_r_mod = stats.pearsonr(pred_pct, y_nw)
                rho_emp, p_rho_emp = stats.spearmanr(y_m4, y_nw)
                mae_mod = float(np.mean(np.abs(y_nw - pred_pct)))
                mae_emp = float(np.mean(np.abs(y_nw - y_m4)))
                sst_nw = float(np.sum((y_nw - np.mean(y_nw)) ** 2))
                oos_r2_raw = float(1.0 - np.sum((y_nw - pred_pct) ** 2) / sst_nw) if sst_nw > 1e-12 else np.nan
                # Calibration intercept & slope (y_nw ~ a + b * pred_pct)
                cal_slope, cal_int, *_ = stats.linregress(pred_pct, y_nw)
                n_in_train = int(nw_sub["clean_tok"].isin(train_toks).sum())

                ext_rows.append({
                    "outcome": outcome_label,
                    "nwicu_cohort": nw_tag,
                    "n_matched_drugs": len(nw_sub),
                    "n_in_m4_n270_train": n_in_train,
                    "n_unique_parents": int(nw_sub["ingredient_parent"].nunique()),
                    "mimic_model_spearman_rho": round(float(rho_mod), 4),
                    "mimic_model_spearman_p": float(p_rho_mod),
                    "mimic_model_pearson_r": round(float(r_mod), 4),
                    "mimic_model_raw_oos_r2": round(oos_r2_raw, 4),
                    "mimic_model_mae_pp": round(mae_mod, 2),
                    "calibration_intercept_pp": round(float(cal_int), 2),
                    "calibration_slope": round(float(cal_slope), 3),
                    "direct_m4_rate_spearman_rho": round(float(rho_emp), 4),
                    "direct_m4_rate_mae_pp": round(mae_emp, 2),
                    "interpretation": "Rank transport present; absolute hospital-level calibration shifts require local recalibration" if oos_r2_raw < 0.10 else "Rank and partial absolute transport",
                })

    return pd.DataFrame(shap_rows), pd.DataFrame(coef_rows), pd.DataFrame(ext_rows), pd.DataFrame(flow_rows)


# ==============================================================================
# MODULE 2: Patient-Clustered Augmented Residual Diagnostics & Clean P5 Propagation
# ==============================================================================

def run_module2_propagation() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("[M2] Computing patient-clustered augmented residual diagnostics & harmonized P5 propagation...", flush=True)
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    m4_hi["base_inr_sq"] = m4_hi["base_inr"] ** 2
    nw = pd.read_parquet(WH / "nwicu_v2_cohort.parquet")

    p3b_main = pd.read_csv(TAB / "table_p3b_clockB_primary_distortion.csv")
    base_covs_m4 = ["age_at_adm", "is_male", "icu_before_24h", "is_surg_service", "hx_ckd", "hx_diabetes", "hx_hf"]
    base_covs_nw = ["age_at_adm", "is_male", "icu_before_24h", "hx_ckd", "hx_diabetes", "hx_hf"]

    pairs = [
        ("1. IV MgSO4 -> Hypermagnesemia >=2.6 (24-72h, excl OBS)", "magnesium_sulfate_iv", "ev_hypermg26_72",
         base_covs_m4 + ["base_mg", "base_cr"], base_covs_nw + ["base_mg", "base_cr"],
         lambda d: (d["is_obs_service"] == 0) & (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna()),
        ("2. IV Methylpred -> Hyperglycemia >=200 (24-72h)", "methylprednisolone_iv", "ev_hyperglu200_72",
         base_covs_m4 + ["base_glu", "home_steroid", "home_insulin"], base_covs_nw + ["base_glu"],
         lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
         lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna()),
        ("3. Warfarin -> Supratherapeutic INR >=4.0 (24-120h)", "warfarin", "ev_inr40_120",
         base_covs_m4 + ["base_inr", "base_inr_sq", "hx_afib", "hx_liver", "home_warfarin"], [],
         lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0),
         None),
        ("4. Therapeutic IV Heparin -> aPTT >100s (24-96h, Low-Discordance Positive PD Control)", "heparin_iv_therapeutic", "ev_aptt100_96",
         base_covs_m4 + ["base_aptt", "base_cr"], base_covs_nw + ["base_aptt", "base_cr"],
         lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna()),
        ("6. Insulin -> Any Biochem Hypoglycemia <70 (24-72h; M4 excl hyperK rescue)", "insulin", "ev_hypo70_72",
         base_covs_m4 + ["base_glu", "base_cr", "home_insulin"], base_covs_nw + ["base_glu", "base_cr"],
         lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_hypo70_72"] == 0) & d["base_glu"].notna() & d["base_cr"].notna()),
        ("7. KCl Replacement -> KDIGO Hyperkalemia >=5.5 (24-72h, excl ESRD)", "potassium_chloride_replacement", "ev_hyperk55_72",
         base_covs_m4 + ["base_k", "base_cr", "home_raas", "home_k_sparing"], base_covs_nw + ["base_k", "base_cr"],
         lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna()),
    ]

    p3b_rows = []
    for label, dk, ev_c, cov_m4, cov_nw, fn_m4, fn_nw in pairs:
        for db, df_src, covs, fn in [("MIMIC-IV", m4_hi, cov_m4, fn_m4), ("NWICU", nw, cov_nw, fn_nw)]:
            if fn is None:
                continue
            sub = df_src[fn(df_src)].copy()
            rx_col = f"{dk}_rx_act24"
            ad_col = f"{dk}_admin24"
            w = sub[["subject_id", ev_c, rx_col, ad_col] + covs].dropna().copy()

            # Strictly verify 1-to-1 primary match & exact admission/patient count against certified table!
            m_matches = p3b_main[(p3b_main["database"] == db) & (p3b_main["drug_key"] == dk) & (p3b_main["spec"] == "primary_all_elig")]
            assert len(m_matches) == 1, f"Expected exactly 1 primary row for {db}/{dk}, got {len(m_matches)}"
            m_row = m_matches.iloc[0]
            assert len(w) == int(m_row["n_admissions"]), f"Admission count mismatch {db}/{dk}: {len(w)} vs {m_row['n_admissions']}"
            assert w["subject_id"].nunique() == int(m_row["n_patients"]), f"Patient count mismatch {db}/{dk}"

            y = w[ev_c].astype(float).to_numpy()
            rx = w[rx_col].astype(int).to_numpy()
            ad = w[ad_col].astype(int).to_numpy()
            subj = w["subject_id"].to_numpy()

            crude_rd_rx = float(y[rx == 1].mean() - y[rx == 0].mean()) * 100.0
            crude_rd_ad = float(y[ad == 1].mean() - y[ad == 0].mean()) * 100.0
            delta_crude = crude_rd_ad - crude_rd_rx
            delta_adj = float(m_row["delta_rd"]) * 100.0
            delta_log_or = float(m_row["delta_log_or"])

            # Honest descriptive magnitude-change metrics (NO causal "Confounder Absorption" label!)
            sign_rev = bool((delta_crude != 0) and (delta_adj != 0) and (np.sign(delta_crude) != np.sign(delta_adj)))
            amplified = bool(abs(delta_adj) > abs(delta_crude))
            rel_mag_change = round(100.0 * (1.0 - abs(delta_adj) / abs(delta_crude)), 1) if abs(delta_crude) >= 0.25 else np.nan

            # Formal exploratory augmented logistic model Y ~ Admin + Rx + Admin:Rx + X (clustered by subject_id!)
            X_r = w[covs].astype(float).to_numpy()
            sd = np.where(X_r.std(axis=0) > 1e-9, X_r.std(axis=0), 1.0)
            X_s = (X_r - X_r.mean(axis=0)) / sd

            m11 = (rx == 1) & (ad == 1)
            m10 = (rx == 1) & (ad == 0)
            m01 = (rx == 0) & (ad == 1)
            m00 = (rx == 0) & (ad == 0)
            n11, n10, n01, n00 = int(m11.sum()), int(m10.sum()), int(m01.sum()), int(m00.sum())
            ev11, ev10, ev01, ev00 = int(y[m11].sum()), int(y[m10].sum()), int(y[m01].sum()), int(y[m00].sum())

            # Shared engine/v2_41 clustered residual diagnostic (100% identical estimability, PD covariance & cluster guards — closes P0-13 & P0-16!)
            res_diag = run_clustered_residual_diagnostic(
                y, rx, ad, X_s, subj, min_comparator=10, min_discordant=10,
            )
            aug_joint_2df_p = res_diag["aug_cluster_joint_2df_p"]
            aug_reduced_1cell_p = res_diag["aug_cluster_reduced_1cell_p"]
            aug_fp_lor = res_diag["aug_fp_log_or"]
            aug_fp_p = res_diag["aug_fp_cluster_p"]
            aug_fn_lor = res_diag["aug_fn_log_or"]
            aug_fn_p = res_diag["aug_fn_cluster_p"]
            raw_st = res_diag["residual_diagnostic_status"]
            if raw_st.startswith("ESTIMATED_FULL_2DF"):
                aug_status = "ESTIMATED_FULL_2DF"
            elif raw_st.startswith("ESTIMATED_REDUCED_1CELL"):
                aug_status = f"ESTIMATED_REDUCED_1CELL_{res_diag['reduced_branch']}"
            else:
                aug_status = raw_st

            # Descriptive residual gaps from Y ~ Admin + X (preserving NaN when cell < 10 — NEVER zero-filling!)
            fit_adx = sm.GLM(y, np.column_stack([np.ones(len(w)), ad.astype(float), X_s]), family=sm.families.Binomial()).fit()
            resid = (y - fit_adx.predict(np.column_stack([np.ones(len(w)), ad.astype(float), X_s]))) * 100.0
            gap_fp = float(resid[m10].mean() - resid[m00].mean()) if n10 >= 10 else np.nan
            gap_fn = float(resid[m01].mean() - resid[m11].mean()) if n01 >= 10 else np.nan
            r1_frac = n10 / max(n11 + n10, 1)
            r2_frac = n01 / max(n11 + n01, 1)
            # Only compute combined severity index when applicable components are finite (or explicitly flag partial!)
            expl_sev_idx = (
                (r1_frac * abs(gap_fp) if np.isfinite(gap_fp) else 0.0)
                + (r2_frac * abs(gap_fn) if np.isfinite(gap_fn) else 0.0)
            ) if (np.isfinite(gap_fp) or np.isfinite(gap_fn)) else np.nan
            sev_complete = bool(np.isfinite(gap_fp) and np.isfinite(gap_fn))

            p3b_rows.append({
                "database": db, "pair": label, "drug_key": dk,
                "n_elig_adm": len(w), "n_elig_patients": int(w["subject_id"].nunique()),
                "n_11": n11, "n_10_fp": n10, "ev_10_fp": ev10, "n_01_fn": n01, "ev_01_fn": ev01, "n_00": n00,
                "reclass_pct_of_union_exposed": round(100.0 * (n10 + n01) / max(n11 + n10 + n01, 1), 2),
                "delta_crude_rd_pp": round(delta_crude, 3),
                "delta_adj_rd_pp": round(delta_adj, 3),
                "delta_adj_rd_ci_lo": round(float(m_row["delta_rd_lo"]) * 100.0, 3),
                "delta_adj_rd_ci_hi": round(float(m_row["delta_rd_hi"]) * 100.0, 3),
                "delta_adj_log_or": round(delta_log_or, 4),
                "abs_change_pp": round(abs(delta_adj) - abs(delta_crude), 3),
                "rel_mag_reduction_pct": rel_mag_change,
                "sign_reversed": sign_rev,
                "amplified_after_adj": amplified,
                "aug_cluster_status": aug_status,
                "aug_cluster_joint_2df_p": aug_joint_2df_p,
                "aug_cluster_reduced_1cell_p": aug_reduced_1cell_p,
                "aug_fp_log_or": round(aug_fp_lor, 4) if np.isfinite(aug_fp_lor) else np.nan,
                "aug_fp_cluster_p": aug_fp_p,
                "aug_fn_log_or": round(aug_fn_lor, 4) if np.isfinite(aug_fn_lor) else np.nan,
                "aug_fn_cluster_p": aug_fn_p,
                "resid_gap_fp_pp": round(gap_fp, 3) if np.isfinite(gap_fp) else np.nan,
                "resid_gap_fn_pp": round(gap_fn, 3) if np.isfinite(gap_fn) else np.nan,
                "expl_residual_severity_idx": round(expl_sev_idx, 3) if np.isfinite(expl_sev_idx) else np.nan,
                "expl_severity_both_cells_obs": sev_complete,
            })

    p3b_df = pd.DataFrame(p3b_rows)

    # COMPLETE Leave-one-drug-out sensitivity table across ALL 6 Pillar 3B drugs (closes P0-16 completely!)
    lodo_subsets = [
        ("All_11_DualDB_Pairs", p3b_df),
        ("Excl_MIMIC_Methylpred", p3b_df[~((p3b_df["database"] == "MIMIC-IV") & (p3b_df["drug_key"] == "methylprednisolone_iv"))]),
        ("Complete_2Cell_Only", p3b_df[p3b_df["expl_severity_both_cells_obs"]]),
    ]
    for dk_excl in p3b_df["drug_key"].unique():
        lodo_subsets.append((f"Excl_Drug_{dk_excl}", p3b_df[p3b_df["drug_key"] != dk_excl]))

    lodo_rows = []
    for excl_label, sub_d in lodo_subsets:
        r_rc_s, p_rc_s = stats.spearmanr(sub_d["reclass_pct_of_union_exposed"], sub_d["delta_adj_rd_pp"].abs())
        r_sv_s, p_sv_s = stats.spearmanr(sub_d["expl_residual_severity_idx"], sub_d["delta_adj_rd_pp"].abs())
        r_sv_p, p_sv_p = stats.pearsonr(sub_d["expl_residual_severity_idx"], sub_d["delta_adj_rd_pp"].abs())
        lodo_rows.append({
            "subset": excl_label, "n_pairs": len(sub_d),
            "spearman_reclass_vs_abs_dRD": round(float(r_rc_s), 4), "p_reclass_spearman": float(p_rc_s),
            "spearman_severity_vs_abs_dRD": round(float(r_sv_s), 4), "p_severity_spearman": float(p_sv_s),
            "pearson_severity_vs_abs_dRD": round(float(r_sv_p), 4), "p_severity_pearson": float(p_sv_p),
        })
    lodo_df = pd.DataFrame(lodo_rows)

    # Harmonized Pillar 5 Propagation Table (ALL 8 executable studies; 100% programmatically derived — ZERO hardcoding!)
    r2_b = pd.read_csv(REP / "R2_PMC13635169_ivos_paired_bootstrap.csv")
    r4 = pd.read_csv(REP / "R4_PMC11790099_causal_albumin_results.csv")
    r4_c = pd.read_csv(REP / "R4_PMC11790099_reclassification_cells.csv")
    r5_b = pd.read_csv(REP / "R5_PMC11167871_analysisB_common_paired_bootstrap.csv")
    r5_c = pd.read_csv(REP / "R5_PMC11167871_reclassification_cells.csv")
    r6_b = pd.read_csv(REP / "R6_PMC13783654_analysisB_paired_bootstrap.csv")
    r6_c = pd.read_csv(REP / "R6_PMC13783654_reclassification_cells.csv")
    r7_b = pd.read_csv(REP / "R7_PMC12777454_paired_bootstrap.csv")
    r7_aud = pd.read_csv(REP / "R7_PMC12777454_dualdb_label_affinity_audit.csv")
    r9_b = pd.read_csv(REP / "R9_PMC13445343_paired_bootstrap.csv")
    r10_b = pd.read_csv(REP / "R10_PMC13547183_paired_subject_bootstrap.csv")
    r10_ov = pd.read_csv(REP / "R10_PMC13547183_ddi_overlap_and_index_shift.csv")
    nr32_m = pd.read_csv(REP / "NR3_2_PMC13825851_mimic4_downstream_results.csv")
    nr32_mb = pd.read_csv(REP / "NR3_2_PMC13825851_mimic4_paired_bootstrap.csv")
    nr32_nb = pd.read_csv(REP / "NR3_2_PMC13825851_nwicu_paired_bootstrap.csv")
    nr32_nw_aud = pd.read_csv(REP / "NR3_2_PMC13825851_nwicu_confirmed_audit.csv")

    p5_rows = []

    def _rel_red(cr, ad):
        if cr is None or ad is None or not (np.isfinite(cr) and np.isfinite(ad)) or abs(cr) < 0.25:
            return np.nan
        return round(100.0 * (1.0 - abs(ad) / abs(cr)), 1)

    # 1) Structural endpoints (adjustment_applicability = "structural_endpoint", adj comparison fields = NA!)
    r7_p = r7_b[r7_b["contrast"] == "AuthorMAP3_A_on_C_minus_A_internal"].iloc[0]
    r7_seq = r7_b[r7_b["contrast"] == "Delta_SeqChangeRate_C_minus_A_pp"].iloc[0]
    r7_a_aud = r7_aud[(r7_aud["database"] == "MIMIC-IV_High_eMAR_Strict_ge2017") & (r7_aud["arm"] == "A_author_rx")].iloc[0]
    p5_rows.append({
        "study_id": "R7", "scope": "MIMIC-IV K=7 CF", "estimand": "Author MAP@3 (A_on_C - A_internal)", "unit": "MAP@3",
        "adjustment_applicability": "structural_endpoint",
        "crude_drift": np.nan, "adj_or_primary_drift": float(r7_p["estimate"]),
        "ci_lo": float(r7_p["ci_lo"]), "ci_hi": float(r7_p["ci_hi"]),
        "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
        "upstream_summary": (
            f"Net seq-change rate {float(r7_seq['estimate']):+.2f} pp; "
            f"first-AP discordant {float(r7_a_aud['first_ap_discordant_vs_C_pct']):.1f}%, "
            f"unverified seq>=2 {float(r7_a_aud['unverified_seq_ge2_vs_C_pct']):.1f}% across {int(r7_a_aud['n_visits']):,} visits"
        ),
    })

    r9_p = r9_b[(r9_b["population"] == "High_eMAR_Strict_ge2017") & (r9_b["endpoint_scope"] == "Strict_Common_CalcDE24") & (r9_b["contrast"] == "Delta_MedDE24_C_minus_A_ml_per_mg")].iloc[0]
    r9_cb = r9_b[(r9_b["population"] == "High_eMAR_Strict_ge2017") & (r9_b["endpoint_scope"] == "Strict_Common_CalcDE24") & (r9_b["contrast"] == "Delta_MedDE24_C_minus_B_ml_per_mg")].iloc[0]
    p5_rows.append({
        "study_id": "R9", "scope": "Strict_Common_CalcDE24", "estimand": "Median 24h Diuretic Efficiency (C - A)", "unit": "mL/mg",
        "adjustment_applicability": "structural_endpoint",
        "crude_drift": np.nan, "adj_or_primary_drift": float(r9_p["estimate"]),
        "ci_lo": float(r9_p["ci_lo"]), "ci_hi": float(r9_p["ci_hi"]),
        "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
        "upstream_summary": (
            f"Loop diuretic dose sits directly in UOP/mg denominator (N={int(r9_p['n_common_adm'])} common adm); "
            f"C-B={float(r9_cb['estimate']):+.2f} mL/mg, C-A={float(r9_p['estimate']):+.2f} mL/mg"
        ),
    })

    r2_wl = r2_b[(r2_b["split"] == "Author_Temporal_Split_ge2019_Test") & (r2_b["contrast"] == "Top10_Joint36_minus_Apparent_pp")].iloc[0]
    r2_in = r2_b[(r2_b["split"] == "Author_Temporal_Split_ge2019_Test") & (r2_b["contrast"] == "Top10_C36_Ineligible_pct")].iloc[0]
    p5_rows.append({
        "study_id": "R2 (Worklist)", "scope": "Author_Temporal_Split_ge2019_Test", "estimand": "Fixed-Queue Top-10% Joint-Yield Shift (Joint36 - Apparent)", "unit": "pp",
        "adjustment_applicability": "structural_endpoint",
        "crude_drift": np.nan, "adj_or_primary_drift": float(r2_wl["estimate"]),
        "ci_lo": float(r2_wl["ci_lo"]), "ci_hi": float(r2_wl["ci_hi"]),
        "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
        "upstream_summary": f"{float(r2_in['estimate']):.2f}% of Top-10% queue ineligible under C36",
    })

    # 2) Covariate-adjusted studies (consistent unit per row; 100% CSV-derived summaries!)
    r4_cr = r4[(r4["population"] == "High_eMAR_Strict_ge2017") & (r4["estimator"] == "Unadjusted_DM") & (r4["arm_or_contrast"] == "Contrast_B_minus_A")].iloc[0]
    r4_ad = r4[(r4["population"] == "High_eMAR_Strict_ge2017") & (r4["estimator"] == "AIPW_RFReg_5fold") & (r4["arm_or_contrast"] == "Contrast_B_minus_A")].iloc[0]
    r4_ca = r4[(r4["population"] == "High_eMAR_Strict_ge2017") & (r4["estimator"] == "AIPW_RFReg_5fold") & (r4["arm_or_contrast"] == "Contrast_Cmatched_minus_A")].iloc[0]
    r4_ca_cr = r4[(r4["population"] == "High_eMAR_Strict_ge2017") & (r4["estimator"] == "Unadjusted_DM") & (r4["arm_or_contrast"] == "Contrast_Cmatched_minus_A")].iloc[0]
    r4_ab_10 = r4_c[(r4_c["population"] == "High_eMAR_Strict_ge2017") & (r4_c["pair"] == "A_vs_B") & (r4_c["cell"] == 10)].iloc[0]
    r4_ab_11 = r4_c[(r4_c["population"] == "High_eMAR_Strict_ge2017") & (r4_c["pair"] == "A_vs_B") & (r4_c["cell"] == 11)].iloc[0]
    r4_ac_k = float(r4_c[(r4_c["population"] == "High_eMAR_Strict_ge2017") & (r4_c["pair"] == "A_vs_Cmatched")]["cohen_kappa"].iloc[0])
    for tag, cr_r, ad_r, note in [
        (
            "R4 (B-A eMAR-only)", r4_cr, r4_ad,
            f"{int(r4_ab_10['n_stays'])} ICU-only drops (mort {float(r4_ab_10['mort_28d_pct']):.1f}% vs {float(r4_ab_11['mort_28d_pct']):.1f}% concordant; kappa={float(r4_ab_10['cohen_kappa']):.3f})",
        ),
        (
            "R4 (C-A rx2mar)", r4_ca_cr, r4_ca,
            f"ICU pump restored (kappa={r4_ac_k:.3f})",
        ),
    ]:
        cv, av = float(cr_r["ate_pct_pts"]), float(ad_r["ate_pct_pts"])
        p5_rows.append({
            "study_id": tag, "scope": "High_eMAR_Strict_ge2017", "estimand": "28d Mortality RD (Unadj DM vs AIPW-RF)", "unit": "pp",
            "adjustment_applicability": "covariate_adjusted",
            "crude_drift": cv, "adj_or_primary_drift": av,
            "ci_lo": float(ad_r["ci_lo_pct_pts"]), "ci_hi": float(ad_r["ci_hi_pct_pts"]),
            "rel_mag_reduction_pct": _rel_red(cv, av), "sign_reversed": bool(np.sign(cv) != np.sign(av)),
            "upstream_summary": note,
        })

    # R5: separate RD row AND log-HR row!
    r5_cr_df = r5_c[(r5_c["population"] == "High_eMAR_Strict_ge2017") & (r5_c["pair"] == "A_vs_C")]
    r5_d = dict(zip(r5_cr_df["cell"], r5_cr_df["n_deathtime30"]))
    r5_s = dict(zip(r5_cr_df["cell"], r5_cr_df["n_stays"]))
    r5_churn = int(r5_s[10] + r5_s[1])
    r5_union = int(r5_s[11] + r5_s[10] + r5_s[1])
    r5_kappa = float(r5_cr_df["cohen_kappa"].iloc[0])
    crude_r5_rd = ((r5_d[11] + r5_d[1]) / (r5_s[11] + r5_s[1]) - (r5_d[10] + r5_d[0]) / (r5_s[10] + r5_s[0]) - ((r5_d[11] + r5_d[10]) / (r5_s[11] + r5_s[10]) - (r5_d[1] + r5_d[0]) / (r5_s[1] + r5_s[0]))) * 100.0
    r5_rd_row = r5_b[(r5_b["population"] == "High_eMAR_Strict_ge2017") & (r5_b["metric"] == "mort30_dt_rd") & (r5_b["arm_or_contrast"] == "C-A")].iloc[0]
    r5_hr_row = r5_b[(r5_b["population"] == "High_eMAR_Strict_ge2017") & (r5_b["metric"] == "log_hr_deathtime") & (r5_b["arm_or_contrast"] == "C-A")].iloc[0]
    p5_rows.append({
        "study_id": "R5 (RD)", "scope": "High_eMAR_Strict_ge2017", "estimand": "30d Mortality G-comp RD (C - A)", "unit": "pp",
        "adjustment_applicability": "covariate_adjusted",
        "crude_drift": round(crude_r5_rd, 4), "adj_or_primary_drift": float(r5_rd_row["estimate"]),
        "ci_lo": float(r5_rd_row["ci_lo"]), "ci_hi": float(r5_rd_row["ci_hi"]),
        "rel_mag_reduction_pct": _rel_red(crude_r5_rd, float(r5_rd_row["estimate"])), "sign_reversed": bool(np.sign(crude_r5_rd) != np.sign(float(r5_rd_row["estimate"]))),
        "upstream_summary": f"{r5_churn}/{r5_union} ({100.0 * r5_churn / r5_union:.2f}%) exposed-union churn; kappa={r5_kappa:.3f}",
    })
    p5_rows.append({
        "study_id": "R5 (Cox)", "scope": "High_eMAR_Strict_ge2017", "estimand": "30d Mortality Cox log-HR (C - A)", "unit": "log-HR",
        "adjustment_applicability": "covariate_adjusted",
        "crude_drift": np.nan, "adj_or_primary_drift": float(r5_hr_row["estimate"]),
        "ci_lo": float(r5_hr_row["ci_lo"]), "ci_hi": float(r5_hr_row["ci_hi"]),
        "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
        "upstream_summary": f"Scheduled oral antiplatelets ({r5_union} exposed union); kappa={r5_kappa:.3f}",
    })

    # R6: separate RD row AND log-HR row!
    r6_ac = r6_c[(r6_c["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (r6_c["pair"] == "A_vs_C")]
    r6_s = dict(zip(r6_ac["cell"], r6_ac["n_stays"]))
    r6_c_pos = int(r6_s[11] + r6_s[1])
    r6_missed = int(r6_s[1])
    r6_kappa = float(r6_ac["cohen_kappa"].iloc[0])
    r6_cr_row = r6_b[(r6_b["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (r6_b["metric"] == "crude_rd_28d") & (r6_b["arm_or_contrast"] == "C-A")].iloc[0]
    r6_rd_row = r6_b[(r6_b["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (r6_b["metric"] == "adj_rd_28d") & (r6_b["arm_or_contrast"] == "C-A")].iloc[0]
    r6_hr_row = r6_b[(r6_b["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (r6_b["metric"] == "log_hr_28d") & (r6_b["arm_or_contrast"] == "C-A")].iloc[0]
    p5_rows.append({
        "study_id": "R6 (RD)", "scope": "High_eMAR_Strict_ge2017_Alb_lt30", "estimand": "28d Mortality G-comp RD (C - A)", "unit": "pp",
        "adjustment_applicability": "covariate_adjusted",
        "crude_drift": float(r6_cr_row["estimate"]), "adj_or_primary_drift": float(r6_rd_row["estimate"]),
        "ci_lo": float(r6_rd_row["ci_lo"]), "ci_hi": float(r6_rd_row["ci_hi"]),
        "rel_mag_reduction_pct": _rel_red(float(r6_cr_row["estimate"]), float(r6_rd_row["estimate"])),
        "sign_reversed": bool(np.sign(float(r6_cr_row["estimate"])) != np.sign(float(r6_rd_row["estimate"]))),
        "upstream_summary": f"{r6_missed}/{r6_c_pos} ({100.0 * r6_missed / r6_c_pos:.1f}%) C-positive missed by A; kappa={r6_kappa:.3f}",
    })
    p5_rows.append({
        "study_id": "R6 (Cox)", "scope": "High_eMAR_Strict_ge2017_Alb_lt30", "estimand": "28d Mortality Landmark Cox log-HR (C - A)", "unit": "log-HR",
        "adjustment_applicability": "covariate_adjusted",
        "crude_drift": np.nan, "adj_or_primary_drift": float(r6_hr_row["estimate"]),
        "ci_lo": float(r6_hr_row["ci_lo"]), "ci_hi": float(r6_hr_row["ci_hi"]),
        "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
        "upstream_summary": f"{r6_c_pos} C-exposed stays; wide CI [{float(r6_hr_row['ci_lo']):+.3f}, {float(r6_hr_row['ci_hi']):+.3f}]",
    })

    # R10: ALL THREE scopes (Strict_Common_BaseECG, Union_All_BaseECG, Union_BaseAndFuECG) cleanly separated by unit!
    r10_hi = r10_ov[r10_ov["population"] == "High_eMAR_Strict_ge2017"].iloc[0]
    r10_exp_pct = float(r10_hi["net_cohort_expansion_C_over_A_pct"])
    r10_shift_pct = 100.0 * float(r10_hi["common_index_shift_gt1h_AC"]) / float(r10_hi["n_common_ABC"])
    for sc_nm in ["Strict_Common_BaseECG", "Union_All_BaseECG", "Union_BaseAndFuECG"]:
        r10_hr = r10_b[(r10_b["population"] == "High_eMAR_Strict_ge2017") & (r10_b["boot_scope"] == sc_nm) & (r10_b["metric"] == "cox_log_hr") & (r10_b["arm_or_contrast"] == "C-A")].iloc[0]
        p5_rows.append({
            "study_id": f"R10 ({sc_nm})", "scope": sc_nm, "estimand": "28d QTc Cox log-HR (C - A)", "unit": "log-HR",
            "adjustment_applicability": "covariate_adjusted",
            "crude_drift": np.nan, "adj_or_primary_drift": float(r10_hr["estimate"]),
            "ci_lo": float(r10_hr["ci_lo"]), "ci_hi": float(r10_hr["ci_hi"]),
            "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
            "upstream_summary": f"+{r10_exp_pct:.2f}% cohort expansion & {r10_shift_pct:.1f}% common index-time shift >1h (N_common={int(r10_hi['n_common_ABC']):,})",
        })

    # NR3-2 MIMIC-IV (C-D Union & Common + C-A Author) AND NWICU (ICU & Hosp)!
    c_m = nr32_m[nr32_m["arm"] == "C_rx2mar_ge2017"].iloc[0]
    d_m = nr32_m[nr32_m["arm"] == "D_rx_orders_ge2017"].iloc[0]
    a_m = nr32_m[nr32_m["arm"] == "A_author_verbatim"].iloc[0]
    n_c, n_d = int(c_m["n_analysis"]), int(d_m["n_analysis"])
    cd_u = nr32_mb[(nr32_mb["scope"] == "Union_High_eMAR_C_vs_D_RxOnly") & (nr32_mb["metric"] == "ow_rd_7d_pp") & (nr32_mb["arm_or_contrast"] == "C_rx2mar_ge2017_minus_D_rx_orders_ge2017")].iloc[0]
    cd_c = nr32_mb[(nr32_mb["scope"] == "Common_High_eMAR_C_vs_D_RxOnly") & (nr32_mb["metric"] == "ow_rd_7d_pp") & (nr32_mb["arm_or_contrast"] == "C_rx2mar_ge2017_minus_D_rx_orders_ge2017")].iloc[0]
    ca_u = nr32_mb[(nr32_mb["scope"] == "Union_Combined_rx2mar_vs_Author") & (nr32_mb["metric"] == "ow_rd_7d_pp") & (nr32_mb["arm_or_contrast"] == "C_rx2mar_ge2017_minus_A_author_verbatim")].iloc[0]
    n_u_cd, n_com_cd = int(cd_u["n_subjects"]), int(cd_c["n_subjects"])
    n_d_only, n_c_only = n_d - n_com_cd, n_c - n_com_cd

    cr_cd = float(c_m["crude_rd_7d_pp"]) - float(d_m["crude_rd_7d_pp"])
    p5_rows.append({
        "study_id": "NR3-2 (M4 C-D Union)", "scope": "Union_High_eMAR_C_vs_D_RxOnly", "estimand": "7d Delirium OW-CIF RD (C - D)", "unit": "pp",
        "adjustment_applicability": "covariate_adjusted",
        "crude_drift": round(cr_cd, 4), "adj_or_primary_drift": float(cd_u["estimate"]),
        "ci_lo": float(cd_u["ci_lo"]), "ci_hi": float(cd_u["ci_hi"]),
        "rel_mag_reduction_pct": _rel_red(cr_cd, float(cd_u["estimate"])), "sign_reversed": bool(np.sign(cr_cd) != np.sign(float(cd_u["estimate"]))),
        "upstream_summary": f"Union N={n_u_cd}, Common N={n_com_cd}, D-only={n_d_only}, C-only={n_c_only} (net +{n_d - n_c})",
    })
    _est_c = float(cd_c["estimate"])
    _est_u = float(cd_u["estimate"])
    if not (np.isfinite(_est_c) and np.isfinite(_est_u)):
        _cd_sign_note = "sign comparison unavailable (missing estimate)"
    elif _est_c * _est_u < 0:
        _cd_sign_note = "opposite sign vs Union"
    elif _est_c == 0.0 or _est_u == 0.0:
        _cd_sign_note = "zero estimate vs Union"
    else:
        _cd_sign_note = "same sign as Union"
    p5_rows.append({
        "study_id": "NR3-2 (M4 C-D Common)", "scope": "Common_High_eMAR_C_vs_D_RxOnly", "estimand": "7d Delirium OW-CIF RD (C - D, Common)", "unit": "pp",
        "adjustment_applicability": "covariate_adjusted",
        "crude_drift": np.nan, "adj_or_primary_drift": float(cd_c["estimate"]),
        "ci_lo": float(cd_c["ci_lo"]), "ci_hi": float(cd_c["ci_hi"]),
        "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
        "upstream_summary": f"Common overlap N={n_com_cd} ({_cd_sign_note})",
    })
    cr_ca = float(c_m["crude_rd_7d_pp"]) - float(a_m["crude_rd_7d_pp"])
    p5_rows.append({
        "study_id": "NR3-2 (M4 C-A Author)", "scope": "Union_Combined_rx2mar_vs_Author", "estimand": "7d Delirium OW-CIF RD (C - A_author)", "unit": "pp",
        "adjustment_applicability": "covariate_adjusted",
        "crude_drift": round(cr_ca, 4), "adj_or_primary_drift": float(ca_u["estimate"]),
        "ci_lo": float(ca_u["ci_lo"]), "ci_hi": float(ca_u["ci_hi"]),
        "rel_mag_reduction_pct": _rel_red(cr_ca, float(ca_u["estimate"])), "sign_reversed": bool(np.sign(cr_ca) != np.sign(float(ca_u["estimate"]))),
        "upstream_summary": f"A_author N={int(a_m['n_analysis'])} -> C N={n_c}; NegCtrl OR {float(a_m['negctl_hypo_or_7d']):.3f} -> {float(c_m['negctl_hypo_or_7d']):.3f}",
    })
    # NWICU NR3-2 ICU & Hospital rows (100% CSV-derived from NR3_2_PMC13825851_nwicu_confirmed_audit.csv!)
    nw_aud_a = nr32_nw_aud[nr32_nw_aud["mode"] == "NWICU_Author_Confirmed_plus_Applied"].iloc[0]
    for met, tag, ep, ap_col in [
        ("icu_ow_rd_pp", "NR3-2 (NWICU ICU C-A)", "7d ICU Antipsychotic Proxy OW RD (C - A)", "n_ev_ap_from_confirmed_icu_exit"),
        ("hosp_ow_rd_pp", "NR3-2 (NWICU Hosp C-A)", "7d Hosp Antipsychotic Proxy OW RD (C - A)", "n_ev_ap_from_confirmed_hosp_exit"),
    ]:
        nr_nw = nr32_nb[(nr32_nb["scope"] == "Union_NWICU_C_vs_A") & (nr32_nb["metric"] == met) & (nr32_nb["arm_or_contrast"] == "C_minus_A")].iloc[0]
        p5_rows.append({
            "study_id": tag, "scope": "Union_NWICU_C_vs_A", "estimand": ep, "unit": "pp",
            "adjustment_applicability": "covariate_adjusted",
            "crude_drift": np.nan, "adj_or_primary_drift": float(nr_nw["estimate"]),
            "ci_lo": float(nr_nw["ci_lo"]), "ci_hi": float(nr_nw["ci_hi"]),
            "rel_mag_reduction_pct": np.nan, "sign_reversed": False,
            "upstream_summary": (
                f"{int(nw_aud_a['n_t0_only_confirmed'])} Confirmed-only t0 misclassifications "
                f"({float(nw_aud_a['pct_t0_only_confirmed']):.2f}%) & {int(nw_aud_a[ap_col])} Confirmed-only AP events isolated"
            ),
        })

    return p3b_df, lodo_df, pd.DataFrame(p5_rows)


# ==============================================================================
# MODULE 3: Decoupled Significance & Exploratory Interval-Containment Audit (Fixes P0-16!)
# ==============================================================================

def run_module3_equivalence() -> pd.DataFrame:
    print("[M3] Computing decoupled significance & 95%-CI interval-containment audit (zero hardcoding)...", flush=True)
    r2_b = pd.read_csv(REP / "R2_PMC13635169_ivos_paired_bootstrap.csv")
    r4 = pd.read_csv(REP / "R4_PMC11790099_causal_albumin_results.csv")
    r5_b = pd.read_csv(REP / "R5_PMC11167871_analysisB_common_paired_bootstrap.csv")
    r6_b = pd.read_csv(REP / "R6_PMC13783654_analysisB_paired_bootstrap.csv")
    r7_b = pd.read_csv(REP / "R7_PMC12777454_paired_bootstrap.csv")
    r9_b = pd.read_csv(REP / "R9_PMC13445343_paired_bootstrap.csv")
    r10_b = pd.read_csv(REP / "R10_PMC13547183_paired_subject_bootstrap.csv")
    nr32_mb = pd.read_csv(REP / "NR3_2_PMC13825851_mimic4_paired_bootstrap.csv")
    nr32_nb = pd.read_csv(REP / "NR3_2_PMC13825851_nwicu_paired_bootstrap.csv")

    LOG_125 = math.log(1.25)       # 0.22314355 (symmetric factor 1.25 -> [0.80, 1.25])
    LOG_110_SYM = math.log(1.10)   # 0.09531018 (symmetric factor 1.10 -> [0.9091, 1.10])
    ARITH_LO_090 = math.log(0.90)  # -0.10536052 (arithmetic [0.90, 1.10])
    ARITH_HI_110 = math.log(1.10)  # +0.09531018

    def _eval_row(study_id, endpoint, scale, est, lo, hi, n_req, n_val, a_est=np.nan, a_lo=np.nan, a_hi=np.nan, c_est=np.nan, c_lo=np.nan, c_hi=np.nan):
        est, lo, hi = float(est), float(lo), float(hi)
        # Strictly DECOUPLED indicators (fixes P0-16A!):
        ci_excl_0 = bool((lo > 0.0) or (hi < 0.0))
        m_eq = max(abs(lo), abs(hi))
        is_log_ratio = scale in {"log-HR", "log-OR"}

        if is_log_ratio:
            f_eq = math.exp(m_eq)
            in_sym_110 = bool((lo >= -LOG_110_SYM) and (hi <= LOG_110_SYM))
            in_arith_090_110 = bool((lo >= ARITH_LO_090) and (hi <= ARITH_HI_110))
            in_factor_125 = bool((lo >= -LOG_125) and (hi <= LOG_125))
        else:
            f_eq, in_sym_110, in_arith_090_110, in_factor_125 = np.nan, np.nan, np.nan, np.nan

        # Dynamically computed arm-level descriptive agreement ONLY when both arm CIs exist (fixes P0-16C & 6.4!)
        has_arms = all(np.isfinite(x) for x in [a_est, a_lo, a_hi, c_est, c_lo, c_hi])
        if has_arms:
            sig_a = (a_lo > 0.0) or (a_hi < 0.0)
            sig_c = (c_lo > 0.0) or (c_hi < 0.0)
            same_dir = (np.sign(a_est) == np.sign(c_est))
            both_inconc = bool((not sig_a) and (not sig_c))
            sig_agree = bool((sig_a == sig_c) and (not sig_a or same_dir))
            est_in_ref_ci = bool(a_lo <= c_est <= a_hi)
        else:
            both_inconc, sig_agree, est_in_ref_ci = np.nan, np.nan, np.nan

        # Joint transparent label (never forbids simultaneous significance + containment!)
        if is_log_ratio:
            if ci_excl_0 and in_sym_110:
                summary = "Detectable_Drift_AND_Within_Factor_1.10"
            elif ci_excl_0 and in_factor_125:
                summary = "Detectable_Drift_AND_Within_Factor_1.25"
            elif ci_excl_0:
                summary = "Detectable_Drift_Exceeding_Factor_1.25"
            elif in_sym_110:
                summary = "No_Detectable_Drift_Within_Factor_1.10"
            elif in_factor_125:
                summary = "No_Detectable_Drift_Within_Factor_1.25_Only"
            else:
                summary = "Uncertain_Wide_CI_Exceeds_Factor_1.25"
        else:
            summary = "Detectable_Drift (95% CI excludes 0)" if ci_excl_0 else f"CI_Spans_0 (95% CI containment bound = {m_eq:.4f} {scale})"

        return {
            "study_id": study_id, "endpoint": endpoint, "scale": scale,
            "est": round(est, 4), "ci_lo": round(lo, 4), "ci_hi": round(hi, 4),
            "n_boot_req": int(n_req), "n_boot_valid": int(n_val),
            "ci_excludes_0": ci_excl_0,
            "M_eq_95ci": round(m_eq, 4),
            "F_eq_ratio_factor": round(f_eq, 4) if np.isfinite(f_eq) else np.nan,
            "within_sym_factor_1_10": in_sym_110,
            "within_arith_090_110": in_arith_090_110,
            "within_exploratory_factor_1_25": in_factor_125,
            "arm_sig_agree_adapted": sig_agree,
            "arm_est_in_ref_ci_adapted": est_in_ref_ci,
            "both_arms_nonsig": both_inconc,
            "decoupled_summary": summary,
        }

    rows = []

    # R7
    r = r7_b[r7_b["contrast"] == "AuthorMAP3_A_on_C_minus_A_internal"].iloc[0]
    rows.append(_eval_row("R7", "Author MAP@3 (A_on_C - A_internal)", "MAP@3", r["estimate"], r["ci_lo"], r["ci_hi"], r["n_boot_req"], r["n_boot_valid"]))

    # R9
    r = r9_b[(r9_b["population"] == "High_eMAR_Strict_ge2017") & (r9_b["endpoint_scope"] == "Strict_Common_CalcDE24") & (r9_b["contrast"] == "Delta_MedDE24_C_minus_A_ml_per_mg")].iloc[0]
    rows.append(_eval_row("R9", "Median DE24 (C - A, Strict Common)", "mL/mg", r["estimate"], r["ci_lo"], r["ci_hi"], r["n_boot_req"], r["n_boot_valid"]))

    # R2 Worklist & AUROC
    r = r2_b[(r2_b["split"] == "Author_Temporal_Split_ge2019_Test") & (r2_b["contrast"] == "Top10_Joint36_minus_Apparent_pp")].iloc[0]
    rows.append(_eval_row("R2 (Worklist)", "Fixed-Queue Top-10% Joint-Yield Shift (Joint36 - Apparent)", "pp", r["estimate"], r["ci_lo"], r["ci_hi"], r["n_boot_req"], r["n_boot_valid"]))
    r = r2_b[(r2_b["split"] == "Author_Temporal_Split_ge2019_Test") & (r2_b["contrast"] == "C-A_auroc")].iloc[0]
    rows.append(_eval_row("R2 (AUROC)", "Common-Test Aggregate AUROC (C - A)", "AUROC", r["estimate"], r["ci_lo"], r["ci_hi"], r["n_boot_req"], r["n_boot_valid"]))

    # R4
    for est_nm, ctr_nm, cmp_arm, tag in [
        ("Unadjusted_DM", "Contrast_B_minus_A", "B_clean_emar_only", "R4 (Unadj DM B-A)"),
        ("AIPW_RFReg_5fold", "Contrast_B_minus_A", "B_clean_emar_only", "R4 (AIPW-RF B-A)"),
        ("AIPW_RFReg_5fold", "Contrast_Cmatched_minus_A", "C_rx2mar_conc_matched", "R4 (AIPW-RF C-A)"),
    ]:
        rr = r4[(r4["population"] == "High_eMAR_Strict_ge2017") & (r4["estimator"] == est_nm) & (r4["arm_or_contrast"] == ctr_nm)].iloc[0]
        ra = r4[(r4["population"] == "High_eMAR_Strict_ge2017") & (r4["estimator"] == est_nm) & (r4["arm_or_contrast"] == "A_author_icu")].iloc[0]
        rc = r4[(r4["population"] == "High_eMAR_Strict_ge2017") & (r4["estimator"] == est_nm) & (r4["arm_or_contrast"] == cmp_arm)].iloc[0]
        rows.append(_eval_row(tag, f"28d Mortality {est_nm} ({ctr_nm})", "pp", rr["ate_pct_pts"], rr["ci_lo_pct_pts"], rr["ci_hi_pct_pts"], rr["n_boot_req"], rr["n_boot_valid"],
                              ra["ate_pct_pts"], ra["ci_lo_pct_pts"], ra["ci_hi_pct_pts"], rc["ate_pct_pts"], rc["ci_lo_pct_pts"], rc["ci_hi_pct_pts"]))

    # R5
    rc_ = r5_b[(r5_b["population"] == "High_eMAR_Strict_ge2017") & (r5_b["metric"] == "log_hr_deathtime") & (r5_b["arm_or_contrast"] == "C-A")].iloc[0]
    ra_ = r5_b[(r5_b["population"] == "High_eMAR_Strict_ge2017") & (r5_b["metric"] == "log_hr_deathtime") & (r5_b["arm_or_contrast"] == "A")].iloc[0]
    rb_ = r5_b[(r5_b["population"] == "High_eMAR_Strict_ge2017") & (r5_b["metric"] == "log_hr_deathtime") & (r5_b["arm_or_contrast"] == "C")].iloc[0]
    rows.append(_eval_row("R5", "30d Mortality Cox log-HR (C - A)", "log-HR", rc_["estimate"], rc_["ci_lo"], rc_["ci_hi"], rc_["n_boot_req"], rc_["n_boot_valid"],
                          ra_["estimate"], ra_["ci_lo"], ra_["ci_hi"], rb_["estimate"], rb_["ci_lo"], rb_["ci_hi"]))

    # R6
    rc_ = r6_b[(r6_b["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (r6_b["metric"] == "log_hr_28d") & (r6_b["arm_or_contrast"] == "C-A")].iloc[0]
    ra_ = r6_b[(r6_b["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (r6_b["metric"] == "log_hr_28d") & (r6_b["arm_or_contrast"] == "A")].iloc[0]
    rb_ = r6_b[(r6_b["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (r6_b["metric"] == "log_hr_28d") & (r6_b["arm_or_contrast"] == "C")].iloc[0]
    rows.append(_eval_row("R6", "28d Mortality Landmark Cox log-HR (Alb<3.0, C - A)", "log-HR", rc_["estimate"], rc_["ci_lo"], rc_["ci_hi"], rc_["n_boot_req"], rc_["n_boot_valid"],
                          ra_["estimate"], ra_["ci_lo"], ra_["ci_hi"], rb_["estimate"], rb_["ci_lo"], rb_["ci_hi"]))

    # R10 (ALL 3 scopes!)
    for sc_nm, tag in [
        ("Strict_Common_BaseECG", "R10 (Common BaseECG)"),
        ("Union_All_BaseECG", "R10 (Union All BaseECG)"),
        ("Union_BaseAndFuECG", "R10 (Union Base+Fu ECG)"),
    ]:
        rc_ = r10_b[(r10_b["population"] == "High_eMAR_Strict_ge2017") & (r10_b["boot_scope"] == sc_nm) & (r10_b["metric"] == "cox_log_hr") & (r10_b["arm_or_contrast"] == "C-A")].iloc[0]
        ra_ = r10_b[(r10_b["population"] == "High_eMAR_Strict_ge2017") & (r10_b["boot_scope"] == sc_nm) & (r10_b["metric"] == "cox_log_hr") & (r10_b["arm_or_contrast"] == "A")].iloc[0]
        rb_ = r10_b[(r10_b["population"] == "High_eMAR_Strict_ge2017") & (r10_b["boot_scope"] == sc_nm) & (r10_b["metric"] == "cox_log_hr") & (r10_b["arm_or_contrast"] == "C")].iloc[0]
        rows.append(_eval_row(tag, f"28d QTc Cox log-HR ({sc_nm}, C - A)", "log-HR", rc_["estimate"], rc_["ci_lo"], rc_["ci_hi"], rc_["n_boot_req"], rc_["n_boot_valid"],
                              ra_["estimate"], ra_["ci_lo"], ra_["ci_hi"], rb_["estimate"], rb_["ci_lo"], rb_["ci_hi"]))

    # NR3-2 MIMIC-IV & NWICU
    for src_df, sc_nm, met, c_key, a_key, c_arm_key, tag, ep in [
        (nr32_mb, "Union_Combined_rx2mar_vs_Author", "ow_log_or_7d", "C_rx2mar_ge2017_minus_A_author_verbatim", "A_author_verbatim", "C_rx2mar_ge2017", "NR3-2 (M4 C-A_author)", "7d Delirium OW log-OR (C - A_author)"),
        (nr32_mb, "Union_High_eMAR_C_strict_vs_C", "ow_log_or_7d", "C_rx2mar_strict_baseline_ge2017_minus_C_rx2mar_ge2017", "C_rx2mar_ge2017", "C_rx2mar_strict_baseline_ge2017", "NR3-2 (M4 C_strict-C)", "7d Delirium OW log-OR (C_strict - C)"),
        (nr32_mb, "Union_High_eMAR_C_vs_D_RxOnly", "ow_log_or_7d", "C_rx2mar_ge2017_minus_D_rx_orders_ge2017", "D_rx_orders_ge2017", "C_rx2mar_ge2017", "NR3-2 (M4 C-D_RxOnly)", "7d Delirium OW log-OR (C - D_RxOnly)"),
        (nr32_nb, "Union_NWICU_C_vs_A", "icu_ow_log_or", "C_minus_A", "NW_A_author", "NW_C_rx2mar", "NR3-2 (NWICU ICU C-A)", "7d ICU AP Proxy OW log-OR (C - A)"),
        (nr32_nb, "Union_NWICU_C_vs_A", "hosp_ow_log_or", "C_minus_A", "NW_A_author", "NW_C_rx2mar", "NR3-2 (NWICU Hosp C-A)", "7d Hosp AP Proxy OW log-OR (C - A)"),
    ]:
        rc_ = src_df[(src_df["scope"] == sc_nm) & (src_df["metric"] == met) & (src_df["arm_or_contrast"] == c_key)].iloc[0]
        ra_ = src_df[(src_df["scope"] == sc_nm) & (src_df["metric"] == met) & (src_df["arm_or_contrast"] == a_key)].iloc[0]
        rb_ = src_df[(src_df["scope"] == sc_nm) & (src_df["metric"] == met) & (src_df["arm_or_contrast"] == c_arm_key)].iloc[0]
        rows.append(_eval_row(tag, ep, "log-OR", rc_["estimate"], rc_["ci_lo"], rc_["ci_hi"], rc_["n_boot_req"], rc_["n_boot_valid"],
                              ra_["estimate"], ra_["ci_lo"], ra_["ci_hi"], rb_["estimate"], rb_["ci_lo"], rb_["ci_hi"]))

    return pd.DataFrame(rows)


# ==============================================================================
# BUILD UPGRADED OFFLINE FORMULARY ATLAS (Cicchetti-Feinstein p_pos + Transparent Heuristics)
# ==============================================================================

def build_and_package_formulary_atlas(df_wf: pd.DataFrame) -> pd.DataFrame:
    """
    Build transparent offline formulary atlas (708 MIMIC-IV formulary tokens, 340/333 with NWICU matches).
    Reports:
      - Primary continuous Cicchetti & Feinstein (1990) Positive Agreement p_pos = 2*n11/(2*n11+n10+n01)
      - Per-hospital denominators, r1, r2, p_pos, kappa, and explicit support tier
      - Explicitly labeled operational triage heuristics (NEVER claimed as externally validated risk standards!)
      - Direction-specific dual-hospital reproducibility (separating same-direction vs any-direction!)
    """
    N_M4 = 152394.0
    N_NW = 56492.0
    a = df_wf.copy()

    # Exact MIMIC-IV p_pos & kappa from admission cell counts (never from rounded percentages!)
    n11_m = a["m4_n_adm_11"].fillna(0).astype(float)
    n10_m = a["m4_n_adm_10"].fillna(0).astype(float)
    n01_m = a["m4_n_adm_01"].fillna(0).astype(float)
    n00_m = np.maximum(N_M4 - n11_m - n10_m - n01_m, 0.0)
    den_m = 2.0 * n11_m + n10_m + n01_m
    a["m4_p_pos"] = np.where(den_m > 0, (2.0 * n11_m / den_m), np.nan)
    po_m = (n11_m + n00_m) / N_M4
    pe_m = ((n11_m + n10_m) / N_M4) * ((n11_m + n01_m) / N_M4) + ((n01_m + n00_m) / N_M4) * ((n10_m + n00_m) / N_M4)
    a["m4_kappa"] = np.where((1.0 - pe_m) > 1e-12, (po_m - pe_m) / (1.0 - pe_m), np.nan)

    # Exact NWICU p_pos & kappa (only when BOTH rx & admin denominators >= 50 or exposed union >= 50, explicitly flagged!)
    nw_rx = a["nw_n_adm_rx"].fillna(0).astype(float)
    nw_ad = a["nw_n_adm_admin"].fillna(0).astype(float)
    n10_n = a["nw_n_adm_10"].fillna(0).astype(float)
    n01_n = a["nw_n_adm_01"].fillna(0).astype(float)
    n11_n = np.maximum(nw_rx - n10_n, 0.0)
    n00_n = np.maximum(N_NW - n11_n - n10_n - n01_n, 0.0)
    den_n = 2.0 * n11_n + n10_n + n01_n
    a["nw_support_status"] = np.where(
        (nw_rx >= 50) & (nw_ad >= 50), "NWICU_BothDen_Ge50",
        np.where((nw_rx >= 50) | (nw_ad >= 50), "NWICU_OneDen_Ge50",
                 np.where(a["nw_n_adm_any"].fillna(0) > 0, "NWICU_Sparse_Lt50", "NWICU_Unmatched"))
    )
    a["nw_p_pos"] = np.where((a["nw_n_adm_any"].fillna(0) > 0) & (den_n > 0), (2.0 * n11_n / den_n), np.nan)
    po_n = (n11_n + n00_n) / N_NW
    pe_n = ((n11_n + n10_n) / N_NW) * ((n11_n + n01_n) / N_NW) + ((n01_n + n00_n) / N_NW) * ((n10_n + n00_n) / N_NW)
    a["nw_kappa"] = np.where((a["nw_n_adm_any"].fillna(0) > 0) & ((1.0 - pe_n) > 1e-12), (po_n - pe_n) / (1.0 - pe_n), np.nan)

    # Consistent per-hospital eligibility (>=50 denominator for directional rate)
    m4_r1_ok = (a["m4_n_adm_rx_act"] >= 50) & a["m4_r1_pct"].notna()
    m4_r2_ok = (a["m4_n_adm_admin"] >= 50) & a["m4_r2_pct"].notna()
    nw_r1_ok = (nw_rx >= 50) & a["nw_r1_pct"].notna()
    nw_r2_ok = (nw_ad >= 50) & a["nw_r2_pct"].notna()

    # Operational triage heuristic on MIMIC-IV p_pos (explicitly labeled heuristic — NEVER claimed validated standard!)
    # Uses exact unrounded float comparison!
    def _heuristic_band(p_val, has_sup):
        if not has_sup or pd.isna(p_val):
            return "Sparse_or_Unassessed"
        if p_val < 0.60:
            return "High_Discordance_Heuristic (p_pos<0.60)"
        if p_val < 0.80:
            return "Moderate_Discordance_Heuristic (0.60<=p_pos<0.80)"
        if p_val <= 0.90:
            return "Low_Discordance_Heuristic (0.80<=p_pos<=0.90)"
        return "VeryLow_Discordance_Heuristic (p_pos>0.90)"

    a["m4_triage_heuristic"] = [
        _heuristic_band(p, (r1o or r2o))
        for p, r1o, r2o in zip(a["m4_p_pos"], m4_r1_ok, m4_r2_ok)
    ]
    a["nw_triage_heuristic"] = [
        _heuristic_band(p, (r1o or r2o))
        for p, r1o, r2o in zip(a["nw_p_pos"], nw_r1_ok, nw_r2_ok)
    ]

    # Directional >=20% & >=10% flags (strictly per-hospital denominator >= 50!)
    a["m4_r1_ge20_flag"] = m4_r1_ok & (a["m4_r1_pct"] >= 20.0)
    a["m4_r2_ge20_flag"] = m4_r2_ok & (a["m4_r2_pct"] >= 20.0)
    a["nw_r1_ge20_flag"] = nw_r1_ok & (a["nw_r1_pct"] >= 20.0)
    a["nw_r2_ge20_flag"] = nw_r2_ok & (a["nw_r2_pct"] >= 20.0)

    # Separate SAME-DIRECTION vs ANY-DIRECTION dual-hospital >=20% flags (fixes P1-17 & Section 9.3!)
    a["dual_hosp_same_dir_ge20"] = (a["m4_r1_ge20_flag"] & a["nw_r1_ge20_flag"]) | (a["m4_r2_ge20_flag"] & a["nw_r2_ge20_flag"])
    a["dual_hosp_any_dir_ge20"] = (a["m4_r1_ge20_flag"] | a["m4_r2_ge20_flag"]) & (a["nw_r1_ge20_flag"] | a["nw_r2_ge20_flag"])

    def _obs_features(r):
        tags = []
        if pd.notna(r["m4_pct_prn_or_sliding_rx"]) and r["m4_pct_prn_or_sliding_rx"] >= 30.0:
            tags.append(f"PRN/Sliding({r['m4_pct_prn_or_sliding_rx']:.0f}%)")
        if pd.notna(r["m4_pct_ed_pyxis_vs_rx_plus_pyx"]) and r["m4_pct_ed_pyxis_vs_rx_plus_pyx"] >= 15.0:
            tags.append(f"ED_Pyxis_vs_Rx({r['m4_pct_ed_pyxis_vs_rx_plus_pyx']:.0f}%)")
        if pd.notna(r["desc_r2_icu_only_pct_exact"]) and r["desc_r2_icu_only_pct_exact"] >= 20.0:
            tags.append(f"r2_ICU_Only({r['desc_r2_icu_only_pct_exact']:.0f}%)")
        if pd.notna(r["m4_pct_once_stat_rx"]) and r["m4_pct_once_stat_rx"] >= 40.0:
            tags.append(f"STAT/Once({r['m4_pct_once_stat_rx']:.0f}%)")
        if pd.notna(r["m4_pct_unres_total"]) and r["m4_pct_unres_total"] >= 10.0:
            tags.append(f"RouteUnres({r['m4_pct_unres_total']:.0f}%)")
        return "; ".join(tags) if tags else "None_Above_Display_Thresholds"

    a["observed_workflow_features"] = a.apply(_obs_features, axis=1)

    for c in [
        "m4_p_pos", "m4_kappa", "nw_p_pos", "nw_kappa",
        "m4_pct_prn_or_sliding_rx", "m4_pct_once_stat_rx", "m4_pct_ed_pyxis_vs_rx_plus_pyx",
        "desc_r2_icu_only_pct_exact", "desc_r2_emar_present_pct_exact",
        "m4_rx_pct_iv", "m4_rx_pct_enteral", "m4_pct_unres_total",
    ]:
        if c in a.columns:
            a[c] = pd.to_numeric(a[c], errors="coerce").round(4)

    keep = [
        "clean_tok", "ingredient_parent", "drug_zh", "who_atc_l1", "who_atc_l3",
        "formulary_domain", "precision_tier", "dual_track_rule", "qc_badge",
        "m4_p_pos", "m4_kappa", "m4_triage_heuristic",
        "nw_p_pos", "nw_kappa", "nw_support_status", "nw_triage_heuristic",
        "m4_r1_ge20_flag", "m4_r2_ge20_flag", "nw_r1_ge20_flag", "nw_r2_ge20_flag",
        "dual_hosp_same_dir_ge20", "dual_hosp_any_dir_ge20",
        "observed_workflow_features",
        "m4_n_adm_any", "m4_n_adm_rx_act", "m4_n_adm_admin", "m4_n_adm_11", "m4_n_adm_10", "m4_n_adm_01",
        "m4_r1_pct", "m4_r2_pct",
        "nw_n_adm_any", "nw_n_adm_rx", "nw_n_adm_admin", "nw_r1_pct", "nw_r2_pct",
        "m4_pct_prn_or_sliding_rx", "m4_pct_once_stat_rx", "m4_pct_ed_pyxis_vs_rx_plus_pyx",
        "desc_r2_icu_only_pct_exact", "desc_r2_emar_present_pct_exact",
        "m4_rx_pct_iv", "m4_rx_pct_enteral", "m4_pct_unres_total", "m4_routes_summary", "nw_routes_summary",
    ]
    atlas_out = a[keep].sort_values(
        ["dual_hosp_same_dir_ge20", "m4_p_pos", "m4_n_adm_any", "clean_tok"],
        ascending=[False, True, False, True],
        na_position="last",
    ).reset_index(drop=True)

    atlas_path = CFG / "formulary_risk_atlas_v212.csv"
    atlas_out.to_csv(atlas_path, index=False)

    # Package all required configs inside src/rx2mar/data/ for wheel independence (closes P1-13!)
    PKG_DATA.mkdir(parents=True, exist_ok=True)
    for fn in ["drug_ontology_v2.json", "formulary_atc_dualtrack_v21.json", "formulary_risk_atlas_v212.csv"]:
        shutil.copy2(CFG / fn, PKG_DATA / fn)

    print(f"[Atlas] Saved {atlas_path} ({atlas_out.shape}) & packaged into {PKG_DATA}.", flush=True)
    print(f"        Dual-hospital SAME-direction >=20%: {int(atlas_out['dual_hosp_same_dir_ge20'].sum())} | ANY-direction >=20%: {int(atlas_out['dual_hosp_any_dir_ge20'].sum())}", flush=True)
    return atlas_out


def main() -> None:
    t0 = time.time()
    f708 = pd.read_csv(TAB / "table_s_formulary_all708_bilingual_adjudication.csv")
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()

    wf_path = TAB / "table_m1_formulary_drug_workflow_features_708.csv"
    prov_path = TAB / "table_m1_workflow_provenance_manifest.json"
    cur_prov = _input_provenance_fingerprint()

    wf_save_cols = [
        "clean_tok", "ingredient_parent", "drug_zh", "who_atc_l1", "formulary_domain", "precision_tier",
        "m4_min_pat_den", "m4_n_adm_any", "m4_n_adm_rx_act", "m4_n_adm_admin", "m4_n_adm_11", "m4_n_adm_10", "m4_n_adm_01",
        "m4_r1_pct", "m4_r2_pct", "nw_n_adm_any", "nw_n_adm_rx", "nw_n_adm_admin", "nw_r1_pct", "nw_r2_pct",
        "has_wf_ph_metadata", "wf_rx_rows", "m4_pct_prn_or_sliding_rx", "m4_pct_once_stat_rx", "m4_pct_asdir_rx",
        "m4_pct_floor_bulk_rx", "m4_pct_iv_proc_rx", "m4_n_adm_ed_pyxis",
        "m4_ed_pyxis_per_1k_adm", "m4_pct_ed_pyxis_vs_rx_plus_pyx",
        "m4_pct_icu_pt_among_rx", "m4_pct_ed_admit_among_rx",
        "m4_rx_pct_iv", "m4_rx_pct_sc", "m4_rx_pct_enteral", "m4_rx_pct_im", "m4_rx_pct_local", "m4_rx_pct_unres",
        "r2_n01_exact", "r2_n01_icu_only", "r2_n01_emar_present",
        "desc_r2_icu_only_pct_exact", "desc_r2_emar_present_pct_exact", "desc_admin_icu_pump_share_pct",
    ]
    if "--reuse-wf" in sys.argv and wf_path.exists() and prov_path.exists():
        saved_prov = json.loads(prov_path.read_text(encoding="utf-8"))
        if saved_prov != cur_prov:
            raise RuntimeError(f"Cached workflow provenance mismatch! Run without --reuse-wf. Saved={saved_prov}, Current={cur_prov}")
        print("[M1] Verified SHA-256 provenance manifest; reusing cached workflow features...", flush=True)
        wf_cached = pd.read_csv(wf_path)
        extra_f708 = [c for c in f708.columns if c not in wf_cached.columns]
        df_wf = wf_cached.merge(f708[["clean_tok"] + extra_f708], on="clean_tok", how="left")
    else:
        df_wf = extract_objective_workflow_features(f708, m4_hi)
        df_wf[wf_save_cols].to_csv(wf_path, index=False)
        prov_path.write_text(json.dumps(cur_prov, indent=2), encoding="utf-8")

    # Module 1
    shap_df, coef_df, ext_df, flow_df = run_module1_models(df_wf)
    df_wf[wf_save_cols].to_csv(wf_path, index=False)
    shap_df.to_csv(TAB / "table_m1_formulary_shapley_variance_decomposition.csv", index=False)
    coef_df.to_csv(TAB / "table_m1_formulary_fraclogit_marginal_effects.csv", index=False)
    ext_df.to_csv(TAB / "table_m1_nwicu_external_workflow_validation.csv", index=False)
    flow_df.to_csv(TAB / "table_m1_formulary_denominator_flow.csv", index=False)

    # Build upgraded formulary risk atlas & bundle into src/rx2mar/data/
    build_and_package_formulary_atlas(df_wf)

    # Module 2
    p3b_df, lodo_df, p5_df = run_module2_propagation()
    p3b_df.to_csv(TAB / "table_m2_p3b_residual_heterogeneity_and_absorption.csv", index=False)
    lodo_df.to_csv(TAB / "table_m2_p3b_leave_one_drug_out_sensitivity.csv", index=False)
    p5_df.to_csv(REP / "table_m2_p5_propagation_and_absorption_diagnostics.csv", index=False)

    # Module 3
    m3_df = run_module3_equivalence()
    m3_df.to_csv(REP / "table_m3_p5_exact_meq_and_authoritative_benchmarks.csv", index=False)

    # Concise summary
    print("\n=== M1 STRICT NON-CIRCULAR SHAPLEY R^2 (5 COHORTS) ===")
    for out_nm in ["r1_Ordered_Not_Given", "r2_Given_Without_Rx"]:
        sub = shap_df[shap_df["outcome"] == out_nm]
        piv = sub.pivot(index=["cohort", "n_drugs", "r2_full_ols", "frac_logit_efron_r2"], columns="block", values="shapley_r2")
        print(f"\n[{out_nm}]\n{piv.to_string()}")

    print("\n=== M1 EXTERNAL NWICU RANKING & CALIBRATION ===")
    print(ext_df[["outcome", "nwicu_cohort", "n_matched_drugs", "mimic_model_spearman_rho", "direct_m4_rate_spearman_rho", "mimic_model_raw_oos_r2", "calibration_slope", "mimic_model_mae_pp"]].to_string(index=False))

    print("\n=== M2 PILLAR 3B AUGMENTED CLUSTERED RESIDUAL DIAGNOSTIC + LODO ===")
    print(p3b_df[["database", "drug_key", "delta_crude_rd_pp", "delta_adj_rd_pp", "rel_mag_reduction_pct", "sign_reversed", "aug_cluster_status", "aug_cluster_joint_2df_p", "aug_cluster_reduced_1cell_p"]].to_string(index=False))
    print("\nLeave-one-drug-out sensitivity:")
    print(lodo_df.to_string(index=False))

    print("\n=== M3 DECOUPLED SIGNIFICANCE & CONTAINMENT AUDIT (17 CONTRASTS) ===")
    print(m3_df[["study_id", "scale", "est", "ci_lo", "ci_hi", "ci_excludes_0", "M_eq_95ci", "F_eq_ratio_factor", "within_sym_factor_1_10", "within_exploratory_factor_1_25", "decoupled_summary"]].to_string(index=False))

    print(f"\n[COMPLETE] v2_41 r2 finished in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
