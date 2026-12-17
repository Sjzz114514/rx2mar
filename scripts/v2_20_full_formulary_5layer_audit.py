"""
rx2mar v2.1.0 Universal 5-Layer Full-Formulary Scanner (MIMIC-IV High-eMAR >=2017 + NWICU v0.1.0).

Applies the EXACT production Universal Core (`Layers 1 + 2 + 3 + 5` from `rx2mar.ontology` & `rx2mar.episodes`)
across 100% of hospital formulary medications (zero drug-specific hacks!):
  - Layer 1: Non-therapeutic / circuit / carrier / TPN / pre-admission exclusion
  - Layer 2: Structured route distribution (`iv`, `sc`, `enteral`, `im`, `parenteral_unspecified`,
             `local_other`, `unresolved_ambiguous`, `unresolved_orphan`) across Rx, eMAR (as-of POE/Pharm +
             administration_type + product_description), ICU inputevents (`ordercategoryname`), and NWICU!
  - Layer 3: Pre-aggregated canonical drug token (`clean_formulary_token`, 100% unique!)
  - Layer 5: Cancelled-order exclusion (`stoptime >= starttime`), active-order intervals [-6, 24h),
             clean `event_txt` execution, exact decoupled `r1`, `r2`, `r4`!

Outputs:
  - `outputs/tables_v2/formulary_5layer_all_drugs.csv` (ALL canonical drugs with >=50 patients)
  - `outputs/tables_v2/formulary_5layer_ge385_raw.csv` (ALL canonical drugs with min_pat_den >= 385,
     ready for bilingual monograph & L4 clinical ambiguity annotation!)
"""
from __future__ import annotations

import sys
import time
from io import StringIO
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.ontology import DrugOntologyV2, classify_clinical_role, clean_formulary_token, resolve_route_category
from rx2mar.episodes import compute_active_order_flag

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"
OUT.mkdir(parents=True, exist_ok=True)
NW_DIR = Path(r"G:\northwestern-icu-nwicu-database-0.1.0\northwestern-icu-nwicu-database-0.1.0\data")
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")


def clean_nwicu_drug_to_tok(s: str) -> str | None:
    """Normalize verbose Epic/NWICU drug string (`FUROSEMIDE 10 MG/ML INJ SOLN`) to base canonical token."""
    if not s or pd.isna(s):
        return None
    # Strip Epic carrier/dose/formulation suffix starting at carrier or first numeric strength
    txt = str(s).strip()
    import re
    base = re.split(
        r"(?:\s+(?:\d|in\s+0\.|in\s+5\s*%|in\s+water|in\s+d5|in\s+dextrose|in\s+nacl|in\s+sodium|"
        r"bolus\s+from|oral|iv\b|subq|inj\b|topical|ophth|\(pf\)|\(porcine\)|\(bulk\))|"
        r"-dextrs\b|-dextrose\b|-nacl\b|-iso-?osm)",
        txt, maxsplit=1, flags=re.I,
    )[0].strip(" -/,()")
    # Normalize common salt/combination names to match MIMIC canonical tokens
    b_low = re.sub(r"\s+", " ", base.lower()).strip()
    if b_low.startswith("piperacillin-tazobactam") or b_low.startswith("piperacillin/tazobactam"):
        return "piperacillin-tazobactam"
    if b_low.startswith("methylprednisolone"):
        if re.search(r"sod(?:ium)?\s+suc", b_low):
            return "methylprednisolone_sodium_succ"
        return "methylprednisolone"
    if b_low.startswith("heparin"):
        return "heparin"
    if b_low.startswith("insulin"):
        return "insulin"
    if b_low.startswith("potassium chloride"):
        return "potassium_chloride"
    if b_low.startswith("magnesium sulfate"):
        return "magnesium_sulfate"
    return clean_formulary_token(base)


def scan_mimic4_5layer(m4_hi: pd.DataFrame) -> pd.DataFrame:
    t0 = time.time()
    print(f"[Formulary 5-Layer] Scanning MIMIC-IV high-eMAR N={len(m4_hi):,} with Universal L1+L2+L3+L5...", flush=True)
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '384MB'; SET max_parallel_workers_per_gather = 4;")

    hi_sub = m4_hi[["hadm_id", "subject_id", "admittime"]].copy()
    cur.execute("DROP TABLE IF EXISTS pg_temp.m4_hi; CREATE TEMP TABLE m4_hi (hadm_id BIGINT PRIMARY KEY, subject_id BIGINT, admittime TIMESTAMP);")
    buf = StringIO()
    hi_sub.to_csv(buf, index=False, header=False)
    buf.seek(0)
    cur.copy_from(buf, "m4_hi", sep=",")
    cur.execute("ANALYZE pg_temp.m4_hi;")
    conn.commit()

    given_sql = ",".join("'" + x.replace("'", "''") + "'" for x in sorted(ONT.mimic_given | ONT.mimic_infusion_cont))

    # 1. Pre-aggregate distinct Rx metadata tuples (with stoptime >= starttime cancelled-order guard!)
    print("  [M4-1] Dissecting MIMIC-IV prescriptions (L1+L2+L3, excluding stoptime < starttime)...", flush=True)
    rx_tup = pd.read_sql("""
        SELECT
            LOWER(TRIM(REGEXP_REPLACE(r.drug, '\\s+', ' ', 'g'))) AS drug_raw,
            COALESCE(r.route, '') AS route,
            COALESCE(r.drug_type, '') AS drug_type,
            COALESCE(r.prod_strength, '') AS prod_desc,
            COUNT(*) AS n_rows
        FROM mimiciv_hosp.prescriptions r
        JOIN pg_temp.m4_hi c ON r.hadm_id = c.hadm_id
        WHERE r.drug IS NOT NULL AND TRIM(r.drug) <> ''
          AND r.starttime IS NOT NULL
          AND (r.stoptime IS NULL OR r.stoptime >= r.starttime)
          AND r.starttime < c.admittime + INTERVAL '24 hours'
          AND (r.stoptime IS NULL OR r.stoptime >= c.admittime - INTERVAL '6 hours')
        GROUP BY 1, 2, 3, 4;
    """, conn)
    rx_tup["clean_tok"] = rx_tup["drug_raw"].apply(clean_formulary_token)
    rx_tup["rstat"] = [
        resolve_route_category(r.route, r.prod_desc, r.drug_raw, False, drug_type=r.drug_type)
        for r in rx_tup.itertuples()
    ]

    # 2. Pre-aggregate distinct ICU inputevents metadata tuples (WITH ordercategoryname!)
    print(f"  [M4-2] Dissecting MIMIC-IV icu.inputevents with ordercategoryname ({time.time()-t0:.1f}s)...", flush=True)
    icu_tup = pd.read_sql("""
        SELECT
            LOWER(TRIM(REGEXP_REPLACE(d.label, '\\s+', ' ', 'g'))) AS drug_raw,
            COALESCE(i.ordercategoryname, '') AS ordercat,
            COUNT(*) AS n_rows
        FROM mimiciv_icu.inputevents i
        JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
        JOIN pg_temp.m4_hi c ON i.hadm_id = c.hadm_id
        WHERE COALESCE(i.amount, 0) > 0
          AND i.statusdescription <> 'Rewritten'
          AND i.starttime < c.admittime + INTERVAL '24 hours'
          AND i.endtime >= c.admittime - INTERVAL '6 hours'
        GROUP BY 1, 2;
    """, conn)
    icu_tup["clean_tok"] = icu_tup["drug_raw"].apply(clean_formulary_token)
    icu_tup["rstat"] = [
        resolve_route_category("", "", r.drug_raw, True, icu_ordercat=r.ordercat)
        for r in icu_tup.itertuples()
    ]

    # 3. Pre-aggregate distinct clean-given eMAR rows WITH causal as-of POE/Pharmacy + emar_detail.admin_type!
    print(f"  [M4-3] Materializing 24h clean-given eMAR + causal as-of routes ({time.time()-t0:.1f}s)...", flush=True)
    cur.execute(f"""
        DROP TABLE IF EXISTS pg_temp.em_24_all;
        CREATE TEMP TABLE em_24_all AS
        SELECT
            e.hadm_id, c.subject_id, e.emar_id, e.emar_seq, e.poe_id, e.pharmacy_id, e.charttime,
            LOWER(TRIM(REGEXP_REPLACE(e.medication, '\\s+', ' ', 'g'))) AS drug_raw
        FROM mimiciv_hosp.emar e
        JOIN pg_temp.m4_hi c ON e.hadm_id = c.hadm_id
        WHERE e.medication IS NOT NULL AND TRIM(e.medication) <> ''
          AND e.event_txt IN ({given_sql})
          AND e.charttime >= c.admittime - INTERVAL '6 hours'
          AND e.charttime < c.admittime + INTERVAL '24 hours';
        CREATE INDEX idx_e24_ek ON pg_temp.em_24_all(emar_id, emar_seq);
        CREATE INDEX idx_e24_poe ON pg_temp.em_24_all(poe_id) WHERE poe_id IS NOT NULL;
        CREATE INDEX idx_e24_ph ON pg_temp.em_24_all(pharmacy_id) WHERE pharmacy_id IS NOT NULL;
        ANALYZE pg_temp.em_24_all;
    """)
    conn.commit()
    print(f"    Materialized pg_temp.em_24_all ({time.time()-t0:.1f}s); aggregating eMAR route tuples...", flush=True)

    em_tup = pd.read_sql("""
        WITH ed_agg AS (
            SELECT ed.emar_id, ed.emar_seq,
                   MAX(NULLIF(ed.route,'')) AS ed_route,
                   MAX(NULLIF(ed.administration_type,'')) AS admin_type,
                   STRING_AGG(DISTINCT COALESCE(ed.product_description,''), ' | ') AS prod_desc
            FROM mimiciv_hosp.emar_detail ed
            WHERE EXISTS (SELECT 1 FROM pg_temp.em_24_all s WHERE s.emar_id = ed.emar_id AND s.emar_seq = ed.emar_seq)
            GROUP BY 1, 2
        ),
        poe_rt AS (
            SELECT p.poe_id, p.ordertime, MAX(pd.field_value) AS poe_route
            FROM mimiciv_hosp.poe p
            LEFT JOIN mimiciv_hosp.poe_detail pd ON pd.poe_id = p.poe_id AND pd.field_name = 'Route'
            WHERE p.poe_id IN (SELECT DISTINCT poe_id FROM pg_temp.em_24_all WHERE poe_id IS NOT NULL)
            GROUP BY 1, 2
        ),
        ph_rt AS (
            SELECT ph.pharmacy_id, COALESCE(ph.entertime, ph.starttime) AS ph_time, MAX(ph.route) AS ph_route
            FROM mimiciv_hosp.pharmacy ph
            WHERE ph.pharmacy_id IN (SELECT DISTINCT pharmacy_id FROM pg_temp.em_24_all WHERE pharmacy_id IS NOT NULL)
            GROUP BY 1, 2
        )
        SELECT
            s.drug_raw,
            COALESCE(
                ea.ed_route,
                CASE WHEN pr.ordertime <= s.charttime THEN NULLIF(pr.poe_route,'') END,
                CASE WHEN ph.ph_time <= s.charttime THEN NULLIF(ph.ph_route,'') END,
                ''
            ) AS route,
            COALESCE(ea.admin_type, '') AS admin_type,
            COALESCE(ea.prod_desc, '') AS prod_desc,
            COUNT(*) AS n_rows
        FROM pg_temp.em_24_all s
        LEFT JOIN ed_agg ea ON s.emar_id = ea.emar_id AND s.emar_seq = ea.emar_seq
        LEFT JOIN poe_rt pr ON s.poe_id = pr.poe_id
        LEFT JOIN ph_rt ph ON s.pharmacy_id = ph.pharmacy_id
        GROUP BY 1, 2, 3, 4;
    """, conn)
    em_tup["clean_tok"] = em_tup["drug_raw"].apply(clean_formulary_token)
    em_tup["rstat"] = [
        resolve_route_category(r.route, r.prod_desc, r.drug_raw, False, admin_type=r.admin_type)
        for r in em_tup.itertuples()
    ]
    print(f"    Dissected distinct tuples: Rx={len(rx_tup):,}, ICU={len(icu_tup):,}, eMAR={len(em_tup):,} ({time.time()-t0:.1f}s)", flush=True)

    # Compute per-clean_tok L1/L2 route distributions across all MIMIC sources (Rx + eMAR + ICU)!
    non_ther = {"flush_circuit", "carrier_tpn_additive", "pre_admission", "blinded_study_drug"}
    all_dist = pd.concat([
        rx_tup.dropna(subset=["clean_tok"])[["clean_tok", "rstat", "n_rows"]],
        em_tup.dropna(subset=["clean_tok"])[["clean_tok", "rstat", "n_rows"]],
        icu_tup.dropna(subset=["clean_tok"])[["clean_tok", "rstat", "n_rows"]],
    ], ignore_index=True)
    piv = all_dist.pivot_table(index="clean_tok", columns="rstat", values="n_rows", aggfunc="sum", fill_value=0)
    tot_rows = piv.sum(axis=1).replace(0, 1)
    l1_excl_n = sum(piv[c] for c in non_ther if c in piv.columns)
    ther_rows = (tot_rows - l1_excl_n).replace(0, 1)

    route_stats = pd.DataFrame(index=piv.index)
    route_stats["m4_l1_excluded_pct"] = np.round(100.0 * l1_excl_n / tot_rows, 2)
    for col_out, col_in in [
        ("m4_pct_iv", "iv"), ("m4_pct_sc", "sc"), ("m4_pct_enteral", "enteral"),
        ("m4_pct_im", "im"), ("m4_pct_local", "topical_other"),
        ("m4_pct_parenteral_unspec", "parenteral_unspecified"),
        ("m4_pct_unres_orphan", "unresolved_orphan"), ("m4_pct_unres_ambig", "unresolved_ambiguous"),
    ]:
        route_stats[col_out] = np.round(100.0 * piv[col_in] / ther_rows, 2) if col_in in piv.columns else 0.0

    # Top raw example string per clean_tok (from therapeutic rows)
    top_raw = (
        rx_tup[rx_tup["clean_tok"].notna() & (~rx_tup["rstat"].isin(non_ther))]
        .sort_values("n_rows", ascending=False)
        .groupby("clean_tok")["drug_raw"].first()
    )
    route_stats["m4_top_raw_label"] = top_raw

    # 4. Upload therapeutic-only canonical mapping tables to Postgres for EXACT admission & patient-level r1/r2/r4!
    print(f"  [M4-4] Computing exact L1-cleaned admission & patient-level r1, r2, r4 across entire formulary ({time.time()-t0:.1f}s)...", flush=True)
    # Rx map: (drug_raw, route, drug_type) -> clean_tok ONLY when therapeutic!
    rx_ok = rx_tup[rx_tup["clean_tok"].notna() & (~rx_tup["rstat"].isin(non_ther))][["drug_raw", "route", "drug_type", "clean_tok"]].drop_duplicates()
    icu_ok = icu_tup[icu_tup["clean_tok"].notna() & (~icu_tup["rstat"].isin(non_ther))][["drug_raw", "ordercat", "clean_tok"]].drop_duplicates()
    # For eMAR: preserve exact event-level `(drug_raw, route, admin_type, prod_desc)` therapeutic classification!
    em_ok = em_tup[em_tup["clean_tok"].notna() & (~em_tup["rstat"].isin(non_ther))][["drug_raw", "route", "admin_type", "prod_desc", "clean_tok"]].drop_duplicates()

    cur.execute("DROP TABLE IF EXISTS pg_temp.rx_map; CREATE TEMP TABLE rx_map (drug_raw TEXT, route TEXT, drug_type TEXT, clean_tok TEXT);")
    cur.executemany("INSERT INTO pg_temp.rx_map VALUES (%s,%s,%s,%s);", list(rx_ok.itertuples(index=False, name=None)))
    cur.execute("CREATE INDEX idx_rxm ON pg_temp.rx_map(drug_raw, route, drug_type); ANALYZE pg_temp.rx_map;")

    cur.execute("DROP TABLE IF EXISTS pg_temp.icu_map; CREATE TEMP TABLE icu_map (drug_raw TEXT, ordercat TEXT, clean_tok TEXT);")
    cur.executemany("INSERT INTO pg_temp.icu_map VALUES (%s,%s,%s);", list(icu_ok.itertuples(index=False, name=None)))
    cur.execute("CREATE INDEX idx_icum ON pg_temp.icu_map(drug_raw, ordercat); ANALYZE pg_temp.icu_map;")

    cur.execute("DROP TABLE IF EXISTS pg_temp.em_map; CREATE TEMP TABLE em_map (drug_raw TEXT, route TEXT, admin_type TEXT, prod_desc TEXT, clean_tok TEXT);")
    cur.executemany("INSERT INTO pg_temp.em_map VALUES (%s,%s,%s,%s,%s);", list(em_ok.itertuples(index=False, name=None)))
    cur.execute("CREATE INDEX idx_emm ON pg_temp.em_map(drug_raw, route, admin_type); ANALYZE pg_temp.em_map;")
    conn.commit()

    f_m4 = pd.read_sql("""
        WITH rx_act AS (
            SELECT DISTINCT rm.clean_tok, r.hadm_id, c.subject_id
            FROM mimiciv_hosp.prescriptions r
            JOIN pg_temp.m4_hi c ON r.hadm_id = c.hadm_id
            JOIN pg_temp.rx_map rm
              ON rm.drug_raw = LOWER(TRIM(REGEXP_REPLACE(r.drug, '\\s+', ' ', 'g')))
             AND rm.route = COALESCE(r.route, '')
             AND rm.drug_type = COALESCE(r.drug_type, '')
            WHERE r.starttime IS NOT NULL
              AND (r.stoptime IS NULL OR r.stoptime >= r.starttime)
              AND r.starttime < c.admittime + INTERVAL '24 hours'
              AND (r.stoptime IS NULL OR r.stoptime >= c.admittime - INTERVAL '6 hours')
        ),
        ed_agg AS (
            SELECT ed.emar_id, ed.emar_seq,
                   MAX(NULLIF(ed.route,'')) AS ed_route,
                   MAX(NULLIF(ed.administration_type,'')) AS admin_type,
                   STRING_AGG(DISTINCT COALESCE(ed.product_description,''), ' | ') AS prod_desc
            FROM mimiciv_hosp.emar_detail ed
            WHERE EXISTS (SELECT 1 FROM pg_temp.em_24_all s WHERE s.emar_id = ed.emar_id AND s.emar_seq = ed.emar_seq)
            GROUP BY 1, 2
        ),
        poe_rt AS (
            SELECT p.poe_id, p.ordertime, MAX(pd.field_value) AS poe_route
            FROM mimiciv_hosp.poe p
            LEFT JOIN mimiciv_hosp.poe_detail pd ON pd.poe_id = p.poe_id AND pd.field_name = 'Route'
            WHERE p.poe_id IN (SELECT DISTINCT poe_id FROM pg_temp.em_24_all WHERE poe_id IS NOT NULL)
            GROUP BY 1, 2
        ),
        ph_rt AS (
            SELECT ph.pharmacy_id, COALESCE(ph.entertime, ph.starttime) AS ph_time, MAX(ph.route) AS ph_route
            FROM mimiciv_hosp.pharmacy ph
            WHERE ph.pharmacy_id IN (SELECT DISTINCT pharmacy_id FROM pg_temp.em_24_all WHERE pharmacy_id IS NOT NULL)
            GROUP BY 1, 2
        ),
        em_cln AS (
            SELECT DISTINCT emm.clean_tok, s.hadm_id, s.subject_id
            FROM pg_temp.em_24_all s
            LEFT JOIN ed_agg ea ON s.emar_id = ea.emar_id AND s.emar_seq = ea.emar_seq
            LEFT JOIN poe_rt pr ON s.poe_id = pr.poe_id
            LEFT JOIN ph_rt ph ON s.pharmacy_id = ph.pharmacy_id
            JOIN pg_temp.em_map emm
              ON emm.drug_raw = s.drug_raw
             AND emm.route = COALESCE(
                 ea.ed_route,
                 CASE WHEN pr.ordertime <= s.charttime THEN NULLIF(pr.poe_route,'') END,
                 CASE WHEN ph.ph_time <= s.charttime THEN NULLIF(ph.ph_route,'') END,
                 ''
             )
             AND emm.admin_type = COALESCE(ea.admin_type, '')
             AND emm.prod_desc = COALESCE(ea.prod_desc, '')
        ),
        icu_cln AS (
            SELECT DISTINCT im.clean_tok, i.hadm_id, c.subject_id
            FROM mimiciv_icu.inputevents i
            JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
            JOIN pg_temp.m4_hi c ON i.hadm_id = c.hadm_id
            JOIN pg_temp.icu_map im
              ON im.drug_raw = LOWER(TRIM(REGEXP_REPLACE(d.label, '\\s+', ' ', 'g')))
             AND im.ordercat = COALESCE(i.ordercategoryname, '')
            WHERE COALESCE(i.amount, 0) > 0
              AND i.statusdescription <> 'Rewritten'
              AND i.starttime < c.admittime + INTERVAL '24 hours'
              AND i.endtime >= c.admittime - INTERVAL '6 hours'
        ),
        unioned AS (
            SELECT
                COALESCE(r.clean_tok, e.clean_tok, i.clean_tok) AS clean_tok,
                COALESCE(r.hadm_id, e.hadm_id, i.hadm_id) AS hadm_id,
                COALESCE(r.subject_id, e.subject_id, i.subject_id) AS subject_id,
                CASE WHEN r.hadm_id IS NOT NULL THEN 1 ELSE 0 END AS has_rx,
                CASE WHEN e.hadm_id IS NOT NULL THEN 1 ELSE 0 END AS has_em,
                CASE WHEN i.hadm_id IS NOT NULL THEN 1 ELSE 0 END AS has_icu
            FROM rx_act r
            FULL OUTER JOIN em_cln e ON r.clean_tok = e.clean_tok AND r.hadm_id = e.hadm_id
            FULL OUTER JOIN icu_cln i ON COALESCE(r.clean_tok, e.clean_tok) = i.clean_tok AND COALESCE(r.hadm_id, e.hadm_id) = i.hadm_id
        )
        SELECT
            clean_tok,
            COUNT(*) AS m4_n_adm_any,
            COUNT(DISTINCT subject_id) AS m4_n_pat_any,
            SUM(has_rx) AS m4_n_adm_rx_act,
            COUNT(DISTINCT CASE WHEN has_rx = 1 THEN subject_id END) AS m4_n_pat_rx_act,
            SUM(CASE WHEN has_em = 1 OR has_icu = 1 THEN 1 ELSE 0 END) AS m4_n_adm_admin,
            COUNT(DISTINCT CASE WHEN has_em = 1 OR has_icu = 1 THEN subject_id END) AS m4_n_pat_admin,
            SUM(CASE WHEN has_rx = 1 AND (has_em = 1 OR has_icu = 1) THEN 1 ELSE 0 END) AS m4_n_adm_11,
            SUM(CASE WHEN has_rx = 1 AND has_em = 0 AND has_icu = 0 THEN 1 ELSE 0 END) AS m4_n_adm_10,
            SUM(CASE WHEN has_rx = 0 AND (has_em = 1 OR has_icu = 1) THEN 1 ELSE 0 END) AS m4_n_adm_01,
            SUM(has_icu) AS m4_n_adm_icu,
            SUM(CASE WHEN has_icu = 1 AND has_em = 0 THEN 1 ELSE 0 END) AS m4_n_adm_icu_no_emar
        FROM unioned
        GROUP BY clean_tok
        HAVING COUNT(DISTINCT subject_id) >= 50
        ORDER BY m4_n_pat_any DESC;
    """, conn)
    conn.close()

    f_m4 = f_m4.merge(route_stats, left_on="clean_tok", right_index=True, how="left")
    f_m4["m4_min_pat_den"] = np.minimum(f_m4["m4_n_pat_rx_act"], f_m4["m4_n_pat_admin"])
    f_m4["m4_r1_pct"] = np.where(f_m4["m4_n_adm_rx_act"] > 0, np.round(100.0 * f_m4["m4_n_adm_10"] / f_m4["m4_n_adm_rx_act"], 2), np.nan)
    f_m4["m4_r2_pct"] = np.where(f_m4["m4_n_adm_admin"] > 0, np.round(100.0 * f_m4["m4_n_adm_01"] / f_m4["m4_n_adm_admin"], 2), np.nan)
    f_m4["m4_r4_pct"] = np.where(f_m4["m4_n_adm_icu"] >= 20, np.round(100.0 * f_m4["m4_n_adm_icu_no_emar"] / f_m4["m4_n_adm_icu"], 2), np.nan)
    print(f"  MIMIC-IV 5-layer scan complete: {len(f_m4):,} unique drugs >=50 pats "
          f"(>=385 min_pat: {int((f_m4['m4_min_pat_den']>=385).sum())}, >=1068 min_pat: {int((f_m4['m4_min_pat_den']>=1068).sum())}) in {time.time()-t0:.1f}s", flush=True)
    return f_m4


def scan_nwicu_5layer(nw: pd.DataFrame) -> pd.DataFrame:
    t0 = time.time()
    print(f"[Formulary 5-Layer] Scanning NWICU N={len(nw):,} with Universal L1+L2+L3+L5...", flush=True)
    valid_hadms = set(nw["hadm_id"])
    adm_map = nw.set_index("hadm_id")["admittime"]
    subj_map = nw.set_index("hadm_id")["subject_id"]

    rx = pd.read_csv(
        NW_DIR / "nw_hosp/prescriptions.csv.gz",
        usecols=["hadm_id", "pharmacy_id", "starttime", "stoptime", "drug", "route", "prod_strength", "drug_type"],
    )
    rx = rx[rx["hadm_id"].isin(valid_hadms)].copy()
    rx["starttime"] = pd.to_datetime(rx["starttime"], errors="coerce")
    rx["stoptime"] = pd.to_datetime(rx["stoptime"], errors="coerce")
    rx["adm_t"] = rx["hadm_id"].map(adm_map)
    rx["start_hr"] = (rx["starttime"] - rx["adm_t"]).dt.total_seconds() / 3600.0
    rx["stop_hr"] = (rx["stoptime"] - rx["adm_t"]).dt.total_seconds() / 3600.0
    _, rx["act_24h"] = compute_active_order_flag(rx, "start_hr", "stop_hr", -6.0, 24.0)
    rx = rx[rx["act_24h"]].copy()

    # Dissect distinct (drug, route, prod_strength, drug_type) once (blazing fast!)
    u_rx = rx[["drug", "route", "prod_strength", "drug_type"]].fillna("").drop_duplicates().copy()
    u_rx["clean_tok"] = u_rx["drug"].apply(clean_nwicu_drug_to_tok)
    u_rx["rstat"] = [
        resolve_route_category(r.route, r.prod_strength, r.drug, False, drug_type=r.drug_type)
        for r in u_rx.itertuples()
    ]
    rx_f = rx[["hadm_id", "drug", "route", "prod_strength", "drug_type"]].fillna("").merge(
        u_rx, on=["drug", "route", "prod_strength", "drug_type"], how="left"
    )
    non_ther = {"flush_circuit", "carrier_tpn_additive", "pre_admission", "blinded_study_drug"}

    # Route distribution & top NWICU structured pharmacologic class (`drug_type`) per clean_tok
    rx_tok = rx_f[rx_f["clean_tok"].notna()].copy()
    piv = rx_tok.pivot_table(index="clean_tok", columns="rstat", values="hadm_id", aggfunc="count", fill_value=0)
    tot = piv.sum(axis=1).replace(0, 1)
    l1_n = sum(piv[c] for c in non_ther if c in piv.columns)
    th = (tot - l1_n).replace(0, 1)

    nw_stats = pd.DataFrame(index=piv.index)
    nw_stats["nw_top_pharm_class"] = (
        rx_tok[~rx_tok["rstat"].isin(non_ther)]
        .groupby("clean_tok")["drug_type"]
        .agg(lambda s: s.value_counts().index[0] if len(s) else "")
    )
    for col_out, col_in in [
        ("nw_pct_iv", "iv"), ("nw_pct_sc", "sc"), ("nw_pct_enteral", "enteral"),
        ("nw_pct_im", "im"), ("nw_pct_local", "topical_other"),
        ("nw_pct_parenteral_unspec", "parenteral_unspecified"),
        ("nw_pct_unres_ambig", "unresolved_ambiguous"), ("nw_pct_unres_orphan", "unresolved_orphan"),
    ]:
        nw_stats[col_out] = np.round(100.0 * piv[col_in] / th, 2) if col_in in piv.columns else 0.0

    # Unique therapeutic (clean_tok, hadm_id) in Rx
    rx_pairs = rx_tok[~rx_tok["rstat"].isin(non_ther)][["clean_tok", "hadm_id"]].drop_duplicates()
    rx_pairs["has_rx"] = 1

    # Stream eMAR clean given in [-6, 24h)
    em_pairs_list = []
    for chunk in pd.read_csv(
        NW_DIR / "nw_hosp/emar.csv.gz",
        usecols=["hadm_id", "charttime", "medication", "event_txt"],
        chunksize=2_000_000,
    ):
        sub = chunk[chunk["hadm_id"].isin(valid_hadms) & chunk["event_txt"].isin(ONT.nwicu_given)].copy()
        if not len(sub):
            continue
        sub["charttime"] = pd.to_datetime(sub["charttime"], errors="coerce")
        sub["hrs"] = (sub["charttime"] - sub["hadm_id"].map(adm_map)).dt.total_seconds() / 3600.0
        sub = sub[(sub["hrs"] >= -6.0) & (sub["hrs"] < 24.0)]
        if not len(sub):
            continue
        uniq_m = pd.Series(sub["medication"].dropna().unique())
        m_map = {
            m: clean_nwicu_drug_to_tok(m)
            for m in uniq_m
            if classify_clinical_role(m) == "therapeutic"
        }
        sub["clean_tok"] = sub["medication"].map(m_map)
        sub = sub.dropna(subset=["clean_tok"])[["clean_tok", "hadm_id"]].drop_duplicates()
        em_pairs_list.append(sub)
    em_pairs = pd.concat(em_pairs_list, ignore_index=True).drop_duplicates()
    em_pairs["has_ad"] = 1

    comb = rx_pairs.merge(em_pairs, on=["clean_tok", "hadm_id"], how="outer").fillna(0)
    comb["subject_id"] = comb["hadm_id"].map(subj_map)
    agg = comb.groupby("clean_tok").agg(
        nw_n_adm_any=("hadm_id", "count"),
        nw_n_pat_any=("subject_id", "nunique"),
        nw_n_adm_rx=("has_rx", "sum"),
        nw_n_adm_admin=("has_ad", "sum"),
        nw_n_adm_10=("has_rx", lambda s: int(((s == 1) & (comb.loc[s.index, "has_ad"] == 0)).sum())),
        nw_n_adm_01=("has_ad", lambda s: int(((s == 1) & (comb.loc[s.index, "has_rx"] == 0)).sum())),
    )
    agg["nw_r1_pct"] = np.where(agg["nw_n_adm_rx"] > 0, np.round(100.0 * agg["nw_n_adm_10"] / agg["nw_n_adm_rx"], 2), np.nan)
    agg["nw_r2_pct"] = np.where(agg["nw_n_adm_admin"] > 0, np.round(100.0 * agg["nw_n_adm_01"] / agg["nw_n_adm_admin"], 2), np.nan)
    nw_out = agg.join(nw_stats, how="left").reset_index()
    print(f"  NWICU 5-layer scan complete: {len(nw_out):,} unique tokens in {time.time()-t0:.1f}s", flush=True)
    return nw_out


def main() -> None:
    t0 = time.time()
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet", columns=["hadm_id", "subject_id", "admittime", "in_high_emar_era"])
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    nw = pd.read_parquet(WH / "nwicu_v2_cohort.parquet", columns=["hadm_id", "subject_id", "admittime"])

    f_m4 = scan_mimic4_5layer(m4_hi)
    f_nw = scan_nwicu_5layer(nw)

    merged = f_m4.merge(f_nw, on="clean_tok", how="left")
    merged = merged.sort_values("m4_n_pat_any", ascending=False).reset_index(drop=True)
    merged["precision_tier"] = np.where(
        merged["m4_min_pat_den"] >= 1068, "Tier1_ge1068_pm3pct",
        np.where(merged["m4_min_pat_den"] >= 385, "Tier2_ge385_pm5pct", "Tier3_lt385_min_den_descriptive")
    )

    merged.to_csv(OUT / "formulary_5layer_all_drugs.csv", index=False)
    ge385 = merged[merged["m4_min_pat_den"] >= 385].copy()
    ge385.to_csv(OUT / "formulary_5layer_ge385_raw.csv", index=False)
    print(f"\n[Formulary 5-Layer COMPLETE] Saved {len(merged):,} total drugs & {len(ge385):,} N>=385 drugs in {time.time()-t0:.1f}s", flush=True)
    print("Tier breakdown:", merged["precision_tier"].value_counts().to_dict(), flush=True)
    print("Top 15 N>=385 preview:")
    print(ge385[["clean_tok", "m4_n_pat_any", "m4_r1_pct", "m4_r2_pct", "m4_r4_pct", "m4_pct_iv", "m4_pct_enteral", "m4_pct_unres_orphan", "nw_r1_pct", "nw_pct_parenteral_unspec"]].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
