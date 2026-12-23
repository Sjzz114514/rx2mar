"""
Milestone 1 Script: Empirically audit our canonical drug ontology regexes across
ALL MIMIC-IV tables (prescriptions, emar, icu.inputevents, ed.pyxis) AND NWICU
(prescriptions, emar), plus enumerate ALL Therapeutic Drug Monitoring (TDM) &
pharmacodynamic blood lab itemids and real non-null sample counts in both DBs!
"""
import os
from pathlib import Path
import time
import json
import re
import psycopg2
import pandas as pd

t0 = time.time()
ONTOLOGY_PATH = str(Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "configs/drug_ontology.json")
NWICU_HOSP = os.environ.get("NWICU_HOSP_DIR", "data/nwicu/nw_hosp")

with open(ONTOLOGY_PATH, "r", encoding="utf-8") as f:
    ont = json.load(f)

conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
cur = conn.cursor()

print("=== 1. MIMIC-IV TDM & PHARMACODYNAMIC LAB ASSAY INVENTORY (2014-2022 eMAR ERA) ===", flush=True)
cur.execute("""
    SELECT d.itemid, d.label, d.fluid, d.category,
           COUNT(l.labevent_id) AS n_rows,
           COUNT(DISTINCT l.hadm_id) AS n_hadms
    FROM mimiciv_hosp.d_labitems d
    JOIN mimiciv_hosp.labevents l ON d.itemid = l.itemid
    JOIN mimiciv_hosp.admissions a ON l.hadm_id = a.hadm_id
    JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
    WHERE p.anchor_year_group IN ('2014 - 2016', '2017 - 2019', '2020 - 2022')
      AND d.fluid = 'Blood'
      AND d.label ~* '^(vancomycin|digoxin|phenytoin|phenytoin, free|tacrolimus|valproic acid|gentamicin|tobramycin|lithium|carbamazepine|theophylline|cyclosporin|ptt|inr\\(pt\\)|heparin|anti-xa|fibrinogen|glucose|potassium|creatinine)$'
    GROUP BY d.itemid, d.label, d.fluid, d.category
    ORDER BY n_hadms DESC
""")
for r in cur.fetchall():
    print(f"  MIMIC itemid={r[0]:5d} | {r[1]:22s} | {r[3]:12s} | rows={r[4]:9d} | hadms={r[5]:6d}", flush=True)

print("\n=== 2. MIMIC-IV ONTOLOGY STRING VERIFICATION (prescriptions, emar, inputevents, ed.pyxis) ===", flush=True)
# Pull distinct drug names + counts from each table once (super fast!)
cur.execute("SELECT drug, route, COUNT(*) FROM mimiciv_hosp.prescriptions WHERE drug_type = 'MAIN' GROUP BY drug, route")
m_rx_dict = pd.DataFrame(cur.fetchall(), columns=["name", "route", "n"])

cur.execute("SELECT medication, COUNT(*) FROM mimiciv_hosp.emar GROUP BY medication")
m_em_dict = pd.DataFrame(cur.fetchall(), columns=["name", "n"])

cur.execute("""
    SELECT d.label, COUNT(*)
    FROM mimiciv_icu.inputevents i JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
    WHERE i.amount > 0 GROUP BY d.label
""")
m_inp_dict = pd.DataFrame(cur.fetchall(), columns=["name", "n"])

cur.execute("SELECT name, COUNT(*) FROM mimiciv_ed.pyxis GROUP BY name")
m_pyx_dict = pd.DataFrame(cur.fetchall(), columns=["name", "n"])

def match_df(df, cfg, use_route=False):
    inc = cfg["include_regex"]
    exc = cfg.get("exclude_regex")
    m = df["name"].fillna("").str.contains(inc, case=False, regex=True)
    if exc:
        m &= ~df["name"].fillna("").str.contains(exc, case=False, regex=True)
    if use_route and "route" in df.columns:
        rinc = cfg.get("rx_route_include_regex")
        rexc = cfg.get("rx_route_exclude_regex")
        if rinc:
            m &= df["route"].fillna("").str.contains(rinc, case=False, regex=True)
        if rexc:
            m &= ~df["route"].fillna("").str.contains(rexc, case=False, regex=True)
    sub = df[m].sort_values("n", ascending=False)
    total = int(sub["n"].sum())
    top3 = [(r["name"], int(r["n"])) for _, r in sub.head(3).iterrows()]
    return total, top3

for drug_key, cfg in ont["drugs"].items():
    rx_n, rx_top = match_df(m_rx_dict, cfg, use_route=True)
    em_n, em_top = match_df(m_em_dict, cfg, use_route=False)
    in_n, in_top = match_df(m_inp_dict, cfg, use_route=False)
    px_n, px_top = match_df(m_pyx_dict, cfg, use_route=False)
    print(f"\n[{drug_key:15s}] ({cfg['archetype']})", flush=True)
    print(f"  MIMIC Rx(MAIN): {rx_n:8d} | top3={rx_top}", flush=True)
    print(f"  MIMIC eMAR:     {em_n:8d} | top3={em_top}", flush=True)
    print(f"  MIMIC ICU inp:  {in_n:8d} | top3={in_top}", flush=True)
    print(f"  MIMIC ED pyxis: {px_n:8d} | top3={px_top}", flush=True)

conn.close()

print("\n=== 3. NWICU TDM LAB ASSAYS & ONTOLOGY VERIFICATION ===", flush=True)
d_lab = pd.read_csv(f"{NWICU_HOSP}\\d_labitems.csv.gz")
print("NWICU TDM/PD lab definitions:", flush=True)
tdm_nw = d_lab[d_lab["label"].fillna("").str.contains("vanc|digox|phenyt|tacro|valpro|gentam|lithium|ptt|inr|heparin|glucose|potassium|creatinine", case=False)]
print(tdm_nw[["itemid", "label", "fluid", "category"]].to_string(index=False), flush=True)

nw_rx = pd.read_csv(f"{NWICU_HOSP}\\prescriptions.csv.gz", usecols=["drug", "route"])
nw_rx_dict = nw_rx.groupby(["drug", "route"], dropna=False).size().reset_index(name="n").rename(columns={"drug": "name"})

# Count unique medication strings in NWICU emar (chunked)
em_counts = {}
for ch in pd.read_csv(f"{NWICU_HOSP}\\emar.csv.gz", usecols=["medication"], chunksize=1000000):
    vc = ch["medication"].value_counts()
    for k, v in vc.items():
        em_counts[k] = em_counts.get(k, 0) + int(v)
nw_em_dict = pd.DataFrame(list(em_counts.items()), columns=["name", "n"])

for drug_key, cfg in ont["drugs"].items():
    rx_n, rx_top = match_df(nw_rx_dict, cfg, use_route=True)
    em_n, em_top = match_df(nw_em_dict, cfg, use_route=False)
    print(f"  NWICU [{drug_key:15s}] Rx={rx_n:7d} (top={rx_top[:2]}) | eMAR={em_n:8d} (top={em_top[:2]})", flush=True)

print(f"\nDONE ONTOLOGY & TDM AUDIT in {time.time()-t0:.1f}s", flush=True)
