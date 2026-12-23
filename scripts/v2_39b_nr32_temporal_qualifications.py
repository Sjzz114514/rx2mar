"""
Persist independently verifiable quantitative temporal-delimitation diagnostics for NR3-2
(`outputs/replication_v2/NR3_2_PMC13825851_temporal_audit_qualifications.csv`) directly from
local MIMIC-IV PostgreSQL and NWICU compressed source files, so `scripts/v2_38_build_master_scorecard.py`
loads every affected-stay count dynamically with zero hardcoding (Protocol v2.3).
"""
from __future__ import annotations
import os

from io import StringIO
from pathlib import Path
import re
import sys
import numpy as np
import pandas as pd
import psycopg2

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = ROOT / "outputs" / "replication_v2"
NW_DIR = Path(os.environ.get("NWICU_DATA_DIR", "data/nwicu"))
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(OUT_DIR / "cloned_repos" / "PMC13825851__klierto_ppi-famotidine-delirium" / "code"))

from rx2mar.ontology import DrugOntologyV2, classify_clinical_role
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
GI_RE_N = re.compile(r"^(?:K2[5-8]|K920$|K921$|K922$|I8501$|I8511$|K2211$|K2271$|K29\d1|K31811)")
PSY_RE_N = re.compile(r"^(?:F2\d|F31)")
N_ALL_RE = re.compile(r9.N_ALL, re.I)
PPI_RE_N = re.compile(r9.PPI_N, re.I)
FAM_RE_N = re.compile(r9.FAM, re.I)
H2O_RE_N = re.compile(r9.H2O_N, re.I)
HAL_RE_N = re.compile(r9.HAL, re.I)
OQ_RE_N = re.compile(r9.OQ, re.I)
APO_RE_N = re.compile(r9.APO, re.I)
LAI_RE_N = re.compile(r9.LAI, re.I)
ICU_UNITS_NW = {"ICU", "MICU", "NSICU", "CICU", "CCU", "SICU", "CTICU", "ICU OVERFLOW"}


def _cls_as(name: str) -> str:
    s = str(name).lower()
    if re.search(r"famotidine|pepcid", s):
        return "FAM"
    if re.search(r"ranitidine|zantac|cimetidine|nizatidine", s):
        return "H2O"
    return "PPI"


def _cls_nw(m: str) -> str | None:
    s = str(m).lower()
    if PPI_RE_N.search(s): return "PPI"
    if FAM_RE_N.search(s): return "FAM"
    if H2O_RE_N.search(s): return "OTH"
    if HAL_RE_N.search(s): return None if LAI_RE_N.search(s) else "HAL"
    if OQ_RE_N.search(s): return None if LAI_RE_N.search(s) else "OQ"
    if APO_RE_N.search(s): return None if LAI_RE_N.search(s) else "APO"
    return None


def main() -> None:
    # 1. MIMIC-IV targeted temporal-safeguard qualifications (1,087 discharge-note exclusions; 692 scr storetime > t0)
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '384MB';")
    icu1 = pd.read_sql("""
        WITH icu1 AS (
            SELECT s.subject_id, s.hadm_id, s.stay_id, s.intime, s.outtime,
                   (p.anchor_age + (EXTRACT(YEAR FROM s.intime)::int - p.anchor_year)) AS age,
                   (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                   a.dischtime, a.deathtime,
                   ROW_NUMBER() OVER (PARTITION BY s.subject_id ORDER BY s.intime, s.stay_id) AS rn
            FROM mimiciv_icu.icustays s
            JOIN mimiciv_hosp.patients p ON s.subject_id = p.subject_id
            JOIN mimiciv_hosp.admissions a ON s.hadm_id = a.hadm_id
        )
        SELECT * FROM icu1 WHERE rn = 1 AND age >= 18 AND adm_yr_lo >= 2017
    """, conn)
    icu1["exit_time"] = np.minimum(icu1["dischtime"], icu1["deathtime"].fillna(icu1["dischtime"]))
    hadms = icu1["hadm_id"].unique().tolist()
    stays = icu1["stay_id"].unique().tolist()

    cur.execute("""
        SELECT DISTINCT e.hadm_id FROM mimiciv_ed.medrecon m JOIN mimiciv_ed.edstays e ON m.stay_id = e.stay_id
        WHERE e.hadm_id = ANY(%s)
          AND LOWER(COALESCE(m.name,'')) ~ '(famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|ranitidine|zantac|cimetidine|nizatidine|rabeprazole|dexlansoprazole)'
    """, (hadms,))
    ed_home = {r[0] for r in cur.fetchall()}

    cur.execute("""
        SELECT hadm_id, text FROM mimiciv_note.discharge
        WHERE hadm_id = ANY(%s) AND text ILIKE '%%medications on admission:%%'
          AND LOWER(text) ~ '(famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|ranitidine|zantac|cimetidine|nizatidine|rabeprazole|dexlansoprazole)'
    """, (hadms,))
    note_home = set()
    for hid, txt in cur.fetchall():
        m = HOME_SEC_RE.search(txt or "")
        if m and AS_RX_RE.search(m.group(1)):
            note_home.add(hid)

    cur.execute("""
        SELECT DISTINCT e.hadm_id FROM mimiciv_ed.diagnosis d JOIN mimiciv_ed.edstays e ON d.stay_id = e.stay_id
        WHERE e.hadm_id = ANY(%s)
          AND ((d.icd_version = 10 AND (d.icd_code ~ '^K2[5-8]' OR d.icd_code IN ('K920','K921','K922','I8501','I8511','K2211','K2271') OR d.icd_code ~ '^K29[0-9]1' OR d.icd_code ~ '^K31811'))
            OR (d.icd_version = 9 AND (d.icd_code ~ '^53[1-4]' OR d.icd_code ~ '^578' OR d.icd_code IN ('4560','45620','53082') OR d.icd_code ~ '^535[0-6]1')))
        UNION
        SELECT DISTINCT hadm_id FROM mimiciv_hosp.diagnoses_icd
        WHERE hadm_id = ANY(%s) AND seq_num = 1
          AND ((icd_version = 10 AND (icd_code ~ '^K2[5-8]' OR icd_code IN ('K920','K921','K922','I8501','I8511','K2211','K2271') OR icd_code ~ '^K29[0-9]1' OR icd_code ~ '^K31811'))
            OR (icd_version = 9 AND (icd_code ~ '^53[1-4]' OR icd_code ~ '^578' OR icd_code IN ('4560','45620','53082') OR icd_code ~ '^535[0-6]1')))
    """, (hadms, hadms))
    gib_hadms = {r[0] for r in cur.fetchall()}

    ppi_inf = pd.read_sql("""
        SELECT s.hadm_id, x.starttime FROM mimiciv_icu.inputevents x JOIN mimiciv_icu.icustays s ON x.stay_id = s.stay_id
        WHERE s.stay_id = ANY(%s) AND x.itemid = 225910 AND COALESCE(x.statusdescription,'') <> 'Rewritten' AND x.rate > 0
    """, conn, params=(stays,))
    cam_df = pd.read_sql("SELECT stay_id, charttime FROM mimiciv_icu.chartevents WHERE stay_id = ANY(%s) AND itemid = 228332 AND value = 'Positive'", conn, params=(stays,))

    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
    as_em = [r[0] for r in cur.fetchall() if AS_RX_RE.search(r[0])]
    cur.execute("SELECT itemid, label FROM mimiciv_icu.d_items WHERE linksto = 'inputevents' AND LOWER(label) ~ '(famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|ranitidine|zantac|cimetidine|nizatidine|rabeprazole|dexlansoprazole)'")
    icu_ids = [r[0] for r in cur.fetchall()]

    em_as = pd.read_sql("SELECT hadm_id, charttime AS t, medication, COALESCE(event_txt,'') AS event_txt FROM mimiciv_hosp.emar WHERE hadm_id = ANY(%s) AND medication = ANY(%s) AND charttime IS NOT NULL", conn, params=(hadms, as_em))
    icu_as = pd.read_sql("SELECT s.hadm_id, x.starttime AS t, d.label FROM mimiciv_icu.inputevents x JOIN mimiciv_icu.icustays s ON x.stay_id = s.stay_id JOIN mimiciv_icu.d_items d ON x.itemid = d.itemid WHERE s.stay_id = ANY(%s) AND x.itemid = ANY(%s) AND COALESCE(x.statusdescription,'') <> 'Rewritten' AND COALESCE(x.amount,0) > 0", conn, params=(stays, icu_ids))
    exit_map = icu1.set_index("hadm_id")["exit_time"]
    em_c = em_as[em_as["event_txt"].isin(ONT.mimic_given | ONT.mimic_infusion_cont) & em_as["medication"].apply(lambda m: classify_clinical_role(m) == "therapeutic")].copy()
    em_c["drug"] = em_c["medication"].apply(_cls_as)
    em_c = em_c[em_c["t"] <= em_c["hadm_id"].map(exit_map)][["hadm_id", "t", "drug"]]
    ic_c = icu_as.assign(drug=icu_as["label"].apply(_cls_as))
    ic_c = ic_c[ic_c["t"] <= ic_c["hadm_id"].map(exit_map)][["hadm_id", "t", "drug"]]
    asadm_c = pd.concat([em_c, ic_c], ignore_index=True)

    m = icu1[["subject_id", "hadm_id", "stay_id", "intime", "outtime"]].merge(asadm_c, on="hadm_id", how="inner")
    in_icu = m[(m["t"] >= m["intime"]) & (m["t"] <= m["outtime"])]
    ft = in_icu.groupby("stay_id")["t"].min().rename("t0").reset_index()
    at0 = in_icu.merge(ft, on="stay_id").query("t == t0")
    fa = at0.groupby("stay_id").agg(t0=("t0", "first"), n_d=("drug", "nunique"), drug=("drug", "min")).reset_index()
    fa["drug"] = np.where(fa["n_d"] == 1, fa["drug"], None)
    coh = icu1.merge(fa[["stay_id", "t0", "drug"]], on="stay_id", how="inner")
    coh = coh[coh["drug"].isin(["PPI", "FAM"]) & ~coh["hadm_id"].isin(gib_hadms) & ~coh["hadm_id"].isin(ed_home)].copy()
    pr_m = coh[["stay_id", "hadm_id", "t0"]].merge(asadm_c[["hadm_id", "t"]], on="hadm_id")
    pr_hit = set(pr_m[(pr_m["t"] < pr_m["t0"]) & (pr_m["t"] >= pr_m["t0"] - pd.Timedelta(hours=24))]["stay_id"])
    coh = coh[~coh["stay_id"].isin(pr_hit)].copy()
    cam_by = cam_df.groupby("stay_id")["charttime"].apply(np.array).to_dict()
    ppi_by = ppi_inf.groupby("hadm_id")["starttime"].apply(np.array).to_dict()
    keep = []
    for r in coh.itertuples():
        c_arr = cam_by.get(r.stay_id)
        if c_arr is not None and np.any(c_arr <= r.t0.to_datetime64()):
            keep.append(False); continue
        p_arr = ppi_by.get(r.hadm_id)
        if p_arr is not None:
            lo_t = (r.t0 - pd.Timedelta(hours=24)).to_datetime64()
            hi_t = r.t0.to_datetime64()
            if np.any((p_arr >= lo_t) & (p_arr <= hi_t)):
                keep.append(False); continue
        keep.append(True)
    coh_ed_only = coh[keep].copy()
    coh_strict = coh_ed_only[~coh_ed_only["hadm_id"].isin(note_home)].copy()
    n_dischnote_excl = len(coh_ed_only) - len(coh_strict)

    # Check selected creatinine storetime > t0 on coh_strict
    cur.execute("CREATE TEMP TABLE pg_temp.cstr (subject_id BIGINT, stay_id BIGINT, t0 TIMESTAMP);")
    buf = StringIO()
    coh_strict[["subject_id", "stay_id", "t0"]].to_csv(buf, index=False, header=False)
    buf.seek(0)
    cur.copy_from(buf, "cstr", sep=",")
    cur.execute("CREATE INDEX ON pg_temp.cstr(subject_id); ANALYZE pg_temp.cstr;")
    cur.execute("""
        WITH scr_l AS (
            SELECT DISTINCT ON (b.stay_id, b.t0) b.stay_id, b.t0, l.storetime
            FROM pg_temp.cstr b JOIN mimiciv_hosp.labevents l ON l.subject_id = b.subject_id
             AND l.itemid = 50912 AND l.valuenum > 0
             AND l.charttime BETWEEN b.t0 - INTERVAL '24 hours' AND b.t0
            ORDER BY b.stay_id, b.t0, l.charttime DESC, l.labevent_id DESC
        )
        SELECT COUNT(*) FROM scr_l WHERE storetime > t0
    """)
    n_scr_store_gt_t0 = int(cur.fetchone()[0])
    conn.close()

    # 2. NWICU retained current-admission GI bleeding exclusion count on NW_C_rx2mar_strict_prior_dx (89 stays)
    icu = pd.read_csv(NW_DIR / "nw_icu/icustays.csv.gz", usecols=["subject_id", "hadm_id", "stay_id", "first_careunit", "intime", "outtime"])
    pat = pd.read_csv(NW_DIR / "nw_hosp/patients.csv.gz", usecols=["subject_id", "anchor_age", "anchor_year"])
    adm = pd.read_csv(NW_DIR / "nw_hosp/admissions.csv.gz", usecols=["subject_id", "hadm_id", "admittime", "dischtime", "deathtime", "discharge_location", "hospital_expire_flag"])
    for c in ("intime", "outtime"):
        icu[c] = pd.to_datetime(icu[c], errors="coerce")
    for c in ("admittime", "dischtime", "deathtime"):
        adm[c] = pd.to_datetime(adm[c], errors="coerce")
    icu = icu[icu["first_careunit"].isin(ICU_UNITS_NW) & icu["intime"].notna() & (icu["outtime"] > icu["intime"])].copy()
    icu = icu.merge(pat, on="subject_id", how="inner")
    icu["age"] = icu["anchor_age"] + (icu["intime"].dt.year - icu["anchor_year"])
    nw_icu1 = icu.sort_values(["subject_id", "intime", "stay_id"]).drop_duplicates("subject_id", keep="first").copy()
    adm["died"] = adm["discharge_location"].fillna("").str.upper().str.startswith("EXPIRED") | (adm["hospital_expire_flag"].astype(str) == "1")
    adm["t_death"] = pd.NaT
    adm.loc[adm["died"], "t_death"] = np.minimum(adm.loc[adm["died"], "deathtime"].fillna(adm.loc[adm["died"], "dischtime"]), adm.loc[adm["died"], "dischtime"])
    adm["exit_t"] = adm["t_death"].fillna(adm["dischtime"])
    nw_icu1 = nw_icu1.merge(adm[["hadm_id", "admittime", "exit_t"]], on="hadm_id", how="inner")
    nw_hadms = set(nw_icu1["hadm_id"]); nw_subjs = set(nw_icu1["subject_id"])
    nw_exit = nw_icu1.set_index("hadm_id")["exit_t"]

    dx = pd.read_csv(NW_DIR / "nw_hosp/diagnoses_icd.csv.gz", usecols=["subject_id", "hadm_id", "seq_num", "icd_code"])
    dx = dx[dx["subject_id"].isin(nw_subjs) & dx["icd_code"].notna()].copy()
    dx["code"] = dx["icd_code"].astype(str).str.strip().str.replace(".", "", regex=False).str.upper()
    dx = dx.merge(adm[["hadm_id", "admittime"]], on="hadm_id", how="left")
    gib_nw = set(dx[(dx["seq_num"] == 1) & dx["code"].str.match(GI_RE_N)]["hadm_id"])
    dx_p = dx.merge(nw_icu1[["subject_id", "stay_id", "admittime"]].rename(columns={"admittime": "idx_adm"}), on="subject_id", how="inner")
    psy_prior = set(dx_p[(dx_p["admittime"] < dx_p["idx_adm"]) & dx_p["code"].str.match(PSY_RE_N)]["stay_id"])

    chunks = []
    for ch in pd.read_csv(NW_DIR / "nw_hosp/emar.csv.gz", usecols=["hadm_id", "charttime", "medication", "event_txt"], chunksize=2_000_000):
        s = ch[ch["hadm_id"].isin(nw_hadms) & (ch["event_txt"] == "Applied") & ch["medication"].notna()].copy()
        if len(s):
            s = s[s["medication"].str.contains(N_ALL_RE, na=False)]
            if len(s): chunks.append(s)
    em = pd.concat(chunks, ignore_index=True)
    em["t"] = pd.to_datetime(em["charttime"], errors="coerce")
    em = em[em["t"].notna() & (em["t"] <= em["hadm_id"].map(nw_exit))].copy()
    u = em["medication"].unique()
    em["cls"] = em["medication"].map({m: _cls_nw(m) for m in u})
    em["is_ther"] = em["medication"].map({m: (classify_clinical_role(m) == "therapeutic") for m in u})
    em = em[em["cls"].notna() & em["is_ther"]].copy()
    asx = em[em["cls"].isin(["PPI", "FAM", "OTH"])]
    m_nw = nw_icu1[["stay_id", "hadm_id", "intime", "outtime"]].merge(asx[["hadm_id", "t", "cls"]], on="hadm_id")
    in_nw = m_nw[(m_nw["t"] >= m_nw["intime"]) & (m_nw["t"] <= m_nw["outtime"])]
    ft_nw = in_nw.groupby("stay_id")["t"].min().rename("t0").reset_index()
    fa_nw = in_nw.merge(ft_nw, on="stay_id").query("t == t0").groupby("stay_id").agg(t0=("t0", "first"), n_c=("cls", "nunique"), fc=("cls", "min")).reset_index()
    fa_nw["fc"] = np.where(fa_nw["n_c"] == 1, fa_nw["fc"], "MIX")
    nw_c = nw_icu1.merge(fa_nw[["stay_id", "t0", "fc"]], on="stay_id")
    nw_c = nw_c[(nw_c["age"] >= 18) & nw_c["fc"].isin(["PPI", "FAM"]) & (nw_c["t0"] < nw_c["exit_t"]) & ~nw_c["stay_id"].isin(psy_prior)].copy()
    pr_nw = nw_c[["stay_id", "hadm_id", "t0"]].merge(asx[["hadm_id", "t"]], on="hadm_id")
    pr_nw_hit = set(pr_nw[(pr_nw["t"] < pr_nw["t0"]) & (pr_nw["t"] >= pr_nw["t0"] - pd.Timedelta(hours=24))]["stay_id"])
    ap_nw = nw_c[["stay_id", "hadm_id", "t0"]].merge(em[em["cls"].isin(["HAL", "OQ", "APO"])][["hadm_id", "t"]], on="hadm_id")
    ap_nw_hit = set(ap_nw[ap_nw["t"] <= ap_nw["t0"]]["stay_id"])
    nw_no_gib = nw_c[~nw_c["stay_id"].isin(pr_nw_hit | ap_nw_hit)].copy()
    nw_with_gib = nw_no_gib[~nw_no_gib["hadm_id"].isin(gib_nw)].copy()
    n_nw_gib_excl = len(nw_no_gib) - len(nw_with_gib)

    out = pd.DataFrame([{
        "m4_strict_n": len(coh_strict),
        "m4_strict_ed_only_n": len(coh_ed_only),
        "m4_dischnote_home_med_excl_n": n_dischnote_excl,
        "m4_scr_storetime_gt_t0_n": n_scr_store_gt_t0,
        "nw_strict_n": len(nw_with_gib),
        "nw_strict_no_gib_n": len(nw_no_gib),
        "nw_curr_adm_gib_excl_n": n_nw_gib_excl,
    }])
    out.to_csv(OUT_DIR / "NR3_2_PMC13825851_temporal_audit_qualifications.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
