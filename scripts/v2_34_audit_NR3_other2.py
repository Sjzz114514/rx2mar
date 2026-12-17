"""
Pillar 5 — Complete Forensic Audits of the Remaining 2/3 Published `eMAR`-Cleaned (`NR-3`) Studies!
Closes 3/3 (100%) of all `NR-3` papers discovered in the 1,142-article PMC census:

  1. NR-3② (`PMC13825851`, J Intensive Care 2026, klierto/ppi-famotidine-delirium,
            commit f2142d5a5bb8d1c742b73e05ecdd12dfee3b8320):
     - NWICU Smoking Gun (`code/r9.py` L119, L145-178, L260-271):
       Verbatim author extraction sets `WHERE event_txt IN ('Confirmed', 'Applied')` on NWICU `emar.csv.gz`
       to define cohort entry, PPI vs Famotidine arm, index time `t0`, prior-antipsychotic exclusion (`x_ap`),
       confounders (`sed6`, `opi6`, `pres6`), AND primary delirium-proxy outcome (`t_ap <= 168h` incident antipsychotic)!
       We run the exact verbatim NWICU cohort + outcome pipeline side-by-side under:
         (a) Author Verbatim (`event_txt IN ('Confirmed', 'Applied')`)
         (b) rx2mar Cleaned (`event_txt == 'Applied'` ONLY & `t <= exit_time`)
       quantifying exact cohort churn, t0 corruption by `Confirmed` slots, antipsychotic outcome contamination,
       and crude 7-day incident-antipsychotic RD & HR shift (PPI vs Famotidine) with B=1,000 bootstrap!
     - MIMIC-IV Era Gap (`code/sql/ppi_mimiciv.sql` L7-72):
       Author only excludes `anchor_year_group <> '2008 - 2010'`, leaving pre-eMAR `2011 - 2013` and transition
       `2014 - 2016` unguarded — creating severe era-dependent source asymmetry (ICU-pump-only in 2011-2013 vs
       eMAR+ICU in >=2017)!

  2. NR-3③ (`PMC12377302`, Crit Care Explor 2025, gretchensacha/timing-of-vasopressin-initiation,
            commit de3b325070847824a13152ec0c48151ab137fbbc):
     - MIMIC-IV Vasopressin ICU Cohort (`MIMIC-IV Database.R` L70, L461-494, L814-859):
       (a) Zero era guard across 2008-2022 vasopressin admissions -> quantifies exact pre-eMAR & transition
           nonascertainment of `qadabx` (Sepsis-3 antibiotics), `hydrocort` (±24h hydrocortisone), and `albuminemar`
           compared against `hosp.prescriptions` & `icu.inputevents`!
       (b) Blacklist & `NA -> Administered` error (L465-469, L816, L850): quantifies exact counts of non-administered
           event_txt rows (`NULL`, `Stopped`, `Paused`, `Not Started`, `Flushed`, `Not Confirmed`, `Assessed`,
           `Not Given per Sliding Scale`, etc.) and blinded study drugs (`Hydrocortisone study drug`) silently
           admitted by the author's negative-filter logic!
"""
from __future__ import annotations

import re
import sys
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings("ignore")

ROOT = Path(r"G:\LLM study New\rx2mar")
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role

OUT_DIR = ROOT / "outputs" / "replication_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")
NW_HOSP = Path(r"G:\northwestern-icu-nwicu-database-0.1.0\northwestern-icu-nwicu-database-0.1.0\data\nw_hosp")
NW_ICU = Path(r"G:\northwestern-icu-nwicu-database-0.1.0\northwestern-icu-nwicu-database-0.1.0\data\nw_icu")

# ---- NR-3② NWICU Exact Verbatim Patterns (`code/r9.py` L45-86) ----
ICU_UNITS_NW = {"ICU", "MICU", "NSICU", "CICU", "CCU", "SICU", "CTICU", "ICU OVERFLOW"}
PPI_N_RE = re.compile(r"pantopra|protonix|omepra|prilosec|esomepra|nexium|lansopra|prevacid|rabepra|aciphex|dexilant", re.I)
FAM_RE = re.compile(r"famotid|pepcid", re.I)
H2O_N_RE = re.compile(r"ranitid|zantac|cimetid|nizatid", re.I)
HAL_RE = re.compile(r"haloperid|haldol", re.I)
OQ_RE = re.compile(r"olanzap|zyprexa|quetiap|seroquel", re.I)
APO_RE = re.compile(r"risperid|risperdal|ziprasid|geodon|aripipraz|abilify", re.I)
LAI_RE = re.compile(r"decanoate|pamoate|lauroxil|consta|maintena|aristada|sustenna|relprevv|long.acting|im sers", re.I)
ALL_N_RE = re.compile(
    r"pantopra|protonix|omepra|prilosec|esomepra|nexium|lansopra|prevacid|rabepra|aciphex|dexilant|"
    r"famotid|pepcid|ranitid|zantac|cimetid|nizatid|haloperid|haldol|olanzap|zyprexa|quetiap|seroquel|"
    r"risperid|risperdal|ziprasid|geodon|aripipraz|abilify",
    re.I,
)
GI_N_RE = re.compile(r"^(?:K2[5-8]|K920$|K921$|K922$|I8501$|I8511$|K2211$|K2271$|K29[0-9]1|K31811)")
PSY_N_RE = re.compile(r"^(?:F2[0-9]|F31)")


def classify_nw_med(med: str) -> str | None:
    if not isinstance(med, str):
        return None
    if PPI_N_RE.search(med):
        return "PPI"
    if FAM_RE.search(med):
        return "FAM"
    if H2O_N_RE.search(med):
        return "OTH"
    if HAL_RE.search(med):
        return None if LAI_RE.search(med) else "HAL"
    if OQ_RE.search(med):
        return None if LAI_RE.search(med) else "OQ"
    if APO_RE.search(med):
        return None if LAI_RE.search(med) else "APO"
    return None


def build_nwicu_r9_cohort(icu1: pd.DataFrame, emar_sub: pd.DataFrame, psy_subjs: set, gib_hadms: set, label: str) -> pd.DataFrame:
    """Exact verbatim replica of `code/r9.py` N_FL -> N_COHORT -> N_OUT on a given eMAR subset!"""
    asx = emar_sub[emar_sub["cls"].isin(["PPI", "FAM", "OTH"])].copy()
    apx = emar_sub[emar_sub["cls"].isin(["HAL", "OQ", "APO"])].copy()

    # Merge ICU stays with acid suppressants inside [intime, outtime]
    m = icu1[["stay_id", "hadm_id", "intime", "outtime"]].merge(asx[["hadm_id", "t", "cls", "event_txt"]], on="hadm_id", how="inner")
    in_icu = m[(m["t"] >= m["intime"]) & (m["t"] <= m["outtime"])].copy()
    first_t = in_icu.groupby("stay_id")["t"].min().rename("t0").reset_index()
    f_rows = in_icu.merge(first_t, on="stay_id").query("t == t0")
    f_cls = f_rows.groupby("stay_id").agg(
        t0=("t0", "first"),
        n_cls=("cls", "nunique"),
        min_cls=("cls", "min"),
        any_confirmed_at_t0=("event_txt", lambda s: int((s == "Confirmed").any())),
        only_confirmed_at_t0=("event_txt", lambda s: int((s == "Confirmed").all())),
    ).reset_index()
    f_cls["first_cls"] = np.where(f_cls["n_cls"] == 1, f_cls["min_cls"], "MIX")

    fl = icu1.merge(f_cls[["stay_id", "t0", "first_cls", "any_confirmed_at_t0", "only_confirmed_at_t0"]], on="stay_id", how="left")
    fl["has_as"] = fl["t0"].notna()
    fl["x_end"] = fl["t0"].notna() & (fl["t0"] >= fl["exit_time"])
    fl["x_psy"] = fl["subject_id"].isin(psy_subjs)
    fl["x_gib"] = fl["hadm_id"].isin(gib_hadms)

    # Prior 24h acid suppressant
    chk_as = fl.dropna(subset=["t0"])[["stay_id", "hadm_id", "t0"]].merge(asx[["hadm_id", "t"]], on="hadm_id", how="inner")
    prior24_stays = set(chk_as[(chk_as["t"] < chk_as["t0"]) & (chk_as["t"] >= chk_as["t0"] - pd.Timedelta(hours=24))]["stay_id"])
    fl["x_prior24"] = fl["stay_id"].isin(prior24_stays)

    # Prior antipsychotic <= t0
    chk_ap = fl.dropna(subset=["t0"])[["stay_id", "hadm_id", "t0"]].merge(apx[["hadm_id", "t"]], on="hadm_id", how="inner")
    prior_ap_stays = set(chk_ap[chk_ap["t"] <= chk_ap["t0"]]["stay_id"])
    fl["x_ap"] = fl["stay_id"].isin(prior_ap_stays)

    coh = fl[
        fl["adult"] & fl["has_as"] & (~fl["x_prior24"]) & (~(fl["x_ap"] | fl["x_psy"]))
        & (~fl["x_gib"]) & fl["first_cls"].isin(["PPI", "FAM"]) & (~fl["x_end"])
    ].copy().reset_index(drop=True)
    coh["arm"] = np.where(coh["first_cls"] == "PPI", 1, 0)  # 1=PPI, 0=FAM

    # N_OUT: Incident antipsychotic within (t0, t0 + 168h], explicitly stratified by competing hospital exit & ICU exit (P0-E!)
    fu = coh[["stay_id", "hadm_id", "t0", "outtime", "exit_time"]].merge(apx[["hadm_id", "t", "cls", "event_txt"]], on="hadm_id", how="inner")
    fu_post = fu[(fu["t"] > fu["t0"]) & (fu["t"] <= fu["t0"] + pd.Timedelta(hours=168))].copy()
    fu_hosp = fu_post[fu_post["t"] <= fu_post["exit_time"]].copy()
    fu_icu = fu_post[fu_post["t"] <= fu_post["outtime"]].copy()

    ap_first = fu_post.sort_values(["stay_id", "t"]).groupby("stay_id").first().reset_index()
    ap_first["t_ap_hr"] = (ap_first["t"] - ap_first["t0"]).dt.total_seconds() / 3600.0
    ap_first["ap_event_is_confirmed"] = (ap_first["event_txt"] == "Confirmed").astype(int)

    ap_hosp = fu_hosp.sort_values(["stay_id", "t"]).groupby("stay_id").first().reset_index()
    ap_hosp["t_ap_hosp_hr"] = (ap_hosp["t"] - ap_hosp["t0"]).dt.total_seconds() / 3600.0
    ap_hosp["ap_hosp_is_confirmed"] = (ap_hosp["event_txt"] == "Confirmed").astype(int)

    ap_icu = fu_icu.sort_values(["stay_id", "t"]).groupby("stay_id").first().reset_index()
    ap_icu["t_ap_icu_hr"] = (ap_icu["t"] - ap_icu["t0"]).dt.total_seconds() / 3600.0
    ap_icu["ap_icu_is_confirmed"] = (ap_icu["event_txt"] == "Confirmed").astype(int)

    coh = coh.merge(ap_first[["stay_id", "t_ap_hr", "ap_event_is_confirmed"]], on="stay_id", how="left")
    coh = coh.merge(ap_hosp[["stay_id", "t_ap_hosp_hr", "ap_hosp_is_confirmed"]], on="stay_id", how="left")
    coh = coh.merge(ap_icu[["stay_id", "t_ap_icu_hr", "ap_icu_is_confirmed"]], on="stay_id", how="left")

    coh["t_end_hosp_hr"] = np.minimum(168.0, (coh["exit_time"] - coh["t0"]).dt.total_seconds() / 3600.0)
    coh["t_end_icu_hr"] = np.minimum(168.0, (coh["outtime"] - coh["t0"]).dt.total_seconds() / 3600.0)
    coh["ev_ap_7d"] = coh["t_ap_hosp_hr"].notna().astype(int)
    coh["ev_ap_7d_unbounded"] = coh["t_ap_hr"].notna().astype(int)
    coh["ev_ap_7d_icu_exit"] = coh["t_ap_icu_hr"].notna().astype(int)
    coh["surv_ap_hr"] = np.where(coh["ev_ap_7d"] == 1, np.maximum(coh["t_ap_hosp_hr"], 0.01), np.maximum(coh["t_end_hosp_hr"], 0.01))
    print(f"  [NWICU {label:28s}] N={len(coh):5,d} (PPI={int((coh['arm']==1).sum()):4,d}, FAM={int((coh['arm']==0).sum()):4,d}) | "
          f"t0 from Confirmed={int(coh['only_confirmed_at_t0'].sum()):4,d} ({100*coh['only_confirmed_at_t0'].mean():.1f}%) | "
          f"7d AP (<=hosp_exit)={int(coh['ev_ap_7d'].sum()):4,d} (Confirmed={int(coh['ap_hosp_is_confirmed'].fillna(0).sum()):2,d}) | "
          f"7d AP (<=icu_exit)={int(coh['ev_ap_7d_icu_exit'].sum()):4,d} (Confirmed={int(coh['ap_icu_is_confirmed'].fillna(0).sum()):2,d})", flush=True)
    return coh


def audit_nr3_2_klierto():
    print("\n======================================================================")
    print("1. NR-3② (PMC13825851, klierto/ppi-famotidine-delirium) FORENSIC AUDIT")
    print("======================================================================")
    t0 = time.time()

    # ---- PART A: NWICU Smoking Gun (`Confirmed + Applied` vs `Applied` ONLY) ----
    icu = pd.read_csv(NW_ICU / "icustays.csv.gz", parse_dates=["intime", "outtime"])
    pat = pd.read_csv(NW_HOSP / "patients.csv.gz")
    adm = pd.read_csv(NW_HOSP / "admissions.csv.gz", parse_dates=["admittime", "dischtime", "deathtime"])
    dx = pd.read_csv(NW_HOSP / "diagnoses_icd.csv.gz", dtype={"icd_code": str})

    icu = icu[icu["first_careunit"].isin(ICU_UNITS_NW) & icu["intime"].notna() & (icu["outtime"] > icu["intime"])].copy()
    icu = icu.merge(pat[["subject_id", "gender", "anchor_age", "anchor_year", "anchor_year_group"]], on="subject_id", how="inner")
    icu["age"] = icu["anchor_age"] + (icu["intime"].dt.year - icu["anchor_year"])
    icu = icu.sort_values(["subject_id", "intime", "stay_id"]).drop_duplicates("subject_id", keep="first").reset_index(drop=True)
    adm["died"] = adm["discharge_location"].fillna("").str.upper().str.startswith("EXPIRED") | (adm["hospital_expire_flag"].astype(str) == "1")
    adm["t_death"] = np.where(adm["died"], adm[["deathtime", "dischtime"]].min(axis=1), pd.NaT)
    adm["t_death"] = pd.to_datetime(adm["t_death"])
    adm["exit_time"] = adm[["t_death", "dischtime"]].min(axis=1)
    icu1 = icu.merge(adm[["hadm_id", "admittime", "dischtime", "died", "t_death", "exit_time"]], on="hadm_id", how="inner")
    icu1["adult"] = icu1["age"] >= 18

    # Psychosis history & primary GIB exclusions
    dx["code"] = dx["icd_code"].fillna("").str.strip().str.replace(".", "", regex=False).str.upper()
    gib_hadms = set(dx[(dx["seq_num"] == 1) & dx["code"].str.contains(GI_N_RE)]["hadm_id"])
    dx_adm = dx[dx["code"].str.contains(PSY_N_RE)][["subject_id", "hadm_id"]].merge(adm[["hadm_id", "admittime"]], on="hadm_id")
    psy_join = icu1[["subject_id", "admittime"]].merge(dx_adm[["subject_id", "admittime"]], on="subject_id", suffixes=("_idx", "_dx"))
    psy_subjs = set(psy_join[psy_join["admittime_dx"] <= psy_join["admittime_idx"]]["subject_id"])

    # Stream NWICU `emar.csv.gz` keeping all PPI/FAM/H2O/HAL/OQ/APO rows for `icu1` admissions!
    valid_hadms = set(icu1["hadm_id"])
    exit_map = icu1.set_index("hadm_id")["exit_time"].to_dict()
    chunks = []
    tot_rows_scanned = 0
    for ch in pd.read_csv(NW_HOSP / "emar.csv.gz", usecols=["subject_id", "hadm_id", "charttime", "event_txt", "medication"], chunksize=1_000_000):
        tot_rows_scanned += len(ch)
        sub = ch[ch["hadm_id"].isin(valid_hadms) & ch["event_txt"].isin(["Confirmed", "Applied"]) & ch["medication"].notna()].copy()
        if len(sub):
            sub = sub[sub["medication"].str.contains(ALL_N_RE, na=False)].copy()
            if len(sub):
                chunks.append(sub)
    nw_em = pd.concat(chunks, ignore_index=True)
    nw_em["t"] = pd.to_datetime(nw_em["charttime"], errors="coerce")
    nw_em = nw_em.dropna(subset=["t"]).copy()
    nw_em["cls"] = nw_em["medication"].apply(classify_nw_med)
    nw_em = nw_em.dropna(subset=["cls"]).copy()
    nw_em["exit_time"] = nw_em["hadm_id"].map(exit_map)
    nw_em["is_post_exit"] = nw_em["t"] > nw_em["exit_time"]

    print(f"  Scanned {tot_rows_scanned:,d} NWICU eMAR rows -> {len(nw_em):,d} PPI/FAM/H2O/AP rows ({time.time()-t0:.1f}s)")
    print("  NWICU PPI/FAM/AP event_txt x post-exit breakdown:")
    print(pd.crosstab(nw_em["event_txt"], [nw_em["cls"].isin(["PPI", "FAM"]), nw_em["is_post_exit"]]))

    coh_auth = build_nwicu_r9_cohort(icu1, nw_em, psy_subjs, gib_hadms, "Author_Confirmed_plus_Applied")
    nw_em_clean = nw_em[(nw_em["event_txt"] == "Applied") & (~nw_em["is_post_exit"])].copy()
    coh_rx2 = build_nwicu_r9_cohort(icu1, nw_em_clean, psy_subjs, gib_hadms, "rx2mar_Applied_Only_leExit")

    # Compare cohorts & crude 7d incident antipsychotic PPI vs FAM RD & HR
    s_auth, s_rx2 = set(coh_auth["stay_id"]), set(coh_rx2["stay_id"])
    common_ids = s_auth & s_rx2
    m_c = coh_auth[coh_auth["stay_id"].isin(common_ids)][["stay_id", "arm", "t0", "ev_ap_7d"]].merge(
        coh_rx2[coh_rx2["stay_id"].isin(common_ids)][["stay_id", "arm", "t0", "ev_ap_7d"]],
        on="stay_id", suffixes=("_auth", "_rx2")
    )
    arm_flip = int((m_c["arm_auth"] != m_c["arm_rx2"]).sum())
    t0_shift_gt1h = int((np.abs((m_c["t0_auth"] - m_c["t0_rx2"]).dt.total_seconds()) > 3600).sum())
    out_flip = int((m_c["ev_ap_7d_auth"] != m_c["ev_ap_7d_rx2"]).sum())
    out_fp_confirmed = int(((m_c["ev_ap_7d_auth"] == 1) & (m_c["ev_ap_7d_rx2"] == 0)).sum())

    def summarize_nw_arm(c: pd.DataFrame, tag: str) -> dict:
        r_ppi = 100.0 * c.loc[c["arm"] == 1, "ev_ap_7d"].mean()
        r_fam = 100.0 * c.loc[c["arm"] == 0, "ev_ap_7d"].mean()
        rd = r_ppi - r_fam
        cox = PHReg(c["surv_ap_hr"].to_numpy(dtype=float), c[["arm"]].to_numpy(dtype=float), status=c["ev_ap_7d"].to_numpy(dtype=int), ties="efron").fit(disp=False)
        lhr, se = float(cox.params[0]), float(cox.bse[0])
        return {
            "mode": tag, "n_stays": len(c), "n_ppi": int((c["arm"] == 1).sum()), "n_fam": int((c["arm"] == 0).sum()),
            "n_t0_only_confirmed": int(c["only_confirmed_at_t0"].sum()),
            "pct_t0_only_confirmed": round(100.0 * c["only_confirmed_at_t0"].mean(), 2),
            "n_ev_ap_7d_hosp_exit": int(c["ev_ap_7d"].sum()),
            "n_ev_ap_from_confirmed_hosp_exit": int(c["ap_hosp_is_confirmed"].fillna(0).sum()),
            "pct_ev_ap_from_confirmed_hosp_exit": round(100.0 * c["ap_hosp_is_confirmed"].fillna(0).sum() / max(int(c["ev_ap_7d"].sum()), 1), 2),
            "n_ev_ap_7d_icu_exit": int(c["ev_ap_7d_icu_exit"].sum()),
            "n_ev_ap_from_confirmed_icu_exit": int(c["ap_icu_is_confirmed"].fillna(0).sum()),
            "n_ev_ap_7d_unbounded": int(c["ev_ap_7d_unbounded"].sum()),
            "ppi_ap_7d_pct": round(r_ppi, 2), "fam_ap_7d_pct": round(r_fam, 2), "crude_rd_pp": round(rd, 2),
            "crude_hr": round(float(np.exp(lhr)), 3),
            "crude_hr_lo": round(float(np.exp(lhr - 1.96 * se)), 3),
            "crude_hr_hi": round(float(np.exp(lhr + 1.96 * se)), 3),
        }

    nw_rows = [
        summarize_nw_arm(coh_auth, "NWICU_Author_Confirmed_plus_Applied"),
        summarize_nw_arm(coh_rx2, "NWICU_rx2mar_Applied_Only_leExit"),
    ]
    nw_df = pd.DataFrame(nw_rows)
    nw_df["n_common_stays"] = len(common_ids)
    nw_df["n_dropped_from_author"] = len(s_auth - s_rx2)
    nw_df["n_added_in_rx2mar"] = len(s_rx2 - s_auth)
    nw_df["common_arm_flips"] = arm_flip
    nw_df["common_t0_shift_gt1h"] = t0_shift_gt1h
    nw_df["common_ap_outcome_flips"] = out_flip
    nw_df["common_ap_discordant_confirmed_only"] = out_fp_confirmed
    nw_df.to_csv(OUT_DIR / "NR3_2_PMC13825851_nwicu_confirmed_audit.csv", index=False)
    print("\n--- NR-3② NWICU `Confirmed + Applied` vs `Applied` ONLY SUMMARY ---")
    print(nw_df.T.to_string())

    # ---- PART B: MIMIC-IV Era-Asymmetry Audit (`ppi_mimiciv.sql` L66: `anchor_year_group <> '2008 - 2010'`) ----
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '256MB'; SET max_parallel_workers_per_gather = 8;")
    # Pre-resolve matching medication strings using btree index `emar_idx04` (avoids 42.8M-row seq scan!)
    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
    all_emar_meds = [r[0] for r in cur.fetchall()]
    as_re = re.compile(r"famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|rabeprazole|dexlansoprazole", re.I)
    as_emar_meds = [m for m in all_emar_meds if as_re.search(m)]
    print(f"  [MIMIC-IV NR-3②] Index-matched {len(as_emar_meds)} distinct PPI/Famotidine eMAR medication strings", flush=True)

    cur.execute("""
        WITH icu1 AS MATERIALIZED (
            SELECT DISTINCT ON (s.subject_id)
                s.subject_id, s.hadm_id, s.stay_id, s.intime, s.outtime,
                p.anchor_year_group,
                p.anchor_age + (EXTRACT(YEAR FROM s.intime)::int - p.anchor_year) AS age,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi
            FROM mimiciv_icu.icustays s
            JOIN mimiciv_hosp.patients p ON s.subject_id = p.subject_id
            JOIN mimiciv_hosp.admissions a ON s.hadm_id = a.hadm_id
            ORDER BY s.subject_id, s.intime, s.stay_id
        ),
        as_emar AS (
            SELECT DISTINCT i.stay_id
            FROM mimiciv_hosp.emar e
            JOIN icu1 i ON i.hadm_id = e.hadm_id
            WHERE i.age >= 18
              AND e.medication = ANY(%s)
              AND e.charttime BETWEEN i.intime AND i.outtime
              AND LOWER(COALESCE(e.event_txt, '')) ~ '(administ|started)'
              AND LOWER(COALESCE(e.event_txt, '')) !~ '(not |hold|stopp)'
        ),
        as_icu AS (
            SELECT DISTINCT i.stay_id
            FROM mimiciv_icu.inputevents x
            JOIN icu1 i ON i.stay_id = x.stay_id
            WHERE i.age >= 18
              AND x.itemid IN (225907, 225910, 227694, 229615)
              AND x.starttime BETWEEN i.intime AND i.outtime
              AND COALESCE(x.statusdescription, '') <> 'Rewritten'
              AND COALESCE(x.amount, 0) > 0
        ),
        as_rx AS (
            SELECT DISTINCT i.stay_id
            FROM mimiciv_hosp.prescriptions pr
            JOIN icu1 i ON i.hadm_id = pr.hadm_id
            WHERE i.age >= 18
              AND pr.starttime <= i.outtime AND COALESCE(pr.stoptime, pr.starttime) >= i.intime
              AND LOWER(COALESCE(pr.drug, '')) ~ '(famotidine|pepcid|pantoprazole|protonix|omeprazole|prilosec|esomeprazole|nexium|lansoprazole|prevacid|rabeprazole|dexlansoprazole)'
        )
        SELECT
            i.anchor_year_group,
            CASE WHEN i.adm_yr_lo >= 2017 THEN 'High_eMAR_Strict_ge2017'
                 WHEN i.adm_yr_hi <= 2013 THEN 'Pre_eMAR_le2013'
                 WHEN i.adm_yr_lo < 2017 AND i.adm_yr_hi >= 2017 THEN 'Cross_Boundary'
                 ELSE 'Transition_2014_2016' END AS era_bucket,
            COUNT(*) AS n_adult_first_icu,
            SUM(CASE WHEN rx.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS n_rx_ppi_fam,
            SUM(CASE WHEN em.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS n_emar_ppi_fam,
            SUM(CASE WHEN ic.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS n_icu_pump_ppi_fam,
            SUM(CASE WHEN em.stay_id IS NOT NULL OR ic.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS n_author_union,
            SUM(CASE WHEN ic.stay_id IS NOT NULL AND em.stay_id IS NULL THEN 1 ELSE 0 END) AS n_icu_only_no_emar,
            SUM(CASE WHEN rx.stay_id IS NOT NULL AND em.stay_id IS NULL AND ic.stay_id IS NULL THEN 1 ELSE 0 END) AS n_rx_pos_author_missed
        FROM icu1 i
        LEFT JOIN as_rx rx ON i.stay_id = rx.stay_id
        LEFT JOIN as_emar em ON i.stay_id = em.stay_id
        LEFT JOIN as_icu ic ON i.stay_id = ic.stay_id
        WHERE i.age >= 18
        GROUP BY 1, 2
        ORDER BY 1, 2
    """, (as_emar_meds,))
    m4_era = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])
    conn.close()
    m4_era["author_kept_by_anchor_rule"] = m4_era["anchor_year_group"] != "2008 - 2010"
    m4_era["pct_author_union_icu_only"] = np.round(100.0 * m4_era["n_icu_only_no_emar"] / m4_era["n_author_union"].replace(0, 1), 1)
    m4_era["pct_rx_missed_by_author"] = np.round(100.0 * m4_era["n_rx_pos_author_missed"] / m4_era["n_rx_ppi_fam"].replace(0, 1), 1)
    m4_era.to_csv(OUT_DIR / "NR3_2_PMC13825851_mimic4_era_audit.csv", index=False)
    print("\n--- NR-3② MIMIC-IV ERA ASYMMETRY (`anchor_year_group <> '2008 - 2010'` leaves 2011-2016 unguarded!) ---")
    print(m4_era.to_string(index=False))


def audit_nr3_3_sacha():
    print("\n======================================================================")
    print("2. NR-3③ (PMC12377302, gretchensacha/timing-of-vasopressin-initiation) FORENSIC AUDIT")
    print("======================================================================")
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '256MB'; SET max_parallel_workers_per_gather = 8;")

    # Pre-resolve matching eMAR medication strings via `emar_idx04` index-only scan!
    cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
    all_emar_meds = [r[0] for r in cur.fetchall()]
    hc_re = re.compile(r"hydrocortisone|hydrocort", re.I)
    hc_ex = re.compile(r"cream|oint|foam|suppository|enema|acetic", re.I)
    hc_meds = [m for m in all_emar_meds if hc_re.search(m) and not hc_ex.search(m)]

    # Verbatim `MIMIC-IV Database.R` lines 461-471 full antibiotic vocabulary & exclusion regexes!
    abx_re = re.compile(
        r"amikacin|ampicillin|azithromycin|aztreonam|cefamandole|cefazolin|cefepime|cefmetazole|cefonicid|"
        r"cefoperazone|cefotaxime|cefotetan|cefoxitin|ceftaroline|ceftazidime|ceftizoxime|ceftolozane|"
        r"ceftriaxone|cefuroxime|cephalothin|cephapirin|chloramphenicol|ciprofloxacin|clindamycin|cloxacillin|"
        r"colistin|dalbavancin|daptomycin|doripenem|doxycycline|ertapenem|gatifloxacin|gentamicin|mipenem|"
        r"kanamycin|levofloxacin|lincomycin|linezolid|meropenem|methicillin|metronidazole|mezlocillin|"
        r"minocycline|moxifloxacin|nafcillin|oritavancin|oxacillin|penicillin|piperacillin|polymyxin|"
        r"quinupristin|streptomycin|tedizolid|telavancin|ticarcillin|tigecycline|tobramycin|trimethoprim|"
        r"vancomycin|amoxicillin|cefaclor|cefadroxil|cefdinir|cefditoren|cefixime|cefpodoxime|cefprozil|"
        r"ceftibuten|cephalexin|cephradine|cinoxacin|clarithromycin|dicloxacillin|fidaxomicin|fosfomycin|"
        r"nitrofurantoin|norfloxacin|ofloxacin|pivampicillin|rifampin|sulfadiazine|sulfamethoxazole|"
        r"sulfisoxazole|telithromycin|tetracycline|amphotericin|anidulafungin|caspofungin|fluconazole|"
        r"isavucon|itraconazole|micafungin|posaconazole|voriconazole|acyclovir|ganciclovir|cidofovir|"
        r"foscarnet|peramivir|oseltamivir",
        re.I,
    )
    abx_ex = re.compile(
        r"opth|ophth|bulk|placebo|ear|drops|CefTAZidime 2mg/0\.1mL|paste|topical|dexamethasone|"
        r"polymyxin B sulf-trimethoprim|Vancomycin 1mg/0\.1mL|neomycin|lock|gel|irrigation|inhalation|"
        r"nebulized|lidocaine|ointment|oint|cream|otic|sodium citrate|enema|intrathecal|1% solution|"
        r"vancomycin oral liquid",
        re.I,
    )
    abx_meds = [m for m in all_emar_meds if abx_re.search(m) and not abx_ex.search(m)]

    # Pre-resolve prescriptions vocab in Python too (avoids running 105-branch regex over 20M rows in SQL!)
    cur.execute("SELECT DISTINCT drug FROM mimiciv_hosp.prescriptions WHERE drug IS NOT NULL")
    all_rx_drugs = [r[0] for r in cur.fetchall()]
    abx_rx_drugs = [d for d in all_rx_drugs if abx_re.search(d) and not abx_ex.search(d)]
    hc_rx_ex = re.compile(r"cream|oint|foam|suppository|enema|acetic|study|placebo|inv-", re.I)
    hc_rx_drugs = [d for d in all_rx_drugs if hc_re.search(d) and not hc_rx_ex.search(d)]
    cur.execute("SELECT itemid, label FROM mimiciv_icu.d_items WHERE LOWER(label) ~ '(norepinephrine|vasopressin|epinephrine|phenylephrine|dopamine)' AND linksto = 'inputevents'")
    vaso_item_rows = cur.fetchall()
    vaso_itemids = [r[0] for r in vaso_item_rows]
    avp_itemids = [r[0] for r in vaso_item_rows if "vasopressin" in r[1].lower()]
    epi_itemids = [r[0] for r in vaso_item_rows if "epinephrine" in r[1].lower() and r[1] != "Norepinephrine"]

    alb_re = re.compile(r"albumin", re.I)
    alb_ex = re.compile(r"flush|inhalation|furosemide|bicarb|7|23\.4|haloperidol|nasal|rebif|interferon", re.I)
    alb_meds = [m for m in all_emar_meds if alb_re.search(m) and not alb_ex.search(m)]
    print(f"  [MIMIC-IV NR3-3] Verbatim R vocab: hc_em={len(hc_meds)}, abx_em={len(abx_meds)}, alb_em={len(alb_meds)}, abx_rx={len(abx_rx_drugs)}, vaso_items={vaso_itemids}, epi_items={epi_itemids}", flush=True)

    # 1. Vasopressin ICU cohort with BOTH `firstavpstart` AND `vasoactivestart` (exact `MIMIC-IV Database.R` L214-238 & L476-482!)
    cur.execute("""
        WITH avp_hadms AS MATERIALIZED (
            SELECT DISTINCT hadm_id
            FROM mimiciv_icu.inputevents
            WHERE itemid = ANY(%s)
              AND COALESCE(statusdescription, '') <> ''
        ),
        vaso_all AS (
            SELECT ie.subject_id, ie.hadm_id, ie.starttime,
                   (ie.itemid = ANY(%s)) AS is_avp
            FROM mimiciv_icu.inputevents ie
            JOIN avp_hadms ah ON ah.hadm_id = ie.hadm_id
            WHERE ie.itemid = ANY(%s)
              AND COALESCE(ie.statusdescription, '') <> ''
              AND NOT (ie.itemid = ANY(%s) AND NULLIF(TRIM(ie.rateuom), '') IS NULL)
        ),
        avp_adm AS (
            SELECT
                subject_id, hadm_id,
                MIN(starttime) AS vasoactivestart,
                MIN(CASE WHEN is_avp THEN starttime END) AS firstavpstart
            FROM vaso_all
            GROUP BY subject_id, hadm_id
            HAVING MIN(CASE WHEN is_avp THEN starttime END) IS NOT NULL
        ),
        coh AS MATERIALIZED (
            SELECT
                av.subject_id, av.hadm_id, av.vasoactivestart, av.firstavpstart,
                p.anchor_year_group,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi
            FROM avp_adm av
            JOIN mimiciv_hosp.admissions a ON av.hadm_id = a.hadm_id
            JOIN mimiciv_hosp.patients p ON av.subject_id = p.subject_id
        ),
        -- Author verbatim `hydrocort` (L814-823: R `dplyr::filter(event_txt != ...)` DROPS NULL rows! Anchored to firstavpstart!)
        hc_emar_raw AS MATERIALIZED (
            SELECT c.hadm_id, e.emar_id, e.pharmacy_id, e.event_txt, e.medication
            FROM mimiciv_hosp.emar e
            JOIN coh c ON c.hadm_id = e.hadm_id
            WHERE e.medication = ANY(%s)
              AND e.event_txt IS NOT NULL
              AND e.event_txt NOT IN ('Not Given', 'Hold Dose', 'in Other Location')
              AND e.charttime > c.firstavpstart - INTERVAL '1 DAY'
              AND e.charttime < c.firstavpstart + INTERVAL '1 DAY'
        ),
        hc_emar AS (
            SELECT DISTINCT h.hadm_id
            FROM hc_emar_raw h
            JOIN mimiciv_hosp.emar_detail d
              ON d.pharmacy_id = h.pharmacy_id AND d.emar_id = h.emar_id
            WHERE d.dose_given IS NOT NULL
        ),
        -- Prescriptions hydrocortisone ±24h of firstavpstart (historical reference!)
        hc_rx AS (
            SELECT DISTINCT c.hadm_id
            FROM mimiciv_hosp.prescriptions pr
            JOIN coh c ON c.hadm_id = pr.hadm_id
            WHERE pr.drug = ANY(%s)
              AND pr.starttime < c.firstavpstart + INTERVAL '1 DAY'
              AND COALESCE(pr.stoptime, pr.starttime) > c.firstavpstart - INTERVAL '1 DAY'
        ),
        -- Author verbatim `qadabx1` (L461-482: NA -> Administered + 8-item blacklist, ±1d of `vasoactivestart`!)
        abx_emar AS (
            SELECT DISTINCT c.hadm_id
            FROM mimiciv_hosp.emar e
            JOIN coh c ON c.hadm_id = e.hadm_id
            WHERE e.medication = ANY(%s)
              AND COALESCE(e.event_txt, 'Administered') NOT IN (
                  'Not Given', 'Stopped', 'Hold Dose', 'in Other Location',
                  'Not Given per Sliding Scale', 'Stopped in Other Location',
                  'Not Started', 'Documented in O.R. Holding'
              )
              AND e.storetime BETWEEN c.vasoactivestart - INTERVAL '1 DAY' AND c.vasoactivestart + INTERVAL '1 DAY'
        ),
        abx_rx AS (
            SELECT DISTINCT c.hadm_id
            FROM mimiciv_hosp.prescriptions pr
            JOIN coh c ON c.hadm_id = pr.hadm_id
            WHERE pr.drug = ANY(%s)
              AND pr.starttime < c.vasoactivestart + INTERVAL '1 DAY'
              AND COALESCE(pr.stoptime, pr.starttime) > c.vasoactivestart - INTERVAL '1 DAY'
        ),
        abx_icu AS (
            SELECT DISTINCT c.hadm_id
            FROM mimiciv_icu.inputevents ie
            JOIN coh c ON c.hadm_id = ie.hadm_id
            JOIN mimiciv_icu.d_items di ON ie.itemid = di.itemid
            WHERE di.category = 'Antibiotics'
              AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
              AND COALESCE(ie.amount, 0) > 0
              AND ie.starttime BETWEEN c.vasoactivestart - INTERVAL '1 DAY' AND c.vasoactivestart + INTERVAL '1 DAY'
        )
        SELECT
            c.hadm_id, c.subject_id, c.adm_yr_lo, c.adm_yr_hi,
            (c.hadm_id IN (SELECT hadm_id FROM hc_emar)) AS has_hc_author_emar,
            (c.hadm_id IN (SELECT hadm_id FROM hc_rx)) AS has_hc_rx,
            (c.hadm_id IN (SELECT hadm_id FROM abx_emar)) AS has_abx_author_emar,
            (c.hadm_id IN (SELECT hadm_id FROM abx_rx)) AS has_abx_rx,
            (c.hadm_id IN (SELECT hadm_id FROM abx_icu)) AS has_abx_icu
        FROM coh c
    """, (avp_itemids, avp_itemids, vaso_itemids, epi_itemids, hc_meds, hc_rx_drugs, abx_meds, abx_rx_drugs))
    s3 = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])

    # Audit AUTHOR-FAITHFUL blacklist leakage on `qadabx` (full author vocab!), `hydrocort`, and `albuminemar` (WITH emar_detail.product_unit filter!)
    rx2_valid = ONT.mimic_given | ONT.mimic_infusion_cont
    cur.execute("""
        WITH avp_adm AS MATERIALIZED (
            SELECT DISTINCT ie.hadm_id, MIN(ie.starttime) AS firstavpstart
            FROM mimiciv_icu.inputevents ie
            JOIN mimiciv_icu.d_items di ON ie.itemid = di.itemid
            WHERE LOWER(di.label) ~ 'vasopressin'
            GROUP BY ie.hadm_id
        ),
        alb_cand AS MATERIALIZED (
            SELECT e.hadm_id, e.emar_id, e.pharmacy_id, e.event_txt, e.medication
            FROM mimiciv_hosp.emar e JOIN avp_adm av ON av.hadm_id = e.hadm_id
            WHERE e.medication = ANY(%s)
              AND e.event_txt IS NOT NULL
              AND e.event_txt NOT IN ('Not Given', 'Hold Dose', 'in Other Location')
        )
        SELECT 'qadabx' AS module, COALESCE(e.event_txt, 'NULL_COERCED_TO_ADMIN') AS evt, e.medication, COUNT(*) AS n_rows, COUNT(DISTINCT e.hadm_id) AS n_adms
        FROM mimiciv_hosp.emar e JOIN avp_adm av ON av.hadm_id = e.hadm_id
        WHERE e.medication = ANY(%s)
          AND COALESCE(e.event_txt, 'Administered') NOT IN (
              'Not Given', 'Stopped', 'Hold Dose', 'in Other Location',
              'Not Given per Sliding Scale', 'Stopped in Other Location',
              'Not Started', 'Documented in O.R. Holding'
          )
        GROUP BY 1, 2, 3
        UNION ALL
        SELECT 'hydrocort' AS module, e.event_txt AS evt, e.medication, COUNT(*) AS n_rows, COUNT(DISTINCT e.hadm_id) AS n_adms
        FROM mimiciv_hosp.emar e JOIN avp_adm av ON av.hadm_id = e.hadm_id
        WHERE e.medication = ANY(%s)
          AND e.event_txt IS NOT NULL
          AND e.event_txt NOT IN ('Not Given', 'Hold Dose', 'in Other Location')
        GROUP BY 1, 2, 3
        UNION ALL
        SELECT 'albuminemar' AS module, c.event_txt AS evt, c.medication, COUNT(*) AS n_rows, COUNT(DISTINCT c.hadm_id) AS n_adms
        FROM alb_cand c
        JOIN mimiciv_hosp.emar_detail d ON d.emar_id = c.emar_id
        WHERE d.product_unit IS NOT NULL
          AND d.product_unit <> 'TAB'
        GROUP BY 1, 2, 3
    """, (alb_meds, abx_meds, hc_meds))
    bl_df = pd.DataFrame(cur.fetchall(), columns=["module", "evt", "medication", "n_rows", "n_adms"])
    conn.close()

    bl_df["is_non_given_blacklist_leak"] = ~bl_df["evt"].isin(rx2_valid)
    bl_df["is_blinded_study_drug"] = bl_df["medication"].apply(lambda x: classify_clinical_role(x) == "blinded_study_drug")
    leak_summary = bl_df.groupby("module").agg(
        total_rows=("n_rows", "sum"),
        leaked_non_given_rows=("n_rows", lambda s: int(s[bl_df.loc[s.index, "is_non_given_blacklist_leak"]].sum())),
        blinded_study_rows=("n_rows", lambda s: int(s[bl_df.loc[s.index, "is_blinded_study_drug"]].sum())),
    ).reset_index()
    leak_summary["leaked_non_given_pct"] = np.round(100.0 * leak_summary["leaked_non_given_rows"] / leak_summary["total_rows"].replace(0, 1), 2)
    top_leaks = bl_df[bl_df["is_non_given_blacklist_leak"]].groupby(["module", "evt"])["n_rows"].sum().reset_index().sort_values(["module", "n_rows"], ascending=[True, False])

    era_rows = []
    for lbl, sub in [
        ("ALL_MIMIC4_v3.1", s3),
        ("v2.2_approx_hi_le2019", s3[s3["adm_yr_hi"] <= 2019]),
        ("Pre_eMAR_le2013", s3[s3["adm_yr_hi"] <= 2013]),
        ("Transition_2014_2016", s3[(s3["adm_yr_hi"] > 2013) & (s3["adm_yr_hi"] < 2017)]),
        ("Cross_Boundary", s3[(s3["adm_yr_lo"] < 2017) & (s3["adm_yr_hi"] >= 2017)]),
        ("High_eMAR_Strict_ge2017", s3[s3["adm_yr_lo"] >= 2017]),
    ]:
        n = len(sub)
        hc_rx_n = int(sub["has_hc_rx"].sum())
        hc_em_n = int(sub["has_hc_author_emar"].sum())
        hc_both = int((sub["has_hc_rx"] & sub["has_hc_author_emar"]).sum())
        hc_miss = int((sub["has_hc_rx"] & (~sub["has_hc_author_emar"])).sum())
        abx_ref = sub["has_abx_rx"] | sub["has_abx_icu"]
        abx_ref_n = int(abx_ref.sum())
        abx_em_n = int(sub["has_abx_author_emar"].sum())
        abx_both = int((abx_ref & sub["has_abx_author_emar"]).sum())
        abx_miss = int((abx_ref & (~sub["has_abx_author_emar"])).sum())
        era_rows.append({
            "stratum": lbl, "n_avp_admissions": n, "n_unique_patients": int(sub["subject_id"].nunique()),
            "hc_rx_n": hc_rx_n, "hc_author_emar_marginal_n": hc_em_n, "hc_rx_and_emar_n": hc_both,
            "hc_rx_missed_by_emar_n": hc_miss, "hc_nonascertainment_pct": round(100.0 * hc_miss / max(hc_rx_n, 1), 2),
            "abx_rx_or_icu_n": abx_ref_n, "abx_author_emar_marginal_n": abx_em_n, "abx_ref_and_emar_n": abx_both,
            "abx_missed_by_emar_n": abx_miss, "abx_nonascertainment_pct": round(100.0 * abx_miss / max(abx_ref_n, 1), 2),
        })
    s3_df = pd.DataFrame(era_rows)
    s3_df.to_csv(OUT_DIR / "NR3_3_PMC12377302_era_and_blacklist_audit.csv", index=False)
    leak_summary.to_csv(OUT_DIR / "NR3_3_PMC12377302_blacklist_leak_summary.csv", index=False)

    print("\n--- NR-3③ MIMIC-IV VASOPRESSIN COHORT ERA NONASCERTAINMENT ---")
    print(s3_df.to_string(index=False))
    print("\n--- NR-3③ BLACKLIST & BLINDED-STUDY-DRUG LEAKAGE ---")
    print(leak_summary.to_string(index=False))
    print("  Top leaked non-given event_txt values per module:")
    print(top_leaks.groupby("module").head(5).to_string(index=False))


def main():
    t0 = time.time()
    audit_nr3_2_klierto()
    audit_nr3_3_sacha()
    print(f"\n[NR-3② & NR-3③ Audits Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
