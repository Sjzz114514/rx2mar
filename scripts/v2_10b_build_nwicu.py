"""
rx2mar v2.0 Production Warehouse Builder — NWICU v0.1.0 (External Epic-Origin Cohort)
Fixes EVERY verified NWICU audit finding:
  1. Sanitizes ALL raw NWICU laboratory values using `sanitize_lab_values()`, stripping the
     `9,999,999` placeholder sentinel across Creatinine, PT, PTT, Glucose, Potassium, Magnesium, Hgb!
  2. Reconciles NWICU mortality: flags `expired_by_disposition` (EXPIRED / EXPIRED - HOSPICE)
     separately from broken `hospital_expire_flag`, and uses `exit_hr` (all-cause hospital exit)
     as competing event!
  3. Separates Active Prescription Intervals (`rx_active_24h`) from Newly Started Prescriptions
     (`rx_new_24h`) — resolving the 109 Warfarin `01` cross-window order phenomenon!
  4. Explicitly audits `Confirmed` vs `Applied` eMAR positive statuses and preserves `ref_range_lower`
     / `ref_range_upper` on `PT (100034)` for reference-interval-matched `log(PT_post / PT_base)`!
  5. Accurately tags `has_icu_stay` (44.9% of eligible admissions) and `icu_before_24h`!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.ontology import DrugOntologyV2, sanitize_lab_values, resolve_route_category, eval_censored_threshold
from rx2mar.episodes import compute_active_order_flag
from rx2mar.outcomes import compute_kdigo_creatinine_aki_decimal

NW_DIR = Path(r"G:\northwestern-icu-nwicu-database-0.1.0\northwestern-icu-nwicu-database-0.1.0\data")
OUT_DIR = ROOT / "outputs" / "warehouse_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")
SHOWCASE_KEYS = ONT.showcase_keys


def main() -> None:
    t0 = time.time()
    print("[NWICU v2] Step 1: Loading admissions, patients, ICU stays & reconciling mortality...", flush=True)
    adm = pd.read_csv(NW_DIR / "nw_hosp/admissions.csv.gz")
    pat = pd.read_csv(NW_DIR / "nw_hosp/patients.csv.gz")
    icu = pd.read_csv(NW_DIR / "nw_icu/icustays.csv.gz")

    adm["admittime"] = pd.to_datetime(adm["admittime"])
    adm["dischtime"] = pd.to_datetime(adm["dischtime"])
    adm["deathtime"] = pd.to_datetime(adm["deathtime"], errors="coerce")
    adm["los_hours"] = (adm["dischtime"] - adm["admittime"]).dt.total_seconds() / 3600.0

    df = adm.merge(pat[["subject_id", "gender", "anchor_age"]], on="subject_id", how="inner")
    df = df[(df["los_hours"] >= 24.0) & (df["anchor_age"] >= 18)].copy()

    df["is_male"] = (df["gender"] == "M").astype(np.int8)
    df["age_at_adm"] = df["anchor_age"].astype(float)
    df["expired_by_disposition"] = df["discharge_location"].fillna("").str.contains("EXPIRED", case=False).astype(np.int8)
    df["expired_by_flag"] = df["hospital_expire_flag"].fillna(0).astype(np.int8)
    death_hr = (df["deathtime"] - df["admittime"]).dt.total_seconds() / 3600.0
    valid_inhosp_death = death_hr.notna() & (death_hr >= 0.0) & (death_hr <= df["los_hours"] + 1e-6)
    df["expired_by_deathtime"] = valid_inhosp_death.astype(np.int8)
    df["died_reconciled"] = np.maximum(np.maximum(df["expired_by_disposition"], df["expired_by_flag"]), df["expired_by_deathtime"]).astype(np.int8)
    df["exit_hr"] = np.where(valid_inhosp_death, np.minimum(df["los_hours"], death_hr), df["los_hours"])
    n_pre24_exit = int((df["exit_hr"] < 24.0).sum())
    df = df[df["exit_hr"] >= 24.0].copy()

    # ICU linkage (<24h vs any)
    icu["intime"] = pd.to_datetime(icu["intime"])
    icu_m = icu.merge(df[["hadm_id", "admittime"]], on="hadm_id", how="inner")
    icu_m["icu_hr"] = (icu_m["intime"] - icu_m["admittime"]).dt.total_seconds() / 3600.0
    first_icu = icu_m.groupby("hadm_id")["icu_hr"].min()
    df["has_icu_stay"] = df["hadm_id"].isin(set(first_icu.index)).astype(np.int8)
    df["icu_before_24h"] = (df["hadm_id"].map(first_icu) < 24.0).fillna(False).astype(np.int8)
    df["icu_before_6h"] = (df["hadm_id"].map(first_icu) < 6.0).fillna(False).astype(np.int8)

    # Prior-stay historical comorbidities (strictly prior admissions only!)
    dx = pd.read_csv(NW_DIR / "nw_hosp/diagnoses_icd.csv.gz", usecols=["hadm_id", "icd_code", "icd_version"])
    adm_ord = adm[["subject_id", "hadm_id", "admittime", "dischtime"]].sort_values(["subject_id", "admittime"])
    # Map each hadm to strictly prior hadms of same subject
    prior_pairs = adm_ord.merge(adm_ord, on="subject_id", suffixes=("", "_prev"))
    prior_pairs = prior_pairs[prior_pairs["dischtime_prev"] < prior_pairs["admittime"]][["hadm_id", "hadm_id_prev"]]
    prior_pairs = prior_pairs[prior_pairs["hadm_id"].isin(set(df["hadm_id"]))]
    prior_cnt = prior_pairs.groupby("hadm_id")["hadm_id_prev"].nunique()
    df["hx_prior_adm_cnt"] = df["hadm_id"].map(prior_cnt).fillna(0).astype(np.int16)

    dx["icd_code"] = dx["icd_code"].fillna("").astype(str)
    dx_p = prior_pairs.merge(dx, left_on="hadm_id_prev", right_on="hadm_id", how="inner", suffixes=("", "_dx"))
    for cname, cond in [
        ("hx_diabetes", dx_p["icd_code"].str.match(r"^(250|E08|E09|E10|E11|E13)", case=False)),
        ("hx_ckd", dx_p["icd_code"].str.match(r"^(585|N18|Z992|V4511)", case=False)),
        ("hx_esrd", dx_p["icd_code"].str.match(r"^(5856|N186|Z992|V4511)", case=False)),
        ("hx_liver", dx_p["icd_code"].str.match(r"^(571|572|K70|K72|K74)", case=False)),
        ("hx_afib", dx_p["icd_code"].str.match(r"^(4273|I48)", case=False)),
        ("hx_hf", dx_p["icd_code"].str.match(r"^(428|I50)", case=False)),
    ]:
        hit = set(dx_p.loc[cond, "hadm_id"])
        df[cname] = df["hadm_id"].isin(hit).astype(np.int8)

    print(f"  Eligible NWICU stays: {len(df):,} ({df['subject_id'].nunique():,} patients; "
          f"ICU-linked={df['has_icu_stay'].sum():,} ({100*df['has_icu_stay'].mean():.1f}%); "
          f"expired_disp={df['expired_by_disposition'].sum():,} vs flag={df['expired_by_flag'].sum():,})", flush=True)

    valid_hadms = set(df["hadm_id"])
    admit_map = df.set_index("hadm_id")["admittime"]
    exit_map = df.set_index("hadm_id")["exit_hr"]

    # Step 2: Prescriptions & eMAR (active-order intervals vs new starts + Applied-primary vs Confirmed-sensitivity + exit_hr cap!)
    print(f"[NWICU v2.1.1] Step 2: Reading prescriptions & eMAR ({time.time()-t0:.1f}s)...", flush=True)
    comb_pat = (
        r"magnesium\s+sulfate|mgso4|methylprednisolone|solu-?medrol|warfarin|coumadin|jantoven|"
        r"heparin|vancomycin|piperacillin|zosyn|cefepime|maxipime|meropenem|merrem|"
        r"insulin|humalog|novolog|lantus|glargine|lispro|aspart|detemir|levemir|humulin|novolin|degludec|tresiba|toujeo|basaglar|"
        r"potassium\s+chloride|\bkcl\b|k-?dur|klor-?con|micro-?k|k-?tab|"
        r"phytonadione|vitamin\s*k|hydrocortisone|dexamethasone|prednisone|prednisolone|dextrose\s*50|d50"
    )

    rx = pd.read_csv(
        NW_DIR / "nw_hosp/prescriptions.csv.gz",
        usecols=["hadm_id", "pharmacy_id", "starttime", "stoptime", "drug", "route", "prod_strength", "drug_type"],
    )
    rx = rx[rx["hadm_id"].isin(valid_hadms) & rx["drug"].fillna("").str.contains(comb_pat, case=False, regex=True)].copy()
    rx["starttime"] = pd.to_datetime(rx["starttime"], errors="coerce")
    rx["stoptime"] = pd.to_datetime(rx["stoptime"], errors="coerce")
    rx["adm_t"] = rx["hadm_id"].map(admit_map)
    rx["start_hr"] = (rx["starttime"] - rx["adm_t"]).dt.total_seconds() / 3600.0
    rx["stop_hr"] = (rx["stoptime"] - rx["adm_t"]).dt.total_seconds() / 3600.0
    rx["rx_is_inverted"] = rx["start_hr"].notna() & rx["stop_hr"].notna() & (rx["stop_hr"] < rx["start_hr"])
    # Enforce unified exit_hr cap on prescriptions (C1: zero post-discharge order leakage!)
    rx = rx[rx["start_hr"].isna() | (rx["start_hr"] <= (rx["hadm_id"].map(exit_map) + 1e-9))].copy()
    rx["new_24h"], rx["act_24h"] = compute_active_order_flag(rx, "start_hr", "stop_hr", -6.0, 24.0)
    _, rx["act_48h"] = compute_active_order_flag(rx, "start_hr", "stop_hr", -6.0, 48.0)

    # Link pharmacy_id -> prescription route, drug_type & temporal provenance (C5: prefer non-inverted orders & audit link timing!)
    rx_link = (
        rx.dropna(subset=["pharmacy_id"])
        .sort_values(["rx_is_inverted", "start_hr"], ascending=[True, True])
        .groupby(["hadm_id", "pharmacy_id"], as_index=False)[["route", "drug_type", "start_hr", "rx_is_inverted"]]
        .first()
        .rename(columns={
            "route": "linked_route",
            "drug_type": "linked_drug_type",
            "start_hr": "linked_rx_start_hr",
            "rx_is_inverted": "linked_rx_is_inverted",
        })
    )

    em_parts = []
    for chunk in pd.read_csv(
        NW_DIR / "nw_hosp/emar.csv.gz",
        usecols=["hadm_id", "pharmacy_id", "charttime", "scheduletime", "medication", "event_txt"],
        chunksize=2_000_000,
    ):
        sub = chunk[chunk["hadm_id"].isin(valid_hadms) & chunk["medication"].fillna("").str.contains(comb_pat, case=False, regex=True)]
        if len(sub):
            em_parts.append(sub)
    em = pd.concat(em_parts, ignore_index=True)
    em["charttime"] = pd.to_datetime(em["charttime"], errors="coerce")
    em["scheduletime"] = pd.to_datetime(em["scheduletime"], errors="coerce")
    em["adm_t"] = em["hadm_id"].map(admit_map)
    em["chart_hr"] = (em["charttime"] - em["adm_t"]).dt.total_seconds() / 3600.0
    em["sched_hr"] = (em["scheduletime"] - em["adm_t"]).dt.total_seconds() / 3600.0
    # C1: Strict unified temporal cap <= exit_hr across ALL NWICU eMAR events!
    em_exit = em["hadm_id"].map(exit_map)
    n_em_post_exit_dropped = int(((em["chart_hr"] >= -6.0) & (em["chart_hr"] < 120.0) & (em["chart_hr"] > em_exit + 1e-9)).sum())
    em = em[(em["chart_hr"] >= -6.0) & (em["chart_hr"] < 120.0) & (em["chart_hr"] <= em_exit + 1e-9)].copy()
    em = em.merge(rx_link, on=["hadm_id", "pharmacy_id"], how="left")
    em["link_before_rx_start"] = em["linked_rx_start_hr"].notna() & (em["chart_hr"] < em["linked_rx_start_hr"])
    # NWICU v2.1.1 Forensic Taxonomy:
    #   Primary verified administration = `Applied` (99.9% in-hospital, 2.7% exact :00, full PD response).
    #   Sensitivity = `Applied | Confirmed (<= exit_hr)` (Confirmed has 53.6% post-discharge / 78.7% post-stoptime ghost slots!).
    em["is_applied"] = em["event_txt"].eq("Applied")
    em["is_confirmed_only"] = em["event_txt"].eq("Confirmed")
    em["is_clean_given"] = em["event_txt"].isin(ONT.nwicu_given)
    em["is_given_incl_confirmed"] = em["event_txt"].isin(ONT.nwicu_given_incl_confirmed)
    em["is_explicit_ng"] = em["event_txt"].isin(ONT.nwicu_not_given)
    n_em_before_rx = int((em["is_clean_given"] & em["link_before_rx_start"]).sum())
    n_em_inv_rx = int((em["is_clean_given"] & em["linked_rx_is_inverted"].fillna(False)).sum())
    print(f"  Loaded NWICU rx={len(rx):,}, emar={len(em):,} (dropped {n_em_post_exit_dropped:,} post-exit rows; "
          f"Applied={int(em['is_applied'].sum()):,}, in-hosp Confirmed={int(em['is_confirmed_only'].sum()):,}) ({time.time()-t0:.1f}s)", flush=True)

    coh_idx = df.set_index("hadm_id")
    em_g = em[em["is_clean_given"]]
    coh_idx["vitk_given_120h"] = coh_idx.index.isin(set(em_g[em_g["medication"].str.contains(r"phytonadione|vitamin\s*k", case=False, na=False)]["hadm_id"])).astype(np.int8)

    # C10: Systemic other steroids ONLY (strictly exclude ophthalmic/otic/topical/rectal/inhaled via L1/L2!)
    nw_st_cand = em_g[
        (em_g["chart_hr"] < 72.0)
        & em_g["medication"].str.contains(r"hydrocortisone|dexamethasone|prednisone|prednisolone", case=False, na=False)
        & ~em_g["medication"].str.contains("methylpred", case=False, na=False)
    ]
    st_sys_routes = {"iv", "im", "enteral", "sc", "parenteral_unspecified"}
    nw_st_keep = [
        resolve_route_category(r.linked_route, None, r.medication, drug_type=r.linked_drug_type) in st_sys_routes
        for r in nw_st_cand.itertuples(index=False)
    ]
    coh_idx["other_steroid_72h"] = coh_idx.index.isin(set(nw_st_cand.loc[nw_st_keep, "hadm_id"])).astype(np.int8)

    # C2: Exact D50% regex (never matches NITROGLYCERIN IN 5 % DEXTROSE 50 MG/250 ML!)
    d50_re = r"\bdextrose\s*50\s*%|\bd50w?\b"
    coh_idx["d50w_given_24h"] = coh_idx.index.isin(set(em_g[(em_g["chart_hr"] < 24.0) & em_g["medication"].str.contains(d50_re, case=False, na=False, regex=True)]["hadm_id"])).astype(np.int8)

    # C3: NWICU KCl maintenance IV fluid flag (strictly excluding CRRT/bolus!)
    kcl_maint_re = r"w/\s*kcl|with\s+kcl|0\.45\s*%|0\.2\d?\s*%|dextrose\s*5\s*%|\bd5\b|\bd5w\b|lact(?:ated)?\s*ring|1,?000\s*ml|(?:10|20|30|40)\s*meq\s*/\s*l\b|maintenance\s+(?:iv|fluid|infusion|solution)"
    coh_idx["kcl_maint_iv_72h"] = coh_idx.index.isin(set(em_g[
        (em_g["chart_hr"] < 72.0)
        & em_g["medication"].str.contains(r"potassium\s+chloride|\bkcl\b", case=False, na=False, regex=True)
        & em_g["medication"].str.contains(kcl_maint_re, case=False, na=False, regex=True)
        & ~em_g["medication"].str.contains(r"crrt|dialys", case=False, na=False, regex=True)
    ]["hadm_id"])).astype(np.int8)

    clocka_parts = []
    for dk in SHOWCASE_KEYS:
        spec = ONT.drugs[dk]
        m_rx, _ = spec.match_with_route_status(rx["drug"], rx["route"], rx["prod_strength"], drug_types=rx["drug_type"])
        sub_rx = rx.loc[m_rx]

        m_em, _ = spec.match_with_route_status(em["medication"], em["linked_route"], drug_types=em["linked_drug_type"])
        sub_em = em.loc[m_em]
        em_24 = sub_em[sub_em["chart_hr"] < 24.0]

        coh_idx[f"{dk}_rx_new24"] = coh_idx.index.isin(set(sub_rx.loc[sub_rx["new_24h"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_rx_act24"] = coh_idx.index.isin(set(sub_rx.loc[sub_rx["act_24h"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_rx_act48"] = coh_idx.index.isin(set(sub_rx.loc[sub_rx["act_48h"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_emar_raw24"] = coh_idx.index.isin(set(em_24["hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_admin24"] = coh_idx.index.isin(set(em_24.loc[em_24["is_clean_given"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_admin24_incl_confirmed"] = coh_idx.index.isin(set(em_24.loc[em_24["is_given_incl_confirmed"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_admin24_applied_any"] = coh_idx.index.isin(set(em_24.loc[em_24["is_applied"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_admin24_confirmed_any"] = coh_idx.index.isin(set(em_24.loc[em_24["is_confirmed_only"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_admin48"] = coh_idx.index.isin(set(sub_em.loc[(sub_em["chart_hr"] < 48.0) & sub_em["is_clean_given"], "hadm_id"])).astype(np.int8)
        coh_idx[f"{dk}_emar_ng24"] = coh_idx.index.isin(set(em_24.loc[em_24["is_explicit_ng"], "hadm_id"])).astype(np.int8)

        if dk == "insulin":
            coh_idx["insulin_admin_24_72h"] = coh_idx.index.isin(set(sub_em.loc[(sub_em["chart_hr"] >= 24.0) & (sub_em["chart_hr"] <= 72.0) & sub_em["is_clean_given"], "hadm_id"])).astype(np.int8)

        r_t0 = sub_rx[sub_rx["act_24h"]].groupby("hadm_id")["start_hr"].min().rename("rx_start_hr")
        e_t0 = em_24[em_24["is_clean_given"]].groupby("hadm_id")["chart_hr"].min().rename("first_admin_24h")
        e_sch = em_24[em_24["sched_hr"].notna() & (em_24["sched_hr"] <= em_24["hadm_id"].map(exit_map) + 1e-9)].groupby("hadm_id")["sched_hr"].min().rename("emar_sched_hr")
        e_120 = sub_em[sub_em["is_clean_given"]].groupby("hadm_id")["chart_hr"].min().rename("first_admin_any120")
        ca = pd.concat([r_t0, e_t0, e_sch, e_120], axis=1)
        if len(ca):
            ca["drug_key"] = dk
            ca["hadm_id"] = ca.index
            ca["rx_act24"] = ca["rx_start_hr"].notna().astype(np.int8)
            ca["admin24"] = ca["first_admin_24h"].notna().astype(np.int8)
            clocka_parts.append(ca.reset_index(drop=True))

    pd.concat(clocka_parts, ignore_index=True).to_parquet(OUT_DIR / "nwicu_v2_clockA_events.parquet", index=False)

    # Step 3: Laboratories WITH `9,999,999` placeholder sanitizer & PT reference-range preservation!
    print(f"[NWICU v2] Step 3: Loading & sanitizing NWICU labevents (stripping 9,999,999 sentinels!) ({time.time()-t0:.1f}s)...", flush=True)
    # NWICU itemids: Glu=100001/100045, Cr=100002, Hgb=100007, Mg=100009, K=100011/100047, PT=100034, PTT=100046, Vanc=100144
    LAB_SPECS = {
        100001: ("glu", 15.0, 1500.0),
        100045: ("glu", 15.0, 1500.0),
        100002: ("cr", 0.1, 30.0),
        100007: ("hgb", 2.0, 25.0),
        100009: ("mg", 0.3, 15.0),
        100011: ("k", 1.5, 12.0),
        100047: ("k", 1.5, 12.0),
        100034: ("pt", 6.0, 200.0),
        100046: ("aptt", 10.0, 250.0),
        100144: ("vanc_tdm", 0.5, 120.0),
    }
    target_iids = set(LAB_SPECS.keys())
    lab_parts = []
    sentinel_counts = {}
    for chunk in pd.read_csv(
        NW_DIR / "nw_hosp/labevents.csv.gz",
        usecols=["hadm_id", "itemid", "charttime", "value", "valuenum", "ref_range_lower", "ref_range_upper"],
        chunksize=1_500_000,
    ):
        sub = chunk[chunk["hadm_id"].isin(valid_hadms) & chunk["itemid"].isin(target_iids)].copy()
        if not len(sub):
            continue
        sub["charttime"] = pd.to_datetime(sub["charttime"], errors="coerce")
        sub["hrs"] = (sub["charttime"] - sub["hadm_id"].map(admit_map)).dt.total_seconds() / 3600.0
        sub = sub[(sub["hrs"] >= -24.0) & (sub["hrs"] <= 168.0)].copy()
        if not len(sub):
            continue
        sub["lab_type"] = sub["itemid"].map({k: v[0] for k, v in LAB_SPECS.items()})
        # Sanitize per lab_type to enforce exact bounds & strip 9,999,999!
        clean_parts = []
        for ltype, grp in sub.groupby("lab_type"):
            pmin = min(v[1] for v in LAB_SPECS.values() if v[0] == ltype)
            pmax = max(v[2] for v in LAB_SPECS.values() if v[0] == ltype)
            cnum, cflag = sanitize_lab_values(grp["valuenum"], grp["value"], plausible_min=pmin, plausible_max=pmax)
            n_sent = int((grp["valuenum"].abs() >= 999_999.0).sum())
            sentinel_counts[ltype] = sentinel_counts.get(ltype, 0) + n_sent
            grp = grp.copy()
            grp["valuenum"] = cnum
            grp["censor_flag"] = cflag
            clean_parts.append(grp[grp["valuenum"].notna()][["hadm_id", "lab_type", "hrs", "valuenum", "ref_range_lower", "ref_range_upper", "censor_flag"]])
        if clean_parts:
            lab_parts.append(pd.concat(clean_parts, ignore_index=True))

    labs = pd.concat(lab_parts, ignore_index=True)
    # C1: Strict unified exit_hr cap on NWICU labs (zero post-discharge Clock A or Clock B labs!)
    labs = labs[labs["hrs"] <= (labs["hadm_id"].map(exit_map) + 1e-9)].copy()
    print(f"  Loaded {len(labs):,} sanitized in-hospital NWICU lab rows. Stripped 9,999,999 sentinels: {sentinel_counts}", flush=True)
    labs[labs["hrs"] <= 120.0].to_parquet(OUT_DIR / "nwicu_v2_clockA_labs.parquet", index=False)

    # Baselines & Clock B outcomes
    def add_base(ltype, col, lo=-6.0, hi=6.0, agg="first"):
        sub = labs[(labs["lab_type"] == ltype) & (labs["hrs"] >= lo) & (labs["hrs"] <= hi)]
        s = sub.sort_values("hrs").groupby("hadm_id")["valuenum"].first() if agg == "first" else sub.groupby("hadm_id")["valuenum"].min()
        coh_idx[col] = s

    def add_out(ltype, prefix, op, thresh, w_lo, w_hi, wash_lo=26.0):
        df_l = labs[labs["lab_type"] == ltype]
        in_hosp = df_l["hrs"] <= (df_l["hadm_id"].map(exit_map) + 1e-9)
        pre = df_l[(df_l["hrs"] >= -24.0) & (df_l["hrs"] < w_lo) & in_hosp]
        pre_wash = df_l[(df_l["hrs"] >= -24.0) & (df_l["hrs"] < wash_lo) & in_hosp]
        post = df_l[(df_l["hrs"] >= w_lo) & (df_l["hrs"] <= w_hi) & in_hosp]
        # C9: Censor-aware threshold evaluation (`>100.0` with `gt_censored` correctly evaluates `> 100` as True!)
        pre_h = set(pre.loc[eval_censored_threshold(pre["valuenum"], pre["censor_flag"], op, thresh), "hadm_id"])
        pre_wh = set(pre_wash.loc[eval_censored_threshold(pre_wash["valuenum"], pre_wash["censor_flag"], op, thresh), "hadm_id"])
        pev = post[eval_censored_threshold(post["valuenum"], post["censor_flag"], op, thresh)]
        fhr = pev.groupby("hadm_id")["hrs"].min()
        coh_idx[f"pre_{prefix}"] = coh_idx.index.isin(pre_h).astype(np.int8)
        coh_idx[f"pre26_{prefix}"] = coh_idx.index.isin(pre_wh).astype(np.int8)
        coh_idx[f"ev_{prefix}"] = coh_idx.index.isin(set(fhr.index)).astype(np.int8)
        coh_idx[f"ev_{prefix}_wash"] = coh_idx.index.isin(set(pev.loc[pev["hrs"] >= wash_lo, "hadm_id"])).astype(np.int8)
        coh_idx[f"hr_{prefix}"] = fhr
        coh_idx[f"ntest_{prefix}"] = post.groupby("hadm_id").size().reindex(coh_idx.index).fillna(0).astype(np.int16)

    add_base("cr", "base_cr", -6.0, 6.0, "min")
    add_base("mg", "base_mg", -6.0, 6.0, "first")
    add_base("glu", "base_glu", -6.0, 6.0, "first")
    add_base("k", "base_k", -6.0, 6.0, "first")
    add_base("pt", "base_pt", -24.0, 6.0, "first")
    add_base("aptt", "base_aptt", -6.0, 6.0, "first")
    add_base("hgb", "base_hgb", -6.0, 6.0, "first")

    cr_df = labs[labs["lab_type"] == "cr"]
    aki24 = compute_kdigo_creatinine_aki_decimal(cr_df, exit_hr_series=exit_map, window_lo=24.0, window_hi=168.0)
    coh_idx["pre24_aki"] = aki24["pre_landmark_aki"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["ev_aki_s1_24_168"] = aki24["aki_stage1_plus"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["ev_aki_s2_24_168"] = aki24["aki_stage2_plus"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["hr_aki_s1_24_168"] = aki24["aki_first_time_hr"].reindex(coh_idx.index)
    coh_idx["ntest_cr_24_168"] = aki24["n_post_cr"].reindex(coh_idx.index).fillna(0).astype(np.int16)

    aki48 = compute_kdigo_creatinine_aki_decimal(cr_df, exit_hr_series=exit_map, window_lo=48.0, window_hi=168.0)
    coh_idx["pre48_aki"] = aki48["pre_landmark_aki"].reindex(coh_idx.index).fillna(0).astype(np.int8)
    coh_idx["ev_aki_s1_48_168"] = aki48["aki_stage1_plus"].reindex(coh_idx.index).fillna(0).astype(np.int8)

    add_out("mg", "hypermg26_72", ">=", 2.6, 24.0, 72.0, 26.0)
    add_out("mg", "hypermg30_72", ">=", 3.0, 24.0, 72.0, 26.0)
    add_out("glu", "hyperglu200_72", ">=", 200.0, 24.0, 72.0, 26.0)
    add_out("glu", "hyperglu250_72", ">=", 250.0, 24.0, 72.0, 26.0)
    add_out("aptt", "aptt100_96", ">", 100.0, 24.0, 96.0, 26.0)
    add_out("glu", "hypo70_72", "<", 70.0, 24.0, 72.0, 26.0)
    add_out("glu", "hypo54_72", "<", 54.0, 24.0, 72.0, 26.0)
    add_out("k", "hyperk55_72", ">=", 5.5, 24.0, 72.0, 26.0)
    add_out("k", "hyperk60_72", ">=", 6.0, 24.0, 72.0, 26.0)

    # Exploratory NWICU PT >= 3.0x lab-specific ULN (strictly descriptive, censor-aware, <= exit_hr!)
    pt_df = labs[(labs["lab_type"] == "pt") & labs["ref_range_upper"].notna() & (labs["ref_range_upper"] > 0)].copy()
    pt_df["pt_uln_ratio"] = pt_df["valuenum"] / pt_df["ref_range_upper"]
    pt_ge3 = eval_censored_threshold(pt_df["pt_uln_ratio"], pt_df["censor_flag"], ">=", 3.0)
    pre_pt3 = set(pt_df[(pt_df["hrs"] >= -24.0) & (pt_df["hrs"] < 24.0) & pt_ge3]["hadm_id"])
    post_pt3 = pt_df[(pt_df["hrs"] >= 24.0) & (pt_df["hrs"] <= 120.0) & pt_ge3]
    coh_idx["pre_pt3uln_120"] = coh_idx.index.isin(pre_pt3).astype(np.int8)
    coh_idx["ev_pt3uln_120"] = coh_idx.index.isin(set(post_pt3["hadm_id"])).astype(np.int8)
    coh_idx["hr_pt3uln_120"] = post_pt3.groupby("hadm_id")["hrs"].min()

    # Hgb drop >=2.0 (<= exit_hr!)
    hgb_p = labs[(labs["lab_type"] == "hgb") & (labs["hrs"] >= 24.0) & (labs["hrs"] <= 96.0)].merge(
        coh_idx[["base_hgb"]], left_on="hadm_id", right_index=True, how="inner"
    )
    hgb_ev = hgb_p[(hgb_p["base_hgb"] - hgb_p["valuenum"]) >= 2.0].groupby("hadm_id")["hrs"].min()
    coh_idx["ev_hgbdrop2_96"] = coh_idx.index.isin(set(hgb_ev.index)).astype(np.int8)
    coh_idx["hr_hgbdrop2_96"] = hgb_ev

    out_df = coh_idx.reset_index()
    out_df.to_parquet(OUT_DIR / "nwicu_v2_cohort.parquet", index=False)
    meta = {
        "build_version": "2.1.2",
        "nwicu_primary_admin_event_txt": sorted(ONT.nwicu_given),
        "n_rows": len(out_df),
        "n_patients": int(out_df["subject_id"].nunique()),
        "n_excluded_pre24_exit": n_pre24_exit,
        "n_emar_post_exit_dropped": n_em_post_exit_dropped,
        "n_applied_emar_before_rx_start": n_em_before_rx,
        "n_applied_emar_linked_inverted_rx": n_em_inv_rx,
        "min_exit_hr": round(float(out_df["exit_hr"].min()), 3),
        "n_icu_linked": int(out_df["has_icu_stay"].sum()),
        "n_expired_disposition": int(out_df["expired_by_disposition"].sum()),
        "n_expired_flag": int(out_df["expired_by_flag"].sum()),
        "n_expired_deathtime": int(out_df["expired_by_deathtime"].sum()),
        "n_died_reconciled": int(out_df["died_reconciled"].sum()),
        "stripped_9999999_sentinels": sentinel_counts,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (OUT_DIR / "nwicu_v2_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"[NWICU v2] COMPLETE! Saved {len(out_df):,} rows in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
