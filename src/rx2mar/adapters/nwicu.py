"""
NWICU v0.1.0 (Northwestern Medicine Epic EHR) 2-Source Reconciliation & Outcome Extractor.

Solves all empirically verified NWICU Epic engineering traps:
  1. Uses charttime (true bedside scan time) instead of storetime (order entry) or
     scheduletime (Day-1 standing order echo).
  2. Deduplicates hourly 'Confirmed' IV pump verification rows at patient-drug level.
  3. Fixes broken hospital_expire_flag using discharge_location IN ('EXPIRED','EXPIRED - HOSPICE').
  4. Preserves full provenance of NWICU's hidden ETL inner-join structure (Rx vs eMAR).
  5. Maps NWICU Epic lab itemids (100001..100304) to the exact same schema as MIMIC-IV!
"""
from __future__ import annotations

import time
from pathlib import Path
from typing import Dict, Optional
import numpy as np
import pandas as pd

from rx2mar.ontology import DrugOntology


class NwicuExtractor:
    def __init__(self, db_cfg: Dict, ontology: DrugOntology) -> None:
        self.hosp_dir = Path(db_cfg["hosp_dir"])
        self.icu_dir = Path(db_cfg["icu_dir"])
        self.ont = ontology

    def extract_warehouse(
        self,
        out_dir: str | Path,
        limit_hadms: Optional[int] = None,
    ) -> Dict[str, Path]:
        t0 = time.time()
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)

        print("[NWICU] 1/4 Building eligible admission cohort & comorbidities...", flush=True)
        adm = pd.read_csv(self.hosp_dir / "admissions.csv.gz")
        pat = pd.read_csv(self.hosp_dir / "patients.csv.gz")
        adm["admittime"] = pd.to_datetime(adm["admittime"])
        adm["dischtime"] = pd.to_datetime(adm["dischtime"])
        adm["los_hrs"] = (adm["dischtime"] - adm["admittime"]).dt.total_seconds() / 3600.0
        coh = adm.merge(pat[["subject_id", "gender", "anchor_age"]], on="subject_id", how="left")
        coh = coh[(coh["los_hrs"] >= 24.0) & (coh["anchor_age"] >= 18)].sort_values("hadm_id").copy()
        if limit_hadms:
            coh = coh.iloc[: int(limit_hadms)].copy()
        coh["is_male"] = (coh["gender"] == "M").astype("int8")
        coh["era_group"] = "epic_2020_2022"
        coh["is_transfer"] = coh["admission_location"].fillna("").str.contains("TRANSFER", case=False).astype("int8")
        # Fix known NWICU hospital_expire_flag bug!
        coh["hospital_expire_flag_fixed"] = coh["discharge_location"].fillna("").isin(["EXPIRED", "EXPIRED - HOSPICE"]).astype("int8")

        # ICU linkage
        icu = pd.read_csv(self.icu_dir / "icustays.csv.gz", usecols=["hadm_id", "intime"])
        icu["intime"] = pd.to_datetime(icu["intime"])
        adm_map = dict(zip(coh["hadm_id"], coh["admittime"]))
        hset = set(coh["hadm_id"])
        icu = icu[icu["hadm_id"].isin(hset)].copy()
        icu["first_icu_hrs"] = (icu["intime"] - icu["hadm_id"].map(adm_map)).dt.total_seconds() / 3600.0
        icu_agg = icu.groupby("hadm_id", as_index=False)["first_icu_hrs"].min()
        icu_agg["has_icu"] = 1
        coh = coh.merge(icu_agg, on="hadm_id", how="left")
        coh["has_icu"] = coh["has_icu"].fillna(0).astype("int8")

        # Comorbidities from diagnoses_icd
        dx = pd.read_csv(self.hosp_dir / "diagnoses_icd.csv.gz", usecols=["hadm_id", "icd_code", "icd_version"])
        dx = dx[dx["hadm_id"].isin(hset)].copy()
        code = dx["icd_code"].fillna("").astype(str)
        dx["dx_diabetes"] = code.str.match(r"^(E08|E09|E10|E11|E13|250)").astype("int8")
        dx["dx_ckd"] = code.str.match(r"^(N18|N19|I12|I13|585|586|403|404)").astype("int8")
        dx["dx_chf"] = code.str.match(r"^(I50|428)").astype("int8")
        dx["dx_liver"] = code.str.match(r"^(K70|K71|K72|K73|K74|K76|570|571|572)").astype("int8")
        dx["dx_sepsis"] = code.str.match(r"^(A40|A41|R652|038|99591|99592|78552)").astype("int8")
        dx["dx_cancer"] = code.str.match(r"^(C[0-9]{2}|1[4-9][0-9]|20[0-8])").astype("int8")
        dx["dx_afib"] = code.str.match(r"^(I48|4273)").astype("int8")
        dx_agg = dx.groupby("hadm_id", as_index=False)[
            ["dx_diabetes", "dx_ckd", "dx_chf", "dx_liver", "dx_sepsis", "dx_cancer", "dx_afib"]
        ].max()
        coh = coh.merge(dx_agg, on="hadm_id", how="left")
        for c in ["dx_diabetes", "dx_ckd", "dx_chf", "dx_liver", "dx_sepsis", "dx_cancer", "dx_afib"]:
            coh[c] = coh[c].fillna(0).astype("int8")

        # 2. Extract NWICU prescriptions
        print("[NWICU] 2/4 Extracting NWICU prescriptions & eMAR...", flush=True)
        rx = pd.read_csv(
            self.hosp_dir / "prescriptions.csv.gz",
            usecols=["hadm_id", "pharmacy_id", "starttime", "stoptime", "drug", "route", "doses_per_24_hrs"],
        )
        rx = rx[rx["hadm_id"].isin(hset)].copy()
        rx["hrs"] = (pd.to_datetime(rx["starttime"]) - rx["hadm_id"].map(adm_map)).dt.total_seconds() / 3600.0
        rx["dur_hrs"] = (pd.to_datetime(rx["stoptime"]) - pd.to_datetime(rx["starttime"])).dt.total_seconds() / 3600.0
        rx["is_prn"] = rx["doses_per_24_hrs"].isna().astype("int8")
        # Keep route map for pharmacy_id linkage (for heparin_iv vs heparin_subq!)
        rx_route_map = (
            rx.dropna(subset=["pharmacy_id"])
            .drop_duplicates(subset=["hadm_id", "pharmacy_id"])
            .set_index(["hadm_id", "pharmacy_id"])["route"]
        )
        rx_w = rx[(rx["hrs"] >= -6.0) & (rx["hrs"] <= 48.0)].copy()
        rx_c = self.ont.classify_frame(rx_w, name_col="drug", route_col="route", apply_route_filter=True)

        # Chunked NWICU eMAR read (19.2M rows!) + track has_any_emar across entire stay
        comb_rx = self.ont.combined_include_regex()
        has_emar_set = set()
        em_chunks = []
        for ch in pd.read_csv(
            self.hosp_dir / "emar.csv.gz",
            usecols=["hadm_id", "pharmacy_id", "charttime", "medication", "event_txt"],
            chunksize=1000000,
        ):
            ch = ch[ch["hadm_id"].isin(hset)]
            if len(ch) == 0:
                continue
            has_emar_set.update(ch["hadm_id"].unique().tolist())
            m_inc = ch["medication"].fillna("").str.contains(comb_rx, case=False, regex=True)
            sub = ch.loc[m_inc].copy()
            if len(sub):
                sub["hrs"] = (pd.to_datetime(sub["charttime"]) - sub["hadm_id"].map(adm_map)).dt.total_seconds() / 3600.0
                sub = sub[(sub["hrs"] >= -6.0) & (sub["hrs"] <= 48.0)]
                if len(sub):
                    em_chunks.append(sub)
        df_em = pd.concat(em_chunks, ignore_index=True) if em_chunks else pd.DataFrame(
            columns=["hadm_id", "pharmacy_id", "charttime", "medication", "event_txt", "hrs"]
        )
        coh["has_any_emar"] = coh["hadm_id"].isin(has_emar_set).astype("int8")
        p_coh = out / "nwicu_cohort.parquet"
        coh.to_parquet(p_coh, index=False)
        print(f"    NWICU cohort saved: {len(coh):,} hadms (has_any_emar={coh['has_any_emar'].mean():.1%}, {time.time()-t0:.1f}s)", flush=True)

        # Link route via pharmacy_id for route-sensitive drugs
        df_em["linked_route"] = pd.MultiIndex.from_frame(df_em[["hadm_id", "pharmacy_id"]]).map(rx_route_map).to_numpy()
        given_set = self.ont.given_status["nwicu"]
        ng_set = self.ont.not_given_status["nwicu"]
        df_em["is_given"] = df_em["event_txt"].isin(given_set).astype("int8")
        df_em["is_ng"] = df_em["event_txt"].isin(ng_set).astype("int8")
        df_em["is_applied"] = (df_em["event_txt"] == "Applied").astype("int8")

        em_parts = []
        for k, spec in self.ont.drugs.items():
            base_m = spec.match_series(df_em["medication"], apply_route_filter=False)
            if spec.rx_route_include_regex:
                lr = df_em["linked_route"].fillna("").astype(str)
                has_lr = lr.str.len() > 0
                route_ok = lr.str.contains(spec.rx_route_include_regex, case=False, regex=True)
                if spec.rx_route_exclude_regex:
                    route_ok &= ~lr.str.contains(spec.rx_route_exclude_regex, case=False, regex=True)
                if k == "vancomycin_iv":
                    m = base_m & (route_ok | (~has_lr))
                elif k == "heparin_iv":
                    m = base_m & (route_ok | ((~has_lr) & df_em["medication"].fillna("").str.contains("25000 unit|iv solp", case=False)))
                elif k == "heparin_subq":
                    m = base_m & (route_ok | ((~has_lr) & df_em["medication"].fillna("").str.contains("5000 unit", case=False)))
                else:
                    m = base_m & route_ok
            else:
                m = base_m
            if m.any():
                sub = df_em.loc[m, ["hadm_id", "hrs", "is_given", "is_ng", "is_applied"]].copy()
                sub["drug_key"] = k
                em_parts.append(sub)
        em_c = pd.concat(em_parts, ignore_index=True)

        print("[NWICU] 3/4 Reconciling Rx vs eMAR per (hadm_id, drug_key)...", flush=True)
        rx_24 = rx_c[(rx_c["hrs"] >= -6.0) & (rx_c["hrs"] <= 24.0)]
        rx_agg = rx_24.groupby(["hadm_id", "drug_key"], as_index=False).agg(
            rx_any=("hrs", lambda s: 1),
            rx_has_sched=("is_prn", lambda s: int((s == 0).any())),
            rx_first_hrs=("hrs", "min"),
            rx_min_dur_hrs=("dur_hrs", "min"),
        )
        rx_agg["rx_prn_only"] = ((rx_agg["rx_any"] == 1) & (rx_agg["rx_has_sched"] == 0)).astype("int8")

        em_24 = em_c[(em_c["hrs"] >= -6.0) & (em_c["hrs"] <= 24.0)]
        em_g24 = em_24[em_24["is_given"] == 1].groupby(["hadm_id", "drug_key"], as_index=False).agg(
            emar_given=("hrs", lambda s: 1),
            emar_first_hrs=("hrs", "min"),
            emar_n_events=("hrs", "count"),
            emar_n_applied=("is_applied", "sum"),
        )
        em_ng24 = em_24[em_24["is_ng"] == 1].groupby(["hadm_id", "drug_key"], as_index=False).agg(
            emar_not_given=("hrs", lambda s: 1),
        )
        em_g48 = em_c[em_c["is_given"] == 1].groupby(["hadm_id", "drug_key"], as_index=False).agg(
            emar_given_48h=("hrs", lambda s: 1),
        )

        exp = rx_agg
        for tbl in [em_g24, em_ng24, em_g48]:
            exp = exp.merge(tbl, on=["hadm_id", "drug_key"], how="outer")
        for col in ["rx_any", "rx_has_sched", "rx_prn_only", "emar_given", "emar_not_given", "emar_given_48h"]:
            exp[col] = exp[col].fillna(0).astype("int8")
        exp["true_all"] = exp["emar_given"].astype("int8")
        exp["true_all_48h"] = exp["emar_given_48h"].astype("int8")
        exp["true_first_hrs"] = exp["emar_first_hrs"]
        exp["lag_admin_minus_rx_hrs"] = exp["true_first_hrs"] - exp["rx_first_hrs"]

        p_exp = out / "nwicu_exposures_24h.parquet"
        exp.to_parquet(p_exp, index=False)
        print(f"    NWICU reconciled exposures saved: {len(exp):,} rows ({time.time()-t0:.1f}s)", flush=True)

        # 4. Extract NWICU Labs & TDM assays (exact parallel schema to MIMIC-IV!)
        print("[NWICU] 4/4 Extracting NWICU labs, outcomes & TDM assays...", flush=True)
        # Itemids: Cr=100002, K=100011/100047, Glu=100001/100045, Hgb=100007, PTT=100046, INR=100030,
        #          Vanc=100144, Tacro=100135, Digoxin=100136, Valproate=100153, Phenytoin=100216, Lithium=100240, Gentamicin=100304
        KEEP_LABS = {100002, 100011, 100047, 100001, 100045, 100007, 100046, 100030,
                     100144, 100135, 100136, 100153, 100216, 100240, 100304}
        lab_chunks = []
        for ch in pd.read_csv(
            self.hosp_dir / "labevents.csv.gz",
            usecols=["hadm_id", "itemid", "charttime", "valuenum", "value"],
            chunksize=1000000,
        ):
            sub = ch[ch["hadm_id"].isin(hset) & ch["itemid"].isin(KEEP_LABS)].copy()
            if len(sub):
                sub["hrs"] = (pd.to_datetime(sub["charttime"]) - sub["hadm_id"].map(adm_map)).dt.total_seconds() / 3600.0
                sub = sub[(sub["hrs"] >= -6.0) & (sub["hrs"] <= 168.0)]
                if len(sub):
                    lab_chunks.append(sub[["hadm_id", "itemid", "valuenum", "value", "hrs"]])
        labs = pd.concat(lab_chunks, ignore_index=True)

        def _agg_lab(itemids, lo_h, hi_h, agg_fn, vmin, vmax, col_name, treat_lt_zero=False):
            sub = labs[labs["itemid"].isin(itemids) & (labs["hrs"] >= lo_h) & (labs["hrs"] <= hi_h)].copy()
            if treat_lt_zero:
                is_lt = sub["valuenum"].isna() & sub["value"].fillna("").astype(str).str.strip().str.startswith("<")
                sub.loc[is_lt, "valuenum"] = 0.0
            sub = sub[sub["valuenum"].notna() & (sub["valuenum"] >= vmin) & (sub["valuenum"] <= vmax)]
            if len(sub) == 0:
                return pd.Series(dtype=float, name=col_name)
            if agg_fn == "first":
                sub = sub.sort_values("hrs")
                return sub.groupby("hadm_id")["valuenum"].first().rename(col_name)
            return sub.groupby("hadm_id")["valuenum"].agg(agg_fn).rename(col_name)

        lab_df = coh[["hadm_id"]].set_index("hadm_id")
        for s in [
            _agg_lab([100002], -6, 6, "first", 0.1, 25.0, "base_cr"),
            _agg_lab([100011, 100047], -6, 6, "first", 1.5, 10.0, "base_k"),
            _agg_lab([100001, 100045], -6, 6, "first", 20.0, 1500.0, "base_glu"),
            _agg_lab([100007], -6, 6, "first", 3.0, 22.0, "base_hgb"),
            _agg_lab([100046], -6, 4, "first", 15.0, 150.0, "base_ptt"),
            _agg_lab([100030], -6, 6, "first", 0.7, 15.0, "base_inr"),
            _agg_lab([100046], 4, 24, "max", 15.0, 150.0, "max_ptt_24h"),
            _agg_lab([100011, 100047], 6, 24, "max", 1.5, 10.0, "max_k_24h"),
            _agg_lab([100001, 100045], 6, 24, "min", 15.0, 1500.0, "min_glu_24h"),
            _agg_lab([100002], 24, 72, "max", 0.1, 25.0, "max_cr_72h"),
            _agg_lab([100002], 24, 168, "max", 0.1, 25.0, "max_cr_7d"),
            _agg_lab([100001, 100045], 24, 72, "min", 15.0, 1500.0, "min_glu_72h"),
            _agg_lab([100011, 100047], 24, 72, "max", 1.5, 10.0, "max_k_72h"),
            _agg_lab([100007], 24, 96, "min", 2.0, 22.0, "min_hgb_96h"),
            _agg_lab([100030], 24, 96, "max", 0.7, 20.0, "max_inr_96h"),
            _agg_lab([100144], 6, 24, "max", 0.0, 150.0, "vanc_max_24h", True),
            _agg_lab([100144], 6, 48, "max", 0.0, 150.0, "vanc_max_48h", True),
            _agg_lab([100135], 6, 48, "max", 0.0, 100.0, "tacro_max_48h", True),
            _agg_lab([100136], 6, 48, "max", 0.0, 15.0, "digoxin_max_48h", True),
            _agg_lab([100216], 6, 48, "max", 0.0, 80.0, "phenytoin_max_48h", True),
            _agg_lab([100153], 6, 48, "max", 0.0, 300.0, "valproate_max_48h", True),
            _agg_lab([100240], 6, 48, "max", 0.0, 10.0, "lithium_max_48h", True),
            _agg_lab([100304], 6, 48, "max", 0.0, 50.0, "gentamicin_max_48h", True),
        ]:
            lab_df[s.name] = s
        lab_df = lab_df.reset_index()

        elig_cr72 = lab_df["base_cr"].notna() & lab_df["max_cr_72h"].notna() & (lab_df["base_cr"] < 4.0)
        lab_df["aki_72h"] = np.where(
            elig_cr72,
            ((lab_df["max_cr_72h"] - lab_df["base_cr"] >= 0.3) | (lab_df["max_cr_72h"] >= 1.5 * lab_df["base_cr"])).astype(float),
            np.nan,
        )
        elig_cr7d = lab_df["base_cr"].notna() & lab_df["max_cr_7d"].notna() & (lab_df["base_cr"] < 4.0)
        lab_df["aki_7d"] = np.where(
            elig_cr7d,
            ((lab_df["max_cr_7d"] - lab_df["base_cr"] >= 0.3) | (lab_df["max_cr_7d"] >= 1.5 * lab_df["base_cr"])).astype(float),
            np.nan,
        )
        elig_glu = lab_df["base_glu"].notna() & lab_df["min_glu_72h"].notna() & (lab_df["base_glu"] >= 70.0)
        lab_df["hypo_70_72h"] = np.where(elig_glu, (lab_df["min_glu_72h"] < 70.0).astype(float), np.nan)
        lab_df["hypo_54_72h"] = np.where(elig_glu, (lab_df["min_glu_72h"] < 54.0).astype(float), np.nan)
        elig_k = lab_df["base_k"].notna() & lab_df["max_k_72h"].notna() & (lab_df["base_k"] < 5.5)
        lab_df["hyperk_55_72h"] = np.where(elig_k, (lab_df["max_k_72h"] >= 5.5).astype(float), np.nan)
        lab_df["hyperk_60_72h"] = np.where(elig_k, (lab_df["max_k_72h"] >= 6.0).astype(float), np.nan)
        elig_hgb = lab_df["base_hgb"].notna() & lab_df["min_hgb_96h"].notna() & (lab_df["base_hgb"] >= 8.0)
        lab_df["hgb_drop2_96h"] = np.where(elig_hgb, ((lab_df["base_hgb"] - lab_df["min_hgb_96h"]) >= 2.0).astype(float), np.nan)
        elig_inr = lab_df["base_inr"].notna() & lab_df["max_inr_96h"].notna() & (lab_df["base_inr"] < 3.0)
        lab_df["inr_ge4_96h"] = np.where(elig_inr, (lab_df["max_inr_96h"] >= 4.0).astype(float), np.nan)

        p_lab = out / "nwicu_labs_outcomes.parquet"
        lab_df.to_parquet(p_lab, index=False)
        print(f"    NWICU labs & outcomes saved: {len(lab_df):,} rows ({time.time()-t0:.1f}s)", flush=True)
        return {"cohort": p_coh, "exposures": p_exp, "labs": p_lab}
