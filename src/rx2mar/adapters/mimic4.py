"""
MIMIC-IV v3.1 4-Source Medication Reconciliation & Clinical Outcome Extractor.

Solves all empirically verified MIMIC-IV medication engineering traps:
  1. Filters prescriptions.drug_type = 'MAIN' to eliminate 1:N diluent fan-out.
  2. Joins hosp.pharmacy to capture PRN / sliding-scale flags and true order entertime.
  3. Resolves route-sensitive drugs (heparin_iv vs heparin_subq, vancomycin_iv vs oral)
     for eMAR via pharmacy_id linkage (bypassing emar_detail.route 99.9% NULL bug).
  4. Reconciles 3 execution sources: hosp.emar (given taxonomy) U icu.inputevents U ed.pyxis.
  5. Extracts comorbidities, baseline/post labs, ADE outcomes, and TDM blood drug levels.
"""
from __future__ import annotations

import time
from pathlib import Path
from typing import Dict, List, Optional
import numpy as np
import pandas as pd
import psycopg2

from rx2mar.ontology import DrugOntology


def _sql_in(items: List[str]) -> str:
    escaped = [x.replace("'", "''") for x in items]
    return "(" + ", ".join(f"'{x}'" for x in escaped) + ")"


class Mimic4Extractor:
    def __init__(self, db_cfg: Dict, ontology: DrugOntology) -> None:
        self.db_cfg = db_cfg
        self.ont = ontology

    def _connect(self):
        return psycopg2.connect(
            host=self.db_cfg["host"],
            port=self.db_cfg["port"],
            dbname=self.db_cfg["dbname"],
            user=self.db_cfg["user"],
        )

    def extract_warehouse(
        self,
        out_dir: str | Path,
        limit_hadms: Optional[int] = None,
    ) -> Dict[str, Path]:
        """Materialize mimic4_cohort, mimic4_exposures_24h, and mimic4_labs_outcomes parquet files."""
        t0 = time.time()
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        conn = self._connect()
        cur = conn.cursor()

        # 1. Build full eligible admission cohort (LOS >= 24h, adult age >= 18) across ALL eras
        # (includes 2008-2013 pre-eMAR for QBA transport + 2014-2022 eMAR era for primary audit!)
        lim_sql = f"LIMIT {int(limit_hadms)}" if limit_hadms else ""
        print("[MIMIC-IV] 1/5 Building eligible admission cohort & comorbidity flags...", flush=True)
        cur.execute(f"""
            DROP TABLE IF EXISTS tmp_rx2mar_coh;
            CREATE TEMP TABLE tmp_rx2mar_coh AS
            SELECT
                a.hadm_id,
                a.subject_id,
                a.admittime,
                a.dischtime,
                EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 AS los_hrs,
                p.anchor_age,
                CASE WHEN p.gender = 'M' THEN 1 ELSE 0 END AS is_male,
                p.anchor_year_group,
                CASE
                    WHEN p.anchor_year_group IN ('2017 - 2019', '2020 - 2022') THEN 'emar_high_2017_2022'
                    WHEN p.anchor_year_group = '2014 - 2016' THEN 'emar_mid_2014_2016'
                    ELSE 'pre_emar_2008_2013'
                END AS era_group,
                a.admission_type,
                a.admission_location,
                CASE WHEN a.admission_location ILIKE '%TRANSFER%' THEN 1 ELSE 0 END AS is_transfer,
                a.hospital_expire_flag
            FROM mimiciv_hosp.admissions a
            JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
            WHERE a.dischtime >= a.admittime + INTERVAL '24 hours'
              AND p.anchor_age >= 18
            ORDER BY a.hadm_id
            {lim_sql};
            CREATE UNIQUE INDEX idx_tmp_coh_hadm ON tmp_rx2mar_coh(hadm_id);
            ANALYZE tmp_rx2mar_coh;
        """)
        conn.commit()

        cohort = pd.read_sql("""
            WITH icu_f AS (
                SELECT i.hadm_id,
                       1 AS has_icu,
                       MIN(EXTRACT(EPOCH FROM (i.intime - c.admittime))/3600.0) AS first_icu_hrs
                FROM mimiciv_icu.icustays i
                JOIN tmp_rx2mar_coh c ON i.hadm_id = c.hadm_id
                GROUP BY i.hadm_id
            ),
            ed_f AS (
                SELECT DISTINCT ed.hadm_id, 1 AS has_ed
                FROM mimiciv_ed.edstays ed
                JOIN tmp_rx2mar_coh c ON ed.hadm_id = c.hadm_id
            ),
            em_f AS (
                SELECT DISTINCT e.hadm_id, 1 AS has_any_emar
                FROM mimiciv_hosp.emar e
                JOIN tmp_rx2mar_coh c ON e.hadm_id = c.hadm_id
            ),
            dx_f AS (
                SELECT d.hadm_id,
                       MAX(CASE WHEN (d.icd_version=10 AND d.icd_code ~ '^(E08|E09|E10|E11|E13)') OR (d.icd_version=9 AND d.icd_code ~ '^250') THEN 1 ELSE 0 END) AS dx_diabetes,
                       MAX(CASE WHEN (d.icd_version=10 AND d.icd_code ~ '^(N18|N19|I12|I13)') OR (d.icd_version=9 AND d.icd_code ~ '^(585|586|403|404)') THEN 1 ELSE 0 END) AS dx_ckd,
                       MAX(CASE WHEN (d.icd_version=10 AND d.icd_code ~ '^(I50|I110|I130|I132)') OR (d.icd_version=9 AND d.icd_code ~ '^428') THEN 1 ELSE 0 END) AS dx_chf,
                       MAX(CASE WHEN (d.icd_version=10 AND d.icd_code ~ '^(K70|K71|K72|K73|K74|K76)') OR (d.icd_version=9 AND d.icd_code ~ '^(570|571|572)') THEN 1 ELSE 0 END) AS dx_liver,
                       MAX(CASE WHEN (d.icd_version=10 AND d.icd_code ~ '^(A40|A41|R652)') OR (d.icd_version=9 AND d.icd_code ~ '^(038|99591|99592|78552)') THEN 1 ELSE 0 END) AS dx_sepsis,
                       MAX(CASE WHEN (d.icd_version=10 AND d.icd_code ~ '^(C[0-9]{2})') OR (d.icd_version=9 AND d.icd_code ~ '^(1[4-9][0-9]|20[0-8])') THEN 1 ELSE 0 END) AS dx_cancer,
                       MAX(CASE WHEN (d.icd_version=10 AND d.icd_code ~ '^I48') OR (d.icd_version=9 AND d.icd_code ~ '^4273') THEN 1 ELSE 0 END) AS dx_afib
                FROM mimiciv_hosp.diagnoses_icd d
                JOIN tmp_rx2mar_coh c ON d.hadm_id = c.hadm_id
                GROUP BY d.hadm_id
            )
            SELECT c.*,
                   COALESCE(icu_f.has_icu, 0) AS has_icu,
                   icu_f.first_icu_hrs,
                   COALESCE(ed_f.has_ed, 0) AS has_ed,
                   COALESCE(em_f.has_any_emar, 0) AS has_any_emar,
                   COALESCE(dx_f.dx_diabetes, 0) AS dx_diabetes,
                   COALESCE(dx_f.dx_ckd, 0) AS dx_ckd,
                   COALESCE(dx_f.dx_chf, 0) AS dx_chf,
                   COALESCE(dx_f.dx_liver, 0) AS dx_liver,
                   COALESCE(dx_f.dx_sepsis, 0) AS dx_sepsis,
                   COALESCE(dx_f.dx_cancer, 0) AS dx_cancer,
                   COALESCE(dx_f.dx_afib, 0) AS dx_afib
            FROM tmp_rx2mar_coh c
            LEFT JOIN icu_f ON c.hadm_id = icu_f.hadm_id
            LEFT JOIN ed_f ON c.hadm_id = ed_f.hadm_id
            LEFT JOIN em_f ON c.hadm_id = em_f.hadm_id
            LEFT JOIN dx_f ON c.hadm_id = dx_f.hadm_id
        """, conn)
        p_coh = out / "mimic4_cohort.parquet"
        cohort.to_parquet(p_coh, index=False)
        print(f"    Cohort saved: {len(cohort):,} hadms ({time.time()-t0:.1f}s) | eras={cohort['era_group'].value_counts().to_dict()}", flush=True)

        # 2. Pre-resolve exact matching string vocabularies in Python so PostgreSQL uses
        #    btree indexes (emar_idx04, pharmacy_idx03) and zero per-row regex scans!
        print("[MIMIC-IV] 2/5 Resolving drug vocabulary & extracting prescriptions + pharmacy...", flush=True)
        cur.execute("SELECT DISTINCT drug FROM mimiciv_hosp.prescriptions WHERE drug_type = 'MAIN' AND drug IS NOT NULL")
        all_rx_names = pd.Series([r[0] for r in cur.fetchall()])
        keep_rx_names = sorted({
            n for spec in self.ont.drugs.values()
            for n in all_rx_names[spec.match_series(all_rx_names, apply_route_filter=False)].tolist()
        })

        cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL")
        all_em_names = pd.Series([r[0] for r in cur.fetchall()])
        keep_em_names = sorted({
            n for spec in self.ont.drugs.values()
            for n in all_em_names[spec.match_series(all_em_names, apply_route_filter=False)].tolist()
        })

        cur.execute("SELECT DISTINCT medication FROM mimiciv_hosp.pharmacy WHERE medication IS NOT NULL")
        all_ph_names = pd.Series([r[0] for r in cur.fetchall()])
        keep_ph_names = sorted({
            n for spec in self.ont.drugs.values()
            for n in all_ph_names[spec.match_series(all_ph_names, apply_route_filter=False)].tolist()
        })

        cur.execute("SELECT itemid, label FROM mimiciv_icu.d_items WHERE linksto = 'inputevents'")
        inp_items = pd.DataFrame(cur.fetchall(), columns=["itemid", "label"])
        keep_inp_ids = sorted({
            int(iid) for spec in self.ont.drugs.values()
            for iid in inp_items.loc[spec.match_series(inp_items["label"], apply_route_filter=False), "itemid"].tolist()
        })

        cur.execute("SELECT DISTINCT name FROM mimiciv_ed.pyxis WHERE name IS NOT NULL")
        all_px_names = pd.Series([r[0] for r in cur.fetchall()])
        keep_px_names = sorted({
            n for spec in self.ont.drugs.values()
            for n in all_px_names[spec.match_series(all_px_names, apply_route_filter=False)].tolist()
        })
        print(f"    Vocab matched: rx={len(keep_rx_names)}, emar={len(keep_em_names)}, pharm={len(keep_ph_names)}, inp_ids={len(keep_inp_ids)}, pyxis={len(keep_px_names)} ({time.time()-t0:.1f}s)", flush=True)

        df_rx = pd.read_sql("""
            SELECT
                r.hadm_id,
                r.pharmacy_id,
                r.drug,
                r.route,
                EXTRACT(EPOCH FROM (r.starttime - c.admittime))/3600.0 AS hrs,
                EXTRACT(EPOCH FROM (r.stoptime - r.starttime))/3600.0 AS dur_hrs
            FROM mimiciv_hosp.prescriptions r
            JOIN tmp_rx2mar_coh c ON r.hadm_id = c.hadm_id
            WHERE r.drug_type = 'MAIN'
              AND r.drug = ANY(%s)
              AND r.starttime >= c.admittime - INTERVAL '6 hours'
              AND r.starttime <= c.admittime + INTERVAL '48 hours'
        """, conn, params=(keep_rx_names,))
        df_ph = pd.read_sql("""
            SELECT
                ph.hadm_id,
                ph.pharmacy_id,
                EXTRACT(EPOCH FROM (ph.entertime - c.admittime))/3600.0 AS enter_hrs,
                ph.frequency,
                ph.sliding_scale,
                ph.status AS ph_status
            FROM mimiciv_hosp.pharmacy ph
            JOIN tmp_rx2mar_coh c ON ph.hadm_id = c.hadm_id
            WHERE ph.medication = ANY(%s)
              AND ph.starttime >= c.admittime - INTERVAL '12 hours'
              AND ph.starttime <= c.admittime + INTERVAL '48 hours'
        """, conn, params=(keep_ph_names,))
        df_rx = df_rx.merge(df_ph.drop_duplicates(subset=["hadm_id", "pharmacy_id"]), on=["hadm_id", "pharmacy_id"], how="left")
        del df_ph
        print(f"    Rx rows: {len(df_rx):,} ({time.time()-t0:.1f}s)", flush=True)

        # Build clean (hadm_id, pharmacy_id) -> route lookup from ALL MAIN prescriptions for route-sensitive eMAR linkage!
        rx_route_map = (
            df_rx.dropna(subset=["pharmacy_id"])
            .drop_duplicates(subset=["hadm_id", "pharmacy_id"])
            .set_index(["hadm_id", "pharmacy_id"])["route"]
        )

        print("[MIMIC-IV] 3/5 Extracting eMAR, ICU inputevents, and ED pyxis (index-accelerated)...", flush=True)
        df_em = pd.read_sql("""
            SELECT
                e.hadm_id,
                e.pharmacy_id,
                e.medication,
                e.event_txt,
                EXTRACT(EPOCH FROM (e.charttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.emar e
            JOIN tmp_rx2mar_coh c ON e.hadm_id = c.hadm_id
            WHERE e.medication = ANY(%s)
              AND e.charttime >= c.admittime - INTERVAL '6 hours'
              AND e.charttime <= c.admittime + INTERVAL '48 hours'
        """, conn, params=(keep_em_names,))
        print(f"    eMAR rows: {len(df_em):,} ({time.time()-t0:.1f}s)", flush=True)

        # Attach Rx route via (hadm_id, pharmacy_id) where available (fixes emar_detail.route=NULL!)
        df_em["linked_route"] = pd.MultiIndex.from_frame(df_em[["hadm_id", "pharmacy_id"]]).map(rx_route_map).to_numpy()

        df_inp = pd.read_sql("""
            SELECT
                i.hadm_id,
                d.label AS drug,
                EXTRACT(EPOCH FROM (i.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_icu.inputevents i
            JOIN tmp_rx2mar_coh c ON i.hadm_id = c.hadm_id
            JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
            WHERE i.itemid = ANY(%s)
              AND i.amount > 0
              AND COALESCE(i.statusdescription, '') <> 'Rewritten'
              AND i.starttime >= c.admittime - INTERVAL '6 hours'
              AND i.starttime <= c.admittime + INTERVAL '48 hours'
        """, conn, params=(keep_inp_ids,))
        print(f"    ICU inputevents rows: {len(df_inp):,} ({time.time()-t0:.1f}s)", flush=True)

        df_pyx = pd.read_sql("""
            SELECT
                ed.hadm_id,
                px.name AS drug,
                EXTRACT(EPOCH FROM (px.charttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_ed.pyxis px
            JOIN mimiciv_ed.edstays ed ON px.stay_id = ed.stay_id
            JOIN tmp_rx2mar_coh c ON ed.hadm_id = c.hadm_id
            WHERE px.name = ANY(%s)
              AND px.charttime >= c.admittime - INTERVAL '12 hours'
              AND px.charttime <= c.admittime + INTERVAL '24 hours'
        """, conn, params=(keep_px_names,))
        print(f"    ED pyxis rows: {len(df_pyx):,} ({time.time()-t0:.1f}s)", flush=True)

        # 4. Classify and reconcile all 4 sources per (hadm_id, drug_key)!
        # Note: pharmacy.sliding_scale='Y' marks conditional PRN for insulin, whereas for
        # IV heparin drips it marks aPTT-titrated continuous infusions (NOT PRN)!
        print("[MIMIC-IV] 4/5 Reconciling 4 sources per (hadm_id, drug_key)...", flush=True)
        df_rx["is_freq_prn"] = df_rx["frequency"].fillna("").str.contains("PRN", case=False).astype(int)
        df_rx["is_sliding"] = (df_rx["sliding_scale"].fillna("").str.upper() == "Y").astype(int)

        given_set = self.ont.given_status["mimic4"]
        ng_set = self.ont.not_given_status["mimic4"]
        df_em["is_given"] = df_em["event_txt"].isin(given_set).astype(int)
        df_em["is_ng"] = df_em["event_txt"].isin(ng_set).astype(int)

        # Classify Rx (with route filters)
        rx_c = self.ont.classify_frame(df_rx, name_col="drug", route_col="route", apply_route_filter=True)
        rx_c["is_prn"] = np.where(
            rx_c["drug_key"] == "insulin",
            ((rx_c["is_freq_prn"] == 1) | (rx_c["is_sliding"] == 1)).astype(int),
            rx_c["is_freq_prn"].astype(int),
        )
        # Classify eMAR: for route-sensitive drugs (heparin_iv, heparin_subq, vancomycin_iv), use linked_route!
        # For non-route-sensitive drugs (rx_route_include_regex is None), route filter is a no-op anyway.
        em_parts = []
        for k, spec in self.ont.drugs.items():
            if spec.rx_route_include_regex:
                # Special handling: if linked_route is present, enforce route filter!
                # If linked_route is NULL (ED/stat eMAR row with no pharmacy_id), keep for vancomycin_iv
                # (almost all ED stat vancomycin is IV unless name says oral), but require IV keyword for heparin_iv!
                base_m = spec.match_series(df_em["medication"], apply_route_filter=False)
                lr = df_em["linked_route"].fillna("").astype(str)
                has_lr = lr.str.len() > 0
                route_ok = lr.str.contains(spec.rx_route_include_regex, case=False, regex=True)
                if spec.rx_route_exclude_regex:
                    route_ok &= ~lr.str.contains(spec.rx_route_exclude_regex, case=False, regex=True)
                if k == "vancomycin_iv":
                    m = base_m & (route_ok | (~has_lr))
                elif k == "heparin_iv":
                    m = base_m & (route_ok | ((~has_lr) & df_em["medication"].fillna("").str.contains("anti-xa|iabp|impella|iv", case=False)))
                elif k == "heparin_subq":
                    m = base_m & route_ok
                else:
                    m = base_m & route_ok
            else:
                m = spec.match_series(df_em["medication"], apply_route_filter=False)
            if m.any():
                sub = df_em.loc[m, ["hadm_id", "hrs", "is_given", "is_ng", "pharmacy_id"]].copy()
                sub["drug_key"] = k
                em_parts.append(sub)
        em_c = pd.concat(em_parts, ignore_index=True)

        # Classify ICU inputevents (note: Heparin Sodium (Prophylaxis) -> heparin_subq, Heparin Sodium -> heparin_iv!)
        inp_parts = []
        for k, spec in self.ont.drugs.items():
            m = spec.match_series(df_inp["drug"], apply_route_filter=False)
            if k == "heparin_subq":
                m = df_inp["drug"].fillna("").str.contains("heparin.*prophylaxis", case=False, regex=True)
            elif k == "heparin_iv":
                m &= ~df_inp["drug"].fillna("").str.contains("prophylaxis", case=False, regex=True)
            if m.any():
                sub = df_inp.loc[m, ["hadm_id", "hrs"]].copy()
                sub["drug_key"] = k
                inp_parts.append(sub)
        inp_c = pd.concat(inp_parts, ignore_index=True)

        # Classify ED pyxis (exclude heparin_subq ambiguity unless explicitly subq; IV antibiotics/insulin/KCl/furosemide/norepi clean)
        pyx_parts = []
        for k, spec in self.ont.drugs.items():
            if k in ("heparin_iv", "heparin_subq"):
                continue  # Pyxis label 'Heparin Sodium' doesn't distinguish IV bolus vs SubQ vial reliably
            m = spec.match_series(df_pyx["drug"], apply_route_filter=False)
            if m.any():
                sub = df_pyx.loc[m, ["hadm_id", "hrs"]].copy()
                sub["drug_key"] = k
                pyx_parts.append(sub)
        pyx_c = pd.concat(pyx_parts, ignore_index=True)

        # Aggregate per (hadm_id, drug_key) for primary [ -6h, +24h ] window + 48h boundary check!
        rx_24 = rx_c[(rx_c["hrs"] >= -6.0) & (rx_c["hrs"] <= 24.0)]
        rx_agg = rx_24.groupby(["hadm_id", "drug_key"], as_index=False).agg(
            rx_any=("hrs", lambda s: 1),
            rx_has_sched=("is_prn", lambda s: int((s == 0).any())),
            rx_first_hrs=("hrs", "min"),
            rx_entertime_hrs=("enter_hrs", "min"),
            rx_min_dur_hrs=("dur_hrs", "min"),
        )
        rx_agg["rx_prn_only"] = ((rx_agg["rx_any"] == 1) & (rx_agg["rx_has_sched"] == 0)).astype(int)

        em_24 = em_c[(em_c["hrs"] >= -6.0) & (em_c["hrs"] <= 24.0)]
        em_g24 = em_24[em_24["is_given"] == 1].groupby(["hadm_id", "drug_key"], as_index=False).agg(
            emar_given=("hrs", lambda s: 1),
            emar_first_hrs=("hrs", "min"),
            emar_n_doses=("hrs", "count"),
            emar_no_pharm_id=("pharmacy_id", lambda s: int(s.isna().any())),
        )
        em_ng24 = em_24[em_24["is_ng"] == 1].groupby(["hadm_id", "drug_key"], as_index=False).agg(
            emar_not_given=("hrs", lambda s: 1),
        )
        em_g48 = em_c[em_c["is_given"] == 1].groupby(["hadm_id", "drug_key"], as_index=False).agg(
            emar_given_48h=("hrs", lambda s: 1),
        )

        inp_24 = inp_c[(inp_c["hrs"] >= -6.0) & (inp_c["hrs"] <= 24.0)].groupby(["hadm_id", "drug_key"], as_index=False).agg(
            icu_inp_given=("hrs", lambda s: 1),
            icu_inp_first_hrs=("hrs", "min"),
        )
        inp_48 = inp_c.groupby(["hadm_id", "drug_key"], as_index=False).agg(
            icu_inp_given_48h=("hrs", lambda s: 1),
        )

        pyx_24 = pyx_c.groupby(["hadm_id", "drug_key"], as_index=False).agg(
            ed_pyxis_given=("hrs", lambda s: 1),
            ed_pyxis_first_hrs=("hrs", "min"),
        )

        # Outer merge all sources on (hadm_id, drug_key)
        exp = rx_agg
        for tbl in [em_g24, em_ng24, em_g48, inp_24, inp_48, pyx_24]:
            exp = exp.merge(tbl, on=["hadm_id", "drug_key"], how="outer")

        flag_cols = [
            "rx_any", "rx_has_sched", "rx_prn_only",
            "emar_given", "emar_not_given", "emar_given_48h", "emar_no_pharm_id",
            "icu_inp_given", "icu_inp_given_48h", "ed_pyxis_given",
        ]
        for col in flag_cols:
            exp[col] = exp[col].fillna(0).astype("int8")
        exp["emar_n_doses"] = exp["emar_n_doses"].fillna(0).astype("int32")

        exp["true_all"] = ((exp["emar_given"] == 1) | (exp["icu_inp_given"] == 1) | (exp["ed_pyxis_given"] == 1)).astype("int8")
        exp["true_all_48h"] = ((exp["emar_given_48h"] == 1) | (exp["icu_inp_given_48h"] == 1) | (exp["ed_pyxis_given"] == 1)).astype("int8")
        exp["true_first_hrs"] = exp[["emar_first_hrs", "icu_inp_first_hrs", "ed_pyxis_first_hrs"]].min(axis=1)
        exp["lag_admin_minus_rx_hrs"] = exp["true_first_hrs"] - exp["rx_first_hrs"]

        p_exp = out / "mimic4_exposures_24h.parquet"
        exp.to_parquet(p_exp, index=False)
        print(f"    Reconciled exposures saved: {len(exp):,} (hadm x drug) pairs ({time.time()-t0:.1f}s)", flush=True)

        # 5. Extract Labs, Outcomes, and TDM blood assays!
        print("[MIMIC-IV] 5/5 Extracting baseline/outcome labs & TDM blood assays...", flush=True)
        # Itemids: Cr=50912, K=50971/50822, Glu=50931/50809, Hgb=51222, PTT=51275, INR=51237,
        #          HeparinAntiXa=51228, Vanc=51009, Digoxin=50917, Phenytoin=50967, Valproate=51008, Lithium=50957, Gentamicin=50929
        labs = pd.read_sql("""
            SELECT
                l.hadm_id,
                l.itemid,
                l.valuenum,
                l.value,
                EXTRACT(EPOCH FROM (l.charttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.labevents l
            JOIN tmp_rx2mar_coh c ON l.hadm_id = c.hadm_id
            WHERE l.itemid IN (50912, 50971, 50822, 50931, 50809, 51222, 51275, 51237, 51228,
                               51009, 50917, 50967, 51008, 50957, 50929)
              AND l.charttime >= c.admittime - INTERVAL '6 hours'
              AND l.charttime <= c.admittime + INTERVAL '168 hours'
        """, conn)
        conn.close()
        print(f"    Lab rows fetched: {len(labs):,} ({time.time()-t0:.1f}s)", flush=True)

        # Build clean per-hadm lab & outcome summary DataFrame
        base = cohort[["hadm_id"]].copy()

        def _agg_lab(itemids, lo_h, hi_h, agg_fn, vmin, vmax, col_name, treat_below_detect_zero=False):
            sub = labs[labs["itemid"].isin(itemids) & (labs["hrs"] >= lo_h) & (labs["hrs"] <= hi_h)].copy()
            if treat_below_detect_zero:
                # Assays like '<5' or '<0.3' often have valuenum=NaN and value starting with '<'
                is_lt = sub["valuenum"].isna() & sub["value"].fillna("").str.strip().str.startswith("<")
                sub.loc[is_lt, "valuenum"] = 0.0
            sub = sub[sub["valuenum"].notna() & (sub["valuenum"] >= vmin) & (sub["valuenum"] <= vmax)]
            if len(sub) == 0:
                return pd.Series(dtype=float, name=col_name)
            if agg_fn == "first":
                sub = sub.sort_values("hrs")
                return sub.groupby("hadm_id")["valuenum"].first().rename(col_name)
            return sub.groupby("hadm_id")["valuenum"].agg(agg_fn).rename(col_name)

        series_list = [
            # Baseline [-6, +6h]
            _agg_lab([50912], -6, 6, "first", 0.1, 25.0, "base_cr"),
            _agg_lab([50971, 50822], -6, 6, "first", 1.5, 10.0, "base_k"),
            _agg_lab([50931, 50809], -6, 6, "first", 20.0, 1500.0, "base_glu"),
            _agg_lab([51222], -6, 6, "first", 3.0, 22.0, "base_hgb"),
            _agg_lab([51275], -6, 4, "first", 15.0, 150.0, "base_ptt"),
            _agg_lab([51237], -6, 6, "first", 0.7, 15.0, "base_inr"),
            # Acute PD windows [4/6, 24h]
            _agg_lab([51275], 4, 24, "max", 15.0, 150.0, "max_ptt_24h"),
            _agg_lab([51228], 4, 24, "max", 0.0, 5.0, "max_antixa_24h", True),
            _agg_lab([50971, 50822], 6, 24, "max", 1.5, 10.0, "max_k_24h"),
            _agg_lab([50931, 50809], 6, 24, "min", 15.0, 1500.0, "min_glu_24h"),
            # Outcome ADE windows (strictly post-24h exposure window: [24, 72h] & [24, 168h]!)
            _agg_lab([50912], 24, 72, "max", 0.1, 25.0, "max_cr_72h"),
            _agg_lab([50912], 24, 168, "max", 0.1, 25.0, "max_cr_7d"),
            _agg_lab([50931, 50809], 24, 72, "min", 15.0, 1500.0, "min_glu_72h"),
            _agg_lab([50971, 50822], 24, 72, "max", 1.5, 10.0, "max_k_72h"),
            _agg_lab([51222], 24, 96, "min", 2.0, 22.0, "min_hgb_96h"),
            _agg_lab([51237], 24, 96, "max", 0.7, 20.0, "max_inr_96h"),
            # TDM Blood Drug Levels: strictly [6, 24h] AND [6, 48h] (count <detect as 0.0!)
            _agg_lab([51009], 6, 24, "max", 0.0, 150.0, "vanc_max_24h", True),
            _agg_lab([51009], 6, 48, "max", 0.0, 150.0, "vanc_max_48h", True),
            _agg_lab([50917], 6, 48, "max", 0.0, 15.0, "digoxin_max_48h", True),
            _agg_lab([50967], 6, 48, "max", 0.0, 80.0, "phenytoin_max_48h", True),
            _agg_lab([51008], 6, 48, "max", 0.0, 300.0, "valproate_max_48h", True),
            _agg_lab([50957], 6, 48, "max", 0.0, 10.0, "lithium_max_48h", True),
            _agg_lab([50929], 6, 48, "max", 0.0, 50.0, "gentamicin_max_48h", True),
        ]
        lab_df = base.set_index("hadm_id")
        for s in series_list:
            lab_df[s.name] = s
        lab_df = lab_df.reset_index()

        # Derive standard clinical ADE binary outcomes (NaN if baseline or follow-up lab missing!)
        # KDIGO Cr AKI: increase >= 0.3 mg/dL OR >= 1.5x baseline (among baseline Cr < 4.0)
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
        # Hypoglycemia <70 & <54 mg/dL in [24, 72h] (among baseline >= 70)
        elig_glu = lab_df["base_glu"].notna() & lab_df["min_glu_72h"].notna() & (lab_df["base_glu"] >= 70.0)
        lab_df["hypo_70_72h"] = np.where(elig_glu, (lab_df["min_glu_72h"] < 70.0).astype(float), np.nan)
        lab_df["hypo_54_72h"] = np.where(elig_glu, (lab_df["min_glu_72h"] < 54.0).astype(float), np.nan)
        # Hyperkalemia >=5.5 & >=6.0 in [24, 72h] (among baseline < 5.5)
        elig_k = lab_df["base_k"].notna() & lab_df["max_k_72h"].notna() & (lab_df["base_k"] < 5.5)
        lab_df["hyperk_55_72h"] = np.where(elig_k, (lab_df["max_k_72h"] >= 5.5).astype(float), np.nan)
        lab_df["hyperk_60_72h"] = np.where(elig_k, (lab_df["max_k_72h"] >= 6.0).astype(float), np.nan)
        # Major Hgb drop >= 2.0 g/dL in [24, 96h] (among baseline >= 8.0)
        elig_hgb = lab_df["base_hgb"].notna() & lab_df["min_hgb_96h"].notna() & (lab_df["base_hgb"] >= 8.0)
        lab_df["hgb_drop2_96h"] = np.where(elig_hgb, ((lab_df["base_hgb"] - lab_df["min_hgb_96h"]) >= 2.0).astype(float), np.nan)
        # Supratherapeutic INR >= 4.0 in [24, 96h] (among baseline INR < 3.0)
        elig_inr = lab_df["base_inr"].notna() & lab_df["max_inr_96h"].notna() & (lab_df["base_inr"] < 3.0)
        lab_df["inr_ge4_96h"] = np.where(elig_inr, (lab_df["max_inr_96h"] >= 4.0).astype(float), np.nan)

        p_lab = out / "mimic4_labs_outcomes.parquet"
        lab_df.to_parquet(p_lab, index=False)
        print(f"    Labs & outcomes saved: {len(lab_df):,} rows ({time.time()-t0:.1f}s)", flush=True)
        return {"cohort": p_coh, "exposures": p_exp, "labs": p_lab}
