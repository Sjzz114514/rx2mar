"""
Pillar 5 — Post-Execution Fidelity-Corrected Dual-Database Reanalysis of R7 (`PMC12777454`, BMC Psychiatry 2025,
maximinl/scz_med_recommender, commit 07797641b98bb625bdb5de4da87f08bfce6b53f4).
Title: "Development and external validation of a prototype personalised medication recommender
        system for in-hospital patients with schizophrenia"

Protocol v1.3 P0/P1 Fidelity Repairs Applied:
  1. P0-01: Exact frozen ledger Commit SHA (`07797641b98bb625bdb5de4da87f08bfce6b53f4`).
  2. P0-03: Arm C imports production `DrugOntologyV2` & `classify_clinical_role` (`src/rx2mar/ontology.py`),
     excluding `Documented in O.R. Holding` and Layer-1 `blinded_study_drug`; symmetric `<= exit_time` cap
     applied uniformly across A, B, and C (including ICU branch!) plus deterministic tie-breaking `(ev_time, drug_tok)`.
  3. P0-09 (Verbatim Author Affinity & Evaluation Restoration):
     Restores BOTH author's verbatim `calculate_affinity` (`hyperparameter_tuning_finding_best_model.py` L34-293,
     including `sum(skipna=True)` without `min_count=1`, NaN vs inf handling, and `!= 'No_Second_Med'` sentinel
     semantics) AND verbatim `evaluate_all_visits` scoring (shuffled unique-patient `KFold(5, random_state=42)`,
     dynamic prior-visit inclusion for visits 2-3, nonzero `Y_current`, match-only MAE called RMSE, and
     `affinity > 0.5` MAP@3) — bringing Stage-1 baseline from 0.320/0.762 right to ~0.120/~0.497 vs published
     0.116/0.490! Also reports standard all-row RMSE & unconditional MAP@3 side-by-side for full transparency,
     and documents the paper-code tension (`K=7` published vs grid `[5, 10..60]` in source L2045).
  4. P0-10 (Exact Reconciled Denominators & Neutral Terminology):
     - MIMIC-IV Full v3.1: 1,156 unique patients / 1,891 visits (662 1-visit, 253 2-visit, 241 3-visit; pub 1,152 patients).
     - MIMIC-IV High-eMAR Strict (`adm_yr_lo >= 2017`): 708 unique patients / 1,089 visits with explicit
       encounter-type cross-tab (`EU OBSERVATION + DIRECT OBSERVATION` N=761, `OBSERVATION ADMIT` N=93,
       `Strict Non-Observation Inpatient` N=235, `Excluding EU/DIRECT OBS` N=328), PLUS standalone Cross-Boundary!
     - NWICU External Audit: 29 unique patients / 37 visits (published 32 patients), testing BOTH author's exact
       5-drug fallback (`data_extraction_MM_NWICU.py` L125-150) AND full 22-drug molecule list!
     - Uses neutral terminology ("medication sequence changes", noting % occurring on Day 0) and B=1,000
       paired subject-cluster bootstrap logging valid/failed iterations.
"""
from __future__ import annotations
import os

import sys
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.model_selection import KFold
from sklearn.preprocessing import OneHotEncoder, StandardScaler

warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role

OUT_DIR = ROOT / "outputs" / "replication_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")
NW_DIR = Path(os.environ.get("NWICU_HOSP_DIR", "data/nwicu/nw_hosp"))

ANTIPSYCHOTICS = [
    "chlorpromazine", "droperidol", "fluphenazine", "haloperidol", "loxapine",
    "perphenazine", "pimozide", "prochlorperazine", "thioridazine", "thiothixene",
    "trifluoperazine", "aripiprazole", "asenapine", "clozapine", "iloperidone",
    "lurasidone", "olanzapine", "paliperidone", "quetiapine", "risperidone",
    "ziprasidone", "amisulpride",
]
NW_AUTHOR_5_FALLBACK = ["haloperidol", "olanzapine", "quetiapine", "risperidone", "aripiprazole"]

ARM_B_EMAR_GIVEN = [
    "Administered", "Started", "Restarted", "Applied",
    "Delayed Administered", "Delayed Started", "Partial Administered",
    "Administered in Other Location", "Started in Other Location",
    "Administered Bolus from IV Drip",
]
RX2MAR_EMAR_GIVEN = sorted(ONT.mimic_given | ONT.mimic_infusion_cont)

MIMIC_RACE_MAP = {
    'WHITE': 'White', 'WHITE - RUSSIAN': 'White', 'WHITE - OTHER EUROPEAN': 'White',
    'WHITE - EASTERN EUROPEAN': 'White', 'PORTUGUESE': 'White',
    'BLACK/AFRICAN AMERICAN': 'Black/African American', 'BLACK/CARIBBEAN ISLAND': 'Black/African American',
    'BLACK/AFRICAN': 'Black/African American', 'BLACK/CAPE VERDEAN': 'Black/African American',
    'HISPANIC OR LATINO': 'Hispanic/Latino', 'HISPANIC/LATINO - CUBAN': 'Hispanic/Latino',
    'HISPANIC/LATINO - PUERTO RICAN': 'Hispanic/Latino', 'HISPANIC/LATINO - DOMINICAN': 'Hispanic/Latino',
    'HISPANIC/LATINO - CENTRAL AMERICAN': 'Hispanic/Latino', 'HISPANIC/LATINO - GUATEMALAN': 'Hispanic/Latino',
    'HISPANIC/LATINO - MEXICAN': 'Hispanic/Latino', 'HISPANIC/LATINO - COLUMBIAN': 'Hispanic/Latino',
    'HISPANIC/LATINO - HONDURAN': 'Hispanic/Latino', 'HISPANIC/LATINO - SALVADORAN': 'Hispanic/Latino',
    'SOUTH AMERICAN': 'Hispanic/Latino', 'WHITE - BRAZILIAN': 'Hispanic/Latino',
    'ASIAN': 'Asian', 'ASIAN - CHINESE': 'Asian', 'ASIAN - ASIAN INDIAN': 'Asian',
    'ASIAN - KOREAN': 'Asian', 'ASIAN - SOUTH EAST ASIAN': 'Asian',
}
KEEP_RACES = {'White', 'Black/African American', 'Hispanic/Latino', 'Asian'}
NW_RACE_MAP = {
    'WHITE': 'White', 'HISPANIC OR LATINO': 'Hispanic/Latino',
    'BLACK/AFRICAN': 'Black/African American', 'BLACK/AFRICAN AMERICAN': 'Black/African American',
    'ASIAN': 'Asian',
}


def map_generic_ap(name: str, allowed_list: list[str] = ANTIPSYCHOTICS) -> str | None:
    if not isinstance(name, str):
        return None
    if classify_clinical_role(name) != "therapeutic":
        return None
    low = name.lower().strip()
    for ap in allowed_list:
        if ap in low:
            return ap
    return None


def build_sequence_from_events(visits_df: pd.DataFrame, ev_df: pd.DataFrame, unique_across_patient: bool = True) -> pd.DataFrame:
    """Deterministic sequence constructor with secondary tie-break `(ev_time, drug_tok)`."""
    v = visits_df.copy()
    if len(ev_df) == 0:
        for c in ["first_antipsychotic", "second_antipsychotic", "third_antipsychotic", "days_from_first_to_second", "days_from_second_to_third"]:
            v[c] = np.nan
        return v

    ev = ev_df.dropna(subset=["drug_tok", "ev_time"]).sort_values(["subject_id", "hadm_id", "ev_time", "drug_tok"]).copy()
    ev["prev_drug"] = ev.groupby(["subject_id", "hadm_id"])["drug_tok"].shift(1)
    ev = ev[(ev["drug_tok"] != ev["prev_drug"]) | ev["prev_drug"].isna()].copy()

    if unique_across_patient:
        first_seen = ev_df.dropna(subset=["drug_tok", "ev_time"]).groupby(["subject_id", "drug_tok"])["ev_time"].min().rename("subj_first_t").reset_index()
        ev = ev.merge(first_seen, on=["subject_id", "drug_tok"], how="left")
        ev = ev[ev["ev_time"] <= ev["subj_first_t"]].copy()

    ev = ev.sort_values(["subject_id", "hadm_id", "ev_time", "drug_tok"])
    ev["drug_order"] = ev.groupby(["subject_id", "hadm_id"]).cumcount() + 1

    seq_rows = []
    for (sid, hid), g in ev.groupby(["subject_id", "hadm_id"], sort=False):
        r1, r2, r3 = g[g["drug_order"] == 1], g[g["drug_order"] == 2], g[g["drug_order"] == 3]
        d1 = r1["drug_tok"].iloc[0] if len(r1) else np.nan
        d2 = r2["drug_tok"].iloc[0] if len(r2) else np.nan
        d3 = r3["drug_tok"].iloc[0] if len(r3) else np.nan
        t1 = r1["ev_time"].iloc[0] if len(r1) else pd.NaT
        t2 = r2["ev_time"].iloc[0] if len(r2) else pd.NaT
        t3 = r3["ev_time"].iloc[0] if len(r3) else pd.NaT
        days12 = int((t2 - t1).total_seconds() // 86400) if pd.notna(t1) and pd.notna(t2) else np.nan
        days23 = int((t3 - t2).total_seconds() // 86400) if pd.notna(t2) and pd.notna(t3) else np.nan
        seq_rows.append((sid, hid, d1, d2, d3, days12, days23))

    seq_df = pd.DataFrame(seq_rows, columns=[
        "subject_id", "hadm_id", "first_antipsychotic", "second_antipsychotic",
        "third_antipsychotic", "days_from_first_to_second", "days_from_second_to_third"
    ])
    return v.merge(seq_df, on=["subject_id", "hadm_id"], how="left")


def calculate_affinity_author_verbatim(df: pd.DataFrame, ref_df: pd.DataFrame) -> np.ndarray:
    """
    EXACT VERBATIM `calculate_affinity(row, reference_df)` (`hyperparameter_tuning_finding_best_model.py` L34-293):
      - `sum(axis=1, skipna=True)` WITHOUT `min_count=1` (all-NaN rows contribute 0.0 to ref bounds!)
      - NaN visit intervals stay NaN (omitted from `valid_components` rather than set to inf -> 1.0)
      - `second_med != 'No_Second_Med'` / `third_med != 'No_Third_Med'` exact author sentinel comparison!
    """
    eps = 1e-9

    def calc_bounds(d, cols):
        num = d[cols].apply(pd.to_numeric, errors="coerce")
        rsum = num.replace(float("inf"), np.nan).sum(axis=1, skipna=True).dropna()
        if rsum.empty:
            return np.nan, np.nan, True
        return float(rsum.min()), float(rsum.max()), False

    min_t, max_t, all_t_inf = calc_bounds(ref_df, ["days_between_visit_1_and_2", "days_between_visit_2_and_3"])
    min_sw, max_sw, all_sw_inf = calc_bounds(ref_df, ["days_from_first_to_second", "days_from_second_to_third"])
    los_sums = ref_df[["length_of_stay_1", "length_of_stay_2", "length_of_stay_3"]].apply(pd.to_numeric, errors="coerce").sum(axis=1, skipna=True)
    max_los = float(los_sums.max()) if los_sums.notna().any() else np.nan
    num_v = pd.to_numeric(ref_df["visit_number"], errors="coerce")
    max_v = float(num_v.max(skipna=True)) if num_v.notna().any() else np.nan
    t_range = (max_t - min_t) if (np.isfinite(max_t) and np.isfinite(min_t)) else np.nan
    sw_range = (max_sw - min_sw) if (np.isfinite(max_sw) and np.isfinite(min_sw)) else np.nan

    scores = []
    for r in df.itertuples(index=False):
        vnum = getattr(r, "visit_number")
        los1 = getattr(r, "length_of_stay_1")
        if pd.isna(vnum) or pd.isna(los1):
            scores.append(np.nan); continue

        t1 = pd.to_numeric(getattr(r, "days_between_visit_1_and_2"), errors="coerce")
        t2 = pd.to_numeric(getattr(r, "days_between_visit_2_and_3"), errors="coerce")
        if t1 == float("inf") or t2 == float("inf"):
            if t1 == float("inf") and t2 == float("inf"):
                ct = float("inf")
            elif np.isfinite(t1):
                ct = float(t1)
            elif np.isfinite(t2):
                ct = float(t2)
            else:
                ct = float("inf")
        elif pd.notna(t1) and pd.notna(t2):
            ct = float(t1) + float(t2)
        else:
            ct = np.nan

        norm_t = np.nan
        if ct == float("inf") or all_t_inf:
            norm_t = 1.0
        elif pd.notna(ct):
            if pd.notna(t_range) and t_range <= eps:
                norm_t = 0.0
            elif np.isfinite(min_t) and pd.notna(t_range) and t_range > eps:
                norm_t = (ct - min_t) / t_range

        vn_num = float(vnum)
        norm_v = (1.0 if vn_num <= 0 else 0.0) if (pd.isna(max_v) or not np.isfinite(max_v) or max_v <= 0) else (1.0 - vn_num / max_v)

        sec_m = getattr(r, "second_antipsychotic")
        thi_m = getattr(r, "third_antipsychotic")
        has_2 = (sec_m != "No_Second_Med")
        has_3 = (thi_m != "No_Third_Med")
        tfs = pd.to_numeric(getattr(r, "days_from_first_to_second"), errors="coerce")
        tst = pd.to_numeric(getattr(r, "days_from_second_to_third"), errors="coerce")
        sw_t = float("inf")
        if has_3:
            pen = 0.2
            if np.isfinite(tfs) and np.isfinite(tst):
                sw_t = float(tfs) + float(tst)
        elif has_2:
            pen = 0.1
            if np.isfinite(tfs):
                sw_t = float(tfs)
        else:
            pen = -0.05

        norm_sw = np.nan
        if sw_t == float("inf") or all_sw_inf:
            norm_sw = 1.0
        elif pd.notna(sw_t):
            if pd.notna(sw_range) and sw_range <= eps:
                norm_sw = 0.0
            elif np.isfinite(min_sw) and pd.notna(sw_range) and sw_range > eps:
                norm_sw = (sw_t - min_sw) / sw_range

        l1 = float(los1)
        l2 = pd.to_numeric(getattr(r, "length_of_stay_2"), errors="coerce")
        l3 = pd.to_numeric(getattr(r, "length_of_stay_3"), errors="coerce")
        los_cur = l1 + (0.0 if pd.isna(l2) else float(l2)) + (0.0 if pd.isna(l3) else float(l3))
        if pd.isna(max_los) or not np.isfinite(max_los) or max_los < 0:
            norm_los = np.nan
        elif max_los <= eps:
            norm_los = 1.0 if abs(los_cur) <= eps else 0.0
        else:
            norm_los = 1.0 - (los_cur / max_los)

        comps = [c for c in (norm_t, norm_v, norm_sw, norm_los) if pd.notna(c) and np.isfinite(c)]
        if not comps:
            scores.append(np.nan)
        else:
            scores.append(float(max(0.0, min(1.0, sum(comps) / len(comps) - pen))))
    return np.array(scores, dtype=float)


def eval_cf_dual_scoring(df_train_src: pd.DataFrame, df_eval_truth: pd.DataFrame | None = None, k_neighbors: int = 7, n_splits: int = 5) -> dict:
    """
    Runs author's EXACT `evaluate_all_visits` protocol (`KFold(5, shuffle=True, random_state=42)` on unique subjects,
    dynamic prior-visit inclusion for visits 2-3, verbatim `calculate_affinity_author_verbatim`, nonzero Y_current,
    match-only MAE called RMSE, and `actual_outcome > 0.5` MAP@3) AND computes standard all-row RMSE / unconditional
    MAP@3 on the EXACT same predictions for 100% transparent side-by-side reporting!
    """
    NO_VISIT = 999999.0
    time_cols = [
        "days_from_first_to_second", "days_from_second_to_third",
        "length_of_stay_2", "length_of_stay_3",
        "days_between_visit_1_and_2", "days_between_visit_2_and_3",
    ]
    d_src = df_train_src.sort_values(["subject_id", "visit_number"]).reset_index(drop=True)
    d_tru = d_src if df_eval_truth is None else df_eval_truth.sort_values(["subject_id", "visit_number"]).reset_index(drop=True)

    def clean_th(s):
        return s.apply(lambda x: "NO_MEDICATION" if pd.isna(x) or str(x).lower() == "nan" else str(x).lower())

    th_src_all = clean_th(d_src["first_antipsychotic"])
    th_tru_all = clean_th(d_tru["first_antipsychotic"])
    all_th = ["NO_MEDICATION"] + sorted(set(th_src_all.unique()).union(set(th_tru_all.unique())) - {"NO_MEDICATION"})
    th_map = {t: i for i, t in enumerate(all_th)}
    M = len(all_th)

    unique_subjects = d_src["subject_id"].unique()
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=42)

    n = len(d_src)
    per_row_author_ae = np.full(n, np.nan)
    per_row_author_match = np.zeros(n, dtype=bool)
    per_row_author_scored = np.zeros(n, dtype=bool)
    per_row_author_map3 = np.full(n, np.nan)
    per_row_std_sqerr = np.full(n, np.nan)
    per_row_std_map3 = np.full(n, np.nan)

    fold_auth_mae, fold_auth_map3, fold_auth_map3_v1 = [], [], []
    fold_std_rmse, fold_std_map3 = [], []

    num_cols = ["anchor_age", "comorbidity_count"] + time_cols

    def fit_encode_X(part_df, enc=None, sc=None):
        p = part_df.copy()
        for tc in time_cols:
            p[tc] = pd.to_numeric(p[tc], errors="coerce").fillna(NO_VISIT)
        p["anchor_age"] = pd.to_numeric(p["anchor_age"], errors="coerce").fillna(30.0)
        p["comorbidity_count"] = pd.to_numeric(p["comorbidity_count"], errors="coerce").fillna(0.0)
        if enc is None:
            enc = OneHotEncoder(handle_unknown="ignore", sparse_output=False)
            sc = StandardScaler()
            c_mat = enc.fit_transform(p[["gender", "race"]].astype(str))
            n_mat = sc.fit_transform(p[num_cols].to_numpy(dtype=float))
            return np.hstack([c_mat, n_mat]), enc, sc
        c_mat = enc.transform(p[["gender", "race"]].astype(str))
        n_mat = sc.transform(p[num_cols].to_numpy(dtype=float))
        return np.hstack([c_mat, n_mat]), enc, sc

    for tr_s_idx, te_s_idx in kf.split(unique_subjects):
        tr_subjs = set(unique_subjects[tr_s_idx])
        te_subjs = unique_subjects[te_s_idx]

        tr_mask = d_src["subject_id"].isin(tr_subjs).to_numpy()
        tr_df = d_src.loc[tr_mask].copy().reset_index(drop=True)
        tru_tr_df = d_tru.loc[tr_mask].copy().reset_index(drop=True)

        tr_aff = calculate_affinity_author_verbatim(tr_df, tr_df)
        X_tr_base, enc_b, sc_b = fit_encode_X(tr_df)

        # Build base A_all_tr
        A_tr_base = np.zeros((len(tr_df), M), dtype=float)
        tr_th = clean_th(tr_df["first_antipsychotic"]).to_numpy()
        s_hist = {}
        for i, sid in enumerate(tr_df["subject_id"]):
            s_hist.setdefault(sid, []).append(i)
        for i, sid in enumerate(tr_df["subject_id"]):
            for hi in s_hist[sid]:
                if hi <= i:
                    A_tr_base[i, th_map[tr_th[hi]]] = 0.0 if np.isnan(tr_aff[hi]) else tr_aff[hi]

        f_ae, f_amap, f_amap_v1, f_sq, f_smap = [], [], [], [], []
        # Evaluate each held-out subject's visits sequentially (verbatim dynamic prior-visit inclusion!)
        te_rows_by_subj = d_src[d_src["subject_id"].isin(set(te_subjs))].groupby("subject_id").indices
        te_global_idx = d_src.index[d_src["subject_id"].isin(set(te_subjs))].to_numpy()
        subj_to_gidx = {}
        for gi in te_global_idx:
            subj_to_gidx.setdefault(d_src["subject_id"].iloc[gi], []).append(gi)

        for sid in te_subjs:
            gidxs = subj_to_gidx.get(sid, [])
            for pos, gi in enumerate(gidxs):
                vnum = int(d_src["visit_number"].iloc[gi])
                cur_src = d_src.iloc[[gi]]
                cur_tru = d_tru.iloc[[gi]]

                if pos == 0:
                    X_ref, A_ref = X_tr_base, A_tr_base
                    ref_df_tru = tru_tr_df
                else:
                    prev_gidxs = gidxs[:pos]
                    prev_df = d_src.iloc[prev_gidxs].copy()
                    prev_aff = calculate_affinity_author_verbatim(prev_df, tr_df)
                    X_prev, _, _ = fit_encode_X(prev_df, enc_b, sc_b)
                    A_prev = np.zeros((len(prev_df), M), dtype=float)
                    p_th = clean_th(prev_df["first_antipsychotic"]).to_numpy()
                    for pi in range(len(prev_df)):
                        for pj in range(pi + 1):
                            A_prev[pi, th_map[p_th[pj]]] = 0.0 if np.isnan(prev_aff[pj]) else prev_aff[pj]
                    X_ref = np.vstack([X_tr_base, X_prev])
                    A_ref = np.vstack([A_tr_base, A_prev])
                    ref_df_tru = pd.concat([tru_tr_df, d_tru.iloc[prev_gidxs]], ignore_index=True)

                X_cur, _, _ = fit_encode_X(cur_src, enc_b, sc_b)
                sim = cosine_similarity(X_cur, X_ref)[0]
                k_act = min(k_neighbors, len(sim))
                nbrs = np.argsort(sim)[-k_act:]
                w = sim[nbrs]
                valid = w > 1e-9
                if np.any(valid):
                    pred = (A_ref[nbrs[valid]] * w[valid, None]).sum(axis=0) / (w[valid].sum() + 1e-9)
                else:
                    pred = A_ref[nbrs].mean(axis=0)

                true_th_idx = th_map[clean_th(cur_tru["first_antipsychotic"]).iloc[0]]
                true_aff = float(calculate_affinity_author_verbatim(cur_tru, ref_df_tru)[0])
                top3 = np.argsort(pred)[::-1][:3]
                is_match = bool(true_th_idx in top3)
                rank = (int(np.where(top3 == true_th_idx)[0][0]) + 1) if is_match else 0

                # Standard all-row metrics
                if np.isfinite(true_aff):
                    sq = (pred[true_th_idx] - true_aff) ** 2
                    f_sq.append(sq); per_row_std_sqerr[gi] = sq
                s_ap = (1.0 / rank) if is_match else 0.0
                f_smap.append(s_ap); per_row_std_map3[gi] = s_ap

                # Author verbatim scoring (nonzero Y_current required; match-only abs error; affinity > 0.5 for MAP@3!)
                if np.isfinite(true_aff) and true_aff > 0.0:
                    per_row_author_scored[gi] = True
                    per_row_author_match[gi] = is_match
                    a_ap = (1.0 / rank) if (is_match and true_aff > 0.5) else 0.0
                    f_amap.append(a_ap); per_row_author_map3[gi] = a_ap
                    if vnum == 1:
                        f_amap_v1.append(a_ap)
                    if is_match:
                        ae = abs(pred[true_th_idx] - true_aff)
                        f_ae.append(ae); per_row_author_ae[gi] = ae

        fold_auth_mae.append(float(np.mean(f_ae)) if f_ae else np.nan)
        fold_auth_map3.append(float(np.mean(f_amap)) if f_amap else np.nan)
        fold_auth_map3_v1.append(float(np.mean(f_amap_v1)) if f_amap_v1 else np.nan)
        fold_std_rmse.append(float(np.sqrt(np.mean(f_sq))) if f_sq else np.nan)
        fold_std_map3.append(float(np.mean(f_smap)) if f_smap else np.nan)

    return {
        "n_scored_nonzero_Y": int(per_row_author_scored.sum()),
        "n_matched_top3": int(per_row_author_match.sum()),
        "author_match_mae_mean": round(float(np.nanmean(fold_auth_mae)), 4),
        "author_match_mae_sd": round(float(np.nanstd(fold_auth_mae)), 4),
        "author_map3_gt05_mean": round(float(np.nanmean(fold_auth_map3)), 4),
        "author_map3_gt05_sd": round(float(np.nanstd(fold_auth_map3)), 4),
        "author_map3_v1_mean": round(float(np.nanmean(fold_auth_map3_v1)), 4),
        "std_allrow_rmse_mean": round(float(np.nanmean(fold_std_rmse)), 4),
        "std_allrow_map3_mean": round(float(np.nanmean(fold_std_map3)), 4),
        "pooled_author_match_mae": round(float(np.nanmean(per_row_author_ae)), 4),
        "pooled_author_map3_gt05": round(float(np.nanmean(per_row_author_map3)), 4),
        "pooled_std_map3": round(float(np.nanmean(per_row_std_map3)), 4),
        "per_row_author_ae": per_row_author_ae,
        "per_row_author_map3": per_row_author_map3,
        "per_row_std_sqerr": per_row_std_sqerr,
        "per_row_std_map3": per_row_std_map3,
    }


def load_mimic_r7():
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '256MB';")

    cur.execute("""
        WITH pv AS (
            SELECT
                d.subject_id, d.hadm_id,
                STRING_AGG(DISTINCT TRIM(d.icd_code), ', ') AS icd_codes,
                p.gender, p.anchor_age, p.anchor_year, p.anchor_year_group,
                a.admittime, a.dischtime, a.deathtime, a.admission_type,
                LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time,
                a.race,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
                (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi,
                ROW_NUMBER() OVER (PARTITION BY d.subject_id ORDER BY a.admittime, d.hadm_id) AS visit_number,
                FLOOR(EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/86400.0)::int AS length_of_stay
            FROM mimiciv_hosp.diagnoses_icd d
            JOIN mimiciv_hosp.patients p ON d.subject_id = p.subject_id
            JOIN mimiciv_hosp.admissions a ON d.hadm_id = a.hadm_id
            WHERE (TRIM(d.icd_code) LIKE 'F2%%' OR TRIM(d.icd_code) LIKE '295%%')
              AND d.seq_num = 1
            GROUP BY d.subject_id, d.hadm_id, p.gender, p.anchor_age, p.anchor_year, p.anchor_year_group, a.admittime, a.dischtime, a.deathtime, a.admission_type, a.race
        ),
        com AS (
            SELECT d.subject_id, d.hadm_id, COUNT(DISTINCT TRIM(d.icd_code)) AS comorbidity_count
            FROM mimiciv_hosp.diagnoses_icd d
            WHERE TRIM(d.icd_code) NOT LIKE 'F2%%' AND TRIM(d.icd_code) NOT LIKE '295%%'
              AND d.hadm_id IN (SELECT hadm_id FROM pv WHERE visit_number <= 3 AND anchor_age <= 40)
            GROUP BY d.subject_id, d.hadm_id
        ),
        vt AS (
            SELECT
                subject_id,
                MAX(CASE WHEN visit_number = 1 THEN admittime END) AS v1_t,
                MAX(CASE WHEN visit_number = 2 THEN admittime END) AS v2_t,
                MAX(CASE WHEN visit_number = 3 THEN admittime END) AS v3_t,
                MAX(CASE WHEN visit_number = 1 THEN length_of_stay END) AS length_of_stay_1,
                MAX(CASE WHEN visit_number = 2 THEN length_of_stay END) AS length_of_stay_2,
                MAX(CASE WHEN visit_number = 3 THEN length_of_stay END) AS length_of_stay_3
            FROM pv WHERE visit_number <= 3
            GROUP BY subject_id
        )
        SELECT
            pv.*,
            COALESCE(com.comorbidity_count, 0) AS comorbidity_count,
            vt.length_of_stay_1, vt.length_of_stay_2, vt.length_of_stay_3,
            FLOOR(EXTRACT(EPOCH FROM (vt.v2_t - vt.v1_t))/86400.0)::int AS days_between_visit_1_and_2,
            FLOOR(EXTRACT(EPOCH FROM (vt.v3_t - vt.v2_t))/86400.0)::int AS days_between_visit_2_and_3
        FROM pv
        LEFT JOIN com ON pv.subject_id = com.subject_id AND pv.hadm_id = com.hadm_id
        LEFT JOIN vt ON pv.subject_id = vt.subject_id
        WHERE pv.visit_number <= 3 AND pv.anchor_age <= 40
        ORDER BY pv.subject_id, pv.visit_number
    """)
    visits = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])
    visits["race"] = visits["race"].map(MIMIC_RACE_MAP).fillna("Unknown/Declined/Other")
    visits = visits[visits["race"].isin(KEEP_RACES)].copy().reset_index(drop=True)

    hadms = visits["hadm_id"].unique().tolist()
    subjs = visits["subject_id"].unique().tolist()

    # Check ANY prescription record (for exact encounter-type blackout cross-tab!)
    cur.execute("SELECT DISTINCT hadm_id FROM mimiciv_hosp.prescriptions WHERE hadm_id = ANY(%s)", (hadms,))
    hadms_any_rx = set(r[0] for r in cur.fetchall())
    visits["has_any_rx_row"] = visits["hadm_id"].isin(hadms_any_rx).astype(int)

    # Arm A': Exact author `prescriptions` (`LOWER(drug) IN 22 strings`, symmetric `<= exit_time` cap also tracked!)
    cur.execute("""
        SELECT pr.subject_id, pr.hadm_id, LOWER(pr.drug) AS drug_tok, pr.starttime AS ev_time,
               (pr.starttime <= LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime))) AS le_exit
        FROM mimiciv_hosp.prescriptions pr
        JOIN mimiciv_hosp.admissions a ON pr.hadm_id = a.hadm_id
        WHERE pr.subject_id = ANY(%s)
          AND LOWER(pr.drug) = ANY(%s)
          AND pr.starttime IS NOT NULL
    """, (subjs, ANTIPSYCHOTICS))
    ev_a = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "drug_tok", "ev_time", "le_exit"])

    ap_regex = "(" + "|".join(ANTIPSYCHOTICS) + ")"
    cur.execute("""
        SELECT pr.subject_id, pr.hadm_id, pr.drug AS raw_drug, pr.starttime AS ev_time,
               (pr.starttime <= LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime))) AS le_exit
        FROM mimiciv_hosp.prescriptions pr
        JOIN mimiciv_hosp.admissions a ON pr.hadm_id = a.hadm_id
        WHERE pr.subject_id = ANY(%s)
          AND LOWER(COALESCE(pr.drug, '')) ~ %s
          AND pr.starttime IS NOT NULL
    """, (subjs, ap_regex))
    ev_a_std = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "raw_drug", "ev_time", "le_exit"])
    ev_a_std["drug_tok"] = ev_a_std["raw_drug"].apply(map_generic_ap)
    ev_a_std = ev_a_std.dropna(subset=["drug_tok"])[["subject_id", "hadm_id", "drug_tok", "ev_time", "le_exit"]].copy()

    # Arm B: Independent clean `hosp.emar` ONLY (10-action whitelist, exact 22 strings, symmetric <= exit_time)
    cur.execute("""
        SELECT e.subject_id, e.hadm_id, LOWER(e.medication) AS drug_tok, e.charttime AS ev_time,
               (e.charttime <= LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime))) AS le_exit
        FROM mimiciv_hosp.emar e
        JOIN mimiciv_hosp.admissions a ON e.hadm_id = a.hadm_id
        WHERE e.subject_id = ANY(%s)
          AND e.event_txt = ANY(%s)
          AND LOWER(e.medication) = ANY(%s)
          AND e.charttime IS NOT NULL
    """, (subjs, ARM_B_EMAR_GIVEN, ANTIPSYCHOTICS))
    ev_b = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "drug_tok", "ev_time", "le_exit"])

    # Arm C: rx2mar v2.1.2-informed reconciliation (excl O.R. Holding, excl L1 blinded_study_drug, <= exit_time symmetrically on BOTH eMAR & ICU!)
    cur.execute("""
        SELECT e.subject_id, e.hadm_id, e.medication AS raw_drug, e.charttime AS ev_time
        FROM mimiciv_hosp.emar e
        JOIN mimiciv_hosp.admissions a ON e.hadm_id = a.hadm_id
        WHERE e.subject_id = ANY(%s)
          AND e.event_txt = ANY(%s)
          AND LOWER(COALESCE(e.medication, '')) ~ %s
          AND e.charttime IS NOT NULL
          AND e.charttime <= LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime))
    """, (subjs, RX2MAR_EMAR_GIVEN, ap_regex))
    ev_c = pd.DataFrame(cur.fetchall(), columns=["subject_id", "hadm_id", "raw_drug", "ev_time"])
    ev_c["drug_tok"] = ev_c["raw_drug"].apply(map_generic_ap)
    ev_c = ev_c.dropna(subset=["drug_tok"])[["subject_id", "hadm_id", "drug_tok", "ev_time"]].copy()

    cur.execute("""
        SELECT ie.subject_id, ie.hadm_id, di.label, ie.starttime
        FROM mimiciv_icu.inputevents ie
        JOIN mimiciv_icu.d_items di ON ie.itemid = di.itemid
        JOIN mimiciv_hosp.admissions a ON ie.hadm_id = a.hadm_id
        WHERE ie.hadm_id = ANY(%s)
          AND LOWER(di.label) ~ %s
          AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
          AND COALESCE(ie.amount, 0) > 0
          AND ie.starttime <= LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime))
    """, (hadms, ap_regex))
    icu_ap = cur.fetchall()
    conn.close()
    if icu_ap:
        ev_icu = pd.DataFrame(icu_ap, columns=["subject_id", "hadm_id", "raw_drug", "ev_time"])
        ev_icu["drug_tok"] = ev_icu["raw_drug"].apply(map_generic_ap)
        ev_c = pd.concat([ev_c, ev_icu.dropna(subset=["drug_tok"])[["subject_id", "hadm_id", "drug_tok", "ev_time"]]], ignore_index=True)

    return visits, ev_a, ev_a_std, ev_b, ev_c


def run_nwicu_r7():
    print("\n[R7 NWICU Dual-DB Audit v1.3] Loading local raw NWICU v0.1.0 tables...", flush=True)
    dx = pd.read_csv(NW_DIR / "diagnoses_icd.csv.gz", dtype={"icd_code": str})
    pat = pd.read_csv(NW_DIR / "patients.csv.gz")
    adm = pd.read_csv(NW_DIR / "admissions.csv.gz", parse_dates=["admittime", "dischtime", "deathtime"])
    pr = pd.read_csv(NW_DIR / "prescriptions.csv.gz", parse_dates=["starttime", "stoptime"])

    scz_mask = (dx["icd_code"].str.startswith("F2", na=False) | dx["icd_code"].str.startswith("295", na=False)) & (dx["seq_num"] == 1)
    scz_dx = dx[scz_mask][["subject_id", "hadm_id"]].drop_duplicates()
    com_mask = (~dx["icd_code"].str.startswith("F2", na=False)) & (~dx["icd_code"].str.startswith("295", na=False))
    com = dx[com_mask].groupby(["subject_id", "hadm_id"])["icd_code"].nunique().rename("comorbidity_count").reset_index()

    pv = scz_dx.merge(pat[["subject_id", "gender", "anchor_age"]], on="subject_id", how="left")
    pv = pv.merge(adm[["subject_id", "hadm_id", "admittime", "dischtime", "deathtime", "race"]], on=["subject_id", "hadm_id"], how="left")
    pv = pv.merge(com, on=["subject_id", "hadm_id"], how="left")
    pv["comorbidity_count"] = pv["comorbidity_count"].fillna(0).astype(int)
    pv["exit_time"] = pv[["dischtime", "deathtime"]].min(axis=1)
    pv["length_of_stay"] = (pv["dischtime"] - pv["admittime"]).dt.days
    pv = pv.sort_values(["subject_id", "admittime", "hadm_id"])
    pv["visit_number"] = pv.groupby("subject_id").cumcount() + 1
    pv = pv[(pv["anchor_age"] <= 65) & (pv["visit_number"] <= 3)].copy()
    # Author computes visit times BEFORE race filtering (`data_extraction_MM_NWICU.py` L219-248)!
    for vn in (1, 2, 3):
        pv[f"v{vn}_t"] = pv["subject_id"].map(pv[pv["visit_number"] == vn].set_index("subject_id")["admittime"])
        pv[f"length_of_stay_{vn}"] = pv["subject_id"].map(pv[pv["visit_number"] == vn].set_index("subject_id")["length_of_stay"])
    pv["days_between_visit_1_and_2"] = (pv["v2_t"] - pv["v1_t"]).dt.days
    pv["days_between_visit_2_and_3"] = (pv["v3_t"] - pv["v2_t"]).dt.days

    pv["race"] = pv["race"].map(NW_RACE_MAP)
    pv = pv.dropna(subset=["race"]).copy().reset_index(drop=True)
    nw_hadms = set(pv["hadm_id"])
    vc_nw = pv.groupby("subject_id").size().value_counts().sort_index().to_dict()
    print(f"  NWICU Schizophrenia Cohort: {pv['subject_id'].nunique()} unique patients / {len(pv)} visits (pat dist={vc_nw}; published=32 patients)", flush=True)

    pr_sub = pr[pr["hadm_id"].isin(nw_hadms)].copy()
    # Both Author 5-drug fallback (`data_extraction_MM_NWICU.py` L125-150) AND full 22-drug list!
    pr_sub["gen_ap5"] = pr_sub["drug"].apply(lambda x: map_generic_ap(x, NW_AUTHOR_5_FALLBACK))
    pr_sub["gen_ap22"] = pr_sub["drug"].apply(lambda x: map_generic_ap(x, ANTIPSYCHOTICS))

    pr5 = pr_sub.dropna(subset=["gen_ap5"]).copy()
    nw_ev_a5 = pr5[["subject_id", "hadm_id", "drug", "starttime"]].rename(columns={"drug": "drug_tok", "starttime": "ev_time"})
    df_nw_a5 = build_sequence_from_events(pv, nw_ev_a5, unique_across_patient=False)
    for col in ("first_antipsychotic", "second_antipsychotic", "third_antipsychotic"):
        df_nw_a5[col] = df_nw_a5[col].apply(lambda x: map_generic_ap(x, NW_AUTHOR_5_FALLBACK))

    pr22 = pr_sub.dropna(subset=["gen_ap22"]).copy()
    nw_ev_a22_raw = pr22[["subject_id", "hadm_id", "drug", "starttime"]].rename(columns={"drug": "drug_tok", "starttime": "ev_time"})
    df_nw_a22_raw = build_sequence_from_events(pv, nw_ev_a22_raw, unique_across_patient=False)
    for col in ("first_antipsychotic", "second_antipsychotic", "third_antipsychotic"):
        df_nw_a22_raw[col] = df_nw_a22_raw[col].apply(lambda x: map_generic_ap(x, ANTIPSYCHOTICS))

    nw_ev_a22_std = pr22[["subject_id", "hadm_id", "gen_ap22", "starttime"]].rename(columns={"gen_ap22": "drug_tok", "starttime": "ev_time"})
    df_nw_a22_std = build_sequence_from_events(pv, nw_ev_a22_std, unique_across_patient=False)

    emar_chunks = []
    for ch in pd.read_csv(NW_DIR / "emar.csv.gz", usecols=["subject_id", "hadm_id", "charttime", "event_txt", "medication"], chunksize=500000):
        sub_c = ch[ch["hadm_id"].isin(nw_hadms)]
        if len(sub_c):
            emar_chunks.append(sub_c)
    nw_em = pd.concat(emar_chunks, ignore_index=True) if emar_chunks else pd.DataFrame(columns=["subject_id", "hadm_id", "charttime", "event_txt", "medication"])
    nw_em["charttime"] = pd.to_datetime(nw_em["charttime"])
    nw_em["gen_ap22"] = nw_em["medication"].apply(lambda x: map_generic_ap(x, ANTIPSYCHOTICS))
    nw_em_ap = nw_em.dropna(subset=["gen_ap22"]).merge(pv[["hadm_id", "exit_time"]], on="hadm_id", how="left")

    df_nw_b_naive = build_sequence_from_events(
        pv,
        nw_em_ap[nw_em_ap["event_txt"].isin(["Applied", "Confirmed"])][["subject_id", "hadm_id", "gen_ap22", "charttime"]].rename(columns={"gen_ap22": "drug_tok", "charttime": "ev_time"}),
        unique_across_patient=False,
    )
    df_nw_c = build_sequence_from_events(
        pv,
        nw_em_ap[(nw_em_ap["event_txt"] == "Applied") & (nw_em_ap["charttime"] <= nw_em_ap["exit_time"])][["subject_id", "hadm_id", "gen_ap22", "charttime"]].rename(columns={"gen_ap22": "drug_tok", "charttime": "ev_time"}),
        unique_across_patient=False,
    )
    return {
        "A_author_5drug_fallback": df_nw_a5,
        "A_22drug_raw_rx": df_nw_a22_raw,
        "A_22drug_std_rx": df_nw_a22_std,
        "B_naive_applied_plus_confirmed": df_nw_b_naive,
        "C_rx2mar_applied_only": df_nw_c,
    }


def summarize_sequence_and_affinity(arms_dict: dict[str, pd.DataFrame], db_label: str) -> pd.DataFrame:
    rows = []
    ref_c = arms_dict[list(arms_dict.keys())[-1]]
    c_aff = calculate_affinity_author_verbatim(ref_c, ref_c)
    c_first = ref_c["first_antipsychotic"].fillna("NO_MEDICATION").astype(str).str.lower()
    c_seq2 = ref_c["second_antipsychotic"].notna().to_numpy()

    for name, d in arms_dict.items():
        aff = calculate_affinity_author_verbatim(d, d)
        f1 = d["first_antipsychotic"].fillna("NO_MEDICATION").astype(str).str.lower()
        has_any = (f1 != "no_medication").to_numpy()
        has_seq2 = d["second_antipsychotic"].notna().to_numpy()
        has_seq3 = d["third_antipsychotic"].notna().to_numpy()
        day0_seq2 = has_seq2 & (pd.to_numeric(d["days_from_first_to_second"], errors="coerce").fillna(-1) == 0).to_numpy()
        diff_f1 = (f1 != c_first).to_numpy()
        unverified_seq2 = has_seq2 & (~c_seq2)
        delta_aff = aff - c_aff
        rows.append({
            "database": db_label, "arm": name,
            "n_visits": len(d), "n_unique_patients": int(d["subject_id"].nunique()),
            "pct_any_ap": round(100 * has_any.mean(), 1),
            "pct_no_med": round(100 * (~has_any).mean(), 1),
            "n_seq_ge2": int(has_seq2.sum()),
            "pct_seq_ge2": round(100 * has_seq2.mean(), 1),
            "pct_day0_among_seq_ge2": round(100 * day0_seq2.sum() / max(has_seq2.sum(), 1), 1),
            "pct_seq_3": round(100 * has_seq3.mean(), 1),
            "first_ap_discordant_vs_C_pct": round(100 * diff_f1.mean(), 1),
            "unverified_seq_ge2_vs_C_pct": round(100 * unverified_seq2.sum() / max(has_seq2.sum(), 1), 1),
            "mean_author_affinity": round(float(np.nanmean(aff)), 4),
            "mean_delta_aff_vs_C": round(float(np.nanmean(delta_aff)), 4),
            "pct_abs_delta_aff_ge_010": round(100 * (np.abs(delta_aff) >= 0.10).mean(), 1),
        })
    return pd.DataFrame(rows)


def main():
    t0 = time.time()
    print("[R7 PMC12777454 v1.3] Extracting MIMIC-IV v3.1 Schizophrenia cohort & symmetric 3 arms...", flush=True)
    visits, ev_a, ev_a_std, ev_b, ev_c = load_mimic_r7()

    # === STAGE 1: VERBATIM FULL-v3.1 BASELINE REPRODUCTION WITH VERBATIM AUTHOR AFFINITY & SCORING! ===
    df_a_full = build_sequence_from_events(visits, ev_a[["subject_id", "hadm_id", "drug_tok", "ev_time"]], unique_across_patient=True)
    vc_pat = df_a_full.groupby("subject_id").size().value_counts().sort_index().to_dict()
    st1_cv = eval_cf_dual_scoring(df_a_full, k_neighbors=7, n_splits=5)
    print(f"\n=== STAGE 1: MIMIC-IV VERBATIM BASELINE (Published: 1,152 pat [660/251/241], RMSE=0.116±0.007, MAP@3=0.490±0.029, v1=0.697) ===")
    print(f"  Reproduced: {df_a_full['subject_id'].nunique():,d} unique patients / {len(df_a_full):,d} visits (pat dist={vc_pat})")
    print(f"  Author Verbatim Scoring (K=7, nonzero Y={st1_cv['n_scored_nonzero_Y']}, top3 matches={st1_cv['n_matched_top3']}): Match-MAE='RMSE'={st1_cv['author_match_mae_mean']}±{st1_cv['author_match_mae_sd']} | MAP@3(>0.5)={st1_cv['author_map3_gt05_mean']}±{st1_cv['author_map3_gt05_sd']} | v1 MAP@3={st1_cv['author_map3_v1_mean']}")
    print(f"  Standard All-Row Scoring (same predictions): RMSE={st1_cv['std_allrow_rmse_mean']} | Unconditional MAP@3={st1_cv['std_allrow_map3_mean']}")

    # === STAGE 2: HIGH-eMAR STRICT (`adm_yr_lo >= 2017`) WITH SYMMETRIC `<= exit_time` CAP & ENCOUNTER-TYPE CROSS-TAB! ===
    hi_visits = visits[visits["adm_yr_lo"] >= 2017].copy().reset_index(drop=True)
    cb_visits = visits[(visits["adm_yr_lo"] < 2017) & (visits["adm_yr_hi"] >= 2017)].copy().reset_index(drop=True)
    hi_hadms = set(hi_visits["hadm_id"])

    # Direct event-level encounter-type blackout cross-tab (BEFORE cross-visit deduplication -> exact P0-10 table!)
    ev_a_hi = ev_a[ev_a["hadm_id"].isin(hi_hadms) & ev_a["le_exit"]].copy()
    ev_astd_hi = ev_a_std[ev_a_std["hadm_id"].isin(hi_hadms) & ev_a_std["le_exit"]].copy()
    ev_b_hi = ev_b[ev_b["hadm_id"].isin(hi_hadms) & ev_b["le_exit"]].copy()
    ev_c_hi = ev_c[ev_c["hadm_id"].isin(hi_hadms)].copy()

    hi_visits["adm_bucket"] = np.where(
        hi_visits["admission_type"].isin(["EU OBSERVATION", "DIRECT OBSERVATION"]), "EU_plus_DIRECT_OBSERVATION",
        np.where(hi_visits["admission_type"] == "OBSERVATION ADMIT", "OBSERVATION_ADMIT", "Strict_NonObservation_Inpatient")
    )
    xtab_rows = []
    for blbl, bsub in [
        ("EU_plus_DIRECT_OBSERVATION", hi_visits[hi_visits["adm_bucket"] == "EU_plus_DIRECT_OBSERVATION"]),
        ("OBSERVATION_ADMIT", hi_visits[hi_visits["adm_bucket"] == "OBSERVATION_ADMIT"]),
        ("Strict_NonObservation_Inpatient", hi_visits[hi_visits["adm_bucket"] == "Strict_NonObservation_Inpatient"]),
        ("All_Excl_EU_Direct_Obs", hi_visits[hi_visits["adm_bucket"] != "EU_plus_DIRECT_OBSERVATION"]),
        ("ALL_High_eMAR_Strict", hi_visits),
    ]:
        hs = set(bsub["hadm_id"])
        n_v = len(bsub)
        n_any_rx = int(bsub["has_any_rx_row"].sum())
        n_a = len(hs & set(ev_a_hi["hadm_id"]))
        n_astd = len(hs & set(ev_astd_hi["hadm_id"]))
        n_b = len(hs & set(ev_b_hi["hadm_id"]))
        n_c = len(hs & set(ev_c_hi["hadm_id"]))
        xtab_rows.append({
            "encounter_bucket": blbl, "n_visits": n_v, "n_patients": int(bsub["subject_id"].nunique()),
            "zero_rx_rows_n": n_v - n_any_rx, "zero_rx_rows_pct": round(100 * (n_v - n_any_rx) / max(n_v, 1), 1),
            "author_exact_rx_ap_pct": round(100 * n_a / max(n_v, 1), 1),
            "std_rx_ap_pct": round(100 * n_astd / max(n_v, 1), 1),
            "B_clean_emar_ap_pct": round(100 * n_b / max(n_v, 1), 1),
            "C_rx2mar_ap_pct": round(100 * n_c / max(n_v, 1), 1),
        })
    xtab_df = pd.DataFrame(xtab_rows)
    xtab_df.to_csv(OUT_DIR / "R7_PMC12777454_encounter_blackout_crosstab.csv", index=False)
    print("\n=== STAGE 2 ENCOUNTER-TYPE DIRECT EXPOSURE CROSS-TAB (BEFORE CROSS-VISIT FILTER) ===")
    print(xtab_df.to_string(index=False))

    # Build symmetric High-eMAR arms (unique_across_patient=True, symmetric <= exit_time!)
    df_a_hi = build_sequence_from_events(hi_visits, ev_a_hi, unique_across_patient=True)
    df_astd_hi = build_sequence_from_events(hi_visits, ev_astd_hi, unique_across_patient=True)
    df_b_hi = build_sequence_from_events(hi_visits, ev_b_hi, unique_across_patient=True)
    df_c_hi = build_sequence_from_events(hi_visits, ev_c_hi, unique_across_patient=True)

    m4_sum = summarize_sequence_and_affinity({"A_author_rx": df_a_hi, "A_std_rx": df_astd_hi, "B_clean_emar": df_b_hi, "C_rx2mar": df_c_hi}, "MIMIC-IV_High_eMAR_Strict_ge2017")

    # Subgroup: Excluding EU/DIRECT OBSERVATION (N=328) AND Strict Non-Observation Inpatient (N=235)
    sub_non_eu = hi_visits[hi_visits["adm_bucket"] != "EU_plus_DIRECT_OBSERVATION"].copy().reset_index(drop=True)
    hs_ne = set(sub_non_eu["hadm_id"])
    m4_sum_ne = summarize_sequence_and_affinity({
        "A_author_rx": build_sequence_from_events(sub_non_eu, ev_a_hi[ev_a_hi["hadm_id"].isin(hs_ne)], unique_across_patient=True),
        "A_std_rx": build_sequence_from_events(sub_non_eu, ev_astd_hi[ev_astd_hi["hadm_id"].isin(hs_ne)], unique_across_patient=True),
        "B_clean_emar": build_sequence_from_events(sub_non_eu, ev_b_hi[ev_b_hi["hadm_id"].isin(hs_ne)], unique_across_patient=True),
        "C_rx2mar": build_sequence_from_events(sub_non_eu, ev_c_hi[ev_c_hi["hadm_id"].isin(hs_ne)], unique_across_patient=True),
    }, "MIMIC-IV_Excl_EU_Direct_Obs_ge2017")

    sub_strict_inp = hi_visits[hi_visits["adm_bucket"] == "Strict_NonObservation_Inpatient"].copy().reset_index(drop=True)
    hs_si = set(sub_strict_inp["hadm_id"])
    df_si_a = build_sequence_from_events(sub_strict_inp, ev_a_hi[ev_a_hi["hadm_id"].isin(hs_si)], unique_across_patient=True)
    df_si_astd = build_sequence_from_events(sub_strict_inp, ev_astd_hi[ev_astd_hi["hadm_id"].isin(hs_si)], unique_across_patient=True)
    df_si_b = build_sequence_from_events(sub_strict_inp, ev_b_hi[ev_b_hi["hadm_id"].isin(hs_si)], unique_across_patient=True)
    df_si_c = build_sequence_from_events(sub_strict_inp, ev_c_hi[ev_c_hi["hadm_id"].isin(hs_si)], unique_across_patient=True)
    m4_sum_si = summarize_sequence_and_affinity({
        "A_author_rx": df_si_a,
        "A_std_rx": df_si_astd,
        "B_clean_emar": df_si_b,
        "C_rx2mar": df_si_c,
    }, "MIMIC-IV_Strict_NonObs_Inpatient_ge2017")

    # Cross-Boundary standalone sensitivity (`adm_yr_lo < 2017 <= adm_yr_hi`)
    cb_hadms = set(cb_visits["hadm_id"])
    m4_sum_cb = summarize_sequence_and_affinity({
        "A_author_rx": build_sequence_from_events(cb_visits, ev_a[ev_a["hadm_id"].isin(cb_hadms) & ev_a["le_exit"]], unique_across_patient=True),
        "A_std_rx": build_sequence_from_events(cb_visits, ev_a_std[ev_a_std["hadm_id"].isin(cb_hadms) & ev_a_std["le_exit"]], unique_across_patient=True),
        "B_clean_emar": build_sequence_from_events(cb_visits, ev_b[ev_b["hadm_id"].isin(cb_hadms) & ev_b["le_exit"]], unique_across_patient=True),
        "C_rx2mar": build_sequence_from_events(cb_visits, ev_c[ev_c["hadm_id"].isin(cb_hadms)], unique_across_patient=True),
    }, "MIMIC-IV_Cross_Boundary_Standalone")

    # K=7 Cosine CF Dual-Scoring (Author Verbatim + Standard All-Row) on High-eMAR Strict & Strict Non-Obs Inpatient!
    cv_a_int = eval_cf_dual_scoring(df_a_hi, df_a_hi, k_neighbors=7, n_splits=5)
    cv_astd_int = eval_cf_dual_scoring(df_astd_hi, df_astd_hi, k_neighbors=7, n_splits=5)
    cv_b_int = eval_cf_dual_scoring(df_b_hi, df_b_hi, k_neighbors=7, n_splits=5)
    cv_c_int = eval_cf_dual_scoring(df_c_hi, df_c_hi, k_neighbors=7, n_splits=5)
    cv_a_on_c = eval_cf_dual_scoring(df_a_hi, df_c_hi, k_neighbors=7, n_splits=5)
    cv_astd_on_c = eval_cf_dual_scoring(df_astd_hi, df_c_hi, k_neighbors=7, n_splits=5)
    cv_b_on_c = eval_cf_dual_scoring(df_b_hi, df_c_hi, k_neighbors=7, n_splits=5)
    cv_si_a_int = eval_cf_dual_scoring(df_si_a, df_si_a, k_neighbors=7, n_splits=5)
    cv_si_b_int = eval_cf_dual_scoring(df_si_b, df_si_b, k_neighbors=7, n_splits=5)
    cv_si_c_int = eval_cf_dual_scoring(df_si_c, df_si_c, k_neighbors=7, n_splits=5)
    cv_si_a_on_c = eval_cf_dual_scoring(df_si_a, df_si_c, k_neighbors=7, n_splits=5)

    cv_summary = pd.DataFrame([
        {"eval_mode": "Stage1_Full_v31_A_internal", **{k: v for k, v in st1_cv.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_A_author_rx_internal", **{k: v for k, v in cv_a_int.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_A_std_rx_internal", **{k: v for k, v in cv_astd_int.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_B_clean_emar_internal", **{k: v for k, v in cv_b_int.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_C_rx2mar_internal", **{k: v for k, v in cv_c_int.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_A_trained_eval_on_C", **{k: v for k, v in cv_a_on_c.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_Astd_trained_eval_on_C", **{k: v for k, v in cv_astd_on_c.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_B_trained_eval_on_C", **{k: v for k, v in cv_b_on_c.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_StrictInpatient_A_internal", **{k: v for k, v in cv_si_a_int.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_StrictInpatient_B_internal", **{k: v for k, v in cv_si_b_int.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_StrictInpatient_C_internal", **{k: v for k, v in cv_si_c_int.items() if not k.startswith("per_row")}},
        {"eval_mode": "Stage2_StrictInpatient_A_trained_eval_on_C", **{k: v for k, v in cv_si_a_on_c.items() if not k.startswith("per_row")}},
    ])

    # B=1,000 paired subject_id cluster bootstrap on High-eMAR Strict!
    rng = np.random.default_rng(42)
    sgrp = hi_visits.sort_values(["subject_id", "visit_number"]).reset_index(drop=True).groupby("subject_id").indices
    s_list = [sgrp[s] for s in sorted(sgrp.keys())]
    n_s = len(s_list)

    aff_a = calculate_affinity_author_verbatim(df_a_hi, df_a_hi)
    aff_b = calculate_affinity_author_verbatim(df_b_hi, df_b_hi)
    aff_c = calculate_affinity_author_verbatim(df_c_hi, df_c_hi)
    seq_a = df_a_hi["second_antipsychotic"].notna().astype(float).to_numpy()
    seq_b = df_b_hi["second_antipsychotic"].notna().astype(float).to_numpy()
    seq_c = df_c_hi["second_antipsychotic"].notna().astype(float).to_numpy()

    b_keys = [
        "Delta_SeqChangeRate_C_minus_A_pp", "Delta_SeqChangeRate_B_minus_A_pp", "Delta_SeqChangeRate_C_minus_B_pp",
        "Delta_AuthorAffinity_C_minus_A", "Delta_AuthorAffinity_B_minus_A", "Delta_AuthorAffinity_C_minus_B",
        "AuthorMAE_A_on_C_minus_A_internal", "AuthorMAP3_A_on_C_minus_A_internal",
        "AuthorMAE_C_internal_minus_A_on_C", "AuthorMAP3_C_internal_minus_A_on_C",
        "StdRMSE_A_on_C_minus_A_internal", "StdMAP3_A_on_C_minus_A_internal",
    ]
    b_store = {k: [] for k in b_keys}
    for _ in range(1000):
        idx = np.concatenate([s_list[i] for i in rng.integers(0, n_s, size=n_s)])
        b_store["Delta_SeqChangeRate_C_minus_A_pp"].append(100 * (seq_c[idx].mean() - seq_a[idx].mean()))
        b_store["Delta_SeqChangeRate_B_minus_A_pp"].append(100 * (seq_b[idx].mean() - seq_a[idx].mean()))
        b_store["Delta_SeqChangeRate_C_minus_B_pp"].append(100 * (seq_c[idx].mean() - seq_b[idx].mean()))
        b_store["Delta_AuthorAffinity_C_minus_A"].append(float(np.nanmean(aff_c[idx] - aff_a[idx])))
        b_store["Delta_AuthorAffinity_B_minus_A"].append(float(np.nanmean(aff_b[idx] - aff_a[idx])))
        b_store["Delta_AuthorAffinity_C_minus_B"].append(float(np.nanmean(aff_c[idx] - aff_b[idx])))
        b_store["AuthorMAE_A_on_C_minus_A_internal"].append(float(np.nanmean(cv_a_on_c["per_row_author_ae"][idx]) - np.nanmean(cv_a_int["per_row_author_ae"][idx])))
        b_store["AuthorMAP3_A_on_C_minus_A_internal"].append(float(np.nanmean(cv_a_on_c["per_row_author_map3"][idx]) - np.nanmean(cv_a_int["per_row_author_map3"][idx])))
        b_store["AuthorMAE_C_internal_minus_A_on_C"].append(float(np.nanmean(cv_c_int["per_row_author_ae"][idx]) - np.nanmean(cv_a_on_c["per_row_author_ae"][idx])))
        b_store["AuthorMAP3_C_internal_minus_A_on_C"].append(float(np.nanmean(cv_c_int["per_row_author_map3"][idx]) - np.nanmean(cv_a_on_c["per_row_author_map3"][idx])))
        b_store["StdRMSE_A_on_C_minus_A_internal"].append(float(np.sqrt(np.nanmean(cv_a_on_c["per_row_std_sqerr"][idx])) - np.sqrt(np.nanmean(cv_a_int["per_row_std_sqerr"][idx]))))
        b_store["StdMAP3_A_on_C_minus_A_internal"].append(float(np.nanmean(cv_a_on_c["per_row_std_map3"][idx]) - np.nanmean(cv_a_int["per_row_std_map3"][idx])))

    pt_m = {
        "Delta_SeqChangeRate_C_minus_A_pp": 100 * (seq_c.mean() - seq_a.mean()),
        "Delta_SeqChangeRate_B_minus_A_pp": 100 * (seq_b.mean() - seq_a.mean()),
        "Delta_SeqChangeRate_C_minus_B_pp": 100 * (seq_c.mean() - seq_b.mean()),
        "Delta_AuthorAffinity_C_minus_A": float(np.nanmean(aff_c - aff_a)),
        "Delta_AuthorAffinity_B_minus_A": float(np.nanmean(aff_b - aff_a)),
        "Delta_AuthorAffinity_C_minus_B": float(np.nanmean(aff_c - aff_b)),
        "AuthorMAE_A_on_C_minus_A_internal": float(np.nanmean(cv_a_on_c["per_row_author_ae"]) - np.nanmean(cv_a_int["per_row_author_ae"])),
        "AuthorMAP3_A_on_C_minus_A_internal": float(np.nanmean(cv_a_on_c["per_row_author_map3"]) - np.nanmean(cv_a_int["per_row_author_map3"])),
        "AuthorMAE_C_internal_minus_A_on_C": float(np.nanmean(cv_c_int["per_row_author_ae"]) - np.nanmean(cv_a_on_c["per_row_author_ae"])),
        "AuthorMAP3_C_internal_minus_A_on_C": float(np.nanmean(cv_c_int["per_row_author_map3"]) - np.nanmean(cv_a_on_c["per_row_author_map3"])),
        "StdRMSE_A_on_C_minus_A_internal": float(np.sqrt(np.nanmean(cv_a_on_c["per_row_std_sqerr"])) - np.sqrt(np.nanmean(cv_a_int["per_row_std_sqerr"]))),
        "StdMAP3_A_on_C_minus_A_internal": float(np.nanmean(cv_a_on_c["per_row_std_map3"]) - np.nanmean(cv_a_int["per_row_std_map3"])),
    }
    boot_rows = []
    for k in b_keys:
        arr = np.asarray(b_store[k], dtype=float)
        valid = arr[np.isfinite(arr)]
        lo, hi = np.percentile(valid, [2.5, 97.5])
        boot_rows.append({"contrast": k, "estimate": round(float(pt_m[k]), 4), "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4), "n_boot_req": 1000, "n_boot_valid": int(len(valid)), "n_boot_failed": int(1000 - len(valid))})

    # Also B=1,000 paired subject_id cluster bootstrap on Strict Non-Observation Inpatient (`sub_strict_inp`)!
    si_sgrp = sub_strict_inp.sort_values(["subject_id", "visit_number"]).reset_index(drop=True).groupby("subject_id").indices
    si_s_list = [si_sgrp[s] for s in sorted(si_sgrp.keys())]
    n_si_s = len(si_s_list)
    si_keys = [
        "StrictInpatient_AuthorMAE_A_on_C_minus_A_internal",
        "StrictInpatient_AuthorMAP3_A_on_C_minus_A_internal",
        "StrictInpatient_StdMAP3_A_on_C_minus_A_internal",
    ]
    si_store = {k: [] for k in si_keys}
    rng_si = np.random.default_rng(42)
    for _ in range(1000):
        idx = np.concatenate([si_s_list[i] for i in rng_si.integers(0, n_si_s, size=n_si_s)])
        si_store["StrictInpatient_AuthorMAE_A_on_C_minus_A_internal"].append(float(np.nanmean(cv_si_a_on_c["per_row_author_ae"][idx]) - np.nanmean(cv_si_a_int["per_row_author_ae"][idx])))
        si_store["StrictInpatient_AuthorMAP3_A_on_C_minus_A_internal"].append(float(np.nanmean(cv_si_a_on_c["per_row_author_map3"][idx]) - np.nanmean(cv_si_a_int["per_row_author_map3"][idx])))
        si_store["StrictInpatient_StdMAP3_A_on_C_minus_A_internal"].append(float(np.nanmean(cv_si_a_on_c["per_row_std_map3"][idx]) - np.nanmean(cv_si_a_int["per_row_std_map3"][idx])))
    si_pt = {
        "StrictInpatient_AuthorMAE_A_on_C_minus_A_internal": float(np.nanmean(cv_si_a_on_c["per_row_author_ae"]) - np.nanmean(cv_si_a_int["per_row_author_ae"])),
        "StrictInpatient_AuthorMAP3_A_on_C_minus_A_internal": float(np.nanmean(cv_si_a_on_c["per_row_author_map3"]) - np.nanmean(cv_si_a_int["per_row_author_map3"])),
        "StrictInpatient_StdMAP3_A_on_C_minus_A_internal": float(np.nanmean(cv_si_a_on_c["per_row_std_map3"]) - np.nanmean(cv_si_a_int["per_row_std_map3"])),
    }
    for k in si_keys:
        arr = np.asarray(si_store[k], dtype=float)
        valid = arr[np.isfinite(arr)]
        lo, hi = np.percentile(valid, [2.5, 97.5])
        boot_rows.append({"contrast": k, "estimate": round(float(si_pt[k]), 4), "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4), "n_boot_req": 1000, "n_boot_valid": int(len(valid)), "n_boot_failed": int(1000 - len(valid))})
    boot_df = pd.DataFrame(boot_rows)

    # === STAGE 2B: NWICU EXTERNAL AUDIT ===
    nw_arms = run_nwicu_r7()
    nw_sum = summarize_sequence_and_affinity(nw_arms, "NWICU_v0.1.0_External_Audit")

    all_audit = pd.concat([m4_sum, m4_sum_ne, m4_sum_si, m4_sum_cb, nw_sum], ignore_index=True)
    all_audit.to_csv(OUT_DIR / "R7_PMC12777454_dualdb_label_affinity_audit.csv", index=False)
    cv_summary.to_csv(OUT_DIR / "R7_PMC12777454_mimic4_cf_eval.csv", index=False)
    boot_df.to_csv(OUT_DIR / "R7_PMC12777454_paired_bootstrap.csv", index=False)

    print("\n=== R7 DUAL-DATABASE LABEL & VERBATIM AFFINITY AUDIT ===")
    print(all_audit[["database", "arm", "n_visits", "n_unique_patients", "pct_any_ap", "pct_seq_ge2", "pct_day0_among_seq_ge2", "first_ap_discordant_vs_C_pct", "mean_author_affinity"]].to_string(index=False))
    print("\n=== R7 K=7 COSINE CF DUAL-SCORING EVALUATION ===")
    print(cv_summary.to_string(index=False))
    print("\n=== R7 PAIRED SUBJECT-CLUSTER BOOTSTRAP (B=1,000) ===")
    print(boot_df.to_string(index=False))
    print(f"\n[R7 v1.3 Done in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
