"""
Pillar 4 — Patient-Disjoint Temporal-Masked QBA Validation (MIMIC-IV 2017-2019 -> 2020-2022)
+ Exploratory Transportability Stress Tests & Mandatory Tipping-Point Grids (Low-eMAR <=2013 MIMIC-IV & eICU-CRD).

Implements EVERY senior-editor methodological requirement:
  1. Strict patient-disjoint temporal split (`emar_2017_2019` train vs `emar_2020_2022` masked holdout,
     explicitly dropping cross-period patients and ambiguous span stays; ZERO subsampling!).
  2. ALL 5 required QBA comparators:
       - Naive Rx
       - Classical Marginal/Outcome-Stratified Fox QBA
       - Outcome-FREE Conditional PV: P(A*=1 | R, X)
       - Full Retrospective Conditional PV: P(A*=1 | R, Y, X)
       - Sensitivity/Specificity-Reparameterized Conditional Imputation
  3. Association Recovery Error (|ΔRD_err| primary, |ΔlogOR_err| secondary) + Prevalence Error + Brier + Calibration!
  4. Exploratory Transport Stress Tests on Low-eMAR <=2013 MIMIC-IV and ICU-aligned eICU-CRD (151 hospitals >=80% med coverage)
     with MANDATORY Tipping-Point Grids (`0.25x` to `4.0x` odds multipliers, uniform & differential shifts)!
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

from rx2mar.audit import exposure_confusion_metrics
from rx2mar.qba import (
    BetaPrior,
    record_level_qba_logistic,
    conditional_pv_qba_v2,
    sesp_reparameterized_qba_v2,
    qba_tipping_point_grid,
)

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"
OUT.mkdir(parents=True, exist_ok=True)


def run_5_qba_comparators(
    df_val: pd.DataFrame,
    df_tgt: pd.DataFrame,
    label: str,
    ev_col: str,
    rx_col: str,
    adm_col: str,
    covs: list[str],
    n_iter: int = 250,
) -> list[dict]:
    """Run all 5 comparators on validation -> target."""
    # Outcome-stratified Se/Sp priors from validation set for Fox marginal QBA
    v_y1 = df_val[df_val[ev_col] == 1]
    v_y0 = df_val[df_val[ev_col] == 0]
    m1 = exposure_confusion_metrics(v_y1[adm_col], v_y1[rx_col])
    m0 = exposure_confusion_metrics(v_y0[adm_col], v_y0[rx_col])

    fox = record_level_qba_logistic(
        df_tgt, ev_col, rx_col, covs,
        se_cases_prior=BetaPrior.from_counts(m1["tp"], m1["tp"] + m1["fn"]),
        sp_cases_prior=BetaPrior.from_counts(m1["tn"], m1["tn"] + m1["fp"]),
        se_controls_prior=BetaPrior.from_counts(m0["tp"], m0["tp"] + m0["fn"]),
        sp_controls_prior=BetaPrior.from_counts(m0["tn"], m0["tn"] + m0["fp"]),
        n_iter=n_iter, seed=42,
    )
    pv_noy = conditional_pv_qba_v2(
        df_val, df_tgt, ev_col, rx_col, adm_col, covs,
        include_outcome_in_pv=False, n_iter=n_iter, seed=42,
    )
    pv_wy = conditional_pv_qba_v2(
        df_val, df_tgt, ev_col, rx_col, adm_col, covs,
        include_outcome_in_pv=True, n_iter=n_iter, seed=42,
    )
    sesp = sesp_reparameterized_qba_v2(
        df_val, df_tgt, ev_col, rx_col, adm_col, covs,
        n_iter=n_iter, seed=42,
    )

    rd_true = pv_wy.get("rd_true", np.nan)
    aor_true = pv_wy.get("aor_true", np.nan)
    prev_true = pv_wy.get("prev_true", np.nan)
    lor_true = np.log(aor_true) if (pd.notna(aor_true) and aor_true > 0) else np.nan

    rows = []
    for mname, d in [
        ("1_Naive_Rx", {"rd": pv_wy["rd_obs"], "aor": pv_wy["aor_obs"], "lo": fox["aor_obs_lo"], "hi": fox["aor_obs_hi"], "prev": pv_wy["prev_obs"], "brier": np.nan, "cal_slp": np.nan, "mc_se": 0.0, "vdr": 1.0, "bdry": False, "gap": np.nan}),
        ("2_Marginal_Fox_QBA", {"rd": fox.get("rd_qba_median", np.nan), "aor": fox.get("aor_qba_median", np.nan), "lo": fox.get("aor_qba_lo", np.nan), "hi": fox.get("aor_qba_hi", np.nan), "prev": fox.get("prev_qba_median", np.nan), "brier": np.nan, "cal_slp": np.nan, "mc_se": np.nan, "vdr": fox.get("valid_draw_rate", np.nan), "bdry": False, "gap": np.nan}),
        ("3_Cond_PV_NoOutcome_Y", {"rd": pv_noy.get("rd_qba_median", np.nan), "aor": pv_noy.get("aor_qba_median", np.nan), "lo": pv_noy.get("aor_qba_lo", np.nan), "hi": pv_noy.get("aor_qba_hi", np.nan), "prev": pv_noy.get("prev_qba_median", np.nan), "brier": pv_noy.get("brier_score", np.nan), "cal_slp": pv_noy.get("cal_slope", np.nan), "mc_se": pv_noy.get("mc_se_lor", np.nan), "vdr": pv_noy.get("valid_draw_rate", np.nan), "bdry": False, "gap": np.nan}),
        ("4_Cond_PV_Full_WithY", {"rd": pv_wy.get("rd_qba_median", np.nan), "aor": pv_wy.get("aor_qba_median", np.nan), "lo": pv_wy.get("aor_qba_lo", np.nan), "hi": pv_wy.get("aor_qba_hi", np.nan), "prev": pv_wy.get("prev_qba_median", np.nan), "brier": pv_wy.get("brier_score", np.nan), "cal_slp": pv_wy.get("cal_slope", np.nan), "mc_se": pv_wy.get("mc_se_lor", np.nan), "vdr": pv_wy.get("valid_draw_rate", np.nan), "bdry": False, "gap": np.nan}),
        ("5_SeSp_Reparameterized", {"rd": sesp.get("rd_qba_median", np.nan), "aor": sesp.get("aor_qba_median", np.nan), "lo": sesp.get("aor_qba_lo", np.nan), "hi": sesp.get("aor_qba_hi", np.nan), "prev": sesp.get("prev_qba_median", np.nan), "brier": sesp.get("brier_score", np.nan), "cal_slp": np.nan, "mc_se": np.nan, "vdr": sesp.get("valid_draw_rate", np.nan), "bdry": sesp.get("cal_boundary_hit", False), "gap": sesp.get("cal_max_rx_gap", np.nan)}),
    ]:
        lor_est = np.log(d["aor"]) if (pd.notna(d["aor"]) and d["aor"] > 0) else np.nan
        est_status = "estimable" if pd.notna(d["aor"]) else "inestimable_0_valid_draws"
        rows.append({
            "pair": label,
            "method": mname,
            "status": est_status,
            "valid_draw_rate": round(float(d["vdr"]), 3) if pd.notna(d["vdr"]) else np.nan,
            "cal_boundary_hit": bool(d["bdry"]),
            "cal_max_rx_gap": d["gap"],
            "n_val": len(df_val),
            "n_target": len(df_tgt),
            "rd_true_pct": round(100 * rd_true, 2) if pd.notna(rd_true) else np.nan,
            "rd_est_pct": round(100 * d["rd"], 2) if pd.notna(d["rd"]) else np.nan,
            "abs_err_rd_pct": round(100 * abs(d["rd"] - rd_true), 2) if (pd.notna(d["rd"]) and pd.notna(rd_true)) else np.nan,
            "aor_true": round(aor_true, 3) if pd.notna(aor_true) else np.nan,
            "aor_est": round(d["aor"], 3) if pd.notna(d["aor"]) else np.nan,
            "aor_lo": round(d["lo"], 3) if pd.notna(d["lo"]) else np.nan,
            "aor_hi": round(d["hi"], 3) if pd.notna(d["hi"]) else np.nan,
            "abs_err_lor": round(abs(lor_est - lor_true), 4) if (pd.notna(lor_est) and pd.notna(lor_true)) else np.nan,
            "prev_true_pct": round(100 * prev_true, 2) if pd.notna(prev_true) else np.nan,
            "prev_est_pct": round(100 * d["prev"], 2) if pd.notna(d["prev"]) else np.nan,
            "brier": round(d["brier"], 4) if pd.notna(d["brier"]) else np.nan,
            "cal_slope": round(d["cal_slp"], 3) if pd.notna(d["cal_slp"]) else np.nan,
            "mc_se_lor": round(d["mc_se"], 4) if pd.notna(d["mc_se"]) else np.nan,
        })
    return rows


def main() -> None:
    t0 = time.time()
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    eicu = pd.read_parquet(WH / "eicu_v2_cohort.parquet")
    m4["base_inr_sq"] = m4["base_inr"] ** 2

    # 1. Strict Patient-Disjoint Temporal Split: train = emar_2017_2019, test = strictly 2020-2022 (`in_holdout_2020_2022_strict == 1`, zero post-2022 overflow & zero patient overlap!)
    tr_raw = m4[m4["era_group"] == "emar_2017_2019"].copy()
    te_raw = m4[m4["in_holdout_2020_2022_strict"] == 1].copy()
    tr_pats = set(tr_raw["subject_id"])
    overlap_mask = te_raw["subject_id"].isin(tr_pats)
    n_overlap_adms = int(overlap_mask.sum())
    n_overlap_pats = int(te_raw.loc[overlap_mask, "subject_id"].nunique())
    te_disj = te_raw[~overlap_mask].copy()
    print(f"[Pillar 4 v2.1.2] Strict Temporal Split: train(2017-2019)={len(tr_raw):,} ({len(tr_pats):,} pats) | "
          f"strict holdout(2020-2022)={len(te_disj):,} ({te_disj['subject_id'].nunique():,} pats; dropped {n_overlap_adms:,} adms / {n_overlap_pats:,} cross-period pats)", flush=True)

    base_covs = ["age_at_adm", "is_male", "icu_before_6h", "is_surg_service", "hx_ckd", "hx_diabetes", "hx_hf"]
    # CRITICAL v2.0.1 MASKING RULE: Cohort eligibility MUST NEVER touch masked eMAR columns (`hyperk_ins_rescue_rx_24h` uses Rx+labs ONLY)!
    qba_specs = [
        ("Insulin -> Hypoglycemia <70", "ev_hypo70_72", "insulin_rx_act24", "insulin_admin24",
         base_covs + ["base_glu", "base_cr", "home_insulin"],
         lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_rx_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna()),
        ("KCl Replacement -> Hyperkalemia >=5.5", "ev_hyperk55_72", "potassium_chloride_replacement_rx_act24", "potassium_chloride_replacement_admin24",
         base_covs + ["base_k", "base_cr", "home_raas"],
         lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna()),
        ("IV MgSO4 -> Hypermagnesemia >=2.6 (excl OBS)", "ev_hypermg26_72", "magnesium_sulfate_iv_rx_act24", "magnesium_sulfate_iv_admin24",
         base_covs + ["base_mg", "base_cr"],
         lambda d: (d["is_obs_service"] == 0) & (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna()),
        ("IV Methylpred -> Hyperglycemia >=200", "ev_hyperglu200_72", "methylprednisolone_iv_rx_act24", "methylprednisolone_iv_admin24",
         base_covs + ["base_glu", "home_steroid"],
         lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna()),
        ("Warfarin -> INR >=4.0 (24-120h)", "ev_inr40_120", "warfarin_rx_act24", "warfarin_admin24",
         base_covs + ["base_inr", "base_inr_sq", "hx_afib", "home_warfarin"],
         lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0)),
    ]

    val_rows = []
    for lbl, ev_c, rx_c, ad_c, covs, fn in qba_specs:
        v_sub = tr_raw[fn(tr_raw)].dropna(subset=[ev_c, rx_c, ad_c] + covs)
        # Strict temporal masking: target holdout eligibility MUST NEVER reference masked `ad_c`!
        t_sub = te_disj[fn(te_disj)].dropna(subset=[ev_c, rx_c] + covs)
        val_rows += run_5_qba_comparators(v_sub, t_sub, lbl, ev_c, rx_c, ad_c, covs, n_iter=250)
        print(f"  Temporal-masked QBA done: {lbl} (val={len(v_sub):,}, tgt={len(t_sub):,}, {time.time()-t0:.1f}s)", flush=True)

    df_val_res = pd.DataFrame(val_rows)
    df_val_res.to_csv(OUT / "table_p4_temporal_masked_qba_benchmark.csv", index=False)
    print("\n=== INTERNAL TEMPORAL-MASKED QBA VALIDATION (2017-2019 -> PATIENT-DISJOINT 2020-2022) ===")
    print(df_val_res[["pair", "method", "rd_true_pct", "rd_est_pct", "abs_err_rd_pct", "aor_true", "aor_est", "abs_err_lor", "brier"]].to_string(index=False))

    # 2. Exploratory Transport Stress Test A: Low-eMAR Historical MIMIC-IV (<=2013, patient-disjoint from >=2017!) + Tipping-Point Grid!
    print(f"\n[Pillar 4 v2.1.2] Running Exploratory Transport + Tipping-Point Stress Test on patient-disjoint Low-eMAR <=2013 MIMIC-IV...", flush=True)
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    hi_pats = set(m4_hi["subject_id"])
    m4_old_all = m4[m4["in_low_emar_le2013"] == 1].copy()
    n_old_overlap_pats = int(m4_old_all.loc[m4_old_all["subject_id"].isin(hi_pats), "subject_id"].nunique())
    m4_old = m4_old_all[~m4_old_all["subject_id"].isin(hi_pats)].copy()
    print(f"  Low-eMAR <=2013 patient-disjoint cohort: {len(m4_old):,} adms (dropped {len(m4_old_all)-len(m4_old):,} adms / {n_old_overlap_pats:,} pats overlapping >=2017)", flush=True)
    old_rows, old_tp_frames = [], []
    for lbl, ev_c, rx_c, ad_c, covs, fn in qba_specs[:4]:  # Insulin, KCl, MgSO4, Methylpred
        v_sub = m4_hi[fn(m4_hi)].dropna(subset=[ev_c, rx_c, ad_c] + covs)
        t_sub = m4_old[fn(m4_old)].dropna(subset=[ev_c, rx_c] + covs).copy()
        t_sub[ad_c] = np.nan  # strictly masked / unavailable in <=2013
        old_rows += run_5_qba_comparators(v_sub, t_sub, f"MIMIC_le2013 | {lbl}", ev_c, rx_c, ad_c, covs, n_iter=200)
        tp = qba_tipping_point_grid(v_sub, t_sub, ev_c, rx_c, ad_c, covs, n_iter=60, seed=42)
        tp.insert(0, "pair", lbl)
        tp.insert(0, "target_db", "MIMIC_low_emar_le2013")
        old_tp_frames.append(tp)

    # 3. Exploratory Transport Stress Test B (Supplement): eICU-CRD (151 high-coverage hospitals >=80% med stays!)
    # Strictly ICU-aligned: train on MIMIC-IV high-eMAR `icu_before_6h == 1`, harmonize covariates!
    print(f"[Pillar 4 v2] Running Supplementary Transport Stress Test + Tipping-Point Grid on ICU-aligned eICU-CRD (>=80% med hospitals)...", flush=True)
    m4_icu = m4_hi[m4_hi["icu_before_6h"] == 1].copy()
    eicu_80 = eicu[eicu["hosp_pct_med"] >= 80.0].copy()
    eicu_covs = ["age_at_adm", "is_male", "base_cr"]

    eicu_specs = [
        ("Insulin -> Hypoglycemia <70 (ICU-aligned)", "ev_hypo70_72", "insulin_rx_act24", "insulin_rx_act", "insulin_admin24",
         eicu_covs + ["base_glu"], lambda d: (d["pre_hypo70_72"] == 0) & d["base_glu"].notna() & d["base_cr"].notna()),
        ("KCl Replacement -> Hyperkalemia >=5.5 (ICU-aligned)", "ev_hyperk55_72", "potassium_chloride_replacement_rx_act24", "potassium_chloride_replacement_rx_act", "potassium_chloride_replacement_admin24",
         eicu_covs + ["base_k"], lambda d: (d["pre_hyperk55_72"] == 0) & d["base_k"].notna() & d["base_cr"].notna()),
        ("IV MgSO4 -> Hypermagnesemia >=2.6 (ICU-aligned)", "ev_hypermg26_72", "magnesium_sulfate_iv_rx_act24", "magnesium_sulfate_iv_rx_act", "magnesium_sulfate_iv_admin24",
         eicu_covs + ["base_mg"], lambda d: (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna()),
    ]
    eicu_rows, eicu_tp_frames = [], []
    for lbl, ev_c, rx_m4, rx_ei, ad_m4, covs, fn in eicu_specs:
        v_sub = m4_icu[fn(m4_icu)].dropna(subset=[ev_c, rx_m4, ad_m4] + covs).copy()
        v_sub = v_sub.rename(columns={rx_m4: "_rx_common", ad_m4: "_ad_common"})
        t_sub = eicu_80[fn(eicu_80)].dropna(subset=[ev_c, rx_ei] + covs).copy()
        t_sub = t_sub.rename(columns={rx_ei: "_rx_common"})
        t_sub["_ad_common"] = np.nan
        eicu_rows += run_5_qba_comparators(v_sub, t_sub, f"eICU_151hosp | {lbl}", ev_c, "_rx_common", "_ad_common", covs, n_iter=200)
        tp = qba_tipping_point_grid(v_sub, t_sub, ev_c, "_rx_common", "_ad_common", covs, n_iter=60, seed=42)
        tp.insert(0, "pair", lbl)
        tp.insert(0, "target_db", "eICU_151hosp_ge80pct")
        eicu_tp_frames.append(tp)

    pd.DataFrame(old_rows + eicu_rows).to_csv(OUT / "table_p4_exploratory_transport_le2013_and_eicu.csv", index=False)
    df_tp = pd.concat(old_tp_frames + eicu_tp_frames, ignore_index=True)
    df_tp.to_csv(OUT / "table_p4_transport_tipping_point_grid.csv", index=False)

    # Save exact split metadata
    meta = {
        "build_version": "2.1.2",
        "train_2017_2019_adms": len(tr_raw),
        "train_2017_2019_pats": len(tr_pats),
        "holdout_2020_2022_strict_disjoint_adms": len(te_disj),
        "holdout_2020_2022_strict_disjoint_pats": int(te_disj["subject_id"].nunique()),
        "dropped_cross_period_adms": n_overlap_adms,
        "dropped_cross_period_pats": n_overlap_pats,
        "low_emar_le2013_disjoint_adms": len(m4_old),
        "low_emar_le2013_dropped_overlap_pats": n_old_overlap_pats,
        "eicu_ge80pct_hospitals": int(eicu_80["hospitalid"].nunique()),
        "eicu_ge80pct_stays": len(eicu_80),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (OUT / "pillar4_qba_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print("\n=== EXPLORATORY TRANSPORT STRESS TEST (MIMIC <=2013 & eICU 151 HOSPITALS) ===")
    df_tr_out = pd.DataFrame(old_rows + eicu_rows)
    print(df_tr_out[df_tr_out["method"].isin(["1_Naive_Rx", "3_Cond_PV_NoOutcome_Y", "4_Cond_PV_Full_WithY", "5_SeSp_Reparameterized"])][
        ["pair", "method", "n_target", "rd_est_pct", "aor_est", "aor_lo", "aor_hi", "prev_est_pct"]
    ].to_string(index=False))
    print(f"[Pillar 4 v2] Done in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
