"""
Build Unified Pillar 5 Stage-1 Baseline Reproduction Gates (`stage1_baseline_reproduction_gates.csv`)
and Complete 10-Study Empirical Drift & Reproducibility Scorecard
(`pillar5_10study_master_drift_scorecard.csv`) programmatically from verified disk CSVs (Protocol v2.3).

Design guarantees (Protocol v2.3 — verified by automated mutation test `tests/test_scorecard_mutation.py`):
  1. ZERO hard-coded reproduced numbers, counts, percentages, or derived deviations: every reproduced
     quantity and deviation vs published reference is calculated directly from persisted study CSVs.
  2. Explicit denominator units (`eligible_n`, `eligible_unit`, `endpoint_observable_n`, `endpoint_unit`)
     aligned exactly to the headline metric and contrast for every study (5 direct executable / cohort-replay
     replications + 3 source-informed / reconstructed reanalyses + 2 forensic eMAR audits).
  3. Standardized ASCII study IDs (`R4`, `R5`, `R2`, `R7`, `R6`, `R9`, `R10`, `NR3-1`, `NR3-2`, `NR3-3`).
  4. Calibrated empirical wording enforced via automated assertion against banned hype terms and literal NaN.
"""
from __future__ import annotations
import os

from pathlib import Path
import re
import pandas as pd
import numpy as np

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
OUT = ROOT / "outputs" / "replication_v2"

BANNED_TERMS = [
    "SMOKING-GUN",
    "TRUE NEGATIVE CONTROL",
    "ground truth",
    "massive",
    "collapse",
    "invariant",
    "statistically airtight",
    "exact three-decimal",
    "exact 3-decimal",
    "Exact treated count",
]

# Published reference benchmarks from the original manuscripts (comparators ONLY; never reproduced values)
PUB_REF = {
    "R4": {"n_str": "18,121 (3,559 treated; narrative) / 18,421 (table)", "n_num": 18121, "treated_num": 3559,
           "metric": "AIPW-RF 28d mortality ATE ~+3 to +5 pp (positive, ALBIOS/SAFE concordant)"},
    "R5": {"n_str": "8,389 stays (1,701 PSM pairs, v2.2)", "n_num": 8389, "pairs_num": 1701,
           "metric": "30d mortality HR = 1.14 (95% CI 0.95-1.36)", "val": 1.14},
    "R2": {"n_str": "6,333 test admissions (5,850 patients, >=2019)", "n_adm": 6333,
           "metric": "Top-tier switch ranking 2.2-3.2x base rate"},
    "R7": {"n_str": "1,152 MIMIC-IV pat; 32 NWICU pat", "nw_pat": 32,
           "metric": "Author 'RMSE'(MAE)=0.116, MAP@3=0.490, v1 MAP@3=0.697", "val": 0.490, "mae_val": 0.116},
    "R6": {"n_str": "1,308 HF ICU stays (Alb<3.0; 80 treated 6-48h)", "n_num": 1308, "treated_num": 80,
           "metric": "Clone-censor-weight 28d HR=1.037 (0.890-1.207), RD=+2.2%", "val": 1.037},
    "R9": {"n_str": "Step5=2,364 -> Step6=1,692 -> Final=1,505 (DE24=1,019; DE72=781)", "n_final": 1505,
           "n_de24": 1019, "n_de72": 781, "metric": "Spearman rho24=-0.518; Q1 AUROC=0.780 (24h) / 0.769 (72h)", "val": -0.518},
    "R10": {"n_str": "5,594 adult patients with overlapping ceftriaxone-PPI (>=24h in prose; >=0h in public SQL)", "n_pat": 5594,
            "metric": "28d QVC multivariable Cox HR=1.30 (1.10-1.54)", "val": 1.30},
    "NR3-1": {"n_str": "30,639 MIMIC-IV v2.2 sepsis-3 external admissions", "n_num": 30639,
              "metric": "eMAR-only steroid query across all years (no era guard)"},
    "NR3-2": {"n_str": "MIMIC-IV c2m GATE=11,885 (4,515 PPI / 7,370 FAM, rounded to 5) & NWICU exploratory cohort",
              "n_m4_ref": 11885, "n_ppi_ref": 4515, "n_fam_ref": 7370,
              "metric": "7d Delirium overlap-weighted Aalen-Johansen CIF (MIMIC-IV) & 7d first antipsychotic CIF (NWICU)"},
    "NR3-3": {"n_str": "MIMIC-IV v2.2 vasopressin septic shock admissions",
              "metric": "R eMAR negative blacklist (NA->Administered on qadabx; R NA-drop + detail product_unit filter on albuminemar)"},
}


def _row(df: pd.DataFrame, **conds) -> pd.Series:
    m = pd.Series(True, index=df.index)
    for k, v in conds.items():
        m &= (df[k] == v)
    sub = df[m]
    assert len(sub) == 1, f"Expected 1 row for {conds}, got {len(sub)}"
    return sub.iloc[0]


def _pct_dev(obs: float, ref: float) -> float:
    return 100.0 * (float(obs) - float(ref)) / float(ref)


def _fmt_num(val, fmt: str = "+.4f", suffix: str = "") -> str:
    if pd.isna(val) or not np.isfinite(float(val)):
        return "NA"
    return f"{float(val):{fmt}}{suffix}"


def _safe_round(val, ndigits: int):
    if pd.isna(val) or not np.isfinite(float(val)):
        return np.nan
    return round(float(val), ndigits)


def _fmt_ci(lo, hi, fmt: str = "+.4f", n_valid=None) -> str:
    """Format a 95% CI bracket, emitting `[CI unavailable]` whenever draws are zero or bounds are missing/non-finite."""
    if n_valid is not None and (pd.isna(n_valid) or int(n_valid) <= 0):
        return "[CI unavailable]"
    if pd.isna(lo) or pd.isna(hi):
        return "[CI unavailable]"
    flo, fhi = float(lo), float(hi)
    if not (np.isfinite(flo) and np.isfinite(fhi)):
        return "[CI unavailable]"
    if flo > fhi:
        return "[CI invalid]"
    return f"[{flo:{fmt}}, {fhi:{fmt}}]"


def _fmt_pct_boundary(v: float, thresh: float = 25.0, signed: bool = True) -> str:
    """Format percentage with enough decimals that displayed magnitude never contradicts `|v| > thresh` vs `<= thresh`."""
    if pd.isna(v) or not np.isfinite(float(v)):
        return "NA"
    fv = float(v)
    av = abs(fv)
    if av == thresh:
        prec = 1
    else:
        prec = 6
        for p in (1, 2, 4, 6):
            r = round(av, p)
            if (av > thresh and r > thresh) or (av < thresh and r < thresh):
                prec = p
                break
    return f"{fv:+.{prec}f}%" if signed else f"{av:.{prec}f}%"


def _ci_status(lo, hi, ref: float = 0.0, n_valid=None) -> str:
    """Classify a 95% CI relative to `ref`, explicitly handling missing/non-finite CIs or zero valid draws."""
    if n_valid is not None and (pd.isna(n_valid) or int(n_valid) <= 0):
        return "CI unavailable"
    if pd.isna(lo) or pd.isna(hi):
        return "CI unavailable"
    flo, fhi = float(lo), float(hi)
    if not (np.isfinite(flo) and np.isfinite(fhi)):
        return "CI unavailable"
    if flo > fhi:
        return "CI invalid"
    return f"95% CI spans {ref:g}" if (flo <= ref <= fhi) else f"95% CI excludes {ref:g}"


def build_scorecards(out_dir: Path = OUT, write: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build Stage-1 and Pillar-5 master scorecards exclusively from persisted CSVs in `out_dir`."""
    prov_raw = pd.read_csv(out_dir / "immutable_repo_provenance_manifest_v1_3.csv")
    id_norm = {"NR-3_1": "NR3-1", "NR-3_2": "NR3-2", "NR-3_3": "NR3-3"}
    prov_raw["study_id"] = prov_raw["study_id"].replace(id_norm)
    prov = prov_raw.set_index("study_id")

    # Load all 10 study CSV outputs directly from disk
    r4_res = pd.read_csv(out_dir / "R4_PMC11790099_causal_albumin_results.csv")
    r4_rec = pd.read_csv(out_dir / "R4_PMC11790099_reclassification_cells.csv", dtype={"cell": str})

    r5_a = pd.read_csv(out_dir / "R5_PMC11167871_analysisA_full_rebuild.csv")
    r5_b = pd.read_csv(out_dir / "R5_PMC11167871_analysisB_common_paired_bootstrap.csv")

    r2_res = pd.read_csv(out_dir / "R2_PMC13635169_ivos_results.csv")
    r2_ch = pd.read_csv(out_dir / "R2_PMC13635169_ivos_queue_churn.csv")
    r2_wk = pd.read_csv(out_dir / "R2_PMC13635169_ivos_worklist_audit.csv")
    r2_bt = pd.read_csv(out_dir / "R2_PMC13635169_ivos_paired_bootstrap.csv")

    r7_ev = pd.read_csv(out_dir / "R7_PMC12777454_mimic4_cf_eval.csv")
    r7_au = pd.read_csv(out_dir / "R7_PMC12777454_dualdb_label_affinity_audit.csv")
    r7_bt = pd.read_csv(out_dir / "R7_PMC12777454_paired_bootstrap.csv")
    r7_ct = pd.read_csv(out_dir / "R7_PMC12777454_encounter_blackout_crosstab.csv")

    r6_a = pd.read_csv(out_dir / "R6_PMC13783654_analysisA_full_rebuild.csv")
    r6_b = pd.read_csv(out_dir / "R6_PMC13783654_analysisB_paired_bootstrap.csv")
    r6_r = pd.read_csv(out_dir / "R6_PMC13783654_reclassification_cells.csv", dtype={"cell": str})

    r9_a = pd.read_csv(out_dir / "R9_PMC13445343_ban_adhf_results.csv")
    r9_b = pd.read_csv(out_dir / "R9_PMC13445343_paired_bootstrap.csv")
    r9_r = pd.read_csv(out_dir / "R9_PMC13445343_reclassification_cells.csv", dtype={"cell": str})

    r10_a = pd.read_csv(out_dir / "R10_PMC13547183_analysisA_full_rebuild.csv")
    r10_ch = pd.read_csv(out_dir / "R10_PMC13547183_ddi_overlap_and_index_shift.csv")
    r10_bt = pd.read_csv(out_dir / "R10_PMC13547183_paired_subject_bootstrap.csv")

    nr3_1 = pd.read_csv(out_dir / "NR3_PMC12925864_4level_forensic_audit.csv")
    nr3_2_nw = pd.read_csv(out_dir / "NR3_2_PMC13825851_nwicu_confirmed_audit.csv")
    nr3_2_m4 = pd.read_csv(out_dir / "NR3_2_PMC13825851_mimic4_era_audit.csv")
    nr3_2_m4_res = pd.read_csv(out_dir / "NR3_2_PMC13825851_mimic4_downstream_results.csv")
    nr3_2_m4_bt = pd.read_csv(out_dir / "NR3_2_PMC13825851_mimic4_paired_bootstrap.csv")
    nr3_2_nw_res = pd.read_csv(out_dir / "NR3_2_PMC13825851_nwicu_downstream_results.csv")
    nr3_2_nw_bt = pd.read_csv(out_dir / "NR3_2_PMC13825851_nwicu_paired_bootstrap.csv")
    nr3_2_tq = pd.read_csv(out_dir / "NR3_2_PMC13825851_temporal_audit_qualifications.csv").iloc[0]
    nr3_3_era = pd.read_csv(out_dir / "NR3_3_PMC12377302_era_and_blacklist_audit.csv")
    nr3_3_lk = pd.read_csv(out_dir / "NR3_3_PMC12377302_blacklist_leak_summary.csv")

    # =========================================================================
    # 1. STAGE-1 BASELINE REPRODUCTION GATES (`stage1_baseline_reproduction_gates.csv`)
    # =========================================================================
    r4_s1_rf = _row(r4_res, population="Stage1_v22_approx_hi_le2019", estimator="AIPW_RFReg_5fold", arm_or_contrast="A_author_icu")
    r5_s1 = _row(r5_a, population="Stage1_v22_approx_hi_le2019", analysis="Stage1_Baseline", arm="A_author_rx")
    r2_s1_a = _row(r2_res, split="Author_Temporal_Split_ge2019_Test", analysis="Analysis_A_Arm_Specific_Queue", arm="A_author_rx")
    r7_s1 = _row(r7_ev, eval_mode="Stage1_Full_v31_A_internal")
    r7_nw_a = _row(r7_au, database="NWICU_v0.1.0_External_Audit", arm="A_author_5drug_fallback")
    r6_s1 = _row(r6_a, population="Stage1_Full_v31_Alb_lt30", analysis="Stage1_Baseline", horizon_d=28, arm="A_author_icu")
    r9_s1 = _row(r9_a, population="Stage1_Full_v31", arm="Arm_A")
    r10_s1_fu = _row(r10_a, population="Stage1_Full_v31_BaseAndFuECG", analysis="Stage1_Baseline", arm="A_author_rx")
    r10_s1_all = _row(r10_a, population="Stage1_Full_v31_All_BaseECG", analysis="Stage1_Baseline", arm="A_author_rx")
    r10_s1_ge24_fu = _row(r10_a, population="Stage1_Full_v31_Overlap_ge24h_BaseAndFu", analysis="Stage1_Overlap_ge24h_Sens", arm="A_author_rx")
    nr3_1_v22 = _row(nr3_1, stratum="v2.2_approx_hi_le2019")
    nr3_1_all = _row(nr3_1, stratum="ALL_MIMIC4_v3.1_AuthorCTE")
    nr3_2_auth = _row(nr3_2_nw, mode="NWICU_Author_Confirmed_plus_Applied")
    nr3_2_m4_a = _row(nr3_2_m4_res, database="MIMIC-IV", arm="A_author_verbatim")
    nr3_2_m4_aera = _row(nr3_2_m4_res, database="MIMIC-IV", arm="A_era_guarded_ge2017")
    nr3_2_m4_b = _row(nr3_2_m4_res, database="MIMIC-IV", arm="B_clean_emar_only_ge2017")
    nr3_2_m4_c = _row(nr3_2_m4_res, database="MIMIC-IV", arm="C_rx2mar_ge2017")
    nr3_2_m4_cstr = _row(nr3_2_m4_res, database="MIMIC-IV", arm="C_rx2mar_strict_baseline_ge2017")
    nr3_2_m4_d = _row(nr3_2_m4_res, database="MIMIC-IV", arm="D_rx_orders_ge2017")
    nr3_2_bt_a_rd = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_Combined_rx2mar_vs_Author", metric="ow_rd_7d_pp", arm_or_contrast="A_author_verbatim")
    nr3_2_bt_c_rd = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_Combined_rx2mar_vs_Author", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_ge2017")
    nr3_2_bt_ca = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_Combined_rx2mar_vs_Author", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_ge2017_minus_A_author_verbatim")
    nr3_2_bt_ca_lor = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_Combined_rx2mar_vs_Author", metric="ow_log_or_7d", arm_or_contrast="C_rx2mar_ge2017_minus_A_author_verbatim")
    nr3_2_bt_cstr_c = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_High_eMAR_C_strict_vs_C", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_strict_baseline_ge2017_minus_C_rx2mar_ge2017")
    nr3_2_bt_cstr_a = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_Combined_C_strict_vs_Author", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_strict_baseline_ge2017_minus_A_author_verbatim")
    nr3_2_bt_era = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_EraGuard_Shift", metric="ow_rd_7d_pp", arm_or_contrast="A_era_guarded_ge2017_minus_A_author_verbatim")
    nr3_2_bt_caera = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_High_eMAR_C_vs_A_era", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_ge2017_minus_A_era_guarded_ge2017")
    nr3_2_bt_cb = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_High_eMAR_C_vs_B_eMARonly", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_ge2017_minus_B_clean_emar_only_ge2017")
    nr3_2_bt_cd = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Union_High_eMAR_C_vs_D_RxOnly", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_ge2017_minus_D_rx_orders_ge2017")
    nr3_2_bt_cd_com = _row(nr3_2_m4_bt, database="MIMIC-IV", scope="Common_High_eMAR_C_vs_D_RxOnly", metric="ow_rd_7d_pp", arm_or_contrast="C_rx2mar_ge2017_minus_D_rx_orders_ge2017")
    nr3_2_nw_a = _row(nr3_2_nw_res, database="NWICU", arm="NW_A_author_confirmed_applied")
    nr3_2_nw_c = _row(nr3_2_nw_res, database="NWICU", arm="NW_C_rx2mar_applied_only")
    nr3_2_nw_cstr = _row(nr3_2_nw_res, database="NWICU", arm="NW_C_rx2mar_strict_prior_dx")
    nr3_2_nw_bt_a_icu = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_vs_A", metric="icu_ow_rd_pp", arm_or_contrast="NW_A_author")
    nr3_2_nw_bt_c_icu = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_vs_A", metric="icu_ow_rd_pp", arm_or_contrast="NW_C_rx2mar")
    nr3_2_nw_bt_icu = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_vs_A", metric="icu_ow_rd_pp", arm_or_contrast="C_minus_A")
    nr3_2_nw_bt_a_hosp = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_vs_A", metric="hosp_ow_rd_pp", arm_or_contrast="NW_A_author")
    nr3_2_nw_bt_c_hosp = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_vs_A", metric="hosp_ow_rd_pp", arm_or_contrast="NW_C_rx2mar")
    nr3_2_nw_bt_hosp = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_vs_A", metric="hosp_ow_rd_pp", arm_or_contrast="C_minus_A")
    nr3_2_nw_bt_icu_c = _row(nr3_2_nw_bt, database="NWICU", scope="Common_NWICU_C_vs_A", metric="icu_ow_rd_pp", arm_or_contrast="C_minus_A")
    nr3_2_nw_bt_hosp_c = _row(nr3_2_nw_bt, database="NWICU", scope="Common_NWICU_C_vs_A", metric="hosp_ow_rd_pp", arm_or_contrast="C_minus_A")
    nr3_2_nw_bt_str_icu = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_strict_vs_A", metric="icu_ow_rd_pp", arm_or_contrast="C_strict_minus_A")
    nr3_2_nw_bt_str_hosp = _row(nr3_2_nw_bt, database="NWICU", scope="Union_NWICU_C_strict_vs_A", metric="hosp_ow_rd_pp", arm_or_contrast="C_strict_minus_A")
    nr3_3_v22 = _row(nr3_3_era, stratum="v2.2_approx_hi_le2019")
    nr3_3_all = _row(nr3_3_era, stratum="ALL_MIMIC4_v3.1")
    nr3_3_alb = _row(nr3_3_lk, module="albuminemar")
    nr3_3_hc = _row(nr3_3_lk, module="hydrocort")
    nr3_3_abx = _row(nr3_3_lk, module="qadabx")

    # Dynamically computed deviations (zero hardcoded reproduced percentages or counts!)
    r4_n_dev = _pct_dev(r4_s1_rf["n_stays"], PUB_REF["R4"]["n_num"])
    r4_tr_diff = int(r4_s1_rf["n_exposed"]) - PUB_REF["R4"]["treated_num"]
    r5_n_dev = _pct_dev(r5_s1["n_stays"], PUB_REF["R5"]["n_num"])
    r5_pair_diff = int(r5_s1["n_pairs"]) - PUB_REF["R5"]["pairs_num"]
    r5_hr_diff = float(r5_s1["cox_dod_hr"]) - PUB_REF["R5"]["val"]
    r2_adm_dev = _pct_dev(r2_s1_a["n_test_adm"], PUB_REF["R2"]["n_adm"])
    r7_map_diff = float(r7_s1["author_map3_gt05_mean"]) - PUB_REF["R7"]["val"]
    r7_mae_diff = float(r7_s1["author_match_mae_mean"]) - PUB_REF["R7"]["mae_val"]
    r7_nw_diff = int(r7_nw_a["n_unique_patients"]) - PUB_REF["R7"]["nw_pat"]
    r6_n_dev = _pct_dev(r6_s1["n_stays"], PUB_REF["R6"]["n_num"])
    r6_tr_diff = int(r6_s1["n_exposed"]) - PUB_REF["R6"]["treated_num"]
    r6_hr_diff = float(r6_s1["cox_hr"]) - PUB_REF["R6"]["val"]
    r9_adm_diff = int(r9_s1["n_adm_final"]) - PUB_REF["R9"]["n_final"]
    r9_de24_dev = _pct_dev(r9_s1["n_calc_de24"], PUB_REF["R9"]["n_de24"])
    r9_de72_dev = _pct_dev(r9_s1["n_calc_de72"], PUB_REF["R9"]["n_de72"])
    r9_rho_diff = float(r9_s1["spearman_rho_de24"]) - PUB_REF["R9"]["val"]
    r10_pat_dev = _pct_dev(r10_s1_fu["n_unique_subjects_base_ecg"], PUB_REF["R10"]["n_pat"])
    r10_ge24_pat_dev = _pct_dev(r10_s1_ge24_fu["n_unique_subjects_base_ecg"], PUB_REF["R10"]["n_pat"])
    r10_hr_diff = float(r10_s1_fu["cox_hr"]) - PUB_REF["R10"]["val"]
    nr3_1_n_dev = _pct_dev(nr3_1_v22["n_sepsis_stays"], PUB_REF["NR3-1"]["n_num"])
    nr3_2_m4_dev = _pct_dev(nr3_2_m4_a["n_eligible"], PUB_REF["NR3-2"]["n_m4_ref"])
    nr3_2_ppi_diff = int(nr3_2_m4_a["n_ppi"]) - PUB_REF["NR3-2"]["n_ppi_ref"]
    nr3_2_fam_diff = int(nr3_2_m4_a["n_fam"]) - PUB_REF["NR3-2"]["n_fam_ref"]
    nr3_2_gate_lbl = (
        "Matches author MIMIC-IV GATE cohort size"
        if int(nr3_2_m4_a["n_eligible"]) == PUB_REF["NR3-2"]["n_m4_ref"]
        else f"MIMIC-IV eligible cohort differs by {nr3_2_m4_dev:+.2f}% vs GATE ({PUB_REF['NR3-2']['n_m4_ref']:,d})"
    )

    # Dynamic Stage-1 concordance notes (zero hardcoded empirical assertions!)
    r4_ate_v = float(r4_s1_rf["ate_pct_pts"]) if pd.notna(r4_s1_rf["ate_pct_pts"]) else np.nan
    r4_dir_lbl = (
        "ATE unavailable" if not np.isfinite(r4_ate_v)
        else ("Positive ATE direction" if r4_ate_v > 0 else ("Zero ATE" if r4_ate_v == 0 else "Negative ATE direction"))
    )
    r5_pair_rel = _pct_dev(r5_s1["n_pairs"], PUB_REF["R5"]["pairs_num"])
    r5_pair_lbl = (
        f"within <=5% of published ({_fmt_pct_boundary(r5_pair_rel, 5.0)}, {r5_pair_diff:+d})"
        if abs(r5_pair_rel) <= 5.0
        else f"differs by {_fmt_pct_boundary(r5_pair_rel, 5.0)} vs published ({r5_pair_diff:+d})"
    )
    r5_null_lbl = _ci_status(r5_s1["cox_hr_lo_clust"], r5_s1["cox_hr_hi_clust"], 1.0)
    r6_null_lbl = _ci_status(r6_s1["cox_hr_lo"], r6_s1["cox_hr_hi"], 1.0)
    r9_s1_unit = str(r9_s1["de_unit"]) if pd.notna(r9_s1["de_unit"]) else "NA"
    r9_funnel_lbl = "Matches published final admission count" if r9_adm_diff == 0 else f"Final admission count differs by {r9_adm_diff:+d} vs published"
    r10_pat_dev_s = _fmt_pct_boundary(r10_pat_dev, 25.0)
    r10_ge24_dev_s = _fmt_pct_boundary(r10_ge24_pat_dev, 25.0)
    r10_max_abs = max(abs(r10_pat_dev), abs(r10_ge24_pat_dev))
    r10_max_abs_s = _fmt_pct_boundary(r10_max_abs, 25.0, signed=False)
    if abs(r10_pat_dev) > 25.0 and abs(r10_ge24_pat_dev) > 25.0:
        r10_dev_phrase = f">25% subject-level sample deviation ({r10_pat_dev_s} >=0h; {r10_ge24_dev_s} >=24h) explicitly adjudicated"
    elif abs(r10_pat_dev) > 25.0 or abs(r10_ge24_pat_dev) > 25.0:
        r10_dev_phrase = f"mixed subject-level sample deviation ({r10_pat_dev_s} >=0h; {r10_ge24_dev_s} >=24h; max |dev|={r10_max_abs_s} >25%) explicitly adjudicated"
    else:
        r10_dev_phrase = f"subject-level sample deviation within <=25% threshold ({r10_pat_dev_s} >=0h; {r10_ge24_dev_s} >=24h)"
    r2_lift_txt = f"{r2_s1_a['prec_top10_pct']/r2_s1_a['pos_rate_pct']:.2f}x base" if float(r2_s1_a["pos_rate_pct"]) > 0 else "NA base"

    # Pre-load R2 temporal vs patient-disjoint split diagnostics so BOTH Stage-1 and Scorecard share identical dynamic wording
    r2_wk_10 = _row(r2_wk, split="Author_Temporal_Split_ge2019_Test", worklist_tier="Top-10%")
    r2_wk_pd10 = _row(r2_wk, split="High_eMAR_PatientDisjoint_70_30", worklist_tier="Top-10%")
    r2_bt_auc = _row(r2_bt, split="Author_Temporal_Split_ge2019_Test", scope="Analysis_B_Common_Test", contrast="C-A_auroc")
    r2_bt_wk36 = _row(r2_bt, split="Author_Temporal_Split_ge2019_Test", scope="Worklist_Discordance_ArmA_Queue", contrast="Top10_Joint36_minus_Apparent_pp")
    r2_bt_pd_auc = _row(r2_bt, split="High_eMAR_PatientDisjoint_70_30", scope="Analysis_B_Common_Test", contrast="C-A_auroc")
    r2_bt_pd_wk = _row(r2_bt, split="High_eMAR_PatientDisjoint_70_30", scope="Worklist_Discordance_ArmA_Queue", contrast="Top10_Joint36_minus_Apparent_pp")

    r2_pd_auc_ci = _ci_status(r2_bt_pd_auc["ci_lo"], r2_bt_pd_auc["ci_hi"], 0.0, r2_bt_pd_auc["n_boot_valid"])
    r2_pd_wk_ci = _ci_status(r2_bt_pd_wk["ci_lo"], r2_bt_pd_wk["ci_hi"], 0.0, r2_bt_pd_wk["n_boot_valid"])
    r2_pd_auc_est = float(r2_bt_pd_auc["estimate"]) if pd.notna(r2_bt_pd_auc["estimate"]) else np.nan
    r2_pd_wk_est = float(r2_bt_pd_wk["estimate"]) if pd.notna(r2_bt_pd_wk["estimate"]) else np.nan
    r2_pd_inelig = float(r2_wk_pd10["C36_ineligible_share_pct"]) if pd.notna(r2_wk_pd10["C36_ineligible_share_pct"]) else np.nan
    r2_tmp_auc_est = float(r2_bt_auc["estimate"]) if pd.notna(r2_bt_auc["estimate"]) else np.nan
    r2_tmp_wk_est = float(r2_bt_wk36["estimate"]) if pd.notna(r2_bt_wk36["estimate"]) else np.nan
    r2_tmp_inelig = float(r2_wk_10["C36_ineligible_share_pct"]) if pd.notna(r2_wk_10["C36_ineligible_share_pct"]) else np.nan
    r2_pd_valid = (
        not r2_pd_auc_ci.startswith("CI ") and not r2_pd_wk_ci.startswith("CI ")
        and np.isfinite(r2_pd_auc_est) and np.isfinite(r2_pd_wk_est) and np.isfinite(r2_pd_inelig)
        and np.isfinite(r2_tmp_auc_est) and np.isfinite(r2_tmp_wk_est) and np.isfinite(r2_tmp_inelig)
    )
    r2_pd_same_auc = r2_pd_valid and ((abs(r2_pd_auc_est) < 0.01) == (abs(r2_tmp_auc_est) < 0.01))
    r2_pd_same_wk = r2_pd_valid and (
        ((abs(r2_pd_wk_est) >= 0.5) or (r2_pd_inelig >= 1.0)) == ((abs(r2_tmp_wk_est) >= 0.5) or (r2_tmp_inelig >= 1.0))
        and (abs(r2_pd_wk_est) < 0.5 or abs(r2_tmp_wk_est) < 0.5 or (r2_pd_wk_est * r2_tmp_wk_est > 0))
    )
    if not r2_pd_valid:
        r2_pd_corrob_phrase = (
            f"concordance with separate patient-disjoint 70/30 split is indeterminate "
            f"(dAUROC={_fmt_num(r2_pd_auc_est, '+.4f')} {_fmt_ci(r2_bt_pd_auc['ci_lo'], r2_bt_pd_auc['ci_hi'], '+.4f', r2_bt_pd_auc['n_boot_valid'])}, "
            f"Top10 shift={_fmt_num(r2_pd_wk_est, '+.2f', ' pp')} {_fmt_ci(r2_bt_pd_wk['ci_lo'], r2_bt_pd_wk['ci_hi'], '+.2f', r2_bt_pd_wk['n_boot_valid'])}, "
            f"C36 inelig={_fmt_num(r2_pd_inelig, '.2f', '%')})"
        )
    elif r2_pd_same_auc and r2_pd_same_wk:
        r2_pd_corrob_phrase = (
            f"corroborated in separate patient-disjoint 70/30 split "
            f"(dAUROC={_fmt_num(r2_pd_auc_est, '+.4f')}, Top10 shift={_fmt_num(r2_pd_wk_est, '+.2f', ' pp')}, C36 inelig={_fmt_num(r2_pd_inelig, '.2f', '%')})"
        )
    else:
        r2_pd_corrob_phrase = (
            f"diverges in separate patient-disjoint 70/30 split "
            f"(dAUROC={_fmt_num(r2_pd_auc_est, '+.4f')}, Top10 shift={_fmt_num(r2_pd_wk_est, '+.2f', ' pp')}, C36 inelig={_fmt_num(r2_pd_inelig, '.2f', '%')})"
        )

    stage1_rows = [
        {
            "study_id": "R4", "pmcid": "PMC11790099", "journal_year": "PLOS Digit Health 2025",
            "commit_sha": prov.loc["R4", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Direct Executable (v3.1 -> v2.2-approx)",
            "source_csv": "R4_PMC11790099_causal_albumin_results.csv",
            "row_key": "Stage1_v22_approx_hi_le2019|AIPW_RFReg_5fold|A_author_icu",
            "population": "Stage1_v22_approx_hi_le2019",
            "eligible_n": int(r4_s1_rf["n_stays"]),
            "eligible_unit": "unique_icu_patients",
            "endpoint_observable_n": int(r4_s1_rf["n_stays"]),
            "endpoint_unit": "unique_icu_patients",
            "metric_name": "28d mortality AIPW-RF ATE",
            "metric_unit": "percentage points (pp)",
            "published_n_ref": PUB_REF["R4"]["n_str"],
            "published_metric_ref": PUB_REF["R4"]["metric"],
            "reproduced_metric_value": _safe_round(r4_s1_rf["ate_pct_pts"], 2),
            "reproduced_metric_ci": _fmt_ci(r4_s1_rf["ci_lo_pct_pts"], r4_s1_rf["ci_hi_pct_pts"], "+.2f", r4_s1_rf["n_boot_valid"]),
            "deviation_vs_published": f"N={int(r4_s1_rf['n_stays']):,d} ({r4_n_dev:+.1f}% vs {PUB_REF['R4']['n_num']:,d} narrative; treated={int(r4_s1_rf['n_exposed']):,d}, {r4_tr_diff:+d} vs {PUB_REF['R4']['treated_num']:,d})",
            "baseline_concordance_note": f"{r4_dir_lbl} (AIPW-RF={_fmt_num(r4_s1_rf['ate_pct_pts'], '+.2f', ' pp')}) enforcing strict pre-inclusion SOFA (endtime<=inclusion_start) and raw chartevents weights (charttime<=inclusion_start); primary model includes hospitalization-level Charlson (excluded in separate sensitivity).",
        },
        {
            "study_id": "R5", "pmcid": "PMC11167871", "journal_year": "BMC Infect Dis 2024",
            "commit_sha": prov.loc["R5", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Reconstructed-ICD Reanalysis (source-informed)",
            "source_csv": "R5_PMC11167871_analysisA_full_rebuild.csv",
            "row_key": "Stage1_v22_approx_hi_le2019|Stage1_Baseline|A_author_rx",
            "population": "Stage1_v22_approx_hi_le2019",
            "eligible_n": int(r5_s1["n_stays"]),
            "eligible_unit": "sepsis_icu_stays",
            "endpoint_observable_n": int(r5_s1["n_stays"]),
            "endpoint_unit": "sepsis_icu_stays",
            "metric_name": "30d mortality Cox HR (deathtime / dod)",
            "metric_unit": "hazard ratio",
            "published_n_ref": PUB_REF["R5"]["n_str"],
            "published_metric_ref": PUB_REF["R5"]["metric"],
            "reproduced_metric_value": _safe_round(r5_s1["cox_hr"], 3),
            "reproduced_metric_ci": f"dt={_fmt_num(r5_s1['cox_hr'], '.3f')} {_fmt_ci(r5_s1['cox_hr_lo_clust'], r5_s1['cox_hr_hi_clust'], '.3f')}; dod={_fmt_num(r5_s1['cox_dod_hr'], '.3f')}; PSM({int(r5_s1['n_pairs'])})={_fmt_num(r5_s1['psm_cox_hr'], '.3f')}",
            "deviation_vs_published": f"N={int(r5_s1['n_stays']):,d} ({r5_n_dev:+.1f}% vs {PUB_REF['R5']['n_num']:,d}); PSM pairs={int(r5_s1['n_pairs']):,d} ({r5_pair_diff:+d} vs {PUB_REF['R5']['pairs_num']:,d}; P2Y12 treated={int(r5_s1['n_t']):,d}); dod HR diff={r5_hr_diff:+.3f}",
            "baseline_concordance_note": f"PSM pair count {r5_pair_lbl}; deathtime Cox {r5_null_lbl}; classified as reconstructed-ICD because repository omits SQL ICD extraction code.",
        },
        {
            "study_id": "R2", "pmcid": "PMC13635169", "journal_year": "Nat Commun 2026",
            "commit_sha": prov.loc["R2", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Direct Cohort Replay + Tabular GBDT Baseline (not original forecasting architecture)",
            "source_csv": "R2_PMC13635169_ivos_results.csv",
            "row_key": "Author_Temporal_Split_ge2019_Test|Analysis_A_Arm_Specific_Queue|A_author_rx",
            "population": "Author_Temporal_Split_ge2019_Test",
            "eligible_n": int(r2_s1_a["n_test_adm"]),
            "eligible_unit": "temporal_test_admissions",
            "endpoint_observable_n": int(r2_s1_a["n_test_days"]),
            "endpoint_unit": "temporal_test_patient_days",
            "metric_name": "Temporal test AUROC & Top-10% readiness lift",
            "metric_unit": "AUROC / fold-lift",
            "published_n_ref": PUB_REF["R2"]["n_str"],
            "published_metric_ref": PUB_REF["R2"]["metric"],
            "reproduced_metric_value": round(float(r2_s1_a["auroc"]), 4),
            "reproduced_metric_ci": f"AUROC={r2_s1_a['auroc']:.4f}, AUPRC={r2_s1_a['auprc']:.4f}, Top10={r2_s1_a['prec_top10_pct']:.2f}% ({r2_lift_txt})",
            "deviation_vs_published": f"Test adm={int(r2_s1_a['n_test_adm']):,d} ({r2_adm_dev:+.2f}% vs {PUB_REF['R2']['n_adm']:,d}; {int(r2_s1_a['n_test_patients']):,d} pat)",
            "baseline_concordance_note": f"Replays verbatim preprocess.py regex/route/36h rules and encounter-level >=2019 temporal split ({r2_pd_corrob_phrase}).",
        },
        {
            "study_id": "R7", "pmcid": "PMC12777454", "journal_year": "BMC Psychiatry 2025",
            "commit_sha": prov.loc["R7", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Direct Executable (verbatim K=7 CF & NWICU audit)",
            "source_csv": "R7_PMC12777454_mimic4_cf_eval.csv",
            "row_key": "Stage1_Full_v31_A_internal",
            "population": "Stage1_Full_v31",
            "eligible_n": int(r7_s1["n_scored_nonzero_Y"]),
            "eligible_unit": "scored_nonzero_Y_visits",
            "endpoint_observable_n": int(r7_s1["n_scored_nonzero_Y"]),
            "endpoint_unit": "scored_nonzero_Y_visits",
            "metric_name": "Author MAP@3 (>0.5) & Match-MAE ('RMSE')",
            "metric_unit": "MAP@3 / MAE",
            "published_n_ref": PUB_REF["R7"]["n_str"],
            "published_metric_ref": PUB_REF["R7"]["metric"],
            "reproduced_metric_value": round(float(r7_s1["author_map3_gt05_mean"]), 4),
            "reproduced_metric_ci": f"MAE={r7_s1['author_match_mae_mean']:.4f}+-{r7_s1['author_match_mae_sd']:.4f}; MAP@3={r7_s1['author_map3_gt05_mean']:.4f}+-{r7_s1['author_map3_gt05_sd']:.4f}; v1={r7_s1['author_map3_v1_mean']:.4f}",
            "deviation_vs_published": f"MAP@3 diff={r7_map_diff:+.4f}; MAE diff={r7_mae_diff:+.4f}; NWICU={int(r7_nw_a['n_unique_patients'])} pat/{int(r7_nw_a['n_visits'])} vis ({r7_nw_diff:+d} pat vs {PUB_REF['R7']['nw_pat']})",
            "baseline_concordance_note": f"Author-scoring reproduction diff (MAP@3 {r7_map_diff:+.4f}, MAE {r7_mae_diff:+.4f}); K=7 vs repo tuning grid and retrospective feature leakage documented.",
        },
        {
            "study_id": "R6", "pmcid": "PMC13783654", "journal_year": "BMC Cardiovasc Disord 2026",
            "commit_sha": prov.loc["R6", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Source-Informed 6h-Landmark Sensitivity Analysis",
            "source_csv": "R6_PMC13783654_analysisA_full_rebuild.csv",
            "row_key": "Stage1_Full_v31_Alb_lt30|Stage1_Baseline|28|A_author_icu",
            "population": "Stage1_Full_v31_Alb_lt30",
            "eligible_n": int(r6_s1["n_stays"]),
            "eligible_unit": "hf_6h_landmark_stays",
            "endpoint_observable_n": int(r6_s1["n_stays"]),
            "endpoint_unit": "hf_6h_landmark_stays",
            "metric_name": "28d mortality landmark Cox HR (Alb<3.0)",
            "metric_unit": "hazard ratio",
            "published_n_ref": PUB_REF["R6"]["n_str"],
            "published_metric_ref": PUB_REF["R6"]["metric"],
            "reproduced_metric_value": _safe_round(r6_s1["cox_hr"], 3),
            "reproduced_metric_ci": f"HR={_fmt_num(r6_s1['cox_hr'], '.3f')} {_fmt_ci(r6_s1['cox_hr_lo'], r6_s1['cox_hr_hi'], '.3f')}; adjRD={_fmt_num(r6_s1['adj_rd_pp'], '+.2f', ' pp')} (treated={int(r6_s1['n_exposed'])})",
            "deviation_vs_published": f"Landmark N={int(r6_s1['n_stays']):,d} ({r6_n_dev:+.1f}% vs {PUB_REF['R6']['n_num']:,d}); treated={int(r6_s1['n_exposed'])} ({r6_tr_diff:+d} vs {PUB_REF['R6']['treated_num']}); HR diff={r6_hr_diff:+.3f}",
            "baseline_concordance_note": f"Published <3.0 g/dL threshold ({r6_null_lbl}; HR={r6_s1['cox_hr']:.3f}); 6h-landmark Cox with 6-48h treatment classification differs from published clone-censor-weight IPCW and carries grace-period immortal-time structure.",
        },
        {
            "study_id": "R9", "pmcid": "PMC13445343", "journal_year": "Am Heart J Plus 2026",
            "commit_sha": prov.loc["R9", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Direct Executable (verbatim SQL Steps 1-6 + BAN-ADHF score)",
            "source_csv": "R9_PMC13445343_ban_adhf_results.csv",
            "row_key": "Stage1_Full_v31|Arm_A",
            "population": "Stage1_Full_v31",
            "eligible_n": int(r9_s1["n_adm_final"]),
            "eligible_unit": "adhf_final_admissions",
            "endpoint_observable_n": int(r9_s1["n_calc_de24"]),
            "endpoint_unit": "calculable_de24_admissions",
            "metric_name": f"BAN-ADHF vs 24h DE Spearman rho & Q1 AUROC ({r9_s1_unit})",
            "metric_unit": f"Spearman rho / AUROC / {r9_s1_unit}",
            "published_n_ref": PUB_REF["R9"]["n_str"],
            "published_metric_ref": PUB_REF["R9"]["metric"],
            "reproduced_metric_value": round(float(r9_s1["spearman_rho_de24"]), 4),
            "reproduced_metric_ci": f"rho24={r9_s1['spearman_rho_de24']:.4f}, Q1_AUC24={r9_s1['auroc_q1_de24']:.4f}, Q1_AUC72={r9_s1['auroc_q1_de72']:.4f}, medDE24={r9_s1['median_de24_ml_per_mg']:.2f} {r9_s1_unit}",
            "deviation_vs_published": f"Final adm={int(r9_s1['n_adm_final'])} ({r9_adm_diff:+d} vs {PUB_REF['R9']['n_final']:,d}); DE24 N={int(r9_s1['n_calc_de24'])} ({r9_de24_dev:+.1f}% vs {PUB_REF['R9']['n_de24']:,d}), DE72 N={int(r9_s1['n_calc_de72'])} ({r9_de72_dev:+.1f}% vs {PUB_REF['R9']['n_de72']}); rho diff={r9_rho_diff:+.4f}",
            "baseline_concordance_note": f"{r9_funnel_lbl} (calcDE24 {r9_de24_dev:+.1f}%, rho24 diff {r9_rho_diff:+.4f}); reported de_unit={r9_s1_unit}.",
        },
        {
            "study_id": "R10", "pmcid": "PMC13547183", "journal_year": "Cardiovasc Toxicol 2026",
            "commit_sha": prov.loc["R10", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Source-Informed DDI Reanalysis (redacted public ICD/QT dictionaries)",
            "source_csv": "R10_PMC13547183_analysisA_full_rebuild.csv",
            "row_key": "Stage1_Full_v31_BaseAndFuECG|Stage1_Baseline|A_author_rx",
            "population": "Stage1_Full_v31_BaseAndFuECG",
            "eligible_n": int(r10_s1_all["n_unique_subjects_base_ecg"]),
            "eligible_unit": "base_ecg_unique_subjects",
            "endpoint_observable_n": int(r10_s1_fu["n_unique_subjects_base_ecg"]),
            "endpoint_unit": "base_and_fu_ecg_unique_subjects",
            "metric_name": "28d ECG QVC multivariable Cox HR",
            "metric_unit": "hazard ratio",
            "published_n_ref": PUB_REF["R10"]["n_str"],
            "published_metric_ref": PUB_REF["R10"]["metric"],
            "reproduced_metric_value": _safe_round(r10_s1_fu["cox_hr"], 3),
            "reproduced_metric_ci": f"Base+FuECG HR={_fmt_num(r10_s1_fu['cox_hr'], '.3f')} {_fmt_ci(r10_s1_fu['cox_hr_lo'], r10_s1_fu['cox_hr_hi'], '.3f')}; >=24h overlap HR={_fmt_num(r10_s1_ge24_fu['cox_hr'], '.3f')}; All BaseECG HR={_fmt_num(r10_s1_all['cox_hr'], '.3f')}",
            "deviation_vs_published": f"Base+FuECG unique pat={int(r10_s1_fu['n_unique_subjects_base_ecg']):,d} ({r10_pat_dev_s} vs {PUB_REF['R10']['n_pat']:,d} pat; adm={int(r10_s1_fu['n_complete_base_ecg']):,d}); >=24h overlap pat={int(r10_s1_ge24_fu['n_unique_subjects_base_ecg']):,d} ({r10_ge24_dev_s} vs {PUB_REF['R10']['n_pat']:,d} pat); HR diff={r10_hr_diff:+.3f}",
            "baseline_concordance_note": f"Consistent PPI dictionary across all arms; {r10_dev_phrase} under Source-Informed tier given redacted public covariate CSVs and public-SQL >=0h vs prose >=24h overlap difference.",
        },
        {
            "study_id": "NR3-1", "pmcid": "PMC12925864", "journal_year": "J Intensive Med 2026",
            "commit_sha": prov.loc["NR3-1", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Forensic SQL Audit (verbatim Author-CTE Sepsis-3)",
            "source_csv": "NR3_PMC12925864_4level_forensic_audit.csv",
            "row_key": "v2.2_approx_hi_le2019",
            "population": "v2.2_approx_hi_le2019",
            "eligible_n": int(nr3_1_v22["n_sepsis_stays"]),
            "eligible_unit": "sepsis3_icu_stays",
            "endpoint_observable_n": int(nr3_1_v22["rx_any_steroid"]),
            "endpoint_unit": "rx_positive_steroid_stays",
            "metric_name": "v2.2-approx Rx-positive stays lacking P4 eMAR steroid evidence",
            "metric_unit": "percentage of Rx+ stays (%)",
            "published_n_ref": PUB_REF["NR3-1"]["n_str"],
            "published_metric_ref": PUB_REF["NR3-1"]["metric"],
            "reproduced_metric_value": round(float(nr3_1_v22["nonascertainment_share_of_rx_pct"]), 2),
            "reproduced_metric_ci": f"{int(nr3_1_v22['rx_pos_but_p4_zero_stays']):,d}/{int(nr3_1_v22['rx_any_steroid']):,d} ({nr3_1_v22['nonascertainment_share_of_rx_pct']:.2f}%); Full v3.1 N={int(nr3_1_all['n_sepsis_stays']):,d}",
            "deviation_vs_published": f"v2.2-approx N={int(nr3_1_v22['n_sepsis_stays']):,d} ({nr3_1_n_dev:+.2f}% vs {PUB_REF['NR3-1']['n_num']:,d})",
            "baseline_concordance_note": f"Sepsis-3 cohort count ({nr3_1_n_dev:+.2f}% vs published) enforcing rn_sus=1 and <24h suspected-infection timing; quantifies order-to-eMAR coverage gap rather than >=120 mg threshold crossing.",
        },
        {
            "study_id": "NR3-2", "pmcid": "PMC13825851", "journal_year": "J Intensive Care 2026",
            "commit_sha": prov.loc["NR3-2", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Direct Executable Dual-DB (verbatim stats_core/asd/r9 on MIMIC-IV & NWICU)",
            "source_csv": "NR3_2_PMC13825851_mimic4_downstream_results.csv",
            "row_key": "MIMIC-IV|A_author_verbatim",
            "population": "MIMIC-IV_v3.1_Author_Verbatim_and_NWICU_v0.1.0",
            "eligible_n": int(nr3_2_m4_a["n_eligible"]),
            "eligible_unit": "mimic4_author_eligible_stays",
            "endpoint_observable_n": int(nr3_2_m4_a["n_analysis"]),
            "endpoint_unit": "mimic4_author_overlap_stays",
            "metric_name": "7d Delirium OW-CIF RD (MIMIC-IV) & 7d AP OW-CIF RD (NWICU)",
            "metric_unit": "percentage points (pp) / OR",
            "published_n_ref": PUB_REF["NR3-2"]["n_str"],
            "published_metric_ref": PUB_REF["NR3-2"]["metric"],
            "reproduced_metric_value": _safe_round(nr3_2_m4_a["ow_rd_7d_pp"], 3),
            "reproduced_metric_ci": (
                f"MIMIC-IV OW RD={_fmt_num(nr3_2_m4_a['ow_rd_7d_pp'], '+.3f', ' pp')} {_fmt_ci(nr3_2_bt_a_rd['ci_lo'], nr3_2_bt_a_rd['ci_hi'], '+.2f', nr3_2_bt_a_rd['n_boot_valid'])} "
                f"(OR={_fmt_num(nr3_2_m4_a['ow_or_7d'], '.4f')}, negctl OR={_fmt_num(nr3_2_m4_a['negctl_hypo_or_7d'], '.4f')}); "
                f"NWICU ICU OW RD={_fmt_num(nr3_2_nw_a['icu_ow_rd_pp'], '+.3f', ' pp')} (OR={_fmt_num(nr3_2_nw_a['icu_ow_or'], '.4f')}), "
                f"Hosp OW RD={_fmt_num(nr3_2_nw_a['hosp_ow_rd_pp'], '+.3f', ' pp')} (OR={_fmt_num(nr3_2_nw_a['hosp_ow_or'], '.4f')})"
            ),
            "deviation_vs_published": (
                f"MIMIC-IV N={int(nr3_2_m4_a['n_eligible']):,d} ({nr3_2_m4_dev:+.2f}% vs GATE {PUB_REF['NR3-2']['n_m4_ref']:,d}; "
                f"PPI={int(nr3_2_m4_a['n_ppi']):,d} [{nr3_2_ppi_diff:+d}], FAM={int(nr3_2_m4_a['n_fam']):,d} [{nr3_2_fam_diff:+d}]); "
                f"NWICU N={int(nr3_2_nw_a['n_analysis']):,d} (PPI={int(nr3_2_nw_a['n_ppi']):,d}, FAM={int(nr3_2_nw_a['n_fam']):,d})"
            ),
            "baseline_concordance_note": f"{nr3_2_gate_lbl} using verbatim stats_core.py/asd.py/r9.py estimators across MIMIC-IV (7d CAM-ICU delirium) and NWICU (7d first antipsychotic, ICU- and hospital-exit competing).",
        },
        {
            "study_id": "NR3-3", "pmcid": "PMC12377302", "journal_year": "Crit Care Explor 2025",
            "commit_sha": prov.loc["NR3-3", "frozen_ledger_commit_sha"],
            "reproduction_tier": "Forensic SQL/R-Semantics Audit (verbatim MIMIC-IV Database.R filters)",
            "source_csv": "NR3_3_PMC12377302_era_and_blacklist_audit.csv",
            "row_key": "v2.2_approx_hi_le2019",
            "population": "v2.2_approx_hi_le2019",
            "eligible_n": int(nr3_3_v22["n_avp_admissions"]),
            "eligible_unit": "vasopressin_admissions",
            "endpoint_observable_n": int(nr3_3_v22["hc_rx_n"]),
            "endpoint_unit": "rx_positive_hydrocortisone_admissions",
            "metric_name": "v2.2-approx era nonascertainment & author-faithful R blacklist leakage",
            "metric_unit": "percentage (%)",
            "published_n_ref": PUB_REF["NR3-3"]["n_str"],
            "published_metric_ref": PUB_REF["NR3-3"]["metric"],
            "reproduced_metric_value": round(float(nr3_3_v22["hc_nonascertainment_pct"]), 2),
            "reproduced_metric_ci": f"HC missed={int(nr3_3_v22['hc_rx_missed_by_emar_n'])}/{int(nr3_3_v22['hc_rx_n'])} ({nr3_3_v22['hc_nonascertainment_pct']:.2f}%); ABX (vasoactivestart) missed={int(nr3_3_v22['abx_missed_by_emar_n'])}/{int(nr3_3_v22['abx_rx_or_icu_n'])} ({nr3_3_v22['abx_nonascertainment_pct']:.2f}%); alb leak={nr3_3_alb['leaked_non_given_pct']:.2f}% ({int(nr3_3_alb['leaked_non_given_rows'])}/{int(nr3_3_alb['total_rows'])})",
            "deviation_vs_published": f"Full v3.1 AVP adm={int(nr3_3_all['n_avp_admissions']):,d} (v2.2-approx={int(nr3_3_v22['n_avp_admissions']):,d}); author-faithful albuminemar leak={nr3_3_alb['leaked_non_given_pct']:.2f}%, qadabx leak={nr3_3_abx['leaked_non_given_pct']:.2f}%",
            "baseline_concordance_note": "Restores author R NA-drop, emar_detail.product_unit filtering on albuminemar, full antibiotic regex, and vasoactivestart anchor; earlier albuminemar leakage claims withdrawn.",
        },
    ]
    df_s1 = pd.DataFrame(stage1_rows)

    # =========================================================================
    # 2. COMPLETE 10-STUDY MASTER DRIFT SCORECARD (`pillar5_10study_master_drift_scorecard.csv`)
    # =========================================================================
    # R4 High-eMAR Strict
    r4_dm_a = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="Unadjusted_DM", arm_or_contrast="A_author_icu")
    r4_dm_b = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="Unadjusted_DM", arm_or_contrast="B_clean_emar_only")
    r4_dm_c = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="Unadjusted_DM", arm_or_contrast="C_rx2mar_conc_matched")
    r4_dm_ba = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="Unadjusted_DM", arm_or_contrast="Contrast_B_minus_A")
    r4_rf_a = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="AIPW_RFReg_5fold", arm_or_contrast="A_author_icu")
    r4_rf_b = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="AIPW_RFReg_5fold", arm_or_contrast="B_clean_emar_only")
    r4_rf_c = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="AIPW_RFReg_5fold", arm_or_contrast="C_rx2mar_conc_matched")
    r4_rf_ba = _row(r4_res, population="High_eMAR_Strict_ge2017", estimator="AIPW_RFReg_5fold", arm_or_contrast="Contrast_B_minus_A")
    r4_rf_nc_ba = _row(r4_res, population="High_eMAR_NoDischargeCharlson_Sens", estimator="AIPW_RFReg_5fold", arm_or_contrast="Contrast_B_minus_A")
    r4_c10 = _row(r4_rec, population="High_eMAR_Strict_ge2017", pair="A_vs_B", cell="10")
    r4_c11 = _row(r4_rec, population="High_eMAR_Strict_ge2017", pair="A_vs_B", cell="11")

    # R5 High-eMAR Strict
    r5_h_a = _row(r5_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_Full_Rebuild", arm="A_author_rx")
    r5_h_b = _row(r5_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_Full_Rebuild", arm="B_clean_emar")
    r5_h_c = _row(r5_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_Full_Rebuild", arm="C_rx2mar")
    r5_lm_a = _row(r5_a, population="High_eMAR_Strict_ge2017", analysis="Sensitivity_24h_Landmark", arm="Landmark24h_A_rx")
    r5_lm_c = _row(r5_a, population="High_eMAR_Strict_ge2017", analysis="Sensitivity_24h_Landmark", arm="Landmark24h_C_rx2mar")
    r5_bt_a = _row(r5_b, population="High_eMAR_Strict_ge2017", metric="log_hr_deathtime", arm_or_contrast="A")
    r5_bt_b = _row(r5_b, population="High_eMAR_Strict_ge2017", metric="log_hr_deathtime", arm_or_contrast="B")
    r5_bt_c = _row(r5_b, population="High_eMAR_Strict_ge2017", metric="log_hr_deathtime", arm_or_contrast="C")
    r5_bt_hr = _row(r5_b, population="High_eMAR_Strict_ge2017", metric="log_hr_deathtime", arm_or_contrast="C-A")
    r5_bt_rd = _row(r5_b, population="High_eMAR_Strict_ge2017", metric="mort30_dt_rd", arm_or_contrast="C-A")
    r5_n_common = int(r5_bt_hr["n_common_stays"])
    r5_n_union = int(r5_h_a["n_stays"]) + int(r5_h_c["n_stays"]) - r5_n_common
    r5_n_sym_churn = int(r5_h_a["n_stays"]) + int(r5_h_c["n_stays"]) - 2 * r5_n_common
    r5_sym_churn_pct = 100.0 * r5_n_sym_churn / max(r5_n_union, 1)

    # R2 Common-Test AUROC & Top-10% Worklist (worklist & bootstrap rows pre-loaded above for Stage-1 alignment)
    r2_ch_h = _row(r2_ch, population="High_eMAR_Strict_ge2017")
    r2_com_a = _row(r2_res, split="Author_Temporal_Split_ge2019_Test", analysis="Analysis_B_Common_Test", arm="A_author_rx")
    r2_com_b = _row(r2_res, split="Author_Temporal_Split_ge2019_Test", analysis="Analysis_B_Common_Test", arm="B_clean_emar")
    r2_com_c = _row(r2_res, split="Author_Temporal_Split_ge2019_Test", analysis="Analysis_B_Common_Test", arm="C_rx2mar")

    # R7 High-eMAR Strict & Strict Non-Obs Inpatient (using pooled visit means to align exact subtraction!)
    r7_m_a = _row(r7_ev, eval_mode="Stage2_A_author_rx_internal")
    r7_m_b = _row(r7_ev, eval_mode="Stage2_B_clean_emar_internal")
    r7_m_ac = _row(r7_ev, eval_mode="Stage2_A_trained_eval_on_C")
    r7_si_a = _row(r7_ev, eval_mode="Stage2_StrictInpatient_A_internal")
    r7_si_ac = _row(r7_ev, eval_mode="Stage2_StrictInpatient_A_trained_eval_on_C")
    r7_bt_map = _row(r7_bt, contrast="AuthorMAP3_A_on_C_minus_A_internal")
    r7_bt_si_map = _row(r7_bt, contrast="StrictInpatient_AuthorMAP3_A_on_C_minus_A_internal")
    r7_bt_si_smap = _row(r7_bt, contrast="StrictInpatient_StdMAP3_A_on_C_minus_A_internal")
    r7_au_a = _row(r7_au, database="MIMIC-IV_High_eMAR_Strict_ge2017", arm="A_author_rx")
    r7_au_c = _row(r7_au, database="MIMIC-IV_High_eMAR_Strict_ge2017", arm="C_rx2mar")
    r7_au_si_a = _row(r7_au, database="MIMIC-IV_Strict_NonObs_Inpatient_ge2017", arm="A_author_rx")
    r7_ct_eu = _row(r7_ct, encounter_bucket="EU_plus_DIRECT_OBSERVATION")
    r7_ct_all = _row(r7_ct, encounter_bucket="ALL_High_eMAR_Strict")

    # R6 High-eMAR Strict PRIMARY <3.0 g/dL
    r6_h_a = _row(r6_a, population="High_eMAR_Strict_ge2017_Alb_lt30", analysis="Analysis_A_Full_Rebuild", horizon_d=28, arm="A_author_icu")
    r6_h_b = _row(r6_a, population="High_eMAR_Strict_ge2017_Alb_lt30", analysis="Analysis_A_Full_Rebuild", horizon_d=28, arm="B_clean_emar")
    r6_h_c = _row(r6_a, population="High_eMAR_Strict_ge2017_Alb_lt30", analysis="Analysis_A_Full_Rebuild", horizon_d=28, arm="C_rx2mar")
    r6_bt_a_hr = _row(r6_b, population="High_eMAR_Strict_ge2017_Alb_lt30", metric="log_hr_28d", arm_or_contrast="A")
    r6_bt_b_hr = _row(r6_b, population="High_eMAR_Strict_ge2017_Alb_lt30", metric="log_hr_28d", arm_or_contrast="B")
    r6_bt_c_hr = _row(r6_b, population="High_eMAR_Strict_ge2017_Alb_lt30", metric="log_hr_28d", arm_or_contrast="C")
    r6_bt_rd = _row(r6_b, population="High_eMAR_Strict_ge2017_Alb_lt30", metric="adj_rd_28d", arm_or_contrast="C-A")
    r6_bt_hr = _row(r6_b, population="High_eMAR_Strict_ge2017_Alb_lt30", metric="log_hr_28d", arm_or_contrast="C-A")
    r6_c01 = _row(r6_r, population="High_eMAR_Strict_ge2017_Alb_lt30", pair="A_vs_C", cell="01")
    r6_c11 = _row(r6_r, population="High_eMAR_Strict_ge2017_Alb_lt30", pair="A_vs_C", cell="11")
    r6_b01 = _row(r6_r, population="High_eMAR_Strict_ge2017_Alb_lt30", pair="A_vs_B", cell="01")
    r6_b11 = _row(r6_r, population="High_eMAR_Strict_ge2017_Alb_lt30", pair="A_vs_B", cell="11")
    r6_bc01 = _row(r6_r, population="High_eMAR_Strict_ge2017_Alb_lt30", pair="B_vs_C", cell="01")
    r6_bc11 = _row(r6_r, population="High_eMAR_Strict_ge2017_Alb_lt30", pair="B_vs_C", cell="11")
    r6_c_exp_total = int(r6_c01["n_stays"]) + int(r6_c11["n_stays"])
    r6_b_exp_total = int(r6_b01["n_stays"]) + int(r6_b11["n_stays"])
    r6_bc_exp_total = int(r6_bc01["n_stays"]) + int(r6_bc11["n_stays"])
    r6_miss_pct = 100.0 * int(r6_c01["n_stays"]) / max(r6_c_exp_total, 1)

    # R9 High-eMAR Strict (Start-attributed + Boundary-Prorated Infusion sensitivity!)
    r9_h_a = _row(r9_a, population="High_eMAR_Strict_ge2017", arm="Arm_A")
    r9_h_b = _row(r9_a, population="High_eMAR_Strict_ge2017", arm="Arm_B")
    r9_h_c = _row(r9_a, population="High_eMAR_Strict_ge2017", arm="Arm_C")
    r9_h_d = _row(r9_a, population="High_eMAR_Strict_ge2017", arm="Arm_D")
    r9_hi_units = sorted({str(r9_h_a["de_unit"]), str(r9_h_b["de_unit"]), str(r9_h_c["de_unit"])})
    r9_hi_unit = r9_hi_units[0] if len(r9_hi_units) == 1 else "/".join(r9_hi_units)
    r9_bt_de24_ca = _row(r9_b, population="High_eMAR_Strict_ge2017", endpoint_scope="Strict_Common_CalcDE24", contrast="Delta_MedDE24_C_minus_A_ml_per_mg")
    r9_bt_de24_cb = _row(r9_b, population="High_eMAR_Strict_ge2017", endpoint_scope="Strict_Common_CalcDE24", contrast="Delta_MedDE24_C_minus_B_ml_per_mg")
    r9_bt_rho24_cb = _row(r9_b, population="High_eMAR_Strict_ge2017", endpoint_scope="Strict_Common_CalcDE24", contrast="Delta_Rho24_C_minus_B")
    r9_bt_de72_cb = _row(r9_b, population="High_eMAR_Strict_ge2017", endpoint_scope="Strict_Common_CalcDE72", contrast="Delta_MedDE72_C_minus_B_ml_per_mg")
    r9_bt_auc72_pr = _row(r9_b, population="High_eMAR_Strict_ge2017", endpoint_scope="Strict_Common_CalcDE72_Prorated", contrast="Delta_Q1AUC72_C_minus_B")
    r9_bt_de24_pr_ca = _row(r9_b, population="High_eMAR_Strict_ge2017", endpoint_scope="Strict_Common_CalcDE24_Prorated", contrast="Delta_MedDE24_C_minus_A_ml_per_mg")
    r9_ab_01 = _row(r9_r, population="High_eMAR_Strict_ge2017", pair="A_vs_B", cell="01")
    r9_ab_10 = _row(r9_r, population="High_eMAR_Strict_ge2017", pair="A_vs_B", cell="10")
    r9_ac_01 = _row(r9_r, population="High_eMAR_Strict_ge2017", pair="A_vs_C", cell="01")
    r9_ac_11 = _row(r9_r, population="High_eMAR_Strict_ge2017", pair="A_vs_C", cell="11")

    # R10 High-eMAR Strict
    r10_h_a = _row(r10_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_All_BaseECG", arm="A_author_rx")
    r10_h_b = _row(r10_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_All_BaseECG", arm="B_clean_emar_24h")
    r10_h_c = _row(r10_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_All_BaseECG", arm="C_rx2mar_24h")
    r10_h_c12 = _row(r10_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_All_BaseECG", arm="C_rx2mar_12h_sens")
    r10_fu_a = _row(r10_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_BaseAndFuECG", arm="A_author_rx")
    r10_fu_c = _row(r10_a, population="High_eMAR_Strict_ge2017", analysis="Analysis_A_BaseAndFuECG", arm="C_rx2mar_24h")
    r10_ch_h = _row(r10_ch, population="High_eMAR_Strict_ge2017")
    r10_bt_com_a = _row(r10_bt, population="High_eMAR_Strict_ge2017", boot_scope="Strict_Common_BaseECG", metric="cox_log_hr", arm_or_contrast="A")
    r10_bt_com_b = _row(r10_bt, population="High_eMAR_Strict_ge2017", boot_scope="Strict_Common_BaseECG", metric="cox_log_hr", arm_or_contrast="B")
    r10_bt_com_c = _row(r10_bt, population="High_eMAR_Strict_ge2017", boot_scope="Strict_Common_BaseECG", metric="cox_log_hr", arm_or_contrast="C")
    r10_bt_com_ca = _row(r10_bt, population="High_eMAR_Strict_ge2017", boot_scope="Strict_Common_BaseECG", metric="cox_log_hr", arm_or_contrast="C-A")
    r10_bt_uni_ca = _row(r10_bt, population="High_eMAR_Strict_ge2017", boot_scope="Union_All_BaseECG", metric="cox_log_hr", arm_or_contrast="C-A")
    r10_bt_fu_ca = _row(r10_bt, population="High_eMAR_Strict_ge2017", boot_scope="Union_BaseAndFuECG", metric="cox_log_hr", arm_or_contrast="C-A")
    r10_shift1h_pct = 100.0 * int(r10_ch_h["common_index_shift_gt1h_AC"]) / max(int(r10_ch_h["n_common_ABC"]), 1)
    r10_shift6h_pct = 100.0 * int(r10_ch_h["common_index_shift_gt6h_AC"]) / max(int(r10_ch_h["n_common_ABC"]), 1)

    # NR3-1, NR3-2, NR3-3 exact program-derived summaries
    nr3_1_hi = _row(nr3_1, stratum="High_eMAR_Strict_ge2017")
    nr3_1_pre = _row(nr3_1, stratum="Pre_eMAR_le2013")
    nr3_1_trn = _row(nr3_1, stratum="Transition_2014_2016")

    nr3_2_rx2 = _row(nr3_2_nw, mode="NWICU_rx2mar_Applied_Only_leExit")
    m4_ret_trn = nr3_2_m4[(nr3_2_m4["author_kept_by_anchor_rule"] == True) & (nr3_2_m4["era_bucket"] == "Transition_2014_2016")]
    m4_ret_trn_miss = int(m4_ret_trn["n_rx_pos_author_missed"].sum())
    m4_ret_trn_rx = int(m4_ret_trn["n_rx_ppi_fam"].sum())
    m4_ret_trn_pct = 100.0 * m4_ret_trn_miss / max(m4_ret_trn_rx, 1)
    m4_ret_pre = _row(nr3_2_m4, anchor_year_group="2011 - 2013", era_bucket="Pre_eMAR_le2013")
    m4_drop_hi = _row(nr3_2_m4, anchor_year_group="2008 - 2010", era_bucket="High_eMAR_Strict_ge2017")

    nr3_3_hi = _row(nr3_3_era, stratum="High_eMAR_Strict_ge2017")

    # Programmatically derived calibrated interpretations for ALL 10 studies (zero static empirical assertions!)
    # R7
    r7_full_ci = _ci_status(r7_bt_map["ci_lo"], r7_bt_map["ci_hi"], 0.0, r7_bt_map["n_boot_valid"])
    r7_si_ci = _ci_status(r7_bt_si_map["ci_lo"], r7_bt_si_map["ci_hi"], 0.0, r7_bt_si_map["n_boot_valid"])
    r7_full_est = float(r7_bt_map["estimate"]) if pd.notna(r7_bt_map["estimate"]) else np.nan
    r7_si_est = float(r7_bt_si_map["estimate"]) if pd.notna(r7_bt_si_map["estimate"]) else np.nan
    r7_si_disc = float(r7_au_si_a["first_ap_discordant_vs_C_pct"]) if pd.notna(r7_au_si_a["first_ap_discordant_vs_C_pct"]) else np.nan
    if r7_full_ci == "95% CI excludes 0" and r7_si_ci == "95% CI excludes 0" and abs(r7_full_est) >= 0.02 and abs(r7_si_est) >= 0.02:
        r7_interp_head = "Substantial retrospective sequence and evaluation sensitivity across both full cohort and strict inpatient subgroup"
    elif (
        not r7_full_ci.startswith("CI ") and not r7_si_ci.startswith("CI ")
        and np.isfinite(r7_full_est) and np.isfinite(r7_si_est)
        and abs(r7_full_est) < 0.005 and abs(r7_si_est) < 0.005
        and (not np.isfinite(r7_si_disc) or r7_si_disc < 1.0)
    ):
        r7_interp_head = "Minimal retrospective sequence and evaluation sensitivity across both full cohort and strict inpatient subgroup"
    else:
        r7_interp_head = "Mixed or indeterminate retrospective sequence and evaluation sensitivity"
    r7_interp = f"{r7_interp_head} (full dMAP@3={_fmt_num(r7_full_est, '+.4f')}, {r7_full_ci}; strict inpatient dMAP@3={_fmt_num(r7_si_est, '+.4f')}, {r7_si_ci})."

    # R9
    r9_ca_ci = _ci_status(r9_bt_de24_ca["ci_lo"], r9_bt_de24_ca["ci_hi"], 0.0, r9_bt_de24_ca["n_boot_valid"])
    r9_cb_ci = _ci_status(r9_bt_de24_cb["ci_lo"], r9_bt_de24_cb["ci_hi"], 0.0, r9_bt_de24_cb["n_boot_valid"])
    r9_pr_ci = _ci_status(r9_bt_de24_pr_ca["ci_lo"], r9_bt_de24_pr_ca["ci_hi"], 0.0, r9_bt_de24_pr_ca["n_boot_valid"])
    r9_ca_est = float(r9_bt_de24_ca["estimate"]) if pd.notna(r9_bt_de24_ca["estimate"]) else np.nan
    r9_cb_est = float(r9_bt_de24_cb["estimate"]) if pd.notna(r9_bt_de24_cb["estimate"]) else np.nan
    r9_pr_est = float(r9_bt_de24_pr_ca["estimate"]) if pd.notna(r9_bt_de24_pr_ca["estimate"]) else np.nan
    if r9_ca_ci == "95% CI excludes 0" and r9_cb_ci == "95% CI excludes 0":
        r9_interp_head = "Substantial bidirectional dose-derived endpoint sensitivity when either ICU pump or eMAR IV doses are omitted"
    elif (
        not r9_ca_ci.startswith("CI ") and not r9_cb_ci.startswith("CI ") and not r9_pr_ci.startswith("CI ")
        and np.isfinite(r9_ca_est) and np.isfinite(r9_cb_est) and np.isfinite(r9_pr_est)
        and max(abs(r9_ca_est), abs(r9_cb_est), abs(r9_pr_est)) < 0.5
        and r9_ca_ci != "95% CI excludes 0" and r9_cb_ci != "95% CI excludes 0" and r9_pr_ci != "95% CI excludes 0"
    ):
        r9_interp_head = "Minimal dose-derived endpoint sensitivity across ICU pump and eMAR arms"
    else:
        r9_interp_head = "Partial or indeterminate dose-derived endpoint sensitivity across ICU pump and eMAR arms"
    r9_interp = (
        f"{r9_interp_head} (DE24 C-A={_fmt_num(r9_ca_est, '+.2f')} {r9_hi_unit}, {r9_ca_ci}; "
        f"C-B={_fmt_num(r9_cb_est, '+.2f')} {r9_hi_unit}, {r9_cb_ci}; prorated C-A={_fmt_num(r9_pr_est, '+.2f')} {r9_hi_unit}, {r9_pr_ci})."
    )
    r9_armd_note = (
        "Arm D lacks calculable administered IV DE24 (n=0)"
        if int(r9_h_d["n_calc_de24"]) == 0
        else f"Arm D calcDE24 n={int(r9_h_d['n_calc_de24'])}"
    )

    # R2
    r2_auc_ci = _ci_status(r2_bt_auc["ci_lo"], r2_bt_auc["ci_hi"], 0.0, r2_bt_auc["n_boot_valid"])
    r2_wk_ci = _ci_status(r2_bt_wk36["ci_lo"], r2_bt_wk36["ci_hi"], 0.0, r2_bt_wk36["n_boot_valid"])
    r2_auc_est = float(r2_bt_auc["estimate"]) if pd.notna(r2_bt_auc["estimate"]) else np.nan
    r2_wk_est = float(r2_bt_wk36["estimate"]) if pd.notna(r2_bt_wk36["estimate"]) else np.nan
    r2_inelig_36 = float(r2_wk_10["C36_ineligible_share_pct"]) if pd.notna(r2_wk_10["C36_ineligible_share_pct"]) else np.nan
    if r2_auc_ci.startswith("CI ") or not np.isfinite(r2_auc_est):
        r2_disc_head = "Indeterminate aggregate discrimination"
    elif abs(r2_auc_est) < 0.01:
        r2_disc_head = "Stable aggregate discrimination"
    else:
        r2_disc_head = "Aggregate discrimination shift"
    if r2_wk_ci.startswith("CI ") or not np.isfinite(r2_wk_est):
        r2_wk_head = "indeterminate operational worklist shift"
    elif abs(r2_wk_est) < 0.5 and np.isfinite(r2_inelig_36) and r2_inelig_36 < 1.0:
        r2_wk_head = "minimal operational worklist eligibility disagreement"
    else:
        r2_wk_head = "operational worklist eligibility disagreement"
    r2_interp = (
        f"{r2_disc_head} (common dAUROC={_fmt_num(r2_auc_est, '+.4f')}, {r2_auc_ci}) paired with "
        f"{r2_wk_head} (Top-10% shift={_fmt_num(r2_wk_est, '+.2f', ' pp')}, {r2_wk_ci}; C36 inelig={_fmt_num(r2_inelig_36, '.2f', '%')})."
    )

    # R4
    r4_dm_ci_lbl = _ci_status(r4_dm_ba["ci_lo_pct_pts"], r4_dm_ba["ci_hi_pct_pts"], 0.0, r4_dm_ba["n_boot_valid"])
    r4_rf_ci_lbl = _ci_status(r4_rf_ba["ci_lo_pct_pts"], r4_rf_ba["ci_hi_pct_pts"], 0.0, r4_rf_ba["n_boot_valid"])
    r4_interp = (
        f"Unadjusted DM(B-A)={_fmt_num(r4_dm_ba['ate_pct_pts'], '+.2f', ' pp')} ({r4_dm_ci_lbl}); "
        f"adjusted AIPW-RF(B-A)={_fmt_num(r4_rf_ba['ate_pct_pts'], '+.2f', ' pp')} ({r4_rf_ci_lbl})."
    )

    # R10
    r10_net_pct = float(r10_ch_h["net_cohort_expansion_C_over_A_pct"]) if pd.notna(r10_ch_h["net_cohort_expansion_C_over_A_pct"]) else np.nan
    r10_coh_dir = (
        "cohort size change unavailable" if not np.isfinite(r10_net_pct)
        else ("cohort expansion" if r10_net_pct > 0 else ("cohort contraction" if r10_net_pct < 0 else "zero net cohort size change"))
    )
    r10_ci_lbl = _ci_status(r10_bt_com_ca["ci_lo"], r10_bt_com_ca["ci_hi"], 0.0, r10_bt_com_ca["n_boot_valid"])
    r10_shift_phrase = (
        "no index-time shifts >1h (0.0%)"
        if r10_shift1h_pct == 0.0
        else f"index-time shifting ({r10_shift1h_pct:.1f}% >1h)"
    )
    r10_interp = (
        f"Upstream {r10_coh_dir} ({_fmt_num(r10_net_pct, '+.2f', '%')}) and {r10_shift_phrase} "
        f"with strict-common log-HR contrast {_fmt_num(r10_bt_com_ca['estimate'], '+.4f')} ({r10_ci_lbl})."
    )

    # R6
    r6_hr_ci_lbl = _ci_status(r6_bt_hr["ci_lo"], r6_bt_hr["ci_hi"], 0.0, r6_bt_hr["n_boot_valid"])
    r6_ci_w = (
        float(r6_bt_hr["ci_hi"]) - float(r6_bt_hr["ci_lo"])
        if (not r6_hr_ci_lbl.startswith("CI "))
        else np.nan
    )
    r6_under_head = (
        "No Arm C-positive exposure under-ascertainment by A'"
        if r6_miss_pct == 0.0
        else "Arm C-positive exposure under-ascertainment by A'"
    )
    r6_interp = (
        f"{r6_under_head} ({r6_miss_pct:.1f}% on <3.0 g/dL) with downstream 28d log-HR contrast "
        f"{_fmt_num(r6_bt_hr['estimate'], '+.4f')} ({r6_hr_ci_lbl}; CI width {_fmt_num(r6_ci_w, '.4f')})."
    )

    # R5
    r5_hr_ci_lbl = _ci_status(r5_bt_hr["ci_lo"], r5_bt_hr["ci_hi"], 0.0, r5_bt_hr["n_boot_valid"])
    r5_hr_est = float(r5_bt_hr["estimate"]) if pd.notna(r5_bt_hr["estimate"]) else np.nan
    r5_lm_diff = float(r5_lm_c["cox_hr"]) - float(r5_lm_a["cox_hr"])
    if r5_hr_ci_lbl.startswith("CI ") or not np.isfinite(r5_hr_est):
        r5_interp_head = "Indeterminate exposure-source sensitivity"
    elif r5_hr_ci_lbl == "95% CI spans 0" and abs(r5_hr_est) < 0.10 and r5_sym_churn_pct < 10.0:
        r5_interp_head = "Low exposure-source sensitivity"
    else:
        r5_interp_head = "Elevated exposure-source sensitivity"
    r5_interp = (
        f"{r5_interp_head} for scheduled oral maintenance antiplatelets under reconstructed cohort definitions "
        f"(symmetric churn {r5_sym_churn_pct:.2f}%, C-A log-HR {_fmt_num(r5_hr_est, '+.4f')}, {r5_hr_ci_lbl})."
    )

    # NR3-1
    nr31_gap = float(nr3_1_v22["nonascertainment_share_of_rx_pct"]) if pd.notna(nr3_1_v22["nonascertainment_share_of_rx_pct"]) else np.nan
    nr31_mag = (
        "Indeterminate" if not np.isfinite(nr31_gap)
        else ("No" if nr31_gap == 0.0 else ("Minimal" if nr31_gap < 5.0 else ("Moderate" if nr31_gap < 20.0 else "Substantial")))
    )
    nr31_interp = (
        f"{nr31_mag} historical coverage gap when querying eMAR across v2.2-approx years without an admission-era guard "
        f"(v2.2-approx {_fmt_num(nr31_gap, '.2f', '%')}; <=2013 {nr3_1_pre['nonascertainment_share_of_rx_pct']:.2f}%, 2014-2016 {nr3_1_trn['nonascertainment_share_of_rx_pct']:.2f}%)."
    )

    # NR3-2 (Upgraded to Full Verbatim Dual-DB Downstream Replication + Upstream Forensics)
    nw_t0_c = int(nr3_2_auth["n_t0_only_confirmed"])
    nw_ap_c = int(nr3_2_auth["n_ev_ap_from_confirmed_hosp_exit"])
    nw_disc_c = int(nr3_2_auth["common_ap_discordant_confirmed_only"])
    nw_any_disc = (nw_t0_c > 0 or nw_ap_c > 0 or nw_disc_c > 0)
    nw_interp_part = (
        f"Direct evidence of NWICU Confirmed-slot status misclassification ({nw_t0_c} t0 Confirmed-only, {nw_ap_c} hosp-exit AP Confirmed, {nw_disc_c} discordant AP outcomes)"
        if nw_any_disc
        else "No NWICU Confirmed-slot status discrepancies observed (0 t0 Confirmed-only, 0 hosp-exit AP Confirmed, 0 discordant AP outcomes)"
    )
    m4_any_mis = (m4_ret_trn_miss > 0 or int(m4_ret_pre["n_rx_pos_author_missed"]) > 0 or int(m4_drop_hi["n_adult_first_icu"]) > 0)
    m4_interp_part = (
        f"MIMIC-IV patient-level anchor-year filtering mismatch ({int(m4_drop_hi['n_adult_first_icu']):,d} >=2017 stays dropped, {m4_ret_trn_miss:,d} retained transition Rx misses)"
        if m4_any_mis
        else "no MIMIC-IV patient-level anchor-year filtering mismatch observed"
    )
    nr32_m4_ci = _ci_status(nr3_2_bt_ca["ci_lo"], nr3_2_bt_ca["ci_hi"], 0.0, nr3_2_bt_ca["n_boot_valid"])
    nr32_nw_icu_ci = _ci_status(nr3_2_nw_bt_icu["ci_lo"], nr3_2_nw_bt_icu["ci_hi"], 0.0, nr3_2_nw_bt_icu["n_boot_valid"])
    nr32_nw_hosp_ci = _ci_status(nr3_2_nw_bt_hosp["ci_lo"], nr3_2_nw_bt_hosp["ci_hi"], 0.0, nr3_2_nw_bt_hosp["n_boot_valid"])
    nr32_m4_est = float(nr3_2_bt_ca["estimate"]) if pd.notna(nr3_2_bt_ca["estimate"]) else np.nan
    nr32_nw_icu_est = float(nr3_2_nw_bt_icu["estimate"]) if pd.notna(nr3_2_nw_bt_icu["estimate"]) else np.nan
    nr32_nw_hosp_est = float(nr3_2_nw_bt_hosp["estimate"]) if pd.notna(nr3_2_nw_bt_hosp["estimate"]) else np.nan

    def _dir_relation(a, b) -> str:
        if pd.isna(a) or pd.isna(b):
            return "unknown"
        fa, fb = float(a), float(b)
        if not (np.isfinite(fa) and np.isfinite(fb)):
            return "unknown"
        if (fa > 0 and fb > 0) or (fa < 0 and fb < 0) or (fa == 0 and fb == 0):
            return "same"
        if (fa > 0 and fb < 0) or (fa < 0 and fb > 0):
            return "opposite"
        if fb == 0 and fa != 0:
            return "to_zero"
        return "from_zero"

    # Derive direction strictly from full-precision paired arm estimates (never 3-decimal rounded display cells!)
    nr32_dir_rels = [
        _dir_relation(nr3_2_bt_a_rd["estimate"], nr3_2_bt_c_rd["estimate"]),
        _dir_relation(nr3_2_nw_bt_a_icu["estimate"], nr3_2_nw_bt_c_icu["estimate"]),
        _dir_relation(nr3_2_nw_bt_a_hosp["estimate"], nr3_2_nw_bt_c_hosp["estimate"]),
    ]

    if (
        nr32_m4_ci.startswith("CI ") or nr32_nw_icu_ci.startswith("CI ") or nr32_nw_hosp_ci.startswith("CI ")
        or not (np.isfinite(nr32_m4_est) and np.isfinite(nr32_nw_icu_est) and np.isfinite(nr32_nw_hosp_est))
        or ("unknown" in nr32_dir_rels)
    ):
        nr32_ds_head = "Indeterminate downstream adjusted OW-CIF sensitivity"
    elif nr32_m4_ci == "95% CI excludes 0" or nr32_nw_icu_ci == "95% CI excludes 0" or nr32_nw_hosp_ci == "95% CI excludes 0":
        nr32_ds_head = "Downstream adjusted OW-CIF shift detected"
    elif abs(nr32_m4_est) < 1.0 and abs(nr32_nw_icu_est) < 1.0 and abs(nr32_nw_hosp_est) < 1.0 and all(r == "same" for r in nr32_dir_rels):
        nr32_ds_head = "Adjusted primary OW-CIF estimates remain directionally stable across both databases"
    elif abs(nr32_m4_est) < 1.0 and abs(nr32_nw_icu_est) < 1.0 and abs(nr32_nw_hosp_est) < 1.0 and ("opposite" in nr32_dir_rels):
        nr32_ds_head = "Adjusted primary OW-CIF contrasts remain small with 95% CIs spanning 0 (with a near-null sign reversal on at least one endpoint)"
    elif abs(nr32_m4_est) < 1.0 and abs(nr32_nw_icu_est) < 1.0 and abs(nr32_nw_hosp_est) < 1.0 and ("to_zero" in nr32_dir_rels) and ("from_zero" in nr32_dir_rels):
        nr32_ds_head = "Adjusted primary OW-CIF contrasts remain small with 95% CIs spanning 0 (with endpoints transitioning to and from exact zero without reversing sign)"
    elif abs(nr32_m4_est) < 1.0 and abs(nr32_nw_icu_est) < 1.0 and abs(nr32_nw_hosp_est) < 1.0 and ("to_zero" in nr32_dir_rels):
        nr32_ds_head = "Adjusted primary OW-CIF contrasts remain small with 95% CIs spanning 0 (with at least one endpoint reaching exact zero without reversing sign)"
    elif abs(nr32_m4_est) < 1.0 and abs(nr32_nw_icu_est) < 1.0 and abs(nr32_nw_hosp_est) < 1.0:
        nr32_ds_head = "Adjusted primary OW-CIF contrasts remain small with 95% CIs spanning 0 (with at least one endpoint departing exact zero without reversing sign)"
    else:
        nr32_ds_head = "Moderate adjusted OW-CIF point shift with 95% CIs spanning 0"
    nr32_neg_a = float(nr3_2_m4_a["negctl_hypo_or_7d"]) if pd.notna(nr3_2_m4_a["negctl_hypo_or_7d"]) else np.nan
    nr32_neg_c = float(nr3_2_m4_c["negctl_hypo_or_7d"]) if pd.notna(nr3_2_m4_c["negctl_hypo_or_7d"]) else np.nan
    if np.isfinite(nr32_neg_a) and np.isfinite(nr32_neg_c):
        _da, _dc = abs(nr32_neg_a - 1.0), abs(nr32_neg_c - 1.0)
        if _da >= 0.10 and _dc < _da - 0.05:
            nr32_neg_phrase = f"MIMIC-IV negative-control hypoglycemia OR moved closer to null ({nr32_neg_a:.4f} -> {nr32_neg_c:.4f}) after admission-era guarding"
        elif _dc > _da + 0.05:
            nr32_neg_phrase = f"MIMIC-IV negative-control hypoglycemia OR moved further from null ({nr32_neg_a:.4f} -> {nr32_neg_c:.4f})"
        else:
            nr32_neg_phrase = f"MIMIC-IV negative-control hypoglycemia OR shifted modestly ({nr32_neg_a:.4f} -> {nr32_neg_c:.4f})"
    else:
        nr32_neg_phrase = f"MIMIC-IV negative-control hypoglycemia OR unavailable ({_fmt_num(nr32_neg_a, '.4f')} -> {_fmt_num(nr32_neg_c, '.4f')})"
    nr32_interp = (
        f"{nw_interp_part}; {m4_interp_part}. {nr32_ds_head} "
        f"(MIMIC-IV C-A OW RD={_fmt_num(nr32_m4_est, '+.2f', ' pp')}, {nr32_m4_ci}; "
        f"NWICU ICU C-A={_fmt_num(nr32_nw_icu_est, '+.2f', ' pp')}, {nr32_nw_icu_ci}; "
        f"NWICU Hosp C-A={_fmt_num(nr32_nw_hosp_est, '+.2f', ' pp')}, {nr32_nw_hosp_ci}); {nr32_neg_phrase}."
    )

    # NR3-3
    nr33_hc_gap = float(nr3_3_v22["hc_nonascertainment_pct"]) if pd.notna(nr3_3_v22["hc_nonascertainment_pct"]) else np.nan
    nr33_abx_gap = float(nr3_3_v22["abx_nonascertainment_pct"]) if pd.notna(nr3_3_v22["abx_nonascertainment_pct"]) else np.nan
    nr33_max_gap = max(nr33_hc_gap, nr33_abx_gap) if (np.isfinite(nr33_hc_gap) and np.isfinite(nr33_abx_gap)) else np.nan
    nr33_mag = (
        "Indeterminate" if not np.isfinite(nr33_max_gap)
        else ("No" if nr33_max_gap == 0.0 else ("Minimal" if nr33_max_gap < 5.0 else ("Moderate" if nr33_max_gap < 20.0 else "Substantial")))
    )
    alb_leak_txt = (
        "zero"
        if (int(nr3_3_alb["leaked_non_given_rows"]) == 0 and float(nr3_3_alb["leaked_non_given_pct"]) == 0.0)
        else f"{nr3_3_alb['leaked_non_given_pct']:.2f}%"
    )
    nr33_interp = (
        f"{nr33_mag} historical eMAR coverage gap across v2.2-approx years (HC {_fmt_num(nr33_hc_gap, '.2f', '%')}, ABX {_fmt_num(nr33_abx_gap, '.2f', '%')}); "
        f"row-level blacklist leakage under author-faithful R filters is {alb_leak_txt} on albuminemar and {nr3_3_abx['leaked_non_given_pct']:.2f}% on qadabx."
    )

    # Dynamic R7 pooled-vs-paired alignment, R10 CI width/consequence caveat, and NR3-2 caveat (zero contradictions!)
    r7_pooled_diff = (
        float(r7_m_ac["pooled_author_map3_gt05"]) - float(r7_m_a["pooled_author_map3_gt05"])
        if (pd.notna(r7_m_ac["pooled_author_map3_gt05"]) and pd.notna(r7_m_a["pooled_author_map3_gt05"]))
        else np.nan
    )
    if np.isfinite(r7_pooled_diff) and np.isfinite(r7_full_est) and abs(r7_pooled_diff - r7_full_est) <= 0.0005:
        r7_caveat = f"Author feature matrix includes future LOS/inter-visit intervals; pooled visit-mean difference ({r7_pooled_diff:+.4f}) matches paired contrast ({r7_full_est:+.4f}) while fold-averages are unweighted across 5 folds."
    else:
        r7_caveat = f"Author feature matrix includes future LOS/inter-visit intervals; pooled visit-mean difference ({_fmt_num(r7_pooled_diff, '+.4f')}) differs from paired contrast ({_fmt_num(r7_full_est, '+.4f')}); fold-averages are unweighted across 5 folds."

    r10_valid_bounds = []
    for _r in (r10_bt_com_ca, r10_bt_uni_ca, r10_bt_fu_ca):
        if not _ci_status(_r["ci_lo"], _r["ci_hi"], 0.0, _r["n_boot_valid"]).startswith("CI "):
            r10_valid_bounds.append((float(_r["ci_lo"]), float(_r["ci_hi"])))
    if not r10_valid_bounds:
        r10_ci_caveat = "Paired bootstrap 95% CIs are unavailable"
    else:
        r10_max_bound = max(max(abs(lo), abs(hi)) for lo, hi in r10_valid_bounds)
        if r10_max_bound >= 0.10:
            r10_ci_caveat = f"Paired bootstrap 95% CIs span up to |log-HR|={r10_max_bound:.4f} (compatible with >=10% relative HR shifts)"
        else:
            r10_ci_caveat = f"Paired bootstrap 95% CIs are narrow (max |log-HR|={r10_max_bound:.4f}, within +/-10% relative HR)"

    nr32_crude_c = float(nr3_2_m4_c["crude_rd_7d_pp"]) if pd.notna(nr3_2_m4_c["crude_rd_7d_pp"]) else np.nan
    nr32_crude_d = float(nr3_2_m4_d["crude_rd_7d_pp"]) if pd.notna(nr3_2_m4_d["crude_rd_7d_pp"]) else np.nan
    nr32_ow_c = float(nr3_2_m4_c["ow_rd_7d_pp"]) if pd.notna(nr3_2_m4_c["ow_rd_7d_pp"]) else np.nan
    nr32_ow_d = float(nr3_2_m4_d["ow_rd_7d_pp"]) if pd.notna(nr3_2_m4_d["ow_rd_7d_pp"]) else np.nan
    if np.isfinite(nr32_crude_c) and np.isfinite(nr32_crude_d) and np.isfinite(nr32_ow_c) and np.isfinite(nr32_ow_d):
        _cg, _og = abs(nr32_crude_c - nr32_crude_d), abs(nr32_ow_c - nr32_ow_d)
        _same_sign_cd = (nr32_crude_c * nr32_crude_d > 0) or (nr32_crude_d == 0.0 and nr32_crude_c != 0.0)
        _toward_null = _same_sign_cd and (abs(nr32_crude_d) <= 0.70 * abs(nr32_crude_c)) and ((abs(nr32_crude_c) - abs(nr32_crude_d)) >= 1.5)
        if _toward_null and _og <= 0.5 * _cg:
            nr32_armd_phrase = f"on order-only Arm D, crude 7d RD attenuates toward null ({nr32_crude_c:+.2f} vs {nr32_crude_d:+.2f} pp) whereas overlap weighting absorbs most of the gap ({nr32_ow_c:+.2f} vs {nr32_ow_d:+.2f} pp)"
        elif nr32_crude_c * nr32_crude_d < 0:
            nr32_armd_phrase = f"on order-only Arm D, crude 7d RD reverses sign ({nr32_crude_c:+.2f} vs {nr32_crude_d:+.2f} pp; OW RD {nr32_ow_c:+.2f} vs {nr32_ow_d:+.2f} pp)"
        elif _same_sign_cd and (abs(nr32_crude_d) - abs(nr32_crude_c)) >= 1.5:
            nr32_armd_phrase = f"on order-only Arm D, crude 7d RD increases in magnitude ({nr32_crude_c:+.2f} vs {nr32_crude_d:+.2f} pp; OW RD {nr32_ow_c:+.2f} vs {nr32_ow_d:+.2f} pp)"
        else:
            nr32_armd_phrase = f"order-only Arm D gives crude 7d RD={nr32_crude_d:+.2f} pp (vs C={nr32_crude_c:+.2f} pp) and OW RD={nr32_ow_d:+.2f} pp (vs C={nr32_ow_c:+.2f} pp)"
    else:
        nr32_armd_phrase = f"order-only Arm D comparison unavailable (crude={_fmt_num(nr32_crude_d, '+.2f', ' pp')}, OW={_fmt_num(nr32_ow_d, '+.2f', ' pp')})"

    nr32_strict_phrase = (
        f"targeted temporal-safeguard sensitivity ({int(nr3_2_m4_cstr['n_t0_after_exit'])} post-exit t0 vs {int(nr3_2_m4_a['n_t0_after_exit'])} in author A, "
        f"[t0-24h, t0] PPI inf, as-of route, endtime<=t0 SOFA; retains inherited discharge-note home-med exclusion [{int(nr3_2_tq['m4_dischnote_home_med_excl_n']):,d} stays], "
        f"principal current-adm GI-bleed ICD, and charttime<=t0 labs [{int(nr3_2_tq['m4_scr_storetime_gt_t0_n']):,d} scr storetime>t0]) "
        f"yields C_strict-C={_fmt_num(nr3_2_bt_cstr_c['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_cstr_c['ci_lo'], nr3_2_bt_cstr_c['ci_hi'], '+.2f', nr3_2_bt_cstr_c['n_boot_valid'])} "
        f"and NWICU prior-adm comorbidity/psych sensitivity ({int(nr3_2_nw_cstr['n_curr_adm_dx_used'])} vs {int(nr3_2_nw_a['n_curr_adm_dx_used'])} current-adm comorbidity-dx stays; "
        f"retains principal current-adm GI-bleed exclusion [{int(nr3_2_tq['nw_curr_adm_gib_excl_n']):,d} stays]) yields "
        f"ICU={_fmt_num(nr3_2_nw_bt_str_icu['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_nw_bt_str_icu['ci_lo'], nr3_2_nw_bt_str_icu['ci_hi'], '+.2f', nr3_2_nw_bt_str_icu['n_boot_valid'])}, "
        f"Hosp={_fmt_num(nr3_2_nw_bt_str_hosp['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_nw_bt_str_hosp['ci_lo'], nr3_2_nw_bt_str_hosp['ci_hi'], '+.2f', nr3_2_nw_bt_str_hosp['n_boot_valid'])}"
    )

    if nw_any_disc and m4_any_mis:
        nr32_caveat = f"Author-faithful and targeted temporal-safeguard overlap-weighted models completed on both databases (NWICU uses 7d first antipsychotic proxy lacking CAM-ICU); {nr32_armd_phrase}; {nr32_strict_phrase}; upstream audit identifies NWICU status-semantic and MIMIC-IV era-filtering discrepancies."
    elif nw_any_disc:
        nr32_caveat = f"Author-faithful and targeted temporal-safeguard overlap-weighted models completed on both databases (NWICU uses 7d first antipsychotic proxy lacking CAM-ICU); {nr32_armd_phrase}; {nr32_strict_phrase}; upstream audit identifies NWICU status-semantic discrepancies without MIMIC-IV era-filtering mismatch."
    elif m4_any_mis:
        nr32_caveat = f"Author-faithful and targeted temporal-safeguard overlap-weighted models completed on both databases (NWICU uses 7d first antipsychotic proxy lacking CAM-ICU); {nr32_armd_phrase}; {nr32_strict_phrase}; upstream audit identifies MIMIC-IV era-filtering mismatch without NWICU status-semantic discrepancies."
    else:
        nr32_caveat = f"Author-faithful and targeted temporal-safeguard overlap-weighted models completed on both databases; {nr32_armd_phrase}; {nr32_strict_phrase}; no NWICU status-semantic or MIMIC-IV era-filtering discrepancies were observed under the current audit inputs."

    scorecard_rows = [
        {
            "study_id": "R7", "pmcid": "PMC12777454", "journal_year": "BMC Psychiatry 2025",
            "task_domain": "Dual-DB Antipsychotic Recommender (CF K=7)",
            "reproduction_tier": "Direct Executable (verbatim K=7 CF & NWICU audit)",
            "author_source_table": "hosp.prescriptions (MIMIC-IV) + raw Rx/eMAR (NWICU)",
            "rx2mar_reconciliation_scope": "rx2mar-informed (DrugOntologyV2 + classify_clinical_role + custom AP sequence builder)",
            "source_csv_arms": "R7_PMC12777454_mimic4_cf_eval.csv",
            "source_csv_contrast": "R7_PMC12777454_paired_bootstrap.csv",
            "row_key_contrast": "AuthorMAP3_A_on_C_minus_A_internal",
            "population": "MIMIC-IV_High_eMAR_Strict_ge2017",
            "analysis_scope": f"Common High-eMAR visits (N={int(r7_au_a['n_visits']):,d}) & Strict Non-Obs Inpatient subgroup (N={int(r7_au_si_a['n_visits']):,d})",
            "eligible_n": int(r7_au_a["n_visits"]),
            "eligible_unit": "high_emar_visits",
            "endpoint_observable_n": int(r7_m_a["n_scored_nonzero_Y"]),
            "endpoint_unit": "scored_nonzero_Y_visits",
            "metric_name": "Pooled Author MAP@3 (>0.5) [A_on_C vs A_internal]",
            "metric_unit": "MAP@3",
            "arm_A_est": f"Pooled A_int={r7_m_a['pooled_author_map3_gt05']:.4f} (fold-avg={r7_m_a['author_map3_gt05_mean']:.4f}); StrictInpat pooled A_int={r7_si_a['pooled_author_map3_gt05']:.4f}",
            "arm_B_est": f"Pooled B_int={r7_m_b['pooled_author_map3_gt05']:.4f} (fold-avg={r7_m_b['author_map3_gt05_mean']:.4f})",
            "arm_C_est": f"Pooled A_on_C={r7_m_ac['pooled_author_map3_gt05']:.4f} (fold-avg={r7_m_ac['author_map3_gt05_mean']:.4f}); StrictInpat pooled A_on_C={r7_si_ac['pooled_author_map3_gt05']:.4f}",
            "paired_contrast_name": "AuthorMAP3_A_on_C_minus_A_internal",
            "paired_contrast_est": _safe_round(r7_bt_map["estimate"], 4),
            "paired_contrast_ci_lo": _safe_round(r7_bt_map["ci_lo"], 4) if int(r7_bt_map["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(r7_bt_map["ci_hi"], 4) if int(r7_bt_map["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": f"Fixed-CV subject-cluster bootstrap (B={int(r7_bt_map['n_boot_req']):,d})",
            "n_boot_valid": int(r7_bt_map["n_boot_valid"]),
            "n_boot_req": int(r7_bt_map["n_boot_req"]),
            "exposure_discordance_summary": (
                f"Direct visit exposure: EU/Direct Obs {r7_ct_eu['zero_rx_rows_pct']:.1f}% zero Rx vs {r7_ct_eu['C_rx2mar_ap_pct']:.1f}% C "
                f"(overall {r7_ct_all['zero_rx_rows_pct']:.1f}% zero Rx vs {r7_ct_all['C_rx2mar_ap_pct']:.1f}% C); "
                f"cross-visit sequence any-AP: {r7_au_a['pct_any_ap']:.1f}% (A') vs {r7_au_c['pct_any_ap']:.1f}% (C); "
                f"Strict Inpatient 1st-AP discordant={r7_au_si_a['first_ap_discordant_vs_C_pct']:.1f}% (StrictInpat dMAP@3={_fmt_num(r7_bt_si_map['estimate'], '+.4f')} {_fmt_ci(r7_bt_si_map['ci_lo'], r7_bt_si_map['ci_hi'], '+.4f', r7_bt_si_map['n_boot_valid'])}, dStdMAP@3={_fmt_num(r7_bt_si_smap['estimate'], '+.4f')}); "
                f"NWICU ({int(r7_nw_a['n_unique_patients'])} pat/{int(r7_nw_a['n_visits'])} vis) 1st-AP discordant={r7_nw_a['first_ap_discordant_vs_C_pct']:.1f}%"
            ),
            "calibrated_interpretation": r7_interp,
            "key_caveat": r7_caveat,
        },
        {
            "study_id": "R9", "pmcid": "PMC13445343", "journal_year": "Am Heart J Plus 2026",
            "task_domain": "Clinical Score & Dose-Response Validation (BAN-ADHF)",
            "reproduction_tier": "Direct Executable (verbatim SQL Steps 1-6 + BAN-ADHF score)",
            "author_source_table": "icu.inputevents ONLY (IV loop diuretics)",
            "rx2mar_reconciliation_scope": "rx2mar-informed (DrugOntologyV2 + classify_clinical_role + resolve_route_category + same-ingredient 15m dedup)",
            "source_csv_arms": "R9_PMC13445343_ban_adhf_results.csv",
            "source_csv_contrast": "R9_PMC13445343_paired_bootstrap.csv",
            "row_key_contrast": "High_eMAR_Strict_ge2017|Strict_Common_CalcDE24|Delta_MedDE24_C_minus_A_ml_per_mg",
            "population": "High_eMAR_Strict_ge2017",
            "analysis_scope": f"Full rebuild (A'={int(r9_h_a['n_adm_final'])}, B={int(r9_h_b['n_adm_final'])}, C={int(r9_h_c['n_adm_final'])} adm) & Strict Common Calculable-Endpoint Paired Bootstrap (DE24 N={int(r9_bt_de24_ca['n_common_adm'])}; DE72 N={int(r9_bt_de72_cb['n_common_adm'])})",
            "eligible_n": int(r9_h_c["n_adm_final"]),
            "eligible_unit": "armC_final_admissions",
            "endpoint_observable_n": int(r9_bt_de24_ca["n_common_adm"]),
            "endpoint_unit": "strict_common_calc_de24_admissions",
            "metric_name": f"24h & 72h Diuretic Efficiency ({r9_hi_unit}) & BAN-ADHF Correlation/Q1 AUROC",
            "metric_unit": r9_hi_unit,
            "arm_A_est": f"DE24={r9_h_a['median_de24_ml_per_mg']:.2f} (n={int(r9_h_a['n_calc_de24'])}), DE72={r9_h_a['median_de72_ml_per_mg']:.2f} (n={int(r9_h_a['n_calc_de72'])}), rho24={r9_h_a['spearman_rho_de24']:.4f}, Q1_AUC72={r9_h_a['auroc_q1_de72']:.4f}",
            "arm_B_est": f"DE24={r9_h_b['median_de24_ml_per_mg']:.2f} (n={int(r9_h_b['n_calc_de24'])}), DE72={r9_h_b['median_de72_ml_per_mg']:.2f} (n={int(r9_h_b['n_calc_de72'])}), rho24={r9_h_b['spearman_rho_de24']:.4f}, Q1_AUC72={r9_h_b['auroc_q1_de72']:.4f}",
            "arm_C_est": f"DE24={r9_h_c['median_de24_ml_per_mg']:.2f} (n={int(r9_h_c['n_calc_de24'])}), DE72={r9_h_c['median_de72_ml_per_mg']:.2f} (n={int(r9_h_c['n_calc_de72'])}), rho24={r9_h_c['spearman_rho_de24']:.4f}, Q1_AUC72={r9_h_c['auroc_q1_de72']:.4f}",
            "paired_contrast_name": f"Delta_MedDE24_C_minus_A ({r9_hi_unit}, Common DE24)",
            "paired_contrast_est": _safe_round(r9_bt_de24_ca["estimate"], 4),
            "paired_contrast_ci_lo": _safe_round(r9_bt_de24_ca["ci_lo"], 4) if int(r9_bt_de24_ca["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(r9_bt_de24_ca["ci_hi"], 4) if int(r9_bt_de24_ca["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": f"Full-recompute subject-cluster bootstrap on strict 3-arm common calculable endpoint (B={int(r9_bt_de24_ca['n_boot_req']):,d})",
            "n_boot_valid": int(r9_bt_de24_ca["n_boot_valid"]),
            "n_boot_req": int(r9_bt_de24_ca["n_boot_req"]),
            "exposure_discordance_summary": (
                f"First-ICU-stay reclassification (pop={r9_ac_01['population_scope']}): A' misses {int(r9_ac_01['n_adm'])} eMAR-only stays ({r9_ac_01['dr_pct']:.1f}% DR vs {r9_ac_11['dr_pct']:.1f}%); "
                f"B misses {int(r9_ab_10['n_adm'])} ICU-pump stays (A vs B kappa={r9_ab_01['cohen_kappa']:.4f}); "
                f"Common DE24 C-B={_fmt_num(r9_bt_de24_cb['estimate'], '+.2f')} {r9_hi_unit} {_fmt_ci(r9_bt_de24_cb['ci_lo'], r9_bt_de24_cb['ci_hi'], '+.2f', r9_bt_de24_cb['n_boot_valid'])}, "
                f"dRho24(C-B)={_fmt_num(r9_bt_rho24_cb['estimate'], '+.4f')} {_fmt_ci(r9_bt_rho24_cb['ci_lo'], r9_bt_rho24_cb['ci_hi'], '+.4f', r9_bt_rho24_cb['n_boot_valid'])}; "
                f"Boundary-prorated sensitivity: DE24 C-A={_fmt_num(r9_bt_de24_pr_ca['estimate'], '+.2f')} {_fmt_ci(r9_bt_de24_pr_ca['ci_lo'], r9_bt_de24_pr_ca['ci_hi'], '+.2f', r9_bt_de24_pr_ca['n_boot_valid'])}, "
                f"dQ1AUC72(C-B)={_fmt_num(r9_bt_auc72_pr['estimate'], '+.4f')} {_fmt_ci(r9_bt_auc72_pr['ci_lo'], r9_bt_auc72_pr['ci_hi'], '+.4f', r9_bt_auc72_pr['n_boot_valid'])}"
            ),
            "calibrated_interpretation": r9_interp,
            "key_caveat": f"Reclassification cells use {r9_ac_01['population_scope']} whereas full rebuild filters eligible stays prior to first-stay deduplication; {r9_armd_note}.",
        },
        {
            "study_id": "R2", "pmcid": "PMC13635169", "journal_year": "Nat Commun 2026",
            "task_domain": "ML Clinical Decision Support (IV-to-Oral Stewardship)",
            "reproduction_tier": "Direct Cohort Replay + Tabular GBDT Baseline",
            "author_source_table": "hosp.prescriptions (route='IV', 36h active window)",
            "rx2mar_reconciliation_scope": "rx2mar-informed (DrugOntologyV2 + classify_clinical_role + study-specific IV antibiotic inference)",
            "source_csv_arms": "R2_PMC13635169_ivos_results.csv",
            "source_csv_contrast": "R2_PMC13635169_ivos_paired_bootstrap.csv",
            "row_key_contrast": "Author_Temporal_Split_ge2019_Test|Worklist_Discordance_ArmA_Queue|Top10_Joint36_minus_Apparent_pp",
            "population": "Author_Temporal_Split_ge2019_Test",
            "analysis_scope": f"Top-10% Arm-A Worklist Audit (N={int(r2_wk_10['n_ranked_days']):,d} ranked days) & Analysis_B_Common_Test (AUROC, N={int(r2_com_a['n_test_days']):,d} days)",
            "eligible_n": int(r2_s1_a["n_test_days"]),
            "eligible_unit": "temporal_test_patient_days",
            "endpoint_observable_n": int(r2_wk_10["n_ranked_days"]),
            "endpoint_unit": "top10_ranked_worklist_days",
            "metric_name": "Top-10% Worklist Joint36-Apparent Shift (pp) & Common-Test AUROC",
            "metric_unit": "percentage points (pp) / AUROC",
            "arm_A_est": f"Common AUROC={r2_com_a['auroc']:.4f}; Top10% apparent={r2_wk_10['apparent_readiness_pct']:.2f}%",
            "arm_B_est": f"Common AUROC={r2_com_b['auroc']:.4f}; Top10% B36 inelig={r2_wk_10['B36_ineligible_share_pct']:.2f}% (B48={r2_wk_10['B48_ineligible_share_pct']:.2f}%)",
            "arm_C_est": f"Common AUROC={r2_com_c['auroc']:.4f}; Top10% joint36={r2_wk_10['joint_readiness_and_C36_pct']:.2f}% (C36 inelig={r2_wk_10['C36_ineligible_share_pct']:.2f}%, C48={r2_wk_10['C48_ineligible_share_pct']:.2f}%)",
            "paired_contrast_name": "Top10_Joint36_minus_Apparent_pp",
            "paired_contrast_est": _safe_round(r2_bt_wk36["estimate"], 4),
            "paired_contrast_ci_lo": _safe_round(r2_bt_wk36["ci_lo"], 4) if int(r2_bt_wk36["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(r2_bt_wk36["ci_hi"], 4) if int(r2_bt_wk36["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": f"Fixed-prediction subject-cluster bootstrap (B={int(r2_bt_wk36['n_boot_req']):,d})",
            "n_boot_valid": int(r2_bt_wk36["n_boot_valid"]),
            "n_boot_req": int(r2_bt_wk36["n_boot_req"]),
            "exposure_discordance_summary": (
                f"High-eMAR 36h A+/C-={int(r2_ch_h['A_pos_C_neg_36h']):,d} ({r2_ch_h['A_pos_C_neg_pct_of_A']:.2f}% of A': "
                f"{int(r2_ch_h['A_pos_C_neg_4_first_C_ge24h_no_recent_36h']):,d} prior IV no recent 36h dose, {int(r2_ch_h['A_pos_C_neg_1_no_C_in_adm'])} no C in adm); "
                f"C+/B-={int(r2_ch_h['C_pos_B_neg_36h']):,d} ({int(r2_ch_h['C_pos_B_neg_requires_icu_pump'])} ICU pump); kappa={r2_ch_h['kappa_A_vs_C_36h']:.4f}; "
                f"Common dAUROC(C-A)={_fmt_num(r2_bt_auc['estimate'], '+.4f')} {_fmt_ci(r2_bt_auc['ci_lo'], r2_bt_auc['ci_hi'], '+.4f', r2_bt_auc['n_boot_valid'])}; "
                f"Patient-disjoint Top10% C36 inelig={_fmt_num(r2_wk_pd10['C36_ineligible_share_pct'], '.2f', '%')} (C48={_fmt_num(r2_wk_pd10['C48_ineligible_share_pct'], '.2f', '%')})"
            ),
            "calibrated_interpretation": r2_interp,
            "key_caveat": f"Worklist contrast reflects an added administration-evidence condition (not proven clinician error); encounter-level temporal split is {r2_pd_corrob_phrase}.",
        },
        {
            "study_id": "R4", "pmcid": "PMC11790099", "journal_year": "PLOS Digit Health 2025",
            "task_domain": "Causal Inference (Sepsis Albumin 28d Mortality ATE)",
            "reproduction_tier": "Direct Executable (v3.1 High-eMAR Strict)",
            "author_source_table": "icu.inputevents ONLY (24h sepsis resuscitation)",
            "rx2mar_reconciliation_scope": "rx2mar-informed (DrugOntologyV2 + classify_clinical_role + resolve_route_category; orphan albumin accepted)",
            "source_csv_arms": "R4_PMC11790099_causal_albumin_results.csv",
            "source_csv_contrast": "R4_PMC11790099_causal_albumin_results.csv",
            "row_key_contrast": "High_eMAR_Strict_ge2017|AIPW_RFReg_5fold|Contrast_B_minus_A",
            "population": "High_eMAR_Strict_ge2017",
            "analysis_scope": f"Common High-eMAR cohort (N={int(r4_rf_a['n_stays']):,d} unique patients, {int(r4_rf_a['n_events']):,d} deaths)",
            "eligible_n": int(r4_rf_a["n_stays"]),
            "eligible_unit": "unique_icu_patients",
            "endpoint_observable_n": int(r4_rf_a["n_stays"]),
            "endpoint_unit": "unique_icu_patients",
            "metric_name": "28d Mortality ATE (AIPW-RF B-A & Unadjusted DM B-A)",
            "metric_unit": "percentage points (pp)",
            "arm_A_est": f"DM={_fmt_num(r4_dm_a['ate_pct_pts'], '+.2f', ' pp')}; AIPW-RF={_fmt_num(r4_rf_a['ate_pct_pts'], '+.2f', ' pp')} {_fmt_ci(r4_rf_a['ci_lo_pct_pts'], r4_rf_a['ci_hi_pct_pts'], '+.2f', r4_rf_a['n_boot_valid'])}",
            "arm_B_est": f"DM={_fmt_num(r4_dm_b['ate_pct_pts'], '+.2f', ' pp')}; AIPW-RF={_fmt_num(r4_rf_b['ate_pct_pts'], '+.2f', ' pp')} {_fmt_ci(r4_rf_b['ci_lo_pct_pts'], r4_rf_b['ci_hi_pct_pts'], '+.2f', r4_rf_b['n_boot_valid'])}",
            "arm_C_est": f"DM={_fmt_num(r4_dm_c['ate_pct_pts'], '+.2f', ' pp')}; AIPW-RF={_fmt_num(r4_rf_c['ate_pct_pts'], '+.2f', ' pp')} {_fmt_ci(r4_rf_c['ci_lo_pct_pts'], r4_rf_c['ci_hi_pct_pts'], '+.2f', r4_rf_c['n_boot_valid'])}",
            "paired_contrast_name": "AIPW_RFReg_5fold Contrast_B_minus_A",
            "paired_contrast_est": _safe_round(r4_rf_ba["ate_pct_pts"], 2),
            "paired_contrast_ci_lo": _safe_round(r4_rf_ba["ci_lo_pct_pts"], 2) if int(r4_rf_ba["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(r4_rf_ba["ci_hi_pct_pts"], 2) if int(r4_rf_ba["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": f"Fixed cross-fitted influence-score bootstrap (B={int(r4_rf_ba['n_boot_req']):,d})",
            "n_boot_valid": int(r4_rf_ba["n_boot_valid"]),
            "n_boot_req": int(r4_rf_ba["n_boot_req"]),
            "exposure_discordance_summary": (
                f"eMAR-only (B) misses {int(r4_c10['n_stays'])} ICU-pump-only stays with {r4_c10['mort_28d_pct']:.2f}% 28d mortality vs {r4_c11['mort_28d_pct']:.2f}% in A=1,B=1 "
                f"(A vs B kappa={r4_c10['cohen_kappa']:.4f}); Unadjusted DM(B-A)={_fmt_num(r4_dm_ba['ate_pct_pts'], '+.2f', ' pp')} {_fmt_ci(r4_dm_ba['ci_lo_pct_pts'], r4_dm_ba['ci_hi_pct_pts'], '+.2f', r4_dm_ba['n_boot_valid'])}; "
                f"NoDischargeCharlson AIPW-RF(B-A)={_fmt_num(r4_rf_nc_ba['ate_pct_pts'], '+.2f', ' pp')} {_fmt_ci(r4_rf_nc_ba['ci_lo_pct_pts'], r4_rf_nc_ba['ci_hi_pct_pts'], '+.2f', r4_rf_nc_ba['n_boot_valid'])}"
            ),
            "calibrated_interpretation": r4_interp,
            "key_caveat": "Time-stamped clinical covariates (including SOFA endtime and raw chartevents weights) enforce <=inclusion_start; primary model retains hospitalization-level Charlson (excluded in NoDischargeCharlson sensitivity).",
        },
        {
            "study_id": "R10", "pmcid": "PMC13547183", "journal_year": "Cardiovasc Toxicol 2026",
            "task_domain": "Pharmacoepidemiology DDI Safety (Ceftriaxone+PPI QTc)",
            "reproduction_tier": "Source-Informed DDI Reanalysis",
            "author_source_table": "hosp.prescriptions (24h grace merge; consistent PPI dictionary)",
            "rx2mar_reconciliation_scope": "rx2mar-informed (DrugOntologyV2 + classify_clinical_role + 24h/12h discrete-dose overlap)",
            "source_csv_arms": "R10_PMC13547183_analysisA_full_rebuild.csv",
            "source_csv_contrast": "R10_PMC13547183_paired_subject_bootstrap.csv",
            "row_key_contrast": "High_eMAR_Strict_ge2017|Strict_Common_BaseECG|cox_log_hr|C-A",
            "population": "High_eMAR_Strict_ge2017",
            "analysis_scope": f"Full rebuild (A'={int(r10_h_a['n_complete_base_ecg']):,d} adm/{int(r10_h_a['n_unique_subjects_base_ecg']):,d} pat, C={int(r10_h_c['n_complete_base_ecg']):,d} adm/{int(r10_h_c['n_unique_subjects_base_ecg']):,d} pat) & Strict_Common_BaseECG paired bootstrap (N={int(r10_bt_com_ca['n_subjects']):,d} pat)",
            "eligible_n": int(r10_ch_h["n_hadm_C_24h"]),
            "eligible_unit": "high_emar_armC_admissions",
            "endpoint_observable_n": int(r10_bt_com_ca["n_subjects"]),
            "endpoint_unit": "strict_common_baseECG_unique_subjects",
            "metric_name": "28d ECG QVC Multivariable Cox log-HR (Strict Common BaseECG C-A)",
            "metric_unit": "log hazard ratio",
            "arm_A_est": f"Common logHR={_fmt_num(r10_bt_com_a['estimate'], '+.4f')}; Rebuild AllBase HR={_fmt_num(r10_h_a['cox_hr'], '.3f')} {_fmt_ci(r10_h_a['cox_hr_lo'], r10_h_a['cox_hr_hi'], '.3f')}; Base+Fu HR={_fmt_num(r10_fu_a['cox_hr'], '.3f')}",
            "arm_B_est": f"Common logHR={_fmt_num(r10_bt_com_b['estimate'], '+.4f')}; Rebuild AllBase HR={_fmt_num(r10_h_b['cox_hr'], '.3f')} {_fmt_ci(r10_h_b['cox_hr_lo'], r10_h_b['cox_hr_hi'], '.3f')}",
            "arm_C_est": f"Common logHR={_fmt_num(r10_bt_com_c['estimate'], '+.4f')}; Rebuild AllBase HR={_fmt_num(r10_h_c['cox_hr'], '.3f')} (C12h={_fmt_num(r10_h_c12['cox_hr'], '.3f')}); Base+Fu HR={_fmt_num(r10_fu_c['cox_hr'], '.3f')}",
            "paired_contrast_name": "Strict_Common_BaseECG cox_log_hr C-A",
            "paired_contrast_est": _safe_round(r10_bt_com_ca["estimate"], 4),
            "paired_contrast_ci_lo": _safe_round(r10_bt_com_ca["ci_lo"], 4) if int(r10_bt_com_ca["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(r10_bt_com_ca["ci_hi"], 4) if int(r10_bt_com_ca["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": f"Full-recompute subject-cluster bootstrap (B={int(r10_bt_com_ca['n_boot_req']):,d})",
            "n_boot_valid": int(r10_bt_com_ca["n_boot_valid"]),
            "n_boot_req": int(r10_bt_com_ca["n_boot_req"]),
            "exposure_discordance_summary": (
                f"Net cohort change C over A={_fmt_num(r10_ch_h['net_cohort_expansion_C_over_A_pct'], '+.2f', '%')} ({int(r10_ch_h['n_hadm_A']):,d}->{int(r10_ch_h['n_hadm_C_24h']):,d}); "
                f"C-only share of C={r10_ch_h['pct_C_only_share_of_C']:.2f}% ({int(r10_ch_h['n_C_not_in_A']):,d}); A-only={r10_ch_h['pct_A_not_in_C']:.2f}% ({int(r10_ch_h['n_A_not_in_C']):,d}); "
                f"index_time shift >1h={int(r10_ch_h['common_index_shift_gt1h_AC']):,d}/{int(r10_ch_h['n_common_ABC']):,d} ({r10_shift1h_pct:.1f}%, >6h {r10_shift6h_pct:.1f}%); "
                f"{int(r10_ch_h['common_lan_arm_flips_AC'])} arm flips, {int(r10_ch_h['common_qvc_outcome_flips_AC'])} QVC flips; "
                f"Union AllBase dLogHR={_fmt_num(r10_bt_uni_ca['estimate'], '+.4f')} {_fmt_ci(r10_bt_uni_ca['ci_lo'], r10_bt_uni_ca['ci_hi'], '+.4f', r10_bt_uni_ca['n_boot_valid'])}; "
                f"Union Base+Fu dLogHR={_fmt_num(r10_bt_fu_ca['estimate'], '+.4f')} {_fmt_ci(r10_bt_fu_ca['ci_lo'], r10_bt_fu_ca['ci_hi'], '+.4f', r10_bt_fu_ca['n_boot_valid'])}"
            ),
            "calibrated_interpretation": r10_interp,
            "key_caveat": f"{r10_ci_caveat}; primary survival cohort treats episodes without follow-up ECG as event-free (Base+FuECG and >=24h overlap sensitivities reported alongside).",
        },
        {
            "study_id": "R6", "pmcid": "PMC13783654", "journal_year": "BMC Cardiovasc Disord 2026",
            "task_domain": "Target Trial Sensitivity (HF Albumin <3.0 g/dL 6h Landmark)",
            "reproduction_tier": "Source-Informed 6h-Landmark Sensitivity Analysis",
            "author_source_table": "icu.inputevents ONLY (6-48h albumin)",
            "rx2mar_reconciliation_scope": "rx2mar-informed (DrugOntologyV2 + classify_clinical_role + resolve_route_category; orphan albumin accepted)",
            "source_csv_arms": "R6_PMC13783654_analysisA_full_rebuild.csv",
            "source_csv_contrast": "R6_PMC13783654_analysisB_paired_bootstrap.csv",
            "row_key_contrast": "High_eMAR_Strict_ge2017_Alb_lt30|log_hr_28d|C-A",
            "population": "High_eMAR_Strict_ge2017_Alb_lt30",
            "analysis_scope": f"Primary published <3.0 g/dL common landmark cohort (N={int(r6_bt_hr['n_common_patients'])} pat, {int(r6_bt_hr['n_events_28d'])} deaths)",
            "eligible_n": int(r6_h_a["n_stays"]),
            "eligible_unit": "armA_6h_landmark_patients",
            "endpoint_observable_n": int(r6_bt_hr["n_common_patients"]),
            "endpoint_unit": "common_6h_landmark_patients",
            "metric_name": "28d Mortality Landmark Cox log-HR & G-comp Adjusted RD (Alb<3.0)",
            "metric_unit": "log hazard ratio / pp",
            "arm_A_est": f"Common logHR={_fmt_num(r6_bt_a_hr['estimate'], '+.4f')} (Rebuild HR={_fmt_num(r6_h_a['cox_hr'], '.3f')} {_fmt_ci(r6_h_a['cox_hr_lo'], r6_h_a['cox_hr_hi'], '.3f')}, exp={int(r6_h_a['n_exposed'])})",
            "arm_B_est": f"Common logHR={_fmt_num(r6_bt_b_hr['estimate'], '+.4f')} (Rebuild HR={_fmt_num(r6_h_b['cox_hr'], '.3f')}, exp={int(r6_h_b['n_exposed'])})",
            "arm_C_est": f"Common logHR={_fmt_num(r6_bt_c_hr['estimate'], '+.4f')} (Rebuild HR={_fmt_num(r6_h_c['cox_hr'], '.3f')} {_fmt_ci(r6_h_c['cox_hr_lo'], r6_h_c['cox_hr_hi'], '.3f')}, exp={int(r6_h_c['n_exposed'])})",
            "paired_contrast_name": "log_hr_28d C-A (Alb<3.0)",
            "paired_contrast_est": _safe_round(r6_bt_hr["estimate"], 4),
            "paired_contrast_ci_lo": _safe_round(r6_bt_hr["ci_lo"], 4) if int(r6_bt_hr["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(r6_bt_hr["ci_hi"], 4) if int(r6_bt_hr["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": f"Full-recompute patient bootstrap (B={int(r6_bt_hr['n_boot_req']):,d})",
            "n_boot_valid": int(r6_bt_hr["n_boot_valid"]),
            "n_boot_req": int(r6_bt_hr["n_boot_req"]),
            "exposure_discordance_summary": (
                f"A' misses {int(r6_c01['n_stays'])}/{r6_c_exp_total} ({r6_miss_pct:.1f}%) Arm C-positive 6-48h albumin stays "
                f"(A' misses {int(r6_b01['n_stays'])}/{r6_b_exp_total} Arm B-positive stays; "
                f"Arm B eMAR-only misses {int(r6_bc01['n_stays'])}/{r6_bc_exp_total} Arm C-positive stays; "
                f"A vs C kappa={r6_c01['cohen_kappa']:.4f}; "
                f"missed 28d mort={r6_c01['mort_28d_pct']:.2f}% vs concordant {r6_c11['mort_28d_pct']:.2f}%); "
                f"dAdjRD(C-A)={_fmt_num(r6_bt_rd['estimate'], '+.2f', ' pp')} {_fmt_ci(r6_bt_rd['ci_lo'], r6_bt_rd['ci_hi'], '+.2f', r6_bt_rd['n_boot_valid'])}"
            ),
            "calibrated_interpretation": r6_interp,
            "key_caveat": "6h-landmark Cox with 6-48h exposure window carries grace-period immortal-time structure and uses first-day/hospitalization covariates; does not replicate published clone-censor-weight IPCW.",
        },
        {
            "study_id": "R5", "pmcid": "PMC11167871", "journal_year": "BMC Infect Dis 2024",
            "task_domain": "Retrospective Cohort / PSM (Sepsis Oral P2Y12 + Aspirin)",
            "reproduction_tier": "Reconstructed-ICD Reanalysis (source-informed)",
            "author_source_table": "hosp.prescriptions (oral antiplatelets)",
            "rx2mar_reconciliation_scope": "rx2mar-informed (DrugOntologyV2 + classify_clinical_role L1 guard)",
            "source_csv_arms": "R5_PMC11167871_analysisA_full_rebuild.csv",
            "source_csv_contrast": "R5_PMC11167871_analysisB_common_paired_bootstrap.csv",
            "row_key_contrast": "High_eMAR_Strict_ge2017|log_hr_deathtime|C-A",
            "population": "High_eMAR_Strict_ge2017",
            "analysis_scope": f"Common High-eMAR cohort (N={r5_n_common:,d} stays / {int(r5_bt_hr['n_unique_patients']):,d} pat) & true 24h-landmark sensitivity",
            "eligible_n": int(r5_h_a["n_stays"]),
            "eligible_unit": "armA_sepsis_stays",
            "endpoint_observable_n": r5_n_common,
            "endpoint_unit": "common_abc_sepsis_stays",
            "metric_name": "30d Mortality Cox log-HR (deathtime) & G-comp Adjusted RD",
            "metric_unit": "log hazard ratio / pp",
            "arm_A_est": f"Common logHR={r5_bt_a['estimate']:+.4f} (HR={r5_bt_a['hr_or_ratio']:.3f}); Rebuild HR={r5_h_a['cox_hr']:.3f}; 24h-LM HR={r5_lm_a['cox_hr']:.3f}",
            "arm_B_est": f"Common logHR={r5_bt_b['estimate']:+.4f} (HR={r5_bt_b['hr_or_ratio']:.3f}); Rebuild HR={r5_h_b['cox_hr']:.3f}",
            "arm_C_est": f"Common logHR={r5_bt_c['estimate']:+.4f} (HR={r5_bt_c['hr_or_ratio']:.3f}); Rebuild HR={r5_h_c['cox_hr']:.3f}; 24h-LM HR={r5_lm_c['cox_hr']:.3f}",
            "paired_contrast_name": "log_hr_deathtime C-A",
            "paired_contrast_est": _safe_round(r5_bt_hr["estimate"], 4),
            "paired_contrast_ci_lo": _safe_round(r5_bt_hr["ci_lo"], 4) if int(r5_bt_hr["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(r5_bt_hr["ci_hi"], 4) if int(r5_bt_hr["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": f"Full-recompute subject-cluster bootstrap (B={int(r5_bt_hr['n_boot_req']):,d})",
            "n_boot_valid": int(r5_bt_hr["n_boot_valid"]),
            "n_boot_req": int(r5_bt_hr["n_boot_req"]),
            "exposure_discordance_summary": (
                f"Symmetric cohort churn={r5_n_sym_churn}/{r5_n_union} ({r5_sym_churn_pct:.2f}%); P2Y12 share {r5_h_a['pct_t']:.2f}% (A') vs {r5_h_c['pct_t']:.2f}% (C); "
                f"dAdjRD(C-A)={_fmt_num(r5_bt_rd['estimate'], '+.2f', ' pp')} {_fmt_ci(r5_bt_rd['ci_lo'], r5_bt_rd['ci_hi'], '+.2f', r5_bt_rd['n_boot_valid'])}; "
                f"true 24h-landmark restarts follow-up at +24h (A={_fmt_num(r5_lm_a['cox_hr'], '.3f')} vs C={_fmt_num(r5_lm_c['cox_hr'], '.3f')})"
            ),
            "calibrated_interpretation": r5_interp,
            "key_caveat": f"Task-specific finding that does not generalize to all prescription studies; 24h-landmark yields A={r5_lm_a['cox_hr']:.3f} vs C={r5_lm_c['cox_hr']:.3f} (C-A diff={r5_lm_diff:+.3f}).",
        },
        {
            "study_id": "NR3-2", "pmcid": "PMC13825851", "journal_year": "J Intensive Care 2026",
            "task_domain": "Target Trial Emulation — Dual-DB (PPI vs Famotidine Delirium)",
            "reproduction_tier": "Direct Executable Dual-DB (verbatim stats_core/asd/r9 on MIMIC-IV & NWICU)",
            "author_source_table": "MIMIC-IV hosp.emar/inputevents (anchor_year_group <> '2008 - 2010') & NWICU emar ('Confirmed'+'Applied')",
            "rx2mar_reconciliation_scope": "Full verbatim downstream target-trial replication (stats_core.py/asd.py/r9.py) with rx2mar v2.1.2 admission-era guard, L1 therapeutic filter, ICU inputevents union, and NWICU Applied-only <=exit",
            "source_csv_arms": "NR3_2_PMC13825851_mimic4_downstream_results.csv",
            "source_csv_contrast": "NR3_2_PMC13825851_mimic4_paired_bootstrap.csv",
            "row_key_contrast": "MIMIC-IV|Union_Combined_rx2mar_vs_Author|ow_rd_7d_pp|C_rx2mar_ge2017_minus_A_author_verbatim",
            "population": "MIMIC-IV_v3.1_and_NWICU_v0.1.0_Dual_DB",
            "analysis_scope": f"MIMIC-IV Union (N={int(nr3_2_bt_ca['n_subjects']):,d} stays: A_author={int(nr3_2_m4_a['n_analysis']):,d}, C_rx2mar={int(nr3_2_m4_c['n_analysis']):,d}) & NWICU Union (N={int(nr3_2_nw_bt_icu['n_subjects']):,d} stays: A={int(nr3_2_nw_a['n_analysis']):,d}, C={int(nr3_2_nw_c['n_analysis']):,d})",
            "eligible_n": int(nr3_2_m4_a["n_analysis"]),
            "eligible_unit": "mimic4_author_overlap_stays",
            "endpoint_observable_n": int(nr3_2_bt_ca["n_subjects"]),
            "endpoint_unit": "mimic4_union_paired_bootstrap_stays",
            "metric_name": "7d Delirium OW-CIF RD (MIMIC-IV C-A_author) & NWICU 7d AP OW-CIF RD",
            "metric_unit": "percentage points (pp)",
            "arm_A_est": (
                f"MIMIC-IV A_author OW RD={_fmt_num(nr3_2_m4_a['ow_rd_7d_pp'], '+.2f', ' pp')} (OR={_fmt_num(nr3_2_m4_a['ow_or_7d'], '.4f')}, negctl OR={_fmt_num(nr3_2_m4_a['negctl_hypo_or_7d'], '.4f')}); "
                f"A_era(>=2017) OW RD={_fmt_num(nr3_2_m4_aera['ow_rd_7d_pp'], '+.2f', ' pp')}; "
                f"NWICU A ICU OW RD={_fmt_num(nr3_2_nw_a['icu_ow_rd_pp'], '+.2f', ' pp')}, Hosp={_fmt_num(nr3_2_nw_a['hosp_ow_rd_pp'], '+.2f', ' pp')}"
            ),
            "arm_B_est": (
                f"MIMIC-IV B(eMAR-only >=2017) OW RD={_fmt_num(nr3_2_m4_b['ow_rd_7d_pp'], '+.2f', ' pp')} (OR={_fmt_num(nr3_2_m4_b['ow_or_7d'], '.4f')}); "
                f"D(Rx-only >=2017) OW RD={_fmt_num(nr3_2_m4_d['ow_rd_7d_pp'], '+.2f', ' pp')} (crude={_fmt_num(nr3_2_m4_d['crude_rd_7d_pp'], '+.2f', ' pp')})"
            ),
            "arm_C_est": (
                f"MIMIC-IV C_rx2mar(>=2017) OW RD={_fmt_num(nr3_2_m4_c['ow_rd_7d_pp'], '+.2f', ' pp')} (OR={_fmt_num(nr3_2_m4_c['ow_or_7d'], '.4f')}, negctl OR={_fmt_num(nr3_2_m4_c['negctl_hypo_or_7d'], '.4f')}); "
                f"NWICU C ICU OW RD={_fmt_num(nr3_2_nw_c['icu_ow_rd_pp'], '+.2f', ' pp')}, Hosp={_fmt_num(nr3_2_nw_c['hosp_ow_rd_pp'], '+.2f', ' pp')}"
            ),
            "paired_contrast_name": "MIMIC-IV ow_rd_7d_pp C_rx2mar_ge2017_minus_A_author_verbatim",
            "paired_contrast_est": _safe_round(nr3_2_bt_ca["estimate"], 4),
            "paired_contrast_ci_lo": _safe_round(nr3_2_bt_ca["ci_lo"], 4) if int(nr3_2_bt_ca["n_boot_valid"]) > 0 else np.nan,
            "paired_contrast_ci_hi": _safe_round(nr3_2_bt_ca["ci_hi"], 4) if int(nr3_2_bt_ca["n_boot_valid"]) > 0 else np.nan,
            "bootstrap_type": (
                f"Full-recompute paired patient bootstrap (MIMIC-IV B={int(nr3_2_bt_ca['n_boot_req']):,d}; "
                f"NWICU ICU B={int(nr3_2_nw_bt_icu['n_boot_req']):,d}, Hosp B={int(nr3_2_nw_bt_hosp['n_boot_req']):,d})"
            ),
            "n_boot_valid": int(nr3_2_bt_ca["n_boot_valid"]),
            "n_boot_req": int(nr3_2_bt_ca["n_boot_req"]),
            "exposure_discordance_summary": (
                f"Upstream: NWICU {int(nr3_2_auth['n_t0_only_confirmed'])} ({nr3_2_auth['pct_t0_only_confirmed']:.2f}%) t0 solely Confirmed, "
                f"{int(nr3_2_auth['n_ev_ap_from_confirmed_hosp_exit'])}/{int(nr3_2_auth['n_ev_ap_7d_hosp_exit'])} hosp-exit AP Confirmed; "
                f"MIMIC-IV anchor filter drops {int(m4_drop_hi['n_adult_first_icu']):,d} >=2017 stays & retains {m4_ret_trn_miss:,d}/{m4_ret_trn_rx:,d} ({m4_ret_trn_pct:.2f}%) transition Rx misses. "
                f"Downstream paired OW RD: MIMIC-IV C-A_author={_fmt_num(nr3_2_bt_ca['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_ca['ci_lo'], nr3_2_bt_ca['ci_hi'], '+.2f', nr3_2_bt_ca['n_boot_valid'])} "
                f"(dLogOR={_fmt_num(nr3_2_bt_ca_lor['estimate'], '+.4f')} {_fmt_ci(nr3_2_bt_ca_lor['ci_lo'], nr3_2_bt_ca_lor['ci_hi'], '+.4f', nr3_2_bt_ca_lor['n_boot_valid'])}, "
                f"EraGuard A_era-A={_fmt_num(nr3_2_bt_era['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_era['ci_lo'], nr3_2_bt_era['ci_hi'], '+.2f', nr3_2_bt_era['n_boot_valid'])}, "
                f"C-A_era={_fmt_num(nr3_2_bt_caera['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_caera['ci_lo'], nr3_2_bt_caera['ci_hi'], '+.2f', nr3_2_bt_caera['n_boot_valid'])}, "
                f"C_strict-A_author={_fmt_num(nr3_2_bt_cstr_a['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_cstr_a['ci_lo'], nr3_2_bt_cstr_a['ci_hi'], '+.2f', nr3_2_bt_cstr_a['n_boot_valid'])}, "
                f"C-B={_fmt_num(nr3_2_bt_cb['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_cb['ci_lo'], nr3_2_bt_cb['ci_hi'], '+.2f', nr3_2_bt_cb['n_boot_valid'])}, "
                f"C-D Union={_fmt_num(nr3_2_bt_cd['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_cd['ci_lo'], nr3_2_bt_cd['ci_hi'], '+.2f', nr3_2_bt_cd['n_boot_valid'])}, "
                f"Common={_fmt_num(nr3_2_bt_cd_com['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_bt_cd_com['ci_lo'], nr3_2_bt_cd_com['ci_hi'], '+.2f', nr3_2_bt_cd_com['n_boot_valid'])}); "
                f"NWICU Union ICU={_fmt_num(nr3_2_nw_bt_icu['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_nw_bt_icu['ci_lo'], nr3_2_nw_bt_icu['ci_hi'], '+.2f', nr3_2_nw_bt_icu['n_boot_valid'])}, "
                f"Hosp={_fmt_num(nr3_2_nw_bt_hosp['estimate'], '+.2f', ' pp')} {_fmt_ci(nr3_2_nw_bt_hosp['ci_lo'], nr3_2_nw_bt_hosp['ci_hi'], '+.2f', nr3_2_nw_bt_hosp['n_boot_valid'])} "
                f"(Common ICU={_fmt_num(nr3_2_nw_bt_icu_c['estimate'], '+.2f', ' pp')}, Hosp={_fmt_num(nr3_2_nw_bt_hosp_c['estimate'], '+.2f', ' pp')})"
            ),
            "calibrated_interpretation": nr32_interp,
            "key_caveat": nr32_caveat,
        },
        {
            "study_id": "NR3-1", "pmcid": "PMC12925864", "journal_year": "J Intensive Med 2026",
            "task_domain": "Published eMAR Audit (1/2: Sepsis Steroids)",
            "reproduction_tier": "Forensic SQL Audit (verbatim Author-CTE Sepsis-3)",
            "author_source_table": "hosp.emar ONLY (no era guard, no ICU pump, no L1 study-drug filter)",
            "rx2mar_reconciliation_scope": "rx2mar-informed forensic audit (DrugOntologyV2 + classify_clinical_role + resolve_route_category)",
            "source_csv_arms": "NR3_PMC12925864_4level_forensic_audit.csv",
            "source_csv_contrast": "NR3_PMC12925864_4level_forensic_audit.csv",
            "row_key_contrast": "v2.2_approx_hi_le2019",
            "population": "v2.2_approx_hi_le2019 (with Full v3.1 & High-eMAR strata separated)",
            "analysis_scope": f"Full census enumeration (v2.2-approx N={int(nr3_1_v22['n_sepsis_stays']):,d}; High-eMAR N={int(nr3_1_hi['n_sepsis_stays']):,d})",
            "eligible_n": int(nr3_1_v22["n_sepsis_stays"]),
            "eligible_unit": "v22_approx_sepsis3_stays",
            "endpoint_observable_n": int(nr3_1_v22["rx_any_steroid"]),
            "endpoint_unit": "v22_approx_rx_positive_steroid_stays",
            "metric_name": "Historical Rx+ Steroid Nonascertainment under Unguarded eMAR Query",
            "metric_unit": "percentage (%)",
            "arm_A_est": f"v2.2-approx P4={nr3_1_v22['p4_any_pct']:.2f}% ({int(nr3_1_v22['p4_any_steroid']):,d}/{int(nr3_1_v22['n_sepsis_stays']):,d})",
            "arm_B_est": f"v2.2-approx Rx ref={nr3_1_v22['rx_any_pct']:.2f}% ({int(nr3_1_v22['rx_any_steroid']):,d}/{int(nr3_1_v22['n_sepsis_stays']):,d})",
            "arm_C_est": f"High-eMAR rx2mar={nr3_1_hi['rx2mar_any_pct']:.2f}% ({int(nr3_1_hi['rx2mar_any_union']):,d}/{int(nr3_1_hi['n_sepsis_stays']):,d}); High-eMAR Rx miss={nr3_1_hi['nonascertainment_share_of_rx_pct']:.2f}%",
            "paired_contrast_name": "v2.2-approx nonascertainment_share_of_rx_pct",
            "paired_contrast_est": round(float(nr3_1_v22["nonascertainment_share_of_rx_pct"]), 2),
            "paired_contrast_ci_lo": np.nan,
            "paired_contrast_ci_hi": np.nan,
            "bootstrap_type": "Deterministic census enumeration",
            "n_boot_valid": 0,
            "n_boot_req": 0,
            "exposure_discordance_summary": (
                f"Rx+ nonascertainment by era: <=2013={nr3_1_pre['nonascertainment_share_of_rx_pct']:.2f}%, 2014-2016={nr3_1_trn['nonascertainment_share_of_rx_pct']:.2f}%, "
                f"v2.2-approx={nr3_1_v22['nonascertainment_share_of_rx_pct']:.2f}% ({int(nr3_1_v22['rx_pos_but_p4_zero_stays']):,d}/{int(nr3_1_v22['rx_any_steroid']):,d}), "
                f"High-eMAR={nr3_1_hi['nonascertainment_share_of_rx_pct']:.2f}% ({int(nr3_1_hi['rx_pos_but_p4_zero_stays']):,d}/{int(nr3_1_hi['rx_any_steroid']):,d}); "
                f"Full v3.1 L1 excludes {int(nr3_1_all['blinded_study_drug_stays_excluded_rx2mar'])} blinded study-drug stays; std conversion shifts {int(nr3_1_all['flip_stdpharm_120'])} Full / {int(nr3_1_hi['flip_stdpharm_120'])} High-eMAR stays across >=120mg ({int(nr3_1_all['flip_route_unit_120'])} route/unit flips)"
            ),
            "calibrated_interpretation": nr31_interp,
            "key_caveat": "Disagreement counts measure steroid-order coverage gaps and do not prove that all missing orders would cross the study >=120 mg threshold.",
        },
        {
            "study_id": "NR3-3", "pmcid": "PMC12377302", "journal_year": "Crit Care Explor 2025",
            "task_domain": "Published eMAR Audit (2/2: Vasopressin Septic Shock)",
            "reproduction_tier": "Forensic SQL/R-Semantics Audit (verbatim MIMIC-IV Database.R filters)",
            "author_source_table": "hosp.emar R negative-filter blacklist (no era guard; NA->Administered on qadabx)",
            "rx2mar_reconciliation_scope": "Author-faithful R blacklist and era audit using DrugOntologyV2 + classify_clinical_role diagnostics (no full downstream C rebuild)",
            "source_csv_arms": "NR3_3_PMC12377302_era_and_blacklist_audit.csv",
            "source_csv_contrast": "NR3_3_PMC12377302_era_and_blacklist_audit.csv",
            "row_key_contrast": "v2.2_approx_hi_le2019",
            "population": "v2.2_approx_hi_le2019 (and Full v3.1 row-level blacklist census)",
            "analysis_scope": f"v2.2-approx census (N={int(nr3_3_v22['n_avp_admissions']):,d} AVP adm) & Full v3.1 row audit (N={int(nr3_3_all['n_avp_admissions']):,d} AVP adm)",
            "eligible_n": int(nr3_3_v22["n_avp_admissions"]),
            "eligible_unit": "v22_approx_vasopressin_admissions",
            "endpoint_observable_n": int(nr3_3_v22["hc_rx_n"]),
            "endpoint_unit": "v22_approx_rx_positive_hydrocortisone_admissions",
            "metric_name": "v2.2-approx Era Nonascertainment (HC/ABX) & Author-Faithful Blacklist Leakage",
            "metric_unit": "percentage (%)",
            "arm_A_est": f"v2.2-approx intersections: HC={int(nr3_3_v22['hc_rx_and_emar_n'])}/{int(nr3_3_v22['hc_rx_n'])} Rx+ (marginal={int(nr3_3_v22['hc_author_emar_marginal_n'])}); ABX={int(nr3_3_v22['abx_ref_and_emar_n']):,d}/{int(nr3_3_v22['abx_rx_or_icu_n']):,d} Ref+ (vasoactivestart)",
            "arm_B_est": f"Author-faithful blacklist leaks: albuminemar={nr3_3_alb['leaked_non_given_pct']:.2f}% ({int(nr3_3_alb['leaked_non_given_rows'])}/{int(nr3_3_alb['total_rows'])}); hydrocort={nr3_3_hc['leaked_non_given_pct']:.2f}% ({int(nr3_3_hc['leaked_non_given_rows'])}/{int(nr3_3_hc['total_rows'])}); qadabx={nr3_3_abx['leaked_non_given_pct']:.2f}% ({int(nr3_3_abx['leaked_non_given_rows'])}/{int(nr3_3_abx['total_rows'])})",
            "arm_C_est": f"High-eMAR era HC miss={nr3_3_hi['hc_nonascertainment_pct']:.2f}% ({int(nr3_3_hi['hc_rx_missed_by_emar_n'])}/{int(nr3_3_hi['hc_rx_n'])}); ABX miss={nr3_3_hi['abx_nonascertainment_pct']:.2f}%; L1 flags {int(nr3_3_hc['blinded_study_rows'])} candidate blinded HC rows",
            "paired_contrast_name": "v2.2-approx hc_nonascertainment_pct",
            "paired_contrast_est": round(float(nr3_3_v22["hc_nonascertainment_pct"]), 2),
            "paired_contrast_ci_lo": np.nan,
            "paired_contrast_ci_hi": np.nan,
            "bootstrap_type": "Deterministic census enumeration",
            "n_boot_valid": 0,
            "n_boot_req": 0,
            "exposure_discordance_summary": (
                f"v2.2-approx era nonascertainment: HC={nr3_3_v22['hc_nonascertainment_pct']:.2f}% ({int(nr3_3_v22['hc_rx_missed_by_emar_n'])}/{int(nr3_3_v22['hc_rx_n'])}), "
                f"ABX (vasoactivestart)={nr3_3_v22['abx_nonascertainment_pct']:.2f}% ({int(nr3_3_v22['abx_missed_by_emar_n']):,d}/{int(nr3_3_v22['abx_rx_or_icu_n']):,d}); "
                f"author-faithful blacklist leaks: albuminemar={nr3_3_alb['leaked_non_given_pct']:.2f}%, hydrocort={nr3_3_hc['leaked_non_given_pct']:.2f}%, qadabx={nr3_3_abx['leaked_non_given_pct']:.2f}% ({int(nr3_3_hc['blinded_study_rows'])} candidate blinded HC rows)"
            ),
            "calibrated_interpretation": nr33_interp,
            "key_caveat": "Earlier albuminemar blacklist leakage attributions (v1.3 and v1.4) are withdrawn after restoring the author's emar_detail.product_unit filter; broad extraction audit rather than full analytic-cohort replication.",
        },
    ]
    df_sc = pd.DataFrame(scorecard_rows)

    # Automated anti-hype & zero-literal-NaN verification guard across BOTH tables!
    for name, frame in [("stage1", df_s1), ("scorecard", df_sc)]:
        blob = frame.to_csv(index=False)
        for term in BANNED_TERMS:
            assert term.lower() not in blob.lower(), f"Banned hype term {term!r} detected in {name}!"
        for col in frame.select_dtypes(include=["object", "string"]).columns:
            for val in frame[col].dropna():
                assert not re.search(r"\bnan\b", str(val), re.I), f"Literal NaN leaked into {name}.{col}: {val!r}"

    if write:
        df_s1.to_csv(out_dir / "stage1_baseline_reproduction_gates.csv", index=False)
        df_sc.to_csv(out_dir / "pillar5_10study_master_drift_scorecard.csv", index=False)
    return df_s1, df_sc


def main():
    df_s1, df_sc = build_scorecards(OUT, write=True)
    print("=== SAVED v2.3 ZERO-HARDCODE stage1_baseline_reproduction_gates.csv (10 studies: 5 direct + 3 source-informed + 2 forensic) ===")
    print(df_s1[["study_id", "pmcid", "eligible_n", "eligible_unit", "reproduced_metric_value", "deviation_vs_published"]].to_string(index=False))
    print("\n=== SAVED v2.3 ZERO-HARDCODE pillar5_10study_master_drift_scorecard.csv (10 studies: 5 direct + 3 source-informed + 2 forensic) ===")
    print(df_sc[["study_id", "pmcid", "eligible_n", "endpoint_observable_n", "endpoint_unit", "paired_contrast_est", "n_boot_valid"]].to_string(index=False))
    print("\n[v2_38 v2.3 Anti-hype & Zero-hardcode verification: PASSED]")


if __name__ == "__main__":
    main()
