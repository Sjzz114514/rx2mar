"""
Automated mutation & numerical-consistency test suite for `scripts/v2_38_build_master_scorecard.py` (Protocol v1.5).

Proves that ZERO reproduced numbers, counts, percentages, or derived deviations are hardcoded:
mutating persisted input CSVs in an isolated temporary directory MUST propagate dynamically into
every derived deviation and text field, and deterministic regeneration MUST be byte-identical.
"""
from __future__ import annotations

import importlib.util
import shutil
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "outputs" / "replication_v2"


def _load_builder():
    spec = importlib.util.spec_from_file_location("v2_38", ROOT / "scripts" / "v2_38_build_master_scorecard.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_scorecard_deterministic_and_aligned():
    mod = _load_builder()
    s1_a, sc_a = mod.build_scorecards(OUT_DIR, write=False)
    s1_b, sc_b = mod.build_scorecards(OUT_DIR, write=False)
    assert s1_a.to_csv(index=False) == s1_b.to_csv(index=False)
    assert sc_a.to_csv(index=False) == sc_b.to_csv(index=False)
    assert list(s1_a["study_id"]) == ["R4", "R5", "R2", "R7", "R6", "R9", "R10", "NR3-1", "NR3-2", "NR3-3"]
    assert set(sc_a["study_id"]) == set(s1_a["study_id"])
    # Check exact R7 pooled subtraction alignment and R2/NR3-2/NR3-3 provenance alignments
    sc_idx = sc_a.set_index("study_id")
    assert "R4" in sc_idx.index
    assert "A' misses 22/45 Arm B-positive stays" in sc_idx.loc["R6", "exposure_discordance_summary"]
    assert "Arm B eMAR-only misses 2/47 Arm C-positive stays" in sc_idx.loc["R6", "exposure_discordance_summary"]
    assert sc_idx.loc["R2", "endpoint_observable_n"] == 2211
    assert sc_idx.loc["R2", "endpoint_unit"] == "top10_ranked_worklist_days"
    assert sc_idx.loc["NR3-2", "source_csv_arms"] == "NR3_2_PMC13825851_mimic4_downstream_results.csv"
    assert sc_idx.loc["NR3-2", "source_csv_contrast"] == "NR3_2_PMC13825851_mimic4_paired_bootstrap.csv"
    assert sc_idx.loc["NR3-2", "eligible_n"] == 11885
    assert sc_idx.loc["NR3-2", "endpoint_observable_n"] == 12324
    assert sc_idx.loc["NR3-2", "n_boot_valid"] == 1000
    assert sc_idx.loc["NR3-3", "source_csv_contrast"] == "NR3_3_PMC12377302_era_and_blacklist_audit.csv"


def test_scorecard_mutation_proves_zero_hardcoding(tmp_path: Path):
    """Mutate input CSVs across R4, R5, R6, R7, R9, R10, NR3-1 and assert EVERY derived deviation updates."""
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, tmp_path / fp.name)

    # 1. Mutate R4 Stage-1 N -> 18,121 & treated -> 3,559 (published narrative exact match -> +0.0% / +0)
    p = tmp_path / "R4_PMC11790099_causal_albumin_results.csv"
    df = pd.read_csv(p)
    m = (df["population"] == "Stage1_v22_approx_hi_le2019") & (df["estimator"] == "AIPW_RFReg_5fold") & (df["arm_or_contrast"] == "A_author_icu")
    df.loc[m, "n_stays"] = 18121
    df.loc[m, "n_exposed"] = 3559
    df.to_csv(p, index=False)

    # 2. Mutate R5 Stage-1 N -> 8,389, n_pairs -> 1,701 while keeping n_t -> 1,716 (must NOT conflate n_t with n_pairs!) & landmark HR -> 1.999
    p = tmp_path / "R5_PMC11167871_analysisA_full_rebuild.csv"
    df = pd.read_csv(p)
    df.loc[(df["population"] == "Stage1_v22_approx_hi_le2019") & (df["analysis"] == "Stage1_Baseline"), ["n_stays", "n_pairs", "n_t"]] = [8389, 1701, 1716]
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017") & (df["arm"] == "Landmark24h_A_rx"), "cox_hr"] = 1.999
    df.to_csv(p, index=False)

    # 3. Mutate R6 Stage-1 N -> 1,308, treated -> 80, and reclassification 01 -> 50 / 11 -> 50 (50.0% missed)
    p = tmp_path / "R6_PMC13783654_analysisA_full_rebuild.csv"
    df = pd.read_csv(p)
    df.loc[(df["population"] == "Stage1_Full_v31_Alb_lt30") & (df["horizon_d"] == 28), ["n_stays", "n_exposed"]] = [1308, 80]
    df.to_csv(p, index=False)
    p = tmp_path / "R6_PMC13783654_reclassification_cells.csv"
    df = pd.read_csv(p, dtype={"cell": str})
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (df["pair"] == "A_vs_C") & (df["cell"] == "01"), "n_stays"] = 50
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (df["pair"] == "A_vs_C") & (df["cell"] == "11"), "n_stays"] = 50
    df.to_csv(p, index=False)

    # 4. Mutate R7 visits -> 999 (full) and 111 (strict inpatient), plus bump n_boot_req by +37
    p = tmp_path / "R7_PMC12777454_dualdb_label_affinity_audit.csv"
    df = pd.read_csv(p)
    df.loc[(df["database"] == "MIMIC-IV_High_eMAR_Strict_ge2017") & (df["arm"] == "A_author_rx"), "n_visits"] = 999
    df.loc[(df["database"] == "MIMIC-IV_Strict_NonObs_Inpatient_ge2017") & (df["arm"] == "A_author_rx"), "n_visits"] = 111
    df.to_csv(p, index=False)
    p = tmp_path / "R7_PMC12777454_paired_bootstrap.csv"
    df = pd.read_csv(p)
    df["n_boot_req"] = df["n_boot_req"] + 37
    df.to_csv(p, index=False)

    # 5. Mutate R9 Stage-1 DE24 -> 1,019 & DE72 -> 781 (both -> +0.0%)
    p = tmp_path / "R9_PMC13445343_ban_adhf_results.csv"
    df = pd.read_csv(p)
    df.loc[df["population"] == "Stage1_Full_v31", ["n_calc_de24", "n_calc_de72"]] = [1019, 781]
    df.to_csv(p, index=False)

    # 6. Mutate R10 Stage-1 Base+FuECG -> 4,800 (-14.2%) & >=24h overlap -> 4,400 (-21.3%) (BOTH <=25%: must NOT claim ">25%"!)
    p = tmp_path / "R10_PMC13547183_analysisA_full_rebuild.csv"
    df = pd.read_csv(p)
    df.loc[df["population"] == "Stage1_Full_v31_BaseAndFuECG", ["n_unique_subjects_base_ecg", "n_complete_base_ecg"]] = [4800, 6000]
    df.loc[df["population"] == "Stage1_Full_v31_Overlap_ge24h_BaseAndFu", "n_unique_subjects_base_ecg"] = 4400
    df.to_csv(p, index=False)

    # 7. Mutate NR3-1 v2.2-approx N -> 30,639 (+0.00%) & flip_route_unit_120 -> 7; mutate NR3-3 albuminemar leak -> 148/14823 (1.00%)
    p = tmp_path / "NR3_PMC12925864_4level_forensic_audit.csv"
    df = pd.read_csv(p)
    df.loc[df["stratum"] == "v2.2_approx_hi_le2019", "n_sepsis_stays"] = 30639
    df.loc[df["stratum"] == "ALL_MIMIC4_v3.1_AuthorCTE", "flip_route_unit_120"] = 7
    df.to_csv(p, index=False)
    p = tmp_path / "NR3_3_PMC12377302_blacklist_leak_summary.csv"
    df = pd.read_csv(p)
    df.loc[df["module"] == "albuminemar", ["leaked_non_given_rows", "leaked_non_given_pct"]] = [148, 1.00]
    df.to_csv(p, index=False)

    mod = _load_builder()
    s1, sc = mod.build_scorecards(tmp_path, write=False)
    s1_i = s1.set_index("study_id")
    sc_i = sc.set_index("study_id")

    assert "+0.0% vs 18,121" in s1_i.loc["R4", "deviation_vs_published"]
    assert "+0 vs 3,559" in s1_i.loc["R4", "deviation_vs_published"]
    assert "PSM pairs=1,701 (+0 vs 1,701; P2Y12 treated=1,716)" in s1_i.loc["R5", "deviation_vs_published"]
    assert "A=1.999" in sc_i.loc["R5", "key_caveat"]
    assert "+0.0% vs 1,308" in s1_i.loc["R6", "deviation_vs_published"]
    assert "+0 vs 80" in s1_i.loc["R6", "deviation_vs_published"]
    assert "50.0%" in sc_i.loc["R6", "calibrated_interpretation"]
    assert "Arm C-positive" in sc_i.loc["R6", "calibrated_interpretation"]
    assert "N=999" in sc_i.loc["R7", "analysis_scope"]
    assert "N=111" in sc_i.loc["R7", "analysis_scope"]
    assert "B=1,037" in sc_i.loc["R7", "bootstrap_type"]
    assert "+0.0% vs 1,019" in s1_i.loc["R9", "deviation_vs_published"]
    assert "+0.0% vs 781" in s1_i.loc["R9", "deviation_vs_published"]
    assert "unique pat=4,800 (-14.2% vs 5,594 pat; adm=6,000)" in s1_i.loc["R10", "deviation_vs_published"]
    assert "4,400 (-21.3% vs 5,594 pat)" in s1_i.loc["R10", "deviation_vs_published"]
    assert ">25%" not in s1_i.loc["R10", "baseline_concordance_note"]
    assert "within <=25% threshold" in s1_i.loc["R10", "baseline_concordance_note"]
    assert "+0.00% vs 30,639" in s1_i.loc["NR3-1", "deviation_vs_published"]
    assert "7 route/unit flips" in sc_i.loc["NR3-1", "exposure_discordance_summary"]
    assert "1.00% on albuminemar" in sc_i.loc["NR3-3", "calibrated_interpretation"]
    assert "zero" not in sc_i.loc["NR3-3", "calibrated_interpretation"].lower()
    # Also verify dynamic R5 landmark diff reflects mutation (1.999 vs ~1.401 -> negative diff, no static proximity claim)
    assert "proximity" not in sc_i.loc["R5", "key_caveat"].lower()
    assert "A=1.999" in sc_i.loc["R5", "key_caveat"]


def test_r10_mixed_deviation_and_r4_r6_r9_dynamic_notes(tmp_path: Path):
    """Verify mixed R10 (>25% on one subset, <=25% on other) and negative R4 / mismatched R9 / non-null R6 notes."""
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, tmp_path / fp.name)

    # Mixed R10: >=0h = 4,800 (-14.2% <=25%), >=24h = 3,500 (-37.4% >25%)
    p = tmp_path / "R10_PMC13547183_analysisA_full_rebuild.csv"
    df = pd.read_csv(p)
    df.loc[df["population"] == "Stage1_Full_v31_BaseAndFuECG", "n_unique_subjects_base_ecg"] = 4800
    df.loc[df["population"] == "Stage1_Full_v31_Overlap_ge24h_BaseAndFu", "n_unique_subjects_base_ecg"] = 3500
    df.to_csv(p, index=False)

    # Negative R4 Stage-1 ATE & non-spanning-zero High-eMAR AIPW-RF contrast
    p = tmp_path / "R4_PMC11790099_causal_albumin_results.csv"
    df = pd.read_csv(p)
    df.loc[(df["population"] == "Stage1_v22_approx_hi_le2019") & (df["estimator"] == "AIPW_RFReg_5fold") & (df["arm_or_contrast"] == "A_author_icu"), "ate_pct_pts"] = -3.50
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017") & (df["estimator"] == "AIPW_RFReg_5fold") & (df["arm_or_contrast"] == "Contrast_B_minus_A"), ["ate_pct_pts", "ci_lo_pct_pts", "ci_hi_pct_pts"]] = [-3.0, -4.5, -1.5]
    df.to_csv(p, index=False)

    # Mismatched R9 final admission count (1,400 vs 1,505)
    p = tmp_path / "R9_PMC13445343_ban_adhf_results.csv"
    df = pd.read_csv(p)
    df.loc[df["population"] == "Stage1_Full_v31", "n_adm_final"] = 1400
    df.to_csv(p, index=False)

    # Non-null R6 Stage-1 CI ([1.10, 1.50])
    p = tmp_path / "R6_PMC13783654_analysisA_full_rebuild.csv"
    df = pd.read_csv(p)
    df.loc[(df["population"] == "Stage1_Full_v31_Alb_lt30") & (df["horizon_d"] == 28), ["cox_hr", "cox_hr_lo", "cox_hr_hi"]] = [1.28, 1.10, 1.50]
    df.to_csv(p, index=False)

    mod = _load_builder()
    s1, sc = mod.build_scorecards(tmp_path, write=False)
    s1_i = s1.set_index("study_id")
    sc_i = sc.set_index("study_id")

    assert "mixed subject-level sample deviation" in s1_i.loc["R10", "baseline_concordance_note"]
    assert "Negative ATE direction" in s1_i.loc["R4", "baseline_concordance_note"]
    assert "95% CI excludes 0" in sc_i.loc["R4", "calibrated_interpretation"]
    assert "differs by -105 vs published" in s1_i.loc["R9", "baseline_concordance_note"]
    assert "Matches published" not in s1_i.loc["R9", "baseline_concordance_note"]
    assert "95% CI excludes 1" in s1_i.loc["R6", "baseline_concordance_note"]


def test_v18_all_ten_adversarial_counterexamples_and_boundary_precision(tmp_path: Path):
    """Regression suite covering every v1.7 adversarial counterexample across all 10 studies + boundary rounding."""
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, tmp_path / fp.name)

    # 1. R10 boundary rounding: 4,196 (-24.9911%) & 4,195 (-25.0089%) -> MUST display 25.01% >25%, NEVER 25.0% >25%
    #    PLUS negative cohort change (-10.36%) -> MUST say "contraction", NEVER "expansion"
    p = tmp_path / "R10_PMC13547183_analysisA_full_rebuild.csv"
    df = pd.read_csv(p)
    df.loc[df["population"] == "Stage1_Full_v31_BaseAndFuECG", "n_unique_subjects_base_ecg"] = 4196
    df.loc[df["population"] == "Stage1_Full_v31_Overlap_ge24h_BaseAndFu", "n_unique_subjects_base_ecg"] = 4195
    df.to_csv(p, index=False)
    p = tmp_path / "R10_PMC13547183_ddi_overlap_and_index_shift.csv"
    df = pd.read_csv(p)
    df.loc[df["population"] == "High_eMAR_Strict_ge2017", "net_cohort_expansion_C_over_A_pct"] = -10.36
    df.to_csv(p, index=False)

    # 2. R4 missing adjusted CI & zero valid draws -> MUST report "CI unavailable", NEVER "excludes zero"
    p = tmp_path / "R4_PMC11790099_causal_albumin_results.csv"
    df = pd.read_csv(p)
    m = (df["population"] == "High_eMAR_Strict_ge2017") & (df["estimator"] == "AIPW_RFReg_5fold") & (df["arm_or_contrast"] == "Contrast_B_minus_A")
    df.loc[m, ["ci_lo_pct_pts", "ci_hi_pct_pts", "n_boot_valid"]] = [float("nan"), float("nan"), 0]
    df.to_csv(p, index=False)

    # 3. R5 large C-A log-HR (+1.0000 [0.9000, 1.1000]) -> MUST NOT say "Low exposure-source sensitivity"
    p = tmp_path / "R5_PMC11167871_analysisB_common_paired_bootstrap.csv"
    df = pd.read_csv(p)
    m = (df["population"] == "High_eMAR_Strict_ge2017") & (df["metric"] == "log_hr_deathtime") & (df["arm_or_contrast"] == "C-A")
    df.loc[m, ["estimate", "ci_lo", "ci_hi"]] = [1.0000, 0.9000, 1.1000]
    df.to_csv(p, index=False)

    # 4. R2 large dAUROC (-0.3572 [-0.3772, -0.3372]) -> MUST NOT say "Stable aggregate discrimination"
    p = tmp_path / "R2_PMC13635169_ivos_paired_bootstrap.csv"
    df = pd.read_csv(p)
    m = (df["split"] == "Author_Temporal_Split_ge2019_Test") & (df["scope"] == "Analysis_B_Common_Test") & (df["contrast"] == "C-A_auroc")
    df.loc[m, ["estimate", "ci_lo", "ci_hi"]] = [-0.3572, -0.3772, -0.3372]
    df.to_csv(p, index=False)

    # 5. R7 zero paired contrasts and discordance -> MUST NOT say "Substantial"
    p = tmp_path / "R7_PMC12777454_paired_bootstrap.csv"
    df = pd.read_csv(p)
    df.loc[df["contrast"].isin(["AuthorMAP3_A_on_C_minus_A_internal", "StrictInpatient_AuthorMAP3_A_on_C_minus_A_internal"]), ["estimate", "ci_lo", "ci_hi"]] = [0.0, 0.0, 0.0]
    df.to_csv(p, index=False)
    p = tmp_path / "R7_PMC12777454_dualdb_label_affinity_audit.csv"
    df = pd.read_csv(p)
    df.loc[(df["database"] == "MIMIC-IV_Strict_NonObs_Inpatient_ge2017") & (df["arm"] == "A_author_rx"), "first_ap_discordant_vs_C_pct"] = 0.0
    df.to_csv(p, index=False)

    # 6. R6 altered A_vs_B and B_vs_C cells -> MUST attribute A misses B-positive vs B misses C-positive accurately
    p = tmp_path / "R6_PMC13783654_reclassification_cells.csv"
    df = pd.read_csv(p, dtype={"cell": str})
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (df["pair"] == "A_vs_B") & (df["cell"] == "01"), "n_stays"] = 11
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (df["pair"] == "A_vs_B") & (df["cell"] == "11"), "n_stays"] = 29
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (df["pair"] == "B_vs_C") & (df["cell"] == "01"), "n_stays"] = 9
    df.loc[(df["population"] == "High_eMAR_Strict_ge2017_Alb_lt30") & (df["pair"] == "B_vs_C") & (df["cell"] == "11"), "n_stays"] = 41
    df.to_csv(p, index=False)

    # 7. R9 zero bootstrap contrasts & altered de_unit ("mL/40mg") -> MUST NOT say "Substantial" or hardcoded "mL/mg"
    p = tmp_path / "R9_PMC13445343_ban_adhf_results.csv"
    df = pd.read_csv(p)
    df["de_unit"] = "mL/40mg"
    df.to_csv(p, index=False)
    p = tmp_path / "R9_PMC13445343_paired_bootstrap.csv"
    df = pd.read_csv(p)
    df[["estimate", "ci_lo", "ci_hi"]] = 0.0
    df.to_csv(p, index=False)

    # 8. NR3-1 zero historical nonascertainment -> MUST NOT say "Substantial"
    p = tmp_path / "NR3_PMC12925864_4level_forensic_audit.csv"
    df = pd.read_csv(p)
    df["nonascertainment_share_of_rx_pct"] = 0.0
    df.to_csv(p, index=False)

    # 9. NR3-2 zero Confirmed-only discrepancies + large downstream OW RD shift + worsening negctl OR
    p = tmp_path / "NR3_2_PMC13825851_nwicu_confirmed_audit.csv"
    df = pd.read_csv(p)
    df[["n_t0_only_confirmed", "pct_t0_only_confirmed", "n_ev_ap_from_confirmed_hosp_exit", "common_ap_discordant_confirmed_only"]] = 0
    df["crude_hr"] = 1.000
    df.to_csv(p, index=False)
    p = tmp_path / "NR3_2_PMC13825851_mimic4_downstream_results.csv"
    df = pd.read_csv(p)
    df.loc[df["arm"] == "A_author_verbatim", "n_eligible"] = 11000
    df.loc[df["arm"] == "C_rx2mar_ge2017", "negctl_hypo_or_7d"] = 1.3500
    df.to_csv(p, index=False)
    p = tmp_path / "NR3_2_PMC13825851_mimic4_paired_bootstrap.csv"
    df = pd.read_csv(p)
    m = (df["scope"] == "Union_Combined_rx2mar_vs_Author") & (df["metric"] == "ow_rd_7d_pp") & (df["arm_or_contrast"] == "C_rx2mar_ge2017_minus_A_author_verbatim")
    df.loc[m, ["estimate", "ci_lo", "ci_hi"]] = [3.50, 2.00, 5.00]
    df.to_csv(p, index=False)

    # 10. NR3-3 zero historical HC and ABX nonascertainment -> MUST NOT say "Substantial"
    p = tmp_path / "NR3_3_PMC12377302_era_and_blacklist_audit.csv"
    df = pd.read_csv(p)
    df[["hc_nonascertainment_pct", "abx_nonascertainment_pct"]] = 0.0
    df.to_csv(p, index=False)

    mod = _load_builder()
    s1, sc = mod.build_scorecards(tmp_path, write=False)
    s1_i = s1.set_index("study_id")
    sc_i = sc.set_index("study_id")

    # Assertions matching EVERY single v1.7 adversarial counterexample!
    assert "max |dev|=25.01% >25%" in s1_i.loc["R10", "baseline_concordance_note"]
    assert "-24.99%" in s1_i.loc["R10", "baseline_concordance_note"]
    assert "25.0% >25%" not in s1_i.loc["R10", "baseline_concordance_note"]
    assert "cohort contraction (-10.36%)" in sc_i.loc["R10", "calibrated_interpretation"]
    assert "expansion" not in sc_i.loc["R10", "calibrated_interpretation"].lower()

    assert "adjusted AIPW-RF(B-A)=-1.38 pp (CI unavailable)" in sc_i.loc["R4", "calibrated_interpretation"]

    assert "Elevated exposure-source sensitivity" in sc_i.loc["R5", "calibrated_interpretation"]
    assert "low exposure-source sensitivity" not in sc_i.loc["R5", "calibrated_interpretation"].lower()

    assert "Aggregate discrimination shift" in sc_i.loc["R2", "calibrated_interpretation"]
    assert "stable aggregate discrimination" not in sc_i.loc["R2", "calibrated_interpretation"].lower()

    assert "Minimal retrospective sequence" in sc_i.loc["R7", "calibrated_interpretation"]
    assert "substantial" not in sc_i.loc["R7", "calibrated_interpretation"].lower()

    assert "A' misses 11/40 Arm B-positive stays" in sc_i.loc["R6", "exposure_discordance_summary"]
    assert "Arm B eMAR-only misses 9/50 Arm C-positive stays" in sc_i.loc["R6", "exposure_discordance_summary"]

    assert "reported de_unit=mL/40mg" in s1_i.loc["R9", "baseline_concordance_note"]
    assert "mL/mg" not in s1_i.loc["R9", "baseline_concordance_note"]
    assert "mL/40mg" == sc_i.loc["R9", "metric_unit"]
    assert "Minimal dose-derived endpoint sensitivity" in sc_i.loc["R9", "calibrated_interpretation"]
    assert "substantial" not in sc_i.loc["R9", "calibrated_interpretation"].lower()

    assert "No historical coverage gap" in sc_i.loc["NR3-1", "calibrated_interpretation"]
    assert "substantial" not in sc_i.loc["NR3-1", "calibrated_interpretation"].lower()

    assert "No NWICU Confirmed-slot status discrepancies observed" in sc_i.loc["NR3-2", "calibrated_interpretation"]
    assert "misclassification" not in sc_i.loc["NR3-2", "calibrated_interpretation"].lower()
    assert "Downstream adjusted OW-CIF shift detected" in sc_i.loc["NR3-2", "calibrated_interpretation"]
    assert "moved further from null" in sc_i.loc["NR3-2", "calibrated_interpretation"]
    assert "differs by -7.45% vs GATE" in s1_i.loc["NR3-2", "baseline_concordance_note"]

    assert "No historical eMAR coverage gap" in sc_i.loc["NR3-3", "calibrated_interpretation"]
    assert "substantial" not in sc_i.loc["NR3-3", "calibrated_interpretation"].lower()


def test_v19_residual_caveats_and_secondary_ci_nan_elimination(tmp_path: Path):
    """Verify v1.9 fixes for R2/R7/R10/NR3-2 key_caveats plus zero literal `nan` when bootstrap CIs are unavailable."""
    # Case A: R2 patient-disjoint divergence, R7 pooled-vs-paired mismatch, R10 all-zero narrow CIs, NR3-2 zero discrepancy
    case_a = tmp_path / "case_a"
    case_a.mkdir()
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, case_a / fp.name)

    # R2 patient-disjoint diverges (-0.3572 dAUROC and 0 worklist shift/ineligibility)
    p = case_a / "R2_PMC13635169_ivos_paired_bootstrap.csv"
    df = pd.read_csv(p)
    df.loc[(df["split"] == "High_eMAR_PatientDisjoint_70_30") & (df["contrast"] == "C-A_auroc"), ["estimate", "ci_lo", "ci_hi"]] = [-0.3572, -0.3772, -0.3372]
    df.loc[(df["split"] == "High_eMAR_PatientDisjoint_70_30") & (df["contrast"] == "Top10_Joint36_minus_Apparent_pp"), ["estimate", "ci_lo", "ci_hi"]] = [0.0, 0.0, 0.0]
    df.to_csv(p, index=False)
    p = case_a / "R2_PMC13635169_ivos_worklist_audit.csv"
    df = pd.read_csv(p)
    df.loc[(df["split"] == "High_eMAR_PatientDisjoint_70_30") & (df["worklist_tier"] == "Top-10%"), "C36_ineligible_share_pct"] = 0.0
    df.to_csv(p, index=False)

    # R7 paired contrast mutated to 0 while pooled means remain -0.2276
    p = case_a / "R7_PMC12777454_paired_bootstrap.csv"
    df = pd.read_csv(p)
    df.loc[df["contrast"] == "AuthorMAP3_A_on_C_minus_A_internal", ["estimate", "ci_lo", "ci_hi"]] = [0.0, 0.0, 0.0]
    df.to_csv(p, index=False)

    # R10 all paired CIs exactly zero
    p = case_a / "R10_PMC13547183_paired_subject_bootstrap.csv"
    df = pd.read_csv(p)
    df.loc[df["metric"] == "cox_log_hr", ["estimate", "ci_lo", "ci_hi"]] = [0.0, 0.0, 0.0]
    df.to_csv(p, index=False)

    # NR3-2 zero NWICU and zero MIMIC-IV discrepancies
    p = case_a / "NR3_2_PMC13825851_nwicu_confirmed_audit.csv"
    df = pd.read_csv(p)
    df[["n_t0_only_confirmed", "pct_t0_only_confirmed", "n_ev_ap_from_confirmed_hosp_exit", "common_ap_discordant_confirmed_only"]] = 0
    df["crude_hr"] = 1.000
    df.to_csv(p, index=False)
    p = case_a / "NR3_2_PMC13825851_mimic4_era_audit.csv"
    df = pd.read_csv(p)
    df[["n_rx_pos_author_missed", "n_adult_first_icu"]] = 0
    df.to_csv(p, index=False)

    mod = _load_builder()
    s1_a, sc_a = mod.build_scorecards(case_a, write=False)
    s1_ai = s1_a.set_index("study_id")
    sc_ai = sc_a.set_index("study_id")

    assert "diverges in separate patient-disjoint 70/30 split" in s1_ai.loc["R2", "baseline_concordance_note"]
    assert "corroborated" not in s1_ai.loc["R2", "baseline_concordance_note"].lower()
    assert "diverges in separate patient-disjoint 70/30 split" in sc_ai.loc["R2", "key_caveat"]
    assert "corroborated" not in sc_ai.loc["R2", "key_caveat"].lower()

    assert "differs from paired contrast" in sc_ai.loc["R7", "key_caveat"]
    assert "matches paired contrast" not in sc_ai.loc["R7", "key_caveat"].lower()

    assert "narrow (max |log-HR|=0.0000" in sc_ai.loc["R10", "key_caveat"]
    assert "consequential" not in sc_ai.loc["R10", "key_caveat"].lower()

    assert "no NWICU status-semantic or MIMIC-IV era-filtering discrepancies were observed" in sc_ai.loc["NR3-2", "key_caveat"]
    assert "establish" not in sc_ai.loc["NR3-2", "key_caveat"].lower()

    # Case B: Missing CIs & zero valid draws across ALL 8 bootstrap studies (incl. NR3-2 MIMIC-IV & NWICU) -> ZERO literal `nan` anywhere in text!
    case_b = tmp_path / "case_b"
    case_b.mkdir()
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, case_b / fp.name)

    for fname, lo_c, hi_c in [
        ("R4_PMC11790099_causal_albumin_results.csv", "ci_lo_pct_pts", "ci_hi_pct_pts"),
        ("R5_PMC11167871_analysisB_common_paired_bootstrap.csv", "ci_lo", "ci_hi"),
        ("R2_PMC13635169_ivos_paired_bootstrap.csv", "ci_lo", "ci_hi"),
        ("R7_PMC12777454_paired_bootstrap.csv", "ci_lo", "ci_hi"),
        ("R6_PMC13783654_analysisB_paired_bootstrap.csv", "ci_lo", "ci_hi"),
        ("R9_PMC13445343_paired_bootstrap.csv", "ci_lo", "ci_hi"),
        ("R10_PMC13547183_paired_subject_bootstrap.csv", "ci_lo", "ci_hi"),
        ("NR3_2_PMC13825851_mimic4_paired_bootstrap.csv", "ci_lo", "ci_hi"),
        ("NR3_2_PMC13825851_nwicu_paired_bootstrap.csv", "ci_lo", "ci_hi"),
    ]:
        p = case_b / fname
        df = pd.read_csv(p)
        df[lo_c] = float("nan")
        df[hi_c] = float("nan")
        df["n_boot_valid"] = 0
        df.to_csv(p, index=False)

    s1_b, sc_b = mod.build_scorecards(case_b, write=False)
    sc_bi = sc_b.set_index("study_id")
    assert "Paired bootstrap 95% CIs are unavailable" in sc_bi.loc["R10", "key_caveat"]
    assert "indeterminate" in sc_bi.loc["R2", "key_caveat"].lower()
    assert "Indeterminate downstream adjusted OW-CIF sensitivity" in sc_bi.loc["NR3-2", "calibrated_interpretation"]
    for sid in ("R7", "R9", "R2", "R4", "R10", "R6", "R5", "NR3-2"):
        assert "[CI unavailable]" in sc_bi.loc[sid, "exposure_discordance_summary"]
        assert "CI unavailable" in sc_bi.loc[sid, "calibrated_interpretation"]


def test_v21_nr32_p0_05_attenuation_sign_flip_and_db_boot_counts(tmp_path: Path):
    """Regression suite covering ALL 4 independent-audit v2.0 P0-05 adversarial NR3-2 counterexamples."""
    # Case 1: Arm D crude RD = -7.500 (stronger magnitude, NOT attenuation!), NWICU ICU sign flip (+0.135 -> -0.164), NWICU B=500
    c1 = tmp_path / "c1"
    c1.mkdir()
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, c1 / fp.name)

    p = c1 / "NR3_2_PMC13825851_mimic4_downstream_results.csv"
    df = pd.read_csv(p)
    df.loc[df["arm"] == "D_rx_orders_ge2017", "crude_rd_7d_pp"] = -7.500
    df.to_csv(p, index=False)

    p = c1 / "NR3_2_PMC13825851_nwicu_downstream_results.csv"
    df = pd.read_csv(p)
    df.loc[df["arm"] == "NW_A_author_confirmed_applied", "icu_ow_rd_pp"] = 0.135
    df.loc[df["arm"] == "NW_C_rx2mar_applied_only", "icu_ow_rd_pp"] = -0.164
    df.to_csv(p, index=False)

    p = c1 / "NR3_2_PMC13825851_nwicu_paired_bootstrap.csv"
    df = pd.read_csv(p)
    df["n_boot_req"] = 500
    df.loc[(df["scope"] == "Union_NWICU_C_vs_A") & (df["metric"] == "icu_ow_rd_pp") & (df["arm_or_contrast"] == "NW_A_author"), "estimate"] = 0.135
    df.loc[(df["scope"] == "Union_NWICU_C_vs_A") & (df["metric"] == "icu_ow_rd_pp") & (df["arm_or_contrast"] == "NW_C_rx2mar"), "estimate"] = -0.164
    df.loc[(df["scope"] == "Union_NWICU_C_vs_A") & (df["metric"] == "icu_ow_rd_pp") & (df["arm_or_contrast"] == "C_minus_A"), ["estimate", "ci_lo", "ci_hi"]] = [-0.299, -0.55, 0.05]
    df.to_csv(p, index=False)

    mod = _load_builder()
    _, sc1 = mod.build_scorecards(c1, write=False)
    sc1_i = sc1.set_index("study_id")

    assert "increases in magnitude" in sc1_i.loc["NR3-2", "key_caveat"]
    assert "attenuates" not in sc1_i.loc["NR3-2", "key_caveat"].lower()
    assert "near-null sign reversal" in sc1_i.loc["NR3-2", "calibrated_interpretation"]
    assert "directionally stable" not in sc1_i.loc["NR3-2", "calibrated_interpretation"].lower()
    assert "MIMIC-IV B=1,000; NWICU ICU B=500, Hosp B=500" in sc1_i.loc["NR3-2", "bootstrap_type"]

    # Case 2: Arm D crude RD = +4.787 (sign reversal vs C=-4.787, NOT attenuation!)
    c2 = tmp_path / "c2"
    c2.mkdir()
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, c2 / fp.name)
    p = c2 / "NR3_2_PMC13825851_mimic4_downstream_results.csv"
    df = pd.read_csv(p)
    df.loc[df["arm"] == "D_rx_orders_ge2017", "crude_rd_7d_pp"] = 4.787
    df.to_csv(p, index=False)

    _, sc2 = mod.build_scorecards(c2, write=False)
    sc2_i = sc2.set_index("study_id")
    assert "reverses sign" in sc2_i.loc["NR3-2", "key_caveat"]
    assert "attenuates" not in sc2_i.loc["NR3-2", "key_caveat"].lower()


def test_v22_strict_diag_counts_and_zero_boundary_distinction(tmp_path: Path):
    """Regression suite covering ALL 3 independent-audit v2.1 P0-05 newly demonstrated counterexamples."""
    c = tmp_path / "c_v22"
    c.mkdir()
    for fp in OUT_DIR.glob("*.csv"):
        shutil.copy2(fp, c / fp.name)

    # 1. Mutate MIMIC strict n_t0_after_exit -> 7 (MUST NOT still print "0 post-exit t0")
    p = c / "NR3_2_PMC13825851_mimic4_downstream_results.csv"
    df = pd.read_csv(p)
    df.loc[df["arm"] == "C_rx2mar_strict_baseline_ge2017", "n_t0_after_exit"] = 7
    df.to_csv(p, index=False)

    # 2. Mutate NWICU strict n_curr_adm_dx_used -> 13 (MUST NOT still print "0 vs")
    # 3. Mutate NWICU ICU C -> 0.000 (reaching exact zero from +0.135 -> MUST NOT claim "sign reversal"!)
    p = c / "NR3_2_PMC13825851_nwicu_downstream_results.csv"
    df = pd.read_csv(p)
    df.loc[df["arm"] == "NW_C_rx2mar_strict_prior_dx", "n_curr_adm_dx_used"] = 13
    df.loc[df["arm"] == "NW_A_author_confirmed_applied", "icu_ow_rd_pp"] = 0.135
    df.loc[df["arm"] == "NW_C_rx2mar_applied_only", "icu_ow_rd_pp"] = 0.000
    df.to_csv(p, index=False)

    p = c / "NR3_2_PMC13825851_nwicu_paired_bootstrap.csv"
    df = pd.read_csv(p)
    df.loc[(df["scope"] == "Union_NWICU_C_vs_A") & (df["metric"] == "icu_ow_rd_pp") & (df["arm_or_contrast"] == "NW_A_author"), "estimate"] = 0.135
    df.loc[(df["scope"] == "Union_NWICU_C_vs_A") & (df["metric"] == "icu_ow_rd_pp") & (df["arm_or_contrast"] == "NW_C_rx2mar"), "estimate"] = 0.000
    m = (df["scope"] == "Union_NWICU_C_vs_A") & (df["metric"] == "icu_ow_rd_pp") & (df["arm_or_contrast"] == "C_minus_A")
    df.loc[m, ["estimate", "ci_lo", "ci_hi"]] = [-0.135, -0.35, 0.15]
    df.to_csv(p, index=False)

    mod = _load_builder()
    _, sc = mod.build_scorecards(c, write=False)
    sc_i = sc.set_index("study_id")

    assert "7 post-exit t0 vs 22 in author A" in sc_i.loc["NR3-2", "key_caveat"]
    assert "(0 post-exit t0" not in sc_i.loc["NR3-2", "key_caveat"]
    assert "(13 vs 489 current-adm comorbidity-dx stays" in sc_i.loc["NR3-2", "key_caveat"]
    assert "(0 vs 489" not in sc_i.loc["NR3-2", "key_caveat"]
    assert "reaching exact zero without reversing sign" in sc_i.loc["NR3-2", "calibrated_interpretation"]
    assert "sign reversal" not in sc_i.loc["NR3-2", "calibrated_interpretation"].lower()
    assert "directionally stable" not in sc_i.loc["NR3-2", "calibrated_interpretation"].lower()


def test_v23_full_precision_sign_zero_origin_and_tq_csv_mutations(tmp_path: Path):
    """Regression suite covering ALL independent-audit v2.2 P0-05A/B (+-0.0004, 0->nonzero) & P0-01 CSV mutations."""
    mod = _load_builder()

    def _run_nw_icu_case(name: str, a_val: float, c_val: float, hosp_a: float | None = None, hosp_c: float | None = None, mutate_tq: bool = False):
        d = tmp_path / name
        d.mkdir()
        for fp in OUT_DIR.glob("*.csv"):
            shutil.copy2(fp, d / fp.name)
        p_res = d / "NR3_2_PMC13825851_nwicu_downstream_results.csv"
        df_r = pd.read_csv(p_res)
        df_r.loc[df_r["arm"] == "NW_A_author_confirmed_applied", "icu_ow_rd_pp"] = round(a_val, 3)
        df_r.loc[df_r["arm"] == "NW_C_rx2mar_applied_only", "icu_ow_rd_pp"] = round(c_val, 3)
        if hosp_a is not None and hosp_c is not None:
            df_r.loc[df_r["arm"] == "NW_A_author_confirmed_applied", "hosp_ow_rd_pp"] = round(hosp_a, 3)
            df_r.loc[df_r["arm"] == "NW_C_rx2mar_applied_only", "hosp_ow_rd_pp"] = round(hosp_c, 3)
        df_r.to_csv(p_res, index=False)

        p_bt = d / "NR3_2_PMC13825851_nwicu_paired_bootstrap.csv"
        df_b = pd.read_csv(p_bt)
        df_b.loc[(df_b["scope"] == "Union_NWICU_C_vs_A") & (df_b["metric"] == "icu_ow_rd_pp") & (df_b["arm_or_contrast"] == "NW_A_author"), "estimate"] = a_val
        df_b.loc[(df_b["scope"] == "Union_NWICU_C_vs_A") & (df_b["metric"] == "icu_ow_rd_pp") & (df_b["arm_or_contrast"] == "NW_C_rx2mar"), "estimate"] = c_val
        df_b.loc[(df_b["scope"] == "Union_NWICU_C_vs_A") & (df_b["metric"] == "icu_ow_rd_pp") & (df_b["arm_or_contrast"] == "C_minus_A"), ["estimate", "ci_lo", "ci_hi"]] = [c_val - a_val, (c_val - a_val) - 0.3, (c_val - a_val) + 0.3]
        if hosp_a is not None and hosp_c is not None:
            df_b.loc[(df_b["scope"] == "Union_NWICU_C_vs_A") & (df_b["metric"] == "hosp_ow_rd_pp") & (df_b["arm_or_contrast"] == "NW_A_author"), "estimate"] = hosp_a
            df_b.loc[(df_b["scope"] == "Union_NWICU_C_vs_A") & (df_b["metric"] == "hosp_ow_rd_pp") & (df_b["arm_or_contrast"] == "NW_C_rx2mar"), "estimate"] = hosp_c
            df_b.loc[(df_b["scope"] == "Union_NWICU_C_vs_A") & (df_b["metric"] == "hosp_ow_rd_pp") & (df_b["arm_or_contrast"] == "C_minus_A"), ["estimate", "ci_lo", "ci_hi"]] = [hosp_c - hosp_a, (hosp_c - hosp_a) - 0.3, (hosp_c - hosp_a) + 0.3]
        df_b.to_csv(p_bt, index=False)

        if mutate_tq:
            p_tq = d / "NR3_2_PMC13825851_temporal_audit_qualifications.csv"
            df_t = pd.read_csv(p_tq)
            df_t["m4_dischnote_home_med_excl_n"] = 999
            df_t["m4_scr_storetime_gt_t0_n"] = 555
            df_t["nw_curr_adm_gib_excl_n"] = 42
            df_t.to_csv(p_tq, index=False)

        _, sc_out = mod.build_scorecards(d, write=False)
        return sc_out.set_index("study_id").loc["NR3-2"]

    # 1. Full-precision crossing concealed by 3-dec rounding (+0.135 -> -0.0004)
    r_neg = _run_nw_icu_case("fp_cross", 0.135, -0.0004)
    assert "near-null sign reversal" in r_neg["calibrated_interpretation"]
    assert "reaching exact zero" not in r_neg["calibrated_interpretation"].lower()

    # 2. Full-precision same sign concealed by 3-dec rounding (+0.135 -> +0.0004)
    r_pos = _run_nw_icu_case("fp_same", 0.135, 0.0004)
    assert "directionally stable" in r_pos["calibrated_interpretation"]
    assert "reaching exact zero" not in r_pos["calibrated_interpretation"].lower()

    # 3. Departure from exact zero (0.0 -> -0.164 and 0.0 -> +0.164)
    r_dep_neg = _run_nw_icu_case("dep_neg", 0.0, -0.164)
    assert "departing exact zero without reversing sign" in r_dep_neg["calibrated_interpretation"]
    assert "reaching exact zero" not in r_dep_neg["calibrated_interpretation"].lower()

    r_dep_pos = _run_nw_icu_case("dep_pos", 0.0, 0.164)
    assert "departing exact zero without reversing sign" in r_dep_pos["calibrated_interpretation"]

    # 4. Simultaneous departure from zero (ICU 0 -> +0.164) and arrival at zero (Hosp -0.15 -> 0.0, CI spans 0) + dynamic temporal qualification counts
    r_both = _run_nw_icu_case("both_zero", 0.0, 0.164, hosp_a=-0.15, hosp_c=0.0, mutate_tq=True)
    assert "transitioning to and from exact zero without reversing sign" in r_both["calibrated_interpretation"]
    assert "[999 stays]" in r_both["key_caveat"]
    assert "[555 scr storetime>t0]" in r_both["key_caveat"]
    assert "[42 stays]" in r_both["key_caveat"]
