"""
Comprehensive Unit & Invariant Test Suite for rx2mar v2.0.
Explicitly guards against every v1.0 bug and every independent audit finding:
  - Ontology edge cases (aspartame, unresolved routes, heparin/KCl separation, typo cleanup)
  - NWICU 9,999,999 laboratory sentinel sanitization
  - Active-order interval vs newly started prescription windowing
  - 5-state mutually exclusive provenance + 5-paradigm benchmark alignment
  - Exact Decimal KDIGO 2012 rolling 48-hour AKI (0.7 - 0.4 >= 0.3!)
  - Aalen-Johansen competing-risk CIF exactness
  - Scale-invariant Overlap Weighting (10x weight rescaling == identical estimate)
  - Common-population G-computation ΔRD + patient-clustered bootstrap
  - QBA v2 (Outcome-free PV, Full PV, Se/Sp reparameterized, Tipping-point grid)
"""
from pathlib import Path
import numpy as np
import pandas as pd
import pytest

from rx2mar.ontology import (
    DrugOntologyV2,
    DrugSpecV2,
    classify_clinical_role,
    resolve_route_category,
    resolve_route_dual_track,
    sanitize_lab_values,
    eval_censored_threshold,
    clean_formulary_token,
    is_hemolyzed_comment,
    select_as_of_route,
)
from rx2mar.episodes import compute_active_order_flag, classify_five_states, build_five_extraction_paradigms, summarize_five_states
from rx2mar.audit import exposure_confusion_metrics, four_conditional_rates, differential_misclassification_test, classify_route_qc_tier
from rx2mar.outcomes import (
    compute_kdigo_creatinine_aki_decimal,
    aalen_johansen_cif,
    fit_scale_invariant_ow_rd_and_lor,
    paired_landmark_distortion,
    pd_triangulation_ancova,
)
from rx2mar.qba import (
    BetaPrior,
    invert_2x2_exposure,
    probabilistic_qba_2x2,
    record_level_qba_logistic,
    conditional_pv_qba_v2,
    sesp_reparameterized_qba_v2,
    qba_tipping_point_grid,
)


ONT_V2 = Path(__file__).resolve().parents[1] / "configs" / "drug_ontology_v2.json"


def test_ontology_v2_regex_and_route_safety():
    ont = DrugOntologyV2.from_file(ONT_V2)

    # 1. Insulin must NOT match Cholestyramine-aspartame or Psyllium, MUST match Insulin Aspart
    ins_df = pd.DataFrame({
        "drug": ["Insulin Aspart", "Cholestyramine-aspartame", "Psyllium w/ Aspartame", "Insulin Syringe", "Insulin Glargine"],
        "route": ["SC", "PO", "PO", "SC", "SC"],
    })
    m_ins, _ = ont.drugs["insulin"].match_with_route_status(ins_df["drug"], ins_df["route"])
    assert list(m_ins) == [True, False, False, False, True]

    # 2. Vancomycin & Heparin with unresolved route MUST NOT silently coerce to IV!
    v_df = pd.DataFrame({
        "drug": ["Vancomycin", "Vancomycin", "Vancomycin", "Vancomycin Oral Liquid"],
        "route": ["IV", None, "PO", "PO"],
    })
    m_v, rs_v = ont.drugs["vancomycin_iv"].match_with_route_status(v_df["drug"], v_df["route"])
    assert list(m_v) == [True, False, False, False]
    assert list(rs_v) == ["iv", "unresolved_orphan", "enteral", "not_evaluated"]

    h_df = pd.DataFrame({
        "drug": [
            "Heparin", "Heparin", "Heparin", "Heparin Flush (10 units/ml)", "Heparin",
            "HEPARIN (PORCINE) IN 5 % DEX 25,000 UNIT/250 ML IV INFUSION",
            "HEPARIN, PORCINE (PF) 100 UNITS/ML IV SYRG",
        ],
        "route": [None, None, "SC", "IV", None, "Intravenous", "Intravenous"],
        "prod": [
            "Heparin 25,000 units / 250 mL D5W IV SolP",
            "Heparin 5,000 units/mL Vial",
            "Heparin",
            "Heparin Flush",
            "Heparin",  # truly unresolved
            "100 UNIT/ML",  # therapeutic 25,000U/250mL bag has 100 U/mL strength — MUST stay IV therapeutic!
            "100 UNIT/ML SYRG",  # flush syringe — MUST be excluded!
        ],
    })
    m_hiv, rs_h = ont.drugs["heparin_iv_therapeutic"].match_with_route_status(h_df["drug"], h_df["route"], h_df["prod"])
    m_hsc, _ = ont.drugs["heparin_subq_prophylactic"].match_with_route_status(h_df["drug"], h_df["route"], h_df["prod"])
    assert list(m_hiv) == [True, False, False, False, False, True, False]
    assert list(m_hsc) == [False, True, True, False, False, False, False]
    assert rs_h.iloc[4] == "unresolved_orphan"

    # 3. KCl replacement excludes 1000 mL maintenance IV premix fluids & Kayexalate
    k_df = pd.DataFrame({
        "drug": ["Potassium Chloride", "KCl 20 mEq in 0.9% NaCl 1000 mL", "Sodium Polystyrene Sulfonate", "K-Dur 20 mEq"],
        "route": ["PO", "IV", "PO", "PO"],
    })
    m_k, _ = ont.drugs["potassium_chloride_replacement"].match_with_route_status(k_df["drug"], k_df["route"])
    assert list(m_k) == [True, False, False, True]

    # 4. Formulary cleaner removes noise & repairs truncated strings
    assert clean_formulary_token("piggyback") is None
    assert clean_formulary_token("PACU") is None
    assert clean_formulary_token("NaCl 0.9%") is None
    assert clean_formulary_token("vancomyci") == "vancomycin"
    assert clean_formulary_token("Fentanyl Citrate 50 mcg/mL") == "fentanyl_citrate"


def test_nwicu_9999999_lab_sanitizer():
    vnum = pd.Series([1.2, 9999999.0, 9999999.0, -5.0, 42.3, np.nan])
    raw = pd.Series(["1.2", ">150", "9999999", "-5.0", "42.3", ""])
    clean, flag = sanitize_lab_values(vnum, raw, plausible_min=0.1, plausible_max=200.0)
    assert clean.iloc[0] == pytest.approx(1.2)
    assert flag.iloc[0] == "exact"
    assert clean.iloc[1] == pytest.approx(150.0)
    assert flag.iloc[1] == "gt_censored"
    assert np.isnan(clean.iloc[2])
    assert flag.iloc[2] == "sentinel_invalid"
    assert np.isnan(clean.iloc[3])
    assert flag.iloc[3] == "sentinel_invalid"
    assert clean.iloc[4] == pytest.approx(42.3)
    assert flag.iloc[5] == "missing"


def test_active_order_vs_new_start_and_five_paradigms():
    orders = pd.DataFrame({
        "start_hr": [-10.0, 2.0, -48.0, 24.0, 25.0],
        "stop_hr": [12.0, 30.0, -12.0, 48.0, 72.0],
    })
    is_new, is_act = compute_active_order_flag(orders, "start_hr", "stop_hr", window_lo=-6.0, window_hi=24.0)
    # Row 0: started -10h, active until +12h -> NOT new_start, YES active! (NWICU Warfarin 01 fix!)
    # Row 1: started +2h -> YES new_start, YES active
    # Row 2: stopped -12h -> NO, NO
    # Row 3: started exactly at +24.0h -> half-open [−6, 24) excludes 24.0!
    assert list(is_new) == [False, True, False, False, False]
    assert list(is_act) == [True, True, False, False, False]

    # 5-state classification + 5 paradigms
    states = classify_five_states(
        has_rx=[1, 1, 1, 0, 0, 0, 0],
        has_admin=[1, 0, 0, 1, 1, 0, 0],
        has_upstream_order=[1, 1, 1, 1, 0, 0, 1],
        has_explicit_not_given=[0, 1, 0, 0, 0, 0, 0],
        has_pyxis=[0, 0, 0, 0, 0, 1, 0],
    )
    assert list(states) == [1, 21, 22, 3, 4, 51, 52]
    summ = summarize_five_states(states)
    assert summ["st2a_rx_explicit_ng"] == 1 and summ["st3_admin_upstream_order"] == 1

    # Verify raw eMAR (P3) traps explicit Not Given as exposed whereas rx2mar (P5) excludes it
    p5 = build_five_extraction_paradigms(
        rx_new_start=[1, 1, 0], rx_active=[1, 1, 0], icu_inputevents=[0, 0, 1],
        emar_any_raw=[1, 1, 0], emar_clean_given=[1, 0, 0],
    )
    assert list(p5["P3_raw_emar_unclean"]) == [1, 1, 0]
    assert list(p5["P4_clean_emar_only"]) == [1, 0, 0]
    assert list(p5["P5_rx2mar_reconciled"]) == [1, 0, 1]


def test_kdigo_decimal_exact_48h_boundary():
    # Crucial IEEE-754 test: in Python float, 0.7 - 0.4 == 0.29999999999999993 < 0.3!
    # Also test exact rolling 48h vs 49h for 1.0 -> 1.3 (which is <1.5x baseline, so ONLY 48h rule matters!)
    cr_df = pd.DataFrame({
        "hadm_id": [1, 1, 2, 2, 3, 3, 4, 4],
        "hrs":     [2.0, 50.0, 2.0, 50.0, 2.0, 51.0, 2.0, 10.0],
        "valuenum":[0.4, 0.7,  1.0, 1.3,  1.0, 1.3,  1.0, 1.5],
    })
    base_s = pd.Series({1: 0.4, 2: 1.0, 3: 1.0, 4: 1.0})
    res = compute_kdigo_creatinine_aki_decimal(cr_df, base_cr_series=base_s, window_lo=24.0, window_hi=168.0)
    # hadm 1: 0.4 -> 0.7 at exact 48.0h gap -> MUST be AKI Stage 1!
    assert res.loc[1, "aki_stage1_plus"] == 1 and res.loc[1, "pre_landmark_aki"] == 0
    # hadm 2: 1.0 -> 1.3 at exact 48.0h gap -> MUST be AKI Stage 1!
    assert res.loc[2, "aki_stage1_plus"] == 1
    # hadm 3: 1.0 -> 1.3 at 49.0h gap (>48h and <1.5x) -> MUST NOT be AKI!
    assert res.loc[3, "aki_stage1_plus"] == 0
    # hadm 4: 1.0 -> 1.5 at 10.0h (<24h) -> flagged as pre_landmark_aki!
    assert res.loc[4, "pre_landmark_aki"] == 1 and res.loc[4, "aki_stage1_plus"] == 0


def test_aalen_johansen_exact_competing_risks():
    # 4 patients:
    # t=10: 1 event (status=1), risk set=4 -> d1/Y = 1/4 = 0.25, S(10)=0.75
    # t=20: 1 competing discharge (status=2), risk set=3 -> CIF2 += 0.75*(1/3)=0.25, S(20)=0.50
    # t=30: 1 event (status=1), risk set=2 -> CIF1 += 0.50*(1/2)=0.25 -> total CIF1=0.50, S(30)=0.25
    # t=72: 1 censored (status=0)
    out = aalen_johansen_cif([10.0, 20.0, 30.0, 72.0], [1, 2, 1, 0], horizon=72.0)
    assert out["cif_event"] == pytest.approx(0.50)
    assert out["cif_competing"] == pytest.approx(0.25)
    assert out["event_free_surv"] == pytest.approx(0.25)


def test_overlap_weighting_scale_invariance_and_common_pop_distortion():
    rng = np.random.default_rng(77)
    n = 1500
    x = rng.normal(0, 1, size=n)
    e = (rng.random(n) < 1 / (1 + np.exp(-(0.6 * x - 0.3)))).astype(float)
    y = (rng.random(n) < 1 / (1 + np.exp(-(-1.8 + 0.9 * e + 0.5 * x)))).astype(float)
    X = x.reshape(-1, 1)

    rd1, lor1 = fit_scale_invariant_ow_rd_and_lor(y, e, X, weight_scale=1.0)
    rd10, lor10 = fit_scale_invariant_ow_rd_and_lor(y, e, X, weight_scale=10.0)
    rd001, lor001 = fit_scale_invariant_ow_rd_and_lor(y, e, X, weight_scale=0.01)
    assert abs(rd1 - rd10) < 1e-12 and abs(lor1 - lor10) < 1e-12
    assert abs(rd1 - rd001) < 1e-12 and abs(lor1 - lor001) < 1e-12

    # Inject substantial Rx-not-given (FP) misclassification -> Rx RD should attenuate vs Admin RD
    rx = np.where(e == 1, (rng.random(n) < 0.85).astype(int), (rng.random(n) < 0.30).astype(int))
    df = pd.DataFrame({
        "subject_id": np.repeat(np.arange(n // 2), 2),
        "y": y, "rx": rx, "adm": e.astype(int), "x": x,
    })
    res = paired_landmark_distortion(df, "y", "rx", "adm", ["x"], subject_col="subject_id", n_boot=60, seed=42)
    assert res["delta_rd"] > 0.03
    assert res["delta_rd_lo"] > 0.0
    assert res["delta_log_or"] > 0.20


def test_four_conditional_rates_decoupled_from_icu_share():
    # 100 admins: 10 ICU, of which 5 missed by eMAR -> r4 must be 0.50 (NOT 0.05!)
    rx = np.ones(100, dtype=int)
    adm = np.ones(100, dtype=int)
    up = np.ones(100, dtype=int)
    icu = np.array([1] * 10 + [0] * 90)
    em = np.array([0] * 5 + [1] * 95)
    r = four_conditional_rates(rx, adm, up, em, icu)
    assert r["r4_emar_absent_given_icu"] == pytest.approx(0.50)
    assert r["icu_share_of_admin"] == pytest.approx(0.10)


def test_fast_logit_irls_matches_statsmodels_exactly():
    import statsmodels.api as sm
    from rx2mar.outcomes import _fast_logit_irls

    rng = np.random.default_rng(7)
    n = 1200
    X = np.column_stack([np.ones(n), rng.normal(size=(n, 4))])
    beta_true = np.array([-1.2, 0.7, -0.5, 0.3, 0.9])
    y = (rng.random(n) < 1.0 / (1.0 + np.exp(-(X @ beta_true)))).astype(float)

    b_fast, se_fast, ok = _fast_logit_irls(y, X)
    res_sm = sm.GLM(y, X, family=sm.families.Binomial()).fit(disp=False)
    assert ok is True
    assert np.max(np.abs(b_fast - res_sm.params)) < 1e-5
    assert np.max(np.abs(se_fast - res_sm.bse)) < 1e-5

    # Exact equivalence of frequency-weighted bootstrap vs explicit duplicated rows
    fw = np.array([2.0 if i % 3 == 0 else (0.0 if i % 5 == 0 else 1.0) for i in range(n)])
    dup_idx = np.repeat(np.arange(n), fw.astype(int))
    b_fw, _, ok_fw = _fast_logit_irls(y[fw > 0], X[fw > 0], freq_w=fw[fw > 0], ridge=0.0)
    b_dup, _, ok_dup = _fast_logit_irls(y[dup_idx], X[dup_idx], ridge=0.0)
    assert ok_fw and ok_dup
    assert np.max(np.abs(b_fw - b_dup)) < 1e-10

    # Quasi-complete separation guard: rare covariate with 0 events still converges cleanly!
    X_sep = np.column_stack([X, np.where((np.arange(n) < 30) & (y == 0), 1.0, 0.0)])
    b_sep, se_sep, ok_sep = _fast_logit_irls(y, X_sep)
    assert ok_sep and np.all(np.isfinite(b_sep)) and np.all(np.isfinite(se_sep))


def test_qba_v2_comparators_and_tipping_point_grid():
    rng = np.random.default_rng(101)
    def make_cohort(n_rows, seed_off):
        r2 = np.random.default_rng(seed_off)
        x = r2.normal(0, 1, size=n_rows)
        a_true = (r2.random(n_rows) < 1 / (1 + np.exp(-(0.5 * x - 0.6)))).astype(int)
        y = (r2.random(n_rows) < 1 / (1 + np.exp(-(-2.0 + 1.1 * a_true + 0.6 * x)))).astype(int)
        r_obs = np.where(a_true == 1, (r2.random(n_rows) < 0.85).astype(int), (r2.random(n_rows) < 0.25).astype(int))
        return pd.DataFrame({"y": y, "r_obs": r_obs, "a_true": a_true, "x": x})

    df_val = make_cohort(3000, 10)
    df_tgt = make_cohort(3000, 20)

    res_noy = conditional_pv_qba_v2(df_val, df_tgt, "y", "r_obs", "a_true", ["x"], include_outcome_in_pv=False, n_iter=60, seed=1)
    res_wy = conditional_pv_qba_v2(df_val, df_tgt, "y", "r_obs", "a_true", ["x"], include_outcome_in_pv=True, n_iter=60, seed=1)
    res_ss = sesp_reparameterized_qba_v2(df_val, df_tgt, "y", "r_obs", "a_true", ["x"], n_iter=60, seed=1)

    # Full PV and Se/Sp reparameterized should substantially reduce RD & log-OR error vs naive Rx!
    assert res_wy["abs_err_rd_qba"] < res_wy["abs_err_rd_naive"]
    assert res_ss["abs_err_rd_qba"] < res_wy["abs_err_rd_naive"]
    assert np.isfinite(res_noy["rd_qba_median"])

    tp = qba_tipping_point_grid(df_val, df_tgt, "y", "r_obs", "a_true", ["x"], odds_multipliers=(0.5, 1.0, 2.0), n_iter=30, seed=1)
    assert len(tp) == 6
    assert set(tp["shift_mode"]) == {"uniform_ppv_shift", "differential_y_shift"}


def test_as_of_route_no_future_leakage_and_ed_unique_link():
    t_admin = pd.Timestamp("2150-05-01 10:00:00")
    t_prior = pd.Timestamp("2150-05-01 09:00:00")
    t_future = pd.Timestamp("2150-05-01 12:00:00")

    # Future POE/pharmacy records MUST be rejected!
    assert select_as_of_route(t_admin, None, [("IV", t_future), ("PO", t_future)]) is None
    # Strictly prior fallback is accepted, and direct route always takes priority
    assert select_as_of_route(t_admin, None, [("IV", t_future), ("PO", t_prior)]) == "PO"
    assert select_as_of_route(t_admin, "IVPB", [("PO", t_prior)]) == "IVPB"

    # Cross-admission uniqueness rule for NULL hadm_id ED labs:
    # A lab matching 2 admissions (even if only 1 is >=24h adult) MUST be dropped!
    all_adms = pd.DataFrame({
        "subject_id": [1, 1, 2],
        "hadm_id": [101, 102, 201],
        "edregtime": [pd.Timestamp("2150-01-01 08:00"), pd.Timestamp("2150-01-01 10:00"), pd.Timestamp("2150-01-01 08:00")],
        "admittime": [pd.Timestamp("2150-01-01 11:00"), pd.Timestamp("2150-01-01 14:00"), pd.Timestamp("2150-01-01 11:00")],
    })
    labs = pd.DataFrame({
        "lab_id": [1, 2],
        "subject_id": [1, 2],
        "charttime": [pd.Timestamp("2150-01-01 10:30"), pd.Timestamp("2150-01-01 09:30")],
    })
    m = labs.merge(all_adms, on="subject_id")
    m = m[m["edregtime"].notna() & (m["charttime"] >= m["edregtime"]) & (m["charttime"] <= m["admittime"])]
    cnt = m.groupby("lab_id")["hadm_id"].nunique()
    uniq_labs = cnt[cnt == 1].index.tolist()
    assert uniq_labs == [2]  # lab 1 matched both 101 and 102 -> excluded!


def test_hemolysis_negation_semantics_and_kcl_word_boundary():
    # True hemolysis MUST be excluded
    assert is_hemolyzed_comment("hemolysis falsely elevates this test.") is True
    assert is_hemolyzed_comment("slightly hemolyzed specimen. hemolysis falsely elevates k.") is True
    assert is_hemolyzed_comment("verified. grossly hemolyzed.") is True
    assert is_hemolyzed_comment("qns to verify. hemolyzed.") is True
    assert is_hemolyzed_comment("verified. hemolysed.") is True

    # Verified NOT hemolyzed / QNS-to-check MUST be preserved!
    assert is_hemolyzed_comment("specimen not hemolyzed.") is False
    assert is_hemolyzed_comment(">10.0*. specimen not hemolyzed.") is False
    assert is_hemolyzed_comment("verified. not hemolysed.") is False
    assert is_hemolyzed_comment("verified. not-hemolyzed.") is False
    assert is_hemolyzed_comment("verified. no hemolysis present.") is False
    assert is_hemolyzed_comment("verified. non-hemolyzed.") is False
    assert is_hemolyzed_comment("verified. qns to check hemolysis.") is False
    assert is_hemolyzed_comment("verified. qns to verify hemolysis.") is False
    assert is_hemolyzed_comment(None) is False

    # Verify PostgreSQL SQL regexes use \ykcl\y (NEVER broken POSIX \bkcl\b in SQL!)
    root = Path(__file__).resolve().parents[1]
    txt_m4 = (root / "scripts/v2_10a_build_mimic4.py").read_text(encoding="utf-8")
    sql_block_m4 = txt_m4.split("sql_rx_pat = (")[1].split(")")[0]
    assert r"\ykcl\y" in sql_block_m4 and r"\bkcl\b" not in sql_block_m4

    txt_eicu = (root / "scripts/v2_10c_build_eicu.py").read_text(encoding="utf-8")
    sql_lines_eicu = [ln for ln in txt_eicu.splitlines() if "~*" in ln and "kcl" in ln.lower()]
    assert len(sql_lines_eicu) == 1
    assert r"\\ykcl\\y" in sql_lines_eicu[0] and r"\\bkcl\\b" not in sql_lines_eicu[0]


def test_kdigo_aki_forbids_future_low_creatinine_and_post_exit_events():
    # Case 1: Cr = 1.6 at t=0h, then drops to 0.9 at t=5h (resolving pre-existing elevation).
    # MUST NOT trigger pre-landmark AKI from the later 0.9 value!
    # Case 2: Cr rises at t=60h, AFTER patient exited at exit_hr=40h -> MUST NOT trigger inpatient AKI!
    # Case 3: Genuine rise from 1.0 at t=2h to 1.5 at t=50h (within 7 days, <= exit_hr=96h) -> MUST trigger Stage 1+!
    cr = pd.DataFrame({
        "hadm_id": [1, 1, 2, 2, 3, 3],
        "hrs":     [0.0, 5.0, 2.0, 60.0, 2.0, 50.0],
        "valuenum":[1.6, 0.9, 1.0,  2.2, 1.0,  1.5],
    })
    exit_s = pd.Series({1: 72.0, 2: 40.0, 3: 96.0})
    out = compute_kdigo_creatinine_aki_decimal(cr, exit_hr_series=exit_s, window_lo=24.0, window_hi=168.0)

    assert out.loc[1, "pre_landmark_aki"] == 0
    assert out.loc[1, "aki_stage1_plus"] == 0
    assert out.loc[2, "aki_stage1_plus"] == 0  # post-exit lab at 60h > 40h excluded!
    assert out.loc[3, "pre_landmark_aki"] == 0
    assert out.loc[3, "aki_stage1_plus"] == 1
    assert out.loc[3, "aki_first_time_hr"] == pytest.approx(50.0)


def test_landmark_pre_exit_and_post_exit_event_exclusion():
    # Production-level test calling v2_12.run_pd_probe and v2_13.run_competing_and_ascertainment directly!
    import importlib.util
    root = Path(__file__).resolve().parents[1]

    # 1. Verify v2_12.run_pd_probe excludes post-exit labs strictly!
    spec12 = importlib.util.spec_from_file_location("v2_12", root / "scripts/v2_12_pillar3_clockA_triangulation.py")
    m12 = importlib.util.module_from_spec(spec12)
    spec12.loader.exec_module(m12)

    n_syn = 24
    coh_syn = pd.DataFrame({"hadm_id": np.arange(1, n_syn + 1), "exit_hr": [30.0] + [100.0] * (n_syn - 1)})
    ev_syn = pd.DataFrame({
        "hadm_id": np.arange(1, n_syn + 1),
        "drug_key": "warfarin",
        "rx_act24": [1] * n_syn,
        "admin24": [1] * 12 + [0] * 12,
        "emar_sched_hr": [4.0] * n_syn,
        "rx_start_hr": [4.0] * n_syn,
        "first_admin_24h": [4.0] * 12 + [np.nan] * 12,
        "first_admin_any120": [4.0] * 12 + [np.nan] * 12,
    })
    # Patient 1 has post-lab at hr=50 > exit_hr=30 -> MUST be excluded!
    labs_syn = pd.concat([
        pd.DataFrame({"hadm_id": np.arange(1, n_syn + 1), "lab_type": "inr", "hrs": 2.0, "valuenum": 1.2}),
        pd.DataFrame({"hadm_id": np.arange(1, n_syn + 1), "lab_type": "inr", "hrs": 50.0, "valuenum": [2.5] * 12 + [1.2] * 12}),
    ], ignore_index=True)
    res12 = m12.run_pd_probe(
        coh_syn, ev_syn, labs_syn, "warfarin", "inr", -24.0, 24.0, 96.0,
        lambda b: b <= 2.0, lambda b, p: (p - b) >= 0.3, 0.25, "SYN", "Warfarin",
    )
    assert res12[0]["n_11"] == 11  # patient 1 dropped because post-lab at 50h > exit_hr 30h!

    # 2. Verify v2_13.run_competing_and_ascertainment excludes pre-24h exits and post-exit events!
    spec13 = importlib.util.spec_from_file_location("v2_13", root / "scripts/v2_13_pillar3_clockB_distortion_and_competing.py")
    m13 = importlib.util.module_from_spec(spec13)
    spec13.loader.exec_module(m13)
    sub13 = pd.DataFrame({
        "subject_id": [1, 2, 3],
        "exit_hr": [20.0, 48.0, 72.0],
        "rx": [1, 1, 1], "adm": [1, 1, 1],
        "ev": [1, 1, 1], "hr": [30.0, 60.0, 36.0],  # adm 1 exits <24h, adm 2 ev 60h > exit 48h, adm 3 valid!
        "ntest": [1, 1, 1], "base": [1.0, 1.0, 1.0], "died": [0, 0, 0],
    })
    _, aj13 = m13.run_competing_and_ascertainment(sub13, "rx", "adm", "ev", "hr", "ntest", "base", 72.0, "died", "syn", "SYN")
    r_rx1 = aj13[aj13["group"] == "Rx=1"].iloc[0]
    assert r_rx1["n"] == 2  # adm 1 (<24h exit) dropped
    assert r_rx1["cif_event_pct"] == pytest.approx(50.0)  # only adm 3 counted; adm 2 (post-exit 60h>48h) treated as competing exit!


def test_temporal_holdout_eligibility_no_emar_leakage():
    # Production source check: v2_14 holdout eligibility MUST NOT reference masked `ad_c` or `hyperk_ins_rescue_24h`!
    root = Path(__file__).resolve().parents[1]
    src14 = (root / "scripts/v2_14_pillar4_qba_and_eicu_tipping.py").read_text(encoding="utf-8")
    assert "hyperk_ins_rescue_rx_24h" in src14
    assert "hyperk_ins_rescue_24h" not in src14
    assert "te_disj[fn(te_disj)].dropna(subset=[ev_c, rx_c] + covs)" in src14


def test_active_comparator_decomposition_identity_and_sparse_guard():
    # Production-level test calling v2_13.run_active_comparator_vanc directly!
    import importlib.util
    root = Path(__file__).resolve().parents[1]
    spec13 = importlib.util.spec_from_file_location("v2_13", root / "scripts/v2_13_pillar3_clockB_distortion_and_competing.py")
    m13 = importlib.util.module_from_spec(spec13)
    spec13.loader.exec_module(m13)

    # Build tiny synthetic DataFrame with 30 VPT, 5 Cefepime (sparse -> inestimable!), and 10 Vanc+Meropenem (`vanc_plus_other_bl`!)
    n = 45
    df_ac = pd.DataFrame({
        "subject_id": np.arange(1, n + 1),
        "pre24_aki": 0, "hx_esrd": 0, "base_cr": 1.0, "exit_hr": 120.0,
        "age_at_adm": 65.0, "is_male": 1, "icu_before_24h": 1, "hx_ckd": 0, "hx_diabetes": 0, "hx_hf": 0,
        "vancomycin_iv_rx_act24": 1, "vancomycin_iv_admin24": 1,
        "piperacillin_tazobactam_rx_act24": [1]*30 + [0]*15,
        "piperacillin_tazobactam_admin24":  [1]*30 + [0]*15,
        "cefepime_rx_act24":  [0]*30 + [1]*5 + [0]*10,
        "cefepime_admin24":   [0]*30 + [1]*5 + [0]*10,
        "meropenem_rx_act24": [0]*35 + [1]*10,
        "meropenem_admin24":  [0]*35 + [1]*10,
        "ev_aki_s1_24_168":   [1]*8 + [0]*22 + [1]*1 + [0]*14,
    })
    out_row, trans = m13.run_active_comparator_vanc(df_ac, "cefepime", "Cefepime", "SYN", n_boot=30)
    assert out_row["estimable"] is False  # sparse n_comp=5 MUST be guarded!
    assert "vanc_plus_other_bl" in set(trans["arm_rx"])  # Vanc+Meropenem properly separated from vanc_only!
    assert "vanc_only" not in set(trans["arm_rx"])


def test_five_layer_structured_dissection_real_world_traps():
    # 1. 'Iso-Osmotic Dextrose' MUST resolve to 'iv' (NEVER hijacked by ear-drop 'otic'!)
    assert resolve_route_category("", "Piperacillin-Tazobactam 4.5 g / 100 mL Iso-Osmotic Dextrose", "Piperacillin-Tazobactam") == "iv"
    assert resolve_route_category("", "Vancomycin 750 mg / 150 mL Iso-Osmotic Dextrose (Premix)", "Vancomycin") == "iv"
    assert resolve_route_category("", "CefePIME 2 g / 100 mL Iso-Osmotic Dextrose (Frozen Bag)", "CefePIME") == "iv"
    assert resolve_route_category("", "Ofloxacin 0.3% Otic Ear Drops", "Ofloxacin") == "topical_other"

    # 2. NWICU Epic 'METHYLPREDNISOLONE SOD SUC(PF)' with generic route='Injection' MUST resolve to 'iv'!
    assert resolve_route_category("Injection", "125 mg/2 mL Injection Recon Soln", "METHYLPREDNISOLONE SOD SUC(PF) 125 MG/") == "iv"

    # 3. MIMIC-IV `icu.inputevents.ordercategoryname` MUST separate Non-IV oral Vanc, SC Heparin, oral Warfarin & TPN!
    assert resolve_route_category("", "", "Vancomycin", source_is_icu_inputevents=True, icu_ordercat="08-Antibiotics (IV)") == "iv"
    assert resolve_route_category("", "", "Vancomycin", source_is_icu_inputevents=True, icu_ordercat="09-Antibiotics (Non IV)") == "enteral"
    assert resolve_route_category("", "", "Heparin Sodium (Prophylaxis)", source_is_icu_inputevents=True, icu_ordercat="11-Prophylaxis (Non IV)") == "sc"
    assert resolve_route_category("", "", "Coumadin (Warfarin)", source_is_icu_inputevents=True, icu_ordercat="11-Prophylaxis (Non IV)") == "enteral"
    assert resolve_route_category("", "", "Insulin - Regular", source_is_icu_inputevents=True, icu_ordercat="06-Insulin (Non IV)") == "sc"
    assert resolve_route_category("", "", "Insulin - Regular", source_is_icu_inputevents=True, icu_ordercat="12-Parenteral Nutrition") == "carrier_tpn_additive"
    assert resolve_route_category("", "", "Vancomycin", source_is_icu_inputevents=True, icu_ordercat="16-Pre Admission/Non-ICU") == "pre_admission"

    # 4. Layer 1 Circuit/Flush/CRRT Guard runs BEFORE route/drug matching!
    assert classify_clinical_role("Heparin (CRRT Machine Priming)", "DIALYS", "5000 Units / mL- 1mL Vial") == "flush_circuit"
    assert classify_clinical_role("Heparin Sodium", "LOCK", "5000 Units / mL- 1mL Vial") == "flush_circuit"
    assert classify_clinical_role("KCl (CRRT)", "", "", icu_ordercat="01-Drips") == "flush_circuit"
    assert classify_clinical_role("Heparin", "", "", admin_type="IV Flush") == "flush_circuit"

    # 5. Concentrated U-500 Insulin Syringe preserved; empty U-100 syringe excluded!
    assert classify_clinical_role("Insulin Syringe U-500", "SC", "0.5 mL Syringe") == "therapeutic"
    assert classify_clinical_role("Insulin Syringe U-100", "SC", "1 mL syringe") == "flush_circuit"

    # 6. End-to-end DrugSpecV2 check on ontology v2.1.0
    ont = DrugOntologyV2.from_file(Path(__file__).resolve().parents[1] / "configs" / "drug_ontology_v2.json")
    vanc = ont.drugs["vancomycin_iv"]
    m_v, r_v = vanc.match_with_route_status(
        pd.Series(["Vancomycin", "Vancomycin", "Vancomycin"]),
        routes=pd.Series(["", "", ""]),
        product_descs=pd.Series(["Vancomycin 750 mg / 150 mL Iso-Osmotic Dextrose", "", ""]),
        is_icu_input=pd.Series([False, True, True]),
        icu_ordercats=pd.Series(["", "08-Antibiotics (IV)", "09-Antibiotics (Non IV)"]),
    )
    assert list(m_v) == [True, True, False]
    assert list(r_v) == ["iv", "iv", "enteral"]

    hsc = ont.drugs["heparin_subq_prophylactic"]
    m_h, r_h = hsc.match_with_route_status(
        pd.Series(["Heparin (CRRT Machine Priming)", "Heparin Sodium", "Heparin Sodium (Prophylaxis)"]),
        routes=pd.Series(["DIALYS", "DIALYS", ""]),
        product_descs=pd.Series(["5000 Units / mL- 1mL Vial", "5000 Units / mL- 1mL Vial", ""]),
        is_icu_input=pd.Series([False, False, True]),
        icu_ordercats=pd.Series(["", "", "11-Prophylaxis (Non IV)"]),
    )
    assert list(m_h) == [False, False, True]
    assert list(r_h) == ["not_evaluated", "flush_circuit", "sc"]


def test_pb_in_ns_parenteral_unspecified_and_unresolved_distinction():
    # U1: MIMIC-IV 'PB' (PiggyBack) -> iv
    assert resolve_route_category("PB", "500mg Vial", "Vancomycin") == "iv"
    # U2: '(in NS)' / '(in D5W)' -> iv
    assert resolve_route_category("", "", "NORepinephrine (in NS)") == "iv"
    # U3: NWICU generic 'Injection' on Furosemide -> parenteral_unspecified (transparent, distinct from iv & unresolved_orphan!)
    assert resolve_route_category("Injection", "10 mg/mL Injection Solution", "FUROSEMIDE 10 MG/ML INJ SOLN") == "parenteral_unspecified"
    # U4: NWICU 'HEPARIN 1000 UNITS/ML INJ SOLN' -> unresolved_ambiguous (never guessed as IV bolus vs lock!)
    assert resolve_route_category("Injection", "1,000 unit/mL Injection Solution", "HEPARIN (PORCINE) 1000 UNITS/ML INJ SOLN") == "unresolved_ambiguous"
    # U5: All-blank orphan record -> unresolved_orphan
    assert resolve_route_category("", "", "Heparin", admin_type="Standard Maintenance Medication") == "unresolved_orphan"
    # U6: NWICU drug_type 'Sedative-Hypnotic' / 'Antibiotics' / 'Antipsychotic' MUST NOT hit ear-drop 'otic'!
    assert resolve_route_category("Injection", "2 mg/mL", "LORAZEPAM 2 MG/ML INJ SOLN", drug_type="Sedative-Hypnotic - Benzodiazepines") == "parenteral_unspecified"
    assert resolve_route_category("Injection", "1 g", "CEFEPIME 1 G INJ SOLR", drug_type="Cephalosporin Antibiotics - 4th Generation") == "parenteral_unspecified"
    assert resolve_route_category("Otic", "", "OFLOXACIN 0.3% OTIC", drug_type="Otic Preparations - Anti-infective") == "topical_other"


def test_pca_rescue_and_dual_track_transparent_routing():
    # 1. MIMIC-IV PCA administration_type -> iv (while Epidural PCA stays topical_other!)
    assert resolve_route_category("", "", "HYDROmorphone (Dilaudid)", admin_type="PCA") == "iv"
    assert resolve_route_category("", "", "Morphine Sulfate", admin_type="PCA") == "iv"
    assert resolve_route_category("", "", "Bupivacaine", admin_type="Epidural PCA") == "topical_other"

    # 2. Dual-Track: deterministic single-route omission rescue preserves raw Track 1!
    raw_m, fin_m, src_m, pr_m = resolve_route_dual_track("", "", "Meropenem")
    assert (raw_m, fin_m, src_m, pr_m) == ("unresolved_orphan", "iv", "single_route_label_inferred", None)

    raw_l, fin_l, src_l, pr_l = resolve_route_dual_track("", "", "Lidocaine Jelly 2% (Glydo)")
    assert (raw_l, fin_l, src_l, pr_l) == ("unresolved_orphan", "topical_other", "single_route_label_inferred", None)

    # 3. Dual-Track: NWICU Furosemide Injection stays parenteral_unspecified by default with likely_iv hint; opt-in upgrades!
    raw_f, fin_f, src_f, pr_f = resolve_route_dual_track("Injection", "10 mg/mL Inj Soln", "FUROSEMIDE 10 MG/ML INJ SOLN", canonical_token="furosemide")
    assert (raw_f, fin_f, src_f, pr_f) == ("parenteral_unspecified", "parenteral_unspecified", "unresolved", "likely_iv")
    raw_f2, fin_f2, src_f2, pr_f2 = resolve_route_dual_track("Injection", "10 mg/mL Inj Soln", "FUROSEMIDE 10 MG/ML INJ SOLN", canonical_token="furosemide", apply_clinical_priors=True)
    assert (raw_f2, fin_f2, src_f2, pr_f2) == ("parenteral_unspecified", "iv", "clinical_prior_opt_in", "likely_iv")

    # 4. Dual-Track: Genuinely multi-route ambiguous drugs NEVER get guessed even with apply_clinical_priors=True!
    raw_o, fin_o, src_o, pr_o = resolve_route_dual_track("", "", "Ondansetron", apply_clinical_priors=True)
    assert (raw_o, fin_o, src_o, pr_o) == ("unresolved_orphan", "unresolved_orphan", "unresolved", None)
    raw_i, fin_i, src_i, pr_i = resolve_route_dual_track("Injection", "100 unit/mL Injection Solution", "INSULIN REGULAR HUMAN 100 UNITS/ML INJ SOLN", canonical_token="insulin", apply_clinical_priors=True)
    assert (raw_i, fin_i, src_i, pr_i) == ("parenteral_unspecified", "parenteral_unspecified", "unresolved", None)

    # 5. Systematic FDA single-route map covers moviprep & prednisone automatically from configs/!
    raw_mv, fin_mv, src_mv, _ = resolve_route_dual_track("", "", "MoviPrep")
    assert (raw_mv, fin_mv, src_mv) == ("unresolved_orphan", "enteral", "single_route_label_inferred")

    # 6. Authoritative 3-tier traffic-light QC threshold (Schafer 1999 / Bennett 2001 / Schulz & Grimes Lancet 2002)
    assert classify_route_qc_tier(2.1)["tier"] == "GREEN"
    assert classify_route_qc_tier(11.5)["tier"] == "AMBER"
    assert classify_route_qc_tier(24.6)["tier"] == "RED"

    # 7. Tier-3 L1 placeholder, blinded study drug & CRRT replacement guards
    assert classify_clinical_role("Prismasate (B32 K2)", "REPLACE", "5000 mL Bag") == "flush_circuit"
    assert classify_clinical_role("Sodium CITRATE 4%", "IV", "3mL Syringe") == "flush_circuit"
    assert classify_clinical_role("Vancomycin - Pharmacy to Dose", "IV", "") == "flush_circuit"
    assert classify_clinical_role("Insulin Pump", "SC", "") == "flush_circuit"
    assert classify_clinical_role("Thiamine or Placebo", "IV", "") == "blinded_study_drug"
    assert classify_clinical_role("Hydrocortisone study drug", "IV", "") == "blinded_study_drug"
    assert classify_clinical_role("INV-Hydrocortisone", "IV", "") == "blinded_study_drug"
    assert classify_clinical_role("INV-ClopidogreL 75 mg Tablet", "PO", "") == "blinded_study_drug"
    assert classify_clinical_role("Ceftriaxone/Placebo 1gm/0gm", "IV", "") == "blinded_study_drug"
    assert classify_clinical_role("Amnioinfusion", "IV", "") == "flush_circuit"


def test_cancelled_inverted_order_excluded_by_default():
    # MIMIC-IV stoptime < starttime (pre-discontinued/cancelled order) MUST NOT be active or new-start!
    df_ord = pd.DataFrame({
        "start_hr": [10.0, 12.0, -10.0],
        "stop_hr":  [4.0,  20.0,  5.0],  # row 0 inverted (cancelled before start!), row 1 valid new, row 2 valid active
    })
    is_new, is_act = compute_active_order_flag(df_ord, "start_hr", "stop_hr", -6.0, 24.0)
    assert list(is_new) == [False, True, False]
    assert list(is_act) == [False, True, True]


def test_v211_adversarial_audit_c1_to_c10_and_moderates():
    import re
    root = Path(__file__).resolve().parents[1]
    ont = DrugOntologyV2.from_file(root / "configs/drug_ontology_v2.json")

    # C2: Exact D50% regex MUST reject Nitroglycerin in 5% Dextrose 50 mg/250 mL!
    d50_re = re.compile(r"\bdextrose\s*50\s*%|\bd50w?\b", re.I)
    assert not d50_re.search("NITROGLYCERIN IN 5 % DEXTROSE 50 MG/250 ML")
    assert d50_re.search("Dextrose 50% 25g/50mL Syringe")
    assert d50_re.search("D50W 50 mL IV")

    # C3: NWICU spaced maintenance KCl premix excluded, high-conc 40 mEq/250mL (160 mEq/L) & MIMIC 20mEq/50mL KEPT!
    kcl_spec = ont.drugs["potassium_chloride_replacement"]
    kcl_names = pd.Series([
        "DEXTROSE  5 %-NACL 0.45 % W/ KCL 20 MEQ/L PREMIX IV",
        "SODIUM CHLORIDE 0.9 % W/ KCL 20 MEQ/L PREMIX IV",
        "POTASSIUM CHLORIDE IN 0.9%NACL 40 MEQ/L IV SOLP",
        "POTASSIUM CHLORIDE IN 0.9% NACL 40 MEQ/250 ML (160 MEQ/L) IV SOLP",
        "Potassium Chloride",
        "KCl (CRRT)",
    ])
    kcl_prods = pd.Series(["", "", "", "", "Standard Maintenance Medication | 20mEq/50mL Premix", ""])
    kcl_rts = pd.Series(["IV", "IV", "IV", "IV", "IV", "IV"])
    m_kcl, _ = kcl_spec.match_with_route_status(kcl_names, kcl_rts, kcl_prods, admin_types=pd.Series(["", "", "", "", "Standard Maintenance Medication", ""]))
    assert list(m_kcl) == [False, False, False, True, True, False]

    # C6: MIMIC event_txt taxonomy includes newly recovered statuses & splits Stopped/Paused from Not Given; NWICU Applied primary!
    assert {"Started in Other Location", "Confirmed in Other Location", "Delayed Confirmed"}.issubset(ont.mimic_given)
    assert "Not Started per Sliding Scale" in ont.mimic_not_given
    assert "Stopped" in ont.mimic_stopped_paused and "Stopped" not in ont.mimic_not_given
    assert "Paused" in ont.mimic_stopped_paused and "Paused" not in ont.mimic_not_given
    assert ont.nwicu_given == {"Applied"}
    assert ont.nwicu_given_incl_confirmed == {"Applied", "Confirmed"}

    # C7: Pipe-concatenated ` | TPN` MUST still trigger L1 carrier_tpn_additive!
    assert classify_clinical_role("Cefepime", "IV", admin_type=" | TPN") == "carrier_tpn_additive"
    assert classify_clinical_role("Heparin", "IV", admin_type="Standard | IV Flush") == "flush_circuit"

    # C8: All 7 reproducible regex & route counterexamples fixed!
    m_v, _ = ont.drugs["vancomycin_iv"].match_with_route_status(pd.Series(["Vancomycin IV drip", "Vancomycin IP"]), pd.Series(["IV", "IP"]))
    assert list(m_v) == [True, False]
    m_p, _ = ont.drugs["piperacillin_tazobactam"].match_with_route_status(pd.Series(["Piperacillin", "Piperacillin-Tazobactam"]), pd.Series(["IV", "IV"]))
    assert list(m_p) == [False, True]
    m_h, _ = ont.drugs["heparin_iv_therapeutic"].match_with_route_status(
        pd.Series(["Heparin 5000 units IV bolus", "Heparin 5000 units/mL"]), pd.Series(["IV", "SC"])
    )
    assert list(m_h) == [True, False]
    m_i, _ = ont.drugs["insulin"].match_with_route_status(
        pd.Series(["Insulin U-500 syringe", "Syringe U-500 insulin", "Insulin U-500 placebo", "Insulin U-100 empty syringe"]),
        pd.Series(["SC", "SC", "SC", "SC"]),
    )
    assert list(m_i) == [True, True, False, False]
    assert resolve_route_category("", product_desc="Parenteral Solution", drug_name="TestDrug") == "unresolved_orphan"
    assert resolve_route_category("IMPELLA", product_desc="Heparin 25,000 units", drug_name="Heparin") == "flush_circuit"
    assert resolve_route_category("", drug_name="UnknownMed", source_is_icu_inputevents=True, icu_ordercat="") == "unresolved_orphan"
    m_mp, _ = ont.drugs["methylprednisolone_iv"].match_with_route_status(
        pd.Series(["MethylPREDNISolone Sodium Succ", "MethylPREDNISolone Sodium Succ"]), pd.Series(["IV", "IM"])
    )
    assert list(m_mp) == [True, False]

    # C9: Censored `>100.0` (valuenum=9999999 -> 100.0, gt_censored) evaluates `> 100.0` as True!
    cnum, cflg = sanitize_lab_values(pd.Series([9999999.0, 100.0, 9999999.0]), pd.Series([">100.0", "100.0", "<0.5"]), 0.1, 250.0)
    assert list(eval_censored_threshold(cnum, cflg, ">", 100.0)) == [True, False, False]
    assert list(eval_censored_threshold(cnum, cflg, "<", 0.5)) == [False, False, True]

    # Moderate hardening checks + v2.1.1 re-audit micro-edge-cases:
    assert select_as_of_route(10.0, np.nan, [("IV", 5.0)]) == "IV"
    assert resolve_route_dual_track("Injection", drug_name="Warfarin")[1] == "parenteral_unspecified"
    assert is_hemolyzed_comment("hemolysis not detected") is False
    assert is_hemolyzed_comment("repeat specimen not hemolyzed. initial tube grossly hemolyzed.") is True
    assert is_hemolyzed_comment("Repeat not hemolyzed, initial specimen grossly hemolyzed") is True
    assert resolve_route_category("", "100 mg/100 mL", "Hydrocortisone enema 100 mg/100 ml") == "topical_other"
    m_kcl_d5, _ = kcl_spec.match_with_route_status(
        pd.Series(["KCl 40 mEq/250 mL in D5W", "KCl 20 mEq in 1000 mL D5W"]), pd.Series(["IV", "IV"])
    )
    assert list(m_kcl_d5) == [True, False]
    cnum2, cflg2 = sanitize_lab_values(
        pd.Series([9999999.0, 9999999.0, 9999999.0]), pd.Series(["<150.0", ">=100.0", ">100.0"]), 0.1, 250.0
    )
    assert list(cflg2) == ["lt_censored", "ge_censored", "gt_censored"]
    assert list(eval_censored_threshold(cnum2, cflg2, ">", 100.0)) == [False, False, True]
    assert list(eval_censored_threshold(cnum2, cflg2, ">=", 100.0)) == [False, True, True]
    with pytest.raises(ValueError):
        DrugSpecV2("bad", "test", "foo", required_route="bogus").match_with_route_status(pd.Series(["foo"]))


def test_v212_adversarial_p0b_closures():
    import rx2mar
    assert rx2mar.__version__ == "2.1.2"

    # 1. Oxytocin 10 Units/mL Vial MUST remain therapeutic (never misclassified as heparin 10 U/mL flush!)
    assert classify_clinical_role("Oxytocin", "", "Oxytocin 10 Units/mL Vial") == "therapeutic"
    assert classify_clinical_role("Heparin", "", "Heparin 10 Units/mL Syringe") == "flush_circuit"

    # 2. Observed MIMIC-IV investigational / blinded trial variants MUST be flagged blinded_study_drug!
    for med in [
        "INV Enoxaparin",
        "INV- Ruxolitinib",
        "INV apixaban",
        "INV- Venetoclax",
        "INV Dalteparin",
        "Hydroxychloroquine/placeboi",
        "Fluzone Trival/Quad Study Vaccine",
        "CEM102 study  drig 300mg  tab",
        "Ceftriaxone study-drug",
        "CPPlacebo",
        "CPPlacebo Lactated Ringers with MVI",
        "L-carnitine study bolus",
        "L carnitine study bolus",
        "INV-*NF*-Dalteparin",
        "INV",
        "Acetaminophen/Plcebo",
        "APAP/Pacebo",
        "c3po - pacebo + mvi in 250 ns",
        "Sarilumab 800mg/placeb",
        "Vitamin D3/Pacebo",
        "Aspirin 81mg or placbo",
    ]:
        assert classify_clinical_role(med, "IV", "") == "blinded_study_drug", f"Missed blinded string: {med}"
    # Verify non-trial lookalikes stay therapeutic:
    assert classify_clinical_role("Ketoconazole Shampoo", "Topical", "") == "therapeutic"
    assert classify_clinical_role("Thermacare Neck/Shoulder/Arm", "Topical", "") == "therapeutic"
    assert classify_clinical_role("Caplacizumab-yhdp", "IV", "Caplacizumab-yhdp 11 mg in 1 mL Syringe") == "therapeutic"

    # 3. Empty U-500 syringe MUST be flush_circuit (non-empty U-500 syringe stays therapeutic)
    assert classify_clinical_role("Insulin U-500 empty syringe", "SC", "") == "flush_circuit"
    assert classify_clinical_role("Insulin U-500 syringe", "SC", "") == "therapeutic"

    # 4. Route negation & conflicting multi-route strings MUST NOT collapse to IV!
    assert resolve_route_category("non-IV", "", "Vancomycin") == "unresolved_ambiguous"
    assert resolve_route_category("PO|IV", "", "Acetaminophen") == "unresolved_ambiguous"
    assert resolve_route_category("PO/NG", "", "Acetaminophen") == "enteral"
