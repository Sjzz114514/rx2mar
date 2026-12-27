"""
Regression test suite for rx2mar v2.1.4 (quarantine, route resolution, deduplication, QBA, KDIGO AKI, and audit safeguards).
"""
from __future__ import annotations

import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import rx2mar
from rx2mar.audit import (
    audit_timestamp_semantics,
    clustered_proportion_ci,
    differential_misclassification_test,
    exposure_confusion_metrics,
    four_conditional_rates,
)
from rx2mar.cli import main as cli_main
from rx2mar.engine import (
    Rx2MarEngine,
    audit_exposure,
    clean_nwicu_drug_token,
    connect_nwicu,
    reconcile_cohort,
    run_clustered_residual_diagnostic,
    screen_drug_risk,
)
from rx2mar.episodes import build_five_extraction_paradigms
from rx2mar.ontology import (
    DrugOntologyV2,
    DrugSpecV2,
    clean_formulary_token,
    classify_clinical_role,
    is_hemolyzed_comment,
    resolve_route_category,
    verify_bundled_assets,
)
from rx2mar.outcomes import (
    aalen_johansen_cif,
    compute_kdigo_creatinine_aki_decimal,
    paired_landmark_distortion,
    pd_triangulation_ancova,
)
from rx2mar.qba import (
    BetaPrior,
    conditional_pv_qba_v2,
    qba_tipping_point_grid,
    record_level_qba_logistic,
    sesp_reparameterized_qba_v2,
)


def test_clinical_role_quarantine_and_u500_insulin_specificity():
    # Every nontherapeutic counterexample from MUST be quarantined
    assert classify_clinical_role("Heparin", route_str="Dialysate") == "flush_circuit"
    assert classify_clinical_role("Heparin", route_str="IV", product_desc="Dialysate") == "flush_circuit"
    assert classify_clinical_role("Heparin (dialysate)", route_str="IV") == "flush_circuit"
    assert classify_clinical_role("Heparin", product_desc="10 U/mL") == "flush_circuit"
    assert classify_clinical_role("Heparin", product_desc="10 Units/mL") == "flush_circuit"
    assert classify_clinical_role("Heparin", product_desc="heparin in dialysis solution") == "flush_circuit"
    assert classify_clinical_role("Heparin", product_desc="catheter irrigation") == "flush_circuit"
    assert classify_clinical_role("Heparin", product_desc="blinded trial drug") == "blinded_study_drug"
    assert classify_clinical_role("heparin left ventricle") == "flush_circuit"
    assert classify_clinical_role("sodium citrate 4") == "flush_circuit"
    # Canonical underscore tokens MUST also be quarantined
    for tok in ["heparin_flush", "heparin_dwell", "insulin_pump", "vancomycin_pharmacy_to_dose"]:
        assert classify_clinical_role(tok) != "therapeutic", f"{tok} escaped quarantine"
    # U-500 pen needle is a supply (quarantined); therapeutic insulin 100 U/mL syringe stays therapeutic!
    assert classify_clinical_role("Insulin", product_desc="U-500 pen needle") == "flush_circuit"
    assert classify_clinical_role("Insulin", product_desc="100 units/mL syringe") == "therapeutic"
    assert classify_clinical_role("Heparin", product_desc="100 units/mL syringe") == "flush_circuit"


def test_nwicu_linked_rx_quarantine_propagates_dataframe_and_csv(tmp_path):
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    rx = pd.DataFrame({
        "hadm_id": [1],
        "pharmacy_id": [55],
        "starttime": [pd.Timestamp("2019-12-31 23:00:00")],
        "stoptime": [pd.Timestamp("2020-01-02 00:00:00")],
        "drug": ["Heparin"],
        "route": ["IV"],
        "drug_type": ["Peritoneal Dialysis"],
        "prod_strength": [""],
        "dose_val_rx": [1000],
        "dose_unit_rx": ["UNIT"],
    })
    em = pd.DataFrame({
        "hadm_id": [1],
        "pharmacy_id": [55],
        "charttime": [pd.Timestamp("2020-01-01 01:00:00")],
        "medication": ["Heparin"],
        "event_txt": ["Applied"],
    })
    # 1) DataFrame backend
    ev_df = Rx2MarEngine.from_dataframes(rx, em, db_type="nwicu").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert ev_df[ev_df["channel"] == "emar_admin"].empty

    # 2) Compressed CSV backend
    nw_dir = tmp_path / "nw_hosp"
    nw_dir.mkdir(parents=True)
    rx.to_csv(nw_dir / "prescriptions.csv.gz", index=False, compression="gzip")
    em.to_csv(nw_dir / "emar.csv.gz", index=False, compression="gzip")
    ev_csv = connect_nwicu(tmp_path).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert ev_csv[ev_csv["channel"] == "emar_admin"].empty

    # 3) BASE and Medical Supplies also propagate quarantine
    for bad_dt in ("BASE", "Medical Supplies"):
        rx2 = rx.assign(drug_type=bad_dt)
        ev2 = Rx2MarEngine.from_dataframes(rx2, em, db_type="nwicu").extract_events(coh, drugs=["heparin"], window=(-6, 24))
        assert ev2[ev2["channel"] == "emar_admin"].empty, f"drug_type={bad_dt} escaped quarantine"

    # 4) Mixed therapeutic + nontherapeutic linkage flags explicit conflict and blocks route/State 3 inheritance
    rx_mix = pd.concat([rx, rx.assign(drug_type="MAIN")], ignore_index=True)
    ev_mix = Rx2MarEngine.from_dataframes(rx_mix, em, db_type="nwicu").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ad_mix = ev_mix[ev_mix["channel"] == "emar_admin"]
    assert len(ad_mix) == 1
    assert ad_mix.iloc[0]["route_evidence_source"] == "linked_rx_mixed_role_conflict"
    assert ad_mix.iloc[0]["route_resolved"] == "ambiguous_detail_conflict"
    assert bool(ad_mix.iloc[0]["has_linked_upstream_order"]) is False


def test_symmetric_normalization_and_word_boundaries():
    # Suffixes stripped cleanly & malformed extensions rejected
    assert clean_formulary_token("Heparin IV") == "heparin"
    assert clean_nwicu_drug_token("methylprednisolonexyz") != "methylprednisolone"
    assert clean_nwicu_drug_token("potassium chlorideX") != "potassium_chloride"
    assert clean_nwicu_drug_token("piperacillin-tazobactamXXX") != "piperacillin-tazobactam"
    assert clean_nwicu_drug_token(pd.NA) is None

    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    em_nw = pd.DataFrame({
        "hadm_id": [1],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00")],
        "medication": ["Warfarin Sodium"],
        "event_txt": ["Applied"],
    })
    ev_w1 = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_nw, db_type="nwicu").extract_events(coh, drugs=["warfarin sodium"], window=(-6, 24))
    ev_w2 = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_nw, db_type="nwicu").extract_events(coh, drugs=["warfarin"], window=(-6, 24))
    assert len(ev_w1) == 1 and len(ev_w2) == 1

    em_m4 = pd.DataFrame({
        "hadm_id": [1],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00")],
        "medication": ["Heparin IV"],
        "event_txt": ["Administered"],
        "route": ["IV"],
    })
    ev_h = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_m4, db_type="mimic4").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert len(ev_h) == 1


def test_permutation_invariant_emar_dedup_and_sole_dose_assignment():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})

    # 1) Conflicting given vs Not Given on identical (emar_id, emar_seq) -> quarantined in BOTH orders!
    r_giv = {"hadm_id": 1, "emar_id": "e1", "emar_seq": 1, "charttime": pd.Timestamp("2020-01-01 02:00:00"), "medication": "Heparin", "event_txt": "Administered", "route": "IV"}
    r_ng = {"hadm_id": 1, "emar_id": "e1", "emar_seq": 1, "charttime": pd.Timestamp("2020-01-01 02:00:00"), "medication": "Heparin", "event_txt": "Not Given", "route": "IV"}
    ev_ab = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame([r_giv, r_ng]), db_type="mimic4").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ev_ba = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame([r_ng, r_giv]), db_type="mimic4").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert ev_ab.empty and ev_ba.empty

    # 2) Conflicting timestamps on identical (emar_id, emar_seq) -> quarantined in BOTH orders!
    r_t1 = {**r_giv, "charttime": pd.Timestamp("2020-01-01 00:00:00")}
    r_t2 = {**r_giv, "charttime": pd.Timestamp("2020-01-02 01:00:00")}
    ev_t12 = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame([r_t1, r_t2]), db_type="mimic4").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ev_t21 = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame([r_t2, r_t1]), db_type="mimic4").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert ev_t12.empty and ev_t21.empty

    # 3) Blank row followed by complete (5, mg) tuple preserves 5 mg identically in BOTH orders!
    r_blank = {**r_giv, "dose_given": None, "dose_given_unit": None}
    r_dose = {**r_giv, "dose_given": "5", "dose_given_unit": "mg"}
    ev_d1 = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame([r_blank, r_dose]), db_type="mimic4").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ev_d2 = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame([r_dose, r_blank]), db_type="mimic4").extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert len(ev_d1) == 1 and len(ev_d2) == 1
    assert ev_d1.loc[0, "dose_val"] == "5" and ev_d1.loc[0, "dose_unit"] == "mg" and bool(ev_d1.loc[0, "dose_conflict_flag"]) is False
    assert ev_d2.loc[0, "dose_val"] == "5" and ev_d2.loc[0, "dose_unit"] == "mg" and bool(ev_d2.loc[0, "dose_conflict_flag"]) is False


def test_consistent_missing_icu_endtime_and_nullable_statusdescription():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    # Stale infusion starting -120h before index with missing endtime
    ic_no_col = pd.DataFrame({"hadm_id": [1], "starttime": [pd.Timestamp("2019-12-27 00:00:00")], "amount": [100.0], "label": ["Heparin"]})
    ic_null_end = ic_no_col.assign(endtime=[pd.NaT])
    ev_no_col = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), inputevents=ic_no_col).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ev_null_end = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), inputevents=ic_null_end).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert ev_no_col.empty and ev_null_end.empty

    # Explicitly opt-in open policy includes it
    ev_open = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), inputevents=ic_null_end).extract_events(
        coh, drugs=["heparin"], window=(-6, 24), missing_icu_endtime="open"
    )
    assert len(ev_open) == 1

    # Nullable pandas string <NA> in statusdescription MUST NOT be dropped by != 'Rewritten'
    ic_na_st = pd.DataFrame({
        "hadm_id": [1],
        "starttime": [pd.Timestamp("2020-01-01 01:00:00")],
        "endtime": [pd.Timestamp("2020-01-01 02:00:00")],
        "amount": [100.0],
        "label": ["Heparin"],
        "statusdescription": pd.Series([pd.NA], dtype="string"),
    })
    ev_na = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), inputevents=ic_na_st).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert len(ev_na) == 1


def test_atlas_v214_acetylcysteine_red_and_bundled_sha256():
    scr = screen_drug_risk("acetylcysteine")
    assert len(scr) == 1
    assert "红灯" in str(scr.loc[0, "qc_badge"]) or "RED" in str(scr.loc[0, "qc_badge"]).upper()

    assets = verify_bundled_assets()
    assert len(assets) == 3
    for fname, info in assets.items():
        assert info["ok"] is True, f"Bundled asset SHA-256 mismatch for {fname}: {info}"


def test_causal_upstream_provenance_no_retroactive_state3():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    # Case A: Pharmacy entered at +27h (backdated starttime 0h) vs admin at +2h -> must NOT create State 3
    em = pd.DataFrame({
        "hadm_id": [1],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00")],
        "medication": ["Heparin"],
        "event_txt": ["Administered"],
        "route": ["IV"],
    })
    ph_late = pd.DataFrame({
        "hadm_id": [1],
        "starttime": [pd.Timestamp("2020-01-01 00:00:00")],
        "entertime": [pd.Timestamp("2020-01-02 03:00:00")],
        "medication": ["Heparin"],
        "route": ["IV"],
    })
    ev_a = Rx2MarEngine.from_dataframes(pd.DataFrame(), em, pharmacy=ph_late).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    rec_a = reconcile_cohort(coh, ev_a, drugs=["heparin"], detailed=True)
    assert int(rec_a.loc[0, "has_upstream_order"]) == 0
    assert int(rec_a.loc[0, "five_state_provenance"]) == 4

    # Case B: Unlinked admin at +1h, later linked admin at +9h -> first admin at +1h must NOT retroactively become State 3
    em_two = pd.DataFrame({
        "hadm_id": [1, 1],
        "charttime": [pd.Timestamp("2020-01-01 01:00:00"), pd.Timestamp("2020-01-01 09:00:00")],
        "medication": ["Heparin", "Heparin"],
        "event_txt": ["Administered", "Administered"],
        "route": ["IV", "IV"],
        "has_upstream_order": [False, True],
    })
    ev_b = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_two).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    rec_b = reconcile_cohort(coh, ev_b, drugs=["heparin"], detailed=True)
    assert int(rec_b.loc[0, "has_upstream_order"]) == 0
    assert int(rec_b.loc[0, "five_state_provenance"]) == 4


def test_route_negation_heparin_numeric_boundaries_and_kcl_ontology():
    # route negations & numeric boundaries
    assert resolve_route_category("not IV", drug_name="Vancomycin") == "unresolved_ambiguous"
    assert resolve_route_category("No IV", drug_name="Vancomycin") == "unresolved_ambiguous"
    assert resolve_route_category("not for IV use", drug_name="Vancomycin") == "unresolved_ambiguous"
    assert resolve_route_category("", admin_type="Non IV infusion", drug_name="Vancomycin") == "unresolved_ambiguous"
    assert resolve_route_category("Injection", product_desc="15,000 units/mL", drug_name="Heparin") == "unresolved_ambiguous"
    assert resolve_route_category("Injection", product_desc="7500 units (IV bolus)", drug_name="Heparin") == "iv"
    assert resolve_route_category("", product_desc="Oral solution, 1 mg/100 mL", drug_name="TestDrug") == "enteral"

    # KCl boundaries & DrugSpecV2.allowed_routes_regex + duplicate-index safety
    ont = DrugOntologyV2.from_file(Path(__file__).resolve().parents[1] / "configs" / "drug_ontology_v2.json")
    kcl = ont.drugs["potassium_chloride_replacement"]
    m_kcl, _ = kcl.match_with_route_status(
        pd.Series(["microkernel", "K-duration", "D5W KCl 120 mEq/100 ml", "D5W KCl 20 mEq/100 ml", "Micro-K 10 mEq"]),
        pd.Series(["IV", "IV", "IV", "IV", "PO"]),
    )
    assert list(m_kcl) == [False, False, False, True, True]

    syn_spec = DrugSpecV2("syn", "test", "foo", required_route="any_systemic", allowed_routes_regex="^iv$")
    s_dup = pd.Series(["foo", "foo"], index=[0, 0])
    r_dup = pd.Series(["PO", "IV"], index=[0, 0])
    m_syn, _ = syn_spec.match_with_route_status(s_dup, r_dup)
    assert list(m_syn) == [False, True]

    # hemolysis negation
    assert is_hemolyzed_comment("no evidence of hemolysis") is False
    assert is_hemolyzed_comment(pd.NA) is False


def test_qba_hardening():
    # Nonmonotonic Se/Sp calibration with two interior roots MUST return nonidentifiable status
    rng = np.random.default_rng(123)
    n = 2000
    x = np.concatenate([np.zeros(n // 2), np.ones(n // 2)])
    a = np.concatenate([(rng.random(n // 2) < 0.2).astype(int), (rng.random(n // 2) < 0.8).astype(int)])
    y = rng.integers(0, 2, size=n)
    se_p = np.where(x == 0, 0.10, 0.90)
    sp_p = np.where(x == 0, 0.10, 0.90)
    r = np.where(a == 1, rng.random(n) < se_p, rng.random(n) < (1.0 - sp_p)).astype(int)
    df_val = pd.DataFrame({"y": y, "r": r, "a": a, "x": x})
    # Construct target with observed proxy prevalence ~0.70 inside the nonmonotonic hump
    df_tgt = df_val.copy()
    df_tgt["r"] = (rng.random(n) < 0.70).astype(int)
    res_nm = sesp_reparameterized_qba_v2(df_val, df_tgt, "y", "r", "a", ["x"], n_iter=30, seed=1)
    assert res_nm["status"] == "nonidentifiable_multiple_calibration_roots"
    assert res_nm["cal_nonmonotonic"] is True
    assert res_nm["cal_max_roots"] >= 2

    # Non-binary proxy=2 or outcome=0.5 raises ValueError; outcome-free PV works without outcome_col in df_val!
    bad_tgt = df_val.copy()
    bad_tgt.loc[0, "r"] = 2
    with pytest.raises(ValueError):
        conditional_pv_qba_v2(df_val, bad_tgt, "y", "r", "a", ["x"], n_iter=20)
    bad_y = df_val.copy()
    bad_y["y"] = 0.5
    with pytest.raises(ValueError):
        conditional_pv_qba_v2(df_val, bad_y, "y", "r", "a", ["x"], n_iter=20)

    val_no_y = df_val[["r", "a", "x"]].copy()
    res_of = conditional_pv_qba_v2(val_no_y, df_val, "y", "r", "a", ["x"], include_outcome_in_pv=False, n_iter=30, seed=1)
    assert res_of["status"] == "ok"

    # Sparse stratum uses Jeffreys Beta(0.5, 0.5) variance (>> 1e-6!)
    from rx2mar.qba import _fit_pv_strata
    dv_sp = pd.DataFrame({"r": [1, 1, 0, 0], "a": [1, 0, 0, 0], "x": [0.0, 1.0, 0.0, 1.0]})
    fits_sp = _fit_pv_strata(dv_sp, "r", "a", ["x"], np.array([0.5]), np.array([0.5]))
    assert fits_sp[1][1][0, 0] > 1.0  # 1/1.5 + 1/1.5 = 1.3333 vs old 1e-6

    # BetaPrior.from_counts rejects successes > trials & tipping grid includes status
    with pytest.raises(ValueError):
        BetaPrior.from_counts(2, 1)
    grid = qba_tipping_point_grid(df_val, df_val, "y", "r", "a", ["x"], odds_multipliers=(1.0,), n_iter=25, seed=1)
    assert "status" in grid.columns


def test_outcomes_and_residual_separation():
    # Aliased baseline & group MUST NOT emit false TOST equivalence regardless of ref_group
    g = np.repeat(["10", "01", "11"], 40)
    b = (g == "01").astype(float)
    post = b + np.tile([-0.1, 0.1], 60)
    df_alias = pd.DataFrame({"post": post, "base": b, "grp": g})
    for ref in ("10", "11", "01"):
        res_a = pd_triangulation_ancova(df_alias, "post", "base", "grp", ref_group=ref, eq_margin=0.30)
        assert res_a.get("tost_01_vs_11_equiv_005", False) is False
        assert res_a.get("error") == "nonestimable_contrast"

    # Complete separation in paired_landmark_distortion returns error instead of aOR=1.6e10
    n_sep = 60
    rx_sep = np.array([0, 1] * (n_sep // 2))
    df_sep = pd.DataFrame({
        "sid": np.arange(n_sep),
        "y": rx_sep,
        "r": rx_sep,
        "a": 1 - rx_sep,
        "x": np.linspace(0, 1, n_sep),
    })
    out_sep = paired_landmark_distortion(df_sep, "y", "r", "a", ["x"], subject_col="sid", n_boot=25)
    assert out_sep.get("error") == "complete_or_quasi_separation"
    with pytest.raises(ValueError):
        paired_landmark_distortion(df_sep.assign(y=0.5), "y", "r", "a", ["x"], subject_col="sid", n_boot=10)

    # Quasi-separated covariate in run_clustered_residual_diagnostic MUST NOT report NOT_DETECTED
    rng = np.random.default_rng(77)
    cells = [(1, 1), (1, 0), (0, 1), (0, 0)]
    rx_c, ad_c, y_c, x_c = [], [], [], []
    for rv, av in cells:
        for i in range(50):
            rx_c.append(rv)
            ad_c.append(av)
            if i < 10:
                x_c.append(1.0)
                y_c.append(1.0)  # binary covariate x==1 predicts ONLY events (quasi-separation!)
            else:
                x_c.append(0.0)
                y_c.append(float(i % 2))
    X_q = np.asarray(x_c, dtype=float).reshape(-1, 1)
    X_q = (X_q - X_q.mean(axis=0)) / X_q.std(axis=0)
    rd_q = run_clustered_residual_diagnostic(
        np.asarray(y_c), np.asarray(rx_c), np.asarray(ad_c), X_q, np.arange(len(y_c))
    )
    assert rd_q["residual_diagnostic_status"] == "SEPARATION_OR_NONCONVERGENCE"

    # np.float32 exact Decimal AKI, reject <=0 creatinine, string external baseline, and 7-day baseline timestamp check
    cr_f32 = pd.DataFrame({"hadm_id": [1, 1], "hrs": [0.0, 25.0], "valuenum": np.array([1.6, 1.9], dtype=np.float32)})
    assert int(compute_kdigo_creatinine_aki_decimal(cr_f32).loc[1, "aki_stage1_plus"]) == 1

    cr_zero = pd.DataFrame({"hadm_id": [1, 1], "hrs": [0.0, 25.0], "valuenum": [0.0, 0.1]})
    assert int(compute_kdigo_creatinine_aki_decimal(cr_zero).loc[1, "aki_stage1_plus"]) == 0

    cr_ext = pd.DataFrame({"hadm_id": [1], "hrs": [168.0], "valuenum": [1.5]})
    # String external baseline works; when timestamp is -48h (age 216h > 168h), it is NOT used at hour 168
    res_ext_ok = compute_kdigo_creatinine_aki_decimal(cr_ext, prior_base_cr_series=pd.Series({1: "1.0"}))
    assert int(res_ext_ok.loc[1, "aki_stage1_plus"]) == 1
    res_ext_old = compute_kdigo_creatinine_aki_decimal(
        cr_ext, prior_base_cr_series=pd.Series({1: "1.0"}), prior_base_time_series=pd.Series({1: -48.0})
    )
    assert int(res_ext_old.loc[1, "aki_stage1_plus"]) == 0

    # NaN horizon raises ValueError in Aalen-Johansen
    with pytest.raises(ValueError):
        aalen_johansen_cif([1.0, 2.0], [1, 0], horizon=np.nan)


def test_audit_mask_bounds_broadcasting_and_timestamp_semantics():
    # Missing subject_id masked consistently across counts, point estimate, and CI
    r4 = four_conditional_rates([1, 1, 1], [0, 1, 1], [0, 0, 0], [0, 1, 1], [0, 0, 0], subject_ids=[None, 2, 3], n_boot=30)
    assert r4["r1_rx_not_given_n_num"] == 0 and r4["r1_rx_not_given_n_den"] == 2 and r4["r1_rx_not_given"] == 0.0
    cm = exposure_confusion_metrics([1, 1, 1], [0, 1, 1], subject_ids=[None, 2, 3], n_boot=30)
    assert cm["n"] == 2 and cm["sensitivity"] == 1.0

    # num > den raises ValueError
    with pytest.raises(ValueError):
        clustered_proportion_ci([1, 1, 1], [0, 1, 1], [1, 2, 3])

    # Unequal lengths and fractional outcomes rejected across audit & episodes
    with pytest.raises(ValueError):
        exposure_confusion_metrics([1], [1, 1, 1])
    with pytest.raises(ValueError):
        differential_misclassification_test([1, 0], [1, 0], [0.5, 1.0])
    with pytest.raises(ValueError):
        build_five_extraction_paradigms([1, 0], [1, 0], [1], [1, 0], [1, 0])

    # audit_timestamp_semantics (subsecond-exact :00:00 + post-stop + post-discharge + post-death)
    em_ts = pd.DataFrame({
        "hadm_id": [1, 1, 1, 2],
        "pharmacy_id": [10, 10, 10, 20],
        "event_txt": ["Confirmed", "Confirmed", "Applied", "Applied"],
        "charttime": [
            pd.Timestamp("2020-01-05 12:00:00"),
            pd.Timestamp("2020-01-06 08:00:00"),
            pd.Timestamp("2020-01-01 12:00:00.500"),  # subsecond -> NOT exact :00:00!
            pd.Timestamp("2020-01-01 08:13:00"),
        ],
    })
    adm_ts = pd.DataFrame({
        "hadm_id": [1, 2],
        "dischtime": [pd.Timestamp("2020-01-03 10:00:00"), pd.Timestamp("2020-01-04 10:00:00")],
        "deathtime": [pd.Timestamp("2020-01-03 09:00:00"), pd.NaT],
        "hospital_expire_flag": [1, 0],
    })
    rx_ts = pd.DataFrame({
        "hadm_id": [1, 2],
        "pharmacy_id": [10, 20],
        "stoptime": [pd.Timestamp("2020-01-02 00:00:00"), pd.Timestamp("2020-01-02 00:00:00")],
    })
    ts_res = audit_timestamp_semantics(em_ts, admissions_df=adm_ts, prescriptions_df=rx_ts).set_index("event_txt")
    assert ts_res.loc["Confirmed", "exact_hour_pct"] == 100.0
    assert ts_res.loc["Confirmed", "post_discharge_pct"] == 100.0
    assert ts_res.loc["Confirmed", "post_death_pct"] == 100.0
    assert ts_res.loc["Confirmed", "semantic_audit_flag"] == "SUSPECT_SCHEDULED_ARTIFACT"
    assert ts_res.loc["Applied", "exact_hour_pct"] == 0.0
    assert ts_res.loc["Applied", "semantic_audit_flag"] == "CONSISTENT_WITH_BEDSIDE_SCAN"


def test_tz_cli_screen_and_audit(tmp_path):
    # Timezone-aware cohort + open prescription (NaT stoptime) + all-null exit_col works cleanly!
    coh_tz = pd.DataFrame({
        "hadm_id": [1],
        "admittime": [pd.Timestamp("2020-01-01 00:00:00", tz="UTC")],
        "exit_time": [pd.NaT],
    })
    rx_tz = pd.DataFrame({
        "hadm_id": [1],
        "starttime": [pd.Timestamp("2020-01-01 01:00:00", tz="UTC")],
        "stoptime": [pd.NaT],
        "drug": ["Heparin"],
        "route": ["IV"],
    })
    ev_tz = Rx2MarEngine.from_dataframes(rx_tz, pd.DataFrame()).extract_events(coh_tz, drugs=["heparin"], window=(-6, 24), exit_col="exit_time")
    assert len(ev_tz) == 1

    # Multi-drug query preserves ca_chloride (-> calcium_chloride) alongside heparin + flags match_type
    s_multi = screen_drug_risk(["heparin", "ca_chloride"])
    assert "calcium_chloride" in set(s_multi["clean_tok"])
    s_sub = screen_drug_risk("esm")
    assert (s_sub["match_type"] == "substring_suggestion").all()

    # CLI --out exports ALL rows while --top limits display only; zero-byte cohort & bad route exit 2
    out_csv = tmp_path / "high_screen.csv"
    rc = cli_main(["screen", "--triage-band", "High", "--top", "5", "--out", str(out_csv)])
    assert rc == 0
    saved = pd.read_csv(out_csv)
    assert len(saved) > 50  # full High band (~180 rows), NOT truncated to --top 5!

    z_csv = tmp_path / "zero.csv"
    z_csv.write_text("", encoding="utf-8")
    with pytest.raises(SystemExit) as e1:
        cli_main(["reconcile", "--db", "mimic4", "--cohort", str(z_csv), "--drugs", "heparin", "--out", str(tmp_path / "o1")])
    assert e1.value.code == 2

    ok_csv = tmp_path / "ok.csv"
    ok_csv.write_text("hadm_id,admittime\n1,2020-01-01 00:00:00\n", encoding="utf-8")
    with pytest.raises(SystemExit) as e2:
        cli_main(["reconcile", "--db", "mimic4", "--cohort", str(ok_csv), "--drugs", "heparin", "--route", "intravenous_typo", "--out", str(tmp_path / "o2")])
    assert e2.value.code == 2

    # Unmatched calendar row cannot return OK; duplicate reconciled rows rejected; empty diagnostic has 29 cols
    rec_2 = pd.DataFrame({
        "hadm_id": [1, 2],
        "drug": ["heparin", "heparin"],
        "rx_exposed": [1, 0],
        "admin_exposed": [1, 0],
        "evidence_minus_rx_window_hr": [0.0, np.nan],
        "primary_route": ["iv", None],
    })
    coh_1 = pd.DataFrame({"hadm_id": [1], "adm_yr_lo": [2018], "adm_yr_hi": [2020]})
    qc_part = audit_exposure(rec_2, cohort_df=coh_1, adm_yr_lo_col="adm_yr_lo", adm_yr_hi_col="adm_yr_hi")
    assert qc_part.loc[0, "era_coverage_warning"].startswith("WARNING:")

    with pytest.raises(ValueError):
        audit_exposure(pd.concat([rec_2, rec_2.iloc[[0]]], ignore_index=True))

    qc_empty = audit_exposure(
        rec_2.iloc[0:0],
        cohort_df=pd.DataFrame({"hadm_id": [1], "y": [0], "x": [1.0]}),
        outcome_col="y",
        covariates=["x"],
    )
    assert len(qc_empty.columns) == 29


def test_duplicate_header_pharmacy_qba_aki_and_atlas_regressions():
    # Duplicate eMAR header with pharmacy_id linked to quarantined BASE / Medical Supplies / Peritoneal Dialysis
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    for bad_dt in ("BASE", "Medical Supplies", "Peritoneal Dialysis"):
        rx_q = pd.DataFrame({
            "hadm_id": [1],
            "pharmacy_id": [501],
            "starttime": [pd.Timestamp("2020-01-01 00:30:00")],
            "stoptime": [pd.Timestamp("2020-01-02 00:00:00")],
            "drug": ["Heparin"],
            "drug_type": [bad_dt],
            "route": ["IV"],
        })
        # Blank-first vs populated-first pharmacy_id MUST both link to 501 and quarantine (0 admins)!
        em_a = pd.DataFrame({
            "hadm_id": [1, 1],
            "emar_id": ["E1", "E1"],
            "emar_seq": [1, 1],
            "charttime": [pd.Timestamp("2020-01-01 02:00:00")] * 2,
            "medication": ["Heparin", "Heparin"],
            "event_txt": ["Administered", "Administered"],
            "route": ["IV", "IV"],
            "pharmacy_id": [np.nan, 501],
        })
        em_b = em_a.iloc[::-1].reset_index(drop=True)
        for em_ord in (em_a, em_b):
            ev = Rx2MarEngine.from_dataframes(rx_q, em_ord).extract_events(coh, drugs=["heparin"], window=(-6, 24))
            assert int(ev["is_verified_admin"].sum()) == 0 if not ev.empty else True

        # Conflicting two distinct pharmacy_ids on same (emar_id, emar_seq) -> quarantined in BOTH orders!
        em_conf = em_a.assign(pharmacy_id=[501, 999])
        for em_ord in (em_conf, em_conf.iloc[::-1].reset_index(drop=True)):
            ev = Rx2MarEngine.from_dataframes(rx_q, em_ord).extract_events(coh, drugs=["heparin"], window=(-6, 24))
            assert int(ev["is_verified_admin"].sum()) == 0 if not ev.empty else True

    # Conflicting has_upstream_order (True vs False) on duplicate header -> quarantined identically in BOTH orders!
    em_up_a = pd.DataFrame({
        "hadm_id": [1, 1],
        "emar_id": ["E2", "E2"],
        "emar_seq": [1, 1],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00")] * 2,
        "medication": ["Heparin", "Heparin"],
        "event_txt": ["Administered", "Administered"],
        "route": ["IV", "IV"],
        "has_upstream_order": [True, False],
    })
    em_up_b = em_up_a.iloc[::-1].reset_index(drop=True)
    ev_u1 = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_up_a).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ev_u2 = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_up_b).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    assert ev_u1.empty and ev_u2.empty

    # Inverted independent in-memory pharmacy order (entertime < stoptime < starttime) MUST NOT yield State 3!
    em_1 = pd.DataFrame({
        "hadm_id": [1],
        "charttime": [pd.Timestamp("2020-01-01 03:00:00")],
        "medication": ["Heparin"],
        "event_txt": ["Administered"],
        "route": ["IV"],
    })
    ph_inv = pd.DataFrame({
        "hadm_id": [1],
        "entertime": [pd.Timestamp("2020-01-01 00:00:00")],
        "starttime": [pd.Timestamp("2020-01-01 02:00:00")],
        "stoptime": [pd.Timestamp("2020-01-01 01:00:00")],
        "medication": ["Heparin"],
        "route": ["IV"],
    })
    ev_inv = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_1, pharmacy=ph_inv).extract_events(coh, drugs=["heparin"], window=(-6, 24))
    rec_inv = reconcile_cohort(coh, ev_inv, drugs=["heparin"], detailed=True)
    assert int(rec_inv.loc[0, "has_upstream_order"]) == 0
    assert int(rec_inv.loc[0, "five_state_provenance"]) == 4

    # Closely spaced interior roots (0.15/0.78, Se=Sp=0.10/0.90, target obs_r ~ 233/309) MUST be caught!
    # Build deterministic validation dataset reproducing exact group prevalences 0.15/0.78 and Se=Sp=0.10/0.90
    n_g = 2000
    x_v = np.concatenate([np.zeros(n_g), np.ones(n_g)])
    y_v = np.tile([0, 1], n_g)
    a0 = np.array([1] * 300 + [0] * 1700)
    a1 = np.array([1] * 1560 + [0] * 440)
    a_v = np.concatenate([a0, a1])
    # Exact Se=Sp=0.10 for x=0: P(R=1|A=1)=0.10 (30/300), P(R=1|A=0)=0.90 (1530/1700)
    r0 = np.concatenate([
        np.array([1] * 30 + [0] * 270),
        np.array([1] * 1530 + [0] * 170),
    ])
    # Exact Se=Sp=0.90 for x=1: P(R=1|A=1)=0.90 (1404/1560), P(R=1|A=0)=0.10 (44/440)
    r1 = np.concatenate([
        np.array([1] * 1404 + [0] * 156),
        np.array([1] * 44 + [0] * 396),
    ])
    r_v = np.concatenate([r0, r1])
    df_v2 = pd.DataFrame({"y": y_v, "r": r_v, "a": a_v, "x": x_v})
    # Balanced target of 618 rows (309 per Y) with exact 233/309 observed proxy prevalence
    x_t = np.tile([0.0, 1.0], 309)
    y_t = np.concatenate([np.zeros(309, dtype=int), np.ones(309, dtype=int)])
    r_half = np.array([1] * 233 + [0] * 76)
    r_t = np.concatenate([r_half, r_half])
    df_t2 = pd.DataFrame({"y": y_t, "r": r_t, "x": x_t})
    res_close = sesp_reparameterized_qba_v2(df_v2, df_t2, "y", "r", "a", ["x"], n_iter=30, seed=1)
    assert res_close["status"] == "nonidentifiable_multiple_calibration_roots"
    assert res_close["cal_max_roots"] >= 2

    # Timestamped external creatinine baseline participates in 48-hour +0.3 mg/dL rule identically to in-series lab!
    cr_48 = pd.DataFrame({"hadm_id": [1], "hrs": [30.0], "valuenum": [1.3]})
    res_48_in = compute_kdigo_creatinine_aki_decimal(
        cr_48, prior_base_cr_series=pd.Series({1: 1.0}), prior_base_time_series=pd.Series({1: -10.0})
    )
    assert int(res_48_in.loc[1, "aki_stage1_plus"]) == 1  # 40h gap <= 48h -> +0.3 qualifies!
    res_48_out = compute_kdigo_creatinine_aki_decimal(
        cr_48, prior_base_cr_series=pd.Series({1: 1.0}), prior_base_time_series=pd.Series({1: -25.0})
    )
    assert int(res_48_out.loc[1, "aki_stage1_plus"]) == 0  # 55h gap > 48h & 1.3 < 1.5 -> does not qualify!

    # Fractional outcomes/exposures rejected in run_clustered_residual_diagnostic
    with pytest.raises(ValueError):
        run_clustered_residual_diagnostic(
            np.array([0.5, 1.0]), np.array([1, 0]), np.array([1, 0]), np.array([[0.0], [1.0]]), np.array([1, 2])
        )

    # Misaligned pandas Series indexes rejected across audit/episodes/outcomes
    s_a = pd.Series([1, 0, 1], index=[0, 1, 2])
    s_b = pd.Series([1, 0, 1], index=[2, 1, 0])
    with pytest.raises(ValueError):
        exposure_confusion_metrics(s_a, s_b)
    with pytest.raises(ValueError):
        four_conditional_rates(s_a, s_b, s_a, s_a, s_a)
    with pytest.raises(ValueError):
        aalen_johansen_cif(pd.Series([1.0, 2.0], index=[0, 1]), pd.Series([1, 0], index=[1, 0]), horizon=5.0)

    # Atlas post-prior columns strictly match ontology.py resolver (M4: 442->190->190; NW: 48->47->19)
    atlas = pd.read_csv(Path(__file__).resolve().parents[1] / "configs" / "formulary_risk_atlas_v214.csv")
    assert int((atlas["m4_native_unres_pct"] > 0).sum()) == 442
    assert int((atlas["m4_post_track2a_unres_pct"] > 0).sum()) == 190
    assert int((atlas["m4_post_prior_unres_pct"] > 0).sum()) == 190
    assert int((atlas["nw_native_unres_pct"].fillna(0) > 0).sum()) == 48
    assert int((atlas["nw_post_track2a_unres_pct"].fillna(0) > 0).sum()) == 47
    assert int((atlas["nw_post_prior_unres_pct"].fillna(0) > 0).sum()) == 19
    gluc = atlas.loc[atlas["clean_tok"] == "glucagon"].iloc[0]
    assert gluc["m4_post_prior_unres_pct"] == pytest.approx(0.1)
    assert gluc["nw_post_track2a_unres_pct"] == pytest.approx(100.0)
    assert gluc["nw_post_prior_unres_pct"] == pytest.approx(0.0)


def test_nwicu_csv_duplicate_keys_blank_string_id_and_xs_index(tmp_path):
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})

    # 1) String-valued blank/whitespace pharmacy_id (["", "501"] and ["  ", "501"]) across MIMIC-IV & NWICU DataFrames
    for db_type in ("mimic4", "nwicu"):
        ev_lbl = "Administered" if db_type == "mimic4" else "Applied"
        for bad_dt in ("BASE", "Medical Supplies", "Peritoneal Dialysis"):
            rx_s = pd.DataFrame({
                "hadm_id": [1],
                "pharmacy_id": ["501"],
                "starttime": [pd.Timestamp("2020-01-01 00:30:00")],
                "stoptime": [pd.Timestamp("2020-01-02 00:00:00")],
                "drug": ["Heparin"],
                "drug_type": [bad_dt],
                "route": ["IV"],
            })
            for blank_tok in ("", "  "):
                em_s = pd.DataFrame({
                    "hadm_id": [1, 1],
                    "emar_id": ["E1", "E1"],
                    "emar_seq": [1, 1],
                    "charttime": [pd.Timestamp("2020-01-01 02:00:00")] * 2,
                    "medication": ["Heparin", "Heparin"],
                    "event_txt": [ev_lbl, ev_lbl],
                    "route": ["IV", "IV"],
                    "pharmacy_id": [blank_tok, "501"],
                })
                for em_ord in (em_s, em_s.iloc[::-1].reset_index(drop=True)):
                    ev = Rx2MarEngine.from_dataframes(rx_s, em_ord, db_type=db_type).extract_events(coh, drugs=["heparin"], window=(-6, 24))
                    assert (int(ev["is_verified_admin"].sum()) == 0) if not ev.empty else True

    # 2) Compressed NWICU CSV backend retains emar_id, emar_seq & has_upstream_order and enforces duplicate-header quarantine!
    nw_dir = tmp_path / "nwicu_dup_csv"
    (nw_dir / "nw_hosp").mkdir(parents=True)
    for bad_dt in ("BASE", "Medical Supplies", "Peritoneal Dialysis"):
        rx_csv = pd.DataFrame({
            "hadm_id": [1],
            "pharmacy_id": [501],
            "starttime": ["2020-01-01 00:30:00"],
            "stoptime": ["2020-01-02 00:00:00"],
            "drug": ["Heparin"],
            "route": ["IV"],
            "drug_type": [bad_dt],
            "prod_strength": [""],
            "dose_val_rx": [np.nan],
            "dose_unit_rx": [""],
        })
        rx_csv.to_csv(nw_dir / "nw_hosp" / "prescriptions.csv.gz", index=False, compression="gzip")

        for pids in ([np.nan, 501], [501, np.nan], [501, 999], [999, 501]):
            em_csv = pd.DataFrame({
                "hadm_id": [1, 1],
                "emar_id": ["E1", "E1"],
                "emar_seq": [1, 1],
                "charttime": ["2020-01-01 02:00:00", "2020-01-01 02:00:00"],
                "medication": ["Heparin", "Heparin"],
                "event_txt": ["Applied", "Applied"],
                "pharmacy_id": pids,
            })
            em_csv.to_csv(nw_dir / "nw_hosp" / "emar.csv.gz", index=False, compression="gzip")
            ev = connect_nwicu(nw_dir).extract_events(coh, drugs=["heparin"], window=(-6, 24))
            assert (int(ev["is_verified_admin"].sum()) == 0) if not ev.empty else True

    # Conflicting has_upstream_order in NWICU CSV -> quarantined (0 administrations in both orders)
    pd.DataFrame(columns=["hadm_id", "pharmacy_id", "starttime", "stoptime", "drug", "route", "drug_type", "prod_strength", "dose_val_rx", "dose_unit_rx"]).to_csv(
        nw_dir / "nw_hosp" / "prescriptions.csv.gz", index=False, compression="gzip"
    )
    for ups in ([True, False], [False, True]):
        em_up_csv = pd.DataFrame({
            "hadm_id": [1, 1],
            "emar_id": ["E2", "E2"],
            "emar_seq": [1, 1],
            "charttime": ["2020-01-01 02:00:00", "2020-01-01 02:00:00"],
            "medication": ["Heparin", "Heparin"],
            "event_txt": ["Applied", "Applied"],
            "pharmacy_id": [np.nan, np.nan],
            "has_upstream_order": ups,
        })
        em_up_csv.to_csv(nw_dir / "nw_hosp" / "emar.csv.gz", index=False, compression="gzip")
        ev = connect_nwicu(nw_dir).extract_events(coh, drugs=["heparin"], window=(-6, 24))
        assert ev.empty

    # 3) Misaligned pandas DataFrame/Series index on X_s rejected in run_clustered_residual_diagnostic
    s_idx = pd.Series([0, 1, 0, 1], index=[0, 1, 2, 3])
    X_rev = pd.DataFrame({"x": [1.0, 2.0, 3.0, 4.0]}, index=[3, 2, 1, 0])
    with pytest.raises(ValueError):
        run_clustered_residual_diagnostic(s_idx, s_idx, s_idx, X_rev, s_idx)


def test_inputevents_requires_stay_id_when_stay_id_col_specified():
    coh = pd.DataFrame({
        "stay_id": [101, 102],
        "hadm_id": [1, 1],
        "admittime": [pd.Timestamp("2020-01-01 00:00:00"), pd.Timestamp("2020-01-01 12:00:00")],
    })
    icu_missing_stay = pd.DataFrame({
        "hadm_id": [1],
        "starttime": [pd.Timestamp("2020-01-01 02:00:00")],
        "endtime": [pd.Timestamp("2020-01-01 04:00:00")],
        "amount": [2.0],
        "label": ["Magnesium Sulfate"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), inputevents=icu_missing_stay, db_type="mimic4")
    with pytest.raises(ValueError, match="stay_id"):
        eng.extract_events(coh, drugs=["magnesium_sulfate"], window=(-6, 24), id_col="stay_id", hadm_col="hadm_id", stay_id_col="stay_id")


def test_blank_ids_do_not_cross_link_or_collapse_emar_rows():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    rx = pd.DataFrame({
        "hadm_id": [1],
        "pharmacy_id": ["   "],
        "starttime": [pd.Timestamp("2020-01-01 00:30:00")],
        "stoptime": [pd.Timestamp("2020-01-01 12:00:00")],
        "drug": ["Magnesium Sulfate"],
        "route": ["IV"],
    })
    em = pd.DataFrame({
        "hadm_id": [1, 1],
        "pharmacy_id": ["", " "],
        "emar_id": ["", "   "],
        "emar_seq": ["", ""],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00"), pd.Timestamp("2020-01-01 08:00:00")],
        "medication": ["Warfarin", "Warfarin"],
        "event_txt": ["Administered", "Administered"],
        "route": ["", ""],
    })
    eng = Rx2MarEngine.from_dataframes(rx, em, db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["warfarin"], window=(-6, 24))
    em_rows = ev[ev["channel"] == "emar_admin"]
    assert len(em_rows) == 2
    assert not em_rows["has_linked_upstream_order"].any()
    assert (em_rows["route_evidence_source"] != "linked_rx_asof_inherited").all()


def test_audit_timestamp_semantics_zero_valid_timestamps_flag():
    em = pd.DataFrame({
        "hadm_id": [1, 2],
        "event_txt": ["BlankTimeStatus", "BlankTimeStatus"],
        "charttime": [pd.NaT, None],
    })
    res = audit_timestamp_semantics(em)
    assert len(res) == 1
    assert res.iloc[0]["n_valid_time"] == 0
    assert res.iloc[0]["semantic_audit_flag"] == "INSUFFICIENT_VALID_TIMESTAMPS"
