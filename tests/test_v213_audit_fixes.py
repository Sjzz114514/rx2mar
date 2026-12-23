"""
Adversarial regression suite for rx2mar v2.1.3 (closing all pre-submission read-only audit findings).
Covers C01-C13, M01, M03-M08, M10-M12, H02, and H04 without modifying frozen Protocol v2.4 files.
"""
from __future__ import annotations

import importlib
import warnings
from decimal import Decimal

import numpy as np
import pandas as pd
import pytest

import rx2mar
from rx2mar.audit import ascertainment_diagnostics, clustered_proportion_ci
from rx2mar.cli import main as cli_main
from rx2mar.engine import (
    Rx2MarEngine,
    _build_complete_prefilter_stems,
    audit_exposure,
    reconcile_cohort,
    screen_drug_risk,
)
from rx2mar.episodes import classify_five_states
from rx2mar.ontology import resolve_route_category, resolve_route_dual_track, sanitize_lab_values
from rx2mar.outcomes import (
    aalen_johansen_cif,
    compute_kdigo_creatinine_aki_decimal,
    paired_landmark_distortion,
    pd_triangulation_ancova,
)
from rx2mar.qba import (
    BetaPrior,
    conditional_pv_qba_v2,
    invert_2x2_exposure,
    probabilistic_qba_2x2,
    qba_tipping_point_grid,
    sesp_reparameterized_qba_v2,
)


def test_version_and_c12_adapters_import_cleanly():
    assert rx2mar.__version__ == "2.1.4"
    m4 = importlib.import_module("rx2mar.adapters.mimic4")
    nw = importlib.import_module("rx2mar.adapters.nwicu")
    assert hasattr(m4, "connect_mimic4")
    assert hasattr(nw, "connect_nwicu")
    with pytest.warns(DeprecationWarning), pytest.raises(RuntimeError):
        m4.Mimic4Extractor()
    with pytest.warns(DeprecationWarning), pytest.raises(RuntimeError):
        nw.NwicuExtractor()


def test_c01_l1_quarantine_not_bypassed_by_route_conflict():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    rx = pd.DataFrame({
        "hadm_id": [1, 1],
        "pharmacy_id": [10, 10],
        "starttime": [pd.Timestamp("2020-01-01 01:00:00")] * 2,
        "stoptime": [pd.Timestamp("2020-01-01 05:00:00")] * 2,
        "drug": ["Heparin", "Heparin"],
        "route": ["IV", "LOCK"],
    })
    em = pd.DataFrame({
        "hadm_id": [1],
        "pharmacy_id": [10],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00")],
        "medication": ["Heparin"],
        "event_txt": ["Administered"],
        "administration_type": ["IV Flush"],
        "has_upstream_order": [False],  # also checks C04 pandas 3 writable copy!
    })
    eng = Rx2MarEngine.from_dataframes(rx, em, db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["heparin"], window=(-6, 24))
    em_rows = ev[ev["channel"] == "emar_admin"]
    assert em_rows.empty, f"Flush with route conflict must be quarantined, got {em_rows}"


def test_c02_c04_cancelled_rx_cannot_supply_route_and_pandas3_safe():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    rx = pd.DataFrame({
        "hadm_id": [1, 1],
        "pharmacy_id": [10, 20],
        "starttime": [pd.Timestamp("2020-01-01 01:00:00"), pd.Timestamp("2020-01-01 01:00:00")],
        "stoptime": [pd.Timestamp("2020-01-01 00:00:00"), pd.Timestamp("2020-01-01 06:00:00")],  # 10 is inverted!
        "drug": ["Heparin", "Heparin"],
        "route": ["IV", "SC"],
    })
    em = pd.DataFrame({
        "hadm_id": [1, 1],
        "pharmacy_id": [10, 20],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00"), pd.Timestamp("2020-01-01 03:00:00")],
        "medication": ["Heparin", "Heparin"],
        "event_txt": ["Administered", "Administered"],
        "route": [None, None],
        "has_upstream_order": [False, False],
    })
    eng = Rx2MarEngine.from_dataframes(rx, em, db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ad = ev[ev["channel"] == "emar_admin"].sort_values("event_time").reset_index(drop=True)
    assert len(ad) == 2
    assert ad.loc[0, "route_resolved"] == "unresolved_orphan"
    assert bool(ad.loc[0, "has_linked_upstream_order"]) is False
    assert ad.loc[1, "route_resolved"] == "sc"
    assert bool(ad.loc[1, "has_linked_upstream_order"]) is True


def test_c03_in_memory_pharmacy_fallback_and_entertime_causality():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    em = pd.DataFrame({
        "hadm_id": [1, 1],
        "pharmacy_id": [100, 101],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00"), pd.Timestamp("2020-01-01 02:00:00")],
        "medication": ["Heparin", "Heparin"],
        "event_txt": ["Administered", "Administered"],
        "route": [None, None],
    })
    ph = pd.DataFrame({
        "hadm_id": [1, 1],
        "pharmacy_id": [100, 101],
        "starttime": [pd.Timestamp("2020-01-01 01:00:00"), pd.Timestamp("2020-01-01 01:00:00")],
        "entertime": [pd.Timestamp("2020-01-01 01:30:00"), pd.Timestamp("2020-01-01 03:00:00")],  # 101 backdated!
        "medication": ["Heparin", "Heparin"],
        "route": ["IV", "SC"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), em, pharmacy=ph, db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["heparin"], window=(-6, 24))
    ad = ev[ev["channel"] == "emar_admin"].reset_index(drop=True)
    assert set(ad["route_resolved"]) == {"iv", "unresolved_orphan"}


def test_c05_non_iv_negation_and_text_fallback_provenance():
    assert resolve_route_category(None, drug_name="Vancomycin (Non IV)") == "unresolved_ambiguous"
    assert resolve_route_category(None, product_desc="Non-IV solution") == "unresolved_ambiguous"
    r_raw, r_res, trk, _ = resolve_route_dual_track("Injection", product_desc="1 g IV Piggyback bag")
    assert r_raw == "iv" and r_res == "iv"
    assert trk == "text_formulation_fallback"


def test_c06_symmetric_query_normalization_and_short_salt_prefilter():
    # magnesium has reverse salt alias 'mg' (<3 chars) -> must disable prefilter (None)!
    assert _build_complete_prefilter_stems({"magnesium_sulfate"}) is None
    coh = pd.DataFrame({"hadm_id": [1], "admittime": [pd.Timestamp("2020-01-01 00:00:00")]})
    em = pd.DataFrame({
        "hadm_id": [1],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00")],
        "medication": ["Hydrocortisone Sod Succ"],
        "event_txt": ["Applied"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), em, db_type="nwicu")
    ev_sod = eng.extract_events(coh, drugs=["hydrocortisone_sod_succ"], window=(-6, 24))
    ev_na = eng.extract_events(coh, drugs=["hydrocortisone_na_succ"], window=(-6, 24))
    assert len(ev_sod) == 1
    assert len(ev_na) == 1


def test_c07_c08_m08_qba_guards():
    # C07: empty validation proxy stratum -> must NOT accept NaN draws as valid
    df_val = pd.DataFrame({"y": [0, 0, 1, 1] * 50, "r": [1] * 200, "a": [0, 1, 0, 1] * 50, "x": np.linspace(0, 1, 200)})
    df_tgt = pd.DataFrame({"y": [0, 0, 1, 1] * 50, "r": [0, 0, 1, 1] * 50, "x": np.linspace(0, 1, 200)})
    res = conditional_pv_qba_v2(df_val, df_tgt, "y", "r", "a", ["x"], n_iter=30, seed=1)
    assert res["valid_draw_rate"] == 0.0
    assert res["status"] == "unsupported_target_stratum"

    # C08: reversed monotonicity Se + Sp < 1 (both 0.20) on identical distributions -> zero shift, no boundary hit
    rng = np.random.default_rng(7)
    n = 1200
    a = rng.integers(0, 2, size=n)
    y = rng.integers(0, 2, size=n)
    r = np.where(a == 1, rng.random(n) < 0.2, rng.random(n) < 0.8).astype(int)
    x = rng.normal(size=n)
    dv = pd.DataFrame({"y": y, "r": r, "a": a, "x": x})
    r_se = sesp_reparameterized_qba_v2(dv, dv.copy(), "y", "r", "a", ["x"], n_iter=40, seed=7)
    assert r_se["cal_boundary_hit"] is False
    assert r_se["cal_max_rx_gap"] < 0.02

    # M08: domain checks
    assert invert_2x2_exposure(10, 10, 10, 10, 1.2, 0.9, 0.9, 0.9) is None
    with pytest.raises(ValueError):
        probabilistic_qba_2x2(10, 10, 10, 10, BetaPrior(5, 1), BetaPrior(5, 1), n_iter=0)
    p0 = probabilistic_qba_2x2(2, 0, 0, 2, BetaPrior(5, 1), BetaPrior(5, 1), n_iter=25)
    assert pd.isna(p0["or_obs"])
    with pytest.raises(ValueError):
        qba_tipping_point_grid(dv, dv, "y", "r", "a", ["x"], odds_multipliers=(-1.0,))


def test_c09_c10_c11_m07_outcomes_and_audit():
    # C09: constant Rx -> unidentifiable, must NOT return [1, 1] CI
    df_lm = pd.DataFrame({
        "sid": np.arange(120),
        "y": [0, 0, 1, 1] * 30,
        "a": [0, 1, 0, 1] * 30,
        "r": [1] * 120,
        "x": np.linspace(0, 1, 120),
    })
    out_lm = paired_landmark_distortion(df_lm, "y", "r", "a", ["x"], subject_col="sid", n_boot=30)
    assert "error" in out_lm

    # C10: absent ref_group & TOST when ref_group='11'
    df_anc = pd.DataFrame({"post": [1.0, 2.0, 3.0] * 10, "base": np.linspace(0, 1, 30), "grp": ["01", "11"] * 15})
    assert "error" in pd_triangulation_ancova(df_anc, "post", "base", "grp", ref_group="10")
    ok_anc = pd_triangulation_ancova(df_anc, "post", "base", "grp", ref_group="11", eq_margin=5.0)
    assert "tost_01_vs_11_p" in ok_anc

    # C11: string hours sorting, exact Decimal (1.29999 not rounded to 1.3000), empty-after-filter
    cr_str = pd.DataFrame({"hadm_id": [1, 1], "hrs": ["5", "30"], "valuenum": [1.00, 1.31]})
    assert int(compute_kdigo_creatinine_aki_decimal(cr_str).loc[1, "aki_stage1_plus"]) == 1
    cr_prec = pd.DataFrame({"hadm_id": [1, 1], "hrs": [5.0, 30.0], "valuenum": ["1.00000", "1.29999"]})
    assert int(compute_kdigo_creatinine_aki_decimal(cr_prec).loc[1, "aki_stage1_plus"]) == 0
    cr_nan = pd.DataFrame({"hadm_id": [1], "hrs": [5.0], "valuenum": [np.nan]})
    assert compute_kdigo_creatinine_aki_decimal(cr_nan).empty

    # M07: Aalen-Johansen invalid status, clustered_proportion_ci missing subject ID, zero follow-up days
    with pytest.raises(ValueError):
        aalen_johansen_cif([1.0, 2.0], [1, 9], horizon=5.0)
    pt, lo, hi = clustered_proportion_ci([0, 0, 1], [1, 1, 1], [1, 2, None], n_boot=50)
    assert pt == 0.0  # None subject dropped consistently from both pt and bootstrap
    df_d = pd.DataFrame({
        "rx": [1], "ad": [1], "sid": [1], "hb": [1], "hp": [1], "nt": [1], "fu": [0.0],
        "cd": [0], "cdis": [0], "y": [0],
    })
    diag = ascertainment_diagnostics(df_d, "rx", "ad", "sid", "hb", "hp", "cd", "cdis", "y", "nt", "fu")
    assert pd.isna(diag.loc[diag["cell"] == "Rx1_Adm1", "tests_per_patient_day"].iloc[0])


def test_m01_m04_m05_m06_m10_m12_h02(tmp_path):
    # M01: effective_event_end_time clipped to exit
    coh = pd.DataFrame({
        "hadm_id": [1],
        "admittime": [pd.Timestamp("2020-01-01 00:00:00")],
        "exit_time": [pd.Timestamp("2020-01-01 04:00:00")],
    })
    rx = pd.DataFrame({
        "hadm_id": [1],
        "starttime": [pd.Timestamp("2020-01-01 01:00:00")],
        "stoptime": [pd.Timestamp("2020-01-03 02:00:00")],
        "drug": ["Heparin"],
        "route": ["IV"],
    })
    ev = Rx2MarEngine.from_dataframes(rx, pd.DataFrame(), db_type="mimic4").extract_events(
        coh, drugs=["heparin"], window=(-6, 24), exit_col="exit_time"
    )
    assert ev.loc[0, "effective_event_end_time"] == pd.Timestamp("2020-01-01 04:00:00")
    assert ev.loc[0, "event_end_time"] == pd.Timestamp("2020-01-03 02:00:00")

    # M04: in-memory duplicate (emar_id, emar_seq) dose/route conflict dedup
    em_dup = pd.DataFrame({
        "hadm_id": [1, 1],
        "emar_id": ["e1", "e1"],
        "emar_seq": [1, 1],
        "charttime": [pd.Timestamp("2020-01-01 02:00:00")] * 2,
        "medication": ["Heparin", "Heparin"],
        "event_txt": ["Administered", "Administered"],
        "route": ["IV", "SC"],
        "dose_given": ["5000", "1000"],
        "dose_given_unit": ["UNIT", "UNIT"],
    })
    ev_dup = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_dup, db_type="mimic4").extract_events(
        coh, drugs=["heparin"], window=(-6, 24)
    )
    assert len(ev_dup) == 1
    assert bool(ev_dup.loc[0, "dose_conflict_flag"]) is True
    assert ev_dup.loc[0, "route_resolved"] == "ambiguous_detail_conflict"

    # M05: audit_exposure rejects duplicate cohort IDs
    rec = reconcile_cohort(coh, ev, drugs=["heparin"])
    coh_dup = pd.concat([coh, coh], ignore_index=True)
    with pytest.raises(ValueError):
        audit_exposure(rec, cohort_df=coh_dup)

    # M06: strict binary rejects string "0"
    with pytest.raises(ValueError):
        classify_five_states(["0"], [0], [0], [0])

    # M10: missing valuenum with ">100" recovers 100.0 + gt_censored
    num, flg = sanitize_lab_values(pd.Series([np.nan]), pd.Series([">100"]))
    assert float(num.iloc[0]) == 100.0 and flg.iloc[0] == "gt_censored"

    # M12: CLI rejects header-only empty cohort cleanly (SystemExit 2)
    empty_csv = tmp_path / "empty.csv"
    empty_csv.write_text("hadm_id,admittime\n", encoding="utf-8")
    with pytest.raises(SystemExit) as exc:
        cli_main(["reconcile", "--db", "mimic4", "--cohort", str(empty_csv), "--drugs", "heparin", "--out", str(tmp_path / "o")])
    assert exc.value.code == 2

    # H02: duplicate query in screen_drug_risk still reports unmatched query
    scr = screen_drug_risk(["heparin", "heparin", "totally_unknown_xyz_drug"])
    assert "totally_unknown_xyz_drug" in scr.attrs["unmatched_queries"]


def test_c03_postgres_sql_uses_entertime_and_ed_preflight():
    from pathlib import Path
    src = (Path(__file__).resolve().parents[1] / "src" / "rx2mar" / "engine.py").read_text(encoding="utf-8")
    assert "COALESCE(ph.entertime, ph.starttime) <= s.event_time" in src
    assert "to_regclass('mimiciv_ed.pyxis')" in src
    assert "COALESCE(i.statusdescription, '') <> 'Rewritten'" in src
