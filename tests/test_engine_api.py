"""
Comprehensive unit, adversarial edge-case, and live-database regression tests for `rx2mar` v2.1.2
(covering all 26 invariants from independent-audit Section 8.2 audit + v2_41 r2 closure invariants).
"""
from __future__ import annotations
import os

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import rx2mar
from rx2mar import (
    Rx2MarEngine,
    audit_exposure,
    clean_nwicu_drug_token,
    connect_mimic4,
    connect_nwicu,
    reconcile_cohort,
    screen_drug_risk,
)
from rx2mar.cli import main as cli_main
from rx2mar.engine import _build_complete_prefilter_stems

ROOT = Path(__file__).resolve().parents[1]
WH = ROOT / "outputs" / "warehouse_v2"
TAB = ROOT / "outputs" / "tables_v2"
REP = ROOT / "outputs" / "replication_v2"
NW_DIR = Path(os.environ.get("RX2MAR_NWICU_DIR", "__RX2MAR_NO_LOCAL_NWICU__"))


# ------------------------------------------------------------------------------
# 1. Offline Formulary Atlas & Screening Tests
# ------------------------------------------------------------------------------

def test_offline_screen_drug_risk_per_token_and_metrics():
    # Per-token fallback: "furo" must still match even when paired with exact hit "heparin" (P2-02)
    df = screen_drug_risk("furo,heparin,totally_nonexistent_xyz")
    toks = set(df["clean_tok"].astype(str))
    assert "heparin" in toks
    assert any("furo" in t for t in toks)
    assert df.attrs["unmatched_queries"] == ["totally_nonexistent_xyz"]
    assert {"m4_p_pos", "m4_kappa", "m4_triage_heuristic", "nw_support_status", "dual_hosp_same_dir_ge20"} <= set(df.columns)

    # Same-direction dual-hospital filter excludes opposite-direction fentanyl (M4 r2=98%, NW r1=82%)
    dh_same = screen_drug_risk(dual_hospital_same_dir_only=True, top_n=100)
    assert len(dh_same) >= 40
    assert (dh_same["dual_hosp_same_dir_ge20"] == True).all()
    assert "fentanyl" not in set(dh_same["clean_tok"])

    # Negative top_n raises ValueError (P2-03)
    with pytest.raises(ValueError):
        screen_drug_risk("heparin", top_n=-5)


# ------------------------------------------------------------------------------
# 2. Normalization, Prefilter Completeness, & Query-Order Invariance (P0-03, P0-04)
# ------------------------------------------------------------------------------

def test_prefilter_includes_truncations_and_nwicu_salts():
    stems = set(_build_complete_prefilter_stems({"heparin", "albuterol", "vancomycin"}))
    assert {"heparin", "hepari", "albuterol", "albut", "albute", "albuter", "vancomycin", "vancomyci"} <= stems

    assert clean_nwicu_drug_token("NOREPINEPHRINE BITARTRATE-D5W 4 MG/250 ML IV") == "norepinephrine"
    assert clean_nwicu_drug_token("NOREPINEPHRINE BITARTRATE 1 MG/ML IV") == "norepinephrine"
    assert clean_nwicu_drug_token("PIPERACILLIN/TAZOBACTAM 4.5 G IVPB") == "piperacillin-tazobactam"
    assert clean_nwicu_drug_token("METHYLPREDNISOLONE SODIUM SUCC 40 MG IV") == "methylprednisolone_sodium_succ"


def test_overlapping_parent_salt_query_invariance():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": pd.to_datetime(["2180-01-01 00:00"])})
    rx = pd.DataFrame({
        "hadm_id": [1], "starttime": pd.to_datetime(["2180-01-01 01:00"]), "stoptime": pd.to_datetime(["2180-01-01 10:00"]),
        "drug": ["Heparin Sodium"], "route": ["IV"], "drug_type": ["MAIN"],
    })
    em = pd.DataFrame({
        "hadm_id": [1], "charttime": pd.to_datetime(["2180-01-01 02:00"]),
        "medication": ["Heparin"], "event_txt": ["Administered"], "route": ["IV"],
    })
    eng = Rx2MarEngine.from_dataframes(rx, em, db_type="mimic4")

    # Default rejects overlapping parent & salt query
    with pytest.raises(ValueError, match="Overlapping drug queries"):
        eng.extract_events(coh, drugs=["heparin", "heparin_sodium"], window=(0, 24))

    # Explicit allow_overlapping_queries=True is strictly order-invariant!
    ev_1 = eng.extract_events(coh, drugs=["heparin", "heparin_sodium"], window=(0, 24), allow_overlapping_queries=True)
    ev_2 = eng.extract_events(coh, drugs=["heparin_sodium", "heparin"], window=(0, 24), allow_overlapping_queries=True)
    r1 = reconcile_cohort(coh, ev_1, drugs=["heparin", "heparin_sodium"])
    r2 = reconcile_cohort(coh, ev_2, drugs=["heparin_sodium", "heparin"])
    pd.testing.assert_frame_equal(r1, r2)


# ------------------------------------------------------------------------------
# 3. Multi-Stay Cohorts, Interval Intersection, Exit Censoring, Empty Schema (P0-05, P0-06, P0-10)
# ------------------------------------------------------------------------------

def test_duplicate_id_rejected_and_multi_icu_stay_supported():
    dup_coh = pd.DataFrame({
        "hadm_id": [10, 10],
        "admittime": pd.to_datetime(["2180-01-01 00:00", "2180-01-03 00:00"]),
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), db_type="mimic4")
    with pytest.raises(ValueError, match="Duplicate values"):
        eng.extract_events(dup_coh, drugs=["heparin"])

    # Distinct stay_id sharing same hadm_id works cleanly!
    stay_coh = pd.DataFrame({
        "stay_id": [1001, 1002],
        "hadm_id": [10, 10],
        "intime": pd.to_datetime(["2180-01-01 00:00", "2180-01-05 00:00"]),
    })
    em = pd.DataFrame({
        "hadm_id": [10, 10],
        "charttime": pd.to_datetime(["2180-01-01 04:00", "2180-01-05 06:00"]),
        "medication": ["Heparin", "Heparin"],
        "event_txt": ["Administered", "Administered"],
        "route": ["IV", "IV"],
    })
    eng2 = Rx2MarEngine.from_dataframes(pd.DataFrame(), em, db_type="mimic4")
    ev = eng2.extract_events(stay_coh, drugs=["heparin"], window=(0, 24), id_col="stay_id", hadm_col="hadm_id", index_col="intime")
    rec = reconcile_cohort(stay_coh, ev, drugs=["heparin"], id_col="stay_id")
    assert len(rec) == 2
    assert set(rec["stay_id"]) == {1001, 1002}
    assert (rec["admin_exposed"] == 1).all()


def test_interval_intersection_exit_before_window_and_empty_detailed_schema():
    coh = pd.DataFrame({
        "hadm_id": [1, 2, 3],
        "admittime": pd.to_datetime(["2180-01-01 00:00", "2180-01-02 00:00", "2180-01-03 00:00"]),
        "exit_time": pd.to_datetime(["2180-01-02 00:00", "2180-01-01 21:00", "2180-01-03 01:00"]),  # pt 2 exited at -3h before [0, 24)!
    })
    rx = pd.DataFrame({
        "hadm_id": [1, 2, 3],
        "starttime": pd.to_datetime(["2179-12-31 14:00", "2180-01-01 14:00", "2180-01-03 05:00"]),  # pt1 carried-in (-10h); pt2 exited before window; pt3 after exit!
        "stoptime": pd.to_datetime(["2180-01-01 05:00", "2180-01-02 05:00", "2180-01-03 10:00"]),
        "drug": ["Heparin", "Heparin", "Heparin"],
        "route": ["IV", "IV", "IV"],
        "drug_type": ["MAIN", "MAIN", "MAIN"],
    })
    eng = Rx2MarEngine.from_dataframes(rx, pd.DataFrame(), db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["heparin"], window=(0, 24), exit_col="exit_time")
    rec = reconcile_cohort(coh, ev, drugs=["heparin"], detailed=True)
    # Pt 1: carried-in order -> raw start -10h, within-window start 0h!
    r1 = rec[rec["hadm_id"] == 1].iloc[0]
    assert r1["rx_exposed"] == 1
    assert bool(r1["carried_in_rx_order"]) is True
    assert pytest.approx(float(r1["first_rx_start_hr"]), abs=1e-6) == -10.0
    assert pytest.approx(float(r1["first_within_window_rx_hr"]), abs=1e-6) == 0.0
    # Pt 2 (exit before window) and Pt 3 (order after exit): strictly unexposed!
    assert int(rec.loc[rec["hadm_id"] == 2, "rx_exposed"].iloc[0]) == 0
    assert int(rec.loc[rec["hadm_id"] == 3, "rx_exposed"].iloc[0]) == 0

    # All events censored by exit -> zero KeyError AND full detailed schema preserved!
    coh_all_cens = pd.DataFrame({"hadm_id": [3], "admittime": pd.to_datetime(["2180-01-03 00:00"]), "exit_time": pd.to_datetime(["2180-01-03 01:00"])})
    ev_empty = eng.extract_events(coh_all_cens, drugs=["heparin"], window=(0, 24), exit_col="exit_time")
    assert ev_empty.empty
    assert {"route_raw", "route_resolved", "route_track_used"} <= set(ev_empty.columns)
    rec_empty_det = reconcile_cohort(coh_all_cens, ev_empty, drugs=["heparin"], detailed=True)
    assert {"five_state_provenance", "has_upstream_order", "has_ed_pyxis"} <= set(rec_empty_det.columns)


# ------------------------------------------------------------------------------
# 4. Five-State Provenance, Cross-Channel, Mixed Route, & In-Memory Pyxis (P0-01, P0-07, P0-10, P1-07)
# ------------------------------------------------------------------------------

def test_five_state_provenance_pyxis_mixed_route_and_cross_channel():
    coh = pd.DataFrame({
        "hadm_id": [1, 2, 3, 4, 5],
        "admittime": pd.to_datetime(["2180-01-01 00:00"] * 5),
    })
    rx = pd.DataFrame({
        "hadm_id": [1], "starttime": pd.to_datetime(["2180-01-01 01:00"]), "stoptime": pd.to_datetime(["2180-01-01 20:00"]),
        "drug": ["Methylprednisolone"], "route": ["IV"], "drug_type": ["MAIN"],
    })
    em = pd.DataFrame({
        "hadm_id": [1, 1, 2],
        "charttime": pd.to_datetime(["2180-01-01 02:00", "2180-01-01 12:00", "2180-01-01 03:00"]),
        "medication": ["Methylprednisolone", "Methylprednisolone", "Methylprednisolone"],
        "event_txt": ["Administered", "Administered", "Administered"],
        "route": ["IV", "PO", "IV"],
        "has_upstream_order": [True, True, True],  # pt2 has Admin + linked upstream order, NO Rx -> State 3!
    })
    icu = pd.DataFrame({
        "hadm_id": [1], "starttime": pd.to_datetime(["2180-01-01 02:00"]), "endtime": pd.to_datetime(["2180-01-01 04:00"]),
        "label": ["Methylprednisolone"], "amount": [40.0], "amountuom": ["mg"], "ordercategoryname": ["01-Drips"],
    })
    pyx = pd.DataFrame({
        "hadm_id": [3], "charttime": pd.to_datetime(["2180-01-01 01:30"]), "name": ["Methylprednisolone"],  # pt3 Pyxis only -> State 51!
    })
    ph = pd.DataFrame({
        "hadm_id": [4], "starttime": pd.to_datetime(["2180-01-01 01:00"]), "stoptime": pd.to_datetime(["2180-01-01 10:00"]),
        "medication": ["Methylprednisolone"], "route": ["IV"],  # pt4 upstream pharmacy only -> State 52!
    })

    eng = Rx2MarEngine.from_dataframes(rx, em, inputevents=icu, ed_pyxis=pyx, pharmacy=ph, db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["methylprednisolone"], window=(0, 24))
    rec = reconcile_cohort(coh, ev, drugs=["methylprednisolone"], detailed=True)

    s5 = dict(zip(rec["hadm_id"], rec["five_state_provenance"]))
    assert s5[1] == 1   # Concordant
    assert s5[2] == 3   # Admin + upstream order, No Rx (previously impossible!)
    assert s5[3] == 51  # ED Pyxis only (previously broken in-memory!)
    assert s5[4] == 52  # Upstream pharmacy order only (previously impossible!)
    assert s5[5] == 0   # Unexposed

    # Pt 1 has mixed IV + enteral AND same-timestamp eMAR + ICU pump overlap!
    r1 = rec[rec["hadm_id"] == 1].iloc[0]
    assert bool(r1["mixed_route"]) is True
    assert r1["observed_route_set"] == "enteral|iv"
    assert int(r1["n_admin_source_records"]) == 3
    assert bool(r1["has_same_timestamp_cross_channel"]) is True


# ------------------------------------------------------------------------------
# 5. NWICU Realistic Schema (NO eMAR route!), As-Of Linkage, Future Block, Not Given (P0-02, P0-09)
# ------------------------------------------------------------------------------

def test_nwicu_realistic_schema_asof_route_future_block_and_not_given():
    coh = pd.DataFrame({"hadm_id": [101, 102, 103], "admittime": pd.to_datetime(["2195-10-14 00:00"] * 3)})
    rx = pd.DataFrame({
        "hadm_id": [101, 102, 103],
        "pharmacy_id": [9001, 9002, 9003],
        "starttime": pd.to_datetime(["2195-10-14 01:00", "2195-10-14 05:00", "2195-10-14 01:00"]),  # 102 rx starts AFTER charttime!
        "stoptime": pd.to_datetime(["2195-10-14 20:00", "2195-10-14 20:00", "2195-10-14 20:00"]),
        "drug": ["FUROSEMIDE 10 MG/ML INJ SOLN"] * 3,
        "route": ["Intravenous", "Intravenous", "Intravenous"],
    })
    # Actual NWICU eMAR has NO `route` column!
    em = pd.DataFrame({
        "hadm_id": [101, 102, 103, 103],
        "pharmacy_id": [9001, 9002, 9003, 9003],
        "charttime": pd.to_datetime(["2195-10-14 02:00", "2195-10-14 02:00", "2195-10-14 02:00", "2195-10-14 04:00"]),
        "medication": ["FUROSEMIDE 10 MG/ML INJ SOLN"] * 4,
        "event_txt": ["Applied", "Applied", "Not Given", "Confirmed"],
    })
    eng = Rx2MarEngine.from_dataframes(rx, em, db_type="nwicu")
    ev = eng.extract_events(coh, drugs=["furosemide"], window=(0, 24), include_nwicu_confirmed=False)

    # 101: as-of linked IV route inherited!
    e101 = ev[(ev["hadm_id"] == 101) & (ev["channel"] == "emar_admin")].iloc[0]
    assert e101["route_evidence_source"] == "linked_rx_asof_inherited"
    assert e101["route_raw"] == "iv"

    # 102: future prescription link blocked (zero future leakage)!
    e102 = ev[(ev["hadm_id"] == 102) & (ev["channel"] == "emar_admin")].iloc[0]
    assert e102["route_evidence_source"] == "linked_rx_future_blocked"

    # 103: Confirmed excluded, Not Given preserved as emar_not_given -> State 21!
    rec = reconcile_cohort(coh, ev, drugs=["furosemide"], detailed=True)
    r103 = rec[rec["hadm_id"] == 103].iloc[0]
    assert r103["reconciliation_state"] == "Order_No_Observed_Admin"
    assert int(r103["has_explicit_not_given"]) == 1
    assert int(r103["five_state_provenance"]) == 21


# ------------------------------------------------------------------------------
# 6. Era Guard, Undefined Kappa, & Residual Diagnostic Edge Cases (P0-11, P0-12, P0-13, P1-16)
# ------------------------------------------------------------------------------

def test_native_mimic_era_guard_degenerate_qc_and_residual_guards():
    # Native MIMIC-IV shifted dates: anchor_year=2150, anchor_year_group="2011 - 2013", admittime=2151 -> calendar [2012, 2014] (pre-2017!)
    coh = pd.DataFrame({
        "hadm_id": [1, 2, 3],
        "admittime": pd.to_datetime(["2151-05-01", "2180-05-01", "2180-05-01"]),
        "anchor_year": [2150, 2180, 2180],
        "anchor_year_group": ["2011 - 2013", "2017 - 2019", "unparseable"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["heparin"], window=(0, 24))
    rec = reconcile_cohort(coh, ev, drugs=["heparin"])

    # Passing native anchor_year_col alone MUST raise ValueError (P0-11!)
    with pytest.raises(ValueError, match="shifted year"):
        audit_exposure(rec, cohort_df=coh, anchor_year_col="anchor_year")

    qc = audit_exposure(
        rec, cohort_df=coh,
        anchor_year_group_col="anchor_year_group", anchor_year_col="anchor_year", admittime_col="admittime",
    )
    # 1 confirmed pre-2017, 1 unknown, 1 confirmed >=2017 -> MUST warn!
    assert "WARNING: 1 confirmed pre-2017" in qc.iloc[0]["era_coverage_warning"]
    assert "1 unknown" in qc.iloc[0]["era_coverage_warning"]
    # Zero exposure -> undefined kappa = NaN, route QC = NA, no_exposure_detected = True (P0-12!)
    assert pd.isna(qc.iloc[0]["cohen_kappa"])
    assert pd.isna(qc.iloc[0]["raw_route_unresolved_pct"])
    assert qc.iloc[0]["route_qc_tier"].startswith("NA")
    assert bool(qc.iloc[0]["no_exposure_detected"]) is True

    # Missing requested covariate raises KeyError (no silent drop — P1-16!)
    coh["y_bin"] = [0, 1, 0]
    with pytest.raises(KeyError, match="missing from cohort_df"):
        audit_exposure(rec, cohort_df=coh, outcome_col="y_bin", covariates=["nonexistent_cov"])

    # Residual diagnostic with NO discordance never prints "OK" (P0-13!)
    rng = np.random.default_rng(7)
    n = 150
    coh_big = pd.DataFrame({
        "hadm_id": np.arange(n),
        "subject_id": np.arange(n),
        "x1": rng.normal(size=n),
        "y_bin": rng.integers(0, 2, size=n),
        "y_bad": rng.integers(1, 3, size=n),  # invalid {1, 2} coding!
    })
    rec_nd = pd.DataFrame({
        "hadm_id": np.arange(n),
        "drug": "heparin",
        "rx_exposed": (np.arange(n) < 50).astype(int),
        "admin_exposed": (np.arange(n) < 50).astype(int),  # 0 discordance!
        "evidence_minus_rx_window_hr": 0.0,
        "primary_route": "iv",
        "primary_route_raw": "iv",
    })
    qc_nd = audit_exposure(rec_nd, cohort_df=coh_big, outcome_col="y_bin", covariates=["x1"], subject_id_col="subject_id")
    assert qc_nd.iloc[0]["residual_diagnostic_status"] == "NOT_APPLICABLE_NO_DISCORDANCE"

    with pytest.raises(ValueError, match="strictly binary"):
        audit_exposure(rec_nd, cohort_df=coh_big, outcome_col="y_bad", covariates=["x1"])


# ------------------------------------------------------------------------------
# 7. CLI Negative Window Syntax & Mechanism Artifact Invariants (P1-11, P0-14, P0-16)
# ------------------------------------------------------------------------------

def test_cli_screen_and_v241_invariants(capsys):
    rc = cli_main(["screen", "--drugs", "heparin,methylprednisolone,clopidogrel", "--top", "10"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "heparin" in out and "clopidogrel" in out

    # Check exact r2 channel partition in v2_41 output (P0-14)
    wf = pd.read_csv(TAB / "table_m1_formulary_drug_workflow_features_708.csv")
    valid = wf["r2_n01_exact"].notna()
    assert (wf.loc[valid, "r2_n01_icu_only"] + wf.loc[valid, "r2_n01_emar_present"] == wf.loc[valid, "r2_n01_exact"]).all()
    assert (wf["desc_r2_icu_only_pct_exact"].dropna() <= 100.0 + 1e-9).all()

    # Check decoupled significance + containment in Module 3 (P0-16: NR3-2 C_strict-C MUST be True AND True!)
    m3 = pd.read_csv(REP / "table_m3_p5_exact_meq_and_authoritative_benchmarks.csv")
    strict_row = m3[m3["study_id"] == "NR3-2 (M4 C_strict-C)"].iloc[0]
    assert bool(strict_row["ci_excludes_0"]) is True
    assert bool(strict_row["within_sym_factor_1_10"]) is True
    assert bool(strict_row["within_exploratory_factor_1_25"]) is True


# ------------------------------------------------------------------------------
# 8. LIVE MIMIC-IV Postgres & NWICU Integration + Warehouse Parity Gates
# ------------------------------------------------------------------------------

@pytest.mark.skipif(not (WH / "mimic4_v2_cohort.parquet").exists(), reason="Local MIMIC-IV warehouse not present")
def test_live_mimic4_postgres_parity_state3_and_clustered_audit():
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    sample = m4[m4["in_high_emar_era"] == 1].head(1000).copy()

    eng = connect_mimic4()
    try:
        ev = eng.extract_events(
            sample,
            drugs=["methylprednisolone", "heparin"],
            window=(-6, 24),
            index_col="admittime",
            route="iv",
        )
    finally:
        eng.close()

    rec = reconcile_cohort(sample, ev, drugs=["methylprednisolone", "heparin"], detailed=True)
    # Verify State 3 (Admin + upstream order, No Rx) is actually recovered!
    assert (rec["five_state_provenance"] == 3).sum() > 0

    # Warehouse parity gate on IV methylprednisolone binary exposure flags!
    mp = rec[rec["drug"] == "methylprednisolone"].set_index("hadm_id").loc[sample["hadm_id"]]
    assert int(mp["rx_exposed"].sum()) == int(sample["methylprednisolone_iv_rx_act24"].sum())
    assert int(mp["admin_exposed"].sum()) == int(sample["methylprednisolone_iv_admin24"].sum())

    qc = audit_exposure(
        rec, cohort_df=sample,
        outcome_col="ev_hyperglu200_72",
        covariates=["age_at_adm", "is_male", "icu_before_24h", "base_glu"],
        subject_id_col="subject_id",
        in_high_emar_era_col="in_high_emar_era",
    )
    assert len(qc) == 2
    assert qc.iloc[0]["era_coverage_warning"].startswith("OK:")


@pytest.mark.skipif(not (NW_DIR / "nw_hosp" / "admissions.csv.gz").exists(), reason="Local NWICU CSVs not present")
def test_live_nwicu_norepinephrine_route_inheritance_and_not_given():
    adm = pd.read_csv(NW_DIR / "nw_hosp" / "admissions.csv.gz", usecols=["hadm_id", "admittime"], nrows=300)
    eng = connect_nwicu(NW_DIR)
    ev = eng.extract_events(adm, drugs=["norepinephrine", "furosemide"], window=(-6, 24))
    rec = reconcile_cohort(adm, ev, drugs=["norepinephrine", "furosemide"], detailed=True)
    qc = audit_exposure(rec)

    # P0-03 regression gate: norepinephrine MUST recover >= 15 administered admissions (previously 0!)
    ne_qc = qc[qc["drug"] == "norepinephrine"].iloc[0]
    assert int(ne_qc["n_admin"]) >= 15
    assert bool(ne_qc["no_exposure_detected"]) is False

    # P0-02 regression gate: furosemide eMAR events inherit route via causal as-of pharmacy_id linkage!
    fur_em = ev[(ev["drug"] == "furosemide") & (ev["channel"] == "emar_admin")]
    assert (fur_em["route_evidence_source"] == "linked_rx_asof_inherited").sum() > 0

    # P0-09 regression gate: explicit NWICU Not Given events retained!
    assert (ev["channel"] == "emar_not_given").sum() > 0


# ------------------------------------------------------------------------------
# 9. Round 2 independent-audit Adversarial Counterexample Regression Suite
# ------------------------------------------------------------------------------

def test_r2_p0_01_post_admin_pharmacy_not_state3_and_rowlevel_entertime():
    coh = pd.DataFrame({
        "hadm_id": [1, 2],
        "admittime": pd.to_datetime(["2180-01-01 00:00", "2180-01-01 00:00"]),
    })
    em = pd.DataFrame({
        "hadm_id": [1, 2],
        "charttime": pd.to_datetime(["2180-01-01 02:00", "2180-01-01 04:00"]),
        "medication": ["Methylprednisolone", "Methylprednisolone"],
        "event_txt": ["Administered", "Administered"],
        "route": ["IV", "IV"],
    })
    # Pt 1: pharmacy starts at 05:00 (AFTER 02:00 admin!) -> MUST be State 4, NOT State 3!
    # Pt 2: pharmacy has starttime=NaT, entertime=03:00 (BEFORE 04:00 admin!) -> row-level coalesce -> State 3!
    ph = pd.DataFrame({
        "hadm_id": [1, 2],
        "starttime": pd.to_datetime(["2180-01-01 05:00", pd.NaT]),
        "entertime": pd.to_datetime([pd.NaT, "2180-01-01 03:00"]),
        "stoptime": pd.to_datetime(["2180-01-01 12:00", "2180-01-01 12:00"]),
        "medication": ["Methylprednisolone", "Methylprednisolone"],
        "route": ["IV", "IV"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), em, pharmacy=ph, db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["methylprednisolone"], window=(0, 24))
    rec = reconcile_cohort(coh, ev, drugs=["methylprednisolone"], detailed=True)
    s5 = dict(zip(rec["hadm_id"], rec["five_state_provenance"]))
    assert s5[1] == 4, f"Post-admin pharmacy order leaked into State 3: got {s5[1]}"
    assert s5[2] == 3, f"Row-level entertime coalesce failed to recover State 3: got {s5[2]}"


def test_r2_p0_02_repeated_pharmacy_id_blocks_future_route_per_event():
    coh = pd.DataFrame({"hadm_id": [10], "admittime": pd.to_datetime(["2195-10-14 00:00"])})
    # Repeated pharmacy_id=5001: PO row at 01:00, IV row at 08:00
    rx = pd.DataFrame({
        "hadm_id": [10, 10],
        "pharmacy_id": [5001, 5001],
        "starttime": pd.to_datetime(["2195-10-14 01:00", "2195-10-14 08:00"]),
        "stoptime": pd.to_datetime(["2195-10-14 20:00", "2195-10-14 20:00"]),
        "drug": ["FUROSEMIDE 40 MG", "FUROSEMIDE 40 MG"],
        "route": ["PO", "Intravenous"],
    })
    # Event 1 at 00:30 (before BOTH rx -> future blocked); Event 2 at 02:00 (after PO only -> enteral, NOT iv!)
    em = pd.DataFrame({
        "hadm_id": [10, 10],
        "pharmacy_id": [5001, 5001],
        "charttime": pd.to_datetime(["2195-10-14 00:30", "2195-10-14 02:00"]),
        "medication": ["FUROSEMIDE 40 MG", "FUROSEMIDE 40 MG"],
        "event_txt": ["Applied", "Applied"],
    })
    eng = Rx2MarEngine.from_dataframes(rx, em, db_type="nwicu")
    ev = eng.extract_events(coh, drugs=["furosemide"], window=(0, 24))
    em_ev = ev[ev["channel"] == "emar_admin"].sort_values("event_time").reset_index(drop=True)
    assert len(em_ev) == 2
    assert em_ev.loc[0, "route_evidence_source"] == "linked_rx_future_blocked"
    assert em_ev.loc[1, "route_evidence_source"] == "linked_rx_asof_inherited"
    assert em_ev.loc[1, "route_raw"] == "enteral"


def test_r2_p0_03_short_segment_prefilter_and_punctuation_symmetry():
    # Tokens whose first segment is < 3 chars MUST safely disable LIKE prefilter (return None)
    assert _build_complete_prefilter_stems({"d5_1/2ns"}) is None
    assert _build_complete_prefilter_stems({"na_phos"}) is None
    assert _build_complete_prefilter_stems({"23_4_sodium_chloride"}) is None
    # Hyphen/slash/underscore punctuation symmetry
    stems = _build_complete_prefilter_stems({"piperacillin-tazobactam"})
    assert stems is not None
    assert "piperacilli" in set(stems)


def test_r2_p0_04_nwicu_formulation_preservation():
    assert clean_nwicu_drug_token("INSULIN GLARGINE 100 UNIT/ML SUBQ PEN") == "insulin_glargine"
    assert clean_nwicu_drug_token("HEPARIN SODIUM 5000 UNIT/ML INJ") == "heparin_sodium"
    assert clean_nwicu_drug_token("DEXAMETHASONE SODIUM PHOS 4 MG/ML IV") in {"dexamethasone_sod_phos", "dexamethasone_sod_phosphate"}
    assert clean_nwicu_drug_token("DEXAMETHASONE SOD PHOSPHATE 4 MG/ML IV") == "dexamethasone_sod_phosphate"
    assert clean_nwicu_drug_token("DEXAMETHASONE SODIUM PHOSPHATE 4 MG/ML INJ SOLN") == "dexamethasone_sod_phosphate"
    assert clean_nwicu_drug_token("HYDROCORTISONE SOD SUCC (PF) 100 MG/2 ML INJ SOLR") == "hydrocortisone_na_succ"
    assert clean_nwicu_drug_token("METHYLPREDNISOLONE SOD SUC(PF) 125 MG/2 ML INJ SOLR") == "methylprednisolone_sodium_succ"
    assert clean_nwicu_drug_token("D5 1/2NS") == "d5_1/2ns"

    coh = pd.DataFrame({"hadm_id": [1], "admittime": pd.to_datetime(["2195-10-14 00:00"])})
    em = pd.DataFrame({
        "hadm_id": [1],
        "charttime": pd.to_datetime(["2195-10-14 03:00"]),
        "medication": ["INSULIN GLARGINE 100 UNIT/ML SUBQ PEN"],
        "event_txt": ["Applied"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), em, db_type="nwicu")
    ev = eng.extract_events(coh, drugs=["insulin_glargine"], window=(0, 24))
    assert len(ev) == 1
    assert ev.iloc[0]["route_raw"] == "sc"
    assert ev.iloc[0]["route_track_used"] == "text_formulation_fallback"
    assert ev.iloc[0]["route_evidence_source"] == "none_observed"


def test_r2_p0_05_stay_id_with_icu_inputevents_no_collision():
    coh = pd.DataFrame({
        "stay_id": [2001, 2002],
        "hadm_id": [50, 50],
        "intime": pd.to_datetime(["2180-01-01 00:00", "2180-01-01 00:00"]),
    })
    icu = pd.DataFrame({
        "hadm_id": [50],
        "stay_id": [2001],  # belongs ONLY to stay 2001!
        "starttime": pd.to_datetime(["2180-01-01 02:00"]),
        "endtime": pd.to_datetime(["2180-01-01 04:00"]),
        "label": ["Heparin Sodium"],
        "amount": [1000.0],
        "amountuom": ["units"],
        "ordercategoryname": ["01-Drips"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), inputevents=icu, db_type="mimic4")
    ev = eng.extract_events(coh, drugs=["heparin"], window=(0, 24), id_col="stay_id", hadm_col="hadm_id", index_col="intime")
    rec = reconcile_cohort(coh, ev, drugs=["heparin"], id_col="stay_id")
    exp_map = dict(zip(rec["stay_id"], rec["admin_exposed"]))
    assert exp_map == {2001: 1, 2002: 0}


def test_r2_p0_11_strict_binary_era_and_early_outcome_validation():
    coh = pd.DataFrame({
        "hadm_id": [1, 2, 3],
        "admittime": pd.to_datetime(["2180-01-01 00:00"] * 3),
        "bad_era": ["Unknown", "1", 2],
        "y_bad": [1, 2, 1],
    })
    rec = pd.DataFrame({
        "hadm_id": [1, 2, 3],
        "drug": "heparin",
        "rx_exposed": [1, 0, 1],
        "admin_exposed": [1, 0, 0],
        "evidence_minus_rx_window_hr": [0.0, np.nan, np.nan],
        "primary_route": ["iv", None, "iv"],
        "primary_route_raw": ["iv", None, "iv"],
    })
    qc = audit_exposure(rec, cohort_df=coh, in_high_emar_era_col="bad_era")
    assert qc.iloc[0]["era_coverage_warning"].startswith("WARNING:")
    assert "3 invalid/unknown" in qc.iloc[0]["era_coverage_warning"]

    # Invalid {1, 2} outcome MUST raise ValueError even when n=3 < 50!
    with pytest.raises(ValueError, match="strictly binary"):
        audit_exposure(rec, cohort_df=coh, outcome_col="y_bad")


def test_r2_p0_13_quasi_separation_reduced_1cell_and_any_event_route_qc():
    rng = np.random.default_rng(42)
    # Construct 120 rows: n00=50, n11=40, n10=15 (ALL y=1 -> 0 non-events -> quasi-separated!), n01=15 (5 events, 10 non-events -> ok!)
    n00, n11, n10, n01 = 50, 40, 15, 15
    n = n00 + n11 + n10 + n01
    rx = np.array([0] * n00 + [1] * n11 + [1] * n10 + [0] * n01)
    ad = np.array([0] * n00 + [1] * n11 + [0] * n10 + [1] * n01)
    y = np.array(
        [1] * 10 + [0] * 40
        + [1] * 12 + [0] * 28
        + [1] * 15               # 0 non-events in FP cell -> quasi-separation!
        + [1] * 5 + [0] * 10     # healthy FN cell!
    )
    coh = pd.DataFrame({"hadm_id": np.arange(n), "subject_id": np.arange(n), "x1": rng.normal(size=n), "y_bin": y})
    rec = pd.DataFrame({
        "hadm_id": np.arange(n),
        "drug": "heparin",
        "rx_exposed": rx,
        "admin_exposed": ad,
        "evidence_minus_rx_window_hr": 0.0,
        "primary_route": "iv",
        "primary_route_raw": "iv",
        "any_unresolved_route": [True] * 20 + [False] * (n - 20),  # 20 exposed/unexposed rows flagged
    })
    # Ensure 20 of the 70 EXPOSED rows (indices 50..69) have any_unresolved_route=True!
    rec["any_unresolved_route"] = False
    rec.loc[50:69, "any_unresolved_route"] = True
    qc = audit_exposure(rec, cohort_df=coh, outcome_col="y_bin", covariates=["x1"], subject_id_col="subject_id")
    r0 = qc.iloc[0]
    assert r0["residual_diagnostic_status"].startswith("ESTIMATED_REDUCED_1CELL_")
    assert pd.isna(r0["aug_cluster_joint_2df_p"])
    assert pd.notna(r0["aug_cluster_reduced_1cell_p"])
    assert r0["any_event_unresolved_pct"] > 20.0
    assert "RED" in r0["route_qc_tier"]

    # Pure quasi-separation in the ONLY discordant cell -> SEPARATION_IN_DISCORDANT_CELL!
    rec_sep = rec[rec["hadm_id"] < (n00 + n11 + n10)].copy()
    coh_sep = coh[coh["hadm_id"] < (n00 + n11 + n10)].copy()
    qc_sep = audit_exposure(rec_sep, cohort_df=coh_sep, outcome_col="y_bin", covariates=["x1"], subject_id_col="subject_id")
    assert qc_sep.iloc[0]["residual_diagnostic_status"] == "SEPARATION_IN_DISCORDANT_CELL"
    assert pd.isna(qc_sep.iloc[0]["aug_cluster_joint_2df_p"])
    assert pd.isna(qc_sep.iloc[0]["aug_cluster_reduced_1cell_p"])

    # Route-filter removal counter preserved even when all events are filtered out!
    coh_s = pd.DataFrame({"hadm_id": [1], "admittime": pd.to_datetime(["2180-01-01 00:00"])})
    em_s = pd.DataFrame({
        "hadm_id": [1], "charttime": pd.to_datetime(["2180-01-01 02:00"]),
        "medication": ["Heparin"], "event_txt": ["Administered"], "route": ["SC"],
    })
    eng = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_s, db_type="mimic4")
    ev_filtered = eng.extract_events(coh_s, drugs=["heparin"], window=(0, 24), route="iv")
    assert ev_filtered.empty
    assert ev_filtered.attrs["n_events_removed_by_route_filter"] == 1


def test_r2_p0_14_p0_15_p0_16_v241_strict_closure_invariants():
    # P0-14: exact 708/708 match between r2_n01_exact and frozen m4_n_adm_01
    wf = pd.read_csv(TAB / "table_m1_formulary_drug_workflow_features_708.csv")
    assert len(wf) == 708
    assert (wf["r2_n01_exact"].fillna(0).astype(int) == wf["m4_n_adm_01"].fillna(0).astype(int)).all()

    # P0-15: exact feasible counterfactual shifts & local slope exported
    coef = pd.read_csv(TAB / "table_m1_formulary_fraclogit_marginal_effects.csv")
    assert {"mean_feasible_shift_pp", "local_slope_per10pp", "ame_definition"} <= set(coef.columns)
    cont_defs = set(coef.loc[~coef["predictor"].str.startswith("dom_"), "ame_definition"])
    assert all(d.startswith("exact_feasible_") for d in cont_defs)

    # P0-16: complete 6-drug LODO + separated 2-df vs reduced 1-cell p-values in M2
    p3b = pd.read_csv(TAB / "table_m2_p3b_residual_heterogeneity_and_absorption.csv")
    assert {"aug_cluster_joint_2df_p", "aug_cluster_reduced_1cell_p"} <= set(p3b.columns)
    assert not (p3b["aug_cluster_joint_2df_p"].notna() & p3b["aug_cluster_reduced_1cell_p"].notna()).any()

    lodo = pd.read_csv(TAB / "table_m2_p3b_leave_one_drug_out_sensitivity.csv")
    expected_drugs = {f"Excl_Drug_{dk}" for dk in p3b["drug_key"].unique()}
    assert len(expected_drugs) == 6
    assert expected_drugs <= set(lodo["subset"])


def test_r2_cli_reconcile_negative_window_and_admittime_col(tmp_path, monkeypatch):
    coh_csv = tmp_path / "coh.csv"
    out_dir = tmp_path / "out"
    pd.DataFrame({
        "stay_id": [101, 102],
        "hadm_id": [1, 2],
        "intime": ["2180-01-01 06:00:00", "2180-01-02 06:00:00"],
        "admittime": ["2180-01-01 00:00:00", "2180-01-02 00:00:00"],
        "anchor_year": [2180, 2180],
        "anchor_year_group": ["2017 - 2019", "2017 - 2019"],
    }).to_csv(coh_csv, index=False)

    rx = pd.DataFrame({
        "hadm_id": [1], "starttime": pd.to_datetime(["2180-01-01 02:00:00"]),
        "stoptime": pd.to_datetime(["2180-01-01 18:00:00"]),
        "drug": ["Heparin"], "route": ["IV"], "drug_type": ["MAIN"],
    })
    em = pd.DataFrame({
        "hadm_id": [1], "charttime": pd.to_datetime(["2180-01-01 03:00:00"]),
        "medication": ["Heparin"], "event_txt": ["Administered"], "route": ["IV"],
    })
    fake_eng = Rx2MarEngine.from_dataframes(rx, em, db_type="mimic4")
    monkeypatch.setattr("rx2mar.cli.connect_mimic4", lambda dsn: fake_eng)

    rc = cli_main([
        "reconcile", "--db", "mimic4",
        "--cohort", str(coh_csv),
        "--drugs", "heparin",
        "--window-start", "-6", "--window-end", "24",
        "--id-col", "stay_id", "--hadm-col", "hadm_id",
        "--index-col", "intime",
        "--anchor-year-group-col", "anchor_year_group",
        "--anchor-year-col", "anchor_year",
        "--admittime-col", "admittime",
        "--out", str(out_dir),
    ])
    assert rc == 0
    qc_out = pd.read_csv(out_dir / "qc_card.csv")
    assert qc_out.iloc[0]["era_coverage_warning"].startswith("OK:")
    assert int(qc_out.iloc[0]["n_concordant"]) == 1


# ------------------------------------------------------------------------------
# 10. Round 3 independent-audit Adversarial Counterexample Regression Suite
# ------------------------------------------------------------------------------

def test_r3_p0_04_nwicu_vs_mimic_dexamethasone_overlapping_parity():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": pd.to_datetime(["2195-10-14 00:00"])})
    em_m4 = pd.DataFrame({
        "hadm_id": [1], "charttime": pd.to_datetime(["2195-10-14 03:00"]),
        "medication": ["DEXAMETHASONE SOD PHOSPHATE 4 MG/ML IV"], "event_txt": ["Administered"],
    })
    em_nw = pd.DataFrame({
        "hadm_id": [1], "charttime": pd.to_datetime(["2195-10-14 03:00"]),
        "medication": ["DEXAMETHASONE SOD PHOSPHATE 4 MG/ML IV"], "event_txt": ["Applied"],
    })
    ev_m4 = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_m4, db_type="mimic4").extract_events(
        coh, drugs=["dexamethasone", "dexamethasone_sod_phosphate"], window=(0, 24), allow_overlapping_queries=True
    )
    ev_nw = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_nw, db_type="nwicu").extract_events(
        coh, drugs=["dexamethasone", "dexamethasone_sod_phosphate"], window=(0, 24), allow_overlapping_queries=True
    )
    assert len(ev_m4) == 2
    assert len(ev_nw) == 2
    assert set(ev_nw["drug"]) == {"dexamethasone", "dexamethasone_sod_phosphate"}


def test_r3_p1_04_pharmacy_routeless_text_fallback():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": pd.to_datetime(["2180-01-01 00:00"])})
    ph = pd.DataFrame({
        "hadm_id": [1], "starttime": pd.to_datetime(["2180-01-01 02:00"]),
        "stoptime": pd.to_datetime(["2180-01-01 12:00"]),
        "medication": ["Ciprofloxacin IV"],
    })
    ev = Rx2MarEngine.from_dataframes(pd.DataFrame(), pd.DataFrame(), pharmacy=ph, db_type="mimic4").extract_events(
        coh, drugs=["ciprofloxacin"], window=(0, 24)
    )
    assert len(ev) == 1
    assert ev.iloc[0]["route_raw"] == "iv"
    assert ev.iloc[0]["route_track_used"] == "text_formulation_fallback"
    assert ev.iloc[0]["route_evidence_source"] == "none_observed"


def test_r3_p0_13_rank_deficient_two_cluster_guard():
    rng = np.random.default_rng(42)
    n00, n11, n10, n01 = 50, 40, 15, 15
    n = n00 + n11 + n10 + n01
    rx = np.array([0] * n00 + [1] * n11 + [1] * n10 + [0] * n01)
    ad = np.array([0] * n00 + [1] * n11 + [0] * n10 + [1] * n01)
    y = np.array(
        [1] * 10 + [0] * 40
        + [1] * 12 + [0] * 28
        + [1] * 6 + [0] * 9
        + [1] * 5 + [0] * 10
    )
    coh = pd.DataFrame({
        "hadm_id": np.arange(n),
        "subject_id": np.arange(n) % 2,  # Only 2 clusters -> contrast covariance rank = 1 < 2!
        "x1": rng.normal(size=n),
        "y_bin": y,
    })
    rec = pd.DataFrame({
        "hadm_id": np.arange(n),
        "drug": "heparin",
        "rx_exposed": rx,
        "admin_exposed": ad,
        "evidence_minus_rx_window_hr": 0.0,
        "primary_route": "iv",
        "primary_route_raw": "iv",
    })
    qc = audit_exposure(rec, cohort_df=coh, outcome_col="y_bin", covariates=["x1"], subject_id_col="subject_id")
    assert qc.iloc[0]["residual_diagnostic_status"] == "RANK_DEFICIENT_OR_INSUFFICIENT_CLUSTERS"
    assert pd.isna(qc.iloc[0]["aug_cluster_joint_2df_p"])
    assert pd.isna(qc.iloc[0]["aug_cluster_reduced_1cell_p"])


def test_r3_p0_02_p0_08_p0_16_sql_and_stratum_invariants():
    src_engine = (ROOT / "src" / "rx2mar" / "engine.py").read_text(encoding="utf-8")
    assert "COUNT(DISTINCT ROW(NULLIF(BTRIM(ed.dose_given), ''), NULLIF(BTRIM(ed.dose_given_unit), '')))" in src_engine
    assert "AND pd.poe_seq = p.poe_seq" in src_engine
    assert "AND COALESCE(ph.entertime, ph.starttime) <= s.event_time" in src_engine

    # Verify NWICU KCl reduced 1-cell stratum fit matches qualifying Admin==1 stratum (p ≈ 0.1407, not 0.0132!)
    p3b = pd.read_csv(TAB / "table_m2_p3b_residual_heterogeneity_and_absorption.csv")
    nw_kcl = p3b[(p3b["database"] == "NWICU") & (p3b["drug_key"] == "potassium_chloride_replacement")].iloc[0]
    assert nw_kcl["aug_cluster_status"] == "ESTIMATED_REDUCED_1CELL_FN_ONLY"
    assert pd.isna(nw_kcl["aug_cluster_joint_2df_p"])
    assert 0.10 < float(nw_kcl["aug_cluster_reduced_1cell_p"]) < 0.20


# ------------------------------------------------------------------------------
# 11. Round 4 independent-audit Adversarial Counterexample Regression Suite
# ------------------------------------------------------------------------------

def test_r4_p0_04_hydrocortisone_dexamethasone_and_insulin_cross_vendor_parity():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": pd.to_datetime(["2195-10-14 00:00"])})

    # 1) Real NWICU Hydrocortisone Sod Succ (PF) matches BOTH parent & hydrocortisone_na_succ on BOTH backends!
    for lbl, qdrugs in [
        ("HYDROCORTISONE SOD SUCC (PF) 100 MG/2 ML INJ SOLR", ["hydrocortisone", "hydrocortisone_na_succ"]),
        ("DEXAMETHASONE SODIUM PHOSPHATE 4 MG/ML INJ SOLN", ["dexamethasone", "dexamethasone_sod_phosphate"]),
    ]:
        em_m4 = pd.DataFrame({
            "hadm_id": [1], "charttime": pd.to_datetime(["2195-10-14 03:00"]),
            "medication": [lbl], "event_txt": ["Administered"],
        })
        em_nw = pd.DataFrame({
            "hadm_id": [1], "charttime": pd.to_datetime(["2195-10-14 03:00"]),
            "medication": [lbl], "event_txt": ["Applied"],
        })
        ev_m4 = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_m4, db_type="mimic4").extract_events(
            coh, drugs=qdrugs, window=(0, 24), allow_overlapping_queries=True
        )
        ev_nw = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_nw, db_type="nwicu").extract_events(
            coh, drugs=qdrugs, window=(0, 24), allow_overlapping_queries=True
        )
        assert len(ev_m4) == 2, f"MIMIC-IV missed {lbl}"
        assert len(ev_nw) == 2, f"NWICU missed {lbl}"
        assert set(ev_m4["drug"]) == set(qdrugs)
        assert set(ev_nw["drug"]) == set(qdrugs)

    # 2) Preserved NWICU insulin analogs (lispro, aspart U-100) link cleanly under parent query 'insulin'
    em_ins = pd.DataFrame({
        "hadm_id": [1, 1],
        "charttime": pd.to_datetime(["2195-10-14 02:00", "2195-10-14 06:00"]),
        "medication": ["INSULIN LISPRO 100 UNITS/ML SUBQ SOLN", "INSULIN ASPART U-100 100 UNIT/ML (3 ML) SUBQ INPN"],
        "event_txt": ["Applied", "Applied"],
    })
    ev_ins = Rx2MarEngine.from_dataframes(pd.DataFrame(), em_ins, db_type="nwicu").extract_events(
        coh, drugs=["insulin"], window=(0, 24)
    )
    assert len(ev_ins) == 2
    assert set(ev_ins["source_clean_tok"]) == {"insulin_lispro", "insulin_aspart"}


def test_r4_p0_13_nonestimable_aliased_covariate_and_shared_helper_parity():
    from rx2mar.engine import run_clustered_residual_diagnostic

    rng = np.random.default_rng(42)
    n00, n11, n10, n01 = 50, 40, 15, 15
    n = n00 + n11 + n10 + n01
    rx = np.array([0] * n00 + [1] * n11 + [1] * n10 + [0] * n01)
    ad = np.array([0] * n00 + [1] * n11 + [0] * n10 + [1] * n01)
    y = np.array(
        [1] * 10 + [0] * 40
        + [1] * 12 + [0] * 28
        + [1] * 6 + [0] * 9
        + [1] * 5 + [0] * 10
    )
    # Exact independent-audit Round 4 counterexample: x2 = rx * ad (non-estimable interaction!)
    coh = pd.DataFrame({
        "hadm_id": np.arange(n),
        "subject_id": np.arange(n),
        "x1": rng.normal(size=n),
        "x2": (rx * ad).astype(float),
        "y_bin": y,
    })
    rec = pd.DataFrame({
        "hadm_id": np.arange(n),
        "drug": "heparin",
        "rx_exposed": rx,
        "admin_exposed": ad,
        "evidence_minus_rx_window_hr": 0.0,
        "primary_route": "iv",
        "primary_route_raw": "iv",
    })
    qc = audit_exposure(rec, cohort_df=coh, outcome_col="y_bin", covariates=["x1", "x2"], subject_id_col="subject_id")
    assert qc.iloc[0]["residual_diagnostic_status"] == "RANK_DEFICIENT_OR_INSUFFICIENT_CLUSTERS"
    assert pd.isna(qc.iloc[0]["aug_cluster_joint_2df_p"])
    assert pd.isna(qc.iloc[0]["aug_cluster_reduced_1cell_p"])

    # Shared helper used by BOTH engine and v2_41 MUST suppress 2-cluster reduced 1-cell models identically!
    res_red2 = run_clustered_residual_diagnostic(
        y[: n00 + n11 + n10],
        rx[: n00 + n11 + n10],
        ad[: n00 + n11 + n10],
        coh["x1"].to_numpy()[: n00 + n11 + n10, None],
        np.arange(n00 + n11 + n10) % 2,
        min_comparator=10,
    )
    assert res_red2["residual_diagnostic_status"] == "RANK_DEFICIENT_OR_INSUFFICIENT_CLUSTERS"
    assert pd.isna(res_red2["aug_cluster_reduced_1cell_p"])
    assert pd.isna(res_red2["aug_cluster_joint_2df_p"])


def test_r5_p0_04_insulin_u100_symmetric_mimic_and_nwicu():
    coh = pd.DataFrame({"hadm_id": [1], "admittime": pd.to_datetime(["2195-10-14 00:00"])})
    labels = [
        "INSULIN ASPART U-100 100 UNIT/ML (3 ML) SUBQ INPN",
        "INSULIN ASPART U-100",
        "INSULIN DETEMIR U-100 100 UNIT/ML (3 ML) SUBQ INPN",
        "INSULIN LISPRO 100 UNITS/ML SUBQ SOLN",
        "INSULIN SYRINGE U-100",  # Device negative control: MUST NOT match!
    ]
    rx = pd.DataFrame({
        "hadm_id": [1] * len(labels),
        "starttime": pd.to_datetime(["2195-10-14 01:00"] * len(labels)),
        "stoptime": pd.to_datetime(["2195-10-14 20:00"] * len(labels)),
        "drug": labels,
        "route": ["SC"] * len(labels),
        "drug_type": ["MAIN"] * len(labels),
    })
    for db_type, ev_txt in [("mimic4", "Administered"), ("nwicu", "Applied")]:
        em = pd.DataFrame({
            "hadm_id": [1] * len(labels),
            "charttime": pd.to_datetime(["2195-10-14 03:00"] * len(labels)),
            "medication": labels,
            "event_txt": [ev_txt] * len(labels),
        })
        ev = Rx2MarEngine.from_dataframes(rx, em, db_type=db_type).extract_events(
            coh, drugs=["insulin"], window=(0, 24)
        )
        # 4 real insulin formulations x 2 channels (rx + emar) = 8 events; syringe excluded!
        assert len(ev) == 8, f"{db_type} got {len(ev)} events: {ev[['channel','raw_label','source_clean_tok']]}"
        assert set(ev["source_clean_tok"]) == {"insulin_aspart", "insulin_detemir", "insulin_lispro"}
        assert not ev["raw_label"].str.contains("syringe").any()

        # Overlapping parent + formulation query parity on BOTH backends!
        ev_ov = Rx2MarEngine.from_dataframes(rx.iloc[:1], em.iloc[:1], db_type=db_type).extract_events(
            coh, drugs=["insulin", "insulin_aspart"], window=(0, 24), allow_overlapping_queries=True
        )
        assert len(ev_ov) == 4  # 2 channels x 2 overlapping queries
        assert set(ev_ov["drug"]) == {"insulin", "insulin_aspart"}
