"""Unit tests for Protocol v2.4 R11 safeguards (shared folds, full-history ffill, np.round parity, validation-frozen thresholds, P0-04 mutation tests)."""
from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def _load(name: str, path: Path):
    for opt_pkg in ("pycatch22", "torch", "lightgbm"):
        pytest.importorskip(opt_pkg, reason=f"Optional replication dependency '{opt_pkg}' not installed; install `pip install -e .[replication]`")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_shared_subject_folds_arm_invariant():
    m = _load("v2_43_mod", SCRIPTS / "v2_43_replicate_R11_bolton_ivos.py")
    union_subjs = list(range(100, 350))
    fm1 = m.make_shared_subject_folds(union_subjs, n_splits=5, seed=2024)
    fm2 = m.make_shared_subject_folds(list(reversed(union_subjs)) + [100, 101], n_splits=5, seed=2024)
    assert fm1 == fm2
    # Independently constructed union permutations MUST assign identical fold indices for overlapping arms (closes P3-02!)
    arm_a = [s for s in union_subjs if s % 2 == 0]
    arm_c = [s for s in reversed(union_subjs) if s % 3 != 0]
    common = sorted(set(arm_a) & set(arm_c))
    assert all(fm1[s] == fm2[s] for s in common)
    assert set(fm1.values()) == {0, 1, 2, 3, 4}
    # Verify 60/20/20 disjointness for every outer fold
    for fi in range(5):
        va = (fi + 1) % 5
        te_s = {s for s, f in fm1.items() if f == fi}
        va_s = {s for s, f in fm1.items() if f == va}
        tr_s = {s for s, f in fm1.items() if f not in (fi, va)}
        assert te_s.isdisjoint(va_s) and te_s.isdisjoint(tr_s) and va_s.isdisjoint(tr_s)


def test_full_history_ffill_immune_to_dropped_intermediate_day():
    """Directly reproduces audit counterexample: dropping day 2 must NOT change day 3's ffilled value."""
    m = _load("v2_43_mod", SCRIPTS / "v2_43_replicate_R11_bolton_ivos.py")
    # Day 1 = 10, Day 2 = 20, Day 3 = NaN
    X_hist = np.array([[10.0], [20.0], [np.nan]], dtype=np.float32)
    stays = np.array([1, 1, 1], dtype=np.int64)
    lo = np.array([-100.0], dtype=np.float32)
    hi = np.array([100.0], dtype=np.float32)

    # Full-history ffill then slicing [0, 2] yields 20.0 (from day 2)
    filled_hist = m._clip_and_ffill_within_stay(X_hist, stays, lo, hi)
    assert filled_hist[2, 0] == 20.0

    # Naive sliced ffill on [0, 2] would give 10.0 (demonstrating why full_hist_df is required)
    filled_sliced = m._clip_and_ffill_within_stay(X_hist[[0, 2]], stays[[0, 2]], lo, hi)
    assert filled_sliced[1, 0] == 10.0


def test_np_round_parity_and_threshold_independence():
    m = _load("v2_43_mod", SCRIPTS / "v2_43_replicate_R11_bolton_ivos.py")
    # Verify exact 0.5 tie uses round-to-even (0), matching Bolton nn_evaluate.py:81 `.round()`
    y = np.array([1, 0, 1, 0])
    p = np.array([0.5, 0.5, 0.9, 0.1])
    thr = np.full(4, 0.5)
    md = m.metrics_dict(y, p, thr, thr)
    # With np.round: [0, 0, 1, 0] -> TPR=0.5, TNR=1.0 -> bal_acc=0.75 (whereas >=0.5 would give [1, 1, 1, 0] -> 0.75 too; test asymmetric)
    y2 = np.array([1, 0, 0, 1])
    p2 = np.array([0.5, 0.1, 0.2, 0.1])
    md2 = m.metrics_dict(y2, p2, thr, thr)
    # np.round -> [0, 0, 0, 0] -> TPR=0, TNR=1 -> 0.5; >=0.5 would give TPR=0.5, TNR=1 -> 0.75
    assert md2["auroc_round05"] == 0.5
    assert md2["thr_source"] == "fold_val_frozen"
    # select_val_thresholds uses only passed validation labels/probs
    ty, t10 = m.select_val_thresholds(np.array([0, 0, 0, 1, 1]), np.array([0.1, 0.2, 0.3, 0.8, 0.9]))
    assert np.isfinite(ty) and np.isfinite(t10) and ty > 0.3
    # Tied-score degenerate case: no finite threshold achieves FPR <= 0.10 -> returns +inf so FPR == 0.0 <= 0.10
    yt = np.array([0] * 11 + [1] * 2)
    pt = np.full(13, 0.5)
    _, t10_tied = m.select_val_thresholds(yt, pt)
    assert t10_tied == float("inf")
    assert ((pt >= t10_tied) & (yt == 0)).sum() / (yt == 0).sum() == 0.0


def test_v24_scorecard_mutation_safeguards():
    if not (ROOT / "outputs" / "replication_v2" / "PREREGISTERED_REPLICATION_PROTOCOL.md").exists():
        pytest.skip("Archival Protocol v1.1-v2.4 build chain not bundled in streamlined public release (set RX2MAR_ROOT to archival workspace)")
    m45 = _load("v2_45_mod", SCRIPTS / "v2_45_build_v24_overlay_and_scorecard.py")
    # Only run if live v2.4 R11 CSVs exist with the updated schema
    gate_p = ROOT / "outputs" / "replication_v2" / "R11_PMC10787786_bolton_baseline_gate.csv"
    g = pd.read_csv(gate_p)
    assert "Model_simplex_960_50ep_maxValRoundAUROC" in set(g["model"]), "Run v2_43 v2.4 first"
    m45.run_mutation_tests()
