"""
rx2mar v2.0 Episode-Level Provenance Engine, 5-State Objective Classifier,
and 5-Paradigm Extraction Benchmark.

Fixes critical audit findings:
1. Separates Active Prescription Intervals (`starttime < W_hi AND (stoptime IS NULL OR stoptime >= W_lo)`)
   from Newly Started Prescriptions (`W_lo <= starttime < W_hi`) — eliminating false `01` labels
   from pre-window orders that remained active in the window!
2. Preserves an explicit State 0 (unexposed population) and strictly objective State 1-5 labels.
3. Implements all 5 real-world EHR extraction paradigms side-by-side on the exact same cohort:
   - P1: `rx_new_start` (prescriptions.starttime in window — standard clinical SQL / OHDSI)
   - P2: `rx_plus_icu_input` (active prescriptions + icu.inputevents — PyHealth / ricu / YAIB / Nat Comms)
   - P3: `raw_emar_uncleaned` (any eMAR row regardless of event_txt — naive `SELECT * FROM emar`)
   - P4: `cleaned_emar_only` (filtered eMAR given only, omitting ICU inputevents & route repair)
   - P5: `rx2mar_reconciled` (cleaned eMAR + ICU inputevents + episode-resolved route & active order)
"""
from __future__ import annotations

from typing import Dict, Optional, Tuple
import numpy as np
import pandas as pd


STATE_LABELS = {
    0: "State 0: Unexposed (no Rx or Admin evidence)",
    1: "State 1: Rx & Admin co-observed",
    21: "State 2a: Rx with explicit non-administration doc",
    22: "State 2b: Rx without administration doc",
    3: "State 3: Admin without in-window Rx, upstream order present",
    4: "State 4: Admin without identified in-window order",
    51: "State 5a: Pyxis dispensing only (sensitivity tier)",
    52: "State 5b: Upstream POE/Pharmacy order only",
}


def compute_active_order_flag(
    df_orders: pd.DataFrame,
    start_col: str,
    stop_col: str,
    window_lo: float = -6.0,
    window_hi: float = 24.0,
    max_open_order_hours: float = 168.0,
    exclude_inverted_cancelled: bool = True,
) -> Tuple[pd.Series, pd.Series]:
    """
    Distinguish:
      - `is_new_start`: valid non-cancelled order started strictly inside [window_lo, window_hi)
      - `is_active_in_window`: valid non-cancelled order interval overlaps [window_lo, window_hi)
        (handles NULL stoptime conservatively by capping open duration at `max_open_order_hours`).
    v2.1.0 Order-Lifecycle Guard:
      When `exclude_inverted_cancelled=True` (default), orders with `stoptime < starttime`
      (pre-discontinued / cancelled orders before scheduled start — 4.0% of MIMIC-IV prescriptions!)
      are explicitly excluded rather than extended to `max_open_order_hours`.
    """
    st = pd.to_numeric(df_orders[start_col], errors="coerce")
    sp = pd.to_numeric(df_orders[stop_col], errors="coerce")
    is_inverted = st.notna() & sp.notna() & (sp < st)
    valid = st.notna() & (~is_inverted if exclude_inverted_cancelled else True)
    eff_stop = sp.where(sp.notna() & (sp >= st), st + max_open_order_hours)

    is_new = valid & (st >= window_lo) & (st < window_hi)
    is_active = valid & (st < window_hi) & (eff_stop >= window_lo)
    return is_new, is_active


def classify_five_states(
    has_rx: np.ndarray | pd.Series,
    has_admin: np.ndarray | pd.Series,
    has_upstream_order: np.ndarray | pd.Series,
    has_explicit_not_given: np.ndarray | pd.Series,
    has_pyxis: Optional[np.ndarray | pd.Series] = None,
) -> np.ndarray:
    """
    Assign every admission-drug observation to a mutually exclusive objective state code:
      0  = Unexposed
      1  = State 1  (Rx=1 & Admin=1)
      21 = State 2a (Rx=1 & Admin=0 & explicit Not Given/Hold/Sliding Scale)
      22 = State 2b (Rx=1 & Admin=0 & no explicit non-admin scan)
      3  = State 3  (Rx=0 & Admin=1 & upstream POE/Pharmacy order present)
      4  = State 4  (Rx=0 & Admin=1 & no upstream order identified)
      51 = State 5a (Rx=0 & Admin=0 & Pyxis dispensing only)
      52 = State 5b (Rx=0 & Admin=0 & upstream POE/Pharmacy order only)
    """
    rx = np.asarray(has_rx, dtype=bool)
    ad = np.asarray(has_admin, dtype=bool)
    ord_up = np.asarray(has_upstream_order, dtype=bool)
    ng = np.asarray(has_explicit_not_given, dtype=bool)
    pyx = np.zeros_like(rx, dtype=bool) if has_pyxis is None else np.asarray(has_pyxis, dtype=bool)

    state = np.zeros(len(rx), dtype=int)
    state[rx & ad] = 1
    state[rx & (~ad) & ng] = 21
    state[rx & (~ad) & (~ng)] = 22
    state[(~rx) & ad & ord_up] = 3
    state[(~rx) & ad & (~ord_up)] = 4
    state[(~rx) & (~ad) & pyx] = 51
    state[(~rx) & (~ad) & (~pyx) & ord_up] = 52
    return state


def build_five_extraction_paradigms(
    rx_new_start: np.ndarray | pd.Series,
    rx_active: np.ndarray | pd.Series,
    icu_inputevents: np.ndarray | pd.Series,
    emar_any_raw: np.ndarray | pd.Series,
    emar_clean_given: np.ndarray | pd.Series,
) -> pd.DataFrame:
    """
    Construct the 5 head-to-head EHR medication extraction paradigms on an identical cohort:
      P1_rx_new_start:     Prescriptions newly started in window (classic SQL / OHDSI)
      P2_rx_plus_icu:      Active prescriptions OR ICU inputevents (PyHealth / ricu / YAIB / Nat Comms)
      P3_raw_emar_unclean: Any eMAR row without event_txt filtering (naive `SELECT * FROM emar`)
      P4_clean_emar_only:  Filtered eMAR given only (omitting ICU inputevents bypass)
      P5_rx2mar_reconciled:Cleaned eMAR given OR ICU inputevents (rx2mar v2.0 documented admin A*)
    """
    r_new = np.asarray(rx_new_start, dtype=int)
    r_act = np.asarray(rx_active, dtype=int)
    icu = np.asarray(icu_inputevents, dtype=int)
    em_raw = np.asarray(emar_any_raw, dtype=int)
    em_cln = np.asarray(emar_clean_given, dtype=int)

    return pd.DataFrame({
        "P1_rx_new_start": r_new,
        "P2_rx_plus_icu": np.maximum(r_act, icu),
        "P3_raw_emar_unclean": em_raw,
        "P4_clean_emar_only": em_cln,
        "P5_rx2mar_reconciled": np.maximum(em_cln, icu),
    })


def summarize_five_states(states: np.ndarray) -> Dict[str, int]:
    vals, cnts = np.unique(states, return_counts=True)
    d = {int(v): int(c) for v, c in zip(vals, cnts)}
    return {
        "st0_unexposed": d.get(0, 0),
        "st1_co_observed": d.get(1, 0),
        "st2a_rx_explicit_ng": d.get(21, 0),
        "st2b_rx_no_admin_doc": d.get(22, 0),
        "st3_admin_upstream_order": d.get(3, 0),
        "st4_admin_no_order": d.get(4, 0),
        "st5a_pyxis_only": d.get(51, 0),
        "st5b_upstream_order_only": d.get(52, 0),
    }
