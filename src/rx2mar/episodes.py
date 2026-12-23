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


def _to_strict_bool(values: np.ndarray | pd.Series, name: str = "flag") -> np.ndarray:
    """Convert 1-D binary flag array strictly to bool, rejecting strings ('0'/'False'), NaNs, multi-D arrays, and non-binary floats."""
    raw_arr = np.asarray(values)
    if raw_arr.ndim != 1:
        raise ValueError(f"Binary indicator '{name}' must be 1-dimensional; got shape {raw_arr.shape}.")
    s = pd.Series(raw_arr)
    if s.isna().any():
        raise ValueError(f"Binary indicator '{name}' contains missing/NaN values.")
    if pd.api.types.is_bool_dtype(s):
        return s.to_numpy(dtype=bool, copy=True)
    if pd.api.types.is_numeric_dtype(s):
        arr = s.to_numpy(dtype=float, copy=False)
        if not np.all(np.isin(arr, [0.0, 1.0])):
            bad = arr[~np.isin(arr, [0.0, 1.0])][:5].tolist()
            raise ValueError(f"Binary indicator '{name}' must contain only {{0, 1}}; got {bad}.")
        return arr == 1.0
    out = np.empty(len(s), dtype=bool)
    for i, v in enumerate(s.tolist()):
        if isinstance(v, (bool, np.bool_)):
            out[i] = bool(v)
        elif isinstance(v, (int, np.integer)) and int(v) in (0, 1):
            out[i] = int(v) == 1
        elif isinstance(v, (float, np.floating)) and np.isfinite(v) and float(v) in (0.0, 1.0):
            out[i] = float(v) == 1.0
        else:
            raise ValueError(
                f"Binary indicator '{name}' received non-binary value {v!r} ({type(v).__name__}); "
                f"expected strictly bool or {{0, 1}}."
            )
    return out


def _validate_aligned_series(*named_raw: Tuple[str, object], **kw_raw: object) -> None:
    """Reject misaligned pandas Series/DataFrame indexes instead of silently ignoring index alignment (closes P1-15)."""
    items = list(named_raw) + list(kw_raw.items())
    pd_items = [(name, obj) for name, obj in items if isinstance(obj, (pd.Series, pd.DataFrame))]
    if len(pd_items) < 2:
        return
    name0, obj0 = pd_items[0]
    idx0 = obj0.index
    for name_k, obj_k in pd_items[1:]:
        if not idx0.equals(obj_k.index):
            raise ValueError(
                f"Misaligned pandas indexes between '{name0}' and '{name_k}'; "
                f"align objects or call reset_index(drop=True) before passing."
            )


def _validate_equal_length(*named_arrays: Tuple[str, np.ndarray], **kw_arrays: np.ndarray) -> int:
    """Ensure all 1-D arrays have identical length (prevents silent NumPy broadcasting — closes P1-15)."""
    lengths = {name: len(arr) for name, arr in named_arrays}
    for name, arr in kw_arrays.items():
        lengths[name] = len(arr)
    uniq = set(lengths.values())
    if len(uniq) > 1:
        raise ValueError(f"All input arrays must have identical length; got {lengths}.")
    return next(iter(uniq)) if uniq else 0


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
    _validate_aligned_series(
        has_rx=has_rx,
        has_admin=has_admin,
        has_upstream_order=has_upstream_order,
        has_explicit_not_given=has_explicit_not_given,
        has_pyxis=has_pyxis,
    )
    rx = _to_strict_bool(has_rx, "has_rx")
    ad = _to_strict_bool(has_admin, "has_admin")
    ord_up = _to_strict_bool(has_upstream_order, "has_upstream_order")
    ng = _to_strict_bool(has_explicit_not_given, "has_explicit_not_given")
    pyx = np.zeros_like(rx, dtype=bool) if has_pyxis is None else _to_strict_bool(has_pyxis, "has_pyxis")
    if not (len(rx) == len(ad) == len(ord_up) == len(ng) == len(pyx)):
        raise ValueError("All inputs to classify_five_states must have identical length.")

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
    _validate_aligned_series(
        rx_new_start=rx_new_start,
        rx_active=rx_active,
        icu_inputevents=icu_inputevents,
        emar_any_raw=emar_any_raw,
        emar_clean_given=emar_clean_given,
    )
    r_new = _to_strict_bool(rx_new_start, "rx_new_start").astype(int)
    r_act = _to_strict_bool(rx_active, "rx_active").astype(int)
    icu = _to_strict_bool(icu_inputevents, "icu_inputevents").astype(int)
    em_raw = _to_strict_bool(emar_any_raw, "emar_any_raw").astype(int)
    em_cln = _to_strict_bool(emar_clean_given, "emar_clean_given").astype(int)
    _validate_equal_length(
        ("rx_new_start", r_new),
        ("rx_active", r_act),
        ("icu_inputevents", icu),
        ("emar_any_raw", em_raw),
        ("emar_clean_given", em_cln),
    )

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
