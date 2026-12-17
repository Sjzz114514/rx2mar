"""
rx2mar v2.0 RECORD-PE Exposure Misclassification Audit, Decoupled 4-Rate Profiles,
Patient-Clustered Uncertainty, and Ascertainment Diagnostics.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy import stats


def _wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> Tuple[float, float]:
    if n <= 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def clustered_proportion_ci(
    num_flags: np.ndarray | pd.Series,
    den_flags: np.ndarray | pd.Series,
    subject_ids: np.ndarray | pd.Series,
    n_boot: int = 500,
    seed: int = 42,
) -> Tuple[float, float, float]:
    """
    Compute patient-clustered proportion estimate and 95% percentile bootstrap CI,
    accounting for repeated admissions within `subject_id`.
    """
    num = np.asarray(num_flags, dtype=float)
    den = np.asarray(den_flags, dtype=float)
    sids_s = pd.Series(subject_ids).reset_index(drop=True)
    if not (len(num) == len(den) == len(sids_s)):
        raise ValueError("num_flags, den_flags, and subject_ids must have identical length.")
    valid_mask = np.isfinite(num) & np.isfinite(den) & sids_s.notna().to_numpy()
    num = num[valid_mask]
    den = den[valid_mask]
    sids = sids_s.loc[valid_mask].to_numpy()
    tot_den = den.sum()
    if tot_den <= 0:
        return (np.nan, np.nan, np.nan)
    pt = float(num.sum() / tot_den)

    # Aggregate sums by unique patient for fast vectorized cluster bootstrap
    df_c = pd.DataFrame({"sid": sids, "num": num, "den": den})
    grp = df_c.groupby("sid", sort=False)[["num", "den"]].sum()
    grp = grp[grp["den"] > 0]
    m = len(grp)
    if m < 2:
        return (pt, np.nan, np.nan)
    g_num = grp["num"].to_numpy()
    g_den = grp["den"].to_numpy()

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    b_den = g_den[idx].sum(axis=1)
    b_num = g_num[idx].sum(axis=1)
    valid = b_den > 0
    if valid.sum() < 20:
        return (pt, np.nan, np.nan)
    props = b_num[valid] / b_den[valid]
    return (pt, float(np.percentile(props, 2.5)), float(np.percentile(props, 97.5)))


def four_conditional_rates(
    has_rx: np.ndarray | pd.Series,
    has_admin: np.ndarray | pd.Series,
    has_upstream_order: np.ndarray | pd.Series,
    has_emar_given: np.ndarray | pd.Series,
    has_icu_input: np.ndarray | pd.Series,
    subject_ids: Optional[np.ndarray | pd.Series] = None,
    n_boot: int = 400,
    seed: int = 42,
) -> Dict[str, float]:
    """
    Compute the 4 decoupled continuous drug-level discordance dimensions:
      r1 = P(Admin=0 | Rx=1)                         [Ordered, not documented administered]
      r2 = P(Rx=0    | Admin=1)                      [Documented administered without in-window Rx]
      r3 = P(Order=1 | Rx=0, Admin=1)                [Upstream POE/Pharm order present when Rx missing]
      r4 = P(eMAR=0  | ICU_input=1)                  [ICU infusion source incompleteness, decoupled from ICU share!]
    Uses patient-clustered bootstrap 95% CIs whenever `subject_ids` is provided.
    """
    from .episodes import _to_strict_bool
    rx = _to_strict_bool(has_rx, "has_rx")
    ad = _to_strict_bool(has_admin, "has_admin")
    up = _to_strict_bool(has_upstream_order, "has_upstream_order")
    em = _to_strict_bool(has_emar_given, "has_emar_given")
    icu = _to_strict_bool(has_icu_input, "has_icu_input")

    specs = {
        "r1_rx_not_given": (rx & (~ad), rx),
        "r2_admin_missing_rx": ((~rx) & ad, ad),
        "r3_missing_rx_has_order": ((~rx) & ad & up, (~rx) & ad),
        "r4_emar_absent_given_icu": ((~em) & icu, icu),
        "icu_share_of_admin": (ad & icu, ad),
    }
    out: Dict[str, float] = {}
    for k, (num, den) in specs.items():
        n_d = int(den.sum())
        n_n = int(num.sum())
        out[f"{k}_n_num"] = n_n
        out[f"{k}_n_den"] = n_d
        if subject_ids is not None and n_d > 0:
            pt, lo, hi = clustered_proportion_ci(num, den, subject_ids, n_boot=n_boot, seed=seed)
            out[k] = pt
            out[f"{k}_ci_lo"] = lo
            out[f"{k}_ci_hi"] = hi
        else:
            out[k] = n_n / n_d if n_d > 0 else np.nan
            lo, hi = _wilson_ci(n_n, n_d)
            out[f"{k}_ci_lo"] = lo
            out[f"{k}_ci_hi"] = hi
    return out


def exposure_confusion_metrics(
    y_true: np.ndarray | pd.Series,
    y_proxy: np.ndarray | pd.Series,
    subject_ids: Optional[np.ndarray | pd.Series] = None,
    n_boot: int = 300,
    seed: int = 42,
) -> Dict[str, float]:
    """Compute binary RECORD-PE exposure misclassification metrics (with optional patient-clustered CIs)."""
    from .episodes import _to_strict_bool
    t = _to_strict_bool(y_true, "y_true").astype(int)
    p = _to_strict_bool(y_proxy, "y_proxy").astype(int)
    n = len(t)
    tp = int(np.sum((t == 1) & (p == 1)))
    fp = int(np.sum((t == 0) & (p == 1)))
    fn = int(np.sum((t == 1) & (p == 0)))
    tn = int(np.sum((t == 0) & (p == 0)))

    se = tp / (tp + fn) if (tp + fn) > 0 else np.nan
    sp = tn / (tn + fp) if (tn + fp) > 0 else np.nan
    ppv = tp / (tp + fp) if (tp + fp) > 0 else np.nan
    npv = tn / (tn + fn) if (tn + fn) > 0 else np.nan

    order_not_given = fp / (tp + fp) if (tp + fp) > 0 else np.nan
    unordered_admin = fn / (tp + fn) if (tp + fn) > 0 else np.nan

    po = (tp + tn) / n if n > 0 else np.nan
    pe = (((tp + fp) * (tp + fn)) + ((fn + tn) * (fp + tn))) / (n * n) if n > 0 else np.nan
    kappa = (po - pe) / (1.0 - pe) if (n > 0 and (1.0 - pe) > 0) else np.nan

    if subject_ids is not None:
        _, se_lo, se_hi = clustered_proportion_ci((t == 1) & (p == 1), t == 1, subject_ids, n_boot=n_boot, seed=seed)
        _, sp_lo, sp_hi = clustered_proportion_ci((t == 0) & (p == 0), t == 0, subject_ids, n_boot=n_boot, seed=seed + 1)
        _, ppv_lo, ppv_hi = clustered_proportion_ci((t == 1) & (p == 1), p == 1, subject_ids, n_boot=n_boot, seed=seed + 2)
        _, npv_lo, npv_hi = clustered_proportion_ci((t == 0) & (p == 0), p == 0, subject_ids, n_boot=n_boot, seed=seed + 3)
    else:
        se_lo, se_hi = _wilson_ci(tp, tp + fn)
        sp_lo, sp_hi = _wilson_ci(tn, tn + fp)
        ppv_lo, ppv_hi = _wilson_ci(tp, tp + fp)
        npv_lo, npv_hi = _wilson_ci(tn, tn + fn)

    return {
        "n": n,
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "tn": tn,
        "n_true": tp + fn,
        "n_proxy": tp + fp,
        "prev_true": (tp + fn) / n if n > 0 else np.nan,
        "prev_proxy": (tp + fp) / n if n > 0 else np.nan,
        "sensitivity": se,
        "sensitivity_lo": se_lo,
        "sensitivity_hi": se_hi,
        "specificity": sp,
        "specificity_lo": sp_lo,
        "specificity_hi": sp_hi,
        "ppv": ppv,
        "ppv_lo": ppv_lo,
        "ppv_hi": ppv_hi,
        "npv": npv,
        "npv_lo": npv_lo,
        "npv_hi": npv_hi,
        "order_not_given_rate": order_not_given,
        "unordered_admin_rate": unordered_admin,
        "cohen_kappa": kappa,
    }


def differential_misclassification_test(
    y_true: np.ndarray | pd.Series,
    y_proxy: np.ndarray | pd.Series,
    outcome: np.ndarray | pd.Series,
) -> Dict[str, float]:
    """Test H0: Se(Y=1)==Se(Y=0) and Sp(Y=1)==Sp(Y=0) via Fisher/chi-square tests."""
    from .episodes import _to_strict_bool
    t = _to_strict_bool(y_true, "y_true").astype(int)
    p = _to_strict_bool(y_proxy, "y_proxy").astype(int)
    y = np.asarray(outcome, dtype=int)

    m1 = exposure_confusion_metrics(t[y == 1], p[y == 1])
    m0 = exposure_confusion_metrics(t[y == 0], p[y == 0])

    se_tab = np.array([[m1["tp"], m1["fn"]], [m0["tp"], m0["fn"]]])
    if np.all(se_tab.sum(axis=1) > 0) and np.all(se_tab.sum(axis=0) > 0):
        _, p_se = stats.fisher_exact(se_tab) if se_tab.min() < 10 else stats.chi2_contingency(se_tab)[:2]
    else:
        p_se = np.nan

    sp_tab = np.array([[m1["tn"], m1["fp"]], [m0["tn"], m0["fp"]]])
    if np.all(sp_tab.sum(axis=1) > 0) and np.all(sp_tab.sum(axis=0) > 0):
        _, p_sp = stats.fisher_exact(sp_tab) if sp_tab.min() < 10 else stats.chi2_contingency(sp_tab)[:2]
    else:
        p_sp = np.nan

    return {
        "n_cases": int(np.sum(y == 1)),
        "n_controls": int(np.sum(y == 0)),
        "se_cases": m1["sensitivity"],
        "se_controls": m0["sensitivity"],
        "delta_se": m1["sensitivity"] - m0["sensitivity"],
        "p_diff_se": float(p_se) if not np.isnan(p_se) else np.nan,
        "sp_cases": m1["specificity"],
        "sp_controls": m0["specificity"],
        "delta_sp": m1["specificity"] - m0["specificity"],
        "p_diff_sp": float(p_sp) if not np.isnan(p_sp) else np.nan,
        "ppv_cases": m1["ppv"],
        "ppv_controls": m0["ppv"],
        "npv_cases": m1["npv"],
        "npv_controls": m0["npv"],
        "is_differential_005": bool(
            (not np.isnan(p_se) and p_se < 0.05) or (not np.isnan(p_sp) and p_sp < 0.05)
        ),
    }


def ascertainment_diagnostics(
    df: pd.DataFrame,
    rx_col: str,
    admin_col: str,
    subject_col: str,
    has_base_col: str,
    has_post_col: str,
    n_post_tests_col: Optional[str],
    fu_days_col: str,
    outcome_col: str,
    competing_death_col: str,
    competing_disch_col: str,
) -> pd.DataFrame:
    """
    Mandatory 4-cell ascertainment & competing-event audit across (Rx, Admin) in {(1,1),(1,0),(0,1),(0,0)}.
    """
    rows: List[Dict[str, float]] = []
    for (r_val, a_val) in [(1, 1), (1, 0), (0, 1), (0, 0)]:
        sub = df[(df[rx_col] == r_val) & (df[admin_col] == a_val)]
        n_adm = len(sub)
        n_pat = int(sub[subject_col].nunique()) if n_adm else 0
        tested = sub[sub[has_post_col] == 1] if n_adm else sub
        row = {
            "cell": f"Rx{r_val}_Adm{a_val}",
            "n_admissions": n_adm,
            "n_patients": n_pat,
            "pct_valid_baseline": float(100.0 * sub[has_base_col].mean()) if n_adm else np.nan,
            "pct_followup_tested": float(100.0 * sub[has_post_col].mean()) if n_adm else np.nan,
            "tests_per_patient_day": (
                (float(sub[n_post_tests_col].sum() / sub[fu_days_col].sum()) if float(sub[fu_days_col].sum()) > 0 else np.nan)
                if (n_adm and n_post_tests_col and n_post_tests_col in sub.columns)
                else np.nan
            ),
            "pct_competing_death": float(100.0 * sub[competing_death_col].mean()) if n_adm else np.nan,
            "pct_competing_discharge": float(100.0 * sub[competing_disch_col].mean()) if n_adm else np.nan,
            "pct_event_overall": float(100.0 * sub[outcome_col].mean()) if n_adm else np.nan,
            "pct_event_among_tested": float(100.0 * tested[outcome_col].mean()) if len(tested) else np.nan,
        }
        rows.append(row)
    return pd.DataFrame(rows)


def classify_route_qc_tier(missing_or_unspec_pct: float) -> Dict[str, str]:
    """
    Authoritative 3-tier traffic-light QC warning threshold for route missingness / unspecifiedness,
    grounded in Schafer (1999, Stat Methods Med Res: <5% inconsequential), Bennett (2001, Aust N Z J
    Public Health: >10% bias concern), and Schulz & Grimes (2002, Lancet: "5-and-20" validity rule).
    """
    if pd.isna(missing_or_unspec_pct):
        return {"tier": "NA", "label": "Not evaluated", "action": "Not present in database"}
    pct = float(missing_or_unspec_pct)
    if pct < 5.0:
        return {
            "tier": "GREEN",
            "label": "Low (<5%)",
            "action": "Inconsequential route missingness (Schafer 1999; Schulz & Grimes 2002)",
        }
    if pct < 20.0:
        return {
            "tier": "AMBER",
            "label": "Moderate (5–<20%)",
            "action": "Document explicitly & run sensitivity check (Bennett 2001 >10%; Schulz & Grimes 5–20% grey zone)",
        }
    return {
        "tier": "RED",
        "label": "High (>=20%)",
        "action": "Severe structural route missingness — do NOT silently impute (Schulz & Grimes Lancet 2002 >=20% rule)",
    }
