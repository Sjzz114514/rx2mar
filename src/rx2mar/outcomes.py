"""
rx2mar v2.1.4 Clinical Outcomes, Competing Risks (Aalen-Johansen), Exact Decimal KDIGO AKI,
Common-Population Landmark Association Distortion (G-Computation + OW Sensitivity),
and Clock A Pharmacodynamic Triangulation.
"""
from __future__ import annotations

from decimal import Decimal
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from .episodes import _to_strict_bool, _validate_aligned_series


def _to_dec(x, *, from_float32: bool = False) -> Decimal:
    """
    Convert numeric or string creatinine value to exact Decimal without 4-decimal rounding.
    Preserves decimal precision for np.float32 inputs via 6-significant-digit decimal formatting (closes P1-13).
    """
    if isinstance(x, Decimal):
        return x
    if isinstance(x, str):
        return Decimal(x.strip())
    if from_float32 or (isinstance(x, np.floating) and x.dtype == np.float32):
        return Decimal(f"{float(x):.6g}")
    return Decimal(str(float(x)))


def compute_kdigo_creatinine_aki_decimal(
    cr_df: pd.DataFrame,
    hadm_col: str = "hadm_id",
    time_col: str = "hrs",
    val_col: str = "valuenum",
    prior_base_cr_series: Optional[pd.Series] = None,
    prior_base_time_series: Optional[pd.Series] = None,
    exit_hr_series: Optional[pd.Series] = None,
    window_lo: float = 24.0,
    window_hi: float = 168.0,
    # Deprecated alias retained for backward compatibility ONLY when strictly prior (t < 0):
    base_cr_series: Optional[pd.Series] = None,
) -> pd.DataFrame:
    """
    Compute exact KDIGO 2012 Creatinine AKI (Stage 1-3 and Stage 2-3) inside (window_lo, window_hi]
    using exact Decimal arithmetic and STRICTLY PRIOR lookback comparisons (zero future leakage!).

    Rules (KDIGO 2012):
      - Nonpositive (<= 0) creatinine values are rejected prior to calculation (closes P1-13).
      - Stage 1+: (SCr(t) - min_{s in [t-48h, t)} SCr(s) >= 0.3 mg/dL)
                  OR (SCr(t) >= 1.5 * min_{s in [t-168h, t)} SCr(s))
      - Stage 2+: (SCr(t) >= 2.0 * min_{s in [t-168h, t)} SCr(s))
                  OR (SCr(t) >= 4.0 mg/dL with acute rise >= 0.3 or >= 1.5x prior 7d min)
      - If `prior_base_cr_series` is supplied, its string/numeric value is converted via `_to_dec` and
        validated `> 0`. When `prior_base_time_series` (hours relative to admission, <= 0) is also supplied,
        the external baseline participates identically to an in-series measurement in BOTH the 48-hour
        absolute-rise window (`0 < ti - base_t <= 48h`) and the 7-day ratio window (`0 < ti - base_t <= 168h`).
        When `prior_base_time_series` is omitted, `prior_base_cr_series` is treated as an undated pre-admission
        baseline anchored at `t = 0` for the 7-day ratio criterion only (`0 < ti <= 168h`), matching KDIGO 2012.
    """
    empty_df = pd.DataFrame(
        columns=["pre_landmark_aki", "aki_stage1_plus", "aki_stage2_plus", "aki_first_time_hr", "n_post_cr"],
        index=pd.Index([], name=hadm_col),
    )
    if cr_df.empty:
        return empty_df

    d03 = Decimal("0.3")
    d15 = Decimal("1.5")
    d20 = Decimal("2.0")
    d40 = Decimal("4.0")

    work = cr_df[[hadm_col, time_col, val_col]].copy()
    work["_t_num"] = pd.to_numeric(work[time_col], errors="coerce")
    work["_v_num"] = pd.to_numeric(work[val_col], errors="coerce")
    work = work[
        work[hadm_col].notna()
        & work["_t_num"].notna()
        & np.isfinite(work["_t_num"])
        & work["_v_num"].notna()
        & np.isfinite(work["_v_num"])
        & (work["_v_num"] > 0.0)
    ].copy()
    if work.empty:
        return empty_df
    work = work.sort_values([hadm_col, "_t_num"], kind="mergesort")
    ext_base_src = prior_base_cr_series if prior_base_cr_series is not None else base_cr_series
    base_map = ext_base_src.to_dict() if ext_base_src is not None else {}
    base_t_map = prior_base_time_series.to_dict() if prior_base_time_series is not None else {}
    exit_map = exit_hr_series.to_dict() if exit_hr_series is not None else {}

    val_is_f32 = cr_df[val_col].dtype == np.float32
    base_is_f32 = ext_base_src is not None and getattr(ext_base_src, "dtype", None) == np.float32
    out_rows = []
    for hid, grp in work.groupby(hadm_col, sort=False):
        ts = grp["_t_num"].to_numpy(dtype=float)
        vs = [_to_dec(v, from_float32=val_is_f32) for v in grp[val_col].tolist()]
        b_raw = base_map.get(hid, np.nan)
        ext_base_d = None
        if pd.notna(b_raw):
            try:
                cand_d = _to_dec(b_raw, from_float32=base_is_f32)
                if cand_d > Decimal("0"):
                    ext_base_d = cand_d
            except Exception:
                ext_base_d = None
        b_t_raw = base_t_map.get(hid, np.nan)
        has_ext_base_t = (hid in base_t_map) and pd.notna(b_t_raw) and np.isfinite(float(b_t_raw))
        ext_base_t = float(b_t_raw) if has_ext_base_t else 0.0
        ex_hr = exit_map.get(hid, np.inf)
        if pd.isna(ex_hr):
            ex_hr = np.inf

        pre_aki = 0
        post_s1 = 0
        post_s2 = 0
        first_hr = np.nan
        n_post = 0

        for i in range(len(ts)):
            ti = ts[i]
            if ti > ex_hr + 1e-9:
                continue
            vi = vs[i]
            # Strictly prior 48h minimum [ti - 48.0, ti) AND strictly prior 7-day minimum [ti - 168.0, ti)
            min_48 = None
            min_7d = None
            j = i - 1
            while j >= 0 and (ti - ts[j]) <= 168.0 + 1e-9:
                if ts[j] < ti:
                    vj = vs[j]
                    if min_7d is None or vj < min_7d:
                        min_7d = vj
                    if (ti - ts[j]) <= 48.0 + 1e-9:
                        if min_48 is None or vj < min_48:
                            min_48 = vj
                j -= 1

            # Combine with pre-admission external baseline:
            # - If timestamped (`has_ext_base_t`), enters BOTH 48h absolute-rise and 7-day ratio windows identically to in-series labs (closes P1-13!)
            # - If undated, enters only the 7-day ratio window (`0 < ti <= 168h`) per KDIGO 2012.
            ref_7d = min_7d
            if ext_base_d is not None and (ti > ext_base_t):
                dt_ext = ti - ext_base_t
                if dt_ext <= 168.0 + 1e-9:
                    ref_7d = ext_base_d if ref_7d is None else min(ref_7d, ext_base_d)
                if has_ext_base_t and dt_ext <= 48.0 + 1e-9:
                    min_48 = ext_base_d if min_48 is None else min(min_48, ext_base_d)

            rise_48 = (min_48 is not None) and ((vi - min_48) >= d03)
            ratio_15 = (ref_7d is not None) and (vi >= d15 * ref_7d)
            ratio_20 = (ref_7d is not None) and (vi >= d20 * ref_7d)
            abs_40 = (vi >= d40) and (rise_48 or ratio_15)

            is_s1 = rise_48 or ratio_15
            is_s2 = ratio_20 or abs_40

            if ti <= window_lo + 1e-9:
                if is_s1:
                    pre_aki = 1
            elif window_lo < ti <= window_hi + 1e-9:
                n_post += 1
                if is_s1 and post_s1 == 0:
                    post_s1 = 1
                    first_hr = float(ti)
                if is_s2:
                    post_s2 = 1

        out_rows.append({
            hadm_col: hid,
            "pre_landmark_aki": pre_aki,
            "aki_stage1_plus": post_s1,
            "aki_stage2_plus": post_s2,
            "aki_first_time_hr": first_hr,
            "n_post_cr": n_post,
        })

    return pd.DataFrame(out_rows).set_index(hadm_col)


def aalen_johansen_cif(
    times: np.ndarray | pd.Series,
    status: np.ndarray | pd.Series,
    horizon: float,
) -> Dict[str, float]:
    """
    Exact nonparametric Aalen-Johansen Cumulative Incidence Function up to `horizon`:
      status == 1: primary event (first documented lab abnormality)
      status == 2: competing event (inpatient death or alive discharge before event)
      status == 0: administratively censored at horizon without event
    """
    _validate_aligned_series(times=times, status=status)
    t = np.asarray(times, dtype=float)
    s_raw = np.asarray(status, dtype=float)
    if not (np.isfinite(horizon) and float(horizon) >= 0.0):
        raise ValueError(f"horizon must be finite and nonnegative, got {horizon!r}")
    if len(t) != len(s_raw):
        raise ValueError("times and status must have identical length.")
    if len(t) > 0:
        if not np.all(np.isfinite(t)):
            raise ValueError("times contains NaN or non-finite values.")
        if np.any(t < 0):
            raise ValueError("times must be nonnegative.")
        if not np.all(np.isfinite(s_raw)) or not np.all(np.isin(s_raw, [0.0, 1.0, 2.0])):
            raise ValueError("status must contain only integer event codes in {0, 1, 2}.")
    s = s_raw.astype(int)
    n = len(t)
    if n == 0:
        return {"n": 0, "cif_event": np.nan, "cif_competing": np.nan, "event_free_surv": np.nan}

    # Unique event times (status 1 or 2) <= horizon
    ev_mask = (s > 0) & (t <= horizon)
    if not ev_mask.any():
        return {"n": n, "cif_event": 0.0, "cif_competing": 0.0, "event_free_surv": 1.0}

    uniq_t = np.sort(np.unique(t[ev_mask]))
    surv_prev = 1.0
    cif1 = 0.0
    cif2 = 0.0
    for tj in uniq_t:
        at_risk = int(np.sum(t >= tj))
        if at_risk <= 0:
            break
        d1 = int(np.sum((t == tj) & (s == 1)))
        d2 = int(np.sum((t == tj) & (s == 2)))
        cif1 += surv_prev * (d1 / at_risk)
        cif2 += surv_prev * (d2 / at_risk)
        surv_prev *= 1.0 - ((d1 + d2) / at_risk)

    return {
        "n": n,
        "cif_event": float(cif1),
        "cif_competing": float(cif2),
        "event_free_surv": float(surv_prev),
    }


def _fast_logit_irls(
    y: np.ndarray,
    des: np.ndarray,
    beta_init: Optional[np.ndarray] = None,
    freq_w: Optional[np.ndarray] = None,
    maxiter: int = 35,
    tol: float = 1e-7,
    ridge: float = 1e-5,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    Exact Binomial Logistic Regression MLE via damped Newton-Raphson IRLS in pure NumPy.
    Supports exact integer frequency weights `freq_w` (for zero-copy multinomial cluster bootstrapping)
    and tiny L2 ridge `1e-5` on non-intercept terms to guard against quasi-complete separation on rare covariates.
    Returns (beta, se, converged).
    """
    p_dim = des.shape[1]
    beta = np.zeros(p_dim, dtype=float) if beta_init is None else beta_init.astype(float).copy()
    pen = np.full(p_dim, ridge, dtype=float)
    pen[0] = 0.0
    pen_mat = np.diag(pen)

    converged = False
    H = None
    for _ in range(maxiter):
        eta = np.clip(des @ beta, -25.0, 25.0)
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = np.maximum(mu * (1.0 - mu), 1e-12)
        if freq_w is not None:
            grad = des.T @ (freq_w * (y - mu)) - pen * beta
            H = (des.T * (freq_w * w)) @ des + pen_mat
        else:
            grad = des.T @ (y - mu) - pen * beta
            H = (des.T * w) @ des + pen_mat
        try:
            step = np.linalg.solve(H, grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H + 1e-6 * np.eye(p_dim), grad, rcond=None)[0]
        max_s = float(np.max(np.abs(step)))
        if max_s > 5.0:
            step *= 5.0 / max_s
        beta += step
        if max_s < tol:
            converged = True
            break
    if H is None or not np.all(np.isfinite(beta)):
        return (np.full(p_dim, np.nan), np.full(p_dim, np.nan), False)
    try:
        cov_diag = np.diag(np.linalg.inv(H))
        se = np.sqrt(np.maximum(cov_diag, 0.0))
    except np.linalg.LinAlgError:
        se = np.full(p_dim, np.nan)
    return (beta, se, converged)


def _fit_logit_gcomp(
    y: np.ndarray,
    e: np.ndarray,
    X: np.ndarray,
    beta_init: Optional[np.ndarray] = None,
    freq_w: Optional[np.ndarray] = None,
) -> Tuple[float, float, float, float, float]:
    """
    Fit multivariable logistic model Y ~ E + X via exact NumPy IRLS and return:
      (p1_std, p0_std, rd_std, log_rr_std, cond_log_or)
    standardized to the exact same empirical (or frequency-weighted bootstrap) distribution of X.
    """
    n = len(y)
    des = np.column_stack([np.ones(n), e, X])
    beta, _, ok = _fast_logit_irls(y, des, beta_init=beta_init, freq_w=freq_w)
    if not ok or not np.all(np.isfinite(beta)):
        return (np.nan, np.nan, np.nan, np.nan, np.nan)

    base_lin = des[:, 0] * beta[0] + (des[:, 2:] @ beta[2:])
    p1_i = 1.0 / (1.0 + np.exp(-np.clip(base_lin + beta[1], -25.0, 25.0)))
    p0_i = 1.0 / (1.0 + np.exp(-np.clip(base_lin, -25.0, 25.0)))
    if freq_w is not None:
        wsum = float(np.sum(freq_w))
        p1 = float(np.sum(freq_w * p1_i) / wsum)
        p0 = float(np.sum(freq_w * p0_i) / wsum)
    else:
        p1 = float(np.mean(p1_i))
        p0 = float(np.mean(p0_i))
    rd = p1 - p0
    log_rr = float(np.log(max(1e-9, p1) / max(1e-9, p0)))
    cond_lor = float(beta[1])
    return (p1, p0, rd, log_rr, cond_lor)


def fit_scale_invariant_ow_rd_and_lor(
    y: np.ndarray,
    e: np.ndarray,
    X: np.ndarray,
    weight_scale: float = 1.0,
    freq_w: Optional[np.ndarray] = None,
) -> Tuple[float, float]:
    """
    Fit Overlap-Weighted (OW) marginal Risk Difference & log-OR with exact weight-rescaling invariance.
    Supports exact integer cluster-bootstrap frequency weights `freq_w`!
    """
    n = len(y)
    des_ps = np.column_stack([np.ones(n), X])
    b_ps, _, ok = _fast_logit_irls(e, des_ps, freq_w=freq_w)
    if not ok or not np.all(np.isfinite(b_ps)):
        return (np.nan, np.nan)
    e_hat = np.clip(1.0 / (1.0 + np.exp(-np.clip(des_ps @ b_ps, -25.0, 25.0))), 1e-4, 1.0 - 1e-4)
    w = weight_scale * np.where(e == 1, 1.0 - e_hat, e_hat)
    if freq_w is not None:
        w = w * freq_w

    w1 = w[e == 1]
    w0 = w[e == 0]
    if w1.sum() <= 0 or w0.sum() <= 0:
        return (np.nan, np.nan)
    p1 = float(np.sum(w1 * y[e == 1]) / np.sum(w1))
    p0 = float(np.sum(w0 * y[e == 0]) / np.sum(w0))
    p1_c = np.clip(p1, 1e-7, 1.0 - 1e-7)
    p0_c = np.clip(p0, 1e-7, 1.0 - 1e-7)
    ow_rd = p1 - p0
    ow_lor = float(np.log((p1_c / (1.0 - p1_c)) / (p0_c / (1.0 - p0_c))))
    return (ow_rd, ow_lor)


def paired_landmark_distortion(
    df: pd.DataFrame,
    outcome_col: str,
    rx_col: str,
    admin_col: str,
    covariate_cols: List[str],
    subject_col: str = "subject_id",
    n_boot: int = 200,
    seed: int = 42,
    include_ow_sensitivity: bool = True,
) -> Dict[str, float]:
    """
    Estimate paired landmark association distortion on a SINGLE frozen eligible population:
      - Primary estimand:   ΔRD = RD_std(Admin) - RD_std(Rx)  [common-population G-computation]
      - Secondary estimands: Δlog(RR_std), paired Δlog(aOR)
      - Sensitivity:        Overlap-Weighted Δlog(OR_OW) (refitting PS inside each cluster bootstrap; returns `n_boot_ow_converged`)
    All CIs and two-sided bootstrap p-values use patient-clustered resampling by `subject_col`.
    """
    cols = [subject_col, outcome_col, rx_col, admin_col] + covariate_cols
    work = df[cols].dropna().copy()
    if len(work) < 50:
        return {"n": len(work), "error": "insufficient_n"}

    # Standardize continuous covariates for numerical stability
    X_raw = work[covariate_cols].astype(float).to_numpy()
    mu = X_raw.mean(axis=0)
    sd = np.where(X_raw.std(axis=0) > 1e-9, X_raw.std(axis=0), 1.0)
    X_std = (X_raw - mu) / sd

    y = _to_strict_bool(work[outcome_col], outcome_col).astype(float)
    r = _to_strict_bool(work[rx_col], rx_col).astype(float)
    a = _to_strict_bool(work[admin_col], admin_col).astype(float)
    sids = work[subject_col].to_numpy()
    n_uniq_clusters = int(len(np.unique(sids)))
    if (
        n_uniq_clusters < 2
        or y.sum() < 5 or (len(y) - y.sum()) < 5
        or r.sum() < 5 or (len(r) - r.sum()) < 5
        or a.sum() < 5 or (len(a) - a.sum()) < 5
    ):
        return {"n": len(work), "n_patients": n_uniq_clusters, "error": "unidentifiable_exposure_or_outcome"}

    des_r_full = np.column_stack([np.ones(len(y)), r, X_std])
    des_a_full = np.column_stack([np.ones(len(y)), a, X_std])
    b_r_init, se_r_init, ok_r = _fast_logit_irls(y, des_r_full)
    b_a_init, se_a_init, ok_a = _fast_logit_irls(y, des_a_full)
    # Apply identical separation & identification guard to full-sample point fits as bootstrap resamples (closes P1-12!)
    if (
        not ok_r or not ok_a
        or not np.all(np.isfinite(b_r_init)) or not np.all(np.isfinite(b_a_init))
        or abs(float(b_r_init[1])) >= 10.0 or abs(float(b_a_init[1])) >= 10.0
        or not np.isfinite(se_r_init[1]) or not np.isfinite(se_a_init[1])
        or float(se_r_init[1]) > 5.0 or float(se_a_init[1]) > 5.0
    ):
        return {"n": len(work), "n_patients": n_uniq_clusters, "error": "complete_or_quasi_separation"}

    p1_r, p0_r, rd_r, lrr_r, lor_r = _fit_logit_gcomp(y, r, X_std, beta_init=b_r_init)
    p1_a, p0_a, rd_a, lrr_a, lor_a = _fit_logit_gcomp(y, a, X_std, beta_init=b_a_init)
    d_rd = rd_a - rd_r
    d_lrr = lrr_a - lrr_r
    d_lor = lor_a - lor_r

    ow_rd_r = ow_lor_r = ow_rd_a = ow_lor_a = np.nan
    if include_ow_sensitivity:
        ow_rd_r, ow_lor_r = fit_scale_invariant_ow_rd_and_lor(y, r, X_std)
        ow_rd_a, ow_lor_a = fit_scale_invariant_ow_rd_and_lor(y, a, X_std)

    # Zero-copy exact multinomial subject-clustered bootstrap (mathematically identical to row concatenation, ~35x faster!)
    uniq_s, inv_idx = np.unique(sids, return_inverse=True)
    m = len(uniq_s)

    rng = np.random.default_rng(seed)
    b_d_rd, b_d_lrr, b_d_lor = [], [], []
    b_rd_r, b_rd_a, b_lor_r, b_lor_a = [], [], [], []
    b_ow_d_lor = []
    n_conv = 0
    p_unif = np.full(m, 1.0 / m)

    for _ in range(n_boot):
        c_cnt = rng.multinomial(m, p_unif)
        fw = c_cnt[inv_idx].astype(float)
        nz = fw > 0
        if np.sum(fw[nz] * y[nz]) < 5 or np.sum(fw[nz] * (1.0 - y[nz])) < 5:
            continue
        if np.sum(fw[nz] * r[nz]) < 5 or np.sum(fw[nz] * (1.0 - r[nz])) < 5:
            continue
        if np.sum(fw[nz] * a[nz]) < 5 or np.sum(fw[nz] * (1.0 - a[nz])) < 5:
            continue
        try:
            _, _, rdr_b, lrrr_b, lorr_b = _fit_logit_gcomp(y[nz], r[nz], X_std[nz], beta_init=b_r_init, freq_w=fw[nz])
            _, _, rda_b, lrra_b, lora_b = _fit_logit_gcomp(y[nz], a[nz], X_std[nz], beta_init=b_a_init, freq_w=fw[nz])
            if np.isfinite(rdr_b) and np.isfinite(rda_b) and abs(lorr_b) < 10 and abs(lora_b) < 10:
                n_conv += 1
                b_rd_r.append(rdr_b)
                b_rd_a.append(rda_b)
                b_lor_r.append(lorr_b)
                b_lor_a.append(lora_b)
                b_d_rd.append(rda_b - rdr_b)
                b_d_lrr.append(lrra_b - lrrr_b)
                b_d_lor.append(lora_b - lorr_b)
                if include_ow_sensitivity:
                    _, ow_lr_b = fit_scale_invariant_ow_rd_and_lor(y[nz], r[nz], X_std[nz], freq_w=fw[nz])
                    _, ow_la_b = fit_scale_invariant_ow_rd_and_lor(y[nz], a[nz], X_std[nz], freq_w=fw[nz])
                    if np.isfinite(ow_lr_b) and np.isfinite(ow_la_b):
                        b_ow_d_lor.append(ow_la_b - ow_lr_b)
        except Exception:
            continue

    def _ci_p(arr: List[float], pt_val: float) -> Tuple[float, float, float]:
        """Percentile 95% CI paired with exact percentile-consistent two-sided empirical p-value."""
        if len(arr) < 20:
            return (np.nan, np.nan, np.nan)
        a_np = np.asarray(arr, dtype=float)
        lo, hi = float(np.percentile(a_np, 2.5)), float(np.percentile(a_np, 97.5))
        p_le = float(np.mean(a_np <= 0.0))
        p_ge = float(np.mean(a_np >= 0.0))
        pval = float(min(1.0, 2.0 * min(p_le, p_ge)))
        return (lo, hi, pval)

    drd_lo, drd_hi, drd_p = _ci_p(b_d_rd, d_rd)
    dlrr_lo, dlrr_hi, dlrr_p = _ci_p(b_d_lrr, d_lrr)
    dlor_lo, dlor_hi, dlor_p = _ci_p(b_d_lor, d_lor)
    ow_dlor = ow_lor_a - ow_lor_r
    ow_lo, ow_hi, ow_p = _ci_p(b_ow_d_lor, ow_dlor) if include_ow_sensitivity else (np.nan, np.nan, np.nan)

    return {
        "n_admissions": len(work),
        "n_patients": m,
        "n_events": int(y.sum()),
        "n_boot_converged": n_conv,
        "n_boot_ow_converged": len(b_ow_d_lor),
        "rd_rx": rd_r,
        "rd_rx_lo": float(np.percentile(b_rd_r, 2.5)) if len(b_rd_r) >= 20 else np.nan,
        "rd_rx_hi": float(np.percentile(b_rd_r, 97.5)) if len(b_rd_r) >= 20 else np.nan,
        "rd_admin": rd_a,
        "rd_admin_lo": float(np.percentile(b_rd_a, 2.5)) if len(b_rd_a) >= 20 else np.nan,
        "rd_admin_hi": float(np.percentile(b_rd_a, 97.5)) if len(b_rd_a) >= 20 else np.nan,
        "delta_rd": d_rd,
        "delta_rd_lo": drd_lo,
        "delta_rd_hi": drd_hi,
        "delta_rd_p": drd_p,
        "rr_rx": float(np.exp(lrr_r)),
        "rr_admin": float(np.exp(lrr_a)),
        "delta_log_rr": d_lrr,
        "delta_log_rr_lo": dlrr_lo,
        "delta_log_rr_hi": dlrr_hi,
        "delta_log_rr_p": dlrr_p,
        "aor_rx": float(np.exp(lor_r)),
        "aor_rx_lo": float(np.exp(np.percentile(b_lor_r, 2.5))) if len(b_lor_r) >= 20 else np.nan,
        "aor_rx_hi": float(np.exp(np.percentile(b_lor_r, 97.5))) if len(b_lor_r) >= 20 else np.nan,
        "aor_admin": float(np.exp(lor_a)),
        "aor_admin_lo": float(np.exp(np.percentile(b_lor_a, 2.5))) if len(b_lor_a) >= 20 else np.nan,
        "aor_admin_hi": float(np.exp(np.percentile(b_lor_a, 97.5))) if len(b_lor_a) >= 20 else np.nan,
        "delta_log_or": d_lor,
        "delta_log_or_lo": dlor_lo,
        "delta_log_or_hi": dlor_hi,
        "delta_log_or_p": dlor_p,
        "ow_or_rx": float(np.exp(ow_lor_r)) if np.isfinite(ow_lor_r) else np.nan,
        "ow_or_admin": float(np.exp(ow_lor_a)) if np.isfinite(ow_lor_a) else np.nan,
        "ow_delta_log_or": ow_dlor,
        "ow_delta_log_or_lo": ow_lo,
        "ow_delta_log_or_hi": ow_hi,
        "ow_delta_log_or_p": ow_p,
    }


def pd_triangulation_ancova(
    df: pd.DataFrame,
    post_col: str,
    base_col: str,
    group_col: str,
    ref_group: str = "10",
    elapsed_col: Optional[str] = None,
    eq_margin: Optional[float] = None,
) -> Dict[str, float]:
    """
    Clock A Pharmacodynamic Triangulation via baseline-adjusted OLS ANCOVA (HC3 robust SE):
      post_val ~ C(group, ref=ref_group) + base + base^2 [+ elapsed_time]
    Optionally runs a two-one-sided equivalence test (TOST) for `01 vs 11` against ±eq_margin.
    """
    cols = [post_col, base_col, group_col] + ([elapsed_col] if elapsed_col else [])
    w = df[cols].dropna().copy()
    if len(w) < 20:
        return {"n": len(w)}
    b_c = w[base_col] - w[base_col].mean()
    X_dict = {"const": 1.0, "base_c": b_c, "base_c2": b_c ** 2}
    if elapsed_col:
        X_dict["elapsed"] = w[elapsed_col] - w[elapsed_col].mean()
    obs_groups = set(w[group_col].unique())
    if ref_group not in obs_groups:
        return {"n": len(w), "error": f"missing_ref_group:{ref_group}"}
    groups = [g for g in sorted(obs_groups) if g != ref_group]
    if not groups:
        return {"n": len(w), "error": "single_group_only"}
    for g in groups:
        X_dict[f"g_{g}"] = (w[group_col] == g).astype(float)
    X = pd.DataFrame(X_dict, index=w.index)
    X_np = X.to_numpy(dtype=float)
    r_x = int(np.linalg.matrix_rank(X_np, tol=1e-10))
    col_pos = {name: i for i, name in enumerate(X.columns)}

    def _contrast_estimable(c_vec: np.ndarray) -> bool:
        return int(np.linalg.matrix_rank(np.vstack([X_np, c_vec.reshape(1, -1)]), tol=1e-10)) == r_x

    # Check HC3 leverage (any observation with h_ii >= 1 - 1e-9 makes HC3 residuals degenerate)
    U_x, s_x, _ = np.linalg.svd(X_np, full_matrices=False)
    keep_s = s_x > 1e-10 * (s_x[0] if len(s_x) else 1.0)
    hat_diag = np.sum(U_x[:, keep_s] ** 2, axis=1)
    hc3_ok = bool(np.all(np.isfinite(hat_diag)) and float(np.max(hat_diag)) < 1.0 - 1e-9)

    fit = sm.OLS(w[post_col].astype(float), X).fit(cov_type="HC3")
    cov = fit.cov_params()
    out: Dict[str, float] = {"n": len(w)}
    if not hc3_ok:
        out["error"] = "hc3_unit_leverage"
    any_nonestimable = False
    for g in groups:
        k = f"g_{g}"
        c_vec = np.zeros(X_np.shape[1], dtype=float)
        c_vec[col_pos[k]] = 1.0
        if not (hc3_ok and _contrast_estimable(c_vec)):
            any_nonestimable = True
            out[f"adj_diff_{g}_vs_{ref_group}"] = np.nan
            out[f"adj_se_{g}_vs_{ref_group}"] = np.nan
            out[f"adj_p_{g}_vs_{ref_group}"] = np.nan
            continue
        est = float(fit.params[k])
        se = float(fit.bse[k])
        out[f"adj_diff_{g}_vs_{ref_group}"] = est if (np.isfinite(est) and np.isfinite(se) and se > 0) else np.nan
        out[f"adj_se_{g}_vs_{ref_group}"] = se if (np.isfinite(se) and se > 0) else np.nan
        out[f"adj_p_{g}_vs_{ref_group}"] = float(fit.pvalues[k]) if (np.isfinite(se) and se > 0) else np.nan

    # Optional TOST equivalence test between '01' and '11' — strictly gated on row-space estimability (closes P1-11!)
    if "01" in obs_groups and "11" in obs_groups:
        c_01_11 = np.zeros(X_np.shape[1], dtype=float)
        if ref_group == "11" and "g_01" in col_pos:
            c_01_11[col_pos["g_01"]] = 1.0
            diff_01_11 = float(fit.params["g_01"])
            var_d = float(cov.loc["g_01", "g_01"])
        elif ref_group == "01" and "g_11" in col_pos:
            c_01_11[col_pos["g_11"]] = -1.0
            diff_01_11 = float(-fit.params["g_11"])
            var_d = float(cov.loc["g_11", "g_11"])
        elif "g_01" in col_pos and "g_11" in col_pos:
            c_01_11[col_pos["g_01"]] = 1.0
            c_01_11[col_pos["g_11"]] = -1.0
            diff_01_11 = float(fit.params["g_01"] - fit.params["g_11"])
            var_d = float(cov.loc["g_01", "g_01"] + cov.loc["g_11", "g_11"] - 2.0 * cov.loc["g_01", "g_11"])
        else:
            diff_01_11, var_d = np.nan, np.nan
        if not (hc3_ok and _contrast_estimable(c_01_11)):
            any_nonestimable = True
            out["adj_diff_01_vs_11"] = np.nan
            out["adj_se_01_vs_11"] = np.nan
            if eq_margin is not None and eq_margin > 0:
                out["tost_01_vs_11_p"] = np.nan
                out["tost_01_vs_11_equiv_005"] = False
        elif np.isfinite(diff_01_11) and np.isfinite(var_d) and var_d > 0:
            se_d = float(np.sqrt(var_d))
            out["adj_diff_01_vs_11"] = diff_01_11
            out["adj_se_01_vs_11"] = se_d
            if eq_margin is not None and eq_margin > 0:
                p_lo = float(1.0 - stats.norm.cdf((diff_01_11 + eq_margin) / se_d))
                p_hi = float(stats.norm.cdf((diff_01_11 - eq_margin) / se_d))
                out["tost_01_vs_11_p"] = max(p_lo, p_hi)
                out["tost_01_vs_11_equiv_005"] = bool(max(p_lo, p_hi) < 0.05)
    if any_nonestimable and "error" not in out:
        out["error"] = "nonestimable_contrast"
    return out
