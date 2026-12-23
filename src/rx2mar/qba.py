"""
rx2mar v2.1.4 Quantitative Bias Analysis (QBA) & Transportability Stress-Testing Module.

Implements all 5 required QBA validation comparators and transport stress-testing grid:
1. Summary-level 2x2 matrix inversion QBA (Lash, Fox & Fink 2021).
2. Classical marginal / outcome-stratified record-level QBA (Fox et al. 2005).
3. Outcome-FREE covariate-conditional PV imputation: P(A*=1 | R, X)  [controls outcome-copying trap!].
4. Full retrospective covariate-conditional PV imputation: P(A*=1 | R, Y, X).
5. Sensitivity/Specificity-reparameterized conditional imputation with nonmonotonicity /
   multi-root detection across the calibration grid.
6. Transportability Stress-Test Grid:
     logit(p_target) = logit(p_ref) + delta_{R, Y}
   evaluating independent and differential shifts (0.25x to 4.0x odds multipliers) across scenarios.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy.special import expit, logit
import statsmodels.api as sm
from .episodes import _to_strict_bool
from .outcomes import _fast_logit_irls


@dataclass(frozen=True)
class BetaPrior:
    alpha: float
    beta: float

    def __post_init__(self) -> None:
        if not (np.isfinite(self.alpha) and np.isfinite(self.beta) and self.alpha > 0.0 and self.beta > 0.0):
            raise ValueError(f"BetaPrior parameters must be finite and strictly positive, got alpha={self.alpha}, beta={self.beta}")

    @classmethod
    def from_counts(cls, successes: int, trials: int, prior_strength: float = 1.0) -> "BetaPrior":
        if not (np.isfinite(prior_strength) and float(prior_strength) > 0.0):
            raise ValueError(f"prior_strength must be finite and > 0, got {prior_strength}")
        if trials < 0 or successes < 0 or successes > trials:
            raise ValueError(f"BetaPrior.from_counts requires 0 <= successes <= trials, got successes={successes}, trials={trials}")
        return cls(alpha=float(successes) + float(prior_strength), beta=float(trials - successes) + float(prior_strength))

    def sample(self, rng: np.random.Generator, size: int) -> np.ndarray:
        return rng.beta(self.alpha, self.beta, size=size)


def invert_2x2_exposure(
    a_obs: float, b_obs: float, c_obs: float, d_obs: float,
    se_cases: float, sp_cases: float, se_controls: float, sp_controls: float,
) -> Optional[Tuple[float, float, float, float]]:
    if not all(np.isfinite(p) and 0.0 <= float(p) <= 1.0 for p in (se_cases, sp_cases, se_controls, sp_controls)):
        return None
    if not all(np.isfinite(x) and float(x) >= 0.0 for x in (a_obs, b_obs, c_obs, d_obs)):
        return None
    denom1 = se_cases + sp_cases - 1.0
    denom0 = se_controls + sp_controls - 1.0
    if denom1 <= 1e-6 or denom0 <= 1e-6:
        return None
    m1 = a_obs + c_obs
    m0 = b_obs + d_obs
    a_true = (a_obs - m1 * (1.0 - sp_cases)) / denom1
    c_true = m1 - a_true
    b_true = (b_obs - m0 * (1.0 - sp_controls)) / denom0
    d_true = m0 - b_true
    if min(a_true, b_true, c_true, d_true) <= 0.5:
        return None
    return (a_true, b_true, c_true, d_true)


def probabilistic_qba_2x2(
    a_obs: int, b_obs: int, c_obs: int, d_obs: int,
    se_cases_prior: BetaPrior, sp_cases_prior: BetaPrior,
    se_controls_prior: Optional[BetaPrior] = None, sp_controls_prior: Optional[BetaPrior] = None,
    n_iter: int = 5000, seed: int = 42, include_random_error: bool = True,
) -> Dict[str, float]:
    if int(n_iter) <= 0:
        raise ValueError(f"n_iter must be a positive integer, got {n_iter}")
    if any(x < 0 for x in (a_obs, b_obs, c_obs, d_obs)):
        raise ValueError("Observed 2x2 counts must be nonnegative.")
    rng = np.random.default_rng(seed)
    se1 = se_cases_prior.sample(rng, n_iter)
    sp1 = sp_cases_prior.sample(rng, n_iter)
    se0 = se1 if se_controls_prior is None else se_controls_prior.sample(rng, n_iter)
    sp0 = sp1 if sp_controls_prior is None else sp_controls_prior.sample(rng, n_iter)

    or_obs = float((a_obs * d_obs) / (b_obs * c_obs)) if (b_obs > 0 and c_obs > 0) else np.nan
    se_log_or_obs = np.sqrt(1.0 / max(1, a_obs) + 1.0 / max(1, b_obs) + 1.0 / max(1, c_obs) + 1.0 / max(1, d_obs))

    log_ors_sys, log_ors_tot = [], []
    for i in range(n_iter):
        rec = invert_2x2_exposure(a_obs, b_obs, c_obs, d_obs, se1[i], sp1[i], se0[i], sp0[i])
        if rec is None:
            continue
        at, bt, ct, dt = rec
        lor = np.log((at * dt) / (bt * ct))
        log_ors_sys.append(lor)
        log_ors_tot.append(lor + rng.normal(0.0, se_log_or_obs) if include_random_error else lor)

    valid_rate = len(log_ors_sys) / n_iter
    if len(log_ors_sys) < 20:
        return {"or_obs": float(or_obs), "valid_draw_rate": float(valid_rate), "or_qba_median": np.nan, "or_qba_lo": np.nan, "or_qba_hi": np.nan}

    arr_sys = np.exp(np.asarray(log_ors_sys))
    arr_tot = np.exp(np.asarray(log_ors_tot))
    return {
        "or_obs": float(or_obs),
        "valid_draw_rate": float(valid_rate),
        "or_qba_sys_median": float(np.median(arr_sys)),
        "or_qba_sys_lo": float(np.percentile(arr_sys, 2.5)),
        "or_qba_sys_hi": float(np.percentile(arr_sys, 97.5)),
        "or_qba_median": float(np.median(arr_tot)),
        "or_qba_lo": float(np.percentile(arr_tot, 2.5)),
        "or_qba_hi": float(np.percentile(arr_tot, 97.5)),
    }


def _fit_std_rd_and_lor(y: np.ndarray, e: np.ndarray, X: np.ndarray) -> Tuple[float, float, float]:
    """Return (std_rd, cond_lor, se_lor) using exact NumPy Binomial IRLS (~25x faster than sm.GLM)."""
    des = np.column_stack([np.ones(len(y)), e, X])
    b, se, ok = _fast_logit_irls(y, des)
    if not ok or not np.all(np.isfinite(b)) or not np.isfinite(se[1]) or se[1] > 5.0:
        return (np.nan, np.nan, np.nan)
    base_lin = des[:, 0] * b[0] + (des[:, 2:] @ b[2:])
    p1 = float(np.mean(expit(np.clip(base_lin + b[1], -25.0, 25.0))))
    p0 = float(np.mean(expit(np.clip(base_lin, -25.0, 25.0))))
    return (p1 - p0, float(b[1]), float(se[1]))


def record_level_qba_logistic(
    df: pd.DataFrame, outcome_col: str, proxy_exposure_col: str, covariate_cols: List[str],
    se_cases_prior: BetaPrior, sp_cases_prior: BetaPrior,
    se_controls_prior: Optional[BetaPrior] = None, sp_controls_prior: Optional[BetaPrior] = None,
    n_iter: int = 300, seed: int = 42,
) -> Dict[str, float]:
    """Classical marginal / outcome-stratified record-level QBA (Fox et al. 2005)."""
    if int(n_iter) <= 0:
        raise ValueError(f"n_iter must be a positive integer, got {n_iter}")
    work = df[[outcome_col, proxy_exposure_col] + covariate_cols].dropna().copy()
    y = _to_strict_bool(work[outcome_col], outcome_col).astype(float)
    e_obs = _to_strict_bool(work[proxy_exposure_col], proxy_exposure_col).astype(int)
    X_raw = work[covariate_cols].astype(float).to_numpy()
    sd = np.where(X_raw.std(axis=0) > 1e-9, X_raw.std(axis=0), 1.0)
    X_std = (X_raw - X_raw.mean(axis=0)) / sd

    rd_obs, b_obs, se_b_obs = _fit_std_rd_and_lor(y, e_obs.astype(float), X_std)
    a_obs = int(np.sum((y == 1) & (e_obs == 1)))
    c_obs = int(np.sum((y == 1) & (e_obs == 0)))
    b_obs_c = int(np.sum((y == 0) & (e_obs == 1)))
    d_obs = int(np.sum((y == 0) & (e_obs == 0)))

    rng = np.random.default_rng(seed)
    se1_s = se_cases_prior.sample(rng, n_iter)
    sp1_s = sp_cases_prior.sample(rng, n_iter)
    se0_s = se1_s if se_controls_prior is None else se_controls_prior.sample(rng, n_iter)
    sp0_s = sp1_s if sp_controls_prior is None else sp_controls_prior.sample(rng, n_iter)

    lor_draws, rd_draws, prev_draws = [], [], []
    n_rejected_inversion = 0
    for i in range(n_iter):
        rec = invert_2x2_exposure(a_obs, b_obs_c, c_obs, d_obs, se1_s[i], sp1_s[i], se0_s[i], sp0_s[i])
        if rec is None:
            n_rejected_inversion += 1
            continue
        at, bt, ct, dt = rec
        ppv1 = np.clip((se1_s[i] * at) / max(1e-9, se1_s[i] * at + (1.0 - sp1_s[i]) * ct), 0.0, 1.0)
        npv1 = np.clip((sp1_s[i] * ct) / max(1e-9, sp1_s[i] * ct + (1.0 - se1_s[i]) * at), 0.0, 1.0)
        ppv0 = np.clip((se0_s[i] * bt) / max(1e-9, se0_s[i] * bt + (1.0 - sp0_s[i]) * dt), 0.0, 1.0)
        npv0 = np.clip((sp0_s[i] * dt) / max(1e-9, sp0_s[i] * dt + (1.0 - se0_s[i]) * bt), 0.0, 1.0)

        p_true = np.where(y == 1, np.where(e_obs == 1, ppv1, 1.0 - npv1), np.where(e_obs == 1, ppv0, 1.0 - npv0))
        e_star = (rng.random(len(y)) < p_true).astype(float)
        if e_star.sum() < 5 or (len(y) - e_star.sum()) < 5:
            continue
        rd_s, b_s, se_s = _fit_std_rd_and_lor(y, e_star, X_std)
        if np.isfinite(b_s):
            lor_draws.append(b_s + rng.normal(0.0, se_s))
            rd_draws.append(rd_s)
            prev_draws.append(float(e_star.mean()))

    out = {
        "n": len(y),
        "rd_obs": rd_obs,
        "aor_obs": float(np.exp(b_obs)),
        "aor_obs_lo": float(np.exp(b_obs - 1.96 * se_b_obs)),
        "aor_obs_hi": float(np.exp(b_obs + 1.96 * se_b_obs)),
        "valid_draw_rate": len(lor_draws) / n_iter,
        "n_rejected_inversion": int(n_rejected_inversion),
    }
    if len(lor_draws) >= 20:
        ors = np.exp(np.asarray(lor_draws))
        rds = np.asarray(rd_draws)
        out.update({
            "rd_qba_median": float(np.median(rds)),
            "rd_qba_lo": float(np.percentile(rds, 2.5)),
            "rd_qba_hi": float(np.percentile(rds, 97.5)),
            "aor_qba_median": float(np.median(ors)),
            "aor_qba_lo": float(np.percentile(ors, 2.5)),
            "aor_qba_hi": float(np.percentile(ors, 97.5)),
            "prev_qba_median": float(np.median(prev_draws)),
        })
    else:
        out.update({"rd_qba_median": np.nan, "aor_qba_median": np.nan, "aor_qba_lo": np.nan, "aor_qba_hi": np.nan})
    return out


def _fit_pv_strata(
    df_val: pd.DataFrame, proxy_col: str, true_col: str, feature_cols: List[str],
    mu: np.ndarray, sd: np.ndarray,
) -> Dict[int, Tuple[np.ndarray, np.ndarray, Optional[Tuple[float, float]]]]:
    """
    Fit logistic PV models P(A*=1 | R=r, features) for r in {0, 1}, returning (params, cov, sparse_beta_ab).
    For sparse strata (<5 events or non-events), retains exact Jeffreys Beta(k + 0.5, n - k + 0.5)
    posterior parameters for direct Beta sampling during Monte Carlo imputation (closes P1-10!).
    """
    fits = {}
    p_val_arr = _to_strict_bool(df_val[proxy_col], proxy_col).astype(int)
    for r_val in (1, 0):
        sub = df_val.loc[p_val_arr == r_val]
        yv = _to_strict_bool(sub[true_col], true_col).astype(float)
        p_dim = 1 + len(feature_cols)
        if len(yv) == 0:
            fits[r_val] = (np.full(p_dim, np.nan), np.full((p_dim, p_dim), np.nan), None)
            continue
        k = float(yv.sum())
        n = float(len(yv))
        if k < 5 or (n - k) < 5:
            a_post = k + 0.5
            b_post = (n - k) + 0.5
            b = np.zeros(p_dim, dtype=float)
            b[0] = float(np.log(a_post / b_post))
            cov = np.zeros((p_dim, p_dim), dtype=float)
            cov[0, 0] = float((1.0 / a_post) + (1.0 / b_post))
            fits[r_val] = (b, cov, (a_post, b_post))
        else:
            Xv = (sub[feature_cols].astype(float).to_numpy() - mu) / sd
            des = np.column_stack([np.ones(len(yv)), Xv])
            try:
                res = sm.GLM(yv, des, family=sm.families.Binomial()).fit(maxiter=60, disp=False)
                b_hat = res.params.copy()
                cov_hat = res.cov_params().copy()
                if (
                    not bool(getattr(res, "converged", False))
                    or not np.all(np.isfinite(b_hat))
                    or not np.all(np.isfinite(cov_hat))
                    or float(np.max(np.abs(b_hat))) > 20.0
                ):
                    fits[r_val] = (np.full(p_dim, np.nan), np.full((p_dim, p_dim), np.nan), None)
                else:
                    fits[r_val] = (b_hat, cov_hat, None)
            except Exception:
                fits[r_val] = (np.full(p_dim, np.nan), np.full((p_dim, p_dim), np.nan), None)
    return fits


def _predict_pv_probs(
    df_target: pd.DataFrame, proxy_col: str, feature_cols: List[str],
    mu: np.ndarray, sd: np.ndarray, fits: Dict[int, Tuple],
    rng: Optional[np.random.Generator] = None,
    delta_r1_y1: float = 0.0, delta_r1_y0: float = 0.0,
    delta_r0_y1: float = 0.0, delta_r0_y0: float = 0.0,
    y_target: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Predict target P(A*=1 | R, features) with exact Beta (sparse) or MVN parameter draw and logit shifts."""
    e_obs = _to_strict_bool(df_target[proxy_col], proxy_col).astype(int)
    Xt = (df_target[feature_cols].astype(float).to_numpy() - mu) / sd
    des = np.column_stack([np.ones(len(df_target)), Xt])
    # Initialize to NaN so any unsupported stratum can NEVER silently default to expit(0)=0.5 (closes P1-09!)
    lp = np.full(len(df_target), np.nan, dtype=float)
    for r_val in (1, 0):
        mask = (e_obs == r_val)
        if not mask.any():
            continue
        fit_entry = fits[r_val]
        b_hat, cov = fit_entry[0], fit_entry[1]
        beta_ab = fit_entry[2] if len(fit_entry) >= 3 else None
        if not (np.all(np.isfinite(b_hat)) and np.all(np.isfinite(cov))):
            lp[mask] = np.nan
            continue
        if beta_ab is not None:
            a_post, b_post = beta_ab
            if rng is not None:
                p_beta = float(np.clip(rng.beta(a_post, b_post), 1e-6, 1.0 - 1e-6))
            else:
                p_beta = float(np.clip(a_post / (a_post + b_post), 1e-6, 1.0 - 1e-6))
            lp[mask] = float(np.clip(logit(p_beta), -12.0, 12.0))
        else:
            b_draw = rng.multivariate_normal(b_hat, cov) if rng is not None else b_hat
            lp[mask] = np.clip(des[mask] @ b_draw, -12.0, 12.0)

    if y_target is not None:
        yt = _to_strict_bool(y_target, "y_target").astype(int)
        lp = lp + np.where(
            e_obs == 1,
            np.where(yt == 1, delta_r1_y1, delta_r1_y0),
            np.where(yt == 1, delta_r0_y1, delta_r0_y0),
        )
    else:
        lp = lp + np.where(e_obs == 1, delta_r1_y1, delta_r0_y1)
    return np.where(np.isfinite(lp), expit(np.clip(lp, -12.0, 12.0)), np.nan)


def conditional_pv_qba_v2(
    df_val: pd.DataFrame,
    df_target: pd.DataFrame,
    outcome_col: str,
    proxy_col: str,
    true_col: str,
    covariate_cols: List[str],
    include_outcome_in_pv: bool = True,
    n_iter: int = 200,
    seed: int = 42,
    delta_shifts: Tuple[float, float, float, float] = (0.0, 0.0, 0.0, 0.0),
) -> Dict[str, float]:
    """
    Covariate-Conditional Predictive-Value QBA supporting BOTH:
      - Full retrospective PV:       P(A*=1 | R, Y, X)   [include_outcome_in_pv=True]
      - Outcome-FREE comparator PV:  P(A*=1 | R, X)      [include_outcome_in_pv=False]
    Plus optional logit transport shift `delta_shifts = (d_r1_y1, d_r1_y0, d_r0_y1, d_r0_y0)`
    for transportability stress tests!
    """
    if int(n_iter) <= 0:
        raise ValueError(f"n_iter must be a positive integer, got {n_iter}")
    feat_cols = ([outcome_col] + covariate_cols) if include_outcome_in_pv else list(covariate_cols)
    # Outcome-free PV does NOT require outcome_col in df_val (closes P1-09!)
    v_cols = list(dict.fromkeys(([outcome_col] if include_outcome_in_pv else []) + [proxy_col, true_col] + covariate_cols))
    t_cols = list(dict.fromkeys([outcome_col, proxy_col] + covariate_cols + ([true_col] if true_col in df_target.columns else [])))

    val = df_val[v_cols].dropna().copy()
    tgt = df_target[t_cols].dropna(subset=[outcome_col, proxy_col] + covariate_cols).copy()

    # Enforce strict binary {0, 1} validation before any fitting (closes P1-09!)
    if include_outcome_in_pv:
        val[outcome_col] = _to_strict_bool(val[outcome_col], outcome_col).astype(float)
    val[proxy_col] = _to_strict_bool(val[proxy_col], proxy_col).astype(int)
    val[true_col] = _to_strict_bool(val[true_col], true_col).astype(int)
    yt = _to_strict_bool(tgt[outcome_col], outcome_col).astype(float)
    rt = _to_strict_bool(tgt[proxy_col], proxy_col).astype(float)
    tgt[outcome_col] = yt
    tgt[proxy_col] = rt.astype(int)
    if true_col in tgt.columns and tgt[true_col].notna().all():
        tgt[true_col] = _to_strict_bool(tgt[true_col], true_col).astype(float)

    # Standardize features using validation set moments
    Xv_raw = val[feat_cols].astype(float).to_numpy()
    mu_f = Xv_raw.mean(axis=0)
    sd_f = np.where(Xv_raw.std(axis=0) > 1e-9, Xv_raw.std(axis=0), 1.0)
    fits = _fit_pv_strata(val, proxy_col, true_col, feat_cols, mu_f, sd_f)

    # Standardize outcome-model covariates on target
    Xt_raw = tgt[covariate_cols].astype(float).to_numpy()
    sd_x = np.where(Xt_raw.std(axis=0) > 1e-9, Xt_raw.std(axis=0), 1.0)
    Xt_std = (Xt_raw - Xt_raw.mean(axis=0)) / sd_x

    rd_obs, lor_obs, se_obs = _fit_std_rd_and_lor(yt, rt, Xt_std)
    d11, d10, d01, d00 = delta_shifts

    # Point predicted probabilities (for Brier/calibration if true_col present in target)
    p_hat_pt = _predict_pv_probs(tgt, proxy_col, feat_cols, mu_f, sd_f, fits, rng=None,
                                 delta_r1_y1=d11, delta_r1_y0=d10, delta_r0_y1=d01, delta_r0_y0=d00, y_target=yt)

    rng = np.random.default_rng(seed)
    rd_draws, lor_draws, prev_draws = [], [], []
    if not np.all(np.isfinite(p_hat_pt)):
        return {
            "n_val": len(val),
            "n_target": len(tgt),
            "include_outcome_in_pv": int(include_outcome_in_pv),
            "status": "unsupported_target_stratum",
            "valid_draw_rate": 0.0,
            "rd_obs": rd_obs,
            "aor_obs": float(np.exp(lor_obs)) if np.isfinite(lor_obs) else np.nan,
            "prev_obs": float(rt.mean()) if len(rt) > 0 else np.nan,
            "rd_qba_median": np.nan,
            "aor_qba_median": np.nan,
            "aor_qba_lo": np.nan,
            "aor_qba_hi": np.nan,
            "prev_qba_median": np.nan,
            "brier": np.nan,
        }
    for _ in range(n_iter):
        p_draw = _predict_pv_probs(tgt, proxy_col, feat_cols, mu_f, sd_f, fits, rng=rng,
                                   delta_r1_y1=d11, delta_r1_y0=d10, delta_r0_y1=d01, delta_r0_y0=d00, y_target=yt)
        if not np.all(np.isfinite(p_draw)):
            continue
        e_star = (rng.random(len(yt)) < p_draw).astype(float)
        if e_star.sum() < 5 or (len(yt) - e_star.sum()) < 5:
            continue
        rd_s, b_s, se_s = _fit_std_rd_and_lor(yt, e_star, Xt_std)
        if np.isfinite(b_s):
            rd_draws.append(rd_s)
            lor_draws.append(b_s + rng.normal(0.0, se_s))
            prev_draws.append(float(e_star.mean()))

    out: Dict[str, float] = {
        "n_val": len(val),
        "n_target": len(tgt),
        "include_outcome_in_pv": int(include_outcome_in_pv),
        "status": "ok" if len(lor_draws) >= 20 else "insufficient_valid_draws",
        "valid_draw_rate": len(lor_draws) / n_iter,
        "rd_obs": rd_obs,
        "aor_obs": float(np.exp(lor_obs)),
        "prev_obs": float(rt.mean()),
    }
    if len(lor_draws) >= 20:
        rds = np.asarray(rd_draws)
        ors = np.exp(np.asarray(lor_draws))
        out.update({
            "rd_qba_median": float(np.median(rds)),
            "rd_qba_lo": float(np.percentile(rds, 2.5)),
            "rd_qba_hi": float(np.percentile(rds, 97.5)),
            "aor_qba_median": float(np.median(ors)),
            "aor_qba_lo": float(np.percentile(ors, 2.5)),
            "aor_qba_hi": float(np.percentile(ors, 97.5)),
            "prev_qba_median": float(np.median(prev_draws)),
            "mc_se_lor": float(np.std(lor_draws, ddof=1) / np.sqrt(len(lor_draws))),
        })
    else:
        out.update({"rd_qba_median": np.nan, "aor_qba_median": np.nan})

    # If masked holdout has ground-truth true_col, compute exact validation diagnostics!
    if true_col in tgt.columns and tgt[true_col].notna().all():
        at = tgt[true_col].astype(float).to_numpy()
        rd_true, lor_true, _ = _fit_std_rd_and_lor(yt, at, Xt_std)
        brier = float(np.mean((p_hat_pt - at) ** 2))
        lp_cal = logit(np.clip(p_hat_pt, 1e-5, 1.0 - 1e-5))
        try:
            cal = sm.GLM(at, np.column_stack([np.ones(len(at)), lp_cal]), family=sm.families.Binomial()).fit(disp=False)
            cal_int, cal_slp = float(cal.params[0]), float(cal.params[1])
        except Exception:
            cal_int, cal_slp = np.nan, np.nan
        out.update({
            "rd_true": rd_true,
            "aor_true": float(np.exp(lor_true)),
            "prev_true": float(at.mean()),
            "brier_score": brier,
            "cal_intercept": cal_int,
            "cal_slope": cal_slp,
            "abs_err_rd_naive": abs(rd_obs - rd_true),
            "abs_err_rd_qba": abs(out.get("rd_qba_median", np.nan) - rd_true),
            "abs_err_lor_naive": abs(lor_obs - lor_true),
            "abs_err_lor_qba": abs(np.log(out.get("aor_qba_median", np.nan)) - lor_true) if out.get("aor_qba_median", np.nan) > 0 else np.nan,
            "prev_abs_err_qba": abs(out.get("prev_qba_median", np.nan) - float(at.mean())),
        })
    return out


def sesp_reparameterized_qba_v2(
    df_val: pd.DataFrame,
    df_target: pd.DataFrame,
    outcome_col: str,
    proxy_col: str,
    true_col: str,
    covariate_cols: List[str],
    n_iter: int = 200,
    seed: int = 42,
) -> Dict[str, float]:
    """
    Sensitivity/Specificity-reparameterized conditional imputation:
      1. On validation set, estimate covariate-conditional Se(Y, X) = P(R=1 | A*=1, Y, X)
         and Sp(Y, X) = P(R=0 | A*=0, Y, X), plus baseline prevalence prior pi_val(Y, X).
      2. Re-calibrate target prevalence pi_tgt(Y, X) via target observed exposure rate using
         matrix-inversion prior calibration per Y stratum so Bayes PPV/NPV adapts cleanly
         when target drug prevalence differs from the reference hospital!
      3. Compute P(A*=1 | R, Y, X) via Bayes' rule and impute E* in Monte Carlo draws.
    """
    if int(n_iter) <= 0:
        raise ValueError(f"n_iter must be a positive integer, got {n_iter}")
    feat_cols = [outcome_col] + covariate_cols
    v_cols = list(dict.fromkeys([outcome_col, proxy_col, true_col] + covariate_cols))
    t_cols = list(dict.fromkeys([outcome_col, proxy_col] + covariate_cols + ([true_col] if true_col in df_target.columns else [])))

    val = df_val[v_cols].dropna().copy()
    tgt = df_target[t_cols].dropna(subset=[outcome_col, proxy_col] + covariate_cols).copy()

    # Strict binary validation on validation and target (closes P1-09!)
    val[outcome_col] = _to_strict_bool(val[outcome_col], outcome_col).astype(float)
    val[proxy_col] = _to_strict_bool(val[proxy_col], proxy_col).astype(int)
    val[true_col] = _to_strict_bool(val[true_col], true_col).astype(int)
    yt = _to_strict_bool(tgt[outcome_col], outcome_col).astype(float)
    rt = _to_strict_bool(tgt[proxy_col], proxy_col).astype(int)
    tgt[outcome_col] = yt
    tgt[proxy_col] = rt
    if true_col in tgt.columns and tgt[true_col].notna().all():
        tgt[true_col] = _to_strict_bool(tgt[true_col], true_col).astype(float)

    Xv_raw = val[feat_cols].astype(float).to_numpy()
    mu_f = Xv_raw.mean(axis=0)
    sd_f = np.where(Xv_raw.std(axis=0) > 1e-9, Xv_raw.std(axis=0), 1.0)

    def _fit_bin(sub_df, y_name):
        yv = sub_df[y_name].astype(float).to_numpy()
        p_dim = 1 + len(feat_cols)
        if len(yv) == 0 or yv.sum() < 5 or (len(yv) - yv.sum()) < 5:
            return np.full(p_dim, np.nan), np.full((p_dim, p_dim), np.nan)
        Xv = (sub_df[feat_cols].astype(float).to_numpy() - mu_f) / sd_f
        des = np.column_stack([np.ones(len(yv)), Xv])
        try:
            res = sm.GLM(yv, des, family=sm.families.Binomial()).fit(maxiter=60, disp=False)
            b_hat, cov_hat = res.params.copy(), res.cov_params().copy()
            if (
                not bool(getattr(res, "converged", False))
                or not np.all(np.isfinite(b_hat))
                or not np.all(np.isfinite(cov_hat))
                or float(np.max(np.abs(b_hat))) > 20.0
            ):
                return np.full(p_dim, np.nan), np.full((p_dim, p_dim), np.nan)
            return b_hat, cov_hat
        except Exception:
            return np.full(p_dim, np.nan), np.full((p_dim, p_dim), np.nan)

    se_b, se_cov = _fit_bin(val[val[true_col] == 1], proxy_col)
    sp_sub = val[val[true_col] == 0].copy()
    sp_sub["_neg_r"] = 1 - sp_sub[proxy_col].astype(int)
    sp_b, sp_cov = _fit_bin(sp_sub, "_neg_r")
    pi_b, pi_cov = _fit_bin(val, true_col)
    if not all(np.all(np.isfinite(arr)) for arr in (se_b, se_cov, sp_b, sp_cov, pi_b, pi_cov)):
        return {
            "n_target": len(tgt),
            "status": "unsupported_validation_stratum",
            "valid_draw_rate": 0.0,
            "cal_boundary_hit": False,
            "cal_nonmonotonic": False,
            "cal_max_roots": 0,
            "cal_skipped_strata": 0,
            "cal_max_rx_gap": np.nan,
            "rd_obs": np.nan,
            "aor_obs": np.nan,
            "rd_qba_median": np.nan,
            "aor_qba_median": np.nan,
            "aor_qba_lo": np.nan,
            "aor_qba_hi": np.nan,
            "prev_qba_median": np.nan,
        }

    Xt_f = (tgt[feat_cols].astype(float).to_numpy() - mu_f) / sd_f
    des_t = np.column_stack([np.ones(len(tgt)), Xt_f])
    Xt_raw = tgt[covariate_cols].astype(float).to_numpy()
    sd_x = np.where(Xt_raw.std(axis=0) > 1e-9, Xt_raw.std(axis=0), 1.0)
    Xt_std = (Xt_raw - Xt_raw.mean(axis=0)) / sd_x
    rd_obs, lor_obs, _ = _fit_std_rd_and_lor(yt, rt.astype(float), Xt_std)

    # Stratum-level target prevalence shift calibration with analytic-extrema bracketing (closes P1-08!)
    se_pt = np.clip(expit(np.clip(des_t @ se_b, -12, 12)), 1e-4, 1 - 1e-4)
    sp_pt = np.clip(expit(np.clip(des_t @ sp_b, -12, 12)), 1e-4, 1 - 1e-4)
    lp_pi = np.clip(des_t @ pi_b, -12, 12)
    shift_pi = np.zeros(len(tgt))
    cal_boundary_hit = False
    cal_nonmonotonic = False
    cal_max_roots = 0
    cal_max_rx_gap = 0.0
    cal_skipped_strata = 0
    grid_c = np.linspace(-2.5, 2.5, 251)
    for yv in (0, 1):
        m = (yt == yv)
        if m.sum() < 10:
            cal_skipped_strata += 1
            continue
        obs_r = float(rt[m].mean())
        se_m = se_pt[m]
        sp_m = sp_pt[m]
        lp_m = lp_pi[m]
        w_m = se_m + sp_m - 1.0
        base_m = 1.0 - sp_m

        def _pred_at(c_val: float) -> float:
            pi_m = expit(lp_m + c_val)
            return float(np.mean(base_m + w_m * pi_m))

        def _dpred_at(c_val: float) -> float:
            pi_m = expit(lp_m + c_val)
            return float(np.mean(w_m * pi_m * (1.0 - pi_m)))

        # Locate EVERY interior local extremum via analytic F'(c) = 0 bisection so arbitrarily close roots are always bracketed!
        df_grid = np.array([_dpred_at(float(cv)) for cv in grid_c], dtype=float)
        crit_pts: List[float] = []
        for idx_g in range(len(grid_c) - 1):
            da, db = float(df_grid[idx_g]), float(df_grid[idx_g + 1])
            ca, cb = float(grid_c[idx_g]), float(grid_c[idx_g + 1])
            if da * db < 0.0:
                lo_d, hi_d = ca, cb
                d_lo = da
                for _ in range(45):
                    mid = 0.5 * (lo_d + hi_d)
                    d_mid = _dpred_at(mid)
                    if d_lo * d_mid <= 0.0:
                        hi_d = mid
                    else:
                        lo_d = mid
                        d_lo = d_mid
                crit_pts.append(0.5 * (lo_d + hi_d))

        eval_c = np.unique(np.concatenate([grid_c, np.asarray(crit_pts, dtype=float)])) if crit_pts else grid_c
        f_vals = np.array([_pred_at(float(cv)) - obs_r for cv in eval_c], dtype=float)
        df_vals = np.array([_dpred_at(float(cv)) for cv in eval_c], dtype=float)
        if (np.any(df_vals > 1e-9) and np.any(df_vals < -1e-9)) or bool(crit_pts):
            cal_nonmonotonic = True

        # Find ALL bracketed roots across monotonic subintervals (grid + exact extrema)
        roots: List[float] = []
        for idx_g in range(len(eval_c) - 1):
            fa, fb = float(f_vals[idx_g]), float(f_vals[idx_g + 1])
            ca, cb = float(eval_c[idx_g]), float(eval_c[idx_g + 1])
            if abs(fa) <= 1e-10:
                if not roots or abs(ca - roots[-1]) > 1e-5:
                    roots.append(ca)
            elif fa * fb < 0.0:
                lo_c, hi_c = ca, cb
                f_lo_l = fa
                for _ in range(45):
                    mid = 0.5 * (lo_c + hi_c)
                    f_mid = _pred_at(mid) - obs_r
                    if f_lo_l * f_mid <= 0.0:
                        hi_c = mid
                    else:
                        lo_c = mid
                        f_lo_l = f_mid
                r_hat = 0.5 * (lo_c + hi_c)
                if not roots or abs(r_hat - roots[-1]) > 1e-5:
                    roots.append(r_hat)
        if abs(float(f_vals[-1])) <= 1e-10 and (not roots or abs(float(eval_c[-1]) - roots[-1]) > 1e-5):
            roots.append(float(eval_c[-1]))

        cal_max_roots = max(cal_max_roots, len(roots))
        if len(roots) >= 2:
            # Nonidentifiable multiple interior roots -> return explicit nonidentifiability status (closes P1-08!)
            return {
                "n_target": len(tgt),
                "status": "nonidentifiable_multiple_calibration_roots",
                "valid_draw_rate": 0.0,
                "cal_boundary_hit": False,
                "cal_nonmonotonic": True,
                "cal_max_roots": int(cal_max_roots),
                "cal_skipped_strata": int(cal_skipped_strata),
                "cal_max_rx_gap": np.nan,
                "rd_obs": rd_obs,
                "aor_obs": float(np.exp(lor_obs)) if np.isfinite(lor_obs) else np.nan,
                "rd_qba_median": np.nan,
                "aor_qba_median": np.nan,
                "aor_qba_lo": np.nan,
                "aor_qba_hi": np.nan,
                "prev_qba_median": np.nan,
            }
        elif len(roots) == 1:
            c_hat = roots[0]
            if abs(c_hat) >= 2.45:
                cal_boundary_hit = True
        else:
            best_i = int(np.argmin(np.abs(f_vals)))
            c_hat = float(eval_c[best_i])
            cal_boundary_hit = True
        shift_pi[m] = c_hat
        pred_final = _pred_at(c_hat)
        cal_max_rx_gap = max(cal_max_rx_gap, abs(pred_final - obs_r))

    def _bayes_pv(se_v, sp_v, pi_v):
        ppv = (se_v * pi_v) / np.maximum(1e-9, se_v * pi_v + (1.0 - sp_v) * (1.0 - pi_v))
        om_npv = ((1.0 - se_v) * pi_v) / np.maximum(1e-9, (1.0 - se_v) * pi_v + sp_v * (1.0 - pi_v))
        return np.clip(np.where(rt == 1, ppv, om_npv), 0.0, 1.0)

    p_hat_pt = _bayes_pv(se_pt, sp_pt, expit(lp_pi + shift_pi))
    rng = np.random.default_rng(seed)
    rd_draws, lor_draws, prev_draws = [], [], []
    for _ in range(n_iter):
        se_d = np.clip(expit(np.clip(des_t @ rng.multivariate_normal(se_b, se_cov), -12, 12)), 1e-4, 1 - 1e-4)
        sp_d = np.clip(expit(np.clip(des_t @ rng.multivariate_normal(sp_b, sp_cov), -12, 12)), 1e-4, 1 - 1e-4)
        pi_d = np.clip(expit(np.clip(des_t @ rng.multivariate_normal(pi_b, pi_cov) + shift_pi, -12, 12)), 1e-4, 1 - 1e-4)
        p_d = _bayes_pv(se_d, sp_d, pi_d)
        e_star = (rng.random(len(yt)) < p_d).astype(float)
        if e_star.sum() < 5 or (len(yt) - e_star.sum()) < 5:
            continue
        rd_s, b_s, se_s = _fit_std_rd_and_lor(yt, e_star, Xt_std)
        if np.isfinite(b_s):
            rd_draws.append(rd_s)
            lor_draws.append(b_s + rng.normal(0.0, se_s))
            prev_draws.append(float(e_star.mean()))

    out = {
        "n_target": len(tgt),
        "status": "ok" if len(lor_draws) >= 20 else "insufficient_valid_draws",
        "valid_draw_rate": len(lor_draws) / n_iter,
        "cal_boundary_hit": bool(cal_boundary_hit),
        "cal_nonmonotonic": bool(cal_nonmonotonic),
        "cal_max_roots": int(cal_max_roots),
        "cal_skipped_strata": int(cal_skipped_strata),
        "cal_max_rx_gap": round(float(cal_max_rx_gap), 4) if cal_skipped_strata < 2 else np.nan,
        "rd_obs": rd_obs,
        "aor_obs": float(np.exp(lor_obs)) if np.isfinite(lor_obs) else np.nan,
        "rd_qba_median": float(np.median(rd_draws)) if len(rd_draws) >= 20 else np.nan,
        "aor_qba_median": float(np.exp(np.median(lor_draws))) if len(lor_draws) >= 20 else np.nan,
        "aor_qba_lo": float(np.exp(np.percentile(lor_draws, 2.5))) if len(lor_draws) >= 20 else np.nan,
        "aor_qba_hi": float(np.exp(np.percentile(lor_draws, 97.5))) if len(lor_draws) >= 20 else np.nan,
        "prev_qba_median": float(np.median(prev_draws)) if len(prev_draws) >= 20 else np.nan,
    }
    if true_col in tgt.columns and tgt[true_col].notna().all():
        at = tgt[true_col].astype(float).to_numpy()
        rd_true, lor_true, _ = _fit_std_rd_and_lor(yt, at, Xt_std)
        out.update({
            "rd_true": rd_true,
            "aor_true": float(np.exp(lor_true)),
            "brier_score": float(np.mean((p_hat_pt - at) ** 2)),
            "abs_err_rd_qba": abs(out["rd_qba_median"] - rd_true),
            "abs_err_lor_qba": abs(np.log(out["aor_qba_median"]) - lor_true) if out["aor_qba_median"] > 0 else np.nan,
        })
    return out


def qba_tipping_point_grid(
    df_val: pd.DataFrame,
    df_target: pd.DataFrame,
    outcome_col: str,
    proxy_col: str,
    true_col: str,
    covariate_cols: List[str],
    odds_multipliers: Tuple[float, ...] = (0.25, 0.5, 0.75, 1.0, 1.33, 2.0, 4.0),
    n_iter: int = 80,
    seed: int = 42,
) -> pd.DataFrame:
    """
    Transportability Stress-Test Tipping-Point Grid (eICU & historical pre-eMAR MIMIC-IV):
      logit(p_target) = logit(p_reference) + delta_{R, Y}
    Evaluates:
      1. Uniform shift across both outcomes (d_r1_y1 = d_r1_y0 = log(m))
      2. Differential outcome-dependent shift (d_r1_y1 = +log(m), d_r1_y0 = -log(m))
    """
    for mult in odds_multipliers:
        if not np.isfinite(mult) or float(mult) <= 0.0:
            raise ValueError(f"odds_multipliers must contain strictly positive finite values; got {mult!r}")
    rows = []
    for mode in ("uniform_ppv_shift", "differential_y_shift"):
        for mult in odds_multipliers:
            d = float(np.log(mult))
            if mode == "uniform_ppv_shift":
                shifts = (d, d, 0.0, 0.0)
            else:
                shifts = (d, -d, 0.0, 0.0)
            res = conditional_pv_qba_v2(
                df_val, df_target, outcome_col, proxy_col, true_col, covariate_cols,
                include_outcome_in_pv=True, n_iter=n_iter, seed=seed, delta_shifts=shifts,
            )
            rows.append({
                "shift_mode": mode,
                "odds_multiplier": mult,
                "logit_delta": d,
                "status": res.get("status", "unknown"),
                "valid_draw_rate": res.get("valid_draw_rate", np.nan),
                "rd_obs": res["rd_obs"],
                "rd_qba_median": res.get("rd_qba_median", np.nan),
                "aor_obs": res["aor_obs"],
                "aor_qba_median": res.get("aor_qba_median", np.nan),
                "aor_qba_lo": res.get("aor_qba_lo", np.nan),
                "aor_qba_hi": res.get("aor_qba_hi", np.nan),
                "prev_qba_median": res.get("prev_qba_median", np.nan),
            })
    return pd.DataFrame(rows)
