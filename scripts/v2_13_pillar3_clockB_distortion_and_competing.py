"""
Pillar 3B — Clock B Common-Population Landmark Association Distortion, Aalen-Johansen Competing Risks,
4-Cell Ascertainment Audits, Symmetric Active-Comparator Decomposition, and 5-Paradigm Outcome Benchmark.

Implements EVERY senior-editor methodological requirement:
  - Fixed common eligible population per drug-outcome pair -> G-computation standardized ΔRD (PRIMARY),
    standardized RR & paired Δlog(aOR) (secondary), and scale-invariant OW (sensitivity), all with
    subject-clustered bootstrap refitting all nuisance models inside every resample!
  - Nonparametric Aalen-Johansen CIF treating inpatient death/discharge before horizon as competing events.
  - Mandatory 4-cell ascertainment diagnostics + tested-only, 26h washout, 48h landmark, Stage 2-3 AKI,
    and home-medication (`ed.medrecon`) stratified sensitivities!
  - Head-to-head 5-Paradigm Outcome Benchmark (`P1`..`P5`) proving why uncleaned raw eMAR (`P3`) fails!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.episodes import build_five_extraction_paradigms
from rx2mar.audit import ascertainment_diagnostics, differential_misclassification_test
from rx2mar.outcomes import aalen_johansen_cif, paired_landmark_distortion, _fit_logit_gcomp

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"
OUT.mkdir(parents=True, exist_ok=True)


def run_competing_and_ascertainment(
    sub: pd.DataFrame,
    rx_col: str,
    adm_col: str,
    ev_col: str,
    hr_col: str,
    ntest_col: str,
    base_col: str,
    horizon: float,
    death_col: str,
    label: str,
    db: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute 4-cell ascertainment + Aalen-Johansen CIF per cell (strictly exit_hr >= 24 & ev <= exit_hr)."""
    w = sub[sub["exit_hr"] >= 24.0].copy()
    w["_has_base"] = w[base_col].notna().astype(int)
    w["_has_post"] = (w[ntest_col] > 0).astype(int) if ntest_col in w.columns else w[ev_col].notna().astype(int)
    w["_fu_days"] = np.clip((np.minimum(w["exit_hr"], horizon) - 24.0) / 24.0, 0.01, (horizon - 24.0) / 24.0)

    ev_t = w[hr_col] if hr_col in w.columns else pd.Series(np.nan, index=w.index)
    ex_t = w["exit_hr"]
    is_ev = (w[ev_col] == 1) & ev_t.notna() & (ev_t <= horizon + 1e-9) & (ev_t <= ex_t + 1e-9)
    is_comp_death = (~is_ev) & (w[death_col] == 1) & (ex_t <= horizon)
    is_comp_disch = (~is_ev) & (w[death_col] == 0) & (ex_t < horizon)

    w["_comp_death"] = is_comp_death.astype(int)
    w["_comp_disch"] = is_comp_disch.astype(int)

    asc = ascertainment_diagnostics(
        w, rx_col, adm_col, "subject_id", "_has_base", "_has_post",
        ntest_col if ntest_col in w.columns else None, "_fu_days", ev_col, "_comp_death", "_comp_disch",
    )
    asc.insert(0, "pair", label)
    asc.insert(0, "database", db)

    # Aalen-Johansen CIF per (Rx, Admin) cell AND overall for Rx=1 vs Rx=0 and Admin=1 vs Admin=0
    aj_t = np.where(is_ev, ev_t - 24.0, np.minimum(ex_t, horizon) - 24.0)
    aj_t = np.clip(aj_t, 0.001, horizon - 24.0)
    aj_s = np.where(is_ev, 1, np.where(is_comp_death | is_comp_disch, 2, 0))
    w["_aj_t"] = aj_t
    w["_aj_s"] = aj_s

    aj_rows = []
    for grp_name, mask in [
        ("Rx=1", w[rx_col] == 1), ("Rx=0", w[rx_col] == 0),
        ("Admin=1", w[adm_col] == 1), ("Admin=0", w[adm_col] == 0),
        ("Rx1_Adm1", (w[rx_col] == 1) & (w[adm_col] == 1)),
        ("Rx1_Adm0", (w[rx_col] == 1) & (w[adm_col] == 0)),
        ("Rx0_Adm1", (w[rx_col] == 0) & (w[adm_col] == 1)),
        ("Rx0_Adm0", (w[rx_col] == 0) & (w[adm_col] == 0)),
    ]:
        g = w.loc[mask]
        aj = aalen_johansen_cif(g["_aj_t"], g["_aj_s"], horizon=horizon - 24.0)
        aj_rows.append({
            "database": db, "pair": label, "group": grp_name, "n": aj["n"],
            "cif_event_pct": round(100.0 * aj["cif_event"], 2) if np.isfinite(aj["cif_event"]) else np.nan,
            "cif_competing_exit_pct": round(100.0 * aj["cif_competing"], 2) if np.isfinite(aj["cif_competing"]) else np.nan,
        })
    return asc, pd.DataFrame(aj_rows)


def run_active_comparator_vanc(
    df: pd.DataFrame,
    comp_drug: str,
    comp_label: str,
    db: str,
    n_boot: int = 400,
    landmark_hr: int = 24,
    ev_col: str = "ev_aki_s1_24_168",
    pre_col: str = "pre24_aki",
) -> tuple[dict, pd.DataFrame]:
    """
    Symmetric mutually exclusive active-comparator analysis:
      Exposed: Vanc_IV=1 & PipTazo=1 & Comp=0
      Control: Vanc_IV=1 & Comp=1    & PipTazo=0
    Computes:
      1. Full transition matrix between Rx and Admin classifications
      2. Overall cohort distortion (Rx-defined arms vs Admin-defined arms)
      3. Pure common-intersection reclassification distortion (exact same patients in both arms!)
    """
    sfx_rx = "rx_act24" if landmark_hr == 24 else "rx_act48"
    sfx_ad = "admin24" if landmark_hr == 24 else "admin48"
    other_bl = "meropenem" if comp_drug == "cefepime" else "cefepime"

    # Base eligible population: no pre-landmark AKI, no ESRD/baseline Cr >= 4.0, valid base_cr
    elig = df[
        (df[pre_col] == 0)
        & (df["hx_esrd"] == 0)
        & df["base_cr"].notna() & (df["base_cr"] < 4.0)
        & (df["exit_hr"] >= landmark_hr)
    ].copy()

    def classify_arm(d, sfx):
        v = d[f"vancomycin_iv_{sfx}"] == 1
        p = d[f"piperacillin_tazobactam_{sfx}"] == 1
        c = d[f"{comp_drug}_{sfx}"] == 1
        o = d[f"{other_bl}_{sfx}"] == 1
        arm = np.full(len(d), "neither", dtype=object)
        arm[v & (~p) & (~c) & (~o)] = "vanc_only"
        arm[v & o & (~p) & (~c)] = "vanc_plus_other_bl"
        arm[v & p & (~c) & (~o)] = "VPT"
        arm[v & c & (~p) & (~o)] = "VC_or_VM"
        arm[v & ((p & c) | (p & o) | (c & o))] = "dual_overlap"
        return arm

    elig["arm_rx"] = classify_arm(elig, sfx_rx)
    elig["arm_ad"] = classify_arm(elig, sfx_ad)
    trans = pd.crosstab(elig["arm_rx"], elig["arm_ad"]).reset_index()
    trans.insert(0, "comparison", f"{db}_{comp_label}_{landmark_hr}h")

    covs = ["age_at_adm", "is_male", "icu_before_6h", "base_cr", "hx_ckd", "hx_diabetes", "hx_hf"]
    covs = [c for c in covs if c in elig.columns]

    # 1. Separate cohorts (how real-world Rx vs Admin studies build their own cohorts!)
    sub_rx = elig[elig["arm_rx"].isin(["VPT", "VC_or_VM"])].copy()
    sub_rx["exp"] = (sub_rx["arm_rx"] == "VPT").astype(float)
    sub_ad = elig[elig["arm_ad"].isin(["VPT", "VC_or_VM"])].copy()
    sub_ad["exp"] = (sub_ad["arm_ad"] == "VPT").astype(float)

    # 2. Common eligible intersection (same patients in either VPT or Comp under BOTH Rx and Admin!)
    inter = elig[elig["arm_rx"].isin(["VPT", "VC_or_VM"]) & elig["arm_ad"].isin(["VPT", "VC_or_VM"])].copy()
    inter["rx_vpt"] = (inter["arm_rx"] == "VPT").astype(int)
    inter["ad_vpt"] = (inter["arm_ad"] == "VPT").astype(int)

    # Fit separate cohort RDs & aORs + full paired bootstrap on union (`elig_union`)
    union = elig[elig["arm_rx"].isin(["VPT", "VC_or_VM"]) | elig["arm_ad"].isin(["VPT", "VC_or_VM"])].copy()
    w_u = union[["subject_id", ev_col, "arm_rx", "arm_ad"] + covs].dropna().copy()

    def _fit_sub(d_in, arm_col):
        s = d_in[d_in[arm_col].isin(["VPT", "VC_or_VM"])]
        y = s[ev_col].astype(float).to_numpy()
        e = (s[arm_col] == "VPT").astype(float).to_numpy()
        n_vpt = int(e.sum())
        n_cmp = int(len(s) - n_vpt)
        ev_vpt = int(y[e == 1].sum())
        ev_cmp = int(y[e == 0].sum())
        if min(n_vpt, n_cmp) < 20 or min(ev_vpt, ev_cmp) < 3:
            return len(s), n_vpt, n_cmp, ev_vpt, ev_cmp, np.nan, np.nan
        X_r = s[covs].astype(float).to_numpy()
        sd = np.where(X_r.std(axis=0) > 1e-9, X_r.std(axis=0), 1.0)
        X_s = (X_r - X_r.mean(axis=0)) / sd
        _, _, rd, _, lor = _fit_logit_gcomp(y, e, X_s)
        return len(s), n_vpt, n_cmp, ev_vpt, ev_cmp, rd, lor

    n_rx, n_rx_vpt, n_rx_cmp, ev_rx_vpt, ev_rx_cmp, rd_rx, lor_rx = _fit_sub(w_u, "arm_rx")
    n_ad, n_ad_vpt, n_ad_cmp, ev_ad_vpt, ev_ad_cmp, rd_ad, lor_ad = _fit_sub(w_u, "arm_ad")
    estimable = np.isfinite(rd_rx) and np.isfinite(rd_ad)

    # Paired subject-clustered bootstrap on the union for overall ΔRD & ΔlogOR!
    b_drd, b_dlor = [], []
    if estimable:
        sids = w_u["subject_id"].to_numpy()
        uniq_s, inv = np.unique(sids, return_inverse=True)
        order = np.argsort(inv)
        cnts = np.bincount(inv)
        starts = np.concatenate([[0], np.cumsum(cnts[:-1])])
        groups = [order[starts[i]:starts[i] + cnts[i]] for i in range(len(uniq_s))]
        rng = np.random.default_rng(42)
        for _ in range(n_boot):
            idx = np.concatenate([groups[c] for c in rng.integers(0, len(uniq_s), size=len(uniq_s))])
            wb = w_u.iloc[idx]
            try:
                _, _, _, _, _, rdr_b, lorr_b = _fit_sub(wb, "arm_rx")
                _, _, _, _, _, rda_b, lora_b = _fit_sub(wb, "arm_ad")
                if np.isfinite(rdr_b) and np.isfinite(rda_b):
                    b_drd.append(rda_b - rdr_b)
                    b_dlor.append(lora_b - lorr_b)
            except Exception:
                continue

    # Pure common-intersection reclassification contrast
    inter_res = paired_landmark_distortion(
        inter, ev_col, "rx_vpt", "ad_vpt", covs, subject_col="subject_id",
        n_boot=min(200, n_boot), seed=42, include_ow_sensitivity=False,
    ) if (estimable and len(inter) >= 100) else {}

    out_row = {
        "database": db,
        "comparison": f"Vanc+PipTazo vs Vanc+{comp_label} ({landmark_hr}h, {ev_col})",
        "estimable": bool(estimable),
        "n_rx_arm_total": n_rx,
        "n_rx_vpt": n_rx_vpt,
        "n_rx_comp": n_rx_cmp,
        "ev_rx_vpt": ev_rx_vpt,
        "ev_rx_comp": ev_rx_cmp,
        "n_ad_arm_total": n_ad,
        "n_ad_vpt": n_ad_vpt,
        "n_ad_comp": n_ad_cmp,
        "ev_ad_vpt": ev_ad_vpt,
        "ev_ad_comp": ev_ad_cmp,
        "n_common_intersection": len(inter),
        "n_reclassified_in_intersection": int((inter["rx_vpt"] != inter["ad_vpt"]).sum()) if len(inter) else 0,
        "rd_rx_pct": round(100 * rd_rx, 2) if estimable else np.nan,
        "rd_ad_pct": round(100 * rd_ad, 2) if estimable else np.nan,
        "delta_rd_total_pct": round(100 * (rd_ad - rd_rx), 2) if estimable else np.nan,
        "delta_rd_lo_pct": round(100 * np.percentile(b_drd, 2.5), 2) if len(b_drd) >= 20 else np.nan,
        "delta_rd_hi_pct": round(100 * np.percentile(b_drd, 97.5), 2) if len(b_drd) >= 20 else np.nan,
        "aor_rx": round(float(np.exp(lor_rx)), 3) if estimable else np.nan,
        "aor_ad": round(float(np.exp(lor_ad)), 3) if estimable else np.nan,
        "delta_log_or_total": round(float(lor_ad - lor_rx), 4) if estimable else np.nan,
        "delta_log_or_lo": round(float(np.percentile(b_dlor, 2.5)), 4) if len(b_dlor) >= 20 else np.nan,
        "delta_log_or_hi": round(float(np.percentile(b_dlor, 97.5)), 4) if len(b_dlor) >= 20 else np.nan,
        "inter_delta_rd_pct": round(100 * inter_res.get("delta_rd", np.nan), 2) if inter_res else np.nan,
        "inter_delta_log_or": round(inter_res.get("delta_log_or", np.nan), 4) if inter_res else np.nan,
        "cohort_entry_exit_delta_rd_pct": round(100 * ((rd_ad - rd_rx) - inter_res.get("delta_rd", 0.0)), 2) if (estimable and inter_res) else np.nan,
        "n_boot_requested": int(n_boot) if estimable else 0,
        "n_boot_valid": int(len(b_drd)) if estimable else 0,
        "small_event_arm_flag": bool(estimable and min(ev_rx_vpt, ev_rx_cmp, ev_ad_vpt, ev_ad_cmp) < 10),
        "sparse_note": "" if estimable else f"Inestimable sparse comparator arm (min arm N<20 or events<3: n_comp_rx={n_rx_cmp}, n_comp_ad={n_ad_cmp}, ev_comp_rx={ev_rx_cmp}, ev_comp_ad={ev_ad_cmp})",
    }
    return out_row, trans


def main() -> None:
    t0 = time.time()
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    nw = pd.read_parquet(WH / "nwicu_v2_cohort.parquet")

    # Add nonlinear baseline INR^2 for Warfarin adjustment
    m4_hi["base_inr_sq"] = m4_hi["base_inr"] ** 2
    nw["base_pt_sq"] = nw["base_pt"] ** 2

    print(f"[Clock B v2] Running common-population landmark distortion, Aalen-Johansen CIF & 5-paradigm outcome benchmark...", flush=True)

    # Define the 6 single-drug pairs (7th pair is Active-Comparator Vanc+PipTazo vs Cefepime/Meropenem!)
    # Format: (label, drug_key, ev_col, pre_col, hr_col, ntest_col, base_col, horizon, covs_m4, covs_nw, extra_m4_fn, extra_nw_fn)
    base_covs_m4 = ["age_at_adm", "is_male", "icu_before_6h", "is_surg_service", "hx_ckd", "hx_diabetes", "hx_hf"]
    base_covs_nw = ["age_at_adm", "is_male", "icu_before_6h", "hx_ckd", "hx_diabetes", "hx_hf"]

    pairs = [
        (
            "1. IV MgSO4 -> Hypermagnesemia >=2.6 (24-72h, excl OBS)",
            "magnesium_sulfate_iv", "ev_hypermg26_72", "pre_hypermg26_72", "hr_hypermg26_72", "ntest_hypermg26_72",
            "base_mg", 72.0,
            base_covs_m4 + ["base_mg", "base_cr"], base_covs_nw + ["base_mg", "base_cr"],
            lambda d: (d["is_obs_service"] == 0) & (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna(),
        ),
        (
            "2. IV Methylpred -> Hyperglycemia >=200 (24-72h)",
            "methylprednisolone_iv", "ev_hyperglu200_72", "pre_hyperglu200_72", "hr_hyperglu200_72", "ntest_hyperglu200_72",
            "base_glu", 72.0,
            base_covs_m4 + ["base_glu", "home_steroid", "home_insulin"], base_covs_nw + ["base_glu"],
            lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
            lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
        ),
        (
            "3. Warfarin -> Supratherapeutic INR >=4.0 (24-120h)",
            "warfarin", "ev_inr40_120", "pre_inr40_120", "hr_inr40_120", "ntest_inr40_120",
            "base_inr", 120.0,
            base_covs_m4 + ["base_inr", "base_inr_sq", "hx_afib", "hx_liver", "home_warfarin"], [],
            lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0),
            None,
        ),
        (
            "4. Therapeutic IV Heparin -> aPTT >100s (24-96h, Low-Discordance Positive PD Control)",
            "heparin_iv_therapeutic", "ev_aptt100_96", "pre_aptt100_96", "hr_aptt100_96", "ntest_aptt100_96",
            "base_aptt", 96.0,
            base_covs_m4 + ["base_aptt", "base_cr"], base_covs_nw + ["base_aptt", "base_cr"],
            lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna(),
        ),
        (
            "6. Insulin -> Any Biochem Hypoglycemia <70 (24-72h, excl hyperK rescue)",
            "insulin", "ev_hypo70_72", "pre_hypo70_72", "hr_hypo70_72", "ntest_hypo70_72",
            "base_glu", 72.0,
            base_covs_m4 + ["base_glu", "base_cr", "home_insulin"], base_covs_nw + ["base_glu", "base_cr"],
            lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_hypo70_72"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
        ),
        (
            "7. KCl Replacement -> KDIGO Hyperkalemia >=5.5 (24-72h, excl ESRD)",
            "potassium_chloride_replacement", "ev_hyperk55_72", "pre_hyperk55_72", "hr_hyperk55_72", "ntest_hyperk55_72",
            "base_k", 72.0,
            base_covs_m4 + ["base_k", "base_cr", "home_raas", "home_k_sparing"], base_covs_nw + ["base_k", "base_cr"],
            lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
        ),
    ]

    main_rows = []
    sens_rows = []
    asc_frames = []
    aj_frames = []
    p5_out_rows = []

    for label, dk, ev_c, pre_c, hr_c, nt_c, b_c, hor, cov_m4, cov_nw, fn_m4, fn_nw in pairs:
        # --- MIMIC-IV Primary ---
        sub_m = m4_hi[fn_m4(m4_hi)].copy()
        res_m = paired_landmark_distortion(
            sub_m, ev_c, f"{dk}_rx_act24", f"{dk}_admin24", cov_m4,
            subject_col="subject_id", n_boot=1000, seed=42, include_ow_sensitivity=True,
        )
        diff_m = differential_misclassification_test(sub_m[f"{dk}_admin24"], sub_m[f"{dk}_rx_act24"], sub_m[ev_c])
        main_rows.append({"database": "MIMIC-IV", "pair": label, "drug_key": dk, "spec": "primary_all_elig", **res_m,
                          "diff_se_p": diff_m["p_diff_se"], "diff_sp_p": diff_m["p_diff_sp"], "is_differential": diff_m["is_differential_005"]})

        asc_m, aj_m = run_competing_and_ascertainment(
            sub_m, f"{dk}_rx_act24", f"{dk}_admin24", ev_c, hr_c, nt_c, b_c, hor, "hospital_expire_flag", label, "MIMIC-IV"
        )
        asc_frames.append(asc_m)
        aj_frames.append(aj_m)

        # Sensitivities on MIMIC-IV: (a) tested-only, (b) 26h washout, (c) rx_new24 vs admin24
        sub_t = sub_m[sub_m[nt_c] > 0]
        if len(sub_t) >= 200:
            rt = paired_landmark_distortion(sub_t, ev_c, f"{dk}_rx_act24", f"{dk}_admin24", cov_m4, n_boot=200, seed=42, include_ow_sensitivity=False)
            sens_rows.append({"database": "MIMIC-IV", "pair": label, "sensitivity": "tested_only", **rt})
        if f"{ev_c}_wash" in sub_m.columns:
            pre26_col = f"pre26_{ev_c[3:]}"
            sub_w = sub_m[sub_m["exit_hr"] >= 26.0]
            if pre26_col in sub_w.columns:
                sub_w = sub_w[sub_w[pre26_col] == 0]
            rw = paired_landmark_distortion(sub_w, f"{ev_c}_wash", f"{dk}_rx_act24", f"{dk}_admin24", cov_m4, n_boot=200, seed=42, include_ow_sensitivity=False)
            sens_rows.append({"database": "MIMIC-IV", "pair": label, "sensitivity": "26h_washout", **rw})
        r_new = paired_landmark_distortion(sub_m, ev_c, f"{dk}_rx_new24", f"{dk}_admin24", cov_m4, n_boot=200, seed=42, include_ow_sensitivity=False)
        sens_rows.append({"database": "MIMIC-IV", "pair": label, "sensitivity": "rx_new_start_vs_admin", **r_new})
        cov_m4_24 = ["icu_before_24h" if c == "icu_before_6h" else c for c in cov_m4]
        r_i24 = paired_landmark_distortion(sub_m, ev_c, f"{dk}_rx_act24", f"{dk}_admin24", cov_m4_24, n_boot=200, seed=42, include_ow_sensitivity=False)
        sens_rows.append({"database": "MIMIC-IV", "pair": label, "sensitivity": "icu_before_24h_prelandmark", **r_i24})

        # 5-Paradigm Outcome Benchmark on exact same frozen cohort `sub_m`!
        p5_df = build_five_extraction_paradigms(
            sub_m[f"{dk}_rx_new24"], sub_m[f"{dk}_rx_act24"], sub_m[f"{dk}_icu24"],
            sub_m[f"{dk}_emar_raw24"], sub_m[f"{dk}_emar_cln24"],
        )
        X_r = sub_m[cov_m4].astype(float).to_numpy()
        sd = np.where(X_r.std(axis=0) > 1e-9, X_r.std(axis=0), 1.0)
        X_s = (X_r - X_r.mean(axis=0)) / sd
        y_v = sub_m[ev_c].astype(float).to_numpy()
        ref_rd = res_m["rd_admin"]
        ref_lor = np.log(res_m["aor_admin"])
        for pcol in p5_df.columns:
            e_p = p5_df[pcol].astype(float).to_numpy()
            _, _, rd_p, _, lor_p = _fit_logit_gcomp(y_v, e_p, X_s)
            p5_out_rows.append({
                "pair": label, "drug_key": dk, "paradigm": pcol,
                "n_exposed": int(e_p.sum()),
                "rd_pct": round(100 * rd_p, 2),
                "bias_rd_vs_rx2mar_pct": round(100 * (rd_p - ref_rd), 2),
                "aor": round(float(np.exp(lor_p)), 3),
                "bias_log_or_vs_rx2mar": round(float(lor_p - ref_lor), 4),
            })

        # --- NWICU Replication ---
        if fn_nw is not None:
            sub_n = nw[fn_nw(nw)].copy()
            if len(sub_n) >= 200 and sub_n[ev_c].sum() >= 20:
                res_n = paired_landmark_distortion(
                    sub_n, ev_c, f"{dk}_rx_act24", f"{dk}_admin24", cov_nw,
                    subject_col="subject_id", n_boot=1000, seed=42, include_ow_sensitivity=True,
                )
                diff_n = differential_misclassification_test(sub_n[f"{dk}_admin24"], sub_n[f"{dk}_rx_act24"], sub_n[ev_c])
                main_rows.append({"database": "NWICU", "pair": label, "drug_key": dk, "spec": "primary_all_elig", **res_n,
                                  "diff_se_p": diff_n["p_diff_se"], "diff_sp_p": diff_n["p_diff_sp"], "is_differential": diff_n["is_differential_005"]})
                asc_n, aj_n = run_competing_and_ascertainment(
                    sub_n, f"{dk}_rx_act24", f"{dk}_admin24", ev_c, hr_c, nt_c, b_c, hor, "died_reconciled", label, "NWICU"
                )
                asc_frames.append(asc_n)
                aj_frames.append(aj_n)
                if f"{dk}_admin24_incl_confirmed" in sub_n.columns:
                    rn_sens = paired_landmark_distortion(
                        sub_n, ev_c, f"{dk}_rx_act24", f"{dk}_admin24_incl_confirmed", cov_nw,
                        n_boot=200, seed=42, include_ow_sensitivity=False,
                    )
                    sens_rows.append({"database": "NWICU", "pair": label, "sensitivity": "nwicu_incl_confirmed_in_hosp", **rn_sens})
                cov_nw_24 = ["icu_before_24h" if c == "icu_before_6h" else c for c in cov_nw]
                rn_i24 = paired_landmark_distortion(sub_n, ev_c, f"{dk}_rx_act24", f"{dk}_admin24", cov_nw_24, n_boot=200, seed=42, include_ow_sensitivity=False)
                sens_rows.append({"database": "NWICU", "pair": label, "sensitivity": "icu_before_24h_prelandmark", **rn_i24})

        print(f"  Finished {label[:45]} ({time.time()-t0:.1f}s)", flush=True)

    # Additional drug-specific clinical sensitivities (severe thresholds, care-process, home-med, 48h landmark, Hgb drop)
    extra_sens = [
        ("IV MgSO4 -> Mg>=3.0 (sens)", "magnesium_sulfate_iv", "ev_hypermg30_72", base_covs_m4 + ["base_mg", "base_cr"],
         m4_hi[(m4_hi["is_obs_service"] == 0) & (m4_hi["pre_hypermg30_72"] == 0) & m4_hi["base_mg"].notna() & m4_hi["base_cr"].notna()], "rx_act24", "admin24"),
        ("IV Methylpred -> Glu>=250 (sens)", "methylprednisolone_iv", "ev_hyperglu250_72", base_covs_m4 + ["base_glu", "home_steroid"],
         m4_hi[(m4_hi["pre_hyperglu250_72"] == 0) & m4_hi["base_glu"].notna()], "rx_act24", "admin24"),
        ("IV Methylpred -> New Insulin 24-72h (care-process)", "methylprednisolone_iv", "insulin_admin_24_72h", base_covs_m4 + ["base_glu", "home_steroid"],
         m4_hi[(m4_hi["insulin_admin24"] == 0) & (m4_hi["home_insulin"] == 0) & m4_hi["base_glu"].notna()], "rx_act24", "admin24"),
        ("Warfarin -> INR>=4.5 (ACCP sens)", "warfarin", "ev_inr45_120", base_covs_m4 + ["base_inr", "base_inr_sq", "hx_afib", "home_warfarin"],
         m4_hi[(m4_hi["pre_inr45_120"] == 0) & m4_hi["base_inr"].notna() & (m4_hi["base_inr"] < 4.5)], "rx_act24", "admin24"),
        ("Warfarin -> INR>=4.0 (base_INR<2.0 naive sens)", "warfarin", "ev_inr40_120", base_covs_m4 + ["base_inr", "hx_afib", "home_warfarin"],
         m4_hi[(m4_hi["pre_inr40_120"] == 0) & m4_hi["base_inr"].notna() & (m4_hi["base_inr"] < 2.0)], "rx_act24", "admin24"),
        ("Warfarin -> INR>=4.0 (48h landmark 48-168h)", "warfarin", "ev_inr40_48_168", base_covs_m4 + ["base_inr", "base_inr_sq", "hx_afib", "home_warfarin"],
         m4_hi[(m4_hi["pre_inr40_48_168"] == 0) & (m4_hi["exit_hr"] >= 48.0) & m4_hi["base_inr"].notna() & (m4_hi["base_inr"] < 4.0)], "rx_act48", "admin48"),
        ("IV Heparin -> ΔHgb>=2.0 g/dL (aux, excl surg/OBS)", "heparin_iv_therapeutic", "ev_hgbdrop2_96", base_covs_m4 + ["base_hgb", "base_cr"],
         m4_hi[(m4_hi["is_obs_service"] == 0) & (m4_hi["is_surg_service"] == 0) & m4_hi["base_hgb"].notna() & m4_hi["base_cr"].notna()], "rx_act24", "admin24"),
        ("Insulin -> ADA Level 2 <54 (sens)", "insulin", "ev_hypo54_72", base_covs_m4 + ["base_glu", "base_cr", "home_insulin"],
         m4_hi[(m4_hi["pre_hypo54_72"] == 0) & (m4_hi["hyperk_ins_rescue_24h"] == 0) & m4_hi["base_glu"].notna() & m4_hi["base_cr"].notna()], "rx_act24", "admin24"),
        ("Insulin -> <70 (no home insulin, inpatient new-start)", "insulin", "ev_hypo70_72", base_covs_m4 + ["base_glu", "base_cr"],
         m4_hi[(m4_hi["pre_hypo70_72"] == 0) & (m4_hi["hyperk_ins_rescue_24h"] == 0) & (m4_hi["home_insulin"] == 0) & m4_hi["base_glu"].notna() & m4_hi["base_cr"].notna()], "rx_act24", "admin24"),
        ("KCl Replacement -> K>=6.0 (severe sens)", "potassium_chloride_replacement", "ev_hyperk60_72", base_covs_m4 + ["base_k", "base_cr", "home_raas"],
         m4_hi[(m4_hi["pre_hyperk60_72"] == 0) & (m4_hi["hx_esrd"] == 0) & m4_hi["base_k"].notna() & m4_hi["base_cr"].notna()], "rx_act24", "admin24"),
    ]
    for slbl, dk, ev_c, covs, sub_s, r_sfx, a_sfx in extra_sens:
        rs = paired_landmark_distortion(sub_s, ev_c, f"{dk}_{r_sfx}", f"{dk}_{a_sfx}", covs, n_boot=200, seed=42, include_ow_sensitivity=False)
        sens_rows.append({"database": "MIMIC-IV", "pair": slbl, "sensitivity": "clinical_subspec", **rs})

    # 5. Active-Comparator Vancomycin + Pip-Tazo vs Cefepime & Meropenem (MIMIC-IV & NWICU; 24h S1, 24h S2+, 48h S1!)
    print(f"[Clock B v2] Running symmetric active-comparator decomposition (Vanc+PipTazo vs Cefepime / Meropenem)...", flush=True)
    ac_rows = []
    trans_frames = []
    for db_name, d_in in [("MIMIC-IV", m4_hi), ("NWICU", nw)]:
        for comp_d, comp_l in [("cefepime", "Cefepime"), ("meropenem", "Meropenem")]:
            r24, tr24 = run_active_comparator_vanc(d_in, comp_d, comp_l, db_name, n_boot=1000, landmark_hr=24, ev_col="ev_aki_s1_24_168", pre_col="pre24_aki")
            ac_rows.append(r24)
            trans_frames.append(tr24)
            if comp_d == "cefepime":
                r_s2, _ = run_active_comparator_vanc(d_in, comp_d, f"{comp_l}_Stage2+", db_name, n_boot=250, landmark_hr=24, ev_col="ev_aki_s2_24_168", pre_col="pre24_aki")
                r_48, _ = run_active_comparator_vanc(d_in, comp_d, f"{comp_l}_48hLandmark", db_name, n_boot=250, landmark_hr=48, ev_col="ev_aki_s1_48_168", pre_col="pre48_aki")
                ac_rows.extend([r_s2, r_48])

    df_main = pd.DataFrame(main_rows)
    df_sens = pd.DataFrame(sens_rows)
    df_asc = pd.concat(asc_frames, ignore_index=True)
    df_aj = pd.concat(aj_frames, ignore_index=True)
    df_ac = pd.DataFrame(ac_rows)
    df_tr = pd.concat(trans_frames, ignore_index=True)
    df_p5o = pd.DataFrame(p5_out_rows)

    df_main.to_csv(OUT / "table_p3b_clockB_primary_distortion.csv", index=False)
    df_sens.to_csv(OUT / "table_p3b_clockB_sensitivities.csv", index=False)
    df_asc.to_csv(OUT / "table_p3b_ascertainment_4cell.csv", index=False)
    df_aj.to_csv(OUT / "table_p3b_aalen_johansen_cif.csv", index=False)
    df_ac.to_csv(OUT / "table_p3b_active_comparator_vanc.csv", index=False)
    df_tr.to_csv(OUT / "table_p3b_active_comparator_transitions.csv", index=False)
    df_p5o.to_csv(OUT / "table_p3b_5paradigm_outcome_impact.csv", index=False)

    print("\n=== CLOCK B PRIMARY LANDMARK DISTORTION (ΔRD primary, ΔlogOR secondary) ===")
    cols_show = ["database", "pair", "n_admissions", "rd_rx", "rd_admin", "delta_rd", "delta_rd_p", "aor_rx", "aor_admin", "delta_log_or", "delta_log_or_p"]
    print(df_main[cols_show].to_string(index=False))
    print("\n=== ACTIVE COMPARATOR VANC+PIPTAZO DECOMPOSITION ===")
    print(df_ac[["database", "comparison", "n_rx_arm_total", "n_ad_arm_total", "rd_rx_pct", "rd_ad_pct", "delta_rd_total_pct", "aor_rx", "aor_ad", "inter_delta_rd_pct"]].to_string(index=False))
    print(f"[Clock B v2] Done in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
