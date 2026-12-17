"""
Additive Option-1 updater (`icu_before_6h` admission-baseline alignment, <= +6 h):
Recomputes ONLY `table_m2_p3b_residual_heterogeneity_and_absorption.csv` and
`table_m2_p3b_leave_one_drug_out_sensitivity.csv` against the updated
`table_p3b_clockB_primary_distortion.csv` (using `icu_before_6h` instead of
`icu_before_24h`, keeping all Protocol v2.4 SHA-256 locked files byte-identical).
Exact analytical mirror of `v2_41_mechanism_predictors_and_propagation.py` L840-1005.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.engine import run_clustered_residual_diagnostic

WH = ROOT / "outputs" / "warehouse_v2"
TAB = ROOT / "outputs" / "tables_v2"


def main() -> None:
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    m4_hi["base_inr_sq"] = m4_hi["base_inr"] ** 2
    nw = pd.read_parquet(WH / "nwicu_v2_cohort.parquet")

    p3b_main = pd.read_csv(TAB / "table_p3b_clockB_primary_distortion.csv")
    base_covs_m4 = ["age_at_adm", "is_male", "icu_before_6h", "is_surg_service", "hx_ckd", "hx_diabetes", "hx_hf"]
    base_covs_nw = ["age_at_adm", "is_male", "icu_before_6h", "hx_ckd", "hx_diabetes", "hx_hf"]

    pairs = [
        ("1. IV MgSO4 -> Hypermagnesemia >=2.6 (24-72h, excl OBS)", "magnesium_sulfate_iv", "ev_hypermg26_72",
         base_covs_m4 + ["base_mg", "base_cr"], base_covs_nw + ["base_mg", "base_cr"],
         lambda d: (d["is_obs_service"] == 0) & (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna()),
        ("2. IV Methylpred -> Hyperglycemia >=200 (24-72h)", "methylprednisolone_iv", "ev_hyperglu200_72",
         base_covs_m4 + ["base_glu", "home_steroid", "home_insulin"], base_covs_nw + ["base_glu"],
         lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
         lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna()),
        ("3. Warfarin -> Supratherapeutic INR >=4.0 (24-120h)", "warfarin", "ev_inr40_120",
         base_covs_m4 + ["base_inr", "base_inr_sq", "hx_afib", "hx_liver", "home_warfarin"], [],
         lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0),
         None),
        ("4. Therapeutic IV Heparin -> aPTT >100s (24-96h, Low-Discordance Positive PD Control)", "heparin_iv_therapeutic", "ev_aptt100_96",
         base_covs_m4 + ["base_aptt", "base_cr"], base_covs_nw + ["base_aptt", "base_cr"],
         lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna()),
        ("6. Insulin -> Any Biochem Hypoglycemia <70 (24-72h; M4 excl hyperK rescue)", "insulin", "ev_hypo70_72",
         base_covs_m4 + ["base_glu", "base_cr", "home_insulin"], base_covs_nw + ["base_glu", "base_cr"],
         lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_hypo70_72"] == 0) & d["base_glu"].notna() & d["base_cr"].notna()),
        ("7. KCl Replacement -> KDIGO Hyperkalemia >=5.5 (24-72h, excl ESRD)", "potassium_chloride_replacement", "ev_hyperk55_72",
         base_covs_m4 + ["base_k", "base_cr", "home_raas", "home_k_sparing"], base_covs_nw + ["base_k", "base_cr"],
         lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
         lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna()),
    ]

    p3b_rows = []
    for label, dk, ev_c, cov_m4, cov_nw, fn_m4, fn_nw in pairs:
        for db, df_src, covs, fn in [("MIMIC-IV", m4_hi, cov_m4, fn_m4), ("NWICU", nw, cov_nw, fn_nw)]:
            if fn is None:
                continue
            sub = df_src[fn(df_src)].copy()
            rx_col = f"{dk}_rx_act24"
            ad_col = f"{dk}_admin24"
            w = sub[["subject_id", ev_c, rx_col, ad_col] + covs].dropna().copy()

            m_matches = p3b_main[(p3b_main["database"] == db) & (p3b_main["drug_key"] == dk) & (p3b_main["spec"] == "primary_all_elig")]
            assert len(m_matches) == 1, f"Expected 1 row for {db}/{dk}, got {len(m_matches)}"
            m_row = m_matches.iloc[0]
            assert len(w) == int(m_row["n_admissions"]), f"Admission mismatch {db}/{dk}"
            assert w["subject_id"].nunique() == int(m_row["n_patients"]), f"Patient mismatch {db}/{dk}"

            y = w[ev_c].astype(float).to_numpy()
            rx = w[rx_col].astype(int).to_numpy()
            ad = w[ad_col].astype(int).to_numpy()
            subj = w["subject_id"].to_numpy()

            crude_rd_rx = float(y[rx == 1].mean() - y[rx == 0].mean()) * 100.0
            crude_rd_ad = float(y[ad == 1].mean() - y[ad == 0].mean()) * 100.0
            delta_crude = crude_rd_ad - crude_rd_rx
            delta_adj = float(m_row["delta_rd"]) * 100.0
            delta_log_or = float(m_row["delta_log_or"])

            sign_rev = bool((delta_crude != 0) and (delta_adj != 0) and (np.sign(delta_crude) != np.sign(delta_adj)))
            amplified = bool(abs(delta_adj) > abs(delta_crude))
            rel_mag_change = round(100.0 * (1.0 - abs(delta_adj) / abs(delta_crude)), 1) if abs(delta_crude) >= 0.25 else np.nan

            X_r = w[covs].astype(float).to_numpy()
            sd = np.where(X_r.std(axis=0) > 1e-9, X_r.std(axis=0), 1.0)
            X_s = (X_r - X_r.mean(axis=0)) / sd

            m11, m10, m01, m00 = (rx == 1) & (ad == 1), (rx == 1) & (ad == 0), (rx == 0) & (ad == 1), (rx == 0) & (ad == 0)
            n11, n10, n01, n00 = int(m11.sum()), int(m10.sum()), int(m01.sum()), int(m00.sum())
            ev10, ev01 = int(y[m10].sum()), int(y[m01].sum())

            res_diag = run_clustered_residual_diagnostic(y, rx, ad, X_s, subj, min_comparator=10, min_discordant=10)
            raw_st = res_diag["residual_diagnostic_status"]
            if raw_st.startswith("ESTIMATED_FULL_2DF"):
                aug_status = "ESTIMATED_FULL_2DF"
            elif raw_st.startswith("ESTIMATED_REDUCED_1CELL"):
                aug_status = f"ESTIMATED_REDUCED_1CELL_{res_diag['reduced_branch']}"
            else:
                aug_status = raw_st

            fit_adx = sm.GLM(y, np.column_stack([np.ones(len(w)), ad.astype(float), X_s]), family=sm.families.Binomial()).fit()
            resid = (y - fit_adx.predict(np.column_stack([np.ones(len(w)), ad.astype(float), X_s]))) * 100.0
            gap_fp = float(resid[m10].mean() - resid[m00].mean()) if n10 >= 10 else np.nan
            gap_fn = float(resid[m01].mean() - resid[m11].mean()) if n01 >= 10 else np.nan
            r1_frac = n10 / max(n11 + n10, 1)
            r2_frac = n01 / max(n11 + n01, 1)
            expl_sev_idx = (
                (r1_frac * abs(gap_fp) if np.isfinite(gap_fp) else 0.0)
                + (r2_frac * abs(gap_fn) if np.isfinite(gap_fn) else 0.0)
            ) if (np.isfinite(gap_fp) or np.isfinite(gap_fn)) else np.nan

            p3b_rows.append({
                "database": db, "pair": label, "drug_key": dk,
                "n_elig_adm": len(w), "n_elig_patients": int(w["subject_id"].nunique()),
                "n_11": n11, "n_10_fp": n10, "ev_10_fp": ev10, "n_01_fn": n01, "ev_01_fn": ev01, "n_00": n00,
                "reclass_pct_of_union_exposed": round(100.0 * (n10 + n01) / max(n11 + n10 + n01, 1), 2),
                "delta_crude_rd_pp": round(delta_crude, 3),
                "delta_adj_rd_pp": round(delta_adj, 3),
                "delta_adj_rd_ci_lo": round(float(m_row["delta_rd_lo"]) * 100.0, 3),
                "delta_adj_rd_ci_hi": round(float(m_row["delta_rd_hi"]) * 100.0, 3),
                "delta_adj_log_or": round(delta_log_or, 4),
                "abs_change_pp": round(abs(delta_adj) - abs(delta_crude), 3),
                "rel_mag_reduction_pct": rel_mag_change,
                "sign_reversed": sign_rev,
                "amplified_after_adj": amplified,
                "aug_cluster_status": aug_status,
                "aug_cluster_joint_2df_p": res_diag["aug_cluster_joint_2df_p"],
                "aug_cluster_reduced_1cell_p": res_diag["aug_cluster_reduced_1cell_p"],
                "aug_fp_log_or": round(res_diag["aug_fp_log_or"], 4) if np.isfinite(res_diag["aug_fp_log_or"]) else np.nan,
                "aug_fp_cluster_p": res_diag["aug_fp_cluster_p"],
                "aug_fn_log_or": round(res_diag["aug_fn_log_or"], 4) if np.isfinite(res_diag["aug_fn_log_or"]) else np.nan,
                "aug_fn_cluster_p": res_diag["aug_fn_cluster_p"],
                "resid_gap_fp_pp": round(gap_fp, 3) if np.isfinite(gap_fp) else np.nan,
                "resid_gap_fn_pp": round(gap_fn, 3) if np.isfinite(gap_fn) else np.nan,
                "expl_residual_severity_idx": round(expl_sev_idx, 3) if np.isfinite(expl_sev_idx) else np.nan,
                "expl_severity_both_cells_obs": bool(np.isfinite(gap_fp) and np.isfinite(gap_fn)),
            })

    p3b_df = pd.DataFrame(p3b_rows)
    lodo_subsets = [
        ("All_11_DualDB_Pairs", p3b_df),
        ("Excl_MIMIC_Methylpred", p3b_df[~((p3b_df["database"] == "MIMIC-IV") & (p3b_df["drug_key"] == "methylprednisolone_iv"))]),
        ("Complete_2Cell_Only", p3b_df[p3b_df["expl_severity_both_cells_obs"]]),
    ]
    for dk_excl in p3b_df["drug_key"].unique():
        lodo_subsets.append((f"Excl_Drug_{dk_excl}", p3b_df[p3b_df["drug_key"] != dk_excl]))

    lodo_rows = []
    for excl_label, sub_d in lodo_subsets:
        r_rc_s, p_rc_s = stats.spearmanr(sub_d["reclass_pct_of_union_exposed"], sub_d["delta_adj_rd_pp"].abs())
        r_sv_s, p_sv_s = stats.spearmanr(sub_d["expl_residual_severity_idx"], sub_d["delta_adj_rd_pp"].abs())
        r_sv_p, p_sv_p = stats.pearsonr(sub_d["expl_residual_severity_idx"], sub_d["delta_adj_rd_pp"].abs())
        lodo_rows.append({
            "subset": excl_label, "n_pairs": len(sub_d),
            "spearman_reclass_vs_abs_dRD": round(float(r_rc_s), 4), "p_reclass_spearman": float(p_rc_s),
            "spearman_severity_vs_abs_dRD": round(float(r_sv_s), 4), "p_severity_spearman": float(p_sv_s),
            "pearson_severity_vs_abs_dRD": round(float(r_sv_p), 4), "p_severity_pearson": float(p_sv_p),
        })
    lodo_df = pd.DataFrame(lodo_rows)

    p3b_df.to_csv(TAB / "table_m2_p3b_residual_heterogeneity_and_absorption.csv", index=False)
    lodo_df.to_csv(TAB / "table_m2_p3b_leave_one_drug_out_sensitivity.csv", index=False)
    print(f"[v2_47] Updated M2(p3b) ({len(p3b_df)} rows) & LODO ({len(lodo_df)} rows) under icu_before_6h.")


if __name__ == "__main__":
    main()
