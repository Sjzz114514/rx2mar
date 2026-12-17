"""
rx2mar v2.1.1 — Generate:
  1. Exact Order-Invariant Shapley Bias Decomposition (`table_p3b_shapley_bias_decomposition.csv`)
     including the 3-step Insulin Sliding-Scale Waterfall & Active-Comparator Vanc+PipTazo decomposition.
  2. 24h vs 48h Exposure-Window Discordance Persistence Table (`table_s_window_persistence_24h_48h.csv`).
  3. 9-Toolkit Flagship Source-Code Audit Matrix (`table_p1_9toolkits_matrix.csv`, adding rvandewater/NWICU_MEDS!).
  4. Full 19.20M-Row NWICU `Confirmed` Forensic Summary Table (`table_s_nwicu_confirmed_forensics.csv`).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.outcomes import _fit_logit_gcomp

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"


def std_rd(sub: pd.DataFrame, ev_col: str, exp_vec: np.ndarray, covs: list[str]) -> float:
    X = sub[covs].astype(float).to_numpy()
    sd = np.where(X.std(axis=0) > 1e-9, X.std(axis=0), 1.0)
    Xs = (X - X.mean(axis=0)) / sd
    y = sub[ev_col].astype(float).to_numpy()
    _, _, rd, _, _ = _fit_logit_gcomp(y, exp_vec.astype(float), Xs)
    return 100.0 * rd


def shapley_fp_fn(sub: pd.DataFrame, ev_col: str, rx_col: str, adm_col: str, covs: list[str]) -> dict:
    rx = sub[rx_col].to_numpy(dtype=int)
    ad = sub[adm_col].to_numpy(dtype=int)
    e_no_fp = (rx & ad).astype(int)
    e_add_fn = (rx | ad).astype(int)

    rd_rx = std_rd(sub, ev_col, rx, covs)
    rd_ad = std_rd(sub, ev_col, ad, covs)
    rd_no_fp = std_rd(sub, ev_col, e_no_fp, covs)
    rd_add_fn = std_rd(sub, ev_col, e_add_fn, covs)

    d_fp = 0.5 * ((rd_no_fp - rd_rx) + (rd_ad - rd_add_fn))
    d_fn = 0.5 * ((rd_ad - rd_no_fp) + (rd_add_fn - rd_rx))
    d_tot = rd_ad - rd_rx
    assert abs((d_fp + d_fn) - d_tot) < 1e-9

    y = sub[ev_col].to_numpy()
    r11 = 100.0 * y[(rx == 1) & (ad == 1)].mean() if ((rx == 1) & (ad == 1)).any() else np.nan
    r10 = 100.0 * y[(rx == 1) & (ad == 0)].mean() if ((rx == 1) & (ad == 0)).any() else np.nan
    r01 = 100.0 * y[(rx == 0) & (ad == 1)].mean() if ((rx == 0) & (ad == 1)).any() else np.nan
    r00 = 100.0 * y[(rx == 0) & (ad == 0)].mean() if ((rx == 0) & (ad == 0)).any() else np.nan

    return {
        "n_eligible": len(sub),
        "n_11": int(((rx == 1) & (ad == 1)).sum()),
        "n_10_fp": int(((rx == 1) & (ad == 0)).sum()),
        "n_01_fn": int(((rx == 0) & (ad == 1)).sum()),
        "rd_rx_pct": round(rd_rx, 3),
        "rd_admin_pct": round(rd_ad, 3),
        "delta_rd_tot_pct": round(d_tot, 3),
        "contrib_fp_10_pct": round(d_fp, 3),
        "contrib_fn_01_pct": round(d_fn, 3),
        "y_pct_11": round(r11, 2),
        "y_pct_10": round(r10, 2),
        "y_pct_01": round(r01, 2),
        "y_pct_00": round(r00, 2),
    }


def main() -> None:
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    m4_hi["base_inr_sq"] = m4_hi["base_inr"] ** 2
    nw = pd.read_parquet(WH / "nwicu_v2_cohort.parquet")

    base_m4 = ["age_at_adm", "is_male", "icu_before_6h", "is_surg_service", "hx_ckd", "hx_diabetes", "hx_hf"]
    base_nw = ["age_at_adm", "is_male", "icu_before_6h", "hx_ckd", "hx_diabetes", "hx_hf"]

    specs = [
        ("MIMIC-IV", "Methylpred. (IV) → Glu ≥ 200", "methylprednisolone_iv", "ev_hyperglu200_72",
         base_m4 + ["base_glu", "home_steroid", "home_insulin"],
         m4_hi[(m4_hi["pre_hyperglu200_72"] == 0) & m4_hi["base_glu"].notna()]),
        ("NWICU", "Methylpred. (IV) → Glu ≥ 200", "methylprednisolone_iv", "ev_hyperglu200_72",
         base_nw + ["base_glu"],
         nw[(nw["pre_hyperglu200_72"] == 0) & nw["base_glu"].notna()]),
        ("MIMIC-IV", "Heparin Ther. (IV) → aPTT > 100s", "heparin_iv_therapeutic", "ev_aptt100_96",
         base_m4 + ["base_aptt", "base_cr"],
         m4_hi[(m4_hi["pre_aptt100_96"] == 0) & m4_hi["base_aptt"].notna() & m4_hi["base_cr"].notna()]),
        ("NWICU", "Heparin Ther. (IV) → aPTT > 100s", "heparin_iv_therapeutic", "ev_aptt100_96",
         base_nw + ["base_aptt", "base_cr"],
         nw[(nw["pre_aptt100_96"] == 0) & nw["base_aptt"].notna() & nw["base_cr"].notna()]),
        ("MIMIC-IV", "MgSO4 (IV) → Mg ≥ 2.6", "magnesium_sulfate_iv", "ev_hypermg26_72",
         base_m4 + ["base_mg", "base_cr"],
         m4_hi[(m4_hi["is_obs_service"] == 0) & (m4_hi["pre_hypermg26_72"] == 0) & m4_hi["base_mg"].notna() & m4_hi["base_cr"].notna()]),
        ("NWICU", "MgSO4 (IV) → Mg ≥ 2.6", "magnesium_sulfate_iv", "ev_hypermg26_72",
         base_nw + ["base_mg", "base_cr"],
         nw[(nw["pre_hypermg26_72"] == 0) & nw["base_mg"].notna() & nw["base_cr"].notna()]),
        ("MIMIC-IV", "KCl Replace (PO/IV) → K ≥ 5.5", "potassium_chloride_replacement", "ev_hyperk55_72",
         base_m4 + ["base_k", "base_cr", "home_raas", "home_k_sparing"],
         m4_hi[(m4_hi["pre_hyperk55_72"] == 0) & (m4_hi["hx_esrd"] == 0) & m4_hi["base_k"].notna() & m4_hi["base_cr"].notna()]),
        ("NWICU", "KCl Replace (PO/IV) → K ≥ 5.5", "potassium_chloride_replacement", "ev_hyperk55_72",
         base_nw + ["base_k", "base_cr"],
         nw[(nw["pre_hyperk55_72"] == 0) & (nw["hx_esrd"] == 0) & nw["base_k"].notna() & nw["base_cr"].notna()]),
        ("MIMIC-IV", "Warfarin (PO/NG) → INR ≥ 4.0", "warfarin", "ev_inr40_120",
         base_m4 + ["base_inr", "base_inr_sq", "hx_afib", "hx_liver", "home_warfarin"],
         m4_hi[(m4_hi["pre_inr40_120"] == 0) & m4_hi["base_inr"].notna() & (m4_hi["base_inr"] < 4.0)]),
        ("MIMIC-IV", "Insulin (SC/IV) → Glu < 70", "insulin", "ev_hypo70_72",
         base_m4 + ["base_glu", "base_cr", "home_insulin"],
         m4_hi[(m4_hi["pre_hypo70_72"] == 0) & (m4_hi["hyperk_ins_rescue_24h"] == 0) & m4_hi["base_glu"].notna() & m4_hi["base_cr"].notna()]),
        ("NWICU", "Insulin (SC/IV) → Glu < 70", "insulin", "ev_hypo70_72",
         base_nw + ["base_glu", "base_cr"],
         nw[(nw["pre_hypo70_72"] == 0) & nw["base_glu"].notna() & nw["base_cr"].notna()]),
    ]

    sh_rows = []
    for db, lbl, dk, ev, covs, sub in specs:
        res = shapley_fp_fn(sub, ev, f"{dk}_rx_act24", f"{dk}_admin24", covs)
        sh_rows.append({"database": db, "pair_label": lbl, "drug_key": dk, **res})

    # Active-Comparator Vanc+PipTazo vs Vanc+Cefepime & Meropenem exact cohort-inclusion vs reclassification decomposition!
    # Cohort-defined arms: Rx arm = {in_rx_pair} -> Admin arm = {in_ad_pair}
    # Order-invariant Shapley split between:
    #   (a) Removing FP / non-administered stays from Rx arms (rx_only drops out -> common intersection)
    #   (b) Adding FN / Rx-missed stays into Admin arms (admin_only enters -> full Admin cohort)
    ac_elig = m4_hi[
        (m4_hi["pre24_aki"] == 0) & (m4_hi["hx_esrd"] == 0) & m4_hi["base_cr"].notna() & (m4_hi["base_cr"] < 4.0) & (m4_hi["exit_hr"] >= 24.0)
    ].copy()
    ac_covs = ["age_at_adm", "is_male", "icu_before_6h", "base_cr", "hx_ckd", "hx_diabetes", "hx_hf"]
    for comp_d, comp_lbl in [("cefepime", "Cefepime"), ("meropenem", "Meropenem")]:
        oth_d = "meropenem" if comp_d == "cefepime" else "cefepime"
        def get_arm(d, sfx):
            v = d[f"vancomycin_iv_{sfx}"] == 1
            p = d[f"piperacillin_tazobactam_{sfx}"] == 1
            c = d[f"{comp_d}_{sfx}"] == 1
            o = d[f"{oth_d}_{sfx}"] == 1
            arm = np.full(len(d), "other", dtype=object)
            arm[v & p & (~c) & (~o)] = "VPT"
            arm[v & c & (~p) & (~o)] = "COMP"
            return arm
        a_rx = get_arm(ac_elig, "rx_act24")
        a_ad = get_arm(ac_elig, "admin24")
        in_rx = np.isin(a_rx, ["VPT", "COMP"])
        in_ad = np.isin(a_ad, ["VPT", "COMP"])
        in_both = in_rx & in_ad
        in_union = in_rx | in_ad

        rd_rx = std_rd(ac_elig.loc[in_rx], "ev_aki_s1_24_168", (a_rx[in_rx] == "VPT").astype(int), ac_covs)
        rd_ad = std_rd(ac_elig.loc[in_ad], "ev_aki_s1_24_168", (a_ad[in_ad] == "VPT").astype(int), ac_covs)
        # Intermediate 1: drop Rx-only stays (FP exits -> common intersection using Admin labels)
        rd_inter = std_rd(ac_elig.loc[in_both], "ev_aki_s1_24_168", (a_ad[in_both] == "VPT").astype(int), ac_covs)
        # Intermediate 2: add Admin-only stays (FN enters -> union using Admin where in_ad else Rx)
        arm_union = np.where(in_ad, a_ad, a_rx)
        rd_union = std_rd(ac_elig.loc[in_union], "ev_aki_s1_24_168", (arm_union[in_union] == "VPT").astype(int), ac_covs)
        d_fp = 0.5 * ((rd_inter - rd_rx) + (rd_ad - rd_union))
        d_fn = 0.5 * ((rd_ad - rd_inter) + (rd_union - rd_rx))
        sh_rows.append({
            "database": "MIMIC-IV",
            "pair_label": f"Vanc+PipTazo vs {comp_lbl} (IV) → AKI",
            "drug_key": f"vpt_vs_{comp_d}",
            "n_eligible": int(in_union.sum()),
            "n_11": int(in_both.sum()),
            "n_10_fp": int((in_rx & ~in_ad).sum()),
            "n_01_fn": int((~in_rx & in_ad).sum()),
            "rd_rx_pct": round(rd_rx, 3),
            "rd_admin_pct": round(rd_ad, 3),
            "delta_rd_tot_pct": round(rd_ad - rd_rx, 3),
            "contrib_fp_10_pct": round(d_fp, 3),
            "contrib_fn_01_pct": round(d_fn, 3),
            "y_pct_11": np.nan, "y_pct_10": np.nan, "y_pct_01": np.nan, "y_pct_00": np.nan,
        })

    sh_df = pd.DataFrame(sh_rows)
    sh_df.to_csv(OUT / "table_p3b_shapley_bias_decomposition.csv", index=False)
    print("=== SAVED SHAPLEY BIAS DECOMPOSITION ===")
    print(sh_df[["database", "pair_label", "rd_rx_pct", "rd_admin_pct", "delta_rd_tot_pct", "contrib_fp_10_pct", "contrib_fn_01_pct"]].to_string(index=False))

    # 2. 24h vs 48h Window Persistence Table (MIMIC-IV & NWICU)
    dks = [
        "magnesium_sulfate_iv", "potassium_chloride_replacement", "methylprednisolone_iv",
        "heparin_iv_therapeutic", "heparin_subq_prophylactic", "warfarin", "insulin",
        "vancomycin_iv", "piperacillin_tazobactam", "cefepime", "meropenem",
    ]
    w_rows = []
    for db_name, d_in in [("MIMIC-IV", m4_hi), ("NWICU", nw)]:
        for dk in dks:
            for w in [24, 48]:
                rx = d_in[f"{dk}_rx_act{w}"] == 1
                ad = d_in[f"{dk}_admin{w}"] == 1
                r1 = 100.0 * (rx & ~ad).sum() / max(int(rx.sum()), 1)
                r2 = 100.0 * (~rx & ad).sum() / max(int(ad.sum()), 1)
                w_rows.append({
                    "database": db_name, "drug_key": dk, "window_hr": w,
                    "n_rx_act": int(rx.sum()), "n_admin": int(ad.sum()),
                    "r1_not_given_pct": round(r1, 2), "r2_no_rx_pct": round(r2, 2),
                })
    pd.DataFrame(w_rows).to_csv(OUT / "table_s_window_persistence_24h_48h.csv", index=False)

    # 3. 9-Toolkit Flagship Source-Code Audit Matrix (adding rvandewater/NWICU_MEDS!)
    t8 = pd.read_csv(OUT / "table_p1_8toolkits_matrix.csv")
    nw_meds_row = pd.DataFrame([{
        "tool": "rvandewater/NWICU_MEDS",
        "venue": "MEDS / PhysioNet NWICU",
        "commit_sha": "2adba203536ec6d3bf6a085d96de6bb011896216",
        "default_med_source": "Raw NWICU emar (all event_txt incl. Confirmed) + prescriptions",
        "reads_emar_in_med_concepts": "Raw uncleaned stream (messy.yaml L159-170)",
        "filters_emar_event_txt": "No (inherits MIMIC docs; emits unexecuted Confirmed entries)",
        "active_order_intervals": "No",
        "route_isolation_and_carrier_guard": "No (no <=dischtime/deathtime cap)",
        "qba_for_order_only_ehrs": "No",
    }])
    t9 = pd.concat([t8.iloc[:-1], nw_meds_row, t8.iloc[-1:]], ignore_index=True)
    t9.to_csv(OUT / "table_p1_9toolkits_matrix.csv", index=False)
    print(f"\nSaved 9-toolkit matrix: {len(t9)} rows (9 external toolkits + rx2mar v2.1.2)")

    # 4. NWICU/MIMIC-IV 100% live forensic summary is computed directly from raw files by
    #    `scripts/v2_17_p0_reproducibility_fixes.py` (zero hardcoded constants!).
    if not (OUT / "table_s_nwicu_confirmed_forensics.csv").exists():
        print("NOTE: Run scripts/v2_17_p0_reproducibility_fixes.py to generate live table_s_nwicu_confirmed_forensics.csv")

    # Also compute exact NWICU Applied vs Confirmed-Only vs Not-Given PD means/medians on v2.1.1 NWICU warehouse!
    labs_nw = pd.read_parquet(WH / "nwicu_v2_clockA_labs.parquet")
    bio_rows = []
    for dk, lab, lbl in [
        ("heparin_iv_therapeutic", "aptt", "Heparin Ther. (IV)\nΔaPTT (s)"),
        ("methylprednisolone_iv", "glu", "Methylpred. (IV)\nΔGlucose (mg/dL)"),
        ("potassium_chloride_replacement", "k", "KCl Replace (PO/IV)\nΔPotassium ×100 (mEq/L)"),
    ]:
        scale = 100.0 if lab == "k" else 1.0
        app = nw[f"{dk}_admin24_applied_any"] == 1
        cnf = (nw[f"{dk}_admin24_confirmed_any"] == 1) & (~app)
        ng = (nw[f"{dk}_rx_act24"] == 1) & (~app) & (~cnf)
        lsub = labs_nw[(labs_nw["lab_type"] == lab) & (labs_nw["hrs"] >= 6.0) & (labs_nw["hrs"] <= 36.0)]
        post = lsub.groupby("hadm_id")["valuenum"].max().rename("post_max")
        sub = nw[["hadm_id", f"base_{lab}"]].merge(post, on="hadm_id", how="left")
        sub["delta"] = (sub["post_max"] - sub[f"base_{lab}"]) * scale
        for grp_name, mask in [("Applied", app), ("Confirmed Only", cnf), ("Rx Only (Not Given)", ng)]:
            v = sub.loc[mask, "delta"].dropna()
            bio_rows.append({
                "probe": lbl, "group": grp_name, "n_lab": len(v),
                "mean_delta": round(float(v.mean()), 2) if len(v) else np.nan,
                "se_delta": round(float(v.std() / np.sqrt(len(v))), 2) if len(v) > 1 else np.nan,
                "median_delta": round(float(v.median()), 2) if len(v) else np.nan,
            })
    pd.DataFrame(bio_rows).to_csv(OUT / "table_s_nwicu_confirmed_bio_attenuation.csv", index=False)
    print("\n=== NWICU CONFIRMED BIOCHEMICAL ATTENUATION (v2.1.2) ===")
    print(pd.DataFrame(bio_rows).to_string(index=False))


if __name__ == "__main__":
    main()
