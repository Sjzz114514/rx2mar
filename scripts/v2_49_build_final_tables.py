"""
rx2mar v2.1.2 / Protocol v2.5 — Additive Final Submission Table Builder (JMIR).

Reads exclusively from certified v2.1.2 / v2.4 (+ Option 1 icu_before_6h) outputs and scratch B6
exploratory CSVs. Never modifies any SHA-256-locked Protocol v2.4 file.

Outputs written to `outputs/tables_v2/`:
  1. table_main2_11core_drugs_master.csv       : Unified 11-core-drug master table (3 archetypes).
  2. table_s_b6_timing_shapley_summary.csv     : Persisted B6 timing block sensitivity summary.
  3. table_s_formulary_708_with_b6_and_48h.csv : Persisted 708-drug B6 timing & 24->48 h catch-up.
  4. table_s_qba_ppv_temporal_flip.csv         : Exact 2017-2019 vs 2020-2022 PPV(Y=1)-PPV(Y=0) table.
  5. table_s_m1_nwicu_seen_unseen_split.csv    : Exact All / High-prec / In-train / Unseen NWICU ranks.
"""
from __future__ import annotations

import os
import shutil
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "outputs" / "tables_v2"
WH = ROOT / "outputs" / "warehouse_v2"
_b6_env = os.environ.get("RX2MAR_B6_SRC", "").strip()
B6_SRC = Path(_b6_env) if _b6_env else None

ARCHETYPE_SPECS = [
    ("potassium_chloride_replacement", "Ordered-not-given (r1-dominated)", "KCl replacement", "PO/IV", "potassium_chloride_replacement",
     "KCl Replacement (all, w/ maint fluid confounding) -> 2-8h ΔK", "potassium_chloride_replacement"),
    ("magnesium_sulfate_iv", "Ordered-not-given (r1-dominated)", "Magnesium sulfate", "IV", "magnesium_sulfate",
     "IV MgSO4 (excl OBS) -> 2-8h ΔMg", "magnesium_sulfate_iv"),
    ("insulin", "Ordered-not-given (r1-dominated)", "Insulin", "SC/IV", "insulin",
     "Insulin (counter-example: sliding-scale feedback) -> 1-6h ΔGlu", "insulin"),
    ("warfarin", "Ordered-not-given (r1-dominated)", "Warfarin", "PO/NG", "warfarin",
     "Warfarin (base INR <= 1.5, naive/low)", "warfarin"),
    ("methylprednisolone_iv", "Given-without-order (r2-dominated; dual-high)", "Methylprednisolone", "IV", "methylprednisolone_sodium_succ",
     "IV Methylpred -> 4-12h ΔGlu (all)", "methylprednisolone_iv"),
    ("piperacillin_tazobactam", "Given-without-order (r2-dominated)", "Piperacillin-tazobactam", "IV", "piperacillin-tazobactam",
     None, "vpt_vs_cefepime"),
    ("cefepime", "Given-without-order (r2-dominated)", "Cefepime", "IV", "cefepime",
     None, None),
    ("vancomycin_iv", "Given-without-order (r2-dominated)", "Vancomycin", "IV", "vancomycin",
     None, None),
    ("heparin_subq_prophylactic", "Low-discordance / control", "Heparin (prophylactic)", "SC", "heparin",
     "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT", None),
    ("meropenem", "Low-discordance / control", "Meropenem", "IV", "meropenem",
     None, "vpt_vs_meropenem"),
    ("heparin_iv_therapeutic", "Low-discordance / control", "Heparin (therapeutic)", "IV", "heparin",
     "Therapeutic IV Heparin -> 2-12h ΔaPTT", "heparin_iv_therapeutic"),
]


def build_table2_master() -> pd.DataFrame:
    p2 = pd.read_csv(TAB / "table_p2_showcase_5states_and_4rates.csv").set_index("drug_key")
    wf = pd.read_csv(TAB / "table_m1_formulary_drug_workflow_features_708.csv").set_index("clean_tok")
    ca = pd.read_csv(TAB / "table_p3a_clockA_triangulation.csv")
    ca_act = ca[(ca["database"] == "MIMIC-IV") & (ca["comparison"] == "actual_admin_01_vs_11_and_10")].set_index("probe")
    cb = pd.read_csv(TAB / "table_p3b_clockB_primary_distortion.csv")
    cb_m4 = cb[cb["database"] == "MIMIC-IV"].set_index("drug_key")
    ac = pd.read_csv(TAB / "table_p3b_active_comparator_vanc.csv")
    ac_m4 = ac[ac["database"] == "MIMIC-IV"]
    sh = pd.read_csv(TAB / "table_p3b_shapley_bias_decomposition.csv")
    sh_m4 = sh[sh["database"] == "MIMIC-IV"].set_index("drug_key")
    p5o = pd.read_csv(TAB / "table_p3b_5paradigm_outcome_impact.csv")
    tdm = pd.read_csv(TAB / "table_p3a_vanc_tdm_4cell_ascertainment.csv")
    tdm_all = tdm[tdm["stratum"] == "All_High_eMAR"].set_index("cell")

    def _r2(val: float) -> str:
        return f"{Decimal(str(float(val))).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP):+}"

    p_short = {
        "P1_rx_new_start": "New-Start Rx",
        "P2_rx_plus_icu": "Rx+ICU Pump",
        "P3_raw_emar_unclean": "Raw eMAR",
        "P4_clean_emar_only": "Clean eMAR Only",
    }

    rows = []
    for dk, arch, name, route, tok, ca_probe, cb_key in ARCHETYPE_SPECS:
        r2row = p2.loc[dk]
        wrow = wf.loc[tok] if tok in wf.index else None

        # Dominant workflow feature from primary matched token
        prn = float(wrow["m4_pct_prn_or_sliding_rx"]) if wrow is not None else np.nan
        once = float(wrow["m4_pct_once_stat_rx"]) if wrow is not None else np.nan
        pyx = float(wrow["m4_pct_ed_pyxis_vs_rx_plus_pyx"]) if wrow is not None else np.nan
        exp_ng_share = 100.0 * float(r2row["m4_st2a_explicit_ng"]) / max(1.0, float(r2row["m4_st2a_explicit_ng"] + r2row["m4_st2b_no_admin_doc"]))
        if dk in ("heparin_iv_therapeutic", "heparin_subq_prophylactic"):
            wf_note = f"Parent token PRN {prn:.1f}% (pooled); ICU admin {float(r2row['m4_icu_share_of_admin']):.1f}%"
        elif dk == "potassium_chloride_replacement":
            wf_note = f"PRN/sliding {prn:.1f}% (repl. tok); ICU pump-only r4 {float(r2row['m4_r4_emar_absent_given_icu']):.1f}%"
        elif dk == "insulin":
            wf_note = f"PRN/sliding {prn:.1f}%; explicit non-admin {exp_ng_share:.1f}%"
        elif dk == "magnesium_sulfate_iv":
            wf_note = f"PRN/sliding {prn:.1f}%; ONCE/STAT {once:.1f}%"
        elif dk == "warfarin":
            wf_note = f"ONCE/STAT {once:.1f}%; ED Pyxis {pyx:.1f}%"
        elif dk == "methylprednisolone_iv":
            wf_note = f"ONCE/STAT {once:.1f}%; ED Pyxis {pyx:.1f}%"
        elif dk in ("vancomycin_iv", "cefepime"):
            wf_note = f"ED Pyxis {pyx:.1f}%; ONCE/STAT {once:.1f}%"
        else:
            wf_note = f"ONCE/STAT {once:.1f}%; r3 upstream {float(r2row['m4_r3_missing_rx_has_ord']):.1f}%"

        # Acute PD (MIMIC-IV)
        if ca_probe and ca_probe in ca_act.index:
            cr = ca_act.loc[ca_probe]
            pd_str = f"{float(cr['hit_pct_11']):.1f}% / {float(cr['hit_pct_01']):.1f}% vs {float(cr['hit_pct_10']):.1f}%"
        elif dk == "vancomycin_iv":
            pd_str = (
                f"TDM >=5: {float(tdm_all.loc['Rx1_Adm1', 'tdm_ge5_pct']):.1f}% / "
                f"{float(tdm_all.loc['Rx0_Adm1', 'tdm_ge5_pct']):.1f}% vs "
                f"{float(tdm_all.loc['Rx1_Adm0', 'tdm_ge5_pct']):.1f}%*"
            )
        else:
            pd_str = "—"

        # Landmark delta RD (MIMIC-IV, icu_before_6h)
        if cb_key in cb_m4.index:
            br = cb_m4.loc[cb_key]
            est, lo, hi = 100 * float(br["delta_rd"]), 100 * float(br["delta_rd_lo"]), 100 * float(br["delta_rd_hi"])
            if cb_key == "insulin":
                cb_str = f"{est:+.2f} ({lo:+.3f} to {hi:+.3f})"
            else:
                cb_str = f"{est:+.2f} ({lo:+.2f} to {hi:+.2f})"
            sr = sh_m4.loc[cb_key]
            fp_fn_str = f"FP {_r2(sr['contrib_fp_10_pct'])} / FN {_r2(sr['contrib_fn_01_pct'])}"
        elif cb_key == "vpt_vs_cefepime":
            ar = ac_m4[ac_m4["comparison"].str.contains(r"Cefepime \(24h, ev_aki_s1")].iloc[0]
            cb_str = f"VPT vs Vanc+Cef: {float(ar['delta_rd_total_pct']):+.2f} ({float(ar['delta_rd_lo_pct']):+.2f} to {float(ar['delta_rd_hi_pct']):+.2f})"
            sr = sh_m4.loc["vpt_vs_cefepime"]
            fp_fn_str = f"FP {float(sr['contrib_fp_10_pct']):+.2f} / FN {float(sr['contrib_fn_01_pct']):+.2f}"
        elif cb_key == "vpt_vs_meropenem":
            ar = ac_m4[ac_m4["comparison"].str.contains(r"Meropenem \(24h, ev_aki_s1")].iloc[0]
            cb_str = f"VPT vs Vanc+Mero: {float(ar['delta_rd_total_pct']):+.2f} ({float(ar['delta_rd_lo_pct']):+.2f} to {float(ar['delta_rd_hi_pct']):+.2f})"
            sr = sh_m4.loc["vpt_vs_meropenem"]
            fp_fn_str = f"FP {float(sr['contrib_fp_10_pct']):+.2f} / FN {float(sr['contrib_fn_01_pct']):+.2f}"
        else:
            cb_str = "—"
            fp_fn_str = "—"

        # Max absolute comparator pipeline RD diff vs rx2mar (tie-break by |rd_pct - P5 rd_pct| & |bias_log_or|)
        sp_all = p5o[p5o["drug_key"] == dk]
        sp = sp_all[sp_all["paradigm"] != "P5_rx2mar_reconciled"].copy()
        if len(sp):
            p5_rd = float(sp_all.loc[sp_all["paradigm"] == "P5_rx2mar_reconciled", "rd_pct"].iloc[0])
            sp["_abs_bias"] = sp["bias_rd_vs_rx2mar_pct"].abs()
            sp["_abs_raw_gap"] = (sp["rd_pct"] - p5_rd).abs()
            sp["_abs_lor"] = sp["bias_log_or_vs_rx2mar"].abs()
            mr = sp.sort_values(["_abs_bias", "_abs_raw_gap", "_abs_lor"], ascending=False).iloc[0]
            max_pipe = f"{float(mr['bias_rd_vs_rx2mar_pct']):+.2f} ({p_short[mr['paradigm']]})"
        else:
            max_pipe = "—"

        rows.append({
            "drug_key": dk,
            "archetype": arch,
            "drug": f"{name} ({route})",
            "m4_n_any": int(r2row["m4_n_any_exposed"]),
            "m4_r1_pct": round(float(r2row["m4_r1_rx_not_given_act"]), 2),
            "m4_r2_pct": round(float(r2row["m4_r2_admin_no_rx_act"]), 2),
            "m4_r3_pct": round(float(r2row["m4_r3_missing_rx_has_ord"]), 2),
            "m4_r4_pct": round(float(r2row["m4_r4_emar_absent_given_icu"]), 2) if pd.notna(r2row["m4_r4_emar_absent_given_icu"]) else np.nan,
            "nw_r1_pct": round(float(r2row["nw_r1_rx_not_given_act"]), 2),
            "nw_r2_pct": round(float(r2row["nw_r2_admin_no_rx_act"]), 2),
            "primary_token_workflow_driver": wf_note,
            "m4_acute_pd_11_01_vs_10": pd_str,
            "m4_landmark_delta_rd_pp_95ci": cb_str,
            "m4_shapley_fp_fn_pp": fp_fn_str,
            "m4_max_pipeline_diff_vs_rx2mar_pp": max_pipe,
        })
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table_main2_11core_drugs_master.csv", index=False)
    return df


def build_qba_ppv_flip() -> pd.DataFrame:
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    tr = m4[m4["era_group"] == "emar_2017_2019"].copy()
    te_raw = m4[m4["in_holdout_2020_2022_strict"] == 1].copy()
    te = te_raw[~te_raw["subject_id"].isin(set(tr["subject_id"]))].copy()

    specs = [
        ("Insulin -> Hypoglycemia <70", "ev_hypo70_72", "insulin_rx_act24", "insulin_admin24",
         lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_rx_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna()),
        ("KCl Replacement -> Hyperkalemia >=5.5", "ev_hyperk55_72", "potassium_chloride_replacement_rx_act24", "potassium_chloride_replacement_admin24",
         lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna()),
        ("IV MgSO4 -> Hypermagnesemia >=2.6 (excl OBS)", "ev_hypermg26_72", "magnesium_sulfate_iv_rx_act24", "magnesium_sulfate_iv_admin24",
         lambda d: (d["is_obs_service"] == 0) & (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna()),
        ("IV Methylpred -> Hyperglycemia >=200", "ev_hyperglu200_72", "methylprednisolone_iv_rx_act24", "methylprednisolone_iv_admin24",
         lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna()),
        ("Warfarin -> INR >=4.0 (24-120h)", "ev_inr40_120", "warfarin_rx_act24", "warfarin_admin24",
         lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0)),
    ]

    def _ppv(d, rx, adm):
        sub = d[d[rx] == 1]
        return 100.0 * float((sub[adm] == 1).mean()) if len(sub) else np.nan, int(len(sub))

    rows = []
    for label, ev, rx, adm, fn in specs:
        d_tr, d_te = tr[fn(tr)], te[fn(te)]
        p1_tr, n1_tr = _ppv(d_tr[d_tr[ev] == 1], rx, adm)
        p0_tr, n0_tr = _ppv(d_tr[d_tr[ev] == 0], rx, adm)
        p1_te, n1_te = _ppv(d_te[d_te[ev] == 1], rx, adm)
        p0_te, n0_te = _ppv(d_te[d_te[ev] == 0], rx, adm)
        g_tr, g_te = p1_tr - p0_tr, p1_te - p0_te
        rows.append({
            "pair": label,
            "n_2017_2019": len(d_tr), "n_rx_y1_1719": n1_tr, "n_rx_y0_1719": n0_tr,
            "ppv_y1_1719_pct": round(p1_tr, 2), "ppv_y0_1719_pct": round(p0_tr, 2),
            "ppv_gap_1719_pp": round(g_tr, 2),
            "n_2020_2022": len(d_te), "n_rx_y1_2022": n1_te, "n_rx_y0_2022": n0_te,
            "ppv_y1_2022_pct": round(p1_te, 2), "ppv_y0_2022_pct": round(p0_te, 2),
            "ppv_gap_2022_pp": round(g_te, 2),
            "gap_shift_pp": round(g_te - g_tr, 2),
            "sign_flipped": bool((g_tr * g_te) < 0),
        })
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table_s_qba_ppv_temporal_flip.csv", index=False)
    return df


def build_nwicu_seen_unseen() -> pd.DataFrame:
    df_wf = pd.read_csv(TAB / "table_m1_formulary_drug_workflow_features_708.csv")
    nwv_ref = pd.read_csv(TAB / "table_m1_nwicu_external_workflow_validation.csv")
    cont_cols = [
        "m4_pct_prn_or_sliding_rx", "m4_pct_once_stat_rx", "m4_pct_asdir_rx",
        "m4_pct_ed_pyxis_vs_rx_plus_pyx", "m4_pct_icu_pt_among_rx", "m4_pct_ed_admit_among_rx",
        "m4_pct_floor_bulk_rx", "m4_pct_iv_proc_rx",
        "m4_rx_pct_iv", "m4_rx_pct_sc", "m4_rx_pct_local", "m4_rx_pct_im", "m4_rx_pct_unres",
    ]
    def _pool(s):
        return s.fillna("NonSystemic_Supportive_Vaccine").replace({
            "Vaccine_Immunization": "NonSystemic_Supportive_Vaccine",
            "Diagnostic_Contrast_and_Supportive": "NonSystemic_Supportive_Vaccine",
        })
    rx_p = df_wf["wf_rx_rows"].fillna(0) > 0
    rows = []
    for oc, ol, nc, nd_col in [
        ("m4_r1_pct", "r1_Ordered_Not_Given", "nw_r1_pct", "nw_n_adm_rx"),
        ("m4_r2_pct", "r2_Given_Without_Rx", "nw_r2_pct", "nw_n_adm_admin"),
    ]:
        tr = df_wf[(df_wf["m4_min_pat_den"] >= 385) & df_wf[oc].notna() & rx_p].copy()
        dtr = pd.get_dummies(_pool(tr["formulary_domain"]), prefix="dom", dtype=float)
        top = dtr.sum().idxmax()
        rdom = [c for c in sorted(dtr.columns) if c != top]
        Xtr = np.column_stack([np.ones(len(tr)), tr[cont_cols].fillna(0).to_numpy() / 100.0, dtr.reindex(columns=rdom, fill_value=0).to_numpy()])
        res = sm.GLM(np.clip(tr[oc].to_numpy() / 100.0, 0, 1), Xtr, family=sm.families.Binomial()).fit(maxiter=100)
        assert res.converged
        ttoks = set(tr["clean_tok"])

        nw50 = df_wf[df_wf[nc].notna() & df_wf[oc].notna() & (df_wf[nd_col].fillna(0) >= 50) & rx_p].copy()
        dnw = pd.get_dummies(_pool(nw50["formulary_domain"]), prefix="dom", dtype=float)
        Xnw = np.column_stack([np.ones(len(nw50)), nw50[cont_cols].fillna(0).to_numpy() / 100.0, dnw.reindex(columns=rdom, fill_value=0).to_numpy()])
        nw50["pred"] = 100.0 * np.clip(res.predict(Xnw), 0, 1)
        nw50["in_train"] = nw50["clean_tok"].isin(ttoks)

        ref = nwv_ref[(nwv_ref["outcome"] == ol) & (nwv_ref["nwicu_cohort"] == "NWICU_Matched_DenGe50")].iloc[0]
        assert abs(float(stats.spearmanr(nw50["pred"], nw50[nc]).statistic) - float(ref["mimic_model_spearman_rho"])) < 5e-4

        for label, mask in [
            ("All_matched_Nge50", np.ones(len(nw50), dtype=bool)),
            ("High_precision_Nge385", nw50[nd_col].to_numpy() >= 385),
            ("In_train_N270_overlap", nw50["in_train"].to_numpy()),
            ("Strictly_unseen_Nge50", ~nw50["in_train"].to_numpy()),
        ]:
            s = nw50.loc[mask]
            rm, pm = stats.spearmanr(s["pred"], s[nc])
            rd, pd_v = stats.spearmanr(s[oc], s[nc])
            ynw, pr, ym4 = s[nc].to_numpy(), s["pred"].to_numpy(), s[oc].to_numpy()
            sst = float(np.sum((ynw - ynw.mean()) ** 2))
            oos_r2 = 1.0 - float(np.sum((ynw - pr) ** 2)) / sst if sst > 1e-12 else np.nan
            slp, itc, *_ = stats.linregress(pr, ynw)
            rows.append({
                "outcome": ol, "subset": label, "n_drugs": len(s),
                "n_unique_parents": int(s["ingredient_parent"].nunique()),
                "reg_spearman_rho": round(float(rm), 4), "reg_spearman_p": float(pm),
                "direct_m4_spearman_rho": round(float(rd), 4), "direct_m4_spearman_p": float(pd_v),
                "reg_raw_oos_r2": round(float(oos_r2), 4), "reg_mae_pp": round(float(np.mean(np.abs(ynw - pr))), 2),
                "direct_m4_mae_pp": round(float(np.mean(np.abs(ynw - ym4))), 2),
                "cal_intercept_pp": round(float(itc), 2), "cal_slope": round(float(slp), 3),
            })
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table_s_m1_nwicu_seen_unseen_split.csv", index=False)
    return df


def main() -> None:
    t2 = build_table2_master()
    if B6_SRC is not None and B6_SRC.exists():
        shutil.copy2(B6_SRC / "b6_shapley_summary.csv", TAB / "table_s_b6_timing_shapley_summary.csv")
        shutil.copy2(B6_SRC / "formulary_708_with_b6_and_48h.csv", TAB / "table_s_formulary_708_with_b6_and_48h.csv")
    else:
        assert (TAB / "table_s_b6_timing_shapley_summary.csv").exists(), "Missing persisted table_s_b6_timing_shapley_summary.csv; set RX2MAR_B6_SRC."
        assert (TAB / "table_s_formulary_708_with_b6_and_48h.csv").exists(), "Missing persisted table_s_formulary_708_with_b6_and_48h.csv; set RX2MAR_B6_SRC."
    qppv = build_qba_ppv_flip()
    nwsu = build_nwicu_seen_unseen()

    print("=== TABLE 2 MASTER (11 CORE DRUGS) ===")
    print(t2[["drug", "m4_r1_pct", "m4_r2_pct", "m4_r4_pct", "nw_r1_pct", "nw_r2_pct", "m4_landmark_delta_rd_pp_95ci", "m4_shapley_fp_fn_pp", "m4_max_pipeline_diff_vs_rx2mar_pp"]].to_string(index=False))
    print("\n=== TABLE 2 WORKFLOW + PD ===")
    print(t2[["drug", "primary_token_workflow_driver", "m4_acute_pd_11_01_vs_10"]].to_string(index=False))
    print("\n=== QBA PPV TEMPORAL FLIP (2017-2019 vs 2020-2022) ===")
    print(qppv[["pair", "ppv_y1_1719_pct", "ppv_y0_1719_pct", "ppv_gap_1719_pp", "ppv_y1_2022_pct", "ppv_y0_2022_pct", "ppv_gap_2022_pp", "sign_flipped"]].to_string(index=False))
    print("\n=== NWICU SEEN / UNSEEN SPLIT ===")
    print(nwsu[["outcome", "subset", "n_drugs", "reg_spearman_rho", "reg_spearman_p", "direct_m4_spearman_rho", "reg_raw_oos_r2", "reg_mae_pp"]].to_string(index=False))


if __name__ == "__main__":
    main()
