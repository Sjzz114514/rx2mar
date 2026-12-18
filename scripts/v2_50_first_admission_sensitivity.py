"""
Additive First-Admission-Per-Patient (1-per-subject_id) Sensitivity Analysis.
Evaluates whether unclustered repeated admissions affect:
  (A) Clock A acute pharmacodynamic triangulation (MIMIC-IV & NWICU)
  (B) Clock A baseline-stratified withholding gradients (Warfarin INR & Insulin Glucose)
  (C) Clock B outcome-differential misclassification tests (Fisher/chi-square Se/Sp; MIMIC-IV & NWICU)

Read-only with respect to all locked Protocol v2.4 files and warehouses.
Emits strictly aggregate CSV summaries (zero patient-level data).
"""
from __future__ import annotations

import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.audit import differential_misclassification_test
from rx2mar.outcomes import pd_triangulation_ancova

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"


def dedup_first_admission(df: pd.DataFrame, coh_meta: pd.DataFrame) -> pd.DataFrame:
    """Keep each subject_id's earliest qualifying admission by (admittime, hadm_id)."""
    work = df.copy()
    if "hadm_id" not in work.columns:
        work = work.reset_index()
    need_cols = [c for c in ["subject_id", "admittime"] if c not in work.columns]
    if need_cols:
        work = work.merge(coh_meta[["hadm_id"] + need_cols], on="hadm_id", how="left")
    work = work.sort_values(["subject_id", "admittime", "hadm_id"], kind="mergesort")
    work = work.drop_duplicates(subset=["subject_id"], keep="first")
    return work


def run_pd_probe_dual(
    coh: pd.DataFrame,
    ev_all: pd.DataFrame,
    labs_all: pd.DataFrame,
    drug_key: str,
    lab_type: str,
    base_lo: float,
    post_lo: float,
    post_hi: float,
    base_filter_fn,
    jump_fn,
    eq_margin: float,
    db_name: str,
    probe_label: str,
    extra_coh_filter=None,
    pick_mode: str = "first",
    target_hr: float = 72.0,
    log_ratio: bool = False,
    match_nwicu_ref: bool = False,
) -> list[dict]:
    """Exact v2_12 probe logic returning BOTH full-admissions and 1st-qualifying-admission-per-patient."""
    ev = ev_all[ev_all["drug_key"] == drug_key].copy()
    if extra_coh_filter is not None:
        valid_ids = set(coh.loc[extra_coh_filter(coh), "hadm_id"])
        ev = ev[ev["hadm_id"].isin(valid_ids)]

    ev["grp"] = ev["rx_act24"].astype(str) + ev["admin24"].astype(str)
    ev = ev[ev["grp"].isin(["11", "10", "01"])].copy()
    if not len(ev):
        return []

    labs = labs_all[labs_all["lab_type"] == lab_type].copy()
    labs = labs[labs["hadm_id"].isin(set(ev["hadm_id"]))]
    if "exit_hr" in coh.columns:
        ex_map = coh.set_index("hadm_id")["exit_hr"]
        labs = labs[labs["hrs"] <= (labs["hadm_id"].map(ex_map) + 1e-9)].copy()

    coh_meta = coh[["hadm_id", "subject_id", "admittime"]].drop_duplicates("hadm_id")
    results = []

    for comp_name, grp_list, anchor_mode in [
        ("common_opportunity_11_vs_10", ["11", "10"], "decision"),
        ("actual_admin_01_vs_11_and_10", ["11", "01", "10"], "actual"),
    ]:
        sub_ev = ev[ev["grp"].isin(grp_list)].copy()
        if "exit_hr" in coh.columns:
            ex_ev = sub_ev["hadm_id"].map(coh.set_index("hadm_id")["exit_hr"])
            sub_ev["emar_sched_hr"] = sub_ev["emar_sched_hr"].where(sub_ev["emar_sched_hr"] <= ex_ev + 1e-9, np.nan)
        if anchor_mode == "decision":
            sub_ev["t0"] = sub_ev["emar_sched_hr"].where(sub_ev["emar_sched_hr"].notna(), sub_ev["rx_start_hr"])
        else:
            sub_ev["t0"] = np.where(
                sub_ev["admin24"] == 1,
                sub_ev["first_admin_24h"],
                sub_ev["emar_sched_hr"].where(sub_ev["emar_sched_hr"].notna(), sub_ev["rx_start_hr"]),
            )
        sub_ev = sub_ev.dropna(subset=["t0"])

        m = labs.merge(
            sub_ev[["hadm_id", "grp", "admin24", "t0", "first_admin_24h", "first_admin_any120"]],
            on="hadm_id", how="inner",
        )
        m["rel"] = m["hrs"] - m["t0"]

        t_base_cap = np.where(
            (m["admin24"] == 1) & m["first_admin_24h"].notna(),
            np.minimum(m["t0"], m["first_admin_24h"]),
            m["t0"],
        )
        b_df = m[(m["rel"] >= base_lo) & (m["hrs"] < t_base_cap)].sort_values("hrs").groupby("hadm_id").last()
        b_cols = ["valuenum"] + (["ref_range_lower", "ref_range_upper"] if match_nwicu_ref else [])
        b_df = b_df[b_cols].rename(columns={"valuenum": "bval", "ref_range_lower": "b_rlo", "ref_range_upper": "b_rhi"})

        p_sub = m[(m["rel"] >= post_lo) & (m["rel"] <= post_hi)].copy()
        p_sub = p_sub[~((p_sub["admin24"] == 1) & p_sub["first_admin_24h"].notna() & (p_sub["hrs"] <= p_sub["first_admin_24h"]))].copy()
        p_sub_cens = p_sub[~((p_sub["admin24"] == 0) & p_sub["first_admin_any120"].notna() & (p_sub["first_admin_any120"] <= p_sub["hrs"]))].copy()

        if pick_mode == "nearest_target":
            p_sub_cens["dist"] = (p_sub_cens["rel"] - target_hr).abs()
            p_df = p_sub_cens.sort_values("dist").groupby("hadm_id").first()
        else:
            p_df = p_sub_cens.sort_values("rel").groupby("hadm_id").first()

        p_cols = ["valuenum", "rel"] + (["ref_range_lower", "ref_range_upper"] if match_nwicu_ref else [])
        p_df = p_df[p_cols].rename(columns={"valuenum": "pval", "rel": "elapsed_hr", "ref_range_lower": "p_rlo", "ref_range_upper": "p_rhi"})

        j_full = sub_ev.set_index("hadm_id")[["grp", "t0"]].join(b_df, how="inner").join(p_df, how="inner")
        if match_nwicu_ref:
            j_full = j_full[
                j_full["b_rlo"].notna() & j_full["b_rhi"].notna()
                & (j_full["b_rlo"] == j_full["p_rlo"]) & (j_full["b_rhi"] == j_full["p_rhi"])
            ].copy()
        j_full = j_full[base_filter_fn(j_full["bval"])].copy()
        if len(j_full) < 15:
            continue

        if log_ratio:
            j_full["outcome_val"] = np.log(j_full["pval"] / j_full["bval"])
            j_full["delta"] = j_full["outcome_val"]
            anc_post = "outcome_val"
        else:
            j_full["delta"] = j_full["pval"] - j_full["bval"]
            anc_post = "pval"
        j_full["hit"] = jump_fn(j_full["bval"], j_full["pval"]).astype(int)

        j_first = dedup_first_admission(j_full.reset_index(), coh_meta)

        for sample_type, j_cur in [("full_admissions", j_full.reset_index()), ("first_admission_per_patient", j_first)]:
            anc = pd_triangulation_ancova(
                j_cur, post_col=anc_post, base_col="bval", group_col="grp",
                ref_group="10", elapsed_col="elapsed_hr", eq_margin=eq_margin,
            )
            row = {
                "database": db_name,
                "probe": probe_label,
                "comparison": comp_name,
                "sample": sample_type,
                "n_total": len(j_cur),
            }
            for g in ["11", "01", "10"]:
                sub_g = j_cur[j_cur["grp"] == g]
                row[f"n_{g}"] = len(sub_g)
                row[f"base_med_{g}"] = round(float(sub_g["bval"].median()), 3) if len(sub_g) else np.nan
                row[f"delta_med_{g}"] = round(float(sub_g["delta"].median()), 3) if len(sub_g) else np.nan
                row[f"hit_pct_{g}"] = round(float(100.0 * sub_g["hit"].mean()), 1) if len(sub_g) else np.nan

            g11 = j_cur[j_cur["grp"] == "11"]["delta"]
            g01 = j_cur[j_cur["grp"] == "01"]["delta"]
            g10 = j_cur[j_cur["grp"] == "10"]["delta"]
            ok_11_10 = (len(g11) >= 10) and (len(g10) >= 10)
            ok_01_10 = (len(g01) >= 10) and (len(g10) >= 10)
            ok_01_11 = (len(g01) >= 10) and (len(g11) >= 10)
            row["mw_p_11_vs_10"] = float(stats.mannwhitneyu(g11, g10).pvalue) if ok_11_10 else np.nan
            row["mw_p_01_vs_10"] = float(stats.mannwhitneyu(g01, g10).pvalue) if ok_01_10 else np.nan
            row["ancova_diff_11_vs_10"] = round(anc.get("adj_diff_11_vs_10", np.nan), 4) if ok_11_10 else np.nan
            row["ancova_p_11_vs_10"] = anc.get("adj_p_11_vs_10", np.nan) if ok_11_10 else np.nan
            row["ancova_diff_01_vs_10"] = round(anc.get("adj_diff_01_vs_10", np.nan), 4) if ok_01_10 else np.nan
            row["ancova_p_01_vs_10"] = anc.get("adj_p_01_vs_10", np.nan) if ok_01_10 else np.nan
            row["ancova_diff_01_vs_11"] = round(anc.get("adj_diff_01_vs_11", np.nan), 4) if ok_01_11 else np.nan
            row["tost_01_vs_11_p"] = anc.get("tost_01_vs_11_p", np.nan) if ok_01_11 else np.nan
            row["tost_equiv_005"] = anc.get("tost_01_vs_11_equiv_005", np.nan) if ok_01_11 else np.nan
            results.append(row)

    return results


def main() -> None:
    t0 = time.time()
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    m4_ev = pd.read_parquet(WH / "mimic4_v2_clockA_events.parquet")
    m4_lb = pd.read_parquet(WH / "mimic4_v2_clockA_labs.parquet")

    nw = pd.read_parquet(WH / "nwicu_v2_cohort.parquet")
    nw_ev = pd.read_parquet(WH / "nwicu_v2_clockA_events.parquet")
    nw_lb = pd.read_parquet(WH / "nwicu_v2_clockA_labs.parquet")

    # ------------------------------------------------------------------
    # PART A: Clock A Acute Pharmacodynamic Triangulation
    # ------------------------------------------------------------------
    pd_rows = []
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "magnesium_sulfate_iv", "mg", -6.0, 2.0, 8.0,
        lambda b: b < 2.0, lambda b, p: (p - b) >= 0.3, 0.15,
        "MIMIC-IV", "IV MgSO4 (excl OBS) -> 2-8h ΔMg",
        extra_coh_filter=lambda d: d["is_obs_service"] == 0,
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "magnesium_sulfate_iv", "mg", -6.0, 2.0, 8.0,
        lambda b: b < 2.0, lambda b, p: (p - b) >= 0.3, 0.15,
        "NWICU", "IV MgSO4 -> 2-8h ΔMg",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: (p - b) >= 40.0, 15.0,
        "MIMIC-IV", "IV Methylpred -> 4-12h ΔGlu (all)",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: (p - b) >= 40.0, 15.0,
        "MIMIC-IV", "IV Methylpred -> 4-12h ΔGlu (steroid/insulin-free sens)",
        extra_coh_filter=lambda d: (d["insulin_admin24"] == 0) & (d["other_steroid_72h"] == 0),
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: (p - b) >= 40.0, 15.0,
        "NWICU", "IV Methylpred -> 4-12h ΔGlu",
    )
    for lbl, fn in [
        ("Warfarin (base INR <= 1.5, naive/low)", lambda b: b <= 1.5),
        ("Warfarin (1.5 < base INR <= 2.0, subther)", lambda b: (b > 1.5) & (b <= 2.0)),
        ("Warfarin (2.0 < base INR < 3.0, therapeutic)", lambda b: (b > 2.0) & (b < 3.0)),
        ("Warfarin (base INR >= 3.0, high/titration-hold)", lambda b: b >= 3.0),
    ]:
        pd_rows += run_pd_probe_dual(
            m4_hi, m4_ev, m4_lb, "warfarin", "inr", -24.0, 24.0, 96.0,
            fn, lambda b, p: (p - b) >= 0.3, 0.25,
            "MIMIC-IV", lbl,
            extra_coh_filter=lambda d: d["vitk_given_120h"] == 0,
            pick_mode="nearest_target", target_hr=72.0,
        )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "warfarin", "pt", -24.0, 24.0, 96.0,
        lambda b: b > 0, lambda b, p: (p / b) >= 1.2, 0.15,
        "NWICU", "Warfarin -> 24-96h log(PT_post/PT_base) [matched ref interval]",
        extra_coh_filter=lambda d: d["vitk_given_120h"] == 0,
        pick_mode="nearest_target", target_hr=72.0, log_ratio=True, match_nwicu_ref=True,
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "heparin_iv_therapeutic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: (p - b) >= 15.0, 10.0,
        "MIMIC-IV", "Therapeutic IV Heparin -> 2-12h ΔaPTT",
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "heparin_iv_therapeutic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: (p - b) >= 15.0, 10.0,
        "NWICU", "Therapeutic IV Heparin -> 2-12h ΔaPTT",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "heparin_subq_prophylactic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: (p - b) >= 15.0, 10.0,
        "MIMIC-IV", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT",
        extra_coh_filter=lambda d: d["heparin_iv_therapeutic_admin24"] == 0,
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "heparin_subq_prophylactic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: (p - b) >= 15.0, 10.0,
        "NWICU", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT",
        extra_coh_filter=lambda d: d["heparin_iv_therapeutic_admin24"] == 0,
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "insulin", "glu", -6.0, 1.0, 6.0,
        lambda b: b >= 140.0, lambda b, p: (p - b) <= -30.0, 15.0,
        "MIMIC-IV", "Insulin (counter-example: sliding-scale feedback) -> 1-6h ΔGlu",
    )
    for ilbl, ifn in [
        ("Insulin (base Glu <= 140, normoglycemic/hold)", lambda b: b <= 140.0),
        ("Insulin (140 < base Glu <= 180, mild)", lambda b: (b > 140.0) & (b <= 180.0)),
        ("Insulin (180 < base Glu <= 250, moderate)", lambda b: (b > 180.0) & (b <= 250.0)),
        ("Insulin (base Glu > 250, severe hyperglyc)", lambda b: b > 250.0),
    ]:
        pd_rows += run_pd_probe_dual(
            m4_hi, m4_ev, m4_lb, "insulin", "glu", -6.0, 1.0, 6.0,
            ifn, lambda b, p: (p - b) <= -30.0, 15.0,
            "MIMIC-IV", ilbl,
        )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "potassium_chloride_replacement", "k", -6.0, 2.0, 8.0,
        lambda b: b < 3.5, lambda b, p: (p - b) >= 0.3, 0.15,
        "MIMIC-IV", "KCl Replacement (all, w/ maint fluid confounding) -> 2-8h ΔK",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "potassium_chloride_replacement", "k", -6.0, 2.0, 8.0,
        lambda b: b < 3.5, lambda b, p: (p - b) >= 0.3, 0.15,
        "MIMIC-IV", "KCl Replacement (excl KCl maint IV fluids) -> 2-8h ΔK",
        extra_coh_filter=lambda d: d["kcl_maint_iv_72h"] == 0,
    )

    df_pd = pd.DataFrame(pd_rows)

    # Verify exact 1:1 reproduction of published table_p3a_clockA_triangulation.csv on full_admissions
    ref_ca = pd.read_csv(OUT / "table_p3a_clockA_triangulation.csv")
    got_ca = df_pd[df_pd["sample"] == "full_admissions"].drop(columns=["sample"]).reset_index(drop=True)
    assert len(got_ca) == len(ref_ca), f"Row count mismatch: {len(got_ca)} vs {len(ref_ca)}"
    for col in ["n_total", "n_11", "n_01", "n_10", "hit_pct_11", "hit_pct_01", "hit_pct_10", "mw_p_11_vs_10", "ancova_p_11_vs_10"]:
        a = pd.to_numeric(got_ca[col], errors="coerce")
        b = pd.to_numeric(ref_ca[col], errors="coerce")
        diff = (a - b).abs().max()
        assert np.isnan(diff) or diff < 1e-10, f"Primary reproduction drift in {col}: max_diff={diff}"
    print("[PASS] Clock A full_admissions reproduced published table_p3a_clockA_triangulation.csv to <1e-10.")

    # ------------------------------------------------------------------
    # PART B: Insulin Sliding-Scale Withholding Gradient (1st-admission)
    # ------------------------------------------------------------------
    m4_meta = m4_hi[["hadm_id", "subject_id", "admittime"]].drop_duplicates("hadm_id")
    ins_ev = m4_ev[m4_ev["drug_key"] == "insulin"].copy()
    ins_ev["t0"] = np.where(
        ins_ev["admin24"] == 1,
        ins_ev["first_admin_24h"],
        ins_ev["emar_sched_hr"].where(ins_ev["emar_sched_hr"].notna(), ins_ev["rx_start_hr"]),
    )
    ins_g = m4_lb[m4_lb["lab_type"] == "glu"].merge(
        ins_ev[["hadm_id", "rx_act24", "admin24", "t0"]].dropna(subset=["t0"]), on="hadm_id"
    )
    ins_pre = ins_g[(ins_g["hrs"] >= ins_g["t0"] - 6.0) & (ins_g["hrs"] < ins_g["t0"])].sort_values("hrs").groupby("hadm_id").last()
    ins_pre = ins_pre.join(m4_hi.set_index("hadm_id")[["insulin_emar_ss24"]], how="inner").reset_index()
    ins_pre_rx = ins_pre[ins_pre["rx_act24"] == 1].copy()
    ins_pre_rx_first = dedup_first_admission(ins_pre_rx, m4_meta)

    fb_rows = []
    for s_name, df_s in [("full_admissions", ins_pre_rx), ("first_admission_per_patient", ins_pre_rx_first)]:
        for lbl, lo, hi in [("<=140", -1e9, 140.0), ("141-180", 140.0, 180.0), ("181-250", 180.0, 250.0), (">250", 250.0, 1e9)]:
            sub_i = df_s[(df_s["valuenum"] > lo) & (df_s["valuenum"] <= hi)]
            fb_rows.append({
                "drug": "Insulin (base Glu mg/dL)",
                "stratum": lbl,
                "sample": s_name,
                "n_rx_active": len(sub_i),
                "pct_not_given_r1": round(100.0 * (sub_i["admin24"] == 0).mean(), 1) if len(sub_i) else np.nan,
                "pct_explicit_sliding_scale_ng": round(100.0 * (sub_i["insulin_emar_ss24"] == 1).mean(), 1) if len(sub_i) else np.nan,
            })

    # Warfarin INR withholding gradient (from actual common-opportunity active warfarin admissions across 4 INR strata)
    for lbl in [
        "Warfarin (base INR <= 1.5, naive/low)",
        "Warfarin (1.5 < base INR <= 2.0, subther)",
        "Warfarin (2.0 < base INR < 3.0, therapeutic)",
        "Warfarin (base INR >= 3.0, high/titration-hold)",
    ]:
        for s_name in ["full_admissions", "first_admission_per_patient"]:
            r = df_pd[(df_pd["probe"] == lbl) & (df_pd["comparison"] == "common_opportunity_11_vs_10") & (df_pd["sample"] == s_name)].iloc[0]
            fb_rows.append({
                "drug": "Warfarin (base INR)",
                "stratum": lbl.split("(", 1)[1].rstrip(")"),
                "sample": s_name,
                "n_rx_active": int(r["n_total"]),
                "pct_not_given_r1": round(100.0 * r["n_10"] / max(1, r["n_total"]), 1),
                "pct_explicit_sliding_scale_ng": np.nan,
            })
    df_fb = pd.DataFrame(fb_rows)

    # ------------------------------------------------------------------
    # PART C: Clock B Differential-Misclassification Tests (Fisher/chi-square)
    # ------------------------------------------------------------------
    pairs = [
        (
            "1. IV MgSO4 -> Hypermagnesemia >=2.6 (24-72h, excl OBS)",
            "magnesium_sulfate_iv", "ev_hypermg26_72",
            lambda d: (d["is_obs_service"] == 0) & (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna(),
        ),
        (
            "2. IV Methylpred -> Hyperglycemia >=200 (24-72h)",
            "methylprednisolone_iv", "ev_hyperglu200_72",
            lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
            lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
        ),
        (
            "3. Warfarin -> Supratherapeutic INR >=4.0 (24-120h)",
            "warfarin", "ev_inr40_120",
            lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0),
            None,
        ),
        (
            "4. Therapeutic IV Heparin -> aPTT >100s (24-96h, Low-Discordance Positive PD Control)",
            "heparin_iv_therapeutic", "ev_aptt100_96",
            lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_aptt100_96"] == 0) & d["base_aptt"].notna() & d["base_cr"].notna(),
        ),
        (
            "6. Insulin -> Any Biochem Hypoglycemia <70 (24-72h, excl hyperK rescue)",
            "insulin", "ev_hypo70_72",
            lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_hypo70_72"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
        ),
        (
            "7. KCl Replacement -> KDIGO Hyperkalemia >=5.5 (24-72h, excl ESRD)",
            "potassium_chloride_replacement", "ev_hyperk55_72",
            lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
            lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
        ),
    ]

    dm_rows = []
    nw_meta = nw[["hadm_id", "subject_id", "admittime"]].drop_duplicates("hadm_id")
    for label, dk, ev_c, fn_m4, fn_nw in pairs:
        for db_name, df_src, fn_use, meta_df in [
            ("MIMIC-IV", m4_hi, fn_m4, m4_meta),
            ("NWICU", nw, fn_nw, nw_meta),
        ]:
            if fn_use is None:
                continue
            sub_full = df_src[fn_use(df_src)].copy()
            if len(sub_full) < 200 or sub_full[ev_c].sum() < 20:
                continue
            sub_first = dedup_first_admission(sub_full, meta_df)

            d_full = differential_misclassification_test(sub_full[f"{dk}_admin24"], sub_full[f"{dk}_rx_act24"], sub_full[ev_c])
            d_first = differential_misclassification_test(sub_first[f"{dk}_admin24"], sub_first[f"{dk}_rx_act24"], sub_first[ev_c])

            dm_rows.append({
                "database": db_name,
                "pair": label,
                "drug_key": dk,
                "n_full_admissions": len(sub_full),
                "n_first_admission_patients": len(sub_first),
                "pct_retained_first_adm": round(100.0 * len(sub_first) / len(sub_full), 1),
                "full_se_cases": round(d_full["se_cases"], 4),
                "full_se_controls": round(d_full["se_controls"], 4),
                "full_p_diff_se": d_full["p_diff_se"],
                "full_sp_cases": round(d_full["sp_cases"], 4),
                "full_sp_controls": round(d_full["sp_controls"], 4),
                "full_p_diff_sp": d_full["p_diff_sp"],
                "full_is_diff_005": bool(d_full["is_differential_005"]),
                "first_se_cases": round(d_first["se_cases"], 4),
                "first_se_controls": round(d_first["se_controls"], 4),
                "first_p_diff_se": d_first["p_diff_se"],
                "first_sp_cases": round(d_first["sp_cases"], 4),
                "first_sp_controls": round(d_first["sp_controls"], 4),
                "first_p_diff_sp": d_first["p_diff_sp"],
                "first_is_diff_005": bool(d_first["is_differential_005"]),
                "conclusion_unchanged": bool(d_full["is_differential_005"]) == bool(d_first["is_differential_005"]),
            })

    df_dm = pd.DataFrame(dm_rows)
    ref_cb = pd.read_csv(OUT / "table_p3b_clockB_primary_distortion.csv")
    merged_chk = df_dm.merge(ref_cb[["database", "pair", "diff_se_p", "diff_sp_p"]], on=["database", "pair"], how="inner")
    assert len(merged_chk) == len(df_dm), "Clock B merge mismatch"
    assert (merged_chk["full_p_diff_se"] - merged_chk["diff_se_p"]).abs().max() < 1e-12
    assert (merged_chk["full_p_diff_sp"] - merged_chk["diff_sp_p"]).abs().max() < 1e-12
    print("[PASS] Clock B full_admissions differential-misclassification P-values reproduced published CSV to <1e-12.")

    # Save strictly aggregate CSVs
    df_pd.to_csv(OUT / "table_s_first_admission_pd_sensitivity.csv", index=False)
    df_fb.to_csv(OUT / "table_s_first_admission_withholding_sensitivity.csv", index=False)
    df_dm.to_csv(OUT / "table_s_first_admission_diff_misclass_sensitivity.csv", index=False)

    # Print crisp audit summaries
    print("\n=== PART A: KEY CLOCK A PROBES (actual_admin_01_vs_11_and_10): FULL vs FIRST-ADMISSION ===")
    sub_show = df_pd[df_pd["comparison"] == "actual_admin_01_vs_11_and_10"][
        ["database", "probe", "sample", "n_total", "hit_pct_11", "hit_pct_01", "hit_pct_10", "mw_p_11_vs_10", "mw_p_01_vs_10", "ancova_p_11_vs_10", "tost_01_vs_11_p", "tost_equiv_005"]
    ]
    print(sub_show.to_string(index=False))

    print("\n=== PART B: WITHHOLDING GRADIENTS (FULL vs FIRST-ADMISSION) ===")
    print(df_fb.to_string(index=False))

    print("\n=== PART C: DIFFERENTIAL MISCLASSIFICATION (FULL vs FIRST-ADMISSION) ===")
    print(df_dm[["database", "drug_key", "n_full_admissions", "n_first_admission_patients", "full_p_diff_se", "first_p_diff_se", "full_p_diff_sp", "first_p_diff_sp", "conclusion_unchanged"]].to_string(index=False))
    print(f"\nDone in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
