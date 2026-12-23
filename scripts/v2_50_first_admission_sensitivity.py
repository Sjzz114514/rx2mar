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
from decimal import Decimal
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


def decimal_diff_ge(b: pd.Series, p: pd.Series, thresh: str) -> pd.Series:
    t = Decimal(thresh)
    return pd.Series(
        [(Decimal(str(float(pv))) - Decimal(str(float(bv)))) >= t for bv, pv in zip(b.to_numpy(), p.to_numpy())],
        index=b.index,
    )


def decimal_diff_le(b: pd.Series, p: pd.Series, thresh: str) -> pd.Series:
    t = Decimal(thresh)
    return pd.Series(
        [(Decimal(str(float(pv))) - Decimal(str(float(bv)))) <= t for bv, pv in zip(b.to_numpy(), p.to_numpy())],
        index=b.index,
    )


def decimal_ratio_ge(b: pd.Series, p: pd.Series, thresh: str) -> pd.Series:
    t = Decimal(thresh)
    return pd.Series(
        [Decimal(str(float(pv))) >= (Decimal(str(float(bv))) * t) for bv, pv in zip(b.to_numpy(), p.to_numpy())],
        index=b.index,
    )


def pick_whole_lab_row(df: pd.DataFrame, sort_cols: list[str], keep: str) -> pd.DataFrame:
    """Select one complete laboratory row per hadm_id deterministically (no cross-row column stitching)."""
    work = df.dropna(subset=["valuenum"]).copy()
    if not len(work):
        return work.set_index("hadm_id")
    work = work.sort_values(sort_cols + ["valuenum"], kind="mergesort")
    work = work.drop_duplicates(subset=["hadm_id"], keep=keep)
    return work.set_index("hadm_id")


def holm_adjust(pvals: np.ndarray) -> np.ndarray:
    """Step-down Holm-Bonferroni adjustment across a finite family of P values."""
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, float(p[idx]) * (m - rank))
        running_max = max(running_max, val)
        adj[idx] = running_max
    return adj


def dedup_first_admission(df: pd.DataFrame, coh_meta: pd.DataFrame) -> pd.DataFrame:
    """Keep each subject_id's earliest qualifying admission by (admittime, hadm_id) with strict key guards."""
    work = df.copy()
    if "hadm_id" not in work.columns:
        work = work.reset_index()
    assert work["hadm_id"].notna().all(), "Missing hadm_id before deduplication"
    need_cols = [c for c in ["subject_id", "admittime"] if c not in work.columns]
    if need_cols:
        work = work.merge(coh_meta[["hadm_id"] + need_cols], on="hadm_id", how="left", validate="m:1")
    assert work["subject_id"].notna().all(), "Missing subject_id after cohort metadata join"
    assert work["admittime"].notna().all(), "Missing admittime after cohort metadata join"
    work = work.sort_values(["subject_id", "admittime", "hadm_id"], kind="mergesort")
    work = work.drop_duplicates(subset=["subject_id"], keep="first")
    return work


def _hr_to_sec(s: pd.Series) -> pd.Series:
    return pd.Series(np.rint(pd.to_numeric(s, errors="coerce").to_numpy(dtype=float) * 3600.0), index=s.index)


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
        labs = labs[_hr_to_sec(labs["hrs"]) <= _hr_to_sec(labs["hadm_id"].map(ex_map))].copy()

    coh_meta = coh[["hadm_id", "subject_id", "admittime"]].drop_duplicates("hadm_id")
    results = []

    for comp_name, grp_list, anchor_mode in [
        ("common_opportunity_11_vs_10", ["11", "10"], "decision"),
        ("actual_admin_01_vs_11_and_10", ["11", "01", "10"], "actual"),
    ]:
        sub_ev = ev[ev["grp"].isin(grp_list)].copy()
        if "exit_hr" in coh.columns:
            ex_ev_s = _hr_to_sec(sub_ev["hadm_id"].map(coh.set_index("hadm_id")["exit_hr"]))
            sub_ev["emar_sched_hr"] = sub_ev["emar_sched_hr"].where(_hr_to_sec(sub_ev["emar_sched_hr"]) <= ex_ev_s, np.nan)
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
        m["hrs_sec"] = _hr_to_sec(m["hrs"])
        m["t0_sec"] = _hr_to_sec(m["t0"])
        m["fa24_sec"] = _hr_to_sec(m["first_admin_24h"])
        m["fa120_sec"] = _hr_to_sec(m["first_admin_any120"])
        m["rel_sec"] = m["hrs_sec"] - m["t0_sec"]
        m["rel"] = m["rel_sec"] / 3600.0

        t_base_cap_sec = np.where(
            (m["admin24"] == 1) & m["fa24_sec"].notna(),
            np.minimum(m["t0_sec"], m["fa24_sec"]),
            m["t0_sec"],
        )
        base_lo_sec = int(round(base_lo * 3600))
        post_lo_sec = int(round(post_lo * 3600))
        post_hi_sec = int(round(post_hi * 3600))
        target_sec = int(round(target_hr * 3600))
        b_sub = m[(m["rel_sec"] >= base_lo_sec) & (m["hrs_sec"] < t_base_cap_sec)]
        b_df = pick_whole_lab_row(b_sub, ["hrs_sec"], keep="last")
        b_cols = ["valuenum"] + (["ref_range_lower", "ref_range_upper"] if match_nwicu_ref else [])
        b_df = b_df[b_cols].rename(columns={"valuenum": "bval", "ref_range_lower": "b_rlo", "ref_range_upper": "b_rhi"})

        p_sub = m[(m["rel_sec"] >= post_lo_sec) & (m["rel_sec"] <= post_hi_sec)].copy()
        p_sub = p_sub[~((p_sub["admin24"] == 1) & p_sub["fa24_sec"].notna() & (p_sub["hrs_sec"] <= p_sub["fa24_sec"]))].copy()
        p_sub_cens = p_sub[~((p_sub["admin24"] == 0) & p_sub["fa120_sec"].notna() & (p_sub["fa120_sec"] <= p_sub["hrs_sec"]))].copy()

        if pick_mode == "nearest_target":
            p_sub_cens["dist_sec"] = (p_sub_cens["rel_sec"] - target_sec).abs()
            p_df = pick_whole_lab_row(p_sub_cens, ["dist_sec", "rel_sec"], keep="first")
        else:
            p_df = pick_whole_lab_row(p_sub_cens, ["rel_sec"], keep="first")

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
        lambda b: b < 2.0, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "MIMIC-IV", "IV MgSO4 (excl OBS) -> 2-8h ΔMg",
        extra_coh_filter=lambda d: d["is_obs_service"] == 0,
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "magnesium_sulfate_iv", "mg", -6.0, 2.0, 8.0,
        lambda b: b < 2.0, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "NWICU", "IV MgSO4 -> 2-8h ΔMg",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: decimal_diff_ge(b, p, "40"), 15.0,
        "MIMIC-IV", "IV Methylpred -> 4-12h ΔGlu (all)",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: decimal_diff_ge(b, p, "40"), 15.0,
        "MIMIC-IV", "IV Methylpred -> 4-12h ΔGlu (steroid/insulin-free sens)",
        extra_coh_filter=lambda d: (d["insulin_admin24"] == 0) & (d["other_steroid_72h"] == 0),
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: decimal_diff_ge(b, p, "40"), 15.0,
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
            fn, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.25,
            "MIMIC-IV", lbl,
            extra_coh_filter=lambda d: d["vitk_given_120h"] == 0,
            pick_mode="nearest_target", target_hr=72.0,
        )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "warfarin", "pt", -24.0, 24.0, 96.0,
        lambda b: b > 0, lambda b, p: decimal_ratio_ge(b, p, "1.2"), 0.15,
        "NWICU", "Warfarin -> 24-96h log(PT_post/PT_base) [matched ref interval]",
        extra_coh_filter=lambda d: d["vitk_given_120h"] == 0,
        pick_mode="nearest_target", target_hr=72.0, log_ratio=True, match_nwicu_ref=True,
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "heparin_iv_therapeutic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "MIMIC-IV", "Therapeutic IV Heparin -> 2-12h ΔaPTT",
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "heparin_iv_therapeutic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "NWICU", "Therapeutic IV Heparin -> 2-12h ΔaPTT",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "heparin_subq_prophylactic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "MIMIC-IV", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT",
        extra_coh_filter=lambda d: d["heparin_iv_therapeutic_admin24"] == 0,
    )
    pd_rows += run_pd_probe_dual(
        nw, nw_ev, nw_lb, "heparin_subq_prophylactic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "NWICU", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT",
        extra_coh_filter=lambda d: d["heparin_iv_therapeutic_admin24"] == 0,
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "insulin", "glu", -6.0, 1.0, 6.0,
        lambda b: b >= 140.0, lambda b, p: decimal_diff_le(b, p, "-30"), 15.0,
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
            ifn, lambda b, p: decimal_diff_le(b, p, "-30"), 15.0,
            "MIMIC-IV", ilbl,
        )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "potassium_chloride_replacement", "k", -6.0, 2.0, 8.0,
        lambda b: b < 3.5, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "MIMIC-IV", "KCl Replacement (all, w/ maint fluid confounding) -> 2-8h ΔK",
    )
    pd_rows += run_pd_probe_dual(
        m4_hi, m4_ev, m4_lb, "potassium_chloride_replacement", "k", -6.0, 2.0, 8.0,
        lambda b: b < 3.5, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "MIMIC-IV", "KCl Replacement (excl KCl maint IV fluids) -> 2-8h ΔK",
        extra_coh_filter=lambda d: d["kcl_maint_iv_72h"] == 0,
    )

    df_pd = pd.DataFrame(pd_rows)

    # Verify exact 1:1 keyed reproduction of ALL shared columns vs table_p3a_clockA_triangulation.csv
    ref_ca = pd.read_csv(OUT / "table_p3a_clockA_triangulation.csv")
    got_ca = df_pd[df_pd["sample"] == "full_admissions"].drop(columns=["sample"]).copy()
    key_cols = ["database", "probe", "comparison"]
    m_chk = got_ca.merge(ref_ca, on=key_cols, how="outer", suffixes=("_got", "_ref"), indicator=True)
    assert (m_chk["_merge"] == "both").all(), f"Key mismatch in Clock A reproduction:\n{m_chk[m_chk['_merge'] != 'both'][key_cols + ['_merge']]}"
    shared_cols = [c for c in ref_ca.columns if c not in key_cols]
    for col in shared_cols:
        a = m_chk[f"{col}_got"]
        b = m_chk[f"{col}_ref"]
        assert (a.isna() == b.isna()).all(), f"NaN pattern mismatch in {col}"
        if pd.api.types.is_bool_dtype(a) or col == "tost_equiv_005":
            mask = a.notna()
            assert (a[mask].astype(bool) == b[mask].astype(bool)).all(), f"Bool mismatch in {col}"
        else:
            diff = (pd.to_numeric(a, errors="coerce") - pd.to_numeric(b, errors="coerce")).abs().max()
            assert np.isnan(diff) or diff < 1e-10, f"Primary reproduction drift in {col}: max_diff={diff}"
    print(f"[PASS] Clock A full_admissions reproduced ALL {len(shared_cols)} shared columns keyed by (database, probe, comparison) to <1e-10.")

    # ------------------------------------------------------------------
    # PART B: Harmonized Global First-Admission Withholding Gradients
    # (Both Insulin & Warfarin deduplicated globally BEFORE stratification!)
    # ------------------------------------------------------------------
    m4_meta = m4_hi[["hadm_id", "subject_id", "admittime"]].drop_duplicates("hadm_id")
    ex_m4 = m4_hi.set_index("hadm_id")["exit_hr"]

    # B1. Insulin (exact integer-second windows)
    ins_ev = m4_ev[m4_ev["drug_key"] == "insulin"].copy()
    ex_ev_i_s = _hr_to_sec(ins_ev["hadm_id"].map(ex_m4))
    ins_ev["emar_sched_hr"] = ins_ev["emar_sched_hr"].where(_hr_to_sec(ins_ev["emar_sched_hr"]) <= ex_ev_i_s, np.nan)
    ins_ev["t0"] = np.where(
        ins_ev["admin24"] == 1,
        ins_ev["first_admin_24h"],
        ins_ev["emar_sched_hr"].where(ins_ev["emar_sched_hr"].notna(), ins_ev["rx_start_hr"]),
    )
    ins_lb = m4_lb[m4_lb["lab_type"] == "glu"].copy()
    ins_lb = ins_lb[_hr_to_sec(ins_lb["hrs"]) <= _hr_to_sec(ins_lb["hadm_id"].map(ex_m4))]
    ins_g = ins_lb.merge(ins_ev[["hadm_id", "rx_act24", "admin24", "t0"]].dropna(subset=["t0"]), on="hadm_id")
    ins_g["hrs_sec"] = _hr_to_sec(ins_g["hrs"])
    ins_g["t0_sec"] = _hr_to_sec(ins_g["t0"])
    ins_g["rel_sec"] = ins_g["hrs_sec"] - ins_g["t0_sec"]
    ins_pre = pick_whole_lab_row(ins_g[(ins_g["rel_sec"] >= -6 * 3600) & (ins_g["hrs_sec"] < ins_g["t0_sec"])], ["hrs_sec"], keep="last")
    ins_pre = ins_pre.join(m4_hi.set_index("hadm_id")[["insulin_emar_ss24"]], how="inner").reset_index()
    ins_pre_rx = ins_pre[ins_pre["rx_act24"] == 1].copy()
    ins_pre_rx_first = dedup_first_admission(ins_pre_rx, m4_meta)

    fb_rows = []
    for s_name, df_s in [("full_admissions", ins_pre_rx), ("first_admission_per_patient", ins_pre_rx_first)]:
        r_hi_glu = df_s[df_s["valuenum"] > 250.0]
        r_lo_glu = df_s[df_s["valuenum"] <= 140.0]
        exact_ratio = ((r_lo_glu["admin24"] == 0).mean() / (r_hi_glu["admin24"] == 0).mean()) if len(r_hi_glu) and (r_hi_glu["admin24"] == 0).sum() else np.nan
        for lbl, lo, hi in [("<=140", -1e9, 140.0), ("141-180", 140.0, 180.0), ("181-250", 180.0, 250.0), (">250", 250.0, 1e9)]:
            sub_i = df_s[(df_s["valuenum"] > lo) & (df_s["valuenum"] <= hi)]
            n_act = int(len(sub_i))
            n_ng = int((sub_i["admin24"] == 0).sum())
            n_ss_ng = int(((sub_i["admin24"] == 0) & (sub_i["insulin_emar_ss24"] == 1)).sum())
            fb_rows.append({
                "drug": "Insulin (base Glu mg/dL)",
                "stratum": lbl,
                "sample": s_name,
                "dedup_scope": "none" if s_name == "full_admissions" else "global_before_stratification",
                "n_rx_active": n_act,
                "n_not_given": n_ng,
                "pct_not_given_r1": round(100.0 * n_ng / max(1, n_act), 1),
                "n_explicit_sliding_scale_ng": n_ss_ng,
                "pct_ss_of_active": round(100.0 * n_ss_ng / max(1, n_act), 1),
                "pct_ss_of_not_given": round(100.0 * n_ss_ng / max(1, n_ng), 1) if n_ng else np.nan,
                "extreme_stratum_exact_ratio": round(float(exact_ratio), 4),
            })

    # B2. Warfarin (global first-qualifying admission across ALL 4 INR strata before stratification -> 1,667 unique patients!)
    w_valid_ids = set(m4_hi.loc[m4_hi["vitk_given_120h"] == 0, "hadm_id"])
    w_ev = m4_ev[(m4_ev["drug_key"] == "warfarin") & (m4_ev["hadm_id"].isin(w_valid_ids))].copy()
    w_ev["grp"] = w_ev["rx_act24"].astype(str) + w_ev["admin24"].astype(str)
    w_ev = w_ev[w_ev["grp"].isin(["11", "10"])].copy()
    ex_ev_w_s = _hr_to_sec(w_ev["hadm_id"].map(ex_m4))
    w_ev["emar_sched_hr"] = w_ev["emar_sched_hr"].where(_hr_to_sec(w_ev["emar_sched_hr"]) <= ex_ev_w_s, np.nan)
    w_ev["t0"] = w_ev["emar_sched_hr"].where(w_ev["emar_sched_hr"].notna(), w_ev["rx_start_hr"])
    w_ev = w_ev.dropna(subset=["t0"])
    w_lb = m4_lb[(m4_lb["lab_type"] == "inr") & (m4_lb["hadm_id"].isin(set(w_ev["hadm_id"])))].copy()
    w_lb = w_lb[_hr_to_sec(w_lb["hrs"]) <= _hr_to_sec(w_lb["hadm_id"].map(ex_m4))]
    wm = w_lb.merge(w_ev[["hadm_id", "grp", "admin24", "t0", "first_admin_24h", "first_admin_any120"]], on="hadm_id", how="inner")
    wm["hrs_sec"] = _hr_to_sec(wm["hrs"])
    wm["t0_sec"] = _hr_to_sec(wm["t0"])
    wm["fa24_sec"] = _hr_to_sec(wm["first_admin_24h"])
    wm["fa120_sec"] = _hr_to_sec(wm["first_admin_any120"])
    wm["rel_sec"] = wm["hrs_sec"] - wm["t0_sec"]
    wt_cap_sec = np.where((wm["admin24"] == 1) & wm["fa24_sec"].notna(), np.minimum(wm["t0_sec"], wm["fa24_sec"]), wm["t0_sec"])
    wb_df = pick_whole_lab_row(wm[(wm["rel_sec"] >= -24 * 3600) & (wm["hrs_sec"] < wt_cap_sec)], ["hrs_sec"], keep="last")[["valuenum"]].rename(columns={"valuenum": "bval"})
    wp_sub = wm[(wm["rel_sec"] >= 24 * 3600) & (wm["rel_sec"] <= 96 * 3600)].copy()
    wp_sub = wp_sub[~((wp_sub["admin24"] == 1) & wp_sub["fa24_sec"].notna() & (wp_sub["hrs_sec"] <= wp_sub["fa24_sec"]))].copy()
    wp_sub = wp_sub[~((wp_sub["admin24"] == 0) & wp_sub["fa120_sec"].notna() & (wp_sub["fa120_sec"] <= wp_sub["hrs_sec"]))].copy()
    wp_sub["dist_sec"] = (wp_sub["rel_sec"] - 72 * 3600).abs()
    wp_df = pick_whole_lab_row(wp_sub, ["dist_sec", "rel_sec"], keep="first")[["valuenum"]].rename(columns={"valuenum": "pval"})
    w_all = w_ev.set_index("hadm_id")[["grp", "admin24", "t0"]].join(wb_df, how="inner").join(wp_df, how="inner").reset_index()
    w_all_first = dedup_first_admission(w_all, m4_meta)
    assert len(w_all) >= 2600 and len(w_all_first) >= 1660, f"Warfarin global counts unexpected: {len(w_all)} / {len(w_all_first)}"

    w_strata_defs = [
        ("base INR <= 1.5, naive/low", lambda b: b <= 1.5),
        ("1.5 < base INR <= 2.0, subther", lambda b: (b > 1.5) & (b <= 2.0)),
        ("2.0 < base INR < 3.0, therapeutic", lambda b: (b > 2.0) & (b < 3.0)),
        ("base INR >= 3.0, high/titration-hold", lambda b: b >= 3.0),
    ]
    for s_name, df_w in [("full_admissions", w_all), ("first_admission_per_patient", w_all_first)]:
        w_lo = df_w[df_w["bval"] <= 1.5]
        w_hi = df_w[df_w["bval"] >= 3.0]
        w_ratio = ((w_hi["grp"] == "10").mean() / (w_lo["grp"] == "10").mean()) if len(w_lo) and (w_lo["grp"] == "10").sum() else np.nan
        for slbl, sfn in w_strata_defs:
            sub_w = df_w[sfn(df_w["bval"])]
            n_act = int(len(sub_w))
            n_ng = int((sub_w["grp"] == "10").sum())
            fb_rows.append({
                "drug": "Warfarin (base INR)",
                "stratum": slbl,
                "sample": s_name,
                "dedup_scope": "none" if s_name == "full_admissions" else "global_before_stratification",
                "n_rx_active": n_act,
                "n_not_given": n_ng,
                "pct_not_given_r1": round(100.0 * n_ng / max(1, n_act), 1),
                "n_explicit_sliding_scale_ng": np.nan,
                "pct_ss_of_active": np.nan,
                "pct_ss_of_not_given": np.nan,
                "extreme_stratum_exact_ratio": round(float(w_ratio), 4),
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
    # Add Holm-Bonferroni multiplicity adjustment across the 22 Se/Sp tests within each sample definition
    full_22 = holm_adjust(np.concatenate([df_dm["full_p_diff_se"].to_numpy(), df_dm["full_p_diff_sp"].to_numpy()]))
    first_22 = holm_adjust(np.concatenate([df_dm["first_p_diff_se"].to_numpy(), df_dm["first_p_diff_sp"].to_numpy()]))
    n_pairs = len(df_dm)
    df_dm["full_p_diff_se_holm22"] = full_22[:n_pairs]
    df_dm["full_p_diff_sp_holm22"] = full_22[n_pairs:]
    df_dm["full_is_diff_holm_005"] = (df_dm["full_p_diff_se_holm22"] < 0.05) | (df_dm["full_p_diff_sp_holm22"] < 0.05)
    df_dm["first_p_diff_se_holm22"] = first_22[:n_pairs]
    df_dm["first_p_diff_sp_holm22"] = first_22[n_pairs:]
    df_dm["first_is_diff_holm_005"] = (df_dm["first_p_diff_se_holm22"] < 0.05) | (df_dm["first_p_diff_sp_holm22"] < 0.05)
    df_dm["holm_conclusion_unchanged"] = df_dm["full_is_diff_holm_005"] == df_dm["first_is_diff_holm_005"]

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
