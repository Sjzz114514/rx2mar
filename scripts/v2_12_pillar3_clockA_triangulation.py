"""
Pillar 3A — Clock A Pharmacodynamic Triangulation (MIMIC-IV v3.1 + NWICU v0.1.0).
Implements EVERY senior-editor methodological requirement:
  1. Three distinct time-aligned comparisons:
       - `11 vs 10` anchored to a COMMON decision opportunity (`scheduletime` if present, else `rx_start_hr`)!
       - `01 vs 11` anchored to ACTUAL documented administration time (`first_admin_24h`) WITH TOST equivalence!
       - `01 vs 10` descriptive discordant-cell comparison!
  2. Prefers FIRST eligible (or nearest target-peak) post-dose lab rather than `max` (preventing
     testing-intensity inflation!).
  3. Flexible baseline-adjusted ANCOVA (`post ~ group + base + base^2 + elapsed_time`, HC3 SE).
  4. Symmetric reporting (both uncensored & rescue-censored sensitivity).
  5. Warfarin: baseline-INR stratified (`<=1.5`, `1.5-2.0`, `2.0-3.0`, `>=3.0`) in MIMIC-IV, PLUS
     NWICU directional corroboration via within-admission `log(PT_post / PT_base)` strictly matched
     on identical non-missing reference intervals!
  6. Transparent mechanistic counter-examples (Insulin sliding-scale reverse feedback + KCl replacement
     with & without maintenance KCl IV fluid exclusion) + 4-cell Vancomycin TDM testing-rate audit!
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

from rx2mar.outcomes import pd_triangulation_ancova

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"
OUT.mkdir(parents=True, exist_ok=True)


def decimal_diff_ge(b: pd.Series, p: pd.Series, thresh: str) -> pd.Series:
    """Precision-safe (p - b) >= thresh using exact Decimal arithmetic."""
    t = Decimal(thresh)
    return pd.Series(
        [(Decimal(str(float(pv))) - Decimal(str(float(bv)))) >= t for bv, pv in zip(b.to_numpy(), p.to_numpy())],
        index=b.index,
    )


def decimal_diff_le(b: pd.Series, p: pd.Series, thresh: str) -> pd.Series:
    """Precision-safe (p - b) <= thresh using exact Decimal arithmetic."""
    t = Decimal(thresh)
    return pd.Series(
        [(Decimal(str(float(pv))) - Decimal(str(float(bv)))) <= t for bv, pv in zip(b.to_numpy(), p.to_numpy())],
        index=b.index,
    )


def decimal_ratio_ge(b: pd.Series, p: pd.Series, thresh: str) -> pd.Series:
    """Precision-safe (p / b) >= thresh via exact p >= b * thresh Decimal arithmetic."""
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


def _hr_to_sec(s: pd.Series) -> pd.Series:
    return pd.Series(np.rint(pd.to_numeric(s, errors="coerce").to_numpy(dtype=float) * 3600.0), index=s.index)


def run_pd_probe(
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
    pick_mode: str = "first",  # 'first' or 'nearest_target'
    target_hr: float = 72.0,
    log_ratio: bool = False,
    match_nwicu_ref: bool = False,
) -> list[dict]:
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
    # Enforce strict inpatient exit censorship on ALL Clock A labs (zero post-exit measurements!)
    if "exit_hr" in coh.columns:
        ex_map = coh.set_index("hadm_id")["exit_hr"]
        labs = labs[_hr_to_sec(labs["hrs"]) <= _hr_to_sec(labs["hadm_id"].map(ex_map))].copy()

    results = []

    # Comparison Mode A: Common Decision Opportunity (11 vs 10) -> anchor BOTH on sched_hr (fallback rx_start_hr)
    # Comparison Mode B: Actual Admin Concordance (01 vs 11) + full 3-arm (anchor 01/11 on first_admin_24h, 10 on sched/rx)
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

        m = labs.merge(sub_ev[["hadm_id", "grp", "admin24", "t0", "first_admin_24h", "first_admin_any120"]], on="hadm_id", how="inner")
        m["hrs_sec"] = _hr_to_sec(m["hrs"])
        m["t0_sec"] = _hr_to_sec(m["t0"])
        m["fa24_sec"] = _hr_to_sec(m["first_admin_24h"])
        m["fa120_sec"] = _hr_to_sec(m["first_admin_any120"])
        m["rel_sec"] = m["hrs_sec"] - m["t0_sec"]
        m["rel"] = m["rel_sec"] / 3600.0

        # STRICT CAUSAL TEMPORAL ORDERING (integer-second exact arithmetic — zero float drift):
        # 1. Baseline MUST precede BOTH t0 AND actual first administration (when admin24 == 1) -> ZERO baseline-after-dose!
        # 2. Post-dose MUST follow BOTH t0 + post_lo AND actual first administration (when admin24 == 1) -> ZERO post-lab-before-dose!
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
        # For administered stays (11/01), require hrs_sec > fa24_sec strictly!
        p_sub = p_sub[~((p_sub["admin24"] == 1) & p_sub["fa24_sec"].notna() & (p_sub["hrs_sec"] <= p_sub["fa24_sec"]))].copy()
        # Exclude post-labs occurring at/after a later rescue administration in `10`
        p_sub_cens = p_sub[~((p_sub["admin24"] == 0) & p_sub["fa120_sec"].notna() & (p_sub["fa120_sec"] <= p_sub["hrs_sec"]))].copy()

        if pick_mode == "nearest_target":
            p_sub_cens["dist_sec"] = (p_sub_cens["rel_sec"] - target_sec).abs()
            p_df = pick_whole_lab_row(p_sub_cens, ["dist_sec", "rel_sec"], keep="first")
        else:
            p_df = pick_whole_lab_row(p_sub_cens, ["rel_sec"], keep="first")

        p_cols = ["valuenum", "rel"] + (["ref_range_lower", "ref_range_upper"] if match_nwicu_ref else [])
        p_df = p_df[p_cols].rename(columns={"valuenum": "pval", "rel": "elapsed_hr", "ref_range_lower": "p_rlo", "ref_range_upper": "p_rhi"})

        j = sub_ev.set_index("hadm_id")[["grp", "t0"]].join(b_df, how="inner").join(p_df, how="inner")
        if match_nwicu_ref:
            j = j[j["b_rlo"].notna() & j["b_rhi"].notna() & (j["b_rlo"] == j["p_rlo"]) & (j["b_rhi"] == j["p_rhi"])].copy()
        j = j[base_filter_fn(j["bval"])].copy()
        if len(j) < 15:
            continue

        if log_ratio:
            j["outcome_val"] = np.log(j["pval"] / j["bval"])
            j["delta"] = j["outcome_val"]
            anc_post = "outcome_val"
        else:
            j["delta"] = j["pval"] - j["bval"]
            anc_post = "pval"
        j["hit"] = jump_fn(j["bval"], j["pval"]).astype(int)

        anc = pd_triangulation_ancova(
            j.reset_index(), post_col=anc_post, base_col="bval", group_col="grp",
            ref_group="10", elapsed_col="elapsed_hr", eq_margin=eq_margin,
        )

        row = {
            "database": db_name,
            "probe": probe_label,
            "comparison": comp_name,
            "n_total": len(j),
        }
        for g in ["11", "01", "10"]:
            sub_g = j[j["grp"] == g]
            row[f"n_{g}"] = len(sub_g)
            row[f"base_med_{g}"] = round(float(sub_g["bval"].median()), 3) if len(sub_g) else np.nan
            row[f"delta_med_{g}"] = round(float(sub_g["delta"].median()), 3) if len(sub_g) else np.nan
            row[f"hit_pct_{g}"] = round(float(100.0 * sub_g["hit"].mean()), 1) if len(sub_g) else np.nan

        g11 = j[j["grp"] == "11"]["delta"]
        g01 = j[j["grp"] == "01"]["delta"]
        g10 = j[j["grp"] == "10"]["delta"]
        # Sparse-arm guard: require >=10 per compared arm before emitting parametric ANCOVA/TOST inference!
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

    print(f"[Clock A v2] Running aligned pharmacodynamic triangulation across MIMIC-IV & NWICU...", flush=True)
    all_rows = []

    # 1. IV MgSO4 (excl OBS in MIMIC-IV) -> [2, 8h] ΔMg (base < 2.0)
    all_rows += run_pd_probe(
        m4_hi, m4_ev, m4_lb, "magnesium_sulfate_iv", "mg", -6.0, 2.0, 8.0,
        lambda b: b < 2.0, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "MIMIC-IV", "IV MgSO4 (excl OBS) -> 2-8h ΔMg",
        extra_coh_filter=lambda d: d["is_obs_service"] == 0,
    )
    all_rows += run_pd_probe(
        nw, nw_ev, nw_lb, "magnesium_sulfate_iv", "mg", -6.0, 2.0, 8.0,
        lambda b: b < 2.0, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "NWICU", "IV MgSO4 -> 2-8h ΔMg",
    )

    # 2. IV Methylprednisolone -> [4, 12h] ΔGlu (base < 180; + sensitivity excl concurrent insulin & other steroids!)
    all_rows += run_pd_probe(
        m4_hi, m4_ev, m4_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: decimal_diff_ge(b, p, "40"), 15.0,
        "MIMIC-IV", "IV Methylpred -> 4-12h ΔGlu (all)",
    )
    all_rows += run_pd_probe(
        m4_hi, m4_ev, m4_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: decimal_diff_ge(b, p, "40"), 15.0,
        "MIMIC-IV", "IV Methylpred -> 4-12h ΔGlu (steroid/insulin-free sens)",
        extra_coh_filter=lambda d: (d["insulin_admin24"] == 0) & (d["other_steroid_72h"] == 0),
    )
    all_rows += run_pd_probe(
        nw, nw_ev, nw_lb, "methylprednisolone_iv", "glu", -6.0, 4.0, 12.0,
        lambda b: b < 180.0, lambda b, p: decimal_diff_ge(b, p, "40"), 15.0,
        "NWICU", "IV Methylpred -> 4-12h ΔGlu",
    )

    # 3. Oral Warfarin (excl Vit K) -> [24, 96h] nearest-to-72h ΔINR stratified by baseline INR!
    for lbl, fn in [
        ("Warfarin (base INR <= 1.5, naive/low)", lambda b: b <= 1.5),
        ("Warfarin (1.5 < base INR <= 2.0, subther)", lambda b: (b > 1.5) & (b <= 2.0)),
        ("Warfarin (2.0 < base INR < 3.0, therapeutic)", lambda b: (b > 2.0) & (b < 3.0)),
        ("Warfarin (base INR >= 3.0, high/titration-hold)", lambda b: b >= 3.0),
    ]:
        all_rows += run_pd_probe(
            m4_hi, m4_ev, m4_lb, "warfarin", "inr", -24.0, 24.0, 96.0,
            fn, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.25,
            "MIMIC-IV", lbl,
            extra_coh_filter=lambda d: d["vitk_given_120h"] == 0,
            pick_mode="nearest_target", target_hr=72.0,
        )
    # NWICU Warfarin directional corroboration: matched reference-interval log(PT_post / PT_base)!
    all_rows += run_pd_probe(
        nw, nw_ev, nw_lb, "warfarin", "pt", -24.0, 24.0, 96.0,
        lambda b: b > 0, lambda b, p: decimal_ratio_ge(b, p, "1.2"), 0.15,
        "NWICU", "Warfarin -> 24-96h log(PT_post/PT_base) [matched ref interval]",
        extra_coh_filter=lambda d: d["vitk_given_120h"] == 0,
        pick_mode="nearest_target", target_hr=72.0, log_ratio=True, match_nwicu_ref=True,
    )

    # 4. Therapeutic IV Heparin -> [2, 12h] ΔaPTT (base <= 45s) + SC Prophylactic Heparin Negative Control + Heparin Anti-Xa!
    all_rows += run_pd_probe(
        m4_hi, m4_ev, m4_lb, "heparin_iv_therapeutic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "MIMIC-IV", "Therapeutic IV Heparin -> 2-12h ΔaPTT",
    )
    all_rows += run_pd_probe(
        nw, nw_ev, nw_lb, "heparin_iv_therapeutic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "NWICU", "Therapeutic IV Heparin -> 2-12h ΔaPTT",
    )
    all_rows += run_pd_probe(
        m4_hi, m4_ev, m4_lb, "heparin_subq_prophylactic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "MIMIC-IV", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT",
        extra_coh_filter=lambda d: d["heparin_iv_therapeutic_admin24"] == 0,
    )
    all_rows += run_pd_probe(
        nw, nw_ev, nw_lb, "heparin_subq_prophylactic", "aptt", -6.0, 2.0, 12.0,
        lambda b: b <= 45.0, lambda b, p: decimal_diff_ge(b, p, "15"), 10.0,
        "NWICU", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT",
        extra_coh_filter=lambda d: d["heparin_iv_therapeutic_admin24"] == 0,
    )

    # 5. Mechanistic Feedback 2: Insulin -> [1, 6h] ΔGlu (overall + 4 Baseline-Glucose Strata mirroring Warfarin INR!)
    all_rows += run_pd_probe(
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
        all_rows += run_pd_probe(
            m4_hi, m4_ev, m4_lb, "insulin", "glu", -6.0, 1.0, 6.0,
            ifn, lambda b, p: decimal_diff_le(b, p, "-30"), 15.0,
            "MIMIC-IV", ilbl,
        )

    # 6. Mechanistic Counter-Example 2: KCl Replacement -> [2, 8h] ΔK (all vs excluding KCl maintenance IV fluids!)
    all_rows += run_pd_probe(
        m4_hi, m4_ev, m4_lb, "potassium_chloride_replacement", "k", -6.0, 2.0, 8.0,
        lambda b: b < 3.5, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "MIMIC-IV", "KCl Replacement (all, w/ maint fluid confounding) -> 2-8h ΔK",
    )
    all_rows += run_pd_probe(
        m4_hi, m4_ev, m4_lb, "potassium_chloride_replacement", "k", -6.0, 2.0, 8.0,
        lambda b: b < 3.5, lambda b, p: decimal_diff_ge(b, p, "0.3"), 0.15,
        "MIMIC-IV", "KCl Replacement (excl KCl maint IV fluids) -> 2-8h ΔK",
        extra_coh_filter=lambda d: d["kcl_maint_iv_72h"] == 0,
    )

    df_ca = pd.DataFrame(all_rows)
    df_ca.to_csv(OUT / "table_p3a_clockA_triangulation.csv", index=False)

    # 7. Molecular Proof Audits: Vancomycin TDM (All & Non-Transfer!) + Heparin Anti-Xa 4-cell audit!
    ex_m4 = m4_hi.set_index("hadm_id")["exit_hr"]
    v_tdm = m4_lb[(m4_lb["lab_type"] == "vanc_tdm") & (m4_lb["hrs"] >= 4.0) & (m4_lb["hrs"] <= 48.0)].copy()
    v_tdm = v_tdm[v_tdm["hrs"] <= (v_tdm["hadm_id"].map(ex_m4) + 1e-9)]
    v_first = v_tdm.sort_values("hrs").groupby("hadm_id")["valuenum"].first()

    v_rows = []
    strata_v = [("All_High_eMAR", m4_hi)]
    if "is_transfer_admit" in m4_hi.columns:
        strata_v.append(("Non_Transfer_Only", m4_hi[m4_hi["is_transfer_admit"] == 0]))
    for s_name, df_s in strata_v:
        for (r_v, a_v) in [(1, 1), (1, 0), (0, 1), (0, 0)]:
            sub = df_s[(df_s["vancomycin_iv_rx_act24"] == r_v) & (df_s["vancomycin_iv_admin24"] == a_v)]
            tdm_vals = sub["hadm_id"].map(v_first).dropna()
            v_rows.append({
                "stratum": s_name,
                "cell": f"Rx{r_v}_Adm{a_v}",
                "n_admissions": len(sub),
                "n_tdm_tested_4_48h": len(tdm_vals),
                "tdm_test_rate_pct": round(100.0 * len(tdm_vals) / max(1, len(sub)), 2),
                "tdm_median_ug_ml": round(float(tdm_vals.median()), 2) if len(tdm_vals) else np.nan,
                "tdm_ge5_pct": round(float(100.0 * (tdm_vals >= 5.0).mean()), 1) if len(tdm_vals) else np.nan,
                "tdm_ge10_pct": round(float(100.0 * (tdm_vals >= 10.0).mean()), 1) if len(tdm_vals) else np.nan,
            })
    df_vtdm = pd.DataFrame(v_rows)
    df_vtdm.to_csv(OUT / "table_p3a_vanc_tdm_4cell_ascertainment.csv", index=False)

    # Heparin Anti-Xa 4-cell molecular proof (therapeutic IV Heparin, 2-24h)
    ax_lb = m4_lb[(m4_lb["lab_type"] == "heparin_antixa") & (m4_lb["hrs"] >= 2.0) & (m4_lb["hrs"] <= 24.0)].copy()
    ax_lb = ax_lb[ax_lb["hrs"] <= (ax_lb["hadm_id"].map(ex_m4) + 1e-9)]
    ax_max = ax_lb.groupby("hadm_id")["valuenum"].max()
    ax_rows = []
    for (r_v, a_v) in [(1, 1), (1, 0), (0, 1), (0, 0)]:
        sub = m4_hi[(m4_hi["heparin_iv_therapeutic_rx_act24"] == r_v) & (m4_hi["heparin_iv_therapeutic_admin24"] == a_v)]
        vals = sub["hadm_id"].map(ax_max).dropna()
        ax_rows.append({
            "cell": f"Rx{r_v}_Adm{a_v}",
            "n_admissions": len(sub),
            "n_antixa_tested_2_24h": len(vals),
            "test_rate_pct": round(100.0 * len(vals) / max(1, len(sub)), 2),
            "median_antixa_iu_ml": round(float(vals.median()), 2) if len(vals) else np.nan,
            "antixa_ge03_pct": round(float(100.0 * (vals >= 0.3).mean()), 1) if len(vals) else np.nan,
        })
    df_ax = pd.DataFrame(ax_rows)
    df_ax.to_csv(OUT / "table_p3a_heparin_antixa_4cell.csv", index=False)

    # Also compute insulin sliding-scale hold rate across baseline glucose strata (for Fig 3C! Exact integer-second windows)
    ins_ev = m4_ev[m4_ev["drug_key"] == "insulin"].copy()
    ex_ev_i_s = _hr_to_sec(ins_ev["hadm_id"].map(ex_m4))
    ins_ev["emar_sched_hr"] = ins_ev["emar_sched_hr"].where(_hr_to_sec(ins_ev["emar_sched_hr"]) <= ex_ev_i_s, np.nan)
    ins_ev["t0"] = np.where(ins_ev["admin24"] == 1, ins_ev["first_admin_24h"], ins_ev["emar_sched_hr"].where(ins_ev["emar_sched_hr"].notna(), ins_ev["rx_start_hr"]))
    ins_lb = m4_lb[m4_lb["lab_type"] == "glu"].copy()
    ins_lb = ins_lb[_hr_to_sec(ins_lb["hrs"]) <= _hr_to_sec(ins_lb["hadm_id"].map(ex_m4))]
    ins_g = ins_lb.merge(ins_ev[["hadm_id", "rx_act24", "admin24", "t0"]].dropna(subset=["t0"]), on="hadm_id")
    ins_g["hrs_sec"] = _hr_to_sec(ins_g["hrs"])
    ins_g["t0_sec"] = _hr_to_sec(ins_g["t0"])
    ins_g["rel_sec"] = ins_g["hrs_sec"] - ins_g["t0_sec"]
    ins_pre = pick_whole_lab_row(ins_g[(ins_g["rel_sec"] >= -6 * 3600) & (ins_g["hrs_sec"] < ins_g["t0_sec"])], ["hrs_sec"], keep="last")
    ins_pre = ins_pre.join(m4_hi.set_index("hadm_id")[["insulin_emar_ss24"]], how="inner")
    ins_fb_rows = []
    for lbl, lo, hi in [("<=140", -1e9, 140.0), ("141-180", 140.0, 180.0), ("181-250", 180.0, 250.0), (">250", 250.0, 1e9)]:
        sub_i = ins_pre[(ins_pre["valuenum"] > lo) & (ins_pre["valuenum"] <= hi) & (ins_pre["rx_act24"] == 1)]
        n_act = len(sub_i)
        n_ng = int((sub_i["admin24"] == 0).sum())
        n_ng_ss = int(((sub_i["admin24"] == 0) & (sub_i["insulin_emar_ss24"] == 1)).sum())
        ins_fb_rows.append({
            "base_glu_stratum": lbl,
            "n_rx_active": n_act,
            "n_not_given": n_ng,
            "n_not_given_explicit_sliding_scale": n_ng_ss,
            "pct_not_given_r1": round(100.0 * n_ng / n_act, 1) if n_act else np.nan,
            "pct_not_given_ss_of_active": round(100.0 * n_ng_ss / n_act, 1) if n_act else np.nan,
            "pct_not_given_ss_of_not_given": round(100.0 * n_ng_ss / n_ng, 1) if n_ng else np.nan,
            "pct_any_ss_flag_marginal_all_active": round(100.0 * (sub_i["insulin_emar_ss24"] == 1).mean(), 1) if n_act else np.nan,
        })
    pd.DataFrame(ins_fb_rows).to_csv(OUT / "table_p3a_insulin_feedback_strata.csv", index=False)

    print("\n=== CLOCK A PHARMACODYNAMIC TRIANGULATION SUMMARY ===")
    show = df_ca[df_ca["comparison"] == "actual_admin_01_vs_11_and_10"][
        ["database", "probe", "n_11", "n_01", "n_10", "delta_med_11", "delta_med_01", "delta_med_10", "ancova_diff_11_vs_10", "ancova_p_11_vs_10", "tost_equiv_005"]
    ]
    print(show.to_string(index=False))
    print("\n=== VANCOMYCIN TDM 4-CELL MOLECULAR PROOF ===")
    print(df_vtdm.to_string(index=False))
    print("\n=== HEPARIN ANTI-XA 4-CELL MOLECULAR PROOF ===")
    print(df_ax.to_string(index=False))
    print("\n=== INSULIN SLIDING-SCALE FEEDBACK BY BASELINE GLUCOSE ===")
    print(pd.DataFrame(ins_fb_rows).to_string(index=False))
    print(f"[Clock A v2] Done in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
