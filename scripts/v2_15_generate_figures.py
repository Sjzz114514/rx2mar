"""
rx2mar v2.1.1 Publication-Grade Unified 300-DPI Figure Suite (PNG + Vector PDF).
Strictly enforces:
  - ZERO embedded titles, subtitles, or footnotes inside the figure canvas (panel letters A/B/C only).
  - ONE unified 3-color Concordance visual grammar across ALL main figures:
      Blue   (#0072B2) = Rx+ / Admin+  (Concordant)
      Orange (#D55E00) = Rx+ / Admin-  (Ordered Not Given / FP)
      Teal   (#009E73) = Rx- / Admin+  (Given Without Rx / FN)
  - 100% uniform `Drug (Route)` naming across all figures and tables.
  - 3 Main Figures:
      Fig 1: Unified Concordance Breakdown (A) + 270-Drug Formulary Cloud (B) [NO awkward 1A, NO r4 colorbar!]
      Fig 2: Dual-DB Clock A Dumbbell (A) + Warfarin INR Hold Feedback (B) + Insulin Sliding-Scale Gradient (C)
      Fig 3: Dual-DB Clock B Forest Plot (A, pure 2 colors M4/NW) + 1-to-1 Row-Aligned Exact Shapley Bias
             Decomposition (B) + Plain-English 5-Pipeline Comparison (C)
  - 2 Supplementary Figures:
      Fig S1: 19.20M-Row NWICU `Confirmed` Ghost-Slot Forensic Timeline (A) & Biochemical Attenuation (B)
      Fig S2: Secondary QBA Temporal-Masked Validation (A) & eICU/<=2013 Tipping-Point Grid (B)
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "outputs" / "tables_v2"
FIG = ROOT / "outputs" / "figures_v2"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.labelsize": 9.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 8.0,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

# Unified Colorblind-Safe Okabe-Ito Grammar
C_BLUE = "#0072B2"    # Rx+ / Admin+  (also MIMIC-IV in Fig 3A)
C_ORANGE = "#D55E00"  # Rx+ / Admin-  (Ordered Not Given / FP)
C_TEAL = "#009E73"    # Rx- / Admin+  (Given Without Rx / FN)
C_AMBER = "#E69F00"   # Explicit Sliding-Scale subset / Rx Only pipeline
C_PURPLE = "#8E44AD"  # NWICU external validation hospital
C_SKY = "#56B4E9"     # Rx + ICU Pump pipeline
C_DARK = "#222222"
C_GRAY = "#A6B1B9"
C_CLOUD = "#BCC7CF"

# 100% Uniform `Drug (Route)` Naming
DRUG_UNIFORM = {
    "magnesium_sulfate_iv": "MgSO4 (IV)",
    "potassium_chloride_replacement": "KCl Replace (PO/IV)",
    "methylprednisolone_iv": "Methylpred. (IV)",
    "heparin_iv_therapeutic": "Heparin Ther. (IV)",
    "heparin_subq_prophylactic": "Heparin Proph. (SC)",
    "warfarin": "Warfarin (PO/NG)",
    "insulin": "Insulin (SC/IV)",
    "vancomycin_iv": "Vancomycin (IV)",
    "piperacillin_tazobactam": "Pip-Tazo (IV)",
    "cefepime": "Cefepime (IV)",
    "meropenem": "Meropenem (IV)",
}

SCENARIO_ORDER = [
    "magnesium_sulfate_iv",
    "potassium_chloride_replacement",
    "methylprednisolone_iv",
    "heparin_iv_therapeutic",
    "heparin_subq_prophylactic",
    "warfarin",
    "insulin",
    "vancomycin_iv",
    "piperacillin_tazobactam",
    "cefepime",
    "meropenem",
]


def add_panel_tag(ax, tag: str, x: float = -0.10, y: float = 1.03) -> None:
    ax.text(
        x, y, tag, transform=ax.transAxes,
        fontsize=13, fontweight="bold", color=C_DARK, va="bottom", ha="left",
    )


def save_both(fig, stem: str) -> None:
    fig.savefig(FIG / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved {stem}.png & .pdf", flush=True)


def make_fig1() -> None:
    p2 = pd.read_csv(TAB / "table_p2_showcase_5states_and_4rates.csv")
    form_p = TAB / "formulary_5layer_ge385_raw.csv"
    f_atl = pd.read_csv(form_p) if form_p.exists() else None

    fig = plt.figure(figsize=(13.6, 5.2))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.12], wspace=0.28)

    # Panel A: Unified 3-Color Concordance Breakdown (+ thin gray Order/Pyxis-only sliver)
    ax1 = fig.add_subplot(gs[0])
    p2_s = p2.set_index("drug_key").reindex(SCENARIO_ORDER).reset_index()
    p2_s["label"] = p2_s["drug_key"].map(DRUG_UNIFORM)

    p2_s["c_conc"] = p2_s["m4_st1_co_obs"]
    p2_s["c_fp"] = p2_s["m4_st2a_explicit_ng"] + p2_s["m4_st2b_no_admin_doc"]
    p2_s["c_fn"] = p2_s["m4_st3_admin_upstream_ord"] + p2_s["m4_st4_admin_no_ord"]
    p2_s["c_ord_only"] = p2_s["m4_st5a_pyxis_only"] + p2_s["m4_st5b_upstream_only"]
    tot = (p2_s["c_conc"] + p2_s["c_fp"] + p2_s["c_fn"] + p2_s["c_ord_only"]).replace(0, 1)

    y = np.arange(len(p2_s))
    left = np.zeros(len(p2_s))
    for col, lbl, clr in [
        ("c_conc", "Rx+ / Admin+ (Concordant)", C_BLUE),
        ("c_fp", "Rx+ / Admin− (Ordered Not Given)", C_ORANGE),
        ("c_fn", "Rx− / Admin+ (Given Without Rx)", C_TEAL),
        ("c_ord_only", "Order / Pyxis Only (Unexposed)", "#D5DCE0"),
    ]:
        vals = 100.0 * p2_s[col].to_numpy() / tot.to_numpy()
        ax1.barh(y, vals, left=left, color=clr, height=0.68, label=lbl)
        left += vals

    for sep_y in [1.5, 2.5, 4.5, 6.5]:
        ax1.axhline(sep_y, color="white", linewidth=1.6, zorder=4)
    ax1.set_yticks(y)
    ax1.set_yticklabels(p2_s["label"])
    ax1.invert_yaxis()
    ax1.set_xlim(0, 100)
    ax1.set_xlabel("Share of Exposed Admissions (%)")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=8.0, columnspacing=1.2)
    add_panel_tag(ax1, "A", x=-0.26, y=1.03)

    # Panel B: Clean 270-Drug Formulary Discordance Map (NO r4 colorbar — pure translucent cloud + dark-blue core highlights!)
    ax2 = fig.add_subplot(gs[1])
    if f_atl is not None:
        ax2.scatter(
            f_atl["m4_r1_pct"], f_atl["m4_r2_pct"],
            s=np.clip(f_atl["m4_n_pat_any"] / 200.0, 14, 150),
            color=C_CLOUD, edgecolor="#90A4AE", alpha=0.35, linewidth=0.5,
            label="Hospital formulary (270 drugs, N ≥ 385)", zorder=2,
        )
    ax2.scatter(
        p2["m4_r1_rx_not_given_act"], p2["m4_r2_admin_no_rx_act"],
        s=np.clip(p2["m4_n_any_exposed"] / 180.0, 56, 200),
        color=C_BLUE, edgecolor=C_DARK, linewidth=1.05, zorder=5,
        label="Core validation drugs (n = 11)",
    )
    offsets = {
        "magnesium_sulfate_iv": (14, 24),
        "methylprednisolone_iv": (12, 6),
        "cefepime": (20, 2),
        "vancomycin_iv": (16, -6),
        "piperacillin_tazobactam": (18, 6),
        "warfarin": (10, 14),
        "insulin": (20, -13),
        "potassium_chloride_replacement": (10, 14),
        "heparin_iv_therapeutic": (16, -15),
    }
    for r in p2.itertuples():
        if r.drug_key in offsets:
            dx, dy = offsets[r.drug_key]
            ax2.annotate(
                DRUG_UNIFORM[r.drug_key],
                (r.m4_r1_rx_not_given_act, r.m4_r2_admin_no_rx_act),
                xytext=(dx, dy), textcoords="offset points", fontsize=7.5, fontweight="bold", color=C_DARK,
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82),
                arrowprops=dict(arrowstyle="-", color="#777777", lw=0.65),
                zorder=6,
            )
    ax2.set_xlim(-3, 102)
    ax2.set_ylim(-4, 70)
    ax2.set_xlabel("Ordered Not Given, r1 (%)")
    ax2.set_ylabel("Given Without Rx, r2 (%)")
    ax2.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#E0E0E0")
    ax2.grid(True, linestyle=":", alpha=0.40)
    add_panel_tag(ax2, "B", x=-0.14, y=1.03)

    save_both(fig, "Fig1_v3_concordance_and_formulary")


def make_fig2() -> None:
    ca = pd.read_csv(TAB / "table_p3a_clockA_triangulation.csv")
    sub = ca[ca["comparison"] == "actual_admin_01_vs_11_and_10"].copy()
    ins_fb = pd.read_csv(TAB / "table_p3a_insulin_feedback_strata.csv")

    fig = plt.figure(figsize=(15.4, 6.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.05], wspace=0.28)

    # Panel A: Dual-DB Clock A Dumbbell Plot (exact same 3-color system + uniform Drug (Route) names!)
    ax1 = fig.add_subplot(gs[0])
    dumbbell_specs = [
        ("MIMIC-IV", "IV MgSO4 (excl OBS) -> 2-8h ΔMg", "MgSO4 (IV) [ΔMg ≥ 0.3] — MIMIC-IV", 0),
        ("NWICU", "IV MgSO4 -> 2-8h ΔMg", "MgSO4 (IV) [ΔMg ≥ 0.3] — NWICU", 0),
        ("MIMIC-IV", "IV Methylpred -> 4-12h ΔGlu (all)", "Methylpred. (IV) [ΔGlu ≥ 40] — MIMIC-IV", 1),
        ("NWICU", "IV Methylpred -> 4-12h ΔGlu", "Methylpred. (IV) [ΔGlu ≥ 40] — NWICU", 1),
        ("MIMIC-IV", "Therapeutic IV Heparin -> 2-12h ΔaPTT", "Heparin Ther. (IV) [ΔaPTT ≥ 15s] — MIMIC-IV", 2),
        ("NWICU", "Therapeutic IV Heparin -> 2-12h ΔaPTT", "Heparin Ther. (IV) [ΔaPTT ≥ 15s] — NWICU", 2),
        ("MIMIC-IV", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT", "Heparin Proph. (SC) [Neg. Ctrl] — MIMIC-IV", 3),
        ("NWICU", "SC Prophylactic Heparin (neg ctrl) -> 2-12h ΔaPTT", "Heparin Proph. (SC) [Neg. Ctrl] — NWICU", 3),
        ("MIMIC-IV", "Warfarin (base INR <= 1.5, naive/low)", "Warfarin (PO/NG) [INR ≤ 1.5] — MIMIC-IV", 4),
        ("NWICU", "Warfarin -> 24-96h log(PT_post/PT_base) [matched ref interval]", "Warfarin (PO/NG) [PT ≥ 1.2×] — NWICU", 4),
    ]
    rows_a = []
    for db, pname, lbl, gid in dumbbell_specs:
        m = sub[(sub["database"] == db) & (sub["probe"] == pname)]
        if len(m):
            r = m.iloc[0]
            v01 = r["hit_pct_01"] if (pd.notna(r["n_01"]) and r["n_01"] >= 10) else np.nan
            v11 = r["hit_pct_11"] if (pd.notna(r["n_11"]) and r["n_11"] >= 10) else np.nan
            v10 = r["hit_pct_10"] if (pd.notna(r["n_10"]) and r["n_10"] >= 10) else np.nan
            rows_a.append((lbl, v11, v01, v10, gid))

    ya = np.arange(len(rows_a))
    for i, (lbl, v11, v01, v10, gid) in enumerate(rows_a):
        if gid % 2 == 1:
            ax1.axhspan(i - 0.48, i + 0.48, color="#F6F8FA", zorder=0)
        vals = [v for v in (v11, v01, v10) if pd.notna(v)]
        if len(vals) >= 2:
            ax1.plot([min(vals), max(vals)], [i, i], color="#95A5A6", linewidth=2.2, zorder=2)
        if pd.notna(v10):
            ax1.scatter(v10, i, marker="s", s=64, color=C_ORANGE, edgecolor=C_DARK, linewidth=0.7, zorder=4)
        if pd.notna(v01):
            ax1.scatter(v01, i, marker="D", s=64, color=C_TEAL, edgecolor=C_DARK, linewidth=0.7, zorder=5)
        if pd.notna(v11):
            ax1.scatter(v11, i, marker="o", s=70, color=C_BLUE, edgecolor=C_DARK, linewidth=0.7, zorder=6)

    ax1.set_yticks(ya)
    ax1.set_yticklabels([r[0] for r in rows_a], fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xlim(-3, 103)
    ax1.set_xlabel("Patients Meeting Pharmacodynamic Response (%)")
    ax1.scatter([], [], marker="o", s=64, color=C_BLUE, edgecolor=C_DARK, linewidth=0.7, label="Rx+ / Admin+")
    ax1.scatter([], [], marker="D", s=60, color=C_TEAL, edgecolor=C_DARK, linewidth=0.7, label="Rx− / Admin+")
    ax1.scatter([], [], marker="s", s=60, color=C_ORANGE, edgecolor=C_DARK, linewidth=0.7, label="Rx+ / Admin−")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.11), ncol=3, fontsize=8.2)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    add_panel_tag(ax1, "A", x=-0.42, y=1.02)

    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1], height_ratios=[1.05, 0.95], hspace=0.42)

    # Panel B: Warfarin Baseline-INR Stratified ΔINR (showing withheld counts clearly!)
    ax_b1 = fig.add_subplot(gs_b[0])
    w_strata = [
        ("Warfarin (base INR <= 1.5, naive/low)", "≤1.5"),
        ("Warfarin (1.5 < base INR <= 2.0, subther)", "1.5–2.0"),
        ("Warfarin (2.0 < base INR < 3.0, therapeutic)", "2.0–3.0"),
        ("Warfarin (base INR >= 3.0, high/titration-hold)", "≥3.0"),
    ]
    w_rows = []
    for pname, short in w_strata:
        m = sub[(sub["database"] == "MIMIC-IV") & (sub["probe"] == pname)]
        if len(m):
            r = m.iloc[0]
            w_rows.append((short, r["delta_med_11"], r["delta_med_01"], r["delta_med_10"], int(r["n_10"])))
    xw = np.arange(len(w_rows))
    bw = 0.25
    ax_b1.axhline(0.0, color=C_DARK, linewidth=0.85, linestyle="--")
    ax_b1.bar(xw - bw, [r[1] for r in w_rows], width=bw, color=C_BLUE, label="Rx+ / Admin+")
    ax_b1.bar(xw, [r[2] for r in w_rows], width=bw, color=C_TEAL, label="Rx− / Admin+")
    ax_b1.bar(xw + bw, [r[3] for r in w_rows], width=bw, color=C_ORANGE, label="Rx+ / Admin−")
    for i, r in enumerate(w_rows):
        for off, val in [(-bw, r[1]), (0, r[2]), (bw, r[3])]:
            if pd.notna(val):
                va = "bottom" if val >= 0 else "top"
                dy = 0.04 if val >= 0 else -0.05
                ax_b1.text(i + off, val + dy, f"{val:+.2f}", ha="center", va=va, fontsize=7.2, fontweight="bold")
    ax_b1.set_xticks(xw)
    ax_b1.set_xticklabels([f"{r[0]}\n(held n={r[4]})" for r in w_rows], fontsize=8.0)
    ax_b1.set_xlabel("Baseline INR Stratum — Warfarin (PO/NG)")
    ax_b1.set_ylabel("Post-Dose ΔINR (24–96h)")
    ax_b1.set_ylim(-1.72, 0.70)
    ax_b1.legend(loc="lower left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#E0E0E0")
    ax_b1.grid(axis="y", linestyle=":", alpha=0.45)
    add_panel_tag(ax_b1, "B", x=-0.16, y=1.04)

    # Panel C: Insulin Baseline-Glucose Stratified Withholding Rate (unified active-Rx denominator!)
    ax_b2 = fig.add_subplot(gs_b[1])
    xi = np.arange(len(ins_fb))
    w2 = 0.50
    tot_ng = ins_fb["pct_not_given_r1"].to_numpy(dtype=float)
    ss_of_ng = ins_fb["pct_explicit_sliding_scale_ng"].to_numpy(dtype=float)
    ss_part = tot_ng * (ss_of_ng / 100.0)
    oth_part = np.maximum(0.0, tot_ng - ss_part)
    ax_b2.bar(xi, ss_part, width=w2, color=C_AMBER, label="Explicit Sliding-Scale Hold")
    ax_b2.bar(xi, oth_part, bottom=ss_part, width=w2, color=C_ORANGE, label="Other Ordered Not Given")
    for i in range(len(ins_fb)):
        ax_b2.text(
            i, tot_ng[i] + 1.5, f"{tot_ng[i]:.1f}%\n({ss_of_ng[i]:.0f}% SS)",
            ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=C_DARK,
        )
    ax_b2.set_xticks(xi)
    ax_b2.set_xticklabels(ins_fb["base_glu_stratum"], fontsize=8.3)
    ax_b2.set_ylim(0, max(72.0, float(tot_ng.max()) + 16.0))
    ax_b2.set_xlabel("Baseline Glucose Stratum, mg/dL — Insulin (SC/IV)")
    ax_b2.set_ylabel("Rx+ / Admin− Rate (%)")
    ax_b2.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#E0E0E0")
    ax_b2.grid(axis="y", linestyle=":", alpha=0.45)
    add_panel_tag(ax_b2, "C", x=-0.16, y=1.04)

    save_both(fig, "Fig2_v3_clockA_triangulation_and_feedback")


def make_fig3() -> None:
    cb = pd.read_csv(TAB / "table_p3b_clockB_primary_distortion.csv")
    ac = pd.read_csv(TAB / "table_p3b_active_comparator_vanc.csv")
    sh = pd.read_csv(TAB / "table_p3b_shapley_bias_decomposition.csv")
    p5o = pd.read_csv(TAB / "table_p3b_5paradigm_outcome_impact.csv")

    fig = plt.figure(figsize=(17.4, 5.8))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.12, 1.02, 1.15], wspace=0.28)

    # Canonical uniform row mapping shared 1-to-1 between Panel A and Panel B!
    short_map = {
        "magnesium_sulfate_iv": "MgSO4 (IV) → Mg ≥ 2.6",
        "methylprednisolone_iv": "Methylpred. (IV) → Glu ≥ 200",
        "warfarin": "Warfarin (PO/NG) → INR ≥ 4.0",
        "heparin_iv_therapeutic": "Heparin Ther. (IV) → aPTT > 100s",
        "insulin": "Insulin (SC/IV) → Glu < 70",
        "potassium_chloride_replacement": "KCl Replace (PO/IV) → K ≥ 5.5",
    }

    m4_cb = cb[cb["database"] == "MIMIC-IV"].copy()
    plot_rows = []
    for r in m4_cb.itertuples():
        plot_rows.append((r.drug_key, short_map[r.drug_key], 100 * r.delta_rd, 100 * r.delta_rd_lo, 100 * r.delta_rd_hi))
    ac_m4_cef = ac[(ac["database"] == "MIMIC-IV") & (ac["comparison"].str.contains(r"Cefepime \(24h, ev_aki_s1"))].iloc[0]
    plot_rows.append(("vpt_vs_cefepime", "Vanc+PipTazo vs Cefepime (IV) → AKI", ac_m4_cef["delta_rd_total_pct"], ac_m4_cef["delta_rd_lo_pct"], ac_m4_cef["delta_rd_hi_pct"]))
    ac_m4_mer = ac[(ac["database"] == "MIMIC-IV") & (ac["comparison"].str.contains(r"Meropenem \(24h, ev_aki_s1"))].iloc[0]
    plot_rows.append(("vpt_vs_meropenem", "Vanc+PipTazo vs Meropenem (IV) → AKI", ac_m4_mer["delta_rd_total_pct"], ac_m4_mer["delta_rd_lo_pct"], ac_m4_mer["delta_rd_hi_pct"]))

    nw_map = {}
    for r in cb[cb["database"] == "NWICU"].itertuples():
        nw_map[r.drug_key] = (100 * r.delta_rd, 100 * r.delta_rd_lo, 100 * r.delta_rd_hi)
    ac_nw_mer = ac[(ac["database"] == "NWICU") & (ac["comparison"].str.contains(r"Meropenem \(24h, ev_aki_s1"))]
    if len(ac_nw_mer) and pd.notna(ac_nw_mer.iloc[0]["delta_rd_total_pct"]):
        nw_map["vpt_vs_meropenem"] = (
            ac_nw_mer.iloc[0]["delta_rd_total_pct"],
            ac_nw_mer.iloc[0]["delta_rd_lo_pct"],
            ac_nw_mer.iloc[0]["delta_rd_hi_pct"],
        )

    plot_rows = sorted(plot_rows, key=lambda x: x[2], reverse=True)
    y = np.arange(len(plot_rows))

    # Panel A: Pure 2-Color Dual-DB Total Distortion Forest Plot (Blue = MIMIC-IV, Purple = NWICU)
    ax1 = fig.add_subplot(gs[0])
    ax1.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.95)
    for i, (dk, lbl, est, lo, hi) in enumerate(plot_rows):
        if i % 2 == 1:
            ax1.axhspan(i - 0.45, i + 0.45, color="#F7F9FB", zorder=0)
        ax1.errorbar(est, i - 0.14, xerr=[[max(0, est - lo)], [max(0, hi - est)]], fmt="o", color=C_BLUE, capsize=3.2, markersize=6.2, linewidth=1.7, zorder=4)
        if dk in nw_map:
            ne, nlo, nhi = nw_map[dk]
            ax1.errorbar(ne, i + 0.16, xerr=[[max(0, ne - nlo)], [max(0, nhi - ne)]], fmt="s", color=C_PURPLE, capsize=2.8, markersize=5.4, linewidth=1.5, zorder=3)
    ax1.set_yticks(y)
    ax1.set_yticklabels([r[1] for r in plot_rows], fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xlim(-9.2, 6.8)
    ax1.set_xlabel("Risk Difference Shift (Admin − Rx, pct pts)")
    ax1.plot([], [], "o", color=C_BLUE, label="MIMIC-IV")
    ax1.plot([], [], "s", color=C_PURPLE, label="NWICU")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=8.2)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    add_panel_tag(ax1, "A", x=-0.46, y=1.03)

    # Panel B: 1-to-1 Row-Aligned Exact Shapley Bias Decomposition (MIMIC-IV: Orange FP + Teal FN = Black Diamond Total!)
    ax2 = fig.add_subplot(gs[1])
    sh_m4 = sh[sh["database"] == "MIMIC-IV"].set_index("drug_key")
    ax2.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.95)
    for i, (dk, lbl, _, _, _) in enumerate(plot_rows):
        if i % 2 == 1:
            ax2.axhspan(i - 0.45, i + 0.45, color="#F7F9FB", zorder=0)
        if dk not in sh_m4.index:
            continue
        r = sh_m4.loc[dk]
        fp_v = float(r["contrib_fp_10_pct"])
        fn_v = float(r["contrib_fn_01_pct"])
        tot_v = float(r["delta_rd_tot_pct"])
        # Stack same-sign components sequentially; opposite-sign components start from 0 cleanly!
        if fp_v * fn_v >= 0:
            ax2.barh(i, fp_v, height=0.52, color=C_ORANGE, alpha=0.90, zorder=3)
            ax2.barh(i, fn_v, left=fp_v, height=0.52, color=C_TEAL, alpha=0.90, zorder=3)
        else:
            ax2.barh(i, fp_v, height=0.52, color=C_ORANGE, alpha=0.90, zorder=3)
            ax2.barh(i, fn_v, height=0.52, color=C_TEAL, alpha=0.90, zorder=3)
        ax2.scatter(tot_v, i, marker="D", s=46, facecolor="white", edgecolor=C_DARK, linewidth=1.4, zorder=6)

    ax2.set_yticks(y)
    ax2.set_yticklabels([])  # Exact 1-to-1 shared row order with Panel A!
    ax2.invert_yaxis()
    ax2.set_xlim(-6.0, 1.4)
    ax2.set_xlabel("Shapley Bias Contribution (pct pts)")
    h_fp = mpatches.Patch(facecolor=C_ORANGE, alpha=0.90, label="Rx+ / Admin− (FP)")
    h_fn = mpatches.Patch(facecolor=C_TEAL, alpha=0.90, label="Rx− / Admin+ (FN)")
    h_tot = ax2.scatter([], [], marker="D", s=42, facecolor="white", edgecolor=C_DARK, linewidth=1.3, label="Net ΔRD (FP + FN)")
    ax2.legend(handles=[h_fp, h_fn, h_tot], loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=7.8, columnspacing=0.9)
    ax2.grid(axis="x", linestyle=":", alpha=0.45)
    add_panel_tag(ax2, "B", x=-0.10, y=1.03)

    # Panel C: Plain-English 5-Pipeline Comparison vs rx2mar (NO cryptic P1-P4 codes, NO redundant numbers!)
    ax3 = fig.add_subplot(gs[2])
    key_drugs = ["insulin", "potassium_chloride_replacement", "magnesium_sulfate_iv", "methylprednisolone_iv", "warfarin"]
    p_labels = {
        "P1_rx_new_start": "Rx Only",
        "P2_rx_plus_icu": "Rx + ICU Pump",
        "P3_raw_emar_unclean": "Raw eMAR",
        "P4_clean_emar_only": "Clean eMAR Only",
    }
    p_cols = list(p_labels.keys())
    p_colors = [C_AMBER, C_SKY, C_ORANGE, C_BLUE]

    sub5 = p5o[p5o["drug_key"].isin(key_drugs) & p5o["paradigm"].isin(p_cols)].copy()
    x5 = np.arange(len(key_drugs))
    bw = 0.19
    ax3.axhline(0.0, color=C_DARK, linewidth=0.9)
    all_v = []
    for j, (pc, clr) in enumerate(zip(p_cols, p_colors)):
        vals = [sub5[(sub5["drug_key"] == dk) & (sub5["paradigm"] == pc)]["bias_rd_vs_rx2mar_pct"].values[0] for dk in key_drugs]
        all_v.extend(vals)
        ax3.bar(x5 + (j - 1.5) * bw, vals, width=bw, color=clr, label=p_labels[pc])
    ax3.set_xticks(x5)
    ax3.set_xticklabels([DRUG_UNIFORM[d].replace(" (", "\n(") for d in key_drugs], fontsize=7.9)
    ax3.set_ylim(min(min(all_v) - 0.5, -1.0), max(max(all_v) + 0.6, 5.0))
    ax3.set_ylabel("RD Bias vs rx2mar (pct pts)")
    ax3.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=7.8, columnspacing=1.0)
    ax3.grid(axis="y", linestyle=":", alpha=0.45)
    add_panel_tag(ax3, "C", x=-0.16, y=1.03)

    save_both(fig, "Fig3_v3_clockB_shapley_and_pipelines")


def make_fig_s1() -> None:
    ft = pd.read_csv(TAB / "table_s_nwicu_confirmed_forensics.csv")
    bio = pd.read_csv(TAB / "table_s_nwicu_confirmed_bio_attenuation.csv")

    fig = plt.figure(figsize=(14.0, 5.0))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.15, 1.05], wspace=0.28)

    # Panel A: 100% 19.20M-Row NWICU Timeline Forensics vs MIMIC-IV Benchmark
    ax1 = fig.add_subplot(gs[0])
    x = np.arange(len(ft))
    bw = 0.25
    ax1.bar(x - bw, ft["exact_hour_pct"], width=bw, color=C_BLUE, label="Exact :00:00 Timestamp")
    ax1.bar(x, ft["after_disch_pct"], width=bw, color=C_ORANGE, label="After Hospital Discharge")
    stop_v = ft["after_stop_pct"].fillna(0.0)
    ax1.bar(x + bw, stop_v, width=bw, color=C_AMBER, label="After Order Stop Time")
    for i, r in enumerate(ft.itertuples()):
        if r.exact_hour_pct >= 5:
            ax1.text(i - bw, r.exact_hour_pct + 1.6, f"{r.exact_hour_pct:.1f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
        if r.after_disch_pct >= 2:
            ax1.text(i, r.after_disch_pct + 1.6, f"{r.after_disch_pct:.1f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
        if pd.notna(r.after_stop_pct) and r.after_stop_pct >= 2:
            ax1.text(i + bw, r.after_stop_pct + 1.6, f"{r.after_stop_pct:.1f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
    # Clean callout for 1.30M post-mortem Confirmed rows
    ax1.annotate(
        "1.30M rows after\ndeceased discharge",
        xy=(1.0, 53.6), xytext=(1.55, 67.0),
        fontsize=7.8, fontweight="bold", color=C_ORANGE,
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.1),
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F0", ec=C_ORANGE, lw=0.8),
    )
    ax1.set_xticks(x)
    ax1.set_xticklabels(ft["group"], fontsize=8.0)
    ax1.set_ylim(0, 96)
    ax1.set_ylabel("Share of eMAR Records (%)")
    ax1.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#E0E0E0")
    ax1.grid(axis="y", linestyle=":", alpha=0.45)
    add_panel_tag(ax1, "A", x=-0.12, y=1.03)

    # Panel B: Biochemical Attenuation in NWICU (Applied vs Confirmed Only vs Rx Only)
    ax2 = fig.add_subplot(gs[1])
    probes = list(bio["probe"].unique())
    xb = np.arange(len(probes))
    bw2 = 0.25
    for j, (grp, clr) in enumerate([
        ("Applied", C_BLUE),
        ("Confirmed Only", C_AMBER),
        ("Rx Only (Not Given)", C_ORANGE),
    ]):
        sub_g = bio[bio["group"] == grp].set_index("probe").reindex(probes)
        ax2.bar(
            xb + (j - 1) * bw2, sub_g["mean_delta"], width=bw2,
            yerr=sub_g["se_delta"], capsize=3.0, color=clr, label=grp,
            error_kw=dict(ecolor=C_DARK, lw=1.0),
        )
    ax2.axhline(0.0, color=C_DARK, linewidth=0.8)
    ax2.set_xticks(xb)
    ax2.set_xticklabels(probes, fontsize=8.0)
    ax2.set_ylabel("Mean Post-Dose Lab Change (±1 SE)")
    ax2.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#E0E0E0")
    ax2.grid(axis="y", linestyle=":", alpha=0.45)
    add_panel_tag(ax2, "B", x=-0.13, y=1.03)

    save_both(fig, "FigS1_nwicu_confirmed_forensics")


def make_fig_s2() -> None:
    qba = pd.read_csv(TAB / "table_p4_temporal_masked_qba_benchmark.csv")
    tp = pd.read_csv(TAB / "table_p4_transport_tipping_point_grid.csv")

    fig = plt.figure(figsize=(14.6, 5.2))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.12], wspace=0.28)

    ax1 = fig.add_subplot(gs[0])
    pairs = list(qba["pair"].unique())
    short_p = {
        "Insulin -> Hypoglycemia <70": "Insulin (SC/IV)\n(<70)",
        "KCl Replacement -> Hyperkalemia >=5.5": "KCl (PO/IV)\n(≥5.5)",
        "IV MgSO4 -> Hypermagnesemia >=2.6 (excl OBS)": "MgSO4 (IV)\n(≥2.6)",
        "IV Methylpred -> Hyperglycemia >=200": "Methylpred. (IV)\n(≥200)",
        "Warfarin -> INR >=4.0 (24-120h)": "Warfarin (PO/NG)\n(≥4.0)",
    }
    methods = [
        ("1_Naive_Rx", "Naive Rx", C_GRAY),
        ("2_Marginal_Fox_QBA", "Marginal QBA", C_AMBER),
        ("3_Cond_PV_NoOutcome_Y", "Cond. PV (No Y)", C_SKY),
        ("4_Cond_PV_Full_WithY", "rx2mar Cond. PV", C_BLUE),
        ("5_SeSp_Reparameterized", "Se/Sp Reparam.", C_TEAL),
    ]
    x = np.arange(len(pairs))
    bw = 0.16
    max_e = 0.0
    for j, (mkey, mlbl, clr) in enumerate(methods):
        vals = [qba[(qba["pair"] == p) & (qba["method"] == mkey)]["abs_err_rd_pct"].values[0] for p in pairs]
        max_e = max(max_e, float(np.nanmax(vals)))
        ax1.bar(x + (j - 2) * bw, vals, width=bw, color=clr, label=mlbl)
    ax1.set_xticks(x)
    ax1.set_xticklabels([short_p.get(p, p) for p in pairs], fontsize=8.0)
    ax1.set_ylim(0, max(4.2, max_e + 0.9))
    ax1.set_ylabel("|RD_est − RD_true| (pct pts)")
    ax1.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#E0E0E0")
    ax1.grid(axis="y", linestyle=":", alpha=0.45)
    add_panel_tag(ax1, "A", x=-0.13, y=1.03)

    ax2 = fig.add_subplot(gs[1])
    tp_ins_eicu = tp[(tp["target_db"] == "eICU_151hosp_ge80pct") & (tp["pair"].str.contains("Insulin"))]
    tp_ins_old = tp[(tp["target_db"] == "MIMIC_low_emar_le2013") & (tp["pair"].str.contains("Insulin"))]
    for sub_tp, mode, lbl, clr, ls in [
        (tp_ins_eicu, "uniform_ppv_shift", "eICU (Uniform PPV)", C_BLUE, "-"),
        (tp_ins_eicu, "differential_y_shift", "eICU (Differential Y)", C_ORANGE, "--"),
        (tp_ins_old, "uniform_ppv_shift", "MIMIC ≤2013 (Uniform PPV)", C_TEAL, "-"),
        (tp_ins_old, "differential_y_shift", "MIMIC ≤2013 (Differential Y)", C_PURPLE, "--"),
    ]:
        s = sub_tp[sub_tp["shift_mode"] == mode].sort_values("odds_multiplier")
        if len(s):
            ax2.plot(s["odds_multiplier"], s["aor_qba_median"], marker="o", linestyle=ls, color=clr, linewidth=2.0, markersize=5, label=lbl)
            if mode == "uniform_ppv_shift" and "eICU" in lbl:
                ax2.axhline(s["aor_obs"].iloc[0], color=C_BLUE, linestyle=":", alpha=0.55, linewidth=1.2, label=f"eICU Naive aOR ({s['aor_obs'].iloc[0]:.2f})")
            if mode == "uniform_ppv_shift" and "MIMIC" in lbl:
                ax2.axhline(s["aor_obs"].iloc[0], color=C_TEAL, linestyle=":", alpha=0.55, linewidth=1.2, label=f"MIMIC ≤2013 Naive aOR ({s['aor_obs'].iloc[0]:.2f})")

    ax2.axvline(1.0, color=C_DARK, linestyle="-", alpha=0.35, linewidth=1.0)
    ax2.set_xscale("log", base=2)
    ax2.set_xticks([0.25, 0.5, 0.75, 1.0, 1.33, 2.0, 4.0])
    ax2.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax2.set_xlabel("Transport Log-Odds Multiplier exp(δ)")
    ax2.set_ylabel("Transported QBA aOR — Insulin (SC/IV)")
    ax2.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#E0E0E0")
    ax2.grid(True, linestyle=":", alpha=0.45)
    add_panel_tag(ax2, "B", x=-0.14, y=1.03)

    save_both(fig, "FigS2_qba_sensitivity_and_tipping_points")


def main() -> None:
    print("[Figures v3 Unified] Generating 3 main figures + 2 supplementary figures...", flush=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig_s1()
    make_fig_s2()
    print("[Figures v3 Unified] Complete!", flush=True)


if __name__ == "__main__":
    main()
