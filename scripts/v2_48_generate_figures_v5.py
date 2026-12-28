"""
rx2mar v2.1.2 / Protocol v2.4 (+ Option 1 icu_before_6h) — Publication-Grade 300-DPI Figure Suite (v5).

Additive script: writes exclusively to `outputs/figures_v5/` (and mirrors PNGs to the review artifact
directory). Never modifies any v4 figure, manuscript file, or SHA-256-locked Protocol v2.4 artifact.

Visual contract (user-approved):
  - ZERO embedded titles, subtitles, captions, or prose footnotes inside any figure canvas
    (crisp bold panel letters A/B/C only for multi-panel figures; standalone schematic has no tag).
  - Unified colorblind-safe Okabe-Ito concordance grammar across all figures.
  - In-figure text hygiene:
      (1) Never repeat words already stated in the legend (e.g., drop `held` and 4x `not given`).
      (2) Identical placement & color for identical numeric annotations (no jumping in/out of bars).
      (3) Zero internal engineering IDs (`R2-R11`, `NR3-1..3`, `Pillar 5`, `L1-L5`, `P1-P5`, `M1`).
  - Reads exclusively from certified CSVs / warehouse parquets with programmatic assertions.

Main Figures (6):
  Fig1_v5_workflow_architecture          : Standalone simplified dual-DB lifecycle & 3-tier ladder.
  Fig2_v5_concordance_and_formulary_cloud: 11 core drugs grouped by 3 archetypes (A) + 270-drug cloud (B).
  Fig3_v5_pharmacodynamic_and_feedback   : Dual-DB acute PD dumbbell (A), Warfarin (B), Insulin (C).
  Fig4_v5_landmark_distortion_and_pipelines: Dual-DB landmark forest (A), Shapley FP/FN (B),
                                             6-drug dual-scale pipeline comparison (C) [icu_before_6h].
  Fig5_v5_workflow_mechanisms_and_nwicu  : 5-block Shapley R^2 (A), AMEs up to +10 pp (B),
                                           NWICU cross-vendor rank validation All/In-train/Unseen (C).
  Fig6_v5_published_study_reanalysis     : All 11/11 evaluated studies (2x3 native-scale grid A-F:
                                           4 structural, 5 regression/causal, 2 forensic era-gap).

Supplementary Figures (4):
  FigS1_v5_prisma_scr_flow               : PRISMA-ScR 1,142 -> 85 -> 11 flowchart (plain English).
  FigS2_v5_nwicu_confirmed_forensics     : 19.20M-row NWICU Confirmed forensics (A) & lab attenuation (B).
  FigS3_v5_qba_sensitivity_and_tipping   : Temporal-masked QBA error (A) & tipping-point grid (B) [icu_before_6h].
  FigS4_v5_replication_equiv_and_structural: Secondary replication contrasts: Wang log-OR (A),
                                             secondary/wide-CI RD (B), aggregate ΔAUROC (C).
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.ticker as mticker

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "outputs" / "tables_v2"
REP = ROOT / "outputs" / "replication_v2"
WH = ROOT / "outputs" / "warehouse_v2"
FIG = ROOT / "outputs" / "figures_v5"
_art_env = os.environ.get("RX2MAR_ARTIFACT_DIR", "").strip()
ART = Path(_art_env) if _art_env else None
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
    "font.size": 9.0,
    "axes.labelsize": 9.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.9,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Unified Colorblind-Safe Okabe-Ito Grammar
C_BLUE = "#0072B2"    # Rx+ / Admin+ (Concordant / Given) / MIMIC-IV / buffered
C_ORANGE = "#D55E00"  # Rx+ / Admin- (Ordered Not Given / FP) / primary drift
C_TEAL = "#009E73"    # Rx- / Admin+ (Given Without Rx / FN) / equivalent
C_AMBER = "#E69F00"   # Sliding-Scale Hold / Rx Only / Confirmed / borderline-wide
C_PURPLE = "#8E44AD"  # NWICU external validation hospital
C_SKY = "#56B4E9"     # Rx + ICU Pump
C_RED = "#B03A2E"     # Post-expired discharge / severe era gap
C_DARK = "#1F2933"
C_SLATE = "#4A5568"
C_GRAY = "#9AA5B1"
C_CLOUD = "#CBD2D9"
C_BG_ALT = "#F6F8FA"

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

# Three-archetype order matching Table 2:
#   1. Ordered-not-given (r1-dominated): KCl, MgSO4, Insulin, Warfarin
#   2. Given-without-order (r2-dominated; Methylpred dual-high): Methylpred, Pip-Tazo, Cefepime, Vancomycin
#   3. Low-discordance / controls: Heparin Proph., Meropenem, Heparin Ther.
ARCHETYPE_ORDER = [
    ("potassium_chloride_replacement", 0),
    ("magnesium_sulfate_iv", 0),
    ("insulin", 0),
    ("warfarin", 0),
    ("methylprednisolone_iv", 1),
    ("piperacillin_tazobactam", 1),
    ("cefepime", 1),
    ("vancomycin_iv", 1),
    ("heparin_subq_prophylactic", 2),
    ("meropenem", 2),
    ("heparin_iv_therapeutic", 2),
]


def add_panel_tag(ax, tag: str, x: float = -0.10, y: float = 1.03) -> None:
    ax.text(
        x, y, tag, transform=ax.transAxes,
        fontsize=13, fontweight="bold", color=C_DARK, va="bottom", ha="left",
    )


def save_both(fig, stem: str) -> None:
    png_p = FIG / f"{stem}.png"
    pdf_p = FIG / f"{stem}.pdf"
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white", pad_inches=0.14)
    fig.savefig(pdf_p, bbox_inches="tight", facecolor="white", pad_inches=0.14)
    plt.close(fig)
    if ART is not None and ART.exists():
        shutil.copy2(png_p, ART / png_p.name)
    print(f"  Saved {stem}.png & .pdf", flush=True)


def _rbox(ax, x, y, w, h, fc, ec, lw=1.15, rad=0.5, z=2, ls="-"):
    p = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={rad}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=z,
    )
    ax.add_patch(p)
    return p


def _arrow(ax, x1, y1, x2, y2, color=C_SLATE, lw=1.35, style="-|>", ms=11, ls="-", z=3, rad=0.0):
    a = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle=style, mutation_scale=ms, linewidth=lw, linestyle=ls,
        color=color, connectionstyle=f"arc3,rad={rad}", zorder=z,
    )
    ax.add_patch(a)


# =============================================================================
# FIGURE 1: Standalone Simplified Dual-DB Architecture & Three-Tier Ladder
# =============================================================================
def make_fig1() -> None:
    fig, ax = plt.subplots(figsize=(13.2, 4.35))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 33.5)
    ax.axis("off")

    for cx, lbl in [
        (15.8, "Source EHR Tables"),
        (48.8, "rx2mar v2.1.4 Engine"),
        (82.8, "Three-Tier Ascertainment Ladder"),
    ]:
        ax.text(cx, 31.6, lbl, ha="center", va="center", fontsize=9.6, fontweight="bold", color=C_SLATE)

    # Left top: MIMIC-IV (7 physical tables across 6 source groups)
    _rbox(ax, 1.0, 14.0, 29.6, 15.6, "#F0F6FA", C_BLUE, lw=1.4, rad=0.95)
    ax.text(2.5, 27.3, "MIMIC-IV v3.1 (8 tables + 2 lookup)", fontsize=8.5, fontweight="bold", color=C_BLUE, va="center")
    ax.text(2.5, 24.4, "152,394 admissions (≥2017)", fontsize=7.6, color=C_SLATE, va="center")
    sub_m4 = [
        (2.4, 19.3, 8.0, 3.5, "poe / detail", "Order entry", "#FFFFFF", C_GRAY),
        (11.4, 19.3, 9.2, 3.5, "pharmacy / Rx", "Dispense & Rx", "#FFF7ED", C_ORANGE),
        (21.6, 19.3, 7.6, 3.5, "emar / detail", "Barcode scan", "#E6F4F1", C_TEAL),
        (2.4, 15.1, 12.9, 3.2, "icu.inputevents", "ICU pump", "#E6F4F1", C_TEAL),
        (16.3, 15.1, 12.9, 3.2, "ed.pyxis", "ED cabinet", "#F3F4F6", C_GRAY),
    ]
    for bx, by, bw, bh, t1, t2, fc, ec in sub_m4:
        _rbox(ax, bx, by, bw, bh, fc, ec, lw=0.9, rad=0.45, z=3)
        ax.text(bx + bw / 2, by + bh * 0.66, t1, ha="center", va="center", fontsize=6.9, fontweight="bold", color=C_DARK, zorder=4)
        ax.text(bx + bw / 2, by + bh * 0.26, t2, ha="center", va="center", fontsize=6.2, color=C_SLATE, zorder=4)
    _arrow(ax, 10.4, 21.05, 11.4, 21.05, C_SLATE, lw=0.95, ms=7.0, z=5)
    _arrow(ax, 20.6, 21.05, 21.6, 21.05, C_SLATE, lw=0.95, ms=7.0, z=5)

    # Left bottom: NWICU (2 medication tables)
    _rbox(ax, 1.0, 1.4, 29.6, 10.8, "#F8F3FA", C_PURPLE, lw=1.4, rad=0.95)
    ax.text(2.5, 9.9, "NWICU v0.1.0 (2 med tables)", fontsize=8.8, fontweight="bold", color=C_PURPLE, va="center")
    ax.text(2.5, 7.2, "56,492 admissions", fontsize=7.6, color=C_SLATE, va="center")
    sub_nw = [
        (2.4, 2.7, 12.9, 3.4, "prescriptions", "Orders (Rx)", "#FFF7ED", C_ORANGE),
        (16.3, 2.7, 12.9, 3.4, "emar", "Applied only", "#E6F4F1", C_TEAL),
    ]
    for bx, by, bw, bh, t1, t2, fc, ec in sub_nw:
        _rbox(ax, bx, by, bw, bh, fc, ec, lw=0.9, rad=0.45, z=3)
        ax.text(bx + bw / 2, by + bh * 0.66, t1, ha="center", va="center", fontsize=6.9, fontweight="bold", color=C_DARK, zorder=4)
        ax.text(bx + bw / 2, by + bh * 0.26, t2, ha="center", va="center", fontsize=6.2, color=C_SLATE, zorder=4)

    # Center: 5-step engine (concise, zero L1-L5 jargon)
    _rbox(ax, 35.3, 1.9, 27.0, 27.2, "#F8FAFC", C_DARK, lw=1.5, rad=1.0)
    steps_eng = [
        (23.8, "1. Admission-Era Guard", "adm_yr_lo ≥ 2017", "#EBF5FB", C_BLUE),
        (18.7, "2. Action Semantics", "Given vs Not Given / Confirmed", "#E8F8F5", C_TEAL),
        (13.6, "3. Quarantine & Route Audit", "Exclude flushes; as-of routes", "#FEF9E7", C_AMBER),
        (8.5, "4. Multi-Channel Union", "eMAR ∪ ICU pump (MIMIC-IV)", "#E8F8F5", C_TEAL),
        (3.4, "5. Boundary Cap", "Configurable ≤ exit cap", "#F4F6F7", C_SLATE),
    ]
    for sy, st, sd, fc, ec in steps_eng:
        _rbox(ax, 37.0, sy, 23.6, 4.0, fc, ec, lw=1.0, rad=0.5, z=3)
        ax.text(48.8, sy + 2.65, st, ha="center", va="center", fontsize=7.9, fontweight="bold", color=C_DARK, zorder=4)
        ax.text(48.8, sy + 1.0, sd, ha="center", va="center", fontsize=6.8, color=C_SLATE, zorder=4)

    _arrow(ax, 30.6, 21.8, 35.3, 21.0, C_BLUE, lw=1.8, ms=13)
    _arrow(ax, 30.6, 6.8, 35.3, 9.8, C_PURPLE, lw=1.8, ms=13)

    # Right: Three-Tier Ascertainment Ladder (zero R9 jargon, concise)
    tiers = [
        (20.4, 8.7, "Tier 1 · Execution & Route", "Reconciled", "708-drug atlas; dual-DB audit\nRx+/Admin+, Rx+/Admin−, Rx−/Admin+", "#EBF5FB", C_BLUE, "-"),
        (11.1, 7.8, "Tier 2 · Timing & Sequence", "Reconciled", "Carried-in vs new-start active Rx\nFirst verified time & sequence", "#E8F8F5", C_TEAL, "-"),
        (1.9, 7.7, "Tier 3 · Dose Intensity", "Guardrail", "Raw dose/unit tuple flags\nCross-channel alerts (e.g., diuretic dose)", "#FEF9E7", C_AMBER, "--"),
    ]
    for ty, th, tt, ts, td, fc, ec, ls in tiers:
        _rbox(ax, 66.8, ty, 32.2, th, fc, ec, lw=1.4, rad=0.9, z=2, ls=ls)
        ax.text(68.5, ty + th - 2.0, tt, fontsize=8.8, fontweight="bold", color=C_DARK, va="center")
        ax.text(97.3, ty + th - 2.0, ts, fontsize=7.2, fontweight="bold", color=ec, va="center", ha="right")
        ax.text(68.5, ty + (th - 2.7) / 2, td, fontsize=7.4, color=C_SLATE, va="center", linespacing=1.38)

    _arrow(ax, 62.3, 22.8, 66.8, 24.7, C_BLUE, lw=1.7, ms=12)
    _arrow(ax, 62.3, 15.2, 66.8, 15.0, C_TEAL, lw=1.7, ms=12)
    _arrow(ax, 62.3, 8.0, 66.8, 5.8, C_AMBER, lw=1.6, ms=11, ls="--")

    save_both(fig, "Fig1_v5_workflow_architecture")


# =============================================================================
# FIGURE 2: 11 Core Drugs (3-Archetype Order, A) + 270-Drug Cloud (B)
# =============================================================================
def make_fig2() -> None:
    p2 = pd.read_csv(TAB / "table_p2_showcase_5states_and_4rates.csv")
    f_atl = pd.read_csv(TAB / "formulary_5layer_ge385_raw.csv")

    fig = plt.figure(figsize=(15.4, 5.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.24], wspace=0.56)

    # Panel A: 11 Core Drugs grouped into 3 archetypes with subtle gaps
    ax1 = fig.add_subplot(gs[0])
    keys = [k for k, _ in ARCHETYPE_ORDER]
    gids = [g for _, g in ARCHETYPE_ORDER]
    p2_s = p2.set_index("drug_key").reindex(keys).reset_index()
    p2_s["label"] = p2_s["drug_key"].map(DRUG_UNIFORM)
    p2_s["c_conc"] = p2_s["m4_st1_co_obs"]
    p2_s["c_fp"] = p2_s["m4_st2a_explicit_ng"] + p2_s["m4_st2b_no_admin_doc"]
    p2_s["c_fn"] = p2_s["m4_st3_admin_upstream_ord"] + p2_s["m4_st4_admin_no_ord"]
    p2_s["c_ord_only"] = p2_s["m4_st5a_pyxis_only"] + p2_s["m4_st5b_upstream_only"]
    tot = (p2_s["c_conc"] + p2_s["c_fp"] + p2_s["c_fn"] + p2_s["c_ord_only"]).replace(0, 1)

    y_pos = []
    cur = 0.0
    for i, g in enumerate(gids):
        if i > 0 and g != gids[i - 1]:
            cur += 0.45
        y_pos.append(cur)
        cur += 1.0
    y = np.array(y_pos)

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

    # Subtle horizontal dashed dividers between the 3 archetypes + crisp right-side subtle tags
    for idx_break in [3, 7]:
        ymid = 0.5 * (y[idx_break] + y[idx_break + 1])
        ax1.axhline(ymid, color="#CBD2D9", linestyle="--", linewidth=0.85, zorder=1)
    grp_labels = [
        (0.5 * (y[0] + y[3]), "Ordered-not-given\n($r_1$-dominated)", C_ORANGE),
        (0.5 * (y[4] + y[7]), "Given-without-order\n($r_2$-dominated)", C_TEAL),
        (0.5 * (y[8] + y[10]), "Low-discordance /\ncomparator controls", C_SLATE),
    ]
    for gy, glbl, gclr in grp_labels:
        ax1.text(101.6, gy, glbl, ha="left", va="center", fontsize=6.4, color=gclr, linespacing=1.18)

    ax1.set_yticks(y)
    ax1.set_yticklabels(p2_s["label"], fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 100)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xlabel("Share of Admissions With Any Drug Record (%)")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, fontsize=7.8, columnspacing=1.1)
    add_panel_tag(ax1, "A", x=-0.27, y=1.03)

    # Panel B: 270-Drug Formulary Cloud (wider canvas, spacious non-overlapping labels)
    ax2 = fig.add_subplot(gs[1])
    max_n = float(max(f_atl["m4_n_adm_any"].max(), p2["m4_n_any_exposed"].max()))

    def _sz(n_arr):
        return 12.0 + 190.0 * np.power(np.clip(n_arr, 1, None) / max_n, 0.62)

    ax2.scatter(
        f_atl["m4_r1_pct"], f_atl["m4_r2_pct"],
        s=_sz(f_atl["m4_n_adm_any"].to_numpy()),
        color=C_CLOUD, edgecolor="#8D99AE", alpha=0.40, linewidth=0.5, zorder=2,
    )
    ax2.scatter(
        p2["m4_r1_rx_not_given_act"], p2["m4_r2_admin_no_rx_act"],
        s=_sz(p2["m4_n_any_exposed"].to_numpy()),
        color=C_BLUE, edgecolor=C_DARK, linewidth=1.0, zorder=5,
    )
    ax2.axvline(20.0, color=C_GRAY, linestyle="--", linewidth=0.85, alpha=0.65, zorder=1)
    ax2.axhline(20.0, color=C_GRAY, linestyle="--", linewidth=0.85, alpha=0.65, zorder=1)

    offsets = {
        "methylprednisolone_iv": (16, 16, "left"),
        "piperacillin_tazobactam": (16, 15, "left"),
        "cefepime": (18, 9, "left"),
        "vancomycin_iv": (20, 2, "left"),
        "meropenem": (14, 12, "left"),
        "magnesium_sulfate_iv": (18, 25, "left"),
        "warfarin": (28, 56, "left"),
        "potassium_chloride_replacement": (14, 18, "left"),
        "insulin": (26, -5, "left"),
        "heparin_subq_prophylactic": (48, -19, "left"),
        "heparin_iv_therapeutic": (-4, -22, "left"),
    }
    for r in p2.itertuples():
        if r.drug_key in offsets:
            dx, dy, ha = offsets[r.drug_key]
            ax2.annotate(
                DRUG_UNIFORM[r.drug_key],
                (r.m4_r1_rx_not_given_act, r.m4_r2_admin_no_rx_act),
                xytext=(dx, dy), textcoords="offset points",
                fontsize=7.3, fontweight="bold", color=C_DARK, ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color="#6C757D", lw=0.65, shrinkA=1, shrinkB=3),
                zorder=6,
            )

    ax2.set_xlim(-3, 103)
    ax2.set_ylim(-11, 101)
    ax2.set_xlabel(r"Ordered Not Given, $r_1$ (%)")
    ax2.set_ylabel(r"Given Without Rx, $r_2$ (%)")
    ax2.grid(True, linestyle=":", alpha=0.35)

    leg_group = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=6.5, markerfacecolor=C_CLOUD, markeredgecolor="#8D99AE", alpha=0.7, label="Hospital formulary"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=7.0, markerfacecolor=C_BLUE, markeredgecolor=C_DARK, label="Core validation"),
    ]
    leg1 = ax2.legend(handles=leg_group, loc="upper left", bbox_to_anchor=(0.01, 0.99), fontsize=7.7, frameon=False, handletextpad=0.4)
    ax2.add_artist(leg1)

    leg_sizes = [
        ax2.scatter([], [], s=_sz(np.array([v]))[0], color=C_CLOUD, edgecolor=C_SLATE, linewidth=0.75, label=lbl)
        for v, lbl in [(1000, "1,000"), (10000, "10,000"), (50000, "50,000")]
    ]
    ax2.legend(
        handles=leg_sizes, title="Admissions", title_fontsize=7.5,
        loc="upper right", bbox_to_anchor=(0.99, 0.89),
        fontsize=7.4, frameon=False, labelspacing=0.85, handletextpad=0.6,
    )
    add_panel_tag(ax2, "B", x=-0.12, y=1.03)

    save_both(fig, "Fig2_v5_concordance_and_formulary_cloud")


# =============================================================================
# FIGURE 3: Dual-DB Acute PD Dumbbell (A) + Warfarin (B) + Insulin (C)
# =============================================================================
def make_fig3() -> None:
    ca = pd.read_csv(TAB / "table_p3a_clockA_triangulation.csv")
    sub = ca[ca["comparison"] == "actual_admin_01_vs_11_and_10"].copy()
    sub_co = ca[ca["comparison"] == "common_opportunity_11_vs_10"].copy()
    ins_fb = pd.read_csv(TAB / "table_p3a_insulin_feedback_strata.csv")

    fig = plt.figure(figsize=(15.4, 6.5))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.10, 1.24], wspace=0.30)

    # Panel A: Dual-DB Acute PD Dumbbell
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
            ax1.axhspan(i - 0.48, i + 0.48, color=C_BG_ALT, zorder=0)
        vals = [v for v in (v11, v01, v10) if pd.notna(v)]
        if len(vals) >= 2:
            ax1.plot([min(vals), max(vals)], [i, i], color="#95A5A6", linewidth=2.2, zorder=2)
        if pd.notna(v10):
            ax1.scatter(v10, i, marker="s", s=62, color=C_ORANGE, edgecolor=C_DARK, linewidth=0.7, zorder=4)
        if pd.notna(v01):
            ax1.scatter(v01, i, marker="D", s=62, color=C_TEAL, edgecolor=C_DARK, linewidth=0.7, zorder=5)
        if pd.notna(v11):
            ax1.scatter(v11, i, marker="o", s=68, color=C_BLUE, edgecolor=C_DARK, linewidth=0.7, zorder=6)

    ax1.set_yticks(ya)
    ax1.set_yticklabels([r[0] for r in rows_a], fontsize=8.1)
    ax1.invert_yaxis()
    ax1.set_xlim(-3, 103)
    ax1.set_xlabel("Admissions Meeting Pharmacodynamic Response (%)")
    ax1.scatter([], [], marker="o", s=60, color=C_BLUE, edgecolor=C_DARK, linewidth=0.7, label="Rx+ / Admin+")
    ax1.scatter([], [], marker="D", s=58, color=C_TEAL, edgecolor=C_DARK, linewidth=0.7, label="Rx− / Admin+")
    ax1.scatter([], [], marker="s", s=58, color=C_ORANGE, edgecolor=C_DARK, linewidth=0.7, label="Rx+ / Admin−")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.12), ncol=3, fontsize=8.0)
    ax1.grid(axis="x", linestyle=":", alpha=0.40)
    add_panel_tag(ax1, "A", x=-0.46, y=1.02)

    # Right column: Panel B (Warfarin) & Panel C (Insulin)
    gs_r = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1], height_ratios=[1.05, 0.95], hspace=0.48)
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_r[0], width_ratios=[1.12, 1.0], wspace=0.14)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1])

    w_strata = [
        ("Warfarin (base INR <= 1.5, naive/low)", "INR ≤ 1.5"),
        ("Warfarin (1.5 < base INR <= 2.0, subther)", "1.5 < INR ≤ 2.0"),
        ("Warfarin (2.0 < base INR < 3.0, therapeutic)", "2.0 < INR < 3.0"),
        ("Warfarin (base INR >= 3.0, high/titration-hold)", "INR ≥ 3.0"),
    ]
    w_rows = []
    for pname, short in w_strata:
        r = sub_co[(sub_co["database"] == "MIMIC-IV") & (sub_co["probe"] == pname)].iloc[0]
        n11, n10 = int(r["n_11"]), int(r["n_10"])
        ntot = n11 + n10
        pct_ng = 100.0 * n10 / ntot
        w_rows.append((short, ntot, 100.0 - pct_ng, pct_ng, float(r["delta_med_11"]), float(r["delta_med_10"])))

    yw = np.arange(len(w_rows))
    giv_w = np.array([r[2] for r in w_rows])
    ng_w = np.array([r[3] for r in w_rows])
    ax_b1.barh(yw, giv_w, height=0.60, color=C_BLUE, label="Given")
    ax_b1.barh(yw, ng_w, left=giv_w, height=0.60, color=C_ORANGE, label="Not given")

    # Unified placement: ALL 4 orange shares outside-right as one aligned column (NO `held` word!)
    for i, r in enumerate(w_rows):
        ax_b1.text(102.2, i, f"{r[3]:.1f}%", ha="left", va="center", fontsize=7.6, fontweight="bold", color=C_ORANGE)
    ax_b1.text(109.5, -0.58, "Not given", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=C_ORANGE)

    ax_b1.set_yticks(yw)
    ax_b1.set_yticklabels([f"{r[0]}  (n={r[1]:,d})" for r in w_rows], fontsize=8.0)
    ax_b1.invert_yaxis()
    ax_b1.set_xlim(0, 120)
    ax_b1.set_xticks([0, 25, 50, 75, 100])
    ax_b1.set_xlabel("Active Warfarin Admissions (%)")
    ax_b1.grid(axis="x", linestyle=":", alpha=0.35)
    add_panel_tag(ax_b1, "B", x=-0.38, y=1.08)

    # B2: Paired ΔINR dumbbell with wider left padding so -1.40 never crowds the spine
    ax_b2.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.9)
    for i, r in enumerate(w_rows):
        d11, d10 = r[4], r[5]
        ax_b2.plot([d10, d11], [i, i], color="#95A5A6", linewidth=2.2, zorder=2)
        ax_b2.scatter(d10, i, marker="s", s=58, color=C_ORANGE, edgecolor=C_DARK, linewidth=0.7, zorder=4)
        ax_b2.scatter(d11, i, marker="o", s=62, color=C_BLUE, edgecolor=C_DARK, linewidth=0.7, zorder=5)
        ax_b2.text(d10 - 0.10, i, f"{d10:+.2f}", ha="right", va="center", fontsize=7.4, fontweight="bold", color=C_ORANGE)
        ax_b2.text(d11 + 0.10, i, f"{d11:+.2f}", ha="left", va="center", fontsize=7.4, fontweight="bold", color=C_BLUE)
    ax_b2.set_yticks(yw)
    ax_b2.set_yticklabels([])
    ax_b2.invert_yaxis()
    ax_b2.set_xlim(-2.22, 1.04)
    ax_b2.set_xticks([-1.5, -1.0, -0.5, 0.0, 0.5])
    ax_b2.set_xlabel("Median ΔINR, Nearest 72h (Post − Base)")
    ax_b2.text(0.32, 1.01, "← Fell", transform=ax_b2.transAxes, ha="center", va="bottom", fontsize=6.9, color=C_SLATE)
    ax_b2.text(0.84, 1.01, "Rose →", transform=ax_b2.transAxes, ha="center", va="bottom", fontsize=6.9, color=C_SLATE)
    ax_b2.grid(axis="x", linestyle=":", alpha=0.35)
    ax_b1.legend(loc="upper center", bbox_to_anchor=(0.95, 1.26), ncol=2, fontsize=7.8)

    # Panel C: Insulin exact joint computation (verified against table_p3a_insulin_feedback_strata.csv)
    m4_hi_i = pd.read_parquet(WH / "mimic4_v2_cohort.parquet", columns=["hadm_id", "in_high_emar_era", "exit_hr", "insulin_emar_ss24"])
    m4_hi_i = m4_hi_i[m4_hi_i["in_high_emar_era"] == 1].set_index("hadm_id")
    m4_ev_i = pd.read_parquet(WH / "mimic4_v2_clockA_events.parquet")
    m4_ev_i = m4_ev_i[m4_ev_i["drug_key"] == "insulin"].copy()
    ex_ev_i_s = np.rint(m4_ev_i["hadm_id"].map(m4_hi_i["exit_hr"]).to_numpy(dtype=float) * 3600.0)
    sched_s = np.rint(m4_ev_i["emar_sched_hr"].to_numpy(dtype=float) * 3600.0)
    m4_ev_i["emar_sched_hr"] = m4_ev_i["emar_sched_hr"].where(sched_s <= ex_ev_i_s, np.nan)
    m4_ev_i["t0"] = np.where(
        m4_ev_i["admin24"] == 1,
        m4_ev_i["first_admin_24h"],
        m4_ev_i["emar_sched_hr"].where(m4_ev_i["emar_sched_hr"].notna(), m4_ev_i["rx_start_hr"]),
    )
    m4_lb_i = pd.read_parquet(WH / "mimic4_v2_clockA_labs.parquet")
    m4_lb_i = m4_lb_i[
        (m4_lb_i["lab_type"] == "glu")
        & (np.rint(m4_lb_i["hrs"].to_numpy(dtype=float) * 3600.0) <= np.rint(m4_lb_i["hadm_id"].map(m4_hi_i["exit_hr"]).to_numpy(dtype=float) * 3600.0))
    ]
    ins_g = m4_lb_i.merge(
        m4_ev_i[["hadm_id", "rx_act24", "admin24", "t0"]].dropna(subset=["t0"]), on="hadm_id"
    )
    ins_g["hrs_sec"] = np.rint(ins_g["hrs"].to_numpy(dtype=float) * 3600.0)
    ins_g["t0_sec"] = np.rint(ins_g["t0"].to_numpy(dtype=float) * 3600.0)
    ins_pre = (
        ins_g[((ins_g["hrs_sec"] - ins_g["t0_sec"]) >= -6 * 3600) & (ins_g["hrs_sec"] < ins_g["t0_sec"])]
        .dropna(subset=["valuenum"])
        .sort_values(["hrs_sec", "valuenum"], kind="mergesort")
        .drop_duplicates(subset=["hadm_id"], keep="last")
        .set_index("hadm_id")
        .join(m4_hi_i[["insulin_emar_ss24"]], how="inner")
    )

    ax_c = fig.add_subplot(gs_r[1])
    strata_defs = [
        (">250", ">250 mg/dL", 250.0, 1e9),
        ("181-250", "181–250 mg/dL", 180.0, 250.0),
        ("141-180", "141–180 mg/dL", 140.0, 180.0),
        ("<=140", "≤140 mg/dL", -1e9, 140.0),
    ]
    ins_ref = ins_fb.set_index("base_glu_stratum")
    yi_labels, tot_ng_l, giv_l, ss_l, oth_l = [], [], [], [], []
    for key, nice, lo, hi in strata_defs:
        sub_i = ins_pre[(ins_pre["valuenum"] > lo) & (ins_pre["valuenum"] <= hi) & (ins_pre["rx_act24"] == 1)]
        n_act = len(sub_i)
        n_ng = int((sub_i["admin24"] == 0).sum())
        n_ng_ss = int(((sub_i["admin24"] == 0) & (sub_i["insulin_emar_ss24"] == 1)).sum())
        n_ng_oth = n_ng - n_ng_ss
        assert n_act == int(ins_ref.loc[key, "n_rx_active"]), f"Insulin count mismatch {key}"
        assert round(100.0 * n_ng / n_act, 1) == float(ins_ref.loc[key, "pct_not_given_r1"]), f"Insulin r1 mismatch {key}"
        yi_labels.append(f"{nice}  (n={n_act:,d})")
        tot_ng_l.append(100.0 * n_ng / n_act)
        giv_l.append(100.0 * (n_act - n_ng) / n_act)
        ss_l.append(100.0 * n_ng_ss / n_act)
        oth_l.append(100.0 * n_ng_oth / n_act)

    yi = np.arange(len(strata_defs))
    tot_ng = np.array(tot_ng_l)
    giv_i = np.array(giv_l)
    ss_i = np.array(ss_l)
    oth_i = np.array(oth_l)

    ax_c.barh(yi, giv_i, height=0.60, color=C_BLUE, label="Given")
    ax_c.barh(yi, ss_i, left=giv_i, height=0.60, color=C_AMBER, label="Not given + sliding-scale flag")
    ax_c.barh(yi, oth_i, left=giv_i + ss_i, height=0.60, color=C_ORANGE, label="Not given, no flag")

    for i in range(len(strata_defs)):
        # Single clean right column, uniform color, NO interior segment text (avoids missing labels on narrow bars)
        ax_c.text(101.8, i, f"{tot_ng[i]:.1f}%", ha="left", va="center", fontsize=7.6, fontweight="bold", color=C_ORANGE)
    ax_c.text(105.6, -0.58, "Total not given", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=C_ORANGE)

    ax_c.set_yticks(yi)
    ax_c.set_yticklabels(yi_labels, fontsize=8.0)
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 114)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_xlabel("Active Insulin Admissions (%)")
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.45, -0.25), ncol=3, fontsize=7.9, columnspacing=1.2)
    ax_c.grid(axis="x", linestyle=":", alpha=0.35)
    add_panel_tag(ax_c, "C", x=-0.20, y=1.08)

    save_both(fig, "Fig3_v5_pharmacodynamic_and_feedback")


# =============================================================================
# FIGURE 4: Landmark Distortion (A) + Shapley (B) + 6-Drug Dual-Scale Pipelines (C)
# =============================================================================
def make_fig4() -> None:
    cb = pd.read_csv(TAB / "table_p3b_clockB_primary_distortion.csv")
    ac = pd.read_csv(TAB / "table_p3b_active_comparator_vanc.csv")
    sh = pd.read_csv(TAB / "table_p3b_shapley_bias_decomposition.csv")
    p5o = pd.read_csv(TAB / "table_p3b_5paradigm_outcome_impact.csv")

    fig = plt.figure(figsize=(19.4, 6.0))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.00, 0.94, 1.54], wspace=0.25)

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
    plot_rows.append(("vpt_vs_cefepime", "Vanc+PipTazo vs Vanc+Cefepime → AKI", ac_m4_cef["delta_rd_total_pct"], ac_m4_cef["delta_rd_lo_pct"], ac_m4_cef["delta_rd_hi_pct"]))
    ac_m4_mer = ac[(ac["database"] == "MIMIC-IV") & (ac["comparison"].str.contains(r"Meropenem \(24h, ev_aki_s1"))].iloc[0]
    plot_rows.append(("vpt_vs_meropenem", "Vanc+PipTazo vs Vanc+Meropenem → AKI", ac_m4_mer["delta_rd_total_pct"], ac_m4_mer["delta_rd_lo_pct"], ac_m4_mer["delta_rd_hi_pct"]))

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

    # Panel A: Dual-DB Landmark Distortion Forest
    ax1 = fig.add_subplot(gs[0])
    ax1.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.95)
    for i, (dk, lbl, est, lo, hi) in enumerate(plot_rows):
        if i % 2 == 1:
            ax1.axhspan(i - 0.45, i + 0.45, color=C_BG_ALT, zorder=0)
        ax1.errorbar(est, i - 0.16, xerr=[[max(0, est - lo)], [max(0, hi - est)]],
                     fmt="o", color=C_BLUE, capsize=3.0, markersize=6.0, linewidth=1.6, zorder=4)
        if dk in nw_map:
            ne, nlo, nhi = nw_map[dk]
            ax1.errorbar(ne, i + 0.16, xerr=[[max(0, ne - nlo)], [max(0, nhi - ne)]],
                         fmt="s", color=C_PURPLE, capsize=2.8, markersize=5.2, linewidth=1.45, zorder=3)
    ax1.set_yticks(y)
    ax1.set_yticklabels([r[1] for r in plot_rows], fontsize=8.2)
    ax1.invert_yaxis()
    ax1.set_xlim(-9.3, 6.5)
    ax1.set_xlabel(r"Risk Difference Shift, $\mathrm{RD}_{\mathrm{Admin}} - \mathrm{RD}_{\mathrm{Rx}}$ (pp)")
    ax1.plot([], [], "o", color=C_BLUE, label="MIMIC-IV")
    ax1.plot([], [], "s", color=C_PURPLE, label="NWICU")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=8.0)
    ax1.grid(axis="x", linestyle=":", alpha=0.40)
    add_panel_tag(ax1, "A", x=-0.48, y=1.03)

    # Panel B: Dual-DB 1-to-1 Aligned Shapley FP/FN
    ax2 = fig.add_subplot(gs[1])
    sh_m4 = sh[sh["database"] == "MIMIC-IV"].set_index("drug_key")
    sh_nw = sh[sh["database"] == "NWICU"].set_index("drug_key")
    ax2.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.95)

    def _draw_shapley_bar(yc, fp_v, fn_v, tot_v, is_nw=False):
        bh = 0.28
        alpha = 0.55 if is_nw else 0.92
        hatch = "///" if is_nw else None
        ec = C_PURPLE if is_nw else "none"
        lw = 0.65 if is_nw else 0.0
        if fp_v * fn_v >= 0:
            ax2.barh(yc, fp_v, height=bh, color=C_ORANGE, alpha=alpha, hatch=hatch, edgecolor=ec, linewidth=lw, zorder=3)
            ax2.barh(yc, fn_v, left=fp_v, height=bh, color=C_TEAL, alpha=alpha, hatch=hatch, edgecolor=ec, linewidth=lw, zorder=3)
        else:
            ax2.barh(yc, fp_v, height=bh, color=C_ORANGE, alpha=alpha, hatch=hatch, edgecolor=ec, linewidth=lw, zorder=3)
            ax2.barh(yc, fn_v, height=bh, color=C_TEAL, alpha=alpha, hatch=hatch, edgecolor=ec, linewidth=lw, zorder=3)
        mk = "s" if is_nw else "o"
        ms = 34 if is_nw else 40
        mec = C_PURPLE if is_nw else C_DARK
        ax2.scatter(tot_v, yc, marker=mk, s=ms, facecolor="white", edgecolor=mec, linewidth=1.35, zorder=6)

    for i, (dk, lbl, _, _, _) in enumerate(plot_rows):
        if i % 2 == 1:
            ax2.axhspan(i - 0.45, i + 0.45, color=C_BG_ALT, zorder=0)
        if dk in sh_m4.index:
            rm = sh_m4.loc[dk]
            _draw_shapley_bar(i - 0.16, float(rm["contrib_fp_10_pct"]), float(rm["contrib_fn_01_pct"]), float(rm["delta_rd_tot_pct"]), is_nw=False)
        if dk in sh_nw.index:
            rn = sh_nw.loc[dk]
            _draw_shapley_bar(i + 0.16, float(rn["contrib_fp_10_pct"]), float(rn["contrib_fn_01_pct"]), float(rn["delta_rd_tot_pct"]), is_nw=True)

    ax2.set_yticks(y)
    ax2.set_yticklabels([])
    ax2.invert_yaxis()
    ax2.set_xlim(-5.6, 1.3)
    ax2.set_xlabel("Shapley Bias Contribution (pp)")
    h_fp = mpatches.Patch(facecolor=C_ORANGE, alpha=0.92, label="Rx+ / Admin− (FP)")
    h_fn = mpatches.Patch(facecolor=C_TEAL, alpha=0.92, label="Rx− / Admin+ (FN)")
    h_m4 = mpatches.Patch(facecolor="#B0BEC5", edgecolor=C_DARK, linewidth=0.7, label="Solid: MIMIC-IV")
    h_nw = mpatches.Patch(facecolor="#D8C2E6", edgecolor=C_PURPLE, hatch="///", linewidth=0.7, label="Hatched: NWICU")
    h_tot = plt.Line2D([], [], marker="o", linestyle="", markersize=5.6, markerfacecolor="white", markeredgecolor=C_DARK, markeredgewidth=1.3, label="Net ΔRD")
    ax2.legend(handles=[h_fp, h_fn, h_tot, h_m4, h_nw], loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=7.5, columnspacing=1.0)
    ax2.grid(axis="x", linestyle=":", alpha=0.40)
    add_panel_tag(ax2, "B", x=-0.10, y=1.03)

    # Panel C: 6-Drug Dual-Scale Pipeline Comparison (left zoomed 5 drugs + right separate y-scale Methylpred)
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2], width_ratios=[5.05, 1.20], wspace=0.20)
    ax3_l = fig.add_subplot(gs_c[0])
    ax3_r = fig.add_subplot(gs_c[1])

    p_labels = {
        "P1_rx_new_start": "Rx Only",
        "P2_rx_plus_icu": "Rx + ICU Pump",
        "P3_raw_emar_unclean": "Raw eMAR",
        "P4_clean_emar_only": "Clean eMAR Only",
    }
    p_cols = list(p_labels.keys())
    p_colors = [C_AMBER, C_SKY, C_ORANGE, C_BLUE]
    bw = 0.19

    left_drugs = ["insulin", "warfarin", "potassium_chloride_replacement", "heparin_iv_therapeutic", "magnesium_sulfate_iv"]
    right_drugs = ["methylprednisolone_iv"]

    def _plot_pipe(axp, dlist):
        sub5 = p5o[p5o["drug_key"].isin(dlist) & p5o["paradigm"].isin(p_cols)].copy()
        xp = np.arange(len(dlist))
        axp.axhline(0.0, color=C_DARK, linewidth=0.95)
        for j, (pc, clr) in enumerate(zip(p_cols, p_colors)):
            vals = [float(sub5[(sub5["drug_key"] == dk) & (sub5["paradigm"] == pc)]["bias_rd_vs_rx2mar_pct"].values[0]) for dk in dlist]
            axp.bar(xp + (j - 1.5) * bw, vals, width=bw, color=clr, label=p_labels[pc])
        axp.set_xticks(xp)
        axp.set_xticklabels([DRUG_UNIFORM[d].replace(" (", "\n(") for d in dlist], fontsize=7.35)
        axp.grid(axis="y", linestyle=":", alpha=0.40)

    _plot_pipe(ax3_l, left_drugs)
    _plot_pipe(ax3_r, right_drugs)

    ax3_l.set_ylim(-0.78, 1.20)
    ax3_l.set_ylabel(r"RD Difference vs rx2mar ($\mathrm{RD}_{\mathrm{pipeline}} - \mathrm{RD}_{\mathrm{rx2mar}}$, pp)")
    ax3_l.text(0.50, 1.015, "0 = no difference (opposite sign to A)", transform=ax3_l.transAxes,
               ha="center", va="bottom", fontsize=7.1, color=C_SLATE)

    ax3_r.set_xlim(-0.55, 0.55)
    ax3_r.set_ylim(-0.45, 5.45)
    ax3_r.set_yticks([0, 1, 2, 3, 4, 5])
    ax3_r.text(0.50, 1.015, "Separate y-scale", transform=ax3_r.transAxes,
               ha="center", va="bottom", fontsize=7.0, style="italic", color=C_SLATE)

    ax3_l.legend(loc="upper center", bbox_to_anchor=(0.64, -0.16), ncol=4, fontsize=7.5, columnspacing=1.0, handletextpad=0.45)
    add_panel_tag(ax3_l, "C", x=-0.19, y=1.03)

    save_both(fig, "Fig4_v5_landmark_distortion_and_pipelines")


# =============================================================================
# FIGURE 5: Workflow Mechanisms (A, B) + NWICU Seen/Unseen Rank Validation (C)
# =============================================================================
def _compute_nwicu_seen_unseen_spearman() -> dict[str, list[tuple[str, int, float, float]]]:
    """Recompute exact v2_41 fractional-logit NWICU rank correlations & assert parity on All (N>=50)."""
    df_wf = pd.read_csv(TAB / "table_m1_formulary_drug_workflow_features_708.csv")
    nwv_ref = pd.read_csv(TAB / "table_m1_nwicu_external_workflow_validation.csv")

    cont_cols = [
        "m4_pct_prn_or_sliding_rx", "m4_pct_once_stat_rx", "m4_pct_asdir_rx",
        "m4_pct_ed_pyxis_vs_rx_plus_pyx", "m4_pct_icu_pt_among_rx", "m4_pct_ed_admit_among_rx",
        "m4_pct_floor_bulk_rx", "m4_pct_iv_proc_rx",
        "m4_rx_pct_iv", "m4_rx_pct_sc", "m4_rx_pct_local", "m4_rx_pct_im", "m4_rx_pct_unres",
    ]

    def _pool_dom(s: pd.Series) -> pd.Series:
        return s.fillna("NonSystemic_Supportive_Vaccine").replace({
            "Vaccine_Immunization": "NonSystemic_Supportive_Vaccine",
            "Diagnostic_Contrast_and_Supportive": "NonSystemic_Supportive_Vaccine",
        })

    out: dict[str, list[tuple[str, int, float, float]]] = {}
    rx_present = df_wf["wf_rx_rows"].fillna(0) > 0
    for outcome_col, outcome_label, nw_col, nw_den in [
        ("m4_r1_pct", "r1_Ordered_Not_Given", "nw_r1_pct", "nw_n_adm_rx"),
        ("m4_r2_pct", "r2_Given_Without_Rx", "nw_r2_pct", "nw_n_adm_admin"),
    ]:
        tr = df_wf[(df_wf["m4_min_pat_den"] >= 385) & df_wf[outcome_col].notna() & rx_present].copy()
        dom_tr = pd.get_dummies(_pool_dom(tr["formulary_domain"]), prefix="dom", dtype=float)
        top_dom = dom_tr.sum().idxmax()
        ref_dom = [c for c in sorted(dom_tr.columns) if c != top_dom]
        X_tr = np.column_stack([
            np.ones(len(tr)),
            tr[cont_cols].fillna(0.0).to_numpy(dtype=float) / 100.0,
            dom_tr.reindex(columns=ref_dom, fill_value=0.0).to_numpy(dtype=float),
        ])
        y_tr = np.clip(tr[outcome_col].to_numpy(dtype=float) / 100.0, 0.0, 1.0)
        res = sm.GLM(y_tr, X_tr, family=sm.families.Binomial()).fit(maxiter=100)
        assert res.converged, f"GLM did not converge for {outcome_label}"
        train_toks = set(tr["clean_tok"])

        nw_sub = df_wf[
            df_wf[nw_col].notna() & df_wf[outcome_col].notna()
            & (df_wf[nw_den].fillna(0) >= 50) & rx_present
        ].copy()
        dom_nw = pd.get_dummies(_pool_dom(nw_sub["formulary_domain"]), prefix="dom", dtype=float)
        X_nw = np.column_stack([
            np.ones(len(nw_sub)),
            nw_sub[cont_cols].fillna(0.0).to_numpy(dtype=float) / 100.0,
            dom_nw.reindex(columns=ref_dom, fill_value=0.0).to_numpy(dtype=float),
        ])
        nw_sub["pred_pct"] = 100.0 * np.clip(res.predict(X_nw), 0.0, 1.0)
        nw_sub["in_train"] = nw_sub["clean_tok"].isin(train_toks)

        ref_row = nwv_ref[(nwv_ref["outcome"] == outcome_label) & (nwv_ref["nwicu_cohort"] == "NWICU_Matched_DenGe50")].iloc[0]
        rho_all_m = float(stats.spearmanr(nw_sub["pred_pct"], nw_sub[nw_col]).statistic)
        rho_all_d = float(stats.spearmanr(nw_sub[outcome_col], nw_sub[nw_col]).statistic)
        assert len(nw_sub) == int(ref_row["n_matched_drugs"]), f"NW count mismatch {outcome_label}"
        assert abs(rho_all_m - float(ref_row["mimic_model_spearman_rho"])) < 5e-4, f"NW rho mismatch {outcome_label}"
        assert abs(rho_all_d - float(ref_row["direct_m4_rate_spearman_rho"])) < 5e-4, f"NW direct rho mismatch {outcome_label}"

        slices = []
        for tag, mask in [("All", np.ones(len(nw_sub), dtype=bool)), ("In-train", nw_sub["in_train"].to_numpy()), ("Unseen", ~nw_sub["in_train"].to_numpy())]:
            ss = nw_sub.loc[mask]
            rm = float(stats.spearmanr(ss["pred_pct"], ss[nw_col]).statistic)
            rd = float(stats.spearmanr(ss[outcome_col], ss[nw_col]).statistic)
            slices.append((tag, len(ss), rm, rd))
        out[outcome_label] = slices
    return out


def make_fig5() -> None:
    sh = pd.read_csv(TAB / "table_m1_formulary_shapley_variance_decomposition.csv")
    me = pd.read_csv(TAB / "table_m1_formulary_fraclogit_marginal_effects.csv")
    nw_splits = _compute_nwicu_seen_unseen_spearman()

    fig = plt.figure(figsize=(18.6, 5.55))
    gs = gridspec.GridSpec(1, 3, width_ratios=[0.98, 1.15, 1.18], wspace=0.58)

    # Panel A: 5-Block Exact Shapley R^2
    ax1 = fig.add_subplot(gs[0])
    specs = [
        ("r1_Ordered_Not_Given", "Primary_N270_Unweighted", "$r_1$\n(N = 270)"),
        ("r1_Ordered_Not_Given", "Broad_AllRxPresent_Unweighted", "$r_1$\n(N = 662)"),
        ("r2_Given_Without_Rx", "Primary_N270_Unweighted", "$r_2$\n(N = 270)"),
        ("r2_Given_Without_Rx", "Broad_AllRxPresent_Unweighted", "$r_2$\n(N = 645)"),
    ]
    blocks = [
        ("B1_Order_Conditionality_PRN_STAT", "Order conditionality\n(PRN / sliding / STAT)", C_ORANGE),
        ("B2_CareSetting_RxCohort_EDPyxis", "Care setting & ED Pyxis", C_TEAL),
        ("B3_Supply_FloorStock_IVProc", "Floor stock / IV proc.", C_AMBER),
        ("B4_RxOnly_Route_Profile", "Rx route profile", C_BLUE),
        ("B5_PooledDomain_WHO_ATC_L1", "Domain & WHO ATC L1", C_PURPLE),
    ]
    xs = np.arange(len(specs))
    bot = np.zeros(len(specs))
    for bk, blbl, clr in blocks:
        vals = np.array([
            float(sh[(sh["outcome"] == ok) & (sh["cohort"] == ck) & (sh["block"] == bk)]["shapley_r2"].values[0])
            for ok, ck, _ in specs
        ])
        ax1.bar(xs, vals, bottom=bot, width=0.58, color=clr, label=blbl, edgecolor="white", linewidth=0.6)
        bot += vals

    ax1.set_xticks(xs)
    ax1.set_xticklabels([s[2] for s in specs], fontsize=8.0)
    ax1.set_ylim(0, 0.84)
    ax1.set_ylabel("Shapley Contribution to Explained Variance (R²)")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=7.4, columnspacing=0.9)
    ax1.grid(axis="y", linestyle=":", alpha=0.40)
    add_panel_tag(ax1, "A", x=-0.17, y=1.03)

    # Panel B: Fractional-Logit AMEs (accurate `up to +10 pp` labels!)
    ax2 = fig.add_subplot(gs[1])
    pred_specs = [
        ("pct_ed_pyxis_vs_rx_plus_pyx", "ED Pyxis share (up to +10 pp)"),
        ("pct_prn_or_sliding_rx", "PRN / sliding-scale (up to +10 pp)"),
        ("rx_pct_im", "IM vs enteral route (up to +10 pp)"),
        ("pct_once_stat_rx", "ONCE / STAT order (up to +10 pp)"),
        ("rx_pct_iv", "IV vs enteral route (up to +10 pp)"),
        ("pct_floor_bulk_rx", "Floor / bulk stock (up to +10 pp)"),
        ("pct_iv_proc_rx", "IV / procedure Rx (up to +10 pp)"),
        ("pct_icu_pt_among_rx", "ICU patient share (up to +10 pp)"),
        ("rx_pct_sc", "SC vs enteral route (up to +10 pp)"),
    ]
    sub_m = me[me["cohort"] == "Primary_N270_Unweighted"].copy()
    yp = np.arange(len(pred_specs))
    ax2.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.9)
    for i, (pk, _) in enumerate(pred_specs):
        if i % 2 == 1:
            ax2.axhspan(i - 0.45, i + 0.45, color=C_BG_ALT, zorder=0)
        for ok, dy, clr, mk in [
            ("r1_Ordered_Not_Given", -0.16, C_ORANGE, "s"),
            ("r2_Given_Without_Rx", +0.16, C_TEAL, "D"),
        ]:
            rr = sub_m[(sub_m["outcome"] == ok) & (sub_m["predictor"] == pk)].iloc[0]
            ame = float(rr["ame_pp"])
            sig = float(rr["cluster_p"]) < 0.05
            ax2.plot([0, ame], [i + dy, i + dy], color=clr, linewidth=1.8 if sig else 1.1, alpha=0.9 if sig else 0.45, zorder=2)
            ax2.scatter(ame, i + dy, marker=mk, s=56 if sig else 44,
                        facecolor=clr if sig else "white", edgecolor=clr, linewidth=1.3, zorder=4)
    ax2.set_yticks(yp)
    ax2.set_yticklabels([p[1] for p in pred_specs], fontsize=7.9)
    ax2.invert_yaxis()
    ax2.set_xlim(-5.5, 8.2)
    ax2.set_xlabel("Average Marginal Effect (pp)")
    hs = [
        plt.Line2D([], [], marker="s", linestyle="", markersize=6.0, markerfacecolor=C_ORANGE, markeredgecolor=C_ORANGE, label=r"$r_1$ (Ordered Not Given)"),
        plt.Line2D([], [], marker="D", linestyle="", markersize=5.8, markerfacecolor=C_TEAL, markeredgecolor=C_TEAL, label=r"$r_2$ (Given Without Rx)"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.6, markerfacecolor=C_SLATE, markeredgecolor=C_SLATE, label=r"Filled: $P$ < 0.05"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.6, markerfacecolor="white", markeredgecolor=C_SLATE, markeredgewidth=1.2, label=r"Open: $P$ ≥ 0.05"),
    ]
    ax2.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=7.5, columnspacing=1.0)
    ax2.grid(axis="x", linestyle=":", alpha=0.40)
    add_panel_tag(ax2, "B", x=-0.62, y=1.03)

    # Panel C: NWICU External Cross-Vendor Rank Validation — All / In-train / Strictly Unseen (N>=50)
    ax3 = fig.add_subplot(gs[2])
    r1_sl = nw_splits["r1_Ordered_Not_Given"]
    r2_sl = nw_splits["r2_Given_Without_Rx"]
    x_pos = np.array([0.0, 1.0, 2.0, 3.35, 4.35, 5.35])
    all_sl = r1_sl + r2_sl
    bw = 0.36
    for i, (tag, nd, rm, rd) in enumerate(all_sl):
        ax3.bar(x_pos[i] - bw / 2, rm, width=bw, color=C_PURPLE, label="Workflow regression (Ŷ)" if i == 0 else None)
        ax3.bar(x_pos[i] + bw / 2, rd, width=bw, color=C_BLUE, alpha=0.86, label="Direct MIMIC rate" if i == 0 else None)

    ax3.axvline(2.675, color="#CBD2D9", linestyle="--", linewidth=0.95)
    ax3.text(1.0, 0.83, r"$r_1$ (Ordered Not Given)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=C_DARK)
    ax3.text(4.35, 0.83, r"$r_2$ (Given Without Rx)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=C_DARK)
    ax3.set_xticks(x_pos)
    ax3.set_xticklabels([f"{tag}\n(n={nd})" for tag, nd, _, _ in all_sl], fontsize=7.5)
    ax3.set_ylim(0, 0.90)
    ax3.set_ylabel("External Rank Correlation in NWICU (Spearman ρ)")
    ax3.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=7.6, columnspacing=1.1)
    ax3.grid(axis="y", linestyle=":", alpha=0.40)
    add_panel_tag(ax3, "C", x=-0.16, y=1.03)

    save_both(fig, "Fig5_v5_workflow_mechanisms_and_nwicu")


# =============================================================================
# FIGURE 6: Redesign G-1 — Paired pp Forest (A) + Forensic eMAR Era-Gap Bars (B)
# =============================================================================
def make_fig6() -> None:
    """All 11/11 evaluated published studies in a clean 2x3 native-scale layout (A-F).

    Row 1 (A-C): 4/4 structural/operational endpoints (Ross, Bolton, Lange, Otabor).
    Row 2 (D-E): 5/5 regression/causal endpoints (D: Doutreligne, Wang; E: Jiang, Chen, She).
    Row 2 (F):   2/2 forensic eMAR era-gap audits (Jagesar, Sacha).
    Each study appears once on its native metric without mixing incompatible units.
    """
    m2 = pd.read_csv(REP / "table_m2_p5_propagation_and_absorption_diagnostics_v24.csv")
    m3 = pd.read_csv(REP / "table_m3_p5_exact_meq_and_authoritative_benchmarks_v24.csv")
    r7 = pd.read_csv(REP / "R7_PMC12777454_paired_bootstrap.csv")
    r9b = pd.read_csv(REP / "R9_PMC13445343_paired_bootstrap.csv")
    n31 = pd.read_csv(REP / "NR3_PMC12925864_4level_forensic_audit.csv").set_index("stratum")
    n33 = pd.read_csv(REP / "NR3_3_PMC12377302_era_and_blacklist_audit.csv").set_index("stratum")

    fig = plt.figure(figsize=(14.6, 6.85))
    gs = gridspec.GridSpec(
        2, 3,
        height_ratios=[0.74, 1.32],
        width_ratios=[1.14, 1.06, 1.02],
        hspace=0.58,
        wspace=0.62,
    )

    def _plot_orange_strip(ax, items, xlim, xlabel, tag, title_txt):
        ax.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.9, zorder=1)
        for i, (lbl, est, lo, hi) in enumerate(items):
            if i % 2 == 1:
                ax.axhspan(i - 0.42, i + 0.42, color=C_BG_ALT, zorder=0)
            ax.errorbar(
                est, i, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
                fmt="s", color=C_ORANGE, capsize=3.0, markersize=6.2, linewidth=1.65, zorder=4,
            )
        ax.set_yticks(np.arange(len(items)))
        ax.set_yticklabels([x[0] for x in items], fontsize=7.9)
        ax.set_ylim(-0.58, len(items) - 0.42)
        ax.invert_yaxis()
        ax.set_xlim(*xlim)
        ax.set_xlabel(xlabel, fontsize=8.3)
        ax.set_title(title_txt, fontsize=8.2, color=C_SLATE, pad=6, loc="left", fontweight="bold")
        ax.grid(axis="x", linestyle=":", alpha=0.35)
        add_panel_tag(ax, tag, x=-0.38, y=1.12)

    # --- Panel A: Ross (2026) & Bolton (2024) — pp ---
    r2_w = m2[m2["study_id"] == "R2 (Worklist)"].iloc[0]
    r11_t = m2[m2["study_id"] == "R11 (TPR@FPR10, MLP)"].iloc[0]
    _plot_orange_strip(
        fig.add_subplot(gs[0, 0]),
        [
            ("Ross (2026)\nTop-10% yield", float(r2_w["adj_or_primary_drift"]), float(r2_w["ci_lo"]), float(r2_w["ci_hi"])),
            ("Bolton (2024)\nTPR at ~10% FPR target", float(r11_t["adj_or_primary_drift"]), float(r11_t["ci_lo"]), float(r11_t["ci_hi"])),
        ],
        xlim=(-7.2, 1.0),
        xlabel="Paired Shift (pp)",
        tag="A",
        title_txt="Structural: yield & sensitivity (2 studies)",
    )

    # --- Panel B: Lange (2026) — ΔMAP@3 ---
    r7_pool = r7[r7["contrast"] == "AuthorMAP3_A_on_C_minus_A_internal"].iloc[0]
    r7_inpt = r7[r7["contrast"] == "StrictInpatient_AuthorMAP3_A_on_C_minus_A_internal"].iloc[0]
    _plot_orange_strip(
        fig.add_subplot(gs[0, 1]),
        [
            ("Lange (2026)†\nPooled (n=1,089)", float(r7_pool["estimate"]), float(r7_pool["ci_lo"]), float(r7_pool["ci_hi"])),
            ("Lange (2026)†\nStrict inpt. (n=235)", float(r7_inpt["estimate"]), float(r7_inpt["ci_lo"]), float(r7_inpt["ci_hi"])),
        ],
        xlim=(-0.29, 0.04),
        xlabel="Δ MAP@3",
        tag="B",
        title_txt="Structural: ranking accuracy (1 study)",
    )

    # --- Panel C: Otabor (2026) — ΔDE24 (mL/mg) ---
    r9_hi = r9b[(r9b["population"] == "High_eMAR_Strict_ge2017") & (r9b["endpoint_scope"] == "Strict_Common_CalcDE24")]
    r9_ca = r9_hi[r9_hi["contrast"] == "Delta_MedDE24_C_minus_A_ml_per_mg"].iloc[0]
    r9_cb = r9_hi[r9_hi["contrast"] == "Delta_MedDE24_C_minus_B_ml_per_mg"].iloc[0]
    _plot_orange_strip(
        fig.add_subplot(gs[0, 2]),
        [
            ("Otabor (2026)\nReconc. vs pump", float(r9_ca["estimate"]), float(r9_ca["ci_lo"]), float(r9_ca["ci_hi"])),
            ("Otabor (2026)\nReconc. vs eMAR", float(r9_cb["estimate"]), float(r9_cb["ci_lo"]), float(r9_cb["ci_hi"])),
        ],
        xlim=(-9.8, 1.2),
        xlabel="Δ DE24 (mL/mg)",
        tag="C",
        title_txt="Structural: diuretic efficiency (1 study)",
    )

    # --- Panel D: Regression / Causal — Risk Difference (Doutreligne, Wang; n=2) ---
    ax_d = fig.add_subplot(gs[1, 0])
    rd_items = [
        ("R4 (B-A eMAR-only)", "Doutreligne (2025)\neMAR vs pump", False),
        ("R4 (C-A rx2mar)", "Doutreligne (2025)\nrx2mar vs pump", False),
        ("NR3-2 (M4 C-D Union)", "Wang (2026)†\nM4 vs Rx-only", False),
        ("NR3-2 (M4 C-A Author)", "Wang (2026)†\nM4 vs author", False),
        ("NR3-2 (NWICU Hosp C-A)", "Wang (2026)†\nNWICU hosp. proxy", True),
    ]
    ax_d.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.9, zorder=1)
    for i, (key, lbl, is_nw) in enumerate(rd_items):
        r = m2[m2["study_id"] == key].iloc[0]
        if i % 2 == 1:
            ax_d.axhspan(i - 0.45, i + 0.45, color=C_BG_ALT, zorder=0)
        cr = float(r["crude_drift"]) if pd.notna(r["crude_drift"]) else np.nan
        adj, lo, hi = float(r["adj_or_primary_drift"]), float(r["ci_lo"]), float(r["ci_hi"])
        if pd.notna(cr):
            ax_d.scatter(cr, i, marker="o", s=46, facecolor="white", edgecolor=C_SLATE, linewidth=1.25, zorder=3)
            ax_d.plot([cr, adj], [i, i], color=C_GRAY, linewidth=1.15, linestyle=":", zorder=2)
        ax_d.errorbar(
            adj, i, xerr=[[max(0.0, adj - lo)], [max(0.0, hi - adj)]],
            fmt="s" if is_nw else "o", color=C_PURPLE if is_nw else C_BLUE,
            capsize=2.6, markersize=5.6 if is_nw else 5.8, linewidth=1.55, zorder=4,
        )
    ax_d.set_yticks(np.arange(len(rd_items)))
    ax_d.set_yticklabels([x[1] for x in rd_items], fontsize=7.6)
    ax_d.set_ylim(-0.55, len(rd_items) - 0.45)
    ax_d.invert_yaxis()
    ax_d.set_xlim(-3.7, 2.2)
    ax_d.set_xlabel("Paired RD Shift (pp)", fontsize=8.3)
    ax_d.set_title("Regression: risk difference (2 studies)", fontsize=8.2, color=C_SLATE, pad=6, loc="left", fontweight="bold")
    ax_d.grid(axis="x", linestyle=":", alpha=0.35)
    hd = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.0, markerfacecolor="white", markeredgecolor=C_SLATE, markeredgewidth=1.15, label="Crude"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.4, markerfacecolor=C_BLUE, markeredgecolor=C_BLUE, label="Adj. MIMIC-IV"),
        plt.Line2D([], [], marker="s", linestyle="", markersize=5.2, markerfacecolor=C_PURPLE, markeredgecolor=C_PURPLE, label="Adj. NWICU"),
    ]
    ax_d.legend(handles=hd, loc="lower left", fontsize=6.6, frameon=True, facecolor="white", edgecolor="#E2E8F0", handletextpad=0.4)
    add_panel_tag(ax_d, "D", x=-0.38, y=1.07)

    # --- Panel E: Regression / Causal — Ratio Scale (Jiang, Chen, She; n=3) ---
    ax_e = fig.add_subplot(gs[1, 1])
    hr_items = [
        ("R5", "Jiang (2024)\nSepsis P2Y12"),
        ("R10 (Common BaseECG)", "Chen (2026)\nCommon ECG"),
        ("R10 (Union Base+Fu ECG)", "Chen (2026)\nBase + FU ECG"),
        ("R6", "She (2026)\nHF albumin <3.0"),
    ]
    ax_e.axvspan(-np.log(1.25), np.log(1.25), color="#EEF2F6", alpha=0.9, zorder=0, label="×1.25 (±0.223)")
    ax_e.axvspan(-np.log(1.10), np.log(1.10), color="#D9E8F5", alpha=0.9, zorder=1, label="×1.10 (±0.095)")
    ax_e.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.9, zorder=2)
    r10_boot = pd.read_csv(REP / "R10_PMC13547183_paired_subject_bootstrap.csv")
    r10_hi = r10_boot[(r10_boot["population"] == "High_eMAR_Strict_ge2017") & (r10_boot["metric"] == "cox_log_hr") & (r10_boot["arm_or_contrast"] == "C-A")]
    r10_map = {
        "R10 (Common BaseECG)": r10_hi[r10_hi["boot_scope"] == "Strict_Common_BaseECG"].iloc[0],
        "R10 (Union Base+Fu ECG)": r10_hi[r10_hi["boot_scope"] == "Union_BaseAndFuECG"].iloc[0],
    }
    for i, (key, lbl) in enumerate(hr_items):
        if key in r10_map:
            r = r10_map[key]
            est, lo, hi = float(r["estimate"]), float(r["ci_lo"]), float(r["ci_hi"])
        else:
            r = m3[m3["study_id"] == key].iloc[0]
            est, lo, hi = float(r["est"]), float(r["ci_lo"]), float(r["ci_hi"])
        ax_e.errorbar(
            est, i, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
            fmt="o", color=C_BLUE, capsize=2.8, markersize=5.8, linewidth=1.55, zorder=4,
        )
    ax_e.set_yticks(np.arange(len(hr_items)))
    ax_e.set_yticklabels([x[1] for x in hr_items], fontsize=7.7)
    ax_e.set_ylim(-0.55, len(hr_items) - 0.45)
    ax_e.invert_yaxis()
    ax_e.set_xlim(-0.68, 0.98)
    ax_e.set_xlabel("Paired Δ log-HR (95% CI)", fontsize=8.3)
    ax_e.set_title("Regression: hazard ratio (3 studies)", fontsize=8.2, color=C_SLATE, pad=6, loc="left", fontweight="bold")
    ax_e.grid(axis="x", linestyle=":", alpha=0.35)
    ax_e.legend(loc="upper right", fontsize=6.9, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    add_panel_tag(ax_e, "E", x=-0.38, y=1.07)

    # --- Panel F: Forensic eMAR Era-Gap Audits (Jagesar, Sacha; n=2) ---
    ax_f = fig.add_subplot(gs[1, 2])
    v_ung = [
        float(n31.loc["v2.2_approx_hi_le2019", "nonascertainment_share_of_rx_pct"]),
        float(n33.loc["v2.2_approx_hi_le2019", "hc_nonascertainment_pct"]),
        float(n33.loc["v2.2_approx_hi_le2019", "abx_nonascertainment_pct"]),
    ]
    v_grd = [
        float(n31.loc["High_eMAR_Strict_ge2017", "nonascertainment_share_of_rx_pct"]),
        float(n33.loc["High_eMAR_Strict_ge2017", "hc_nonascertainment_pct"]),
        float(n33.loc["High_eMAR_Strict_ge2017", "abx_nonascertainment_pct"]),
    ]
    cats = ["Jagesar (2026)\nSteroids", "Sacha (2025)\nHydrocort.", "Sacha (2025)\nAntibiotics"]
    xg = np.arange(len(cats))
    bw = 0.35
    ax_f.bar(xg - bw / 2, v_ung, width=bw, color=C_ORANGE, label="Unguarded v2.2-era (≤2019)")
    ax_f.bar(xg + bw / 2, v_grd, width=bw, color=C_BLUE, label="Era-guarded (≥2017)")
    ax_f.set_xticks(xg)
    ax_f.set_xticklabels(cats, fontsize=7.6)
    ax_f.set_ylim(0, 86)
    ax_f.set_ylabel("Reference-Positive Stays Missed (%)", fontsize=8.1)
    ax_f.set_title("Forensic eMAR era-gap (2 studies)", fontsize=8.2, color=C_SLATE, pad=6, loc="left", fontweight="bold")
    ax_f.legend(loc="upper right", fontsize=6.9, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    ax_f.grid(axis="y", linestyle=":", alpha=0.35)
    add_panel_tag(ax_f, "F", x=-0.30, y=1.07)

    save_both(fig, "Fig6_v5_published_study_reanalysis")


# =============================================================================
# FIGURE S1: PRISMA-ScR Flowchart
# =============================================================================
def make_fig_s1_prisma() -> None:
    fig, ax = plt.subplots(figsize=(12.2, 9.1))
    ax.set_xlim(0, 100); ax.set_ylim(0, 86); ax.axis("off")

    for sy, sh, sl, fc, ec in [
        (73.0, 11.0, "Identification", "#EBF5FB", C_BLUE),
        (37.5, 33.5, "Screening &\nFull Text", "#F0F4F8", C_SLATE),
        (16.0, 19.5, "Code &\nData Audit", "#FEF9E7", C_AMBER),
        (2.0, 11.8, "Included", "#E8F8F5", C_TEAL),
    ]:
        _rbox(ax, 1.0, sy, 5.2, sh, fc, ec, lw=1.2, rad=0.6)
        ax.text(3.6, sy + sh / 2, sl, rotation=90, ha="center", va="center", fontsize=7.6, fontweight="bold", color=C_DARK)

    _rbox(ax, 9.0, 73.5, 42.0, 10.0, "#F0F6FA", C_BLUE, lw=1.3, rad=0.8)
    ax.text(30.0, 80.4, "Unique PMC full-text records identified (n = 1,142)", ha="center", va="center", fontsize=8.8, fontweight="bold", color=C_DARK)
    ax.text(30.0, 76.5, "Exhaustive zero-drug-filter full-text PMC query\nMIMIC-IV / NWICU identifiers + 10 search terms (7 code platforms)", ha="center", va="center", fontsize=7.2, color=C_SLATE, linespacing=1.3)

    _rbox(ax, 57.5, 73.5, 40.5, 10.0, "#F8FAFC", C_GRAY, lw=1.0, rad=0.8)
    ax.text(77.75, 80.4, "Negative-control & sensitivity checks", ha="center", va="center", fontsize=8.2, fontweight="bold", color=C_DARK)
    ax.text(77.75, 76.5, "• PMC 'code availability' w/o host: 0 / 174 missed\n• Non-PMC PubMed: 940 → 933 uniq. → 155 elig. (146 FT, 0/11 reconciled)", ha="center", va="center", fontsize=6.35, color=C_SLATE, linespacing=1.32)
    _arrow(ax, 57.5, 78.5, 51.0, 78.5, C_GRAY, lw=1.1, ls="--", ms=9)

    _rbox(ax, 9.0, 62.5, 42.0, 7.2, "white", C_SLATE, lw=1.2, rad=0.7)
    ax.text(30.0, 66.1, "Stage 1 algorithmic prescreen (n = 1,142)", ha="center", va="center", fontsize=8.6, fontweight="bold", color=C_DARK)
    _arrow(ax, 30.0, 73.5, 30.0, 69.7, C_DARK, lw=1.35)

    _rbox(ax, 57.5, 61.0, 40.5, 10.2, "#FFF5F5", C_ORANGE, lw=1.1, rad=0.7)
    ax.text(59.3, 68.8, "Excluded at Stage 1 (n = 563)", ha="left", va="center", fontsize=8.2, fontweight="bold", color=C_ORANGE)
    ax.text(59.3, 64.5, "• Incidental / non-drug mention (n = 352)\n• No medication exposure terms (n = 164)\n• Review, editorial, or protocol (n = 47)", ha="left", va="center", fontsize=7.3, color=C_DARK, linespacing=1.32)
    _arrow(ax, 51.0, 66.1, 57.5, 66.1, C_ORANGE, lw=1.25)

    _rbox(ax, 9.0, 50.3, 42.0, 7.4, "white", C_SLATE, lw=1.2, rad=0.7)
    ax.text(30.0, 55.0, "Stage 2 title & abstract screen (n = 579)", ha="center", va="center", fontsize=8.6, fontweight="bold", color=C_DARK)
    ax.text(30.0, 52.2, "LLM-assisted title & abstract eligibility screening", ha="center", va="center", fontsize=6.9, color=C_SLATE)
    _arrow(ax, 30.0, 62.5, 30.0, 57.7, C_DARK, lw=1.35)

    _rbox(ax, 57.5, 49.0, 40.5, 10.2, "#FFF5F5", C_ORANGE, lw=1.1, rad=0.7)
    ax.text(59.3, 56.8, "Excluded at Stage 2 title/abstract (n = 490)", ha="left", va="center", fontsize=8.2, fontweight="bold", color=C_ORANGE)
    ax.text(59.3, 52.5, "• Not primary inpatient medication study (n = 361)\n• Wrong database / not MIMIC-IV or NWICU (n = 89)\n• Non-original research (n = 40)", ha="left", va="center", fontsize=7.3, color=C_DARK, linespacing=1.32)
    _arrow(ax, 51.0, 54.0, 57.5, 54.0, C_ORANGE, lw=1.25)

    _rbox(ax, 9.0, 38.2, 42.0, 7.4, "white", C_SLATE, lw=1.2, rad=0.7)
    ax.text(30.0, 42.9, "Full-text & code eligibility assessed (n = 89)", ha="center", va="center", fontsize=8.6, fontweight="bold", color=C_DARK)
    ax.text(30.0, 40.1, "Manual full-text & repository adjudication", ha="center", va="center", fontsize=6.9, color=C_SLATE)
    _arrow(ax, 30.0, 50.3, 30.0, 45.6, C_DARK, lw=1.35)

    _rbox(ax, 57.5, 37.8, 40.5, 8.2, "#FFF5F5", C_ORANGE, lw=1.1, rad=0.7)
    ax.text(59.3, 43.8, "Excluded upon full-text review (n = 4)", ha="left", va="center", fontsize=8.2, fontweight="bold", color=C_ORANGE)
    ax.text(59.3, 40.3, "• Wrong database / non-MIMIC-IV or NWICU (n = 2)\n• Explicit pre-v1.0 MIMIC-IV v0.4 cohort (n = 2)", ha="left", va="center", fontsize=7.3, color=C_DARK, linespacing=1.35)
    _arrow(ax, 51.0, 41.9, 57.5, 41.9, C_ORANGE, lw=1.25)

    _rbox(ax, 9.0, 21.6, 42.0, 10.6, "#FEF9E7", C_AMBER, lw=1.35, rad=0.8)
    ax.text(30.0, 28.9, "Eligible MIMIC-IV (v1.0–v3.1) / NWICU\ninpatient medication reports (n = 85)", ha="center", va="center", fontsize=8.6, fontweight="bold", color=C_DARK, linespacing=1.22)
    ax.text(30.0, 24.0, "22 live EHR SQL (3 cleaned eMAR · 19 no prior eMAR)\n3 dead/404 · 12 incomplete · 1 dup. · 47 no repo", ha="center", va="center", fontsize=6.65, color=C_SLATE, linespacing=1.32)
    _arrow(ax, 30.0, 38.2, 30.0, 32.2, C_DARK, lw=1.35)

    _rbox(ax, 57.5, 16.4, 40.5, 17.5, "#FFF9F0", C_AMBER, lw=1.15, rad=0.8)
    ax.text(59.3, 31.6, "Not executable / excluded after audit (n = 74)", ha="left", va="center", fontsize=8.2, fontweight="bold", color=C_DARK)
    ax.text(59.3, 23.6, "• No author code repo / infra-only (n = 47)\n• Incomplete / no full usable EHR SQL (n = 12)\n• Broken or private author repository, HTTP 404 (n = 3)\n• Preprint duplicate of PMC12075795 (n = 1)\n• Live EHR-SQL repo, excluded post-static audit (n = 11):\n    – Unavailable external cohort / pure-ICU scope (n = 7)\n    – Incomplete / schema-mismatched pipeline (n = 4)", ha="left", va="center", fontsize=7.15, color=C_DARK, linespacing=1.35)
    _arrow(ax, 51.0, 26.5, 57.5, 26.5, C_AMBER, lw=1.25)

    _rbox(ax, 9.0, 2.2, 89.0, 11.2, "#E8F8F5", C_TEAL, lw=1.45, rad=0.9)
    ax.text(53.5, 10.6, "Included in Quantitative Evaluation (n = 11 studies)", ha="center", va="center", fontsize=9.2, fontweight="bold", color=C_DARK)
    _rbox(ax, 12.0, 3.7, 39.5, 5.1, "white", C_BLUE, lw=1.1, rad=0.55)
    ax.text(31.75, 6.25, "Downstream 3-Arm Reanalyses (n = 9)\n8 order/pump-based studies + 1 eMAR dual-DB study", ha="center", va="center", fontsize=7.35, color=C_DARK, linespacing=1.32)
    _rbox(ax, 55.5, 3.7, 39.5, 5.1, "white", C_TEAL, lw=1.1, rad=0.55)
    ax.text(75.25, 6.25, "Forensic eMAR-Only Audits (n = 2)\nJagesar (2026) steroids & Sacha (2025) septic shock", ha="center", va="center", fontsize=7.35, color=C_DARK, linespacing=1.32)
    _arrow(ax, 30.0, 21.6, 30.0, 13.4, C_TEAL, lw=1.45)

    save_both(fig, "FigS1_v5_prisma_scr_flow")


# =============================================================================
# FIGURE S2: NWICU Confirmed Forensics (v5 clean)
# =============================================================================
def make_fig_s2_nwicu() -> None:
    ft = pd.read_csv(TAB / "table_s_nwicu_confirmed_forensics.csv")
    bio = pd.read_csv(TAB / "table_s_nwicu_confirmed_bio_attenuation.csv")

    fig = plt.figure(figsize=(14.4, 5.1))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.26)

    ax1 = fig.add_subplot(gs[0])
    x = np.arange(len(ft))
    bw = 0.20
    pm_pct = 100.0 * ft["post_expired_disch_rows"] / ft["total_rows"]
    stop_v = ft["after_stop_pct"]

    for off, vals, clr, lbl in [
        (-1.5 * bw, ft["exact_hour_pct"], C_BLUE, "Exact :00:00 timestamp"),
        (-0.5 * bw, ft["after_disch_pct"], C_ORANGE, "After hospital discharge"),
        (+0.5 * bw, stop_v, C_AMBER, "After order stop time"),
        (+1.5 * bw, pm_pct, C_RED, "After expired discharge"),
    ]:
        bars_h = ax1.bar(x + off, vals.fillna(0.0), width=bw, color=clr, label=lbl)
        for i, v in enumerate(vals):
            if pd.isna(v):
                bars_h[i].set_visible(False)
                ax1.text(i + off, 1.8, "N/A", ha="center", va="bottom", fontsize=5.9, color=C_SLATE, style="italic")

    xlabels = [
        f"NWICU Applied\n(Primary Reference)\n({ft.loc[0,'total_rows']/1e6:.2f}M)",
        f"NWICU Confirmed\n(Suspected Scheduled)\n({ft.loc[1,'total_rows']/1e6:.2f}M)",
        f"NWICU Not Given\n(Withheld / Refused)\n({ft.loc[2,'total_rows']/1e6:.2f}M)",
        f"MIMIC-IV Given\n(Primary Reference)\n({ft.loc[3,'total_rows']/1e6:.2f}M)",
    ]
    ax1.set_xticks(x)
    ax1.set_xticklabels(xlabels, fontsize=7.9)
    ax1.set_ylim(0, 96)
    ax1.set_ylabel("Share of eMAR Records (%)")
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0")
    ax1.grid(axis="y", linestyle=":", alpha=0.40)
    add_panel_tag(ax1, "A", x=-0.11, y=1.03)

    ax2 = fig.add_subplot(gs[1])
    probes = list(bio["probe"].unique())
    xb = np.arange(len(probes))
    bw2 = 0.25
    for j, (grp, lbl, clr) in enumerate([
        ("Applied", "Applied", C_BLUE),
        ("Confirmed Only", "Confirmed only", C_AMBER),
        ("Rx Only (Not Given)", "Rx only (not given)", C_ORANGE),
    ]):
        sub_g = bio[bio["group"] == grp].set_index("probe").reindex(probes)
        ax2.bar(
            xb + (j - 1) * bw2, sub_g["mean_delta"], width=bw2,
            yerr=sub_g["se_delta"], capsize=3.0, color=clr, label=lbl,
            error_kw=dict(ecolor=C_DARK, lw=1.0),
        )
    ax2.axhline(0.0, color=C_DARK, linewidth=0.8)
    ax2.set_xticks(xb)
    ax2.set_xticklabels(probes, fontsize=7.9)
    ax2.set_ylabel("Mean 6–36 h Max ΔLab vs Baseline (±1 SE)")
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0")
    ax2.grid(axis="y", linestyle=":", alpha=0.40)
    add_panel_tag(ax2, "B", x=-0.13, y=1.03)

    save_both(fig, "FigS2_v5_nwicu_confirmed_forensics")


# =============================================================================
# FIGURE S3: QBA Benchmark (A) & Tipping-Point Grid (B) [icu_before_6h]
# =============================================================================
def make_fig_s3_qba() -> None:
    qba = pd.read_csv(TAB / "table_p4_temporal_masked_qba_benchmark.csv")
    tp = pd.read_csv(TAB / "table_p4_transport_tipping_point_grid.csv")

    fig = plt.figure(figsize=(14.6, 5.15))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.12], wspace=0.27)

    ax1 = fig.add_subplot(gs[0])
    pairs = list(qba["pair"].unique())
    short_p = {
        "Insulin -> Hypoglycemia <70": "Insulin (SC/IV)\n(<70 mg/dL)",
        "KCl Replacement -> Hyperkalemia >=5.5": "KCl (PO/IV)\n(≥5.5 mEq/L)",
        "IV MgSO4 -> Hypermagnesemia >=2.6 (excl OBS)": "MgSO4 (IV)\n(≥2.6 mg/dL)",
        "IV Methylpred -> Hyperglycemia >=200": "Methylpred. (IV)\n(≥200 mg/dL)",
        "Warfarin -> INR >=4.0 (24-120h)": "Warfarin (PO/NG)\n(INR ≥4.0)",
    }
    methods = [
        ("1_Naive_Rx", "Naive Rx", C_GRAY),
        ("2_Marginal_Fox_QBA", "Marginal QBA", C_AMBER),
        ("3_Cond_PV_NoOutcome_Y", "Conditional PV (no Y)", C_SKY),
        ("4_Cond_PV_Full_WithY", "Conditional PV (with Y)", C_BLUE),
        ("5_SeSp_Reparameterized", "Se/Sp reparameterized", C_TEAL),
    ]
    x = np.arange(len(pairs))
    bw = 0.16
    max_e = 0.0
    for j, (mkey, mlbl, clr) in enumerate(methods):
        vals = [float(qba[(qba["pair"] == p) & (qba["method"] == mkey)]["abs_err_rd_pct"].values[0]) for p in pairs]
        max_e = max(max_e, float(np.nanmax(vals)))
        ax1.bar(x + (j - 2) * bw, vals, width=bw, color=clr, label=mlbl)
    ax1.set_xticks(x)
    ax1.set_xticklabels([short_p.get(p, p) for p in pairs], fontsize=7.9)
    ax1.set_ylim(0, max(6.1, max_e + 0.85))
    ax1.set_ylabel(r"$|\mathrm{RD}_{\mathrm{est}} - \mathrm{RD}_{\mathrm{true}}|$ (pp)")
    ax1.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0")
    ax1.grid(axis="y", linestyle=":", alpha=0.40)
    add_panel_tag(ax1, "A", x=-0.13, y=1.03)

    ax2 = fig.add_subplot(gs[1])
    tp_ins_eicu = tp[(tp["target_db"] == "eICU_151hosp_ge80pct") & (tp["pair"].str.contains("Insulin"))]
    tp_ins_old = tp[(tp["target_db"] == "MIMIC_low_emar_le2013") & (tp["pair"].str.contains("Insulin"))]
    ax2.axhline(1.0, color=C_DARK, linestyle="--", alpha=0.55, linewidth=1.0, zorder=1)
    ax2.text(3.95, 0.82, "aOR = 1.0", ha="right", va="top", fontsize=6.9, color=C_SLATE, style="italic")

    for sub_tp, mode, lbl, clr, ls in [
        (tp_ins_eicu, "uniform_ppv_shift", "eICU (uniform PPV)", C_BLUE, "-"),
        (tp_ins_eicu, "differential_y_shift", "eICU (differential Y)", C_ORANGE, "--"),
        (tp_ins_old, "uniform_ppv_shift", "MIMIC ≤2013 (uniform PPV)", C_TEAL, "-"),
        (tp_ins_old, "differential_y_shift", "MIMIC ≤2013 (differential Y)", C_PURPLE, "--"),
    ]:
        s = sub_tp[sub_tp["shift_mode"] == mode].sort_values("odds_multiplier")
        if len(s):
            ax2.plot(s["odds_multiplier"], s["aor_qba_median"], marker="o", linestyle=ls, color=clr, linewidth=2.0, markersize=4.8, label=lbl)
            if mode == "uniform_ppv_shift" and "eICU" in lbl:
                ax2.axhline(s["aor_obs"].iloc[0], color=C_BLUE, linestyle=":", alpha=0.55, linewidth=1.2, label=f"eICU naive aOR ({s['aor_obs'].iloc[0]:.2f})")
            if mode == "uniform_ppv_shift" and "MIMIC" in lbl:
                ax2.axhline(s["aor_obs"].iloc[0], color=C_TEAL, linestyle=":", alpha=0.55, linewidth=1.2, label=f"MIMIC ≤2013 naive aOR ({s['aor_obs'].iloc[0]:.2f})")

    ax2.axvline(1.0, color=C_DARK, linestyle="-", alpha=0.35, linewidth=1.0)
    ax2.set_xscale("log", base=2)
    ax2.set_xticks([0.25, 0.5, 0.75, 1.0, 1.33, 2.0, 4.0])
    ax2.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax2.set_ylim(0, 9.0)
    ax2.set_xlabel("Transport Log-Odds Multiplier, exp(δ)")
    ax2.set_ylabel("Transported QBA aOR — Insulin (SC/IV)")
    ax2.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0")
    ax2.grid(True, linestyle=":", alpha=0.40)
    add_panel_tag(ax2, "B", x=-0.13, y=1.03)

    save_both(fig, "FigS3_v5_qba_sensitivity_and_tipping")


# =============================================================================
# FIGURE S4: Ratio-Scale Equivalence Bands (A) & Distinct-Scale Contrasts (B)
# =============================================================================
def make_fig_s4_replication_supp() -> None:
    """Supplementary secondary contrasts complementing main Figure 6 (all 11 studies).

    A: Wang (2026) log-OR equivalence & strict-baseline sensitivity.
    B: Secondary / wide-CI RD contrasts (Jiang RD, Wang NWICU ICU RD, She exploratory RD).
    C: Aggregate continuous ΔAUROC (Ross, Bolton MLP, Bolton LightGBM) vs −0.02 threshold.
    """
    m2 = pd.read_csv(REP / "table_m2_p5_propagation_and_absorption_diagnostics_v24.csv")
    m3 = pd.read_csv(REP / "table_m3_p5_exact_meq_and_authoritative_benchmarks_v24.csv")

    fig = plt.figure(figsize=(15.4, 4.7))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.25, 1.05, 0.85], wspace=0.55)

    # Panel A: Wang log-OR & sensitivity equivalence
    ax_a = fig.add_subplot(gs[0])
    keep_rat = [
        ("NR3-2 (M4 C-A_author)", "Wang (2026) · M4 vs author"),
        ("NR3-2 (M4 C-D_RxOnly)", "Wang (2026) · M4 vs Rx-only"),
        ("NR3-2 (NWICU ICU C-A)", "Wang (2026) · NWICU ICU"),
        ("NR3-2 (NWICU Hosp C-A)", "Wang (2026) · NWICU hosp."),
        ("NR3-2 (M4 C_strict-C)", "Wang (2026) · Strict baseline"),
    ]
    ax_a.axvspan(-np.log(1.25), np.log(1.25), color="#EEF2F6", alpha=0.9, zorder=0, label="×1.25 (±0.223)")
    ax_a.axvspan(-np.log(1.10), np.log(1.10), color="#D9E8F5", alpha=0.9, zorder=1, label="×1.10 (±0.095)")
    ax_a.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.9, zorder=2)
    for i, (key, lbl) in enumerate(keep_rat):
        r = m3[m3["study_id"] == key].iloc[0]
        est, lo, hi = float(r["est"]), float(r["ci_lo"]), float(r["ci_hi"])
        ax_a.errorbar(est, i, xerr=[[max(0, est - lo)], [max(0, hi - est)]],
                      fmt="o", color=C_BLUE, capsize=2.8, markersize=5.8, linewidth=1.55, zorder=4)
    ax_a.set_yticks(np.arange(len(keep_rat)))
    ax_a.set_yticklabels([x[1] for x in keep_rat], fontsize=7.8)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-0.26, 0.26)
    ax_a.set_xlabel("Paired Δ log-OR (95% CI)")
    ax_a.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    ax_a.grid(axis="x", linestyle=":", alpha=0.35)
    add_panel_tag(ax_a, "A", x=-0.46, y=1.05)

    # Panel B: Secondary / wide-CI RD contrasts
    ax_b = fig.add_subplot(gs[1])
    sec_rd = [
        ("R5 (RD)", "Jiang (2024)\n30d mort. RD"),
        ("NR3-2 (NWICU ICU C-A)", "Wang (2026)\nNWICU ICU RD"),
        ("R6 (RD)", "She (2026)\n28d mort. RD (n=47 exp.)"),
    ]
    ax_b.axvline(0.0, color=C_DARK, linestyle="--", linewidth=0.9, zorder=1)
    for i, (key, lbl) in enumerate(sec_rd):
        r = m2[m2["study_id"] == key].iloc[0]
        if i % 2 == 1:
            ax_b.axhspan(i - 0.42, i + 0.42, color=C_BG_ALT, zorder=0)
        cr = float(r["crude_drift"]) if pd.notna(r["crude_drift"]) else np.nan
        adj, lo, hi = float(r["adj_or_primary_drift"]), float(r["ci_lo"]), float(r["ci_hi"])
        if pd.notna(cr):
            ax_b.scatter(cr, i, marker="o", s=46, facecolor="white", edgecolor=C_SLATE, linewidth=1.2, zorder=3)
            ax_b.plot([cr, adj], [i, i], color=C_GRAY, linewidth=1.1, linestyle=":", zorder=2)
        ax_b.errorbar(adj, i, xerr=[[max(0, adj - lo)], [max(0, hi - adj)]],
                      fmt="o", color=C_BLUE, capsize=2.8, markersize=5.8, linewidth=1.55, zorder=4)
    ax_b.set_yticks(np.arange(len(sec_rd)))
    ax_b.set_yticklabels([x[1] for x in sec_rd], fontsize=7.7)
    ax_b.set_ylim(-0.48, len(sec_rd) - 0.52)
    ax_b.invert_yaxis()
    ax_b.set_xlim(-15.0, 11.0)
    ax_b.set_xlabel("Secondary Paired RD Shift (pp)")
    hb = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.2, markerfacecolor="white", markeredgecolor=C_SLATE, markeredgewidth=1.15, label="Crude"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.6, markerfacecolor=C_BLUE, markeredgecolor=C_BLUE, label="Adjusted (95% CI)"),
    ]
    ax_b.legend(handles=hb, loc="upper left", fontsize=7.0, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    ax_b.grid(axis="x", linestyle=":", alpha=0.35)
    add_panel_tag(ax_b, "B", x=-0.42, y=1.05)

    # Panel C: Aggregate continuous ΔAUROC vs −0.02 threshold
    ax_c = fig.add_subplot(gs[2])
    ax_c.axhline(0, color=C_DARK, linestyle="--", lw=0.85)
    ax_c.axhline(-0.02, color=C_GRAY, linestyle=":", lw=1.0)
    ax_c.text(2.48, -0.0205, "−0.02 threshold", ha="right", va="top", fontsize=6.6, color=C_SLATE, style="italic")
    auc_rows = [
        ("R2 (AUROC)", "Ross\n(2026)", C_BLUE),
        ("R11 (MLP AUROC)", "Bolton\nMLP", C_AMBER),
        ("R11 (LGB AUROC)", "Bolton\nLGBM", C_AMBER),
    ]
    for k, (key, xl, clr) in enumerate(auc_rows):
        rr = m3[m3["study_id"] == key].iloc[0]
        e, lo, hi = float(rr["est"]), float(rr["ci_lo"]), float(rr["ci_hi"])
        ax_c.errorbar([k], [e], yerr=[[max(0, e - lo)], [max(0, hi - e)]], fmt="o", color=clr, capsize=3.5, markersize=6.2, lw=1.65)
    ax_c.set_xticks([0, 1, 2])
    ax_c.set_xticklabels([x[1] for x in auc_rows], fontsize=7.8)
    ax_c.set_xlim(-0.55, 2.55)
    ax_c.set_ylim(-0.024, 0.005)
    ax_c.set_ylabel("Δ AUROC (continuous)")
    ax_c.grid(axis="y", linestyle=":", alpha=0.35)
    hc = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.5, markerfacecolor=C_AMBER, markeredgecolor=C_AMBER, label="CI excl. 0, |ΔAUROC| < 0.02"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=5.5, markerfacecolor=C_BLUE, markeredgecolor=C_BLUE, label="CI spans 0"),
    ]
    ax_c.legend(handles=hc, loc="lower left", fontsize=6.6, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    add_panel_tag(ax_c, "C", x=-0.30, y=1.05)

    save_both(fig, "FigS4_v5_replication_equiv_and_structural")


def main() -> None:
    print("[Figures v5] Generating 6 main + 4 supplementary 300-DPI PNG + PDF suite...", flush=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    make_fig_s1_prisma()
    make_fig_s2_nwicu()
    make_fig_s3_qba()
    make_fig_s4_replication_supp()
    print("[Figures v5] All 10 figures generated cleanly!", flush=True)


if __name__ == "__main__":
    main()
