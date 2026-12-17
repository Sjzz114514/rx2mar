"""
Milestone 5B Script: Generate 4 Publication-Grade Multi-Panel Figures (300 DPI PNG + Vector PDF)
styled for JAMA Network Open / BMC Medicine / Critical Care.

Figures generated into outputs/figures/:
  Fig1_landscape_and_atlas.png / .pdf
    - Panel A: N=100 Unbiased PMC Literature Audit + 7 Major Open-Source Packages
    - Panel B: Cross-Vendor Misclassification Atlas (MIMIC-IV N=92,378 vs NWICU N=56,542 across 12 drugs)
    - Panel C: Single-Source eMAR Blind Spots in ICU (inputevents) & ED (pyxis)
  Fig2_biochem_validation.png / .pdf
    - Panel A: Non-Circular IV Heparin -> Acute aPTT Response ([4,24h]) in MIMIC-IV & NWICU
    - Panel B: Direct Blood TDM Assays (Vancomycin, Anti-Xa, Phenytoin, Digoxin, Valproate)
  Fig3_causal_distortion_and_acorn.png / .pdf
    - Panel A: Forest Plot (Rx vs Rx_Sched vs eMAR vs True_All; Multivariable aOR & Overlap-Weighted OR)
    - Panel B: Formal Differential Misclassification Mechanism (Se/Sp by Outcome Status Y, p=10^-38)
  Fig4_qba_methodological_breakthrough.png / .pdf
    - Temporal Transport Validation on N=260,870 Pre-2014 Order-Only MIMIC-IV:
      2017-2022 True Benchmark vs Naive Rx vs Classical Marginal QBA (Fox 2005) vs rx2mar Covariate-Conditional QBA!
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "outputs" / "tables"
FIG = ROOT / "outputs" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Clean JAMA / Nature style typography & colorblind-safe Okabe-Ito palette
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})

C_NAVY = "#1B365D"
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_GOLD = "#E69F00"
C_PURPLE = "#CC79A7"
C_GRAY = "#6C757D"
C_LIGHT = "#D9E2EC"

DRUG_LABELS = {
    "potassium": "Potassium",
    "insulin": "Insulin",
    "warfarin": "Warfarin",
    "enoxaparin": "Enoxaparin",
    "heparin_subq": "Heparin (SubQ)",
    "norepinephrine": "Norepinephrine",
    "furosemide": "Furosemide",
    "vancomycin_iv": "Vancomycin (IV)",
    "meropenem": "Meropenem",
    "cefepime": "Cefepime",
    "piptazo": "Pip-Tazo",
    "heparin_iv": "Heparin (IV)",
}


def save_fig(fig, stem: str):
    fig.savefig(FIG / f"{stem}.png", bbox_inches="tight", dpi=300)
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  [SAVED] {FIG / (stem + '.png')} (+ .pdf)", flush=True)


def make_fig1():
    atlas = pd.read_csv(TAB / "table_atlas_cross_vendor.csv")
    lit = pd.read_csv(TAB / "table_literature_audit_100.csv")

    fig = plt.figure(figsize=(14.5, 9.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.35], width_ratios=[1.15, 1.0], hspace=0.38, wspace=0.28)

    # Panel A: Literature Transparency (N=100 Unbiased PMC Sample)
    axA = fig.add_subplot(gs[0, 0])
    cat_order = ["Table_Unreported", "Prescriptions_Only", "Prescriptions_and_Inputevents", "Inputevents_Only", "Uses_eMAR"]
    cat_names = ["Source Table\nUnreported", "Prescriptions\nOnly", "Prescriptions +\nInputevents", "Inputevents\nOnly", "Uses eMAR\n(Bedside Scan)"]
    counts = [int((lit["category"] == c).sum()) for c in cat_order]
    colors = [C_GRAY, C_ORANGE, C_GOLD, C_BLUE, C_TEAL]
    bars = axA.barh(cat_names[::-1], counts[::-1], color=colors[::-1], height=0.62, edgecolor="white")
    for b, v in zip(bars, counts[::-1]):
        axA.text(v + 1.5, b.get_y() + b.get_height() / 2, f"{v}% (n={v})", va="center", fontsize=9, fontweight="bold")
    axA.set_xlim(0, 102)
    axA.set_xlabel("Percentage of Sampled 2023–2026 MIMIC-IV Drug Studies (N = 100)")
    axA.set_title("A. Reporting Transparency & eMAR Adoption in Published Literature")
    axA.grid(axis="x", linestyle="--", alpha=0.35)

    # Panel B: Single-Source eMAR Blind Spots in MIMIC-IV ICU (inputevents) & ED (pyxis)
    axB = fig.add_subplot(gs[0, 1])
    m_at = atlas[atlas["dataset"] == "MIMIC-IV_2017_2022"].copy()
    bs = m_at.sort_values("emar_miss_icu_inp_pct", ascending=True).tail(8)
    y_pos = np.arange(len(bs))
    axB.barh(y_pos, bs["emar_miss_icu_inp_pct"], color=C_BLUE, height=0.6, label="ICU inputevents missed by eMAR alone")
    for i, (_, row) in enumerate(bs.iterrows()):
        val = row["emar_miss_icu_inp_pct"]
        axB.text(val + 0.8, i, f"{val:.1f}%", va="center", fontsize=8.5, fontweight="bold", color=C_NAVY)
    axB.set_yticks(y_pos)
    axB.set_yticklabels([DRUG_LABELS.get(d, d) for d in bs["drug"]])
    axB.set_xlim(0, 44)
    axB.set_xlabel("ICU Infusions/Boluses Missed by eMAR Alone (%)")
    axB.set_title("B. Why Single-Source eMAR Also Fails (MIMIC-IV ICU Blind Spots)")
    axB.grid(axis="x", linestyle="--", alpha=0.35)

    # Panel C: Full Cross-Vendor Misclassification Atlas (MIMIC-IV vs NWICU)
    axC = fig.add_subplot(gs[1, :])
    m_sub = atlas[atlas["dataset"] == "MIMIC-IV_2017_2022"].set_index("drug")
    n_sub = atlas[atlas["dataset"] == "NWICU_2020_2022"].set_index("drug")
    order = m_sub.sort_values("order_not_given_pct", ascending=False).index.tolist()
    x = np.arange(len(order))
    w = 0.21

    axC.bar(x - 1.5 * w, [m_sub.loc[d, "order_not_given_pct"] for d in order], width=w, color=C_ORANGE, label="MIMIC-IV (MetaVision): Order Not Given (Rx=1, True=0)")
    axC.bar(x - 0.5 * w, [m_sub.loc[d, "unordered_admin_pct"] for d in order], width=w, color=C_BLUE, label="MIMIC-IV (MetaVision): Unordered / ED-STAT Admin (Rx=0, True=1)")
    axC.bar(x + 0.5 * w, [n_sub.loc[d, "order_not_given_pct"] for d in order], width=w, color=C_GOLD, alpha=0.9, label="NWICU (Epic, ETL-Filtered Rx): Order Not Given")
    axC.bar(x + 1.5 * w, [n_sub.loc[d, "unordered_admin_pct"] for d in order], width=w, color=C_TEAL, alpha=0.9, label="NWICU (Epic): Window-Shifted Admin (Rx=0, True=1)")

    axC.set_xticks(x)
    axC.set_xticklabels([DRUG_LABELS.get(d, d) for d in order], rotation=22, ha="right", fontsize=9.5)
    axC.set_ylabel("Misclassification Rate (%)")
    axC.set_ylim(0, 56)
    axC.set_title("C. Cross-Vendor Bidirectional Exposure Misclassification Atlas (MIMIC-IV N=92,378 vs NWICU N=56,542)")
    axC.legend(loc="upper right", ncol=2, frameon=True, fontsize=8.5)
    axC.grid(axis="y", linestyle="--", alpha=0.35)

    save_fig(fig, "Fig1_landscape_and_atlas")


def make_fig2():
    pd_df = pd.read_csv(TAB / "table_biochem_pd_validation.csv")
    tdm_df = pd.read_csv(TAB / "table_biochem_tdm_validation.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), gridspec_kw={"wspace": 0.28})

    # Panel A: IV Heparin -> Acute aPTT Jump Rate across the 4 Discordance Cells in MIMIC-IV & NWICU
    cells = ["Rx=0,True=0", "Rx=1,True=0", "Rx=0,True=1", "Rx=1,True=1"]
    cell_lbl = ["Unexposed\n(Rx=0, True=0)", "Ordered Only\n(Rx=1, True=0)", "Administered Only\n(Rx=0, True=1)", "Concordant\n(Rx=1, True=1)"]
    m_h = pd_df[(pd_df["dataset"] == "MIMIC-IV") & (pd_df["drug"] == "heparin_iv")].set_index("cell")
    n_h = pd_df[(pd_df["dataset"] == "NWICU") & (pd_df["drug"] == "heparin_iv")].set_index("cell")

    x = np.arange(len(cells))
    w = 0.35
    m_vals = [m_h.loc[c, "jump_rate_pct"] if c in m_h.index else 0 for c in cells]
    n_vals = [n_h.loc[c, "jump_rate_pct"] if c in n_h.index else 0 for c in cells]
    m_ns = [int(m_h.loc[c, "n"]) if c in m_h.index else 0 for c in cells]
    n_ns = [int(n_h.loc[c, "n"]) if c in n_h.index else 0 for c in cells]

    b1 = ax1.bar(x - w / 2, m_vals, width=w, color=C_NAVY, label="MIMIC-IV (MetaVision)")
    b2 = ax1.bar(x + w / 2, n_vals, width=w, color=C_TEAL, label="NWICU (Epic)")
    for bar, v, n in zip(b1, m_vals, m_ns):
        if n > 0:
            ax1.text(bar.get_x() + bar.get_width() / 2, v + 1.8, f"{v:.1f}%\n(n={n})", ha="center", va="bottom", fontsize=7.5, color=C_NAVY)
    for bar, v, n in zip(b2, n_vals, n_ns):
        if n > 0:
            ax1.text(bar.get_x() + bar.get_width() / 2, v + 1.8, f"{v:.1f}%\n(n={n})", ha="center", va="bottom", fontsize=7.5, color="#006B4E")

    ax1.set_xticks(x)
    ax1.set_xticklabels(cell_lbl, fontsize=9)
    ax1.set_ylim(0, 92)
    ax1.set_ylabel("Patients with Acute aPTT Jump ≥ +20 sec (%)")
    ax1.set_title("A. Non-Circular Coagulation Validation (IV Heparin → aPTT)")
    ax1.text(
        0.025, 0.78,
        r"Rx=1,True=1 vs Rx=1,True=0:" + "\n" + r"MIMIC-IV $p=6.8\times 10^{-8}$" + "\n" + r"NWICU $p=1.8\times 10^{-4}$",
        transform=ax1.transAxes, ha="left", va="top", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F4F6F9", edgecolor="#CBD5E1"),
    )
    ax1.legend(loc="upper left", frameon=True, fontsize=8.5)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Direct Blood TDM Positivity in Missed Cells (Rx=0,True=1 & eMAR=0,Inp/Pyxis=1)
    m_tdm = tdm_df[tdm_df["dataset"] == "MIMIC-IV"].copy()
    specs = [
        ("Vancomycin\n(Rx=0, True=1)", "vancomycin_iv", "vanc_max_48h", "Rx=0,True=1", C_BLUE),
        ("Vancomycin\n(eMAR=0, Inp/Pyxis=1)", "vancomycin_iv", "vanc_max_48h", "eMAR=0,InpOrPyxis=1", C_TEAL),
        ("Heparin Anti-Xa\n(eMAR=0, Inp/Pyxis=1)", "heparin_iv", "max_antixa_24h", "eMAR=0,InpOrPyxis=1", C_TEAL),
        ("Heparin Anti-Xa\n(Rx=0, True=1)", "heparin_iv", "max_antixa_24h", "Rx=0,True=1", C_BLUE),
        ("Valproic Acid\n(Rx=0, True=1)", "valproate", "valproate_max_48h", "Rx=0,True=1", C_BLUE),
        ("Phenytoin\n(eMAR=0, Inp/Pyxis=1)", "phenytoin", "phenytoin_max_48h", "eMAR=0,InpOrPyxis=1", C_TEAL),
        ("Digoxin\n(Rx=0, True=1)", "digoxin", "digoxin_max_48h", "Rx=0,True=1", C_BLUE),
    ]
    lbls, rates, ns, cols = [], [], [], []
    for lbl, dk, ass, cell, col in specs:
        row = m_tdm[(m_tdm["drug"] == dk) & (m_tdm["assay"] == ass) & (m_tdm["cell"] == cell)]
        if len(row) and pd.notna(row["pos_rate_among_assayed_pct"].iloc[0]):
            lbls.append(lbl)
            rates.append(float(row["pos_rate_among_assayed_pct"].iloc[0]))
            ns.append(f"{int(row['n_positive'].iloc[0])}/{int(row['n_assayed'].iloc[0])}")
            cols.append(col)
    y = np.arange(len(lbls))
    ax2.barh(y, rates, color=cols, height=0.6)
    for i, (r, n_txt) in enumerate(zip(rates, ns)):
        ax2.text(r + 1.5, i, f"{r:.1f}% ({n_txt})", va="center", fontsize=8.5, fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels(lbls, fontsize=8.5)
    ax2.set_xlim(0, 128)
    ax2.set_xlabel("Detectable / Therapeutic Blood Drug Assay Rate (%)")
    ax2.set_title("B. Direct Blood TDM Assays in Prescriptions- or eMAR-Missed Patients")
    p_blue = mpatches.Patch(color=C_BLUE, label="Missed by prescriptions (Rx=0, True=1)")
    p_teal = mpatches.Patch(color=C_TEAL, label="Missed by eMAR alone (captured by ICU/ED)")
    ax2.legend(handles=[p_blue, p_teal], loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1, fontsize=8.5, frameon=True)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    save_fig(fig, "Fig2_biochem_validation")


def make_fig3():
    df = pd.read_csv(TAB / "table_causal_distortion_main.csv")
    diff = pd.read_csv(TAB / "table_atlas_differential_tests.csv")
    m = df[df["dataset"] == "MIMIC-IV_2017_2022"].copy()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 6.2), gridspec_kw={"width_ratios": [1.45, 1.0], "wspace": 0.30})

    # Panel A: Forest Plot contrasting Rx vs Rx_Sched vs True_All (Multivariable aOR) + OW-OR marker
    analyses = [
        ("Insulin -> Hypo <70 (72h)", "Insulin → Hypoglycemia <70"),
        ("Insulin -> Severe Hypo <54 (72h)", "Insulin → Severe Hypo <54"),
        ("Potassium -> HyperK >=5.5 (72h)", "Potassium → HyperK ≥5.5"),
        ("Vanc+PipTazo vs All -> AKI 72h", "Vanc+PipTazo vs All → AKI 72h"),
        ("Vanc+PipTazo vs Vanc+Cefepime -> AKI 72h", "Vanc+PipTazo vs +Cefepime → AKI 72h"),
        ("Vanc+PipTazo vs Vanc+Cefepime -> AKI 7d", "Vanc+PipTazo vs +Cefepime → AKI 7d (ACORN)"),
        ("Vanc+PipTazo vs Vanc+Meropenem -> AKI 7d", "Vanc+PipTazo vs +Meropenem → AKI 7d"),
    ]
    def_styles = [
        ("rx", "Prescriptions Only (Rx)", C_ORANGE, "s", +0.22),
        ("rx_sched", "Rx Scheduled-Only (PRN Stripped)", C_PURPLE, "^", 0.0),
        ("true", "Reconciled 3-Source (True_All)", C_TEAL, "o", -0.22),
    ]

    ax1.axvline(1.0, color="black", linestyle="--", linewidth=1.0, alpha=0.7)
    for i, (akey, albl) in enumerate(analyses):
        sub = m[m["analysis"] == akey].set_index("exp_def")
        y_base = len(analyses) - 1 - i
        if i % 2 == 1:
            ax1.axhspan(y_base - 0.45, y_base + 0.45, color="#F4F6F9", zorder=0)
        for dkey, dlbl, col, mk, offset in def_styles:
            if dkey not in sub.index:
                continue
            r = sub.loc[dkey]
            # Plot aOR with 95% CI
            ax1.errorbar(
                r["aor"], y_base + offset,
                xerr=[[r["aor"] - r["aor_lo"]], [r["aor_hi"] - r["aor"]]],
                fmt=mk, color=col, markersize=6.2, elinewidth=1.7, capsize=3,
                label=dlbl if i == 0 else None, zorder=3
            )
    ax1.set_yticks(range(len(analyses)))
    ax1.set_yticklabels([x[1] for x in analyses[::-1]], fontsize=9)
    ax1.set_xscale("log")
    ax1.set_xlim(0.65, 7.6)
    ax1.set_xticks([0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 7.0])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_xlabel("Covariate-Adjusted Odds Ratio (95% CI, log scale)")
    ax1.set_title("A. Bidirectional Effect-Estimate Distortion Across Exposure Definitions (MIMIC-IV)")
    ax1.legend(loc="lower right", frameon=True, fontsize=8.5)
    ax1.grid(axis="x", linestyle=":", alpha=0.4)

    # Panel B: Differential Misclassification Proof (Se in Cases vs Controls for AKI & ADEs)
    dm = diff[diff["dataset"] == "MIMIC-IV_2017_2022"].copy()
    pick = [
        ("piptazo", "aki_72h", "Pip-Tazo\n(AKI 72h)"),
        ("vancomycin_iv", "aki_72h", "Vancomycin IV\n(AKI 72h)"),
        ("potassium", "hyperk_60_72h", "Potassium\n(HyperK ≥6.0)"),
        ("insulin", "hypo_70_72h", "Insulin\n(Hypo <70)"),
        ("heparin_iv", "hgb_drop2_96h", "Heparin IV\n(Hgb Drop ≥2)"),
    ]
    lbls_b, se_c, se_n, p_txt = [], [], [], []
    for dk, oc, lbl in pick:
        r = dm[(dm["drug"] == dk) & (dm["outcome"] == oc)]
        if len(r):
            r = r.iloc[0]
            lbls_b.append(lbl)
            se_c.append(100.0 * r["se_cases"])
            se_n.append(100.0 * r["se_controls"])
            p = r["p_diff_se"]
            p_txt.append(f"p={p:.1e}" if p < 0.001 else f"p={p:.3f}")
    y2 = np.arange(len(lbls_b))
    ax2.barh(y2 + 0.18, se_c, height=0.34, color=C_ORANGE, label="Cases (ADE = 1)")
    ax2.barh(y2 - 0.18, se_n, height=0.34, color=C_BLUE, label="Controls (ADE = 0)")
    for i, (vc, vn, pt) in enumerate(zip(se_c, se_n, p_txt)):
        ax2.text(max(vc, vn) + 1.2, i, pt, va="center", fontsize=8.5, fontweight="bold" if "e-" in pt or "0.00" in pt else "normal")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(lbls_b, fontsize=9)
    ax2.set_ylim(-0.65, len(lbls_b) - 0.35)
    ax2.set_xlim(60, 114)
    ax2.set_xlabel("Prescriptions Sensitivity Relative to True_All (%)")
    ax2.set_title("B. Mechanism: Outcome-Dependent Differential Misclassification")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=True, fontsize=8.5)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    save_fig(fig, "Fig3_causal_distortion_and_acorn")


def make_fig4():
    qba = pd.read_csv(TAB / "table_qba_temporal_validation.csv")

    def parse_ci(s):
        # Format: "1.299 [1.051-1.605]"
        parts = str(s).replace("[", " ").replace("]", " ").replace("-", " ").split()
        return float(parts[0]), float(parts[1]), float(parts[2])

    fig, ax = plt.subplots(figsize=(10.5, 5.4))
    ax.axvline(1.0, color="black", linestyle="--", linewidth=1.0, alpha=0.7)

    series_spec = [
        ("val_2017_2022_true_aor", "2017–2022 Ground-Truth Benchmark (True_All)", C_TEAL, "D", +0.25),
        ("pre_2008_2013_naive_rx_aor", "2008–2013 Order-Only Naive Rx (Biased)", C_GRAY, "s", +0.08),
        ("pre_2008_2013_marginal_qba_aor", "2008–2013 Classical Marginal QBA (Fox 2005)", C_ORANGE, "x", -0.09),
        ("pre_2008_2013_conditional_qba_aor", "2008–2013 rx2mar Covariate-Conditional QBA", C_BLUE, "o", -0.26),
    ]

    n_a = len(qba)
    for i, row in qba.iterrows():
        y_base = n_a - 1 - i
        if i % 2 == 1:
            ax.axhspan(y_base - 0.45, y_base + 0.45, color="#F4F6F9", zorder=0)
        for col_name, lbl, color, mk, off in series_spec:
            est, lo, hi = parse_ci(row[col_name])
            ax.errorbar(
                est, y_base + off,
                xerr=[[max(0, est - lo)], [max(0, hi - est)]],
                fmt=mk, color=color, markersize=6.8, elinewidth=1.8, capsize=3.2,
                label=lbl if i == 0 else None, zorder=3
            )

    ax.set_yticks(range(n_a))
    clean_lbls = [
        s.replace("->", "→").replace(">=", "≥")
        for s in qba["analysis"].tolist()[::-1]
    ]
    ax.set_yticklabels(clean_lbls, fontsize=9.5)
    ax.set_xscale("log")
    ax.set_xlim(0.025, 2.8)
    ax.set_xticks([0.05, 0.2, 0.5, 1.0, 1.3, 1.8, 2.5])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("Adjusted Odds Ratio (95% Confidence / Simulation Interval, log scale)")
    ax.set_title("Temporal QBA Validation on Pre-2014 Order-Only MIMIC-IV (N = 260,870): Marginal Blowup vs Covariate-Conditional Recovery")
    ax.legend(loc="lower left", frameon=True, fontsize=8.5)
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    save_fig(fig, "Fig4_qba_methodological_breakthrough")


if __name__ == "__main__":
    print("Generating publication-grade 300-DPI figures...", flush=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("ALL 4 FIGURES GENERATED SUCCESSFULLY!", flush=True)
