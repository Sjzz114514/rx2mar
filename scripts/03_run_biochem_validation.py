"""
Milestone 3A Script (Pillar 3): Non-Circular Biochemical & Pharmacodynamic Validation
of Multi-Source Reconciled Exposure (True_All = eMAR U ICU_inputevents U ED_pyxis)
versus Order-Based Exposure (Rx) across MIMIC-IV and NWICU.

Outputs:
  outputs/tables/table_biochem_tdm_validation.csv
  outputs/tables/table_biochem_pd_validation.csv
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

with open(ROOT / "configs" / "databases.json", "r", encoding="utf-8") as f:
    DB_CFG = json.load(f)

WH = Path(DB_CFG["warehouse_dir"])
OUT_TAB = ROOT / "outputs" / "tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)


def run_tdm_block(coh, exp, labs, dataset_name, drug_key, lab_col, thresh, non_transfer_only=True, strict_24h=True):
    c = coh.copy()
    if dataset_name == "MIMIC-IV":
        c = c[c["era_group"] == "emar_high_2017_2022"].copy()
    if non_transfer_only:
        c = c[c["is_transfer"] == 0].copy()

    sub_e = exp[exp["drug_key"] == drug_key].copy()
    df = c[["hadm_id", "is_transfer"]].merge(
        sub_e[[col for col in ["hadm_id", "rx_any", "emar_given", "icu_inp_given", "ed_pyxis_given", "true_all", "true_all_48h"] if col in sub_e.columns]],
        on="hadm_id", how="left"
    ).merge(labs[["hadm_id", lab_col]], on="hadm_id", how="left")

    for col in ["rx_any", "emar_given", "icu_inp_given", "ed_pyxis_given", "true_all", "true_all_48h"]:
        if col in df.columns:
            df[col] = df[col].fillna(0).astype(int)

    df["has_assay"] = df[lab_col].notna().astype(int)
    df["pos_assay"] = (df[lab_col] >= thresh).astype(int)

    rows = []
    for (r, tr), g in df.groupby(["rx_any", "true_all"]):
        sa = g[g["has_assay"] == 1]
        rows.append({
            "dataset": dataset_name,
            "drug": drug_key,
            "assay": lab_col,
            "thresh": thresh,
            "subset": "NonTransfer" if non_transfer_only else "All",
            "cell": f"Rx={r},True={tr}",
            "n_patients": int(len(g)),
            "n_assayed": int(len(sa)),
            "assay_rate_pct": round(100.0 * len(sa) / max(1, len(g)), 2),
            "n_positive": int(sa["pos_assay"].sum()),
            "pos_rate_among_assayed_pct": round(100.0 * sa["pos_assay"].mean(), 1) if len(sa) else np.nan,
            "pos_rate_overall_pct": round(100.0 * sa["pos_assay"].sum() / max(1, len(g)), 2),
            "median_level": round(float(sa[lab_col].median()), 2) if len(sa) else np.nan,
            "iqr_lo": round(float(sa[lab_col].quantile(0.25)), 2) if len(sa) else np.nan,
            "iqr_hi": round(float(sa[lab_col].quantile(0.75)), 2) if len(sa) else np.nan,
        })

    # Also check eMAR-missed but ICU_inp/ED_pyxis captured (MIMIC-IV only)
    if "icu_inp_given" in df.columns:
        miss = df[(df["emar_given"] == 0) & (df["true_all"] == 1)]
        sa = miss[miss["has_assay"] == 1]
        rows.append({
            "dataset": dataset_name,
            "drug": drug_key,
            "assay": lab_col,
            "thresh": thresh,
            "subset": "NonTransfer" if non_transfer_only else "All",
            "cell": "eMAR=0,InpOrPyxis=1",
            "n_patients": int(len(miss)),
            "n_assayed": int(len(sa)),
            "assay_rate_pct": round(100.0 * len(sa) / max(1, len(miss)), 2),
            "n_positive": int(sa["pos_assay"].sum()),
            "pos_rate_among_assayed_pct": round(100.0 * sa["pos_assay"].mean(), 1) if len(sa) else np.nan,
            "pos_rate_overall_pct": round(100.0 * sa["pos_assay"].sum() / max(1, len(miss)), 2),
            "median_level": round(float(sa[lab_col].median()), 2) if len(sa) else np.nan,
            "iqr_lo": round(float(sa[lab_col].quantile(0.25)), 2) if len(sa) else np.nan,
            "iqr_hi": round(float(sa[lab_col].quantile(0.75)), 2) if len(sa) else np.nan,
        })
    return rows


def run_pd_block(coh, exp, labs, dataset_name, drug_key, base_col, post_col, jump_thresh, base_cap=None):
    c = coh.copy()
    if dataset_name == "MIMIC-IV":
        c = c[c["era_group"] == "emar_high_2017_2022"].copy()
    c = c[c["is_transfer"] == 0].copy()
    sub_e = exp[exp["drug_key"] == drug_key][["hadm_id", "rx_any", "true_all"]]
    df = c[["hadm_id"]].merge(sub_e, on="hadm_id", how="left").merge(labs[["hadm_id", base_col, post_col]], on="hadm_id", how="left")
    df["rx_any"] = df["rx_any"].fillna(0).astype(int)
    df["true_all"] = df["true_all"].fillna(0).astype(int)
    df = df.dropna(subset=[base_col, post_col]).copy()
    if base_cap is not None:
        df = df[df[base_col] < base_cap].copy()
    df["delta"] = df[post_col] - df[base_col]
    df["jumped"] = (df["delta"] >= jump_thresh).astype(int)

    rows = []
    groups = {}
    for (r, tr), g in df.groupby(["rx_any", "true_all"]):
        groups[(r, tr)] = g
        rows.append({
            "dataset": dataset_name,
            "drug": drug_key,
            "biomarker": f"{base_col}->{post_col}",
            "jump_thresh": jump_thresh,
            "cell": f"Rx={r},True={tr}",
            "n": int(len(g)),
            "base_median": round(float(g[base_col].median()), 2),
            "post_median": round(float(g[post_col].median()), 2),
            "delta_median": round(float(g["delta"].median()), 2),
            "delta_iqr_lo": round(float(g["delta"].quantile(0.25)), 2),
            "delta_iqr_hi": round(float(g["delta"].quantile(0.75)), 2),
            "jump_rate_pct": round(100.0 * g["jumped"].mean(), 1),
        })

    # Formal p-values: (Rx=1,True=0) vs (Rx=1,True=1) and (Rx=0,True=1) vs (Rx=0,True=0)
    if (1, 0) in groups and (1, 1) in groups:
        _, p_mwu = stats.mannwhitneyu(groups[(1, 1)]["delta"], groups[(1, 0)]["delta"], alternative="greater")
        tab = [[groups[(1, 1)]["jumped"].sum(), (1 - groups[(1, 1)]["jumped"]).sum()],
               [groups[(1, 0)]["jumped"].sum(), (1 - groups[(1, 0)]["jumped"]).sum()]]
        _, p_fish = stats.fisher_exact(tab)
        print(f"  [{dataset_name} {drug_key}] Rx1/True1 vs Rx1/True0: MWU p={p_mwu:.2e}, Fisher p={p_fish:.2e}", flush=True)
    return rows


def main():
    m_coh = pd.read_parquet(WH / "mimic4_cohort.parquet")
    m_exp = pd.read_parquet(WH / "mimic4_exposures_24h.parquet")
    m_lab = pd.read_parquet(WH / "mimic4_labs_outcomes.parquet")

    n_coh = pd.read_parquet(WH / "nwicu_cohort.parquet")
    n_exp = pd.read_parquet(WH / "nwicu_exposures_24h.parquet")
    n_lab = pd.read_parquet(WH / "nwicu_labs_outcomes.parquet")

    tdm_rows = []
    # MIMIC-IV TDM validations (strict 24h + 48h)
    tdm_rows += run_tdm_block(m_coh, m_exp, m_lab, "MIMIC-IV", "vancomycin_iv", "vanc_max_24h", 5.0, non_transfer_only=True)
    tdm_rows += run_tdm_block(m_coh, m_exp, m_lab, "MIMIC-IV", "vancomycin_iv", "vanc_max_48h", 5.0, non_transfer_only=True)
    tdm_rows += run_tdm_block(m_coh, m_exp, m_lab, "MIMIC-IV", "digoxin", "digoxin_max_48h", 0.5, non_transfer_only=True)
    tdm_rows += run_tdm_block(m_coh, m_exp, m_lab, "MIMIC-IV", "phenytoin", "phenytoin_max_48h", 5.0, non_transfer_only=True)
    tdm_rows += run_tdm_block(m_coh, m_exp, m_lab, "MIMIC-IV", "valproate", "valproate_max_48h", 20.0, non_transfer_only=True)
    tdm_rows += run_tdm_block(m_coh, m_exp, m_lab, "MIMIC-IV", "heparin_iv", "max_antixa_24h", 0.3, non_transfer_only=True)

    # NWICU TDM validations
    tdm_rows += run_tdm_block(n_coh, n_exp, n_lab, "NWICU", "vancomycin_iv", "vanc_max_24h", 5.0, non_transfer_only=True)
    tdm_rows += run_tdm_block(n_coh, n_exp, n_lab, "NWICU", "vancomycin_iv", "vanc_max_48h", 5.0, non_transfer_only=True)
    tdm_rows += run_tdm_block(n_coh, n_exp, n_lab, "NWICU", "tacrolimus", "tacro_max_48h", 3.0, non_transfer_only=True)
    tdm_rows += run_tdm_block(n_coh, n_exp, n_lab, "NWICU", "digoxin", "digoxin_max_48h", 0.5, non_transfer_only=True)
    tdm_rows += run_tdm_block(n_coh, n_exp, n_lab, "NWICU", "valproate", "valproate_max_48h", 20.0, non_transfer_only=True)

    df_tdm = pd.DataFrame(tdm_rows)
    df_tdm.to_csv(OUT_TAB / "table_biochem_tdm_validation.csv", index=False)
    print("\n=== TDM DIRECT BLOOD DRUG ASSAY VALIDATION ===")
    print(df_tdm[["dataset", "drug", "assay", "cell", "n_patients", "n_assayed", "pos_rate_among_assayed_pct", "median_level"]].to_string(index=False))

    pd_rows = []
    pd_rows += run_pd_block(m_coh, m_exp, m_lab, "MIMIC-IV", "heparin_iv", "base_ptt", "max_ptt_24h", 20.0, base_cap=50.0)
    pd_rows += run_pd_block(n_coh, n_exp, n_lab, "NWICU", "heparin_iv", "base_ptt", "max_ptt_24h", 20.0, base_cap=50.0)
    pd_rows += run_pd_block(m_coh, m_exp, m_lab, "MIMIC-IV", "warfarin", "base_inr", "max_inr_96h", 0.5, base_cap=1.5)
    pd_rows += run_pd_block(n_coh, n_exp, n_lab, "NWICU", "warfarin", "base_inr", "max_inr_96h", 0.5, base_cap=1.5)

    df_pd = pd.DataFrame(pd_rows)
    df_pd.to_csv(OUT_TAB / "table_biochem_pd_validation.csv", index=False)
    print("\n=== TARGET PHARMACODYNAMIC BIOMARKER VALIDATION (aPTT & INR) ===")
    print(df_pd[["dataset", "drug", "biomarker", "cell", "n", "base_median", "post_median", "delta_median", "jump_rate_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
