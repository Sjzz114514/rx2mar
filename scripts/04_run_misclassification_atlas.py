"""
Milestone 3B Script (Pillar 4A): Full Cross-Vendor Exposure Misclassification &
Hidden Schema Divergence Atlas across 100% of MIMIC-IV (2017-2022 & 2014-2016)
and 100% of NWICU (Epic 2020-2022).

Outputs:
  outputs/tables/table_atlas_cross_vendor.csv
  outputs/tables/table_atlas_ward_vs_icu.csv
  outputs/tables/table_atlas_differential_tests.csv
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.audit import exposure_confusion_metrics, differential_misclassification_test

with open(ROOT / "configs" / "databases.json", "r", encoding="utf-8") as f:
    DB_CFG = json.load(f)
with open(ROOT / "configs" / "drug_ontology.json", "r", encoding="utf-8") as f:
    ONT = json.load(f)

WH = Path(DB_CFG["warehouse_dir"])
OUT_TAB = ROOT / "outputs" / "tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)

CORE_DRUGS = [
    "insulin", "potassium", "furosemide",
    "vancomycin_iv", "piptazo", "cefepime", "meropenem",
    "heparin_iv", "heparin_subq", "warfarin", "enoxaparin",
    "norepinephrine",
]


def summarize_dataset(coh, exp, dataset_label):
    hids = coh[["hadm_id", "has_icu"]].copy()
    n_total = len(hids)
    rows = []
    ward_icu_rows = []
    for dk in CORE_DRUGS:
        sub = exp[exp["drug_key"] == dk]
        cols = [c for c in [
            "hadm_id", "rx_any", "rx_has_sched", "rx_prn_only",
            "emar_given", "emar_not_given", "icu_inp_given", "ed_pyxis_given",
            "true_all", "true_all_48h", "lag_admin_minus_rx_hrs",
        ] if c in sub.columns]
        m = hids.merge(sub[cols], on="hadm_id", how="left")
        for c in cols:
            if c not in ("hadm_id", "lag_admin_minus_rx_hrs"):
                m[c] = m[c].fillna(0).astype(int)

        cm_rx = exposure_confusion_metrics(m["true_all"], m["rx_any"])
        cm_em = exposure_confusion_metrics(m["true_all"], m["emar_given"])

        # PRN decomposition
        rx_sub = m[m["rx_any"] == 1]
        prn_share = 100.0 * rx_sub["rx_prn_only"].mean() if len(rx_sub) else np.nan
        sched_sub = m[m["rx_has_sched"] == 1]
        sched_ng = 100.0 * (sched_sub["true_all"] == 0).mean() if len(sched_sub) else np.nan
        sched_ng_48 = 100.0 * (sched_sub["true_all_48h"] == 0).mean() if len(sched_sub) else np.nan
        prn_sub = m[m["rx_prn_only"] == 1]
        prn_ng = 100.0 * (prn_sub["true_all"] == 0).mean() if len(prn_sub) else np.nan

        # eMAR blind spots (MIMIC only)
        if "icu_inp_given" in m.columns:
            inp_sub = m[m["icu_inp_given"] == 1]
            emar_miss_inp = 100.0 * (inp_sub["emar_given"] == 0).mean() if len(inp_sub) else 0.0
            pyx_sub = m[m["ed_pyxis_given"] == 1]
            emar_miss_pyx = 100.0 * (pyx_sub["emar_given"] == 0).mean() if len(pyx_sub) else 0.0
        else:
            emar_miss_inp = np.nan
            emar_miss_pyx = np.nan

        # Timestamp lag among concordant Rx=1 & True=1
        lags = m.loc[(m["rx_any"] == 1) & (m["true_all"] == 1), "lag_admin_minus_rx_hrs"].dropna()
        lag_med = float(lags.median()) if len(lags) else np.nan
        lag_q25 = float(lags.quantile(0.25)) if len(lags) else np.nan
        lag_q75 = float(lags.quantile(0.75)) if len(lags) else np.nan

        rows.append({
            "dataset": dataset_label,
            "drug": dk,
            "archetype": ONT["drugs"][dk]["archetype"],
            "n_cohort": n_total,
            "n_rx": cm_rx["n_proxy"],
            "n_emar": cm_em["n_proxy"],
            "n_true": cm_rx["n_true"],
            "rx_sensitivity": round(cm_rx["sensitivity"], 4),
            "rx_specificity": round(cm_rx["specificity"], 4),
            "rx_ppv": round(cm_rx["ppv"], 4),
            "rx_npv": round(cm_rx["npv"], 4),
            "rx_kappa": round(cm_rx["cohen_kappa"], 4),
            "order_not_given_pct": round(100.0 * cm_rx["order_not_given_rate"], 2),
            "unordered_admin_pct": round(100.0 * cm_rx["unordered_admin_rate"], 2),
            "rx_prn_share_pct": round(prn_share, 1) if not np.isnan(prn_share) else np.nan,
            "sched_not_given_24h_pct": round(sched_ng, 2) if not np.isnan(sched_ng) else np.nan,
            "sched_not_given_48h_pct": round(sched_ng_48, 2) if not np.isnan(sched_ng_48) else np.nan,
            "prn_not_given_24h_pct": round(prn_ng, 2) if not np.isnan(prn_ng) else np.nan,
            "emar_miss_icu_inp_pct": round(emar_miss_inp, 2) if not np.isnan(emar_miss_inp) else np.nan,
            "emar_miss_ed_pyxis_pct": round(emar_miss_pyx, 2) if not np.isnan(emar_miss_pyx) else np.nan,
            "emar_only_sensitivity": round(cm_em["sensitivity"], 4),
            "lag_med_hrs": round(lag_med, 2) if not np.isnan(lag_med) else np.nan,
            "lag_q25_hrs": round(lag_q25, 2) if not np.isnan(lag_q25) else np.nan,
            "lag_q75_hrs": round(lag_q75, 2) if not np.isnan(lag_q75) else np.nan,
        })

        # Ward vs ICU stratification
        for icu_flag, grp_lbl in [(0, "General_Ward"), (1, "ICU")]:
            g = m[m["has_icu"] == icu_flag]
            cm_g = exposure_confusion_metrics(g["true_all"], g["rx_any"])
            cm_eg = exposure_confusion_metrics(g["true_all"], g["emar_given"])
            ward_icu_rows.append({
                "dataset": dataset_label,
                "drug": dk,
                "care_setting": grp_lbl,
                "n_cohort": len(g),
                "n_rx": cm_g["n_proxy"],
                "n_true": cm_g["n_true"],
                "order_not_given_pct": round(100.0 * cm_g["order_not_given_rate"], 2),
                "unordered_admin_pct": round(100.0 * cm_g["unordered_admin_rate"], 2),
                "rx_sensitivity": round(cm_g["sensitivity"], 4),
                "rx_ppv": round(cm_g["ppv"], 4),
                "emar_only_sensitivity": round(cm_eg["sensitivity"], 4),
            })
    return rows, ward_icu_rows


def run_differential_tests(coh, exp, labs, dataset_label):
    pairs = [
        ("insulin", "hypo_70_72h"),
        ("insulin", "hypo_54_72h"),
        ("potassium", "hyperk_55_72h"),
        ("potassium", "hyperk_60_72h"),
        ("vancomycin_iv", "aki_72h"),
        ("piptazo", "aki_72h"),
        ("heparin_iv", "hgb_drop2_96h"),
        ("warfarin", "inr_ge4_96h"),
    ]
    rows = []
    for dk, out_col in pairs:
        sub_e = exp[exp["drug_key"] == dk][["hadm_id", "rx_any", "true_all"]]
        df = coh[["hadm_id"]].merge(sub_e, on="hadm_id", how="left").merge(labs[["hadm_id", out_col]], on="hadm_id", how="left")
        df = df.dropna(subset=[out_col]).copy()
        df["rx_any"] = df["rx_any"].fillna(0).astype(int)
        df["true_all"] = df["true_all"].fillna(0).astype(int)
        res = differential_misclassification_test(df["true_all"], df["rx_any"], df[out_col])
        res["dataset"] = dataset_label
        res["drug"] = dk
        res["outcome"] = out_col
        rows.append(res)
    return rows


def main():
    m_coh = pd.read_parquet(WH / "mimic4_cohort.parquet")
    m_exp = pd.read_parquet(WH / "mimic4_exposures_24h.parquet")
    m_lab = pd.read_parquet(WH / "mimic4_labs_outcomes.parquet")

    n_coh = pd.read_parquet(WH / "nwicu_cohort.parquet")
    n_exp = pd.read_parquet(WH / "nwicu_exposures_24h.parquet")
    n_lab = pd.read_parquet(WH / "nwicu_labs_outcomes.parquet")

    m_high = m_coh[m_coh["era_group"] == "emar_high_2017_2022"].copy()
    m_mid = m_coh[m_coh["era_group"] == "emar_mid_2014_2016"].copy()

    r1, w1 = summarize_dataset(m_high, m_exp, "MIMIC-IV_2017_2022")
    r2, w2 = summarize_dataset(m_mid, m_exp, "MIMIC-IV_2014_2016")
    r3, w3 = summarize_dataset(n_coh, n_exp, "NWICU_2020_2022")

    df_atlas = pd.DataFrame(r1 + r2 + r3)
    df_atlas.to_csv(OUT_TAB / "table_atlas_cross_vendor.csv", index=False)

    df_wi = pd.DataFrame(w1 + w3)
    df_wi.to_csv(OUT_TAB / "table_atlas_ward_vs_icu.csv", index=False)

    diff_rows = run_differential_tests(m_high, m_exp, m_lab, "MIMIC-IV_2017_2022") + run_differential_tests(n_coh, n_exp, n_lab, "NWICU_2020_2022")
    df_diff = pd.DataFrame(diff_rows)
    df_diff.to_csv(OUT_TAB / "table_atlas_differential_tests.csv", index=False)

    print("=== CROSS-VENDOR ATLAS (MIMIC-IV 2017-2022 vs NWICU 2020-2022) ===")
    disp = df_atlas[df_atlas["dataset"].isin(["MIMIC-IV_2017_2022", "NWICU_2020_2022"])]
    print(disp[["dataset", "drug", "n_rx", "n_true", "order_not_given_pct", "unordered_admin_pct", "sched_not_given_24h_pct", "emar_miss_icu_inp_pct", "lag_med_hrs"]].to_string(index=False))

    print("\n=== DIFFERENTIAL MISCLASSIFICATION TESTS (Se/Sp by Outcome Status Y) ===")
    print(df_diff[["dataset", "drug", "outcome", "se_cases", "se_controls", "p_diff_se", "sp_cases", "sp_controls", "p_diff_sp", "is_differential_005"]].to_string(index=False))


if __name__ == "__main__":
    main()
