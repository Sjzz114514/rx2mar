"""
Temporal-holdout QBA sensitivity omitting ED home-medication indicators (`home_*`).

Evaluates all five QBA estimators across the patient-disjoint MIMIC-IV temporal split
(2017-2019 training -> 2020-2022 holdout) without MIMIC-IV-ED `medrecon` home-medication
covariates, writing `outputs/tables_v2/table_s_qba_no_homemed_holdout_sensitivity.csv`.
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from v2_14_pillar4_qba_and_eicu_tipping import run_5_qba_comparators

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"


def main() -> None:
    t0 = time.time()
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4["base_inr_sq"] = m4["base_inr"] ** 2

    tr_raw = m4[m4["era_group"] == "emar_2017_2019"].copy()
    te_raw = m4[m4["in_holdout_2020_2022_strict"] == 1].copy()
    tr_pats = set(tr_raw["subject_id"])
    te_disj = te_raw[~te_raw["subject_id"].isin(tr_pats)].copy()

    base_covs = ["age_at_adm", "is_male", "icu_before_6h", "is_surg_service", "hx_ckd", "hx_diabetes", "hx_hf"]
    specs_nohome = [
        (
            "Insulin -> Hypoglycemia <70",
            "ev_hypo70_72",
            "insulin_rx_act24",
            "insulin_admin24",
            base_covs + ["base_glu", "base_cr"],
            lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_rx_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
        ),
        (
            "KCl Replacement -> Hyperkalemia >=5.5",
            "ev_hyperk55_72",
            "potassium_chloride_replacement_rx_act24",
            "potassium_chloride_replacement_admin24",
            base_covs + ["base_k", "base_cr"],
            lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
        ),
        (
            "IV MgSO4 -> Hypermagnesemia >=2.6 (excl OBS)",
            "ev_hypermg26_72",
            "magnesium_sulfate_iv_rx_act24",
            "magnesium_sulfate_iv_admin24",
            base_covs + ["base_mg", "base_cr"],
            lambda d: (d["is_obs_service"] == 0) & (d["pre_hypermg26_72"] == 0) & d["base_mg"].notna() & d["base_cr"].notna(),
        ),
        (
            "IV Methylpred -> Hyperglycemia >=200",
            "ev_hyperglu200_72",
            "methylprednisolone_iv_rx_act24",
            "methylprednisolone_iv_admin24",
            base_covs + ["base_glu"],
            lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
        ),
        (
            "Warfarin -> INR >=4.0 (24-120h)",
            "ev_inr40_120",
            "warfarin_rx_act24",
            "warfarin_admin24",
            base_covs + ["base_inr", "base_inr_sq", "hx_afib"],
            lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0),
        ),
    ]

    rows = []
    for lbl, ev_c, rx_c, ad_c, covs, fn in specs_nohome:
        v_sub = tr_raw[fn(tr_raw)].dropna(subset=[ev_c, rx_c, ad_c] + covs)
        t_sub = te_disj[fn(te_disj)].dropna(subset=[ev_c, rx_c] + covs)
        rows += run_5_qba_comparators(v_sub, t_sub, lbl, ev_c, rx_c, ad_c, covs, n_iter=250)

    out_csv = OUT / "table_s_qba_no_homemed_holdout_sensitivity.csv"
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print(f"Wrote {out_csv} ({len(rows)} rows in {time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
