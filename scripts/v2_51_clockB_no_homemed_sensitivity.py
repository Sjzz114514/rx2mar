"""
Additive sensitivity analysis (B1): Re-estimate the 4 MIMIC-IV 24-h landmark
models that included ED medrecon home-medication flags (`charttime < admittime + 24h`)
WITHOUT any `home_*` covariates, keeping all other covariates strictly <= +6h
(or prior admissions / baseline INR [-24, +6h]).

Strictly additive; does NOT overwrite any locked or primary tables.
Exports: outputs/tables_v2/table_s_clockB_no_homemed_sensitivity.csv
"""
from __future__ import annotations
import os

import sys
import time
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "scripts"))
from v2_13_pillar3_clockB_distortion_and_competing import paired_landmark_distortion  # noqa: E402

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"


def main() -> None:
    t0 = time.time()
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    m4_hi["base_inr_sq"] = m4_hi["base_inr"] ** 2

    prim = pd.read_csv(OUT / "table_p3b_clockB_primary_distortion.csv")
    prim_m4 = prim[prim["database"] == "MIMIC-IV"].set_index("drug_key")

    base_covs_m4 = ["age_at_adm", "is_male", "icu_before_6h", "is_surg_service", "hx_ckd", "hx_diabetes", "hx_hf"]

    specs = [
        (
            "2. IV Methylpred -> Hyperglycemia >=200 (24-72h)",
            "methylprednisolone_iv", "ev_hyperglu200_72",
            base_covs_m4 + ["base_glu"],
            "home_steroid,home_insulin",
            lambda d: (d["pre_hyperglu200_72"] == 0) & d["base_glu"].notna(),
        ),
        (
            "3. Warfarin -> Supratherapeutic INR >=4.0 (24-120h)",
            "warfarin", "ev_inr40_120",
            base_covs_m4 + ["base_inr", "base_inr_sq", "hx_afib", "hx_liver"],
            "home_warfarin",
            lambda d: (d["pre_inr40_120"] == 0) & d["base_inr"].notna() & (d["base_inr"] < 4.0),
        ),
        (
            "6. Insulin -> Any Biochem Hypoglycemia <70 (24-72h, excl hyperK rescue)",
            "insulin", "ev_hypo70_72",
            base_covs_m4 + ["base_glu", "base_cr"],
            "home_insulin",
            lambda d: (d["pre_hypo70_72"] == 0) & (d["hyperk_ins_rescue_24h"] == 0) & d["base_glu"].notna() & d["base_cr"].notna(),
        ),
        (
            "7. KCl Replacement -> KDIGO Hyperkalemia >=5.5 (24-72h, excl ESRD)",
            "potassium_chloride_replacement", "ev_hyperk55_72",
            base_covs_m4 + ["base_k", "base_cr"],
            "home_raas,home_k_sparing",
            lambda d: (d["pre_hyperk55_72"] == 0) & (d["hx_esrd"] == 0) & d["base_k"].notna() & d["base_cr"].notna(),
        ),
    ]

    rows = []
    for label, dk, ev_c, covs, dropped, fn in specs:
        sub = m4_hi[fn(m4_hi)].copy()
        res = paired_landmark_distortion(
            sub, ev_c, f"{dk}_rx_act24", f"{dk}_admin24", covs,
            subject_col="subject_id", n_boot=1000, seed=42, include_ow_sensitivity=False,
        )
        p_row = prim_m4.loc[dk]
        drd_prim_pp = float(p_row["delta_rd"]) * 100.0
        drd_nohm_pp = float(res["delta_rd"]) * 100.0
        rows.append({
            "database": "MIMIC-IV",
            "pair": label,
            "drug_key": dk,
            "dropped_ed_medrecon_covs": dropped,
            "n_admissions": int(res["n_admissions"]),
            "primary_delta_rd_pp": round(drd_prim_pp, 4),
            "primary_ci_lo_pp": round(float(p_row["delta_rd_lo"]) * 100.0, 4),
            "primary_ci_hi_pp": round(float(p_row["delta_rd_hi"]) * 100.0, 4),
            "no_homemed_delta_rd_pp": round(drd_nohm_pp, 4),
            "no_homemed_ci_lo_pp": round(float(res["delta_rd_lo"]) * 100.0, 4),
            "no_homemed_ci_hi_pp": round(float(res["delta_rd_hi"]) * 100.0, 4),
            "no_homemed_p": float(res["delta_rd_p"]),
            "diff_no_homemed_minus_primary_pp": round(drd_nohm_pp - drd_prim_pp, 4),
            "no_homemed_aor_rx": round(float(res["aor_rx"]), 4),
            "no_homemed_aor_admin": round(float(res["aor_admin"]), 4),
        })
        print(
            f"  {dk}: primary={drd_prim_pp:+.2f} pp vs no_homemed={drd_nohm_pp:+.2f} pp "
            f"[{res['delta_rd_lo']*100:+.2f}, {res['delta_rd_hi']*100:+.2f}] (diff={drd_nohm_pp-drd_prim_pp:+.3f} pp)",
            flush=True,
        )

    df_out = pd.DataFrame(rows)
    out_csv = OUT / "table_s_clockB_no_homemed_sensitivity.csv"
    df_out.to_csv(out_csv, index=False)
    print(f"[v2_51] Wrote {out_csv.name} ({len(df_out)} rows) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
