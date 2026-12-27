"""
Build the 53-column rx2mar v2.1.4 offline formulary risk atlas (`formulary_risk_atlas_v214.csv`).

Extends the 46-column `formulary_risk_atlas_v212.csv` (from `v2_41`) with English QC badge labels
and step-by-step native / Track 2A / Track 2B unresolved-route shares from `table_s_formulary_all708_bilingual_adjudication.csv`,
and copies the verified asset to both `configs/` and `src/rx2mar/data/`.
"""
from __future__ import annotations

import hashlib
import os
import re
import shutil
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
CFG = ROOT / "configs"
TAB = ROOT / "outputs" / "tables_v2"
PKG_DATA = ROOT / "src" / "rx2mar" / "data"


def _badge_to_en(badge: str) -> str:
    s = str(badge or "").strip()
    m = re.search(r"\(([^)]+)\)", s)
    pct = m.group(1) if m else ""
    if "红灯" in s or "RED" in s.upper():
        return f"RED (High ({pct}))" if pct else "RED (High)"
    if "黄灯" in s or "AMBER" in s.upper():
        return f"AMBER (Moderate ({pct}))" if pct else "AMBER (Moderate)"
    return f"GREEN (Low ({pct}))" if pct else "GREEN (Low)"


def main() -> None:
    base_p = CFG / "formulary_risk_atlas_v212.csv"
    if not base_p.exists():
        base_p = CFG / "formulary_risk_atlas_v214.csv"
    atl = pd.read_csv(base_p)
    f708 = pd.read_csv(TAB / "table_s_formulary_all708_bilingual_adjudication.csv")

    base_cols = [
        c for c in atl.columns
        if c not in {
            "qc_badge_en",
            "m4_native_unres_pct", "m4_post_track2a_unres_pct", "m4_post_prior_unres_pct",
            "nw_native_unres_pct", "nw_post_track2a_unres_pct", "nw_post_prior_unres_pct",
        }
    ]
    a = atl[base_cols].copy()
    f_map = f708.set_index("clean_tok")
    m4_orp = pd.to_numeric(a["clean_tok"].map(f_map["m4_pct_unres_orphan"]), errors="coerce").fillna(0.0)
    m4_amb = pd.to_numeric(a["clean_tok"].map(f_map["m4_pct_unres_ambig"]), errors="coerce").fillna(0.0)
    m4_par = pd.to_numeric(a["clean_tok"].map(f_map["m4_pct_parenteral_unspec"]), errors="coerce").fillna(0.0)
    m4_nat = np.round(m4_orp + m4_amb + m4_par, 2)

    has_nw = a["nw_n_adm_any"].notna()
    nw_par = pd.to_numeric(a["clean_tok"].map(f_map["nw_pct_parenteral_unspec"]), errors="coerce").fillna(0.0)
    nw_amb = pd.to_numeric(a["clean_tok"].map(f_map["nw_pct_unres_ambig"]), errors="coerce").fillna(0.0)
    nw_orp = pd.to_numeric(a["clean_tok"].map(f_map["nw_pct_unres_orphan"]), errors="coerce").fillna(0.0)
    nw_nat = pd.Series(np.where(has_nw, np.round(nw_par + nw_amb + nw_orp, 2), np.nan), index=a.index)

    is_t2a = a["dual_track_rule"].astype(str).str.startswith("Track2A_")
    is_t2b = a["dual_track_rule"].astype(str).str.startswith("Track2B_")

    a["m4_native_unres_pct"] = m4_nat
    a["m4_post_track2a_unres_pct"] = np.where(is_t2a, 0.0, m4_nat)
    a["m4_post_prior_unres_pct"] = np.where(is_t2a, 0.0, m4_nat)
    a["nw_native_unres_pct"] = nw_nat
    a["nw_post_track2a_unres_pct"] = np.where(~has_nw, np.nan, np.where(is_t2a, 0.0, nw_nat))
    a["nw_post_prior_unres_pct"] = np.where(~has_nw, np.nan, np.where(is_t2a | is_t2b, 0.0, nw_nat))

    worst = np.maximum(
        a["m4_post_track2a_unres_pct"].fillna(0.0),
        a["nw_post_track2a_unres_pct"].fillna(0.0),
    )
    a["qc_badge"] = [
        f"🔴 红灯({w:.0f}%)" if w >= 20.0 else (f"🟡 黄灯({w:.0f}%)" if w >= 5.0 else "🟢 绿灯(<5%)")
        for w in worst
    ]
    a["qc_badge_en"] = a["qc_badge"].map(_badge_to_en)
    ordered_cols = base_cols + [
        "qc_badge_en",
        "m4_native_unres_pct", "m4_post_track2a_unres_pct", "m4_post_prior_unres_pct",
        "nw_native_unres_pct", "nw_post_track2a_unres_pct", "nw_post_prior_unres_pct",
    ]
    a = a[ordered_cols]

    out_cfg = CFG / "formulary_risk_atlas_v214.csv"
    out_pkg = PKG_DATA / "formulary_risk_atlas_v214.csv"
    a.to_csv(out_cfg, index=False, lineterminator="\n")
    PKG_DATA.mkdir(parents=True, exist_ok=True)
    shutil.copy2(out_cfg, out_pkg)
    sha = hashlib.sha256(out_cfg.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    print(f"Wrote {out_cfg} ({a.shape}) | LF SHA-256={sha}")


if __name__ == "__main__":
    main()
