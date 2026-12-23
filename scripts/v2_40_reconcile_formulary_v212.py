"""
rx2mar v2.1.2 — Reconcile Canonical 708-Drug Hospital Formulary (270 min(Rx,Admin)>=385 + 438 below precision threshold)
Unifies:
  - Live Postgres pre-L1 baseline snapshot (`outputs/tables_v2/table_s_formulary_preL1_728_baseline_snapshot.csv`, 728 tokens)
  - `outputs/tables_v2/formulary_5layer_all_drugs.csv` (708 canonical v2.1.2 tokens, `Tier3_lt385_min_den_descriptive`)
  - `outputs/tables_v2/table_p2_adjudicated_formulary_atlas.csv` (708 rows, 1-to-1 with 5-layer L1 scanner)
  - `outputs/tables_v2/table_s_formulary_ge385_bilingual_adjudication.csv` (270 rows, v2.1.2 refreshed)
  - `outputs/tables_v2/table_s_formulary_all708_bilingual_adjudication.csv` (708 rows, v2.1.2 refreshed)
  - `outputs/tables_v2/table_s_formulary_v212_reconciliation_ledger.csv` (exact set-subtracted 728 -> 719 -> 708 audit trail)
  - `configs/formulary_atc_dualtrack_v21.json` (version 2.1.2, 708 drugs, status bound to `configs/clinician_formulary_signoff_v212.json`)
  - Archives superseded v2.1.1 719-row files to `outputs/tables_v2/archive_v211/` so active `tables_v2/` has zero stale Pending_User_Signoff artifacts.
"""
from __future__ import annotations
import os

import hashlib
from io import StringIO
import json
import shutil
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import psycopg2

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, INPATIENT_PAR_UNSPEC_CLINICAL_PRIOR, clean_formulary_token

OUT = ROOT / "outputs" / "tables_v2"
CFG = ROOT / "configs"
WH = ROOT / "outputs" / "warehouse_v2"
ARCH = OUT / "archive_v211"

QUARANTINE_REASONS_11 = {
    "acd-a_citrate": ("L1_flush_circuit", "CRRT regional citrate anticoagulant circuit solution"),
    "sodium_citrate_4": ("L1_flush_circuit", "CRRT/catheter citrate lock solution"),
    "prismasate": ("L1_flush_circuit", "CRRT continuous hemofiltration dialysate"),
    "amnioinfusion": ("L1_non_drug_placeholder", "Obstetric procedure placeholder (clinician-requested removal)"),
    "gastric_meds": ("L1_non_drug_placeholder", "ICU generic order placeholder (non-specific drug)"),
    "insulin_pump": ("L1_non_drug_placeholder", "Device placeholder (not an administered insulin dose)"),
    "vancomycin_pharmacy_to_dose": ("L1_non_drug_placeholder", "Pharmacy consult placeholder (not an administered dose)"),
    "acetaminophen/placebo": ("L1_blinded_study_drug", "Blinded clinical trial investigational/placebo drug"),
    "thiamine_or_placebo": ("L1_blinded_study_drug", "Blinded clinical trial investigational/placebo drug (clinician-requested removal)"),
    "inv-acetaminophen": ("L1_blinded_study_drug", "Investigational clinical trial formulation (INV- prefix)"),
    "inv-thiamine": ("L1_blinded_study_drug", "Investigational clinical trial formulation (INV- prefix)"),
}


def build_live_pre_l1_baseline_snapshot() -> pd.DataFrame:
    """Reproduce the pre-L1 `>=50 any-exposure patients` 24h formulary baseline directly from live Postgres (no hardcoded list)."""
    ont = DrugOntologyV2.from_file(CFG / "drug_ontology_v2.json")
    given_sql = ", ".join(repr(x) for x in sorted(ont.mimic_given | ont.mimic_infusion_cont))
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet", columns=["hadm_id", "subject_id", "admittime", "in_high_emar_era"])
    m4_hi = m4[m4["in_high_emar_era"] == 1][["hadm_id", "subject_id", "admittime"]].copy()

    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("CREATE TEMP TABLE pg_temp.m4_hi_prel1 (hadm_id BIGINT, subject_id BIGINT, admittime TIMESTAMP);")
    buf = StringIO()
    m4_hi.to_csv(buf, index=False, header=False)
    buf.seek(0)
    cur.copy_from(buf, "m4_hi_prel1", sep=",")
    cur.execute("CREATE INDEX ON pg_temp.m4_hi_prel1(hadm_id); ANALYZE pg_temp.m4_hi_prel1;")

    cur.execute("""
        SELECT DISTINCT c.subject_id, LOWER(TRIM(REGEXP_REPLACE(p.drug, '\\s+', ' ', 'g'))) AS raw_name
        FROM mimiciv_hosp.prescriptions p JOIN pg_temp.m4_hi_prel1 c ON p.hadm_id = c.hadm_id
        WHERE p.drug IS NOT NULL AND TRIM(p.drug) <> '' AND COALESCE(p.drug_type, '') <> 'BASE'
          AND p.starttime IS NOT NULL AND (p.stoptime IS NULL OR p.stoptime >= p.starttime)
          AND p.starttime < c.admittime + INTERVAL '24 hours'
          AND COALESCE(p.stoptime, p.starttime + INTERVAL '24 hours') >= c.admittime - INTERVAL '6 hours'
    """)
    rx_p = cur.fetchall()
    cur.execute(f"""
        SELECT DISTINCT c.subject_id, LOWER(TRIM(REGEXP_REPLACE(e.medication, '\\s+', ' ', 'g'))) AS raw_name
        FROM mimiciv_hosp.emar e JOIN pg_temp.m4_hi_prel1 c ON e.hadm_id = c.hadm_id
        WHERE e.medication IS NOT NULL AND TRIM(e.medication) <> ''
          AND e.event_txt IN ({given_sql})
          AND e.charttime >= c.admittime - INTERVAL '6 hours' AND e.charttime < c.admittime + INTERVAL '24 hours'
    """)
    em_p = cur.fetchall()
    cur.execute("""
        SELECT DISTINCT c.subject_id, LOWER(TRIM(REGEXP_REPLACE(d.label, '\\s+', ' ', 'g'))) AS raw_name
        FROM mimiciv_icu.inputevents i
        JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
        JOIN pg_temp.m4_hi_prel1 c ON i.hadm_id = c.hadm_id
        WHERE COALESCE(i.statusdescription, '') <> 'Rewritten' AND COALESCE(i.amount, 0) > 0
          AND COALESCE(i.ordercategoryname, '') NOT IN (
              '12-Parenteral Nutrition', '16-Pre Admission/Non-ICU'
          )
          AND i.starttime < c.admittime + INTERVAL '24 hours'
          AND i.endtime >= c.admittime - INTERVAL '6 hours'
    """)
    ic_p = cur.fetchall()
    conn.close()

    pats_by_tok: dict[str, set[int]] = {}
    for sid, raw in rx_p + em_p + ic_p:
        tok = clean_formulary_token(raw)
        if tok:
            pats_by_tok.setdefault(tok, set()).add(int(sid))
    rows = [
        {"clean_tok": tok, "pre_l1_n_pat_any": len(sids)}
        for tok, sids in pats_by_tok.items()
        if len(sids) >= 50
    ]
    return pd.DataFrame(rows).sort_values(["pre_l1_n_pat_any", "clean_tok"], ascending=[False, True]).reset_index(drop=True)


def fmt_m4_routes(r: pd.Series) -> str:
    parts = []
    for lbl, col in [
        ("IV", "m4_pct_iv"), ("SC", "m4_pct_sc"), ("PO/NG", "m4_pct_enteral"),
        ("IM", "m4_pct_im"), ("局部", "m4_pct_local"),
        ("未明Inj", "m4_pct_parenteral_unspec"), ("未定", "m4_pct_unres_total"),
    ]:
        v = r.get(col, 0.0)
        if pd.notna(v) and float(v) >= 1.0:
            parts.append(f"{lbl} {float(v):.1f}%")
    return ", ".join(parts) if parts else "-"


def fmt_nw_routes(r: pd.Series) -> str:
    if pd.isna(r.get("nw_n_pat_any")):
        return "—"
    parts = []
    for lbl, col in [
        ("IV", "nw_pct_iv"), ("SC", "nw_pct_sc"), ("PO", "nw_pct_enteral"),
        ("IM", "nw_pct_im"), ("局部", "nw_pct_local"),
        ("Inj未明", "nw_pct_parenteral_unspec"), ("歧义", "nw_pct_unres_ambig"),
    ]:
        v = r.get(col, 0.0)
        if pd.notna(v) and float(v) >= 1.0:
            parts.append(f"{lbl} {float(v):.1f}%")
    return ", ".join(parts) if parts else "-"


def main() -> None:
    f5 = pd.read_csv(OUT / "formulary_5layer_all_drugs.csv")
    # Standardize Tier-3 precision label to explicitly reflect min(Rx, Admin) < 385 denominator!
    f5["precision_tier"] = f5["precision_tier"].replace({"Tier3_50_to_384_descriptive": "Tier3_lt385_min_den_descriptive"})
    f5.to_csv(OUT / "formulary_5layer_all_drugs.csv", index=False)

    # Load explicit clinician review attestation manifest and verify canonical 708-token SHA-256!
    signoff = json.loads((CFG / "clinician_formulary_signoff_v212.json").read_text(encoding="utf-8"))
    tok_sha = hashlib.sha256("\n".join(sorted(f5["clean_tok"].astype(str).tolist())).encode("utf-8")).hexdigest()
    assert tok_sha == signoff["canonical_708_tokens_sha256"], f"708-token SHA mismatch: {tok_sha} != {signoff['canonical_708_tokens_sha256']}"
    adj_status = str(signoff["adjudication_status"])

    # Build live Postgres pre-L1 baseline snapshot and compute set-subtracted transitions!
    pre_l1_df = build_live_pre_l1_baseline_snapshot()
    pre_l1_df.to_csv(OUT / "table_s_formulary_preL1_728_baseline_snapshot.csv", index=False)

    # Load reviewed clinician metadata from existing 719-drug CSV (or archive if re-running!)
    src_719 = OUT / "table_s_formulary_all719_bilingual_adjudication.csv"
    if not src_719.exists():
        src_719 = ARCH / "table_s_formulary_all719_bilingual_adjudication.csv"
    old_meta = pd.read_csv(src_719)

    assert len(f5) == 708, f"Expected 708 canonical v2.1.2 tokens, got {len(f5)}"
    assert int((f5["m4_min_pat_den"] >= 385).sum()) == 270
    assert set(old_meta["clean_tok"]).issubset(set(pre_l1_df["clean_tok"])), f"Pre-L1 snapshot missing archived tokens: {sorted(set(old_meta['clean_tok']) - set(pre_l1_df['clean_tok']))}"
    assert set(f5["clean_tok"]).issubset(set(old_meta["clean_tok"])), "New token missing clinician annotation!"
    dropped_pre_to_719 = sorted(set(pre_l1_df["clean_tok"]) - set(old_meta["clean_tok"]))
    dropped_11 = sorted(set(old_meta["clean_tok"]) - set(f5["clean_tok"]))
    assert set(dropped_11) == set(QUARANTINE_REASONS_11.keys()), f"Unexpected dropped tokens: {dropped_11}"

    # Keep all clinician-adjudicated semantic columns from old_meta; refresh ALL quantitative v2.1.2 metrics from f5!
    meta_cols = [
        "clean_tok", "ingredient_parent", "drug_zh", "who_atc_l1", "who_atc_l3", "who_atc_l1_label",
        "formulary_domain", "dual_track_rule", "pharm_class_bilingual", "is_core_validation",
        "clinician_review_queue", "fda_label_routes", "objective_lab_pd",
        "l4_ambiguity_hint_zh", "selection_rationale_zh",
    ]
    merged = f5.merge(old_meta[meta_cols], on="clean_tok", how="left", validate="one_to_one")
    merged["m4_pct_unres_total"] = np.round(merged["m4_pct_unres_orphan"].fillna(0) + merged["m4_pct_unres_ambig"].fillna(0), 2)
    merged["m4_routes_summary"] = merged.apply(fmt_m4_routes, axis=1)
    merged["nw_routes_summary"] = merged.apply(fmt_nw_routes, axis=1)

    # Recompute NWICU parent-alias linkage and traffic-light QC badge on refreshed v2.1.2 metrics!
    parent_nw_pats = merged.dropna(subset=["nw_n_pat_any"]).groupby("ingredient_parent")["nw_n_pat_any"].max().to_dict()
    t12_mask = merged["m4_min_pat_den"] >= 385
    t12_parents = set(merged.loc[t12_mask, "ingredient_parent"])
    t12_toks = set(merged.loc[t12_mask, "clean_tok"])

    def make_alias_note(r: pd.Series) -> str:
        if pd.notna(r["nw_n_pat_any"]):
            return "Direct_NWICU_Match"
        p = r["ingredient_parent"]
        if p in parent_nw_pats:
            return f"NWICU_Mapped_Under_Parent:{p} (N={int(parent_nw_pats[p]):,})"
        return "MIMIC_Specific_or_Rare_in_NWICU"

    merged["nw_alias_note"] = merged.apply(make_alias_note, axis=1)
    merged["is_alias_of_t12_drug"] = (~merged["clean_tok"].isin(t12_toks)) & merged["ingredient_parent"].isin(t12_parents)

    def qc_tier_row(r: pd.Series) -> str:
        m4_u = float(r.get("m4_pct_unres_total", 0) or 0)
        eff_m4 = 0.0 if str(r["dual_track_rule"]).startswith("Track2A_") else m4_u
        nw_u = float(r.get("nw_pct_parenteral_unspec", 0) or 0) if pd.notna(r.get("nw_pct_parenteral_unspec")) else 0.0
        nw_a = float(r.get("nw_pct_unres_ambig", 0) or 0) if pd.notna(r.get("nw_pct_unres_ambig")) else 0.0
        worst = max(eff_m4, nw_u + nw_a)
        if worst >= 20.0:
            return f"🔴 红灯({worst:.0f}%)"
        if worst >= 5.0:
            return f"🟡 黄灯({worst:.0f}%)"
        return "🟢 绿灯(<5%)"

    merged["qc_badge"] = merged.apply(qc_tier_row, axis=1)
    merged["human_adjudication_status"] = adj_status
    merged["formulary_build_version"] = "2.1.2"
    merged = merged.sort_values(["precision_tier", "m4_n_pat_any"], ascending=[True, False]).reset_index(drop=True)

    # Order columns cleanly
    lead = [
        "clean_tok", "ingredient_parent", "drug_zh", "who_atc_l1", "who_atc_l3", "who_atc_l1_label",
        "formulary_domain", "dual_track_rule", "nw_alias_note", "pharm_class_bilingual",
        "precision_tier", "is_core_validation", "clinician_review_queue", "human_adjudication_status",
        "formulary_build_version", "qc_badge",
    ]
    rest = [c for c in merged.columns if c not in lead]
    merged = merged[lead + rest]

    # Save unified 708-drug & 270-drug CSVs
    merged.to_csv(OUT / "table_s_formulary_all708_bilingual_adjudication.csv", index=False, encoding="utf-8-sig")
    ge385 = merged[merged["m4_min_pat_den"] >= 385].sort_values("m4_n_pat_any", ascending=False).reset_index(drop=True)
    assert len(ge385) == 270
    ge385.to_csv(OUT / "table_s_formulary_ge385_bilingual_adjudication.csv", index=False, encoding="utf-8-sig")

    # Save transparent set-subtracted pre-L1 -> 719 -> 708 reconciliation ledger
    pre_pats_map = pre_l1_df.set_index("clean_tok")["pre_l1_n_pat_any"].to_dict()
    ledger_rows = []
    for tok in dropped_pre_to_719:
        ledger_rows.append({
            "clean_tok": tok, "transition_stage": f"preL1_{len(pre_l1_df)}_to_v2.1.1_719",
            "pre_l1_n_pat_any": int(pre_pats_map.get(tok, 0)),
            "quarantine_category": "L1_flush_circuit",
            "rationale": "Flush/dwell/CRRT non-therapeutic circuit excluded by 5-layer L1 filter (reproduced directly by live Postgres set subtraction)",
        })
    for tok in dropped_11:
        cat, rat = QUARANTINE_REASONS_11[tok]
        ledger_rows.append({
            "clean_tok": tok, "transition_stage": "v2.1.1_719_to_v2.1.2_708",
            "pre_l1_n_pat_any": int(pre_pats_map.get(tok, 0)),
            "quarantine_category": cat, "rationale": rat,
        })
    pd.DataFrame(ledger_rows).to_csv(OUT / "table_s_formulary_v212_reconciliation_ledger.csv", index=False)

    # Update package JSON config (`configs/formulary_atc_dualtrack_v21.json`) to v2.1.2 (708 drugs!)
    cfg_old = json.loads((CFG / "formulary_atc_dualtrack_v21.json").read_text(encoding="utf-8"))
    valid_set = set(merged["clean_tok"])
    single_rt = {k: v for k, v in cfg_old.get("single_route_label_map", {}).items() if k in valid_set}
    cfg_new = {
        "version": "2.1.2",
        "adjudication_status": adj_status,
        "attestation_manifest": "configs/clinician_formulary_signoff_v212.json",
        "canonical_708_tokens_sha256": tok_sha,
        "description": "Complete 708-drug (>=50 any-exposure patients, L1-cleaned) hospital formulary WHO ATC Level-1/3 dictionary, canonical ingredient families, and Dual-Track routing rules for rx2mar v2.1.2 (270 with min(Rx,Admin)>=385 [161 Tier 1 >=1,068 + 109 Tier 2 385-1,067] and 438 below that minimum-denominator precision threshold).",
        "n_drugs_total": len(merged),
        "n_drugs_min_den_ge385": len(ge385),
        "n_drugs_tier3_lt385_min_den": len(merged) - len(ge385),
        "single_route_label_map": single_rt,
        "inpatient_clinical_prior_map": INPATIENT_PAR_UNSPEC_CLINICAL_PRIOR,
        "drugs": {
            r.clean_tok: {
                "drug_zh": r.drug_zh,
                "precision_tier": r.precision_tier,
                "ingredient_parent": r.ingredient_parent,
                "who_atc_l1": r.who_atc_l1,
                "who_atc_l3": r.who_atc_l3,
                "formulary_domain": r.formulary_domain,
                "dual_track_rule": r.dual_track_rule,
                "human_adjudication_status": r.human_adjudication_status,
            }
            for r in merged.itertuples()
        },
    }
    (CFG / "formulary_atc_dualtrack_v21.json").write_text(
        json.dumps(cfg_new, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    # Archive superseded v2.1.1 719-drug files cleanly out of active tables_v2/
    ARCH.mkdir(exist_ok=True)
    for stale in ("table_s_formulary_all719_bilingual_adjudication.csv", "formulary_all719_clean_review.xlsx"):
        sp = OUT / stale
        if sp.exists():
            shutil.move(str(sp), str(ARCH / stale))

    # Sync precision_tier label & verify 1-to-1 alignment with table_p2_adjudicated_formulary_atlas.csv
    atlas_p = OUT / "table_p2_adjudicated_formulary_atlas.csv"
    if atlas_p.exists():
        atl = pd.read_csv(atlas_p)
        if "precision_tier" in atl.columns:
            atl["precision_tier"] = atl["precision_tier"].replace({"Tier3_50_to_384_descriptive": "Tier3_lt385_min_den_descriptive"})
            atl.to_csv(atlas_p, index=False)
        assert len(atl) == len(merged) and set(atl["clean_tok"]) == valid_set, "Atlas vs 708 formulary mismatch!"
        print(f"[PASS] 1-to-1 alignment verified: table_p2_adjudicated_formulary_atlas.csv ({len(atl)}) == all708 ({len(merged)})")

    print(f"[PASS] Reconciled rx2mar v2.1.2 Formulary: live pre-L1={len(pre_l1_df)} -> v2.1.1=719 (dropped {len(dropped_pre_to_719)}) -> v2.1.2=708 (dropped {len(dropped_11)}), status={adj_status}")
    print(f"  Oxytocin m4_l1_excluded_pct = {float(merged.loc[merged['clean_tok']=='oxytocin', 'm4_l1_excluded_pct'].iloc[0]):.2f}%")
    print(f"  Canonical 708-token SHA-256 = {tok_sha}")


if __name__ == "__main__":
    main()
