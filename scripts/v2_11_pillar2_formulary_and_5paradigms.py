"""
Pillar 1 (8-Toolkit & Flagship Summary) + Pillar 2 (5-State Taxonomy, 4 Decoupled Continuous Rates
with Patient-Clustered CIs, and 5-Paradigm Extraction Benchmark) on rx2mar v2.0 Warehouses.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.ontology import DrugOntologyV2, clean_formulary_token
from rx2mar.episodes import build_five_extraction_paradigms, summarize_five_states
from rx2mar.audit import exposure_confusion_metrics, four_conditional_rates

WH = ROOT / "outputs" / "warehouse_v2"
OUT = ROOT / "outputs" / "tables_v2"
OUT.mkdir(parents=True, exist_ok=True)
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")


def main() -> None:
    t0 = time.time()
    m4 = pd.read_parquet(WH / "mimic4_v2_cohort.parquet")
    m4_hi = m4[m4["in_high_emar_era"] == 1].copy()
    nw = pd.read_parquet(WH / "nwicu_v2_cohort.parquet")

    print(f"[Pillar 2 v2] Loaded MIMIC-IV high-eMAR N={len(m4_hi):,} ({m4_hi['subject_id'].nunique():,} pats), "
          f"NWICU N={len(nw):,} ({nw['subject_id'].nunique():,} pats)", flush=True)

    # 1. Showcase 5-State & 4 Decoupled Conditional Rates (MIMIC-IV + NWICU)
    p2_rows = []
    p5_bench_rows = []

    for dk in ONT.showcase_keys:
        # MIMIC-IV high-eMAR: evaluate BOTH active-order Rx (primary) and new-start Rx (sensitivity)
        st_summ = summarize_five_states(m4_hi[f"{dk}_state24"].to_numpy())
        rates_act = four_conditional_rates(
            m4_hi[f"{dk}_rx_act24"], m4_hi[f"{dk}_admin24"],
            m4_hi[f"{dk}_upord24"], m4_hi[f"{dk}_emar_cln24"],
            m4_hi[f"{dk}_icu24"], subject_ids=m4_hi["subject_id"], n_boot=400, seed=42,
        )
        rates_new = four_conditional_rates(
            m4_hi[f"{dk}_rx_new24"], m4_hi[f"{dk}_admin24"],
            m4_hi[f"{dk}_upord24"], m4_hi[f"{dk}_emar_cln24"],
            m4_hi[f"{dk}_icu24"], subject_ids=m4_hi["subject_id"], n_boot=200, seed=42,
        )
        # NWICU active vs new-start (Primary = Applied only; Sensitivity = Applied + Confirmed <= exit_hr!)
        nw_rx_act = nw[f"{dk}_rx_act24"].to_numpy()
        nw_rx_new = nw[f"{dk}_rx_new24"].to_numpy()
        nw_adm = nw[f"{dk}_admin24"].to_numpy()
        nw_adm_sens = nw[f"{dk}_admin24_incl_confirmed"].to_numpy() if f"{dk}_admin24_incl_confirmed" in nw.columns else nw_adm
        nw_rates_act = four_conditional_rates(
            nw_rx_act, nw_adm, nw_rx_act, nw_adm, np.zeros_like(nw_adm),
            subject_ids=nw["subject_id"], n_boot=400, seed=42,
        )
        nw_rates_new = four_conditional_rates(
            nw_rx_new, nw_adm, nw_rx_new, nw_adm, np.zeros_like(nw_adm),
            subject_ids=nw["subject_id"], n_boot=200, seed=42,
        )
        nw_rates_sens = four_conditional_rates(
            nw_rx_act, nw_adm_sens, nw_rx_act, nw_adm_sens, np.zeros_like(nw_adm_sens),
            subject_ids=nw["subject_id"], n_boot=100, seed=42,
        )

        n_any_m4 = len(m4_hi) - st_summ["st0_unexposed"]
        p2_rows.append({
            "drug_key": dk,
            "role": ONT.drugs[dk].role,
            "m4_n_any_exposed": n_any_m4,
            "m4_n_rx_act24": int(m4_hi[f"{dk}_rx_act24"].sum()),
            "m4_n_rx_new24": int(m4_hi[f"{dk}_rx_new24"].sum()),
            "m4_n_admin24": int(m4_hi[f"{dk}_admin24"].sum()),
            "m4_n_unres_route24": int(m4_hi[f"{dk}_unres_rt24"].sum()),
            "m4_st1_co_obs": st_summ["st1_co_observed"],
            "m4_st2a_explicit_ng": st_summ["st2a_rx_explicit_ng"],
            "m4_st2b_no_admin_doc": st_summ["st2b_rx_no_admin_doc"],
            "m4_st3_admin_upstream_ord": st_summ["st3_admin_upstream_order"],
            "m4_st4_admin_no_ord": st_summ["st4_admin_no_order"],
            "m4_st5a_pyxis_only": st_summ["st5a_pyxis_only"],
            "m4_st5b_upstream_only": st_summ["st5b_upstream_order_only"],
            "m4_r1_rx_not_given_act": round(100 * rates_act["r1_rx_not_given"], 2),
            "m4_r1_ci_lo": round(100 * rates_act["r1_rx_not_given_ci_lo"], 2),
            "m4_r1_ci_hi": round(100 * rates_act["r1_rx_not_given_ci_hi"], 2),
            "m4_r2_admin_no_rx_act": round(100 * rates_act["r2_admin_missing_rx"], 2),
            "m4_r2_ci_lo": round(100 * rates_act["r2_admin_missing_rx_ci_lo"], 2),
            "m4_r2_ci_hi": round(100 * rates_act["r2_admin_missing_rx_ci_hi"], 2),
            "m4_r2_admin_no_rx_new": round(100 * rates_new["r2_admin_missing_rx"], 2),
            "m4_r3_missing_rx_has_ord": round(100 * rates_act["r3_missing_rx_has_order"], 2) if np.isfinite(rates_act["r3_missing_rx_has_order"]) else np.nan,
            "m4_r4_emar_absent_given_icu": round(100 * rates_act["r4_emar_absent_given_icu"], 2) if np.isfinite(rates_act["r4_emar_absent_given_icu"]) else np.nan,
            "m4_icu_share_of_admin": round(100 * rates_act["icu_share_of_admin"], 2) if np.isfinite(rates_act["icu_share_of_admin"]) else np.nan,
            "nw_n_rx_act24": int(nw_rx_act.sum()),
            "nw_n_admin24": int(nw_adm.sum()),
            "nw_admin_applied_any": int(nw[f"{dk}_admin24_applied_any"].sum()),
            "nw_admin_confirmed_any": int(nw[f"{dk}_admin24_confirmed_any"].sum()),
            "nw_r1_rx_not_given_act": round(100 * nw_rates_act["r1_rx_not_given"], 2) if np.isfinite(nw_rates_act["r1_rx_not_given"]) else np.nan,
            "nw_r2_admin_no_rx_act": round(100 * nw_rates_act["r2_admin_missing_rx"], 2) if np.isfinite(nw_rates_act["r2_admin_missing_rx"]) else np.nan,
            "nw_r2_admin_no_rx_new": round(100 * nw_rates_new["r2_admin_missing_rx"], 2) if np.isfinite(nw_rates_new["r2_admin_missing_rx"]) else np.nan,
            "nw_r1_incl_confirmed_sens": round(100 * nw_rates_sens["r1_rx_not_given"], 2) if np.isfinite(nw_rates_sens["r1_rx_not_given"]) else np.nan,
            "nw_r2_incl_confirmed_sens": round(100 * nw_rates_sens["r2_admin_missing_rx"], 2) if np.isfinite(nw_rates_sens["r2_admin_missing_rx"]) else np.nan,
        })

        # 2. Head-to-Head 5-Paradigm Extraction Benchmark on MIMIC-IV high-eMAR (reference = P5 rx2mar v2.0 A*)
        p5 = build_five_extraction_paradigms(
            rx_new_start=m4_hi[f"{dk}_rx_new24"],
            rx_active=m4_hi[f"{dk}_rx_act24"],
            icu_inputevents=m4_hi[f"{dk}_icu24"],
            emar_any_raw=m4_hi[f"{dk}_emar_raw24"],
            emar_clean_given=m4_hi[f"{dk}_emar_cln24"],
        )
        y_ref = p5["P5_rx2mar_reconciled"].to_numpy()
        for pcol in ["P1_rx_new_start", "P2_rx_plus_icu", "P3_raw_emar_unclean", "P4_clean_emar_only", "P5_rx2mar_reconciled"]:
            cm = exposure_confusion_metrics(y_ref, p5[pcol].to_numpy(), subject_ids=m4_hi["subject_id"], n_boot=200, seed=42)
            p5_bench_rows.append({
                "drug_key": dk,
                "paradigm": pcol,
                "n_exposed": cm["n_proxy"],
                "prev_pct": round(100 * cm["prev_proxy"], 2),
                "fp": cm["fp"],
                "fn": cm["fn"],
                "sensitivity": round(100 * cm["sensitivity"], 2),
                "specificity": round(100 * cm["specificity"], 2),
                "ppv": round(100 * cm["ppv"], 2),
                "npv": round(100 * cm["npv"], 2),
                "kappa": round(cm["cohen_kappa"], 4),
            })

    df_p2 = pd.DataFrame(p2_rows)
    df_p5 = pd.DataFrame(p5_bench_rows)
    df_p2.to_csv(OUT / "table_p2_showcase_5states_and_4rates.csv", index=False)
    df_p5.to_csv(OUT / "table_p2_five_paradigm_benchmark.csv", index=False)
    print("\n=== SHOWCASE 5-STATE & 4-RATE SUMMARY (MIMIC-IV & NWICU) ===")
    print(df_p2[["drug_key", "m4_n_rx_act24", "m4_n_admin24", "m4_r1_rx_not_given_act", "m4_r2_admin_no_rx_act", "m4_r3_missing_rx_has_ord", "m4_r4_emar_absent_given_icu", "nw_r1_rx_not_given_act", "nw_r2_admin_no_rx_act", "nw_r2_admin_no_rx_new"]].to_string(index=False))

    print("\n=== 5-PARADIGM BENCHMARK HIGHLIGHTS (Insulin, MgSO4, Pip-Tazo, KCl) ===")
    sub5 = df_p5[df_p5["drug_key"].isin(["insulin", "magnesium_sulfate_iv", "piperacillin_tazobactam", "potassium_chloride_replacement"])]
    print(sub5[["drug_key", "paradigm", "n_exposed", "fp", "fn", "sensitivity", "ppv", "kappa"]].to_string(index=False))

    # 3. Build unified v2.1.2 full-formulary atlas 1-to-1 from the canonical 5-layer L1-cleaned scanner (`v2_20`)!
    #    Guarantees zero row-count drift between `table_p2_adjudicated_formulary_atlas.csv` and `formulary_5layer_all_drugs.csv`.
    f5_path = OUT / "formulary_5layer_all_drugs.csv"
    assert f5_path.exists(), f"Run scripts/v2_20_full_formulary_5layer_audit.py first to produce {f5_path}"
    f5 = pd.read_csv(f5_path)
    assert f5["clean_tok"].is_unique, "clean_tok must be strictly unique in formulary_5layer_all_drugs.csv!"
    f_cln = pd.DataFrame({
        "clean_tok": f5["clean_tok"],
        "n_adm_any": f5["m4_n_adm_any"].astype(int),
        "n_pat_any": f5["m4_n_pat_any"].astype(int),
        "n_adm_rx_act": f5["m4_n_adm_rx_act"].astype(int),
        "n_pat_rx_act": f5["m4_n_pat_rx_act"].astype(int),
        "n_adm_admin": f5["m4_n_adm_admin"].astype(int),
        "n_pat_admin": f5["m4_n_pat_admin"].astype(int),
        "n_adm_11": f5["m4_n_adm_11"].astype(int),
        "n_adm_10": f5["m4_n_adm_10"].astype(int),
        "n_adm_01": f5["m4_n_adm_01"].astype(int),
        "n_adm_icu": f5["m4_n_adm_icu"].astype(int),
        "n_adm_icu_no_emar": f5["m4_n_adm_icu_no_emar"].astype(int),
        "min_pat_den": f5["m4_min_pat_den"].astype(int),
        "rx_not_given_pct": f5["m4_r1_pct"],
        "admin_missing_rx_pct": f5["m4_r2_pct"],
        "icu_share_of_admin_pct": np.where(f5["m4_n_adm_admin"] > 0, np.round(100.0 * f5["m4_n_adm_icu"] / f5["m4_n_adm_admin"], 2), np.nan),
        "r4_emar_absent_given_icu_pct": f5["m4_r4_pct"],
        "atlas_build_version": "2.1.2_canonical_5layer_unified",
    })
    f_cln.to_csv(OUT / "table_p2_adjudicated_formulary_atlas.csv", index=False)
    print(f"  Unified v2.1.2 formulary atlas (1-to-1 with 5-layer L1 scanner): {len(f_cln):,} unique clean tokens "
          f"(>=1,068 pats: {int((f_cln['min_pat_den']>=1068).sum())}, >=385 pats: {int((f_cln['min_pat_den']>=385).sum())})", flush=True)

    # 3B. Write explicit row-by-row Ultra-Flagship Journal Sub-Audit Adjudication Log (15 candidates -> 13 included!)
    lit_dir = ROOT / "outputs" / "literature_v2"
    fl_path = lit_dir / "flagship_15_verified.csv"
    if fl_path.exists():
        fl = pd.read_csv(fl_path)
        adj_rows = []
        for r in fl.itertuples():
            if r.pmcid == "PMC13756920":
                inc, excl, emar_status = 0, "Excluded: Chinese PIC pediatric DB (only cites MIMIC-IV in Discussion)", "N/A (excluded)"
            elif r.pmcid == "PMC13190338":
                inc, excl, emar_status = 0, "Excluded: DrugGPT LLM drug-text benchmark (not inpatient medication-exposure cohort; repo 404)", "N/A (excluded)"
            elif r.pmcid == "PMC11882742":
                inc, excl, emar_status = 1, "", "No explicit emar table named; ambiguous prose phrase 'medication administration records' (2011-2016 CXR cohort)"
            else:
                inc, excl, emar_status = 1, "", "No explicit emar table evidence in full text or public code"
            adj_rows.append({
                "pmcid": r.pmcid, "journal": r.journal, "pub_year": r.pub_year, "title": r.title,
                "included_in_flagship_denominator": inc, "exclusion_reason": excl,
                "explicit_emar_table_evidence": 0 if inc == 1 else np.nan,
                "ambiguous_mar_prose_mention": 1 if r.pmcid == "PMC11882742" else (0 if inc == 1 else np.nan),
                "adjudication_note": emar_status,
                "github_urls": r.github_urls if pd.notna(r.github_urls) else "",
            })
        pd.DataFrame(adj_rows).to_csv(lit_dir / "flagship_adjudication_log.csv", index=False)
        print(f"  Saved row-by-row flagship_adjudication_log.csv (15 candidates -> {sum(x['included_in_flagship_denominator'] for x in adj_rows)} included)", flush=True)

    # 4. Save clean 8-Toolkit Ecosystem Benchmark Matrix (all pinned to live-verified 40-char Commit SHAs)
    toolkits = [
        {"tool": "MIT-LCP/mimic-code", "venue": "Sci Data / JAMIA", "commit_sha": "e3e0310d9ad49dfba7947f630a55e4c7fdfa68f2", "default_med_source": "prescriptions (abx/acei/nsaid) + inputevents (vasopressors)", "reads_emar_in_med_concepts": "No (loader only)", "filters_emar_event_txt": "No", "active_order_intervals": "No", "route_isolation_and_carrier_guard": "Partial", "qba_for_order_only_ehrs": "No"},
        {"tool": "OHDSI/MIMIC (OMOP CDM)", "venue": "JAMIA / OHDSI", "commit_sha": "d209ed37bcc533a69923dfd413fb15d53a6dad58", "default_med_source": "prescriptions + pharmacy (explicit Rx provenance)", "reads_emar_in_med_concepts": "No", "filters_emar_event_txt": "No", "active_order_intervals": "Yes (era)", "route_isolation_and_carrier_guard": "Partial", "qba_for_order_only_ehrs": "No"},
        {"tool": "eth-mds/ricu", "venue": "GigaScience", "commit_sha": "c0efac720dbe72caaf63b361b6978a24383835bf", "default_med_source": "prescriptions + inputevents (concept-dict.json)", "reads_emar_in_med_concepts": "No (registered only)", "filters_emar_event_txt": "No", "active_order_intervals": "No", "route_isolation_and_carrier_guard": "Partial", "qba_for_order_only_ehrs": "No"},
        {"tool": "rvandewater/YAIB-cohorts", "venue": "ICLR 2024", "commit_sha": "74ac699f5d4117613f9c48bdc4e0852099c42e19", "default_med_source": "inputevents (ricu-extensions concept-dict)", "reads_emar_in_med_concepts": "No", "filters_emar_event_txt": "No", "active_order_intervals": "No", "route_isolation_and_carrier_guard": "ICU infusions only", "qba_for_order_only_ehrs": "No"},
        {"tool": "sunlabuiuc/PyHealth", "venue": "KDD / Nature eco.", "commit_sha": "a313d7054eb6d7c3102ea3ba0d3413efd1734a0d", "default_med_source": "prescriptions + inputevents (default mimic4)", "reads_emar_in_med_concepts": "Optional sub-config only", "filters_emar_event_txt": "No", "active_order_intervals": "No", "route_isolation_and_carrier_guard": "No", "qba_for_order_only_ehrs": "No"},
        {"tool": "MIMIC-IV-Data-Pipeline", "venue": "ACM CHIL", "commit_sha": "338e17981ec1579f0f8c7dc5501752dbf851a1da", "default_med_source": "prescriptions + inputevents", "reads_emar_in_med_concepts": "No", "filters_emar_event_txt": "No", "active_order_intervals": "No", "route_isolation_and_carrier_guard": "No", "qba_for_order_only_ehrs": "No"},
        {"tool": "CLIF-MIMIC", "venue": "ICM / Multi-ICU", "commit_sha": "afc89f0f548b31401bc2cdaf7073094c93b29aa2", "default_med_source": "inputevents (longitudinal ICU continuous admin)", "reads_emar_in_med_concepts": "No (ICU focus)", "filters_emar_event_txt": "N/A (ICU only)", "active_order_intervals": "ICU episodes", "route_isolation_and_carrier_guard": "ICU infusions", "qba_for_order_only_ehrs": "No"},
        {"tool": "MIMIC_IV_MEDS", "venue": "NeurIPS/MLHC eco.", "commit_sha": "e86c2ba05a0f3901a8d37131d09ab7ab0bc1d52f", "default_med_source": "Raw event stream (incl. uncleaned Not Given)", "reads_emar_in_med_concepts": "Raw uncleaned stream", "filters_emar_event_txt": "No (left to user)", "active_order_intervals": "No", "route_isolation_and_carrier_guard": "No", "qba_for_order_only_ehrs": "No"},
        {"tool": "rx2mar v2.1.2 (Ours)", "venue": "Proposed Plugin", "commit_sha": "v2.1.2", "default_med_source": "6-table lifecycle (POE/Pharm/Rx/eMAR/ICU/Pyxis)", "reads_emar_in_med_concepts": "Yes (operational A*)", "filters_emar_event_txt": "Yes (validated taxonomy)", "active_order_intervals": "Yes (new vs active, excl inverted)", "route_isolation_and_carrier_guard": "Yes (5-layer L1-L5 + Dual-Track)", "qba_for_order_only_ehrs": "Yes (4 QBA + tipping-point)"},
    ]
    pd.DataFrame(toolkits).to_csv(OUT / "table_p1_8toolkits_matrix.csv", index=False)
    print(f"[Pillar 2 v2] Done in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
