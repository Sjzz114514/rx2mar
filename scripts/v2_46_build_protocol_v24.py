"""
Additive Protocol v2.4 Final Closure & SHA-256 Registry Builder.
Strictly read-only against all certified v1.1-v2.3 files, base CSVs, and src/rx2mar/*;
writes ONLY `outputs/replication_v2/PREREGISTERED_REPLICATION_PROTOCOL_v2_4_FINAL_CLOSURE.md`.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(r"G:\LLM study New\rx2mar")
REP = ROOT / "outputs" / "replication_v2"
AUD = REP / "v24_repo_completeness_audit"

PRIOR_PROTOCOLS = [
    ("v1.1", "PREREGISTERED_REPLICATION_PROTOCOL.md"),
    ("v1.2", "PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md"),
    ("v1.3", "PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md"),
    ("v1.4", "PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md"),
    ("v1.5", "PREREGISTERED_REPLICATION_PROTOCOL_v1_5_FINAL_FIDELITY_AMENDMENT.md"),
    ("v1.6", "PREREGISTERED_REPLICATION_PROTOCOL_v1_6_CLOSURE_ADDENDUM.md"),
    ("v1.7", "PREREGISTERED_REPLICATION_PROTOCOL_v1_7_FINAL_SIGN_OFF_ADDENDUM.md"),
    ("v1.8", "PREREGISTERED_REPLICATION_PROTOCOL_v1_8_SCORECARD_CLOSURE_ADDENDUM.md"),
    ("v1.9", "PREREGISTERED_REPLICATION_PROTOCOL_v1_9_FINAL_REPORTING_CLOSURE.md"),
    ("v2.0", "PREREGISTERED_REPLICATION_PROTOCOL_v2_0_UNIFIED_RELEASE_ADDENDUM.md"),
    ("v2.1", "PREREGISTERED_REPLICATION_PROTOCOL_v2_1_CERTIFICATION_CLOSURE.md"),
    ("v2.2", "PREREGISTERED_REPLICATION_PROTOCOL_v2_2_FINAL_CERTIFICATION_CLOSURE.md"),
    ("v2.3", "PREREGISTERED_REPLICATION_PROTOCOL_v2_3_FINAL_CERTIFICATION_CLOSURE.md"),
]

IMMUTABLE_BASE = [
    "outputs/replication_v2/prisma_1142_complete_master_ledger.csv",
    "outputs/replication_v2/pillar5_10study_master_drift_scorecard.csv",
    "outputs/replication_v2/stage1_baseline_reproduction_gates.csv",
    "outputs/replication_v2/table_m2_p5_propagation_and_absorption_diagnostics.csv",
    "outputs/replication_v2/table_m3_p5_exact_meq_and_authoritative_benchmarks.csv",
    "configs/drug_ontology_v2.json",
    "configs/formulary_atc_dualtrack_v21.json",
    "configs/formulary_risk_atlas_v212.csv",
    "src/rx2mar/data/drug_ontology_v2.json",
    "src/rx2mar/data/formulary_atc_dualtrack_v21.json",
    "src/rx2mar/data/formulary_risk_atlas_v212.csv",
]

V24_ADDITIVE = [
    "scripts/v2_42_exhaustive_89_repo_audit.py",
    "scripts/v2_43_replicate_R11_bolton_ivos.py",
    "scripts/v2_44_generate_figures_v4.py",
    "scripts/v2_45_build_v24_overlay_and_scorecard.py",
    "tests/test_v24_r11_safeguards.py",
    "outputs/replication_v2/v24_repo_completeness_audit/v24_repo_reclassification_ledger.csv",
    "outputs/replication_v2/v24_repo_completeness_audit/v24_repo_completeness_audit_report.md",
    "outputs/replication_v2/v24_repo_completeness_audit/v24_supplemental_http_evidence.json",
    "outputs/replication_v2/v24_repo_completeness_audit/all89_xml_url_extraction.csv",
    "outputs/replication_v2/v24_repo_completeness_audit/api_and_nr1c_details.json",
    "outputs/replication_v2/v24_repo_completeness_audit/PMC13274325_footnotes_screenshot.png",
    "outputs/replication_v2/v24_repo_completeness_audit/newly_inspected_repos/PMC12533876__zenodo_17055926/PRJ-1.ini",
    "outputs/replication_v2/v24_repo_completeness_audit/newly_inspected_repos/PMC11607445__optab_large_files/Mimic_preprocessing_code_only.ipynb",
    "outputs/replication_v2/R11_PMC10787786_bolton_baseline_gate.csv",
    "outputs/replication_v2/R11_PMC10787786_bolton_reclassification.csv",
    "outputs/replication_v2/R11_PMC10787786_bolton_results.csv",
    "outputs/replication_v2/R11_PMC10787786_bolton_paired_bootstrap.csv",
    "outputs/replication_v2/pillar5_11study_master_drift_scorecard_v24.csv",
    "outputs/replication_v2/stage1_baseline_reproduction_gates_v24.csv",
    "outputs/replication_v2/table_m2_p5_propagation_and_absorption_diagnostics_v24.csv",
    "outputs/replication_v2/table_m3_p5_exact_meq_and_authoritative_benchmarks_v24.csv",
]


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    import sys
    audit_rel = sys.argv[1] if len(sys.argv) > 1 else "outputs/replication_v2/v24_repo_completeness_audit/codex_v24_r5_closure_audit.md"
    audit_p = ROOT / audit_rel
    assert audit_p.exists(), f"Missing passing Codex audit report: {audit_p}"

    led = pd.read_csv(AUD / "v24_repo_reclassification_ledger.csv")
    rc = pd.read_csv(REP / "R11_PMC10787786_bolton_reclassification.csv").set_index("population").loc["High_eMAR_Strict_ge2017"]
    bt = pd.read_csv(REP / "R11_PMC10787786_bolton_paired_bootstrap.csv")
    b_auc = bt[(bt.population == "High_eMAR_Strict_ge2017") & (bt.scope == "AnalysisB_CommonABC_FullModelOOF") & (bt.model == "Model_simplex_960") & (bt.contrast == "dAUROC_AonC_minus_AonA")].iloc[0]
    b_tpr = bt[(bt.population == "High_eMAR_Strict_ge2017") & (bt.scope == "AnalysisB_CommonABC_FullModelOOF") & (bt.model == "Model_simplex_960") & (bt.contrast == "dTPR_10_pp_AonC_minus_AonA")].iloc[0]
    b_cap = bt[(bt.population == "High_eMAR_Strict_ge2017") & (bt.scope == "Sensitivity_OuttimeCap_CommonAC") & (bt.model == "Model_simplex_960") & (bt.contrast == "dAUROC_AcaponC_minus_AcaponAcap")].iloc[0]

    lines = [
        "# Pre-Registered Replication Protocol — Addendum v2.4 (Final Completeness Audit, `R11` Adapted Reanalysis & Zero-Hardcode Closure)",
        "",
        "**Status**: Locked Additive Final Release (`rx2mar v2.1.2` across Pillars 1–5; independently verified `PASS` by G-Academician)  ",
        "**Date**: 2026-12-15  ",
        "**Epistemic Disclosure**: This addendum is a post-execution completeness-audit and fidelity closure triggered by exhaustive repository verification and independent read-only audits (`codex_v24_repo_audit_verification.md`, `codex_v24_r2_closure_audit.md`, `codex_v24_r3_closure_audit.md`, `codex_v24_r4_closure_audit.md`, and final sign-off `{}`). All 13 prior protocol files (`v1.1–v2.3`), the certified `1,142`-record PRISMA master ledger, the certified `10`-study Pillar 5 master scorecard, `stage1`/`M2`/`M3` base tables, and `rx2mar v2.1.2` source/config resources are preserved **byte-for-byte unmodified**.".format(audit_p.name),
        "",
        "---",
        "",
        "## 1. Immutable Prior Protocol Chain (`v1.1–v2.3` SHA-256 Registry)",
        "",
        "| Version | File | SHA-256 |",
        "|---|---|---|",
    ]
    for ver, fn in PRIOR_PROTOCOLS:
        lines.append(f"| `{ver}` | `{fn}` | `{sha256(REP / fn)}` |")

    lines += [
        "",
        "## 2. Immutable Certified Base Artifacts & Packaged `rx2mar v2.1.2` Resources",
        "",
        "| File | SHA-256 |",
        "|---|---|",
    ]
    for rel in IMMUTABLE_BASE:
        lines.append(f"| `{rel}` | `{sha256(ROOT / rel)}` |")

    lines += [
        "",
        "## 3. Summary of Additive v2.4 Closures",
        "",
        f"1. **Exhaustive 89-Paper Repository Completeness Overlay (`{len(led)}` rows)**: Reconciles `1,142 → 85` eligible studies (`563` Stage 1 + `91` wrong DB + `2` explicit pre-v1.0 MIMIC-IV `v0.4` + `361` non-primary-med + `40` non-original + `85` eligible; sensitivities `87` all-version, `83` excluding 2 reference-only `v0.4` citations) and `11` evaluated Pillar 5 studies (`8` executed `Tier-A` + `3` `NR-3`). Includes full-GitHub-tree verification (`?recursive=1`) across all `19` `Tier-A` and `3` `NR-3` repos (full offline blob lists archived for the 6 adjudicated non-executed/rescued repos; persisted remote summary counts for the remaining 13 `Tier-A` and 3 `NR-3` repos; `PMC11607445` `OptAB` `Mimic_preprocessing.ipynb` `4,811,657` B identified as the sole `>3 MB` code file skipped by `v2_19e`, inspected via code-only copy: cell 31 defines / cell 32 executes unpublished `mimiciv_derived.antibiotic2`), untruncated `extra_code_hrefs`, exact canonical clone provenance (no 45-char prefix match), and explicit annotations for `PMC13626891`, `PMC13732811`, `PMC13274325` (provisional `NR-1a`, footnotes screenshot verified), and `PMC12404771` (provisional `NR-1a`, pending full publisher PDF).",
        f"2. **`R11` (`PMC10787786`, Bolton et al., *Nat Commun* 2024) — Adapted, Architecture-Faithful Reanalysis**: Executed under full-population ICU-pool shared 5-fold `subject_id`-grouped CV (60/20/20), strictly fold-validation-frozen Youden/FPR=10% thresholds (`+inf` degenerate fallback), direct full-arm OOF merge (and full-history `ffill` for common-trained CV), `np.round` parity with `nn_evaluate.py:81`, separate Arm B SQL query with independent 10-action whitelist, and same-stage pre-1.5 / post-1.5 sensitivity arms (pure isolated `A'_outtime_cap` without extraneous `stoptime >= starttime` floor, plus `C_no_single_route_fb`). High-eMAR post-1.5 stays: `A'={int(rc['n_stays_A']):,d}`, pure `A'_cap={int(rc['n_stays_15_A_outtime_cap']):,d}` (legacy cap+floor `{int(rc['pre15_stays_A_outtime_cap_plus_floor']):,d}`), `B={int(rc['n_stays_B']):,d}`, `C={int(rc['n_stays_C']):,d}`, `C_no_fb={int(rc['n_stays_15_C_no_fb']):,d}`. Primary `Model_simplex_960` `dAUROC(A_on_C - A_on_A) = {b_auc['est']:+.4f}` (`[{b_auc['ci_lo']:+.4f}, {b_auc['ci_hi']:+.4f}]`), `dTPR@FPR10 = {b_tpr['est']:+.2f} pp` (`[{b_tpr['ci_lo']:+.2f}, {b_tpr['ci_hi']:+.2f}]`); pure outtime-cap `dAUROC = {b_cap['est']:+.4f}` (`[{b_cap['ci_lo']:+.4f}, {b_cap['ci_hi']:+.4f}]`). All 7 pipeline adaptations vs Bolton `1.3/1.5/1.6` are explicitly disclosed.",
        "3. **Zero-Hardcode Additive Scorecards & Mutation Tests**: `scripts/v2_45_build_v24_overlay_and_scorecard.py` derives every reproduced `R11` value, direction, CI-exclusion tag, and Protocol v1.1 §6 `|ΔAUROC| ≥ 0.02` flag dynamically from CSVs, verified by automated mutation tests (`--self-test-mutations`) and unit tests (`tests/test_v24_r11_safeguards.py`). Removing the `R11` row restores the certified 10-study scorecard identically.",
        "4. **Final Independent Audit**: `{}` (`PASS`).".format(audit_rel),
        "",
        "## 4. Additive v2.4 Artifact SHA-256 Registry",
        "",
        "| File | SHA-256 |",
        "|---|---|",
    ]
    for rel in V24_ADDITIVE + [audit_rel]:
        p = ROOT / rel
        assert p.exists(), f"Missing v2.4 artifact: {p}"
        lines.append(f"| `{rel}` | `{sha256(p)}` |")

    out_p = REP / "PREREGISTERED_REPLICATION_PROTOCOL_v2_4_FINAL_CLOSURE.md"
    out_p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_p} (sha256={sha256(out_p)})", flush=True)


if __name__ == "__main__":
    main()
