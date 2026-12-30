# Software Card and 708-Entry Formulary Risk Atlas Datasheet: `rx2mar` v2.1.4

Prepared in accordance with transparent software-card and dataset-datasheet documentation standards for *Unreconciled medication orders and unverified eMAR pipelines distort clinical AI and EHR studies*.

---

## 1. Software Identity and Architecture

- **Package & License:** `rx2mar` v2.1.4 (Python ≥3.10; MIT license; `https://github.com/Sjzz114514/rx2mar`; 3 runtime SHA-256-verified bundled ontology, WHO ATC and route-resolution dictionary, and offline risk-atlas resources verified via `verify_bundled_assets()`).
- **Core Purpose:** Lightweight, drop-in upstream inpatient EHR medication reconciliation and ascertainment quality-control (QC) layer sitting ahead of observational regressions, target trial emulations, and clinical machine-learning pipelines.
- **Supported Backends:** MIMIC-IV v3.1 (PostgreSQL: 8 clinical tables plus `d_items` and `edstays`, optional `mimiciv_ed.pyxis`), NWICU v0.1.0 (local CSV/gz: 2 medication tables, `Applied`-only eMAR default), and generic in-memory pandas DataFrames.
- **Three-Tier Output Contract:**
  - **Tier 1 (Reconciled):** Multichannel execution and administration-aligned route reconciliation (`events` and 4-category/5-state `cohort_exp` exposure tables).
  - **Tier 2 (Reconciled):** Carried-in active order versus within-window onset timing and sequence metadata.
  - **Tier 3 (Guardrail Only):** Raw `(dose_val, dose_unit)` preservation and multi-row `dose_conflict_flag` without universal milligram-equivalent conversion.

---

## 2. Intended Use and Out-of-Scope Boundaries

- **Intended Use:**
  1. Pre-modeling formulary triage (`screen_drug_risk`) using the bundled offline 708-entry formulary risk atlas.
  2. Status-cleaned, multichannel inpatient medication extraction (`extract_events`, `reconcile_cohort`) with era, nontherapeutic quarantine, administration-aligned route, and exit-boundary safeguards.
  3. Automated vendor timestamp-semantics diagnostics (`audit_timestamp_semantics`) and cohort-level ascertainment QC (`audit_exposure`: `p_pos`, *r*1, *r*2, Cohen κ, route QC tier, and calendar-era warnings).
  4. Secondary tipping-point sensitivity scenarios (`rx2mar.qba`) when bedside administration logs are unavailable.
- **Out-of-Scope Uses (Do Not Use For):**
  - Direct bedside clinical decision-making or real-time EHR order-entry alerting (retrospective research framework only).
  - Substituting transported MIMIC-IV absolute discordance rates for hospital-specific local calibration.
  - Assuming universal milligram-equivalent or rate-prorated dose totals across heterogeneous multi-component infusions.
  - Using post hoc QBA as a substitute for direct multichannel reconciliation when administration logs exist.

---

## 3. Bundled 708-Entry Formulary Risk Atlas Datasheet

- **Provenance and Privacy:** Derived strictly from aggregate summary counts on HIPAA Safe Harbor–deidentified MIMIC-IV v3.1 (`152,394` post-rollout adult admissions, `adm_yr_lo ≥ 2017`, `[-6, 24)`-h window; inclusive exit ≥24 h) with partial cross-vendor NWICU v0.1.0 matching (`340` *r*1-matched and `333` *r*2-matched entries across `56,492` admissions). Contains **zero** patient-level records.
- **Curation and Route Resolution (`formulary_risk_atlas_v214.csv`):** From 728 initial standardized entries, 20 nontherapeutic items were removed during quarantine, yielding 708 adjudicated entries across 541 parent ingredients (270 Tier 1–2 entries with *N* ≥ 385 across 240 parent clusters; 438 descriptive Tier-3 entries). Across 708 entries, 213 multi-route entries remain native-only, 467 single-route entries receive transparent single-route completion, and 28 carry default-off optional clinical priors targeting generic parenteral routes—reducing entries with nonzero unresolved routes from 442/708 to 190/708 in MIMIC-IV and from 48 (47 after single-route completion) to 19 under optional priors in NWICU.
- **Key Caveats:** Derived from two US academic health systems; cross-system validation confirmed moderate rank transfer (*P* < 0.001) but poor absolute out-of-sample calibration, requiring local recalibration. Low average discordance does not guarantee negligible bias under outcome-differential misclassification (eg, therapeutic IV heparin: *r*1 = 2.62%, ΔRD = −0.83 pp). In the public API, `exit_col` defaults to `None` and era checks emit warnings to allow explicit inspection; primary manuscript analyses strictly enforce `adm_yr_lo ≥ 2017` and `≤ min(dischtime, deathtime)`.

---

## 4. Recommended Monitoring and ETL Plausibility Checks

Before onboarding a new EHR vendor extract or database version, pipelines should run four automated checks:

1. **Exact `:00:00` timestamp clustering** by `event_txt` status (detects batch-scheduled placeholders such as NWICU `Confirmed` at 83.2% vs `Applied` at 2.7%).
2. **Post-stop, postdischarge, post–expired discharge, and post-`deathtime` shares** by status label.
3. **Admission-year eMAR rollout coverage** to prevent silent pre-rollout exposure loss.
4. **ICU-infusion channel blind spots (*r*4)** quantifying ICU `inputevents` stays absent from clean `emar`.
