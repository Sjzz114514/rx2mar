# Software Card and Formulary Atlas Datasheet: `rx2mar` v2.1.3

Prepared in accordance with transparent software, model-card, and dataset-datasheet documentation standards.

---

## 1. Software Identity and Architecture

- **Package Name and Version:** `rx2mar` v2.1.3 (Python ≥3.10; MIT license)
- **Repository:** `https://github.com/Sjzz114514/rx2mar` (70/70 automated `pytest` tests passing; 3 SHA-256-verified bundled configuration/atlas resources)
- **Core Purpose:** Drop-in upstream inpatient EHR medication exposure reconciliation and ascertainment quality-control (QC) layer sitting ahead of observational regression, target trial emulation, or clinical machine-learning pipelines.
- **Supported Backends:** MIMIC-IV v3.1 (PostgreSQL; 8 clinical tables + `d_items` and `edstays`, optional `mimiciv_ed.pyxis`), NWICU v0.1.0 (local CSV/gz; 2 medication tables, `Applied`-only eMAR default), and generic in-memory pandas DataFrames.
- **3-Tier Output Contract:**
  - **Tier 1 (Full):** Multichannel execution and as-of route reconciliation (`events` and `cohort_exp` 4-category/5-state exposure tables).
  - **Tier 2 (Full):** Carried-in active order vs within-window onset timing and sequence metadata.
  - **Tier 3 (Guardrail Only):** Raw `(dose_val, dose_unit)` preservation and multi-row `dose_conflict_flag` without universal milligram-equivalent conversion.

---

## 2. Intended Use and Out-of-Scope Boundaries

- **Intended Use:**
  1. Pre-modeling formulary triage (`screen_drug_risk`) using the offline 708-drug atlas.
  2. Status-cleaned, multichannel inpatient medication extraction (`extract_events`, `reconcile_cohort`) with era, quarantine, route, and exit guardrails.
  3. Cohort-level ascertainment QC reporting (`audit_exposure`: `p_pos`, *r*1, *r*2, Cohen κ, raw/resolved route QC tier, calendar-era warning, and exploratory patient-clustered residual diagnostics).
  4. Secondary tipping-point sensitivity analysis (`rx2mar.qba`) strictly as sensitivity bounds when administration logs do not exist.
- **Explicit Out-of-Scope Uses (Do Not Use For):**
  - Direct bedside clinical decision-making or real-time EHR order-entry alerting (research-oriented retrospective ascertainment framework only).
  - Replacing hospital-specific local calibration with transported MIMIC-IV absolute discordance rates.
  - Assuming `rx2mar` produces universal milligram-equivalent or rate-prorated dose totals across heterogeneous multi-component infusions.
  - Treating `rx2mar.qba` as a substitute for direct eMAR reconciliation when administration logs are available.

---

## 3. Bundled 708-Drug Formulary Risk Atlas Datasheet

- **Source Provenance and Governance:** Derived strictly from aggregate counts on deidentified PhysioNet MIMIC-IV v3.1 (`152,394` post-rollout adult admissions, `adm_yr_lo ≥ 2017`, `[-6, 24)`-h window; inclusive exit ≥24 h) with partial cross-vendor NWICU v0.1.0 matching (`340` *r*1-matched and `333` *r*2-matched entries across `56,492` admissions). Contains **zero** patient-level records.
- **Curation and Quarantine:** Starting from 728 initial standardized formulary entries, 20 nontherapeutic items (12 flush/catheter-lock/dialysate/circuit items, 4 blinded study-drug placeholders, 4 non-drug placeholders) were quarantined at Stage 1, yielding **708 adjudicated entries** across 541 unique parent ingredients (`270` high-precision Tier 1–2 entries with *N*≥385 unique patients per denominator; `438` descriptive Tier-3 entries).
- **Route Provenance:** 213 multi-route entries remain native-only; 467 single-route entries receive transparent Track 2A completion; 28 entries carry opt-in default-off clinical priors; 442/708 entries retain nonzero residual unresolved route shares flagged explicitly.
- **Known Limitations and Subgroup Caveats:**
  - Derived from 2 US academic health systems (BIDMC/MIMIC-IV and Northwestern/NWICU); cross-vendor validation confirmed rank transfer (*r*1 ρ=0.52, *r*2 ρ=0.47; unseen entries ρ=0.33 and 0.48; *P*<.001) but low/negative out-of-sample *R*² (0.13 and −1.05), requiring local recalibration of absolute rates.
  - Low overall discordance does not guarantee zero bias under outcome-differential misclassification (eg, therapeutic IV heparin: *r*1=2.62%, ΔRD=−0.83 pp).
  - In the public Python API, `exit_col` defaults to `None` and era checks emit warnings rather than silently dropping rows, allowing users to inspect pre-rollout stays explicitly; primary manuscript analyses enforce both `adm_yr_lo ≥ 2017` and `≤ min(dischtime, deathtime)`.

---

## 4. Recommended Monitoring and ETL Plausibility Probes

Before onboarding any new EHR vendor extract or database release, maintainers should run 4 automated checks:
1. **Exact `:00:00` timestamp clustering share** by `event_txt` status (flags batch-scheduled placeholders such as NWICU `Confirmed` at 83.19% vs `Applied` at 2.73%).
2. **Post-stop, postdischarge, post–expired discharge, and post-`deathtime` shares** by status label.
3. **Calendar-era eMAR rollout coverage** per admission year (preventing silent pre-rollout exposure loss).
4. **Channel-silo blind spots (*r*4)** measuring ICU-pump or ED-cabinet administrations absent from `emar`.
