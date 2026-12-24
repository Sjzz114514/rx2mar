# Software Card and Formulary Atlas Datasheet: `rx2mar` v2.1.4

Prepared in accordance with transparent software, model-card, and dataset-datasheet documentation standards.

---

## 1. Software Identity, Provenance, and Architecture

- **Package Name and Release Provenance:** `rx2mar` v2.1.4 (Python ≥3.10; MIT license). Analytical warehouses (`2.1.2_canonical_5layer_unified`) were built under `v2.1.2`; `v2.1.4` added implementation safeguards (Layer-1 quarantine expansion, NWICU linked-prescription quarantine propagation, symmetric query normalization, permutation-invariant duplicate `(id, drug, emar_id, emar_seq)` header-conflict reduction across DataFrame and NWICU CSV backends including blank-string/conflicting `pharmacy_id` and `has_upstream_order` checks [PostgreSQL aggregates `emar_detail` by `(emar_id, emar_seq)`], inverted in-memory pharmacy exclusion, consistent `missing_icu_endtime="point"` handling, vendor timestamp-semantics auditing via `audit_timestamp_semantics()`, runtime SHA-256 verification via `verify_bundled_assets()`, analytic-extrema QBA root finding with exact Jeffreys Beta sparse-stratum sampling, timestamped external-baseline 48-h KDIGO AKI handling, ANCOVA estimability/leverage checks, aligned-Series/DataFrame validation, and `formulary_risk_atlas_v214.csv` separating native, post-Track-2A, and post-prior unresolved routes across both databases and correcting `acetylcysteine` to a Red QC badge). Core reusable `pip install rx2mar` primitives are separated from companion `scripts/v2_*.py` manuscript replication pipelines (`pip install -e ".[replication]"`), and full raw-table warehouse rebuilds (`v2_10a`/`v2_10b`/`v2_20`/`v2_40`, including `v2_10a`'s historical `MIN(entertime/starttime)` + `MAX(route)` aggregation per `pharmacy_id`) require local PhysioNet databases and local adjudication inputs (detailed in Supplementary Note 1).
- **Repository:** `https://github.com/Sjzz114514/rx2mar` (81 standalone / 82 archival passing `pytest` tests; 3 runtime SHA-256-verified bundled configuration/atlas resources).
- **Core Purpose:** Drop-in upstream inpatient EHR medication exposure reconciliation and ascertainment quality-control (QC) layer sitting ahead of observational regression, target trial emulation, or clinical machine-learning pipelines.
- **Supported Backends:** MIMIC-IV v3.1 (PostgreSQL; 8 clinical tables + `d_items` and `edstays`, optional `mimiciv_ed.pyxis`), NWICU v0.1.0 (local CSV/gz; 2 medication tables, `Applied`-only eMAR default), and generic in-memory pandas DataFrames.
- **Three-Tier Output Contract:**
  - **Tier 1 (Reconciled):** Multichannel execution and as-of route reconciliation (`events` and `cohort_exp` 4-category/5-state exposure tables).
  - **Tier 2 (Reconciled):** Carried-in active order vs within-window onset timing and sequence metadata.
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
- **Curation and Quarantine:** Starting from 728 initial standardized formulary entries, 20 nontherapeutic items (12 flush/catheter-lock/dialysate/circuit items, 4 blinded study-drug placeholders, 4 non-drug placeholders) were quarantined at Stage 1, yielding **708 adjudicated entries** across 541 unique parent ingredients (`270` Tier 1–2 entries meeting the *N* ≥ 385 unique-patient denominator threshold across 240 parent-ingredient clusters; `438` descriptive Tier-3 entries).
- **Route Provenance (`formulary_risk_atlas_v214.csv`):** 213 multi-route entries remain native-only; 467 single-route entries receive transparent Track 2A completion; 28 entries carry opt-in default-off clinical priors targeting `parenteral_unspecified` (`Injection`) routes. Strictly matching `resolve_route_dual_track`, entries with nonzero unresolved routes fall from **442/708** native pre-completion to **190/708** post-Track-2A in MIMIC-IV (remaining **190/708** under opt-in Track 2B priors because MIMIC-IV unresolved entries are orphan routes rather than generic `Injection`) and from **48** native (47 post-Track-2A; 28 Red ≥20%) to **19** unresolved (4 Red ≥20%) under opt-in Track 2B priors in NWICU; `acetylcysteine` (71.54% NWICU orphan route, Track 1 native-only) carries a Red QC badge.
- **Known Limitations and Subgroup Caveats:**
  - Derived from 2 US academic health systems (BIDMC/MIMIC-IV and Northwestern/NWICU); cross-system validation showed moderate rank transfer (*N* ≥ 50 all matched: *r*1 ρ = 0.5227, *r*2 ρ = 0.4734; unseen entries ρ = 0.3291 and 0.4768; *P* < 0.001) but poor absolute out-of-sample *R*² (0.1269 and −1.0483), requiring local recalibration of absolute rates.
  - Low overall discordance does not guarantee negligible bias under outcome-differential misclassification (eg, therapeutic IV heparin: *r*1 = 2.62%, ΔRD = −0.83 pp).
  - In the public Python API, `exit_col` defaults to `None` and era checks emit warnings rather than silently dropping rows, allowing users to inspect pre-rollout stays explicitly; primary manuscript analyses enforce both `adm_yr_lo ≥ 2017` and `≤ min(dischtime, deathtime)`.

---

## 4. Recommended Monitoring and ETL Plausibility Probes

Before onboarding any new EHR vendor extract or database release, maintainers should run 4 automated checks:

1. **Exact `:00:00` timestamp clustering share** by `event_txt` status (flags batch-scheduled placeholders such as NWICU `Confirmed` at 83.19% vs `Applied` at 2.73%).
2. **Post-stop, postdischarge, post–expired discharge, and post-`deathtime` shares** by status label.
3. **Calendar-era eMAR rollout coverage** per admission year (preventing silent pre-rollout exposure loss).
4. **ICU-infusion channel blind spots (*r*4)** measuring ICU `inputevents` admissions absent from concurrent `emar`.
