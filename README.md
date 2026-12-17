# `rx2mar` (`v2.1.3`)

> **Research-oriented inpatient EHR medication exposure reconciliation & ascertainment auditing framework.**
> Across MIMIC-IV (PostgreSQL), NWICU (CSV/gz), and in-memory DataFrames, `rx2mar` reconciles fragmented order, pharmacy, barcode eMAR, ICU infusion pump, and ED dispensing records into structured multi-channel events, cohort-level exposure tables, and automated ascertainment QC cards—sitting directly upstream of Cox regression, causal inference, or clinical prediction pipelines.

```text
Traditional EHR pipeline:
  hosp.prescriptions (orders only) ────────────────────────────► Cohort / Cox / AIPW / ML
                                     ^ Ascertainment risks: PRN not given, held doses,
                                       missing ICU pumps, NWICU Confirmed slots, flushes

With rx2mar (drop-in upstream reconciliation & audit layer):
  Orders + Pharmacy + POE + Barcode eMAR + ICU Pumps + ED Pyxis
                    │
                    ▼  [ rx2mar ]
  1. Multi-Channel Event Table  (L1 quarantine, formulation-level L2 routes, exit-aware censoring)
  2. Cohort Exposure Table      (0/1 flags, carried-in vs within-window timing, 4-category states)
  3. Ascertainment & QC Card    (p_pos, r1/r2, kappa, calendar-era guard, raw/resolved route QC)
                    │
                    ▼
  Any downstream pipeline (mimic-code / R / Python / LightGBM / AIPW / PyHealth)
```

---

## Quickstart

### Step 0 — Instant Offline Formulary Discordance Screen (No Database Needed)
Screen medications against our descriptive **708-token MIMIC-IV formulary atlas** (with partial NWICU matching: 340 `r1`-matched, 333 `r2`-matched), reporting Cicchetti–Feinstein positive agreement (`p_pos`), directional `r1`/`r2`, per-hospital denominators, and prespecified operational triage heuristics:

```python
import rx2mar

# Look up specific drugs offline
rx2mar.screen_drug_risk(["heparin", "methylprednisolone", "clopidogrel", "haloperidol", "fentanyl"])

# List systemic drugs flagged >=20% same-direction discordance in BOTH MIMIC-IV and NWICU
# (uses stored atlas flags requiring minimum denominator support: 62 flagged entries)
rx2mar.screen_drug_risk(dual_hospital_same_dir_only=True, domain="Systemic_Therapeutic", top_n=15)
```

Or via CLI:
```bash
python -m rx2mar screen --drugs heparin,methylprednisolone,clopidogrel,haloperidol,fentanyl
python -m rx2mar screen --dual-hospital-same-dir --top 15
```

### Steps 1–3 — Extract, Reconcile, and Audit on Any Cohort & Landmark Window

```python
import rx2mar

# Connect to MIMIC-IV PostgreSQL (optional MIMIC-IV-ED is auto-skipped with a warning if absent) or local NWICU CSV directory
db = rx2mar.connect_mimic4("host=localhost port=5432 dbname=mimiciv user=postgres")
# db = rx2mar.connect_nwicu("path/to/nwicu/data")

# 1. Extract L1-cleaned, formulation-route-resolved events up to the 24h landmark (pre-outcome!)
drugs = ["heparin", "methylprednisolone", "furosemide"]
events = db.extract_events(
    cohort_df,                          # unique id_col (e.g. hadm_id or stay_id), hadm_col, index_col
    drugs=drugs,
    window=(-6, 24),                    # exposure window ends at 24h landmark (before 24-72h outcomes!)
    exit_col="exit_time",               # e.g., min(dischtime, deathtime); inclusive <= exit censoring (missing exits stay uncensored)
    route="iv",                         # optional route restriction (Track 2A single-route default)
)

# 2. Aggregate to cohort-level exposure (always pass explicit `drugs=` to preserve 0-event drugs)
cohort_exp = rx2mar.reconcile_cohort(
    cohort_df, events, drugs=drugs,
    detailed=False,                     # default 4-category: Concordant / Order_No_Observed_Admin /
)                                       #   Admin_No_Matched_Rx / Unexposed (detailed=True adds 5-state)

# 3. Automated Ascertainment & Exploratory Residual Diagnostic Card
qc_card = rx2mar.audit_exposure(
    cohort_exp,
    cohort_df=cohort_df,
    outcome_col="ev_hyperglu200_72",    # strict binary {0, 1} post-landmark outcome (24-72h)
    covariates=["age_at_adm", "is_male", "icu_before_6h", "base_glu"],
    subject_id_col="subject_id",        # patient-clustered sandwich SEs for residual diagnostics
    anchor_year_group_col="anchor_year_group",  # native MIMIC-IV shifted-year calendar derivation
    anchor_year_col="anchor_year",
    admittime_col="admittime",
)
```

Or via CLI (using explicit numeric `--window-start` / `--window-end`):
```bash
python -m rx2mar reconcile --db mimic4 --dsn "host=localhost dbname=mimiciv user=postgres" \
  --cohort my_cohort.csv --drugs heparin,methylprednisolone,furosemide \
  --window-start -6 --window-end 24 --exit-col exit_time --route iv --out ./rx2mar_out
```

---

## Output Contract & Honest Scope Boundaries

| Output | Key Fields | Notes & Scope Boundaries |
|---|---|---|
| **`events`** | `hadm_id` (or `stay_id`), `drug`, `source_clean_tok`, `channel`, `event_time`, `event_end_time`, `effective_event_end_time`, `rel_hr`, `within_window_start_hr`, `carried_in_before_window`, `route_raw`, `route_resolved`, `route_evidence_source`, `dose_val`, `dose_unit`, `dose_conflict_flag` | Multi-channel source records (not cross-channel deduplicated clinical episodes). Raw `event_end_time` and pump `dose_val` are preserved unprorated alongside clipped `effective_event_end_time`. Conflicting multi-row `emar_detail` doses/routes are flagged rather than lexicographically maximized. |
| **`cohort_exp`** | `rx_exposed`, `admin_exposed`, `reconciliation_state`, `first_rx_start_hr`, `first_within_window_rx_hr`, `carried_in_rx_order`, `first_verified_evidence_hr`, `n_admin_source_records`, `has_same_timestamp_cross_channel`, `first_admin_route`, `first_rx_route`, `observed_route_set`, `mixed_route`, optional `five_state_provenance` | Separates carried-in active orders from within-window evidence. Default observational states avoid claiming unobserved documentation equals non-treatment. |
| **`qc_card`** | `p_pos`, `r1_order_no_obs_admin_pct`, `r2_admin_no_matched_rx_pct`, `cohen_kappa` (`NaN` if undefined), `raw_route_unresolved_pct`, `resolved_route_unresolved_pct`, `any_event_unresolved_pct`, `route_qc_tier`, `era_coverage_warning`, optional `aug_cluster_joint_2df_p`, `aug_cluster_reduced_1cell_p`, & `residual_diagnostic_status` | Residual diagnostic is a model-dependent exploratory check (augmented patient-clustered logistic model `Y ~ Admin + Rx + Admin:Rx + X`), separating full 2-df joint tests from reduced 1-cell fallbacks; untestable or quasi-separated fits never report `"OK"`. |

- **No universal milligram-equivalent dose conversion** across all 708 drugs (unambiguous single-row doses are preserved; conflicting multi-component detail rows are flagged via `dose_conflict_flag`).
- **No silent clinical indication guessing** (Layer 4 clinical intent overlays remain explicit opt-in configs; Track 1 raw and Track 2A single-route rescue provenance are kept separate).
- **Order-only databases (e.g., eICU-CRD)** cannot directly recover bedside execution; `rx2mar.qba` provides secondary quantitative bias & tipping-point sensitivity tools only.
- **Interval & schema notes:** Intervals ending exactly at the lower window boundary count as overlapping (inclusive endpoint contact). The public engine treats missing `stoptime` as open-ended within the window (whereas the analytical warehouse helper `episodes.compute_active_order_flag` defaults to a 168-h cap). MIMIC-IV PostgreSQL uses 8 principal clinical tables plus `icu.d_items` and (when MIMIC-IV-ED is installed) `ed.edstays`. Legacy v1 `rx2mar.adapters` extractors were retired in `v2.1.3` (importable stubs redirect to `connect_mimic4` / `connect_nwicu`).

---

## Backend Capability Matrix

| Capability | MIMIC-IV PostgreSQL | NWICU CSV/gz | In-Memory DataFrames |
|---|:-:|:-:|:-:|
| Active prescriptions (cancelled-order guard) | Yes | Yes | Yes |
| Barcode eMAR given + explicit `Not Given` | Yes | Yes (`Applied` primary, `Confirmed` excluded by default) | Yes |
| Causal as-of order route inheritance | Yes (POE + Pharmacy, `COALESCE(entertime, starttime)`) | Yes (`prescriptions` via `hadm_id` + `pharmacy_id`, `starttime <= charttime`, cancelled excluded) | Yes (`prescriptions` and/or `pharmacy=`, cancelled excluded) |
| ICU infusion pumps (`icu.inputevents`) | Yes | N/A (single hospital eMAR) | Optional (`inputevents=`) |
| ED dispensing provenance (`ed.pyxis`) | Optional (`mimiciv_ed`; auto-skipped if absent) | N/A | Optional (`ed_pyxis=`) |
| Full 5-state provenance (`S1`–`S5b`) | Yes (POE + Pharmacy + Pyxis) | Partial (`S1`, `S2a`, `S2b`, `S3`/`S4`; no separate Pyxis/POE) | Yes (when optional tables supplied) |

---

## Installation & Verification
```bash
pip install -e ".[dev]"
pytest tests/ -v
```
