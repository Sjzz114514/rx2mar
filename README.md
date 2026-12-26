# `rx2mar` (`v2.1.4`)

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

## Installation

Install directly from this repository (Python ≥3.10; not published to PyPI):

```bash
git clone https://github.com/Sjzz114514/rx2mar.git
cd rx2mar
pip install -e ".[dev]"
pytest tests/ -v

# Optional full manuscript replication dependencies (PyTorch, LightGBM, pycatch22)
pip install -e ".[dev,replication]"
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

### Steps 1–3 — Self-Contained In-Memory Quickstart & Database Extraction

Run directly in memory without a database (or connect to MIMIC-IV PostgreSQL / local NWICU CSVs):

```python
import pandas as pd
import rx2mar

# Minimal self-contained synthetic cohort (no external DB needed)
cohort_df = pd.DataFrame({
    "hadm_id": [1, 2],
    "subject_id": [101, 102],
    "admittime": pd.to_datetime(["2020-01-01 00:00", "2020-01-02 00:00"]),
    "exit_time": pd.to_datetime(["2020-01-04 00:00", "2020-01-05 00:00"]),
    "in_high_emar_era": [1, 1],
})
prescriptions_df = pd.DataFrame({
    "hadm_id": [1, 2],
    "pharmacy_id": [10, 20],
    "starttime": pd.to_datetime(["2020-01-01 01:00", "2020-01-02 01:00"]),
    "stoptime": pd.to_datetime(["2020-01-01 12:00", "2020-01-02 12:00"]),
    "drug": ["Magnesium Sulfate", "Magnesium Sulfate"],
    "route": ["IV", "IV"],
})
emar_df = pd.DataFrame({
    "hadm_id": [1, 2],
    "pharmacy_id": [10, 20],
    "charttime": pd.to_datetime(["2020-01-01 02:00", "2020-01-02 02:00"]),
    "medication": ["Magnesium Sulfate", "Magnesium Sulfate"],
    "event_txt": ["Administered", "Not Given"],
    "route": ["IV", "IV"],
})

# Connect in memory (or use connect_mimic4(dsn) / connect_nwicu(data_dir))
db = rx2mar.Rx2MarEngine.from_dataframes(prescriptions_df, emar_df, db_type="mimic4")
events = db.extract_events(cohort_df, drugs=["magnesium_sulfate"], window=(-6, 24), exit_col="exit_time", route="iv")
cohort_exp = rx2mar.reconcile_cohort(cohort_df, events, drugs=["magnesium_sulfate"], detailed=True)
qc_card = rx2mar.audit_exposure(cohort_exp, cohort_df=cohort_df, in_high_emar_era_col="in_high_emar_era")

# Vendor status timestamp forensics (Box 1 Step 3) & runtime SHA-256 asset verification
ts_audit = rx2mar.audit_timestamp_semantics(emar_df, admissions_df=cohort_df.rename(columns={"exit_time": "dischtime"}), prescriptions_df=prescriptions_df)
asset_check = rx2mar.verify_bundled_assets()
```

Or connect to MIMIC-IV PostgreSQL / local NWICU CSVs directly:
```python
# db = rx2mar.connect_mimic4("host=localhost port=5432 dbname=mimiciv user=postgres")
# db = rx2mar.connect_nwicu("path/to/nwicu/data")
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
- **Interval, schema & scope notes:** Intervals ending exactly at the lower window boundary count as overlapping (inclusive endpoint contact). Missing ICU infusion `endtime` defaults to `missing_icu_endtime="point"` (consistent across DataFrames and PostgreSQL `COALESCE(endtime, starttime)`; `"exclude"` and `"open"` are also supported explicitly). The public engine treats missing prescription `stoptime` as open-ended within the window (whereas the analytical warehouse helper `episodes.compute_active_order_flag` defaults to a 168-h cap). The core `rx2mar` package (installed locally via `pip install -e .`) provides reusable reconciliation, route-resolution, timestamp-semantics auditing (`audit_timestamp_semantics`), runtime SHA-256 verification (`verify_bundled_assets`), KDIGO AKI, Aalen–Johansen, landmark distortion, ANCOVA/TOST, and QBA primitives; full manuscript reproduction scripts live under `scripts/v2_*.py` (requiring optional `pip install -e ".[replication]"` for PyTorch/LightGBM/pycatch22 replications), and full raw-table warehouse rebuilds (`v2_10a`/`v2_10b`/`v2_20`/`v2_40`, distinct from standalone package primitives) require credentialed local PhysioNet databases (with high-level formulary token extraction using canonical tokens rather than `DrugOntologyV2` compound scenario matchers). MIMIC-IV PostgreSQL uses 8 principal clinical tables plus `icu.d_items` and (when MIMIC-IV-ED is installed) `ed.edstays`. Legacy v1 `rx2mar.adapters` extractors were retired in `v2.1.3` (importable stubs redirect to `connect_mimic4` / `connect_nwicu`).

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

## Repository-to-Manuscript Supplementary Figure Map

| Manuscript Figure | Repository File (`outputs/figures_v5/`) | Content |
|---|---|---|
| Supplementary Fig. 1 | `FigS3_v5_qba_sensitivity_and_tipping.png` / `.pdf` | Auxiliary QBA temporal holdout and tipping-point grids |
| Supplementary Fig. 2 | `FigS2_v5_nwicu_confirmed_forensics.png` / `.pdf` | NWICU `Confirmed` timestamp forensics and biomarker attenuation |
| Supplementary Fig. 3 | `FigS1_v5_prisma_scr_flow.png` / `.pdf` | PRISMA-ScR screening flowchart (PMC open-code audit, *n* = 1,142) |
| Supplementary Fig. 4 | `FigS4_v5_replication_equiv_and_structural.png` / `.pdf` | Secondary published-study replication contrasts complementing Fig. 6 |
