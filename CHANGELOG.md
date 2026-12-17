# Changelog

## v2.1.3 (2026-12-17) — Post-Audit Package Hardening

All fixes below address findings from the independent read-only code audit (`outputs/replication_v2/codex_rx2mar_code_audit.md`). **Zero changes were made to the 3 frozen bundled data resources (`src/rx2mar/data/*`, Protocol v2.4 SHA-256 digests unchanged) or the frozen analytical warehouse results.**

### Critical Fixes
- **C01 (L1 quarantine & conflict handling):** `classify_clinical_role()` now executes *before* returning `ambiguous_detail_conflict`, preserving concatenated `src_all_routes` and `STRING_AGG` `administration_type` in PostgreSQL so flushes/locks/TPN are never bypassed.
- **C02 (Cancelled-order linkage):** Inverted/cancelled prescriptions (`stoptime < starttime`) are excluded before building the in-memory/NWICU route-inheritance candidate pool.
- **C03 (Causal timestamp precedence & in-memory pharmacy fallback):** Aligned PostgreSQL `ph_asof` to `COALESCE(ph.entertime, ph.starttime) <= s.event_time` (matching `v2_10a` warehouse and Appendix S1), and wired optional in-memory `pharmacy=` DataFrames into causal eMAR route fallback.
- **C04 (pandas 3.0 copy-on-write):** Requested writable copies (`copy=True`) for `.to_numpy()` arrays mutated during in-memory/NWICU route inheritance.
- **C05 (Negation guard & provenance):** Applied `NON_IV_NEGATION_RE` to Step 5 product/medication fallback in `resolve_route_category()`, and returned exact branch provenance (`text_formulation_fallback` vs `native_structured`) so generic `Injection` rows resolved via text are never labeled `native_structured`.
- **C06 (Symmetric query normalization & prefilter):** Canonicalized query tokens via `_canonicalize_to_atlas_salt()`, extended `_build_complete_prefilter_stems()` to check reverse `_SALT_ABBREV_MAP` aliases (disabling prefilter when a leading alias has `<3` chars, e.g., `magnesium` → `mg`), and preserved an unfiltered NWICU prescription linkage pool.
- **C07 / C08 / M08 (`rx2mar.qba`):** Rejected empty/unsupported validation strata (returning explicit status and `valid_draw_rate=0.0` instead of comparing `< NaN`), fixed Se/Sp calibration bisection to handle both increasing (`Se+Sp > 1`) and decreasing (`Se+Sp < 1`) regimes while tracking `cal_skipped_strata`, and added domain checks for probabilities, `n_iter > 0`, zero-cell `or_obs`, and positive tipping-point multipliers. Recorded `n_rejected_inversion` in `record_level_qba_logistic`.
- **C09 / C10 / C11 / H04 (`rx2mar.outcomes`):** Added unexposed-arm and cluster-count identifiability guards in `paired_landmark_distortion` (and returned `n_boot_ow_converged`), rejected missing `ref_group` and generalized `01 vs 11` TOST in `pd_triangulation_ancova`, and fixed `compute_kdigo_creatinine_aki_decimal` to coerce numeric hours before sorting, preserve exact `Decimal` precision, and return a schema-consistent empty DataFrame after filtering.
- **C12 (Retired legacy v1 adapters):** Replaced broken `rx2mar.adapters.mimic4` / `nwicu` (which failed with `ImportError: DrugOntology`) with clean importable stubs pointing to `connect_mimic4()` / `connect_nwicu()`.
- **C13 (Optional MIMIC-IV-ED preflight):** Preflight `to_regclass('mimiciv_ed.pyxis')` and `mimiciv_ed.edstays` before querying; warn and skip gracefully on core-only MIMIC-IV installations.

### Moderate & Hardening Fixes
- **M01:** Added clipped `effective_event_end_time` alongside raw `event_end_time`.
- **M03:** Made linked `prod_strength` inheritance deterministic (inherited only when all agreeing candidates match).
- **M04:** Added `BTRIM` in PostgreSQL dose aggregation and in-memory `(emar_id, emar_seq)` deduplication with dose/route conflict flagging.
- **M05 / M12:** Rejected null/duplicate `id_col` in `reconcile_cohort` and `audit_exposure`, enforced `validate="many_to_one"`, evaluated era QC on matched cohort rows, returned schema-complete empty QC frame, and routed empty-cohort/missing-`--data-dir` CLI errors through `parser.error()`.
- **M06:** Added shared `_to_strict_bool()` validator rejecting string `"0"`/`"False"`, `NaN`, and non-binary floats.
- **M07:** Used a single validated mask across point estimates and cluster bootstraps in `clustered_proportion_ci()`, returned `NaN` for zero follow-up person-time, and validated finite nonnegative times and `{0,1,2}` status codes in `aalen_johansen_cif()`.
- **M10:** Recovered inequality threshold values when `valuenum` is `NaN` alongside censor flags in `sanitize_lab_values()`.
- **M11:** Preserved timezone awareness for sentinel window bounds and normalized `COALESCE(statusdescription, '') <> 'Rewritten'` in PostgreSQL.
- **H02 / H03:** Fixed `screen_drug_risk` unmatched-query reporting on duplicate queries and wrapped PostgreSQL temp-table cleanup in `try/finally`.

## v2.1.2 (2026-12-16)
- Initial public release matching frozen analytical warehouse outputs and Protocol v2.4 / v2.5.
