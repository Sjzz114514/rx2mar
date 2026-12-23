# Excluded Local Helper Scripts

Seven interactive local-path helper scripts (and the legacy v4 figure script) were omitted from this public release because they reference local workstation staging paths rather than relative repository paths:

- `v2_19c_dual_prisma_screen.py`
- `v2_21_build_bilingual_formulary_table.py`
- `v2_22_merge_atc_and_dualtrack.py`
- `v2_23_export_clean_review_views.py`
- `v2_24_build_full_719_formulary.py`
- `v2_25b_screen_delta_and_audit.py`
- `v2_44_generate_figures_v4.py`

All core package code (`src/rx2mar/`), primary analytical pipelines, final table builder (`v2_49_build_final_tables.py`), and final v5 figure generator (`v2_48_generate_figures_v5.py`) are fully included. Legacy v1 prototype scripts (`01_*`–`09_*`) that predated the `v2.0` ontology/QBA architecture were retired in `v2.1.4` and superseded by the `v2_*` suite.
Note: legacy archival analysis scripts (`v2_01`–`v2_51`) use portable repository-relative or environment-variable root resolution (`RX2MAR_ROOT`, `NWICU_DATA_DIR`, `MIMIC_ECG_CSV`) in this public release; copy `configs/databases.example.json` or set the corresponding environment variables before executing against local credentialed PhysioNet extracts.
