# Pre-Registered Replication Protocol — Addendum v2.3 (Final P0-05A/B & P0-01 Stand-Alone Scorecard Closure)

**Status**: Final Unified Release (`rx2mar v2.1.2` across Pillars 1–5; submitted for G-Academician Final v2.3 Certification Sign-Off)  
**Date**: 2026-12-15  
**Scope**: Closes the final three micro-items raised in `outputs/replication_v2/codex_final_v2_2_signoff_audit.md` (`P0-05A` arrival-at-zero vs departure-from-zero distinction, `P0-05B` full-precision paired-arm direction inference before 3-decimal display rounding, and `P0-01` CSV-backed quantitative qualifications in the stand-alone persisted `NR3-2` scorecard row), while preserving all twelve prior protocol files (`v1.1` through `v2.2`) byte-for-byte unmodified.

---

## 1. Immutable Prior Protocol Chain (`v1.1`–`v2.2` Untouched SHA-256 Registry)

| Version | File | SHA-256 |
|---|---|---|
| `v1.1` | `PREREGISTERED_REPLICATION_PROTOCOL.md` | `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54` |
| `v1.2` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` | `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997` |
| `v1.3` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` | `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92` |
| `v1.4` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md` | `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54` |
| `v1.5` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_5_FINAL_FIDELITY_AMENDMENT.md` | `560a6300a99efc698c3d0befebcbbcbb9f406101682f1f67cad3c831bb2634b5` |
| `v1.6` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_6_CLOSURE_ADDENDUM.md` | `bcb90374f859c253a78e0bf4c1c651bf6e63f8cfff17ef19842c5160d6b138d1` |
| `v1.7` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_7_FINAL_SIGN_OFF_ADDENDUM.md` | `c9e4a80a445899beda5d17175c889530d4d2e89d8d55bf17332e830dfaa85bde` |
| `v1.8` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_8_SCORECARD_CLOSURE_ADDENDUM.md` | `fa3f5732b9eda24210c0830e2750e337ac54c88da6327e56594ff3d4623230e7` |
| `v1.9` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_9_FINAL_REPORTING_CLOSURE.md` | `f385563fbbe48f36c25464b17ca3e669e96a71ea31b0bd376edaff0b99cc1c01` |
| `v2.0` | `PREREGISTERED_REPLICATION_PROTOCOL_v2_0_UNIFIED_RELEASE_ADDENDUM.md` | `7a7466f17d3fc04613073af53817debcd4a3b1a18bbfe6a8c91eecb28b1b50e1` |
| `v2.1` | `PREREGISTERED_REPLICATION_PROTOCOL_v2_1_CERTIFICATION_CLOSURE.md` | `0eddf4d78e4ed232e99268e64ad45b7c444fb39277a3a6ce8b1e1f8a0c784714` |
| `v2.2` | `PREREGISTERED_REPLICATION_PROTOCOL_v2_2_FINAL_CERTIFICATION_CLOSURE.md` | `f40349ed358109ce24af7c0b9341c6d61e5c39fe881d387e61e3385fede910b1` |

---

## 2. Final Closures (`P0-05A`, `P0-05B`, and `P0-01` Stand-Alone Scorecard Disclosure)

1. **`P0-05A` — Separate Arrival-at-Zero (`to_zero`) vs Departure-from-Zero (`from_zero`) States**:
   - Upgraded `_dir_relation(a, b)` in `scripts/v2_38_build_master_scorecard.py` to distinguish all five disjoint states (`"same"`, `"opposite"`, `"to_zero"`, `"from_zero"`, `"unknown"`):
     - Arrival at exact zero (`a != 0, b == 0`): `"reaching exact zero without reversing sign"`.
     - Departure from exact zero (`a == 0, b != 0`): `"departing exact zero without reversing sign"`.
     - Simultaneous arrival and departure across endpoints: `"transitioning to and from exact zero without reversing sign"`.
     - True sign crossing (`a * b < 0`): `"near-null sign reversal on at least one endpoint"`.
2. **`P0-05B` — Full-Precision Paired-Arm Direction Inference (Zero Rounding Concealment)**:
   - `scripts/v2_38_build_master_scorecard.py` now reads the unrounded IEEE-754 floating-point arm estimates directly from `NR3_2_PMC13825851_mimic4_paired_bootstrap.csv` (`A_author_verbatim`, `C_rx2mar_ge2017`) and `NR3_2_PMC13825851_nwicu_paired_bootstrap.csv` (`NW_A_author`, `NW_C_rx2mar` for both `icu_ow_rd_pp` and `hosp_ow_rd_pp`), eliminating any possibility that 3-decimal display rounding conceals a genuine `±0.0004` sign crossing or same-sign persistence.
3. **`P0-01` — CSV-Backed Quantitative Qualifications in Persisted `NR3-2` Scorecard Caveat**:
   - Created reproducible diagnostic script `scripts/v2_39b_nr32_temporal_qualifications.py` persisting `outputs/replication_v2/NR3_2_PMC13825851_temporal_audit_qualifications.csv` directly from local MIMIC-IV PostgreSQL and NWICU source files (`m4_dischnote_home_med_excl_n = 1,087`, `m4_scr_storetime_gt_t0_n = 692`, `nw_curr_adm_gib_excl_n = 89`).
   - `scripts/v2_38_build_master_scorecard.py` loads all three counts dynamically (zero hardcoding) and emits the complete `[t0-24h, t0]` infusion window alongside `[1,087 stays]`, `[692 scr storetime>t0]`, and `[89 stays]` directly in the persisted `NR3-2` `key_caveat`.
4. **Expanded Automated Regression Suite (`tests/test_scorecard_mutation.py`)**:
   - Added `test_v23_full_precision_sign_zero_origin_and_tq_csv_mutations` covering `+0.135 -> -0.0004`, `+0.135 -> +0.0004`, `0.000 -> -0.164`, `0.000 -> +0.164`, simultaneous arrival/departure at zero, and dynamic mutation of `NR3_2_PMC13825851_temporal_audit_qualifications.csv`. Total automated suite: **`29/29 passed`**.
