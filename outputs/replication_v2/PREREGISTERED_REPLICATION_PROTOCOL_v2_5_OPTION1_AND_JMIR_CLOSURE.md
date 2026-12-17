# Protocol Amendment v2.5 — Baseline ICU Covariate Alignment (`icu_before_6h`), Offline Full-Text Verification, and JMIR v5 Closure

**Supersedes / Amends**: `PREREGISTERED_REPLICATION_PROTOCOL_v2_4_FINAL_CLOSURE.md` (v2.4 and all 46 SHA-256-locked artifacts preserved byte-for-byte unmodified)  
**Timestamp**: `2026-12-16`  
**Package Version**: `rx2mar` v2.1.3 (70/70 `pytest` tests passing; analytical warehouses and the 3 frozen `src/rx2mar/data/*` files were built under v2.1.2 and remain unchanged; v2.1.3 adds post-audit package hardening per `codex_rx2mar_code_audit.md`)

---

## 1. Summary of v2.5 Amendments

1. **Pre-exposure baseline ICU covariate alignment (`icu_before_6h`, Option 1):**  
   In prior versions (v2.0–v2.4), the 24-hour landmark regression, Shapley decomposition, and QBA scripts adjusted for `icu_before_24h` (ICU admission within 24 hours). Because all other baseline covariates are anchored at or before `+6` hours (baseline labs `[-6, +6]` h, baseline INR `[-24, +6]` h, surgical/obstetric service `≤ +6` h), `icu_before_24h` could occur after early medication administration inside the `[-6, 24)`-hour exposure window. Protocol v2.5 upgrades the primary ICU covariate to **`icu_before_6h`** (covering 12.94% of MIMIC-IV high-coverage admissions [19,716/25,512, 77.3% of `<24` h ICU stays] and 33.28% of NWICU admissions), matching the eICU-CRD QBA transport filter as well.  
   - All 17 pre-update files (14 CSV/JSON + 3 scripts) are archived in `outputs/tables_v2/archive_v212_icu24/`.  
   - Exact 1,000-bootstrap `icu_before_24h` estimates are preserved in `table_s_clockB_icu24h_sensitivity.csv` and `table_s_vpt_icu24h_sensitivity.csv`, plus 11 inline sensitivity rows (`icu_before_24h_prelandmark`, `n_boot=200`) inside `table_p3b_clockB_sensitivities.csv` (44 rows total).  
   - Updated scripts (`v2_13`, `v2_14`, `v2_16`) plus additive script `v2_47_update_m2_p3b_icu6h.py` (which recomputes only the non-locked landmark residual/absorption tables without invoking `v2_41.main()`) ran sequentially to exit code `0` (`1,000/1,000` bootstrap convergence on all 11 single-drug pairs; max Shapley additivity error `0.0010 pp`).  
   - Notable sensitivity delta: MIMIC-IV IV magnesium sulfate → hypermagnesemia `≥2.6 mg/dL` shifted from `−0.08 pp [−0.76, +0.66]` (`P = 0.812`, `icu_before_24h`) to **`−0.95 pp [−1.72, −0.18]`** (`P = 0.018`, `icu_before_6h`), driven by 333 elective cardiac-surgery (`CSURG`) patients entering the CVICU between 6 and 24 hours (45.3% hypermagnesemia incidence; 44.1% [26/59] among patients neither ordered nor administered; 44.7% [135/302] among administration-negative patients; 82.3% `Rx`, 9.3% `Admin`). A post-hoc check adding `is_csurg` yielded `−0.24 pp` and was **not** added to the primary model to avoid post-hoc specification tuning; it is disclosed transparently in Results and Limitations.

2. **Offline verification of the 2 publisher XML-restricted records (`NR-1a`):**  
   Both initially eligible records lacking JATS XML bodies (`PMC12404771` via downloaded full publisher PDF; `PMC13274325` via published footnotes/repository inspection) were verified offline and confirmed to have no public author EHR-extraction repository (`n = 47` total without public author repository). The frozen v2.4 screening ledger CSV is left unmodified to preserve its SHA-256 lock; manuscript and PRISMA Figure S1 wording reflect the confirmed verification (`87 XML + 2 PDF/footnote verified`).

3. **Additive final submission tables (`v2_49_build_final_tables.py`):**  
   - `table_main2_11core_drugs_master.csv` (unified 11-core-drug master table grouped by 3 archetypes, zero hand-copying).  
   - `table_s_b6_timing_shapley_summary.csv` & `table_s_formulary_708_with_b6_and_48h.csv` (persisted exploratory 6th timing-block sensitivity and full 708-drug 24→48 h catch-up metrics).  
   - `table_s_qba_ppv_temporal_flip.csv` (exact 2017–2019 vs 2020–2022 `PPV(Y=1) − PPV(Y=0)` temporal shift/sign-flip table).  
   - `table_s_m1_nwicu_seen_unseen_split.csv` (exact `All / High-precision N≥385 / In-train / Strictly unseen` NWICU Spearman `ρ`, raw OOS `R²`, MAE, and calibration slope).

4. **Additive v5 publication figure suite (`v2_48_generate_figures_v5.py`):**  
   Generates 6 main figures + 4 supplementary figures (300-DPI PNG + vector PDF) in `outputs/figures_v5/` (`outputs/figures_v4/` untouched): standalone `Fig. 1` architecture, `Fig. 2` 3-archetype concordance + 270-drug cloud, `Fig. 3` acute PD + unified-alignment warfarin/insulin feedback, `Fig. 4` landmark distortion (both active-comparator arms explicitly labeled with vancomycin: `Vanc+PipTazo vs Vanc+Cefepime` / `Vanc+Meropenem`) + Shapley + 6-drug dual-scale pipeline comparison (`RD Difference vs rx2mar`, `0 = no difference`), `Fig. 5` minimalist workflow Shapley/AME + NWICU `All/In-train/Unseen` split, `Fig. 6` all-11-study 2×3 native-scale grid (`A–C` 4/4 structural, `D–E` 5/5 regression/causal, `F` 2/2 forensic eMAR era-gap labeled `Unguarded v2.2-era (≤2019)`), plus `Fig. S1–S4` (`Fig. S4` refactored to secondary contrasts: Wang `log-OR`, secondary/wide-CI RD, and aggregate `ΔAUROC`).

5. **Post-audit read-only closure (`codex_jmir_v25_final_audit.md`):**  
   Following an independent read-only audit of the JMIR draft and Protocol v2.5 against all live `icu_before_6h` CSVs, 45 v2.5 digests, and 46 v2.4 digests, precision and JMIR-formatting refinements were applied to `manuscript/rx2mar_jmir_manuscript.md` (with 3 label-only edits in `v2_48` / `v2_49` for `Vanc+Cefepime`/`Vanc+Meropenem`, `Unguarded v2.2-era query (≤2019)`, and `explicit non-admin`): QBA prevalence `19/20` (marginal Fox on warfarin `0.27→0.36 pp`) and RD `1/5` all-4-method criterion; NWICU denominator `4` query matches (`2` excluded non-primary medication studies) and `2/85` eligible; Wang et al (2026) `18/705` `Confirmed`-only events within hospital-exit-capped 7-day follow-up (`709` unbounded, removing erroneous "post-exit"); active-comparator cohort entry/exit disclosure (`−0.00` / `−0.10 pp` within common intersections) and tempered ACORN comparison; Bolton et al (2024) `4454→5101` expansion wording; `v2.2-era (≤2019)` vs full v3.1 (`55.21% / 39.96% / 38.94%`) forensic labels; `icu_before_6h` "reduce" vs "eliminate"; `unseen drug tokens` parent-ingredient overlap (`14/108`, `13/102`) and overall vs unseen calibration metrics; calibrated non-deterministic phrasing; `OHDSI/MIMIC` Ref 5 repository citation; and JMIR-compliant `Funding` placeholder + removal of generative-AI disclosure from `Acknowledgments`. Zero statistical analyses were rerun, `src/rx2mar/` was untouched, and all 46/46 Protocol v2.4 SHA-256 locks remain intact.

6. **JMIR alignment, all-11 `Fig. 6`, and portability pass:**  
   Promoted all 11/11 evaluated studies into main `Fig. 6` (2×3 native-scale panels `A–F`, each study appearing once without mixing units) and dedicated `Fig. S4` (`A–C`) to secondary contrasts (`Wang` `log-OR` equivalence, secondary/wide-CI RD including `She` `[−13.83, +9.75] pp`, and aggregate continuous `ΔAUROC`), reading directly from the frozen `_v24.csv` tables. Aligned `manuscript/rx2mar_jmir_manuscript.md` to official JMIR Original Paper formatting: canonical end-section order (`Acknowledgments → Funding → Conflicts of Interest → Data Availability → Authors' Contributions → Abbreviations → Multimedia Appendix → References`), `Box 1` → `Textbox 1`, 6-column portrait-width `Tables 1–3`, and concise prose trimming so total non-reference manuscript length sits safely below JMIR's 10,000-word recommended ceiling. Removed hardcoded local Windows paths from `scripts/v2_48_generate_figures_v5.py` and `scripts/v2_49_build_final_tables.py` (using `Path(__file__).resolve().parents[1]` and optional env vars `RX2MAR_ARTIFACT_DIR` / `RX2MAR_B6_SRC`) and updated the `README.md` example covariate from `icu_before_24h` to `icu_before_6h`. `pytest tests -q` passed `60/60`.

7. **Round-2 read-only audit closure (`codex_jmir_v25_round2_audit.md`):**  
   Round-2 confirmed 6/6 critical and 4/4 minor Round-1 fixes, both 6-column tables, all 11 `Fig. 6` studies, `Fig. 6/S4` CSV lookups, portable paths, and 45/45 + 46/46 digests, and flagged 8 fine-grained items now resolved: (a) Abstract L17 specifies *reference-positive* stays; (b) `Multimedia Appendix 1` corrects Wang `log-OR` equivalence to 4/5 within ×1.10 and 5/5 within ×1.25 (`M4 vs author` +0.0970 > ln 1.10 = 0.0953); (c) Methods L80 separates 11 standalone 1,000-bootstrap sensitivities from 44 inline 200-bootstrap rows; (d) `v2_49` now loads vancomycin TDM dynamically from `table_p3a_vanc_tdm_4cell_ascertainment.csv` (true zero hand-copying), applies `ROUND_HALF_UP` (warfarin FN `+0.155 → +0.16 pp`), and tie-breaks 2-decimal ties in `max_pipe` using `|rd_pct − P5 rd_pct|` (MgSO₄ `+0.96 pp`, `Rx+ICU Pump`, vs tied `New-Start Rx` `+0.96 pp`); (e) Table 2 specifies insulin's 88.0% denominator (`10,242/11,643` order-only `Rx+/Admin−` admissions) and distinguishes active `Rx` from new-start `Rx`; (f) remaining causal wording and categorical QBA phrasing tempered (noting methylprednisolone still improved across all 4 variants despite PPV drift); and (g) Table 3 restores Chen's missing-follow-up ECG assumption and She's 6–48 h grace-period/immortal-time (no clone-censor-weight IPCW) caveat.

8. **Concise *JMIR* length pass & `Fig. 3` / `Fig. 6` visual polish:**  
   Relocated granular secondary specifications and intermediate stratum tables (verbatim PMC query, negative controls, TOST margins, 6 tied insulin timestamps, 40-token `event_txt` counts, 48-h breakdown, exact `Confirmed` raw counts, and unseen-token sub-metrics) into `outputs/replication_v2/EXTENDED_METHODS_AND_SENSITIVITIES_APPENDIX.md` (Multimedia Appendix 2), trimming `manuscript/rx2mar_jmir_manuscript.md` to ~5,000 IMRaD words (excl. tables; ~7,000 words Title–Multimedia Appendix incl. tables) while preserving all primary findings, 95% CIs, Round-1/Round-2 audit caveats, 36/36 sequential citations, and Figures 1–6 / Tables 1–3. Removed interior stacked-bar percentages in `Fig. 3B–C` (retaining the single aligned outside-right total not-given column) for visual uniformity, and distinguished dual-database studies (`†`) and the plotted NWICU point (purple square, matching `Fig. 1` / `Fig. 4`) in `Fig. 6`.


9. **Narrative sharpness, Discussion depth, and canonical literature pass:**  
   Upgraded `manuscript/rx2mar_jmir_manuscript.md` for *JMIR* Original Paper readability without modifying any underlying analysis, table value, figure, or locked Protocol v2.4 artifact: (a) added 5 verified canonical EHR/methodology references (Sauer et al, *Lancet Digit Health* 2022; Agniel et al, *BMJ* 2018; Wang et al, *JAMA* 2023; Weiskopf & Weng, *JAMIA* 2013; Kahn et al, *EGEMS* 2016), renumbering all citations sequentially to 1–41 (`seq=True`); (b) refactored Results prose so every subsection opens with a concise takeaway sentence and moved granular parenthetical sub-numbers into `outputs/replication_v2/EXTENDED_METHODS_AND_SENSITIVITIES_APPENDIX.md` (SHA-256 `042b3ed7100843a8bea0d3593dbd2c7fa09f84f68207f12db15e998d4204d1f2`); (c) expanded Discussion to 1,423 words (3-paragraph *Comparison With Prior Work*, new *Clinical, Benchmarking, and Methodological Implications* section explaining the 20% heuristic triage reference, *Strengths and Limitations*, and tightened non-defensive *Textbox 1* item 1). Final Word-like counts: Abstract 429/434 words; IMRaD pure prose 5,403 words (7,018 incl. 3 tables); Title–Multimedia Appendix 7,971 words incl. tables (2,029 below JMIR's 10,000-word ceiling).

10. **Round-3 read-only audit closure (`codex_jmir_v25_round3_audit.md`), user-review refinements, supplementary English ledgers, and public GitHub release:**  
    Applied all user-requested editorial refinements (Option A title, 124 chars; 7-author single-corresponding-author *JMIR* byline; China Postdoctoral Science Foundation Grant No. `2026M804473`; spoiler-free Introduction; removal of informal `"2.5-layer"` label; relocation of Aigner 20% attenuation derivation to Multimedia Appendix 2; explicit 11-core-scenario selection criteria; generalized 3-tier PMC evaluation Methods; expanded Discussion tying back to every result pillar) and resolved all critical, moderate, and minor findings from the independent Round-3 read-only Codex audit (`gpt-6.3-astra`, `max`, `codex_jmir_v25_round3_audit.md`): Agniel et al [2] denominator (`118/174 [68%]` of tests with improved prediction, out of 210 eligible / 272 investigated); Wang et al (2023) [3] post hoc exploratory subgroup of 16 closely emulated trials and byline (`Wang SV, Schneeweiss S; RCT-DUPLICATE Initiative`); Ref 1 initials (`Girbes A, Elbers P`) and Refs 10/11/14 access date/URLs; accurate preregistration chronology (Protocol v1.1 prespecified vs post-5-study fidelity corrections in v1.3+); pipeline landmark vs full-cohort denominator separation (`6,836` vs `11,141` raw eMAR insulin FPs; `427/354/152` vs `781/476/258` omitted ICU-pump stays); KCl sensitivity persistence in the opposite direction after excluding maintenance fluids (`75.0%/78.5%` vs `81.3%`, *P*<.001); Wang et al (2026) [36] combined `4/5` `×1.10` equivalence (`2/3` MIMIC-IV + `2/2` NWICU) and NWICU adjusted-RD differences (`+0.03` / `+0.17` pp); Ross et al [33] `2,211` prioritized patient-days; Figure 1 and Methods reconciliation (`8 tables, 5 groups` incl. `poe_detail`; `3. Quarantine & Route Audit`; package conflict-flagging vs warehouse SQL `MAX()`); restoration of 6 literal-tab-corrupted `\text{...}` LaTeX expressions and clean LF line endings; removal of `elective` before CSURG, `directionally aligned` on ACORN, and unverified `99.62%` `verifiedtime=entertime`; `250` bootstraps for stage ≥2/48-h and descriptive Aalen–Johansen CIFs; `10/25` QBA calibration-slope cells; `337/3944` vancomycin testing fraction; NWICU maximum 6–36-h lab deltas and methylprednisolone `01 vs 10` *P*=.001; enumeration of all 7 Bolton adaptations in Appendix S1; `174`-record expanded negative-control audit; admission-level clustering/multiplicity disclosure; and clean exclusions of all 13 patient-level Parquet files in `outputs/warehouse*` from the public GitHub release (`https://github.com/Sjzz114514/rx2mar`). Added 2 pure-English supplementary CSVs: `outputs/tables_v2/table_s_formulary_728_selection_rationale_en.csv` (728 tokens, incl. corrected methylprednisolone acute PD, `insulin_for_hyperkalemia` exclusion note, and 63 zero-denominator tokens: 46 undefined *r*1, 17 undefined *r*2) and `outputs/replication_v2/table_s_11studies_design_and_adaptation_matrix.csv` (11 studies). Final Word-like counts: Abstract 371/376; IMRaD pure prose 6,399 (8,015 incl. 3 tables); Title–Multimedia Appendix 9,170 incl. tables (830 below JMIR's 10,000-word ceiling); 41/41 sequential citations.
---

## 2. Protocol v2.4 Upstream Lock Preservation

Verified via `verify_option1.py`: **46/46 Protocol v2.4 SHA-256 digests intact (`OK`)**. None of the 11 published-study replication scorecards, equivalence tables, PRISMA ledgers, or packaged `src/rx2mar/data/*` files were altered.

---

## 3. SHA-256 Registry of New & Updated v2.5 Deliverables (Programmatically Generated)

### Scripts

- `b9f06cf0fabbe142f7d3248efc882ccbda693b4bbf73edd64f957acd3b071fc7`  `scripts/v2_13_pillar3_clockB_distortion_and_competing.py`
- `f08bbbeb9b168df4afe0c2b9e7208222ec7a8d0c42c37c80943544aff4861c84`  `scripts/v2_14_pillar4_qba_and_eicu_tipping.py`
- `2935f9a1dd5122ff590a6e23ec989490a97d08343a8bf471b2b6d279c4df947c`  `scripts/v2_16_shapley_and_supplementary_tables.py`
- `4a285effe7d674e5d2c5fa539bca09b5ab049afbb8e381cd8e342c5cb3e8ba8b`  `scripts/v2_47_update_m2_p3b_icu6h.py`
- `2d10f62eab781ba74091d5dc79735b375c23117709df4e7c3d1e7086db90f546`  `scripts/v2_48_generate_figures_v5.py`
- `a7e020bcd35de2b2f1e0c1af0de2c20f94fecd9a09ea2a45cc4da5dd6d04e101`  `scripts/v2_49_build_final_tables.py`

### Updated & Additive Tables (`outputs/tables_v2/`)

- `acc1372a8e46ab7254e75fa6114676950d4edc249054641540b607c5d41f3f20`  `outputs/tables_v2/table_p3b_clockB_primary_distortion.csv`
- `8d1687b44e6ce4ce8035ab68d367cff9606e6ad964b06d56ba59c39f5a9eeffe`  `outputs/tables_v2/table_p3b_clockB_sensitivities.csv`
- `936ea650cebcbaf4cd33ac8508f0da660dbe1a2b8146a080c611836512604009`  `outputs/tables_v2/table_p3b_active_comparator_vanc.csv`
- `25facd286bbb6cee3df9207507bb5a946db5ef3e4920302adb87ac90dd9bcb57`  `outputs/tables_v2/table_p3b_shapley_bias_decomposition.csv`
- `bd8f40590fc3a11242bb35aae0244dc8c1134e9f602c40d7c15a88c617b2b263`  `outputs/tables_v2/table_p3b_5paradigm_outcome_impact.csv`
- `ad732416d8927dfa947faf56bc14b73498ff987edf87acdb24aa5d5fa87cdd17`  `outputs/tables_v2/table_p4_temporal_masked_qba_benchmark.csv`
- `fc6f3b61d6d3b2cbf14c5ace4d16f8fdbb30e6f8100732f67ced25fdce769e6a`  `outputs/tables_v2/table_p4_exploratory_transport_le2013_and_eicu.csv`
- `aa2818a4d3446dcbf328dfdcf808e5e7846403ceb6137bae700d140900cc5347`  `outputs/tables_v2/table_p4_transport_tipping_point_grid.csv`
- `358761407c5526789d7c351c04eeddff6cf46d7e2d037c87b7f84f8360b1fbf2`  `outputs/tables_v2/pillar4_qba_meta.json`
- `2fa5eea6f2bc6ec510ba0a5edb6465f12826b7eef64e65fef536d24a771036fd`  `outputs/tables_v2/table_m2_p3b_residual_heterogeneity_and_absorption.csv`
- `043e177cbec36b856edcb7dff5830fc604069f4f58cff42f07fca06095ebde6e`  `outputs/tables_v2/table_m2_p3b_leave_one_drug_out_sensitivity.csv`
- `a0e42c08c35dbc8b2f10629e69a577cbaf6838daabfc07c2bf635f5a61dd2d1b`  `outputs/tables_v2/table_main2_11core_drugs_master.csv`
- `c25e34e35840497e856d7e11f4caf942a3e3291e58ad150a005320e77c598496`  `outputs/tables_v2/table_s_b6_timing_shapley_summary.csv`
- `0728712378204d3bfa6d7d2eabcc15adee29fef873ecec8014f794b43e26b52e`  `outputs/tables_v2/table_s_formulary_708_with_b6_and_48h.csv`
- `76cd27c4d76a24c2e3b6f8b379f653ffc1be555205b1fee89888a2f77fdb9761`  `outputs/tables_v2/table_s_qba_ppv_temporal_flip.csv`
- `b3269c285f5e5e9d98eb1ea5444beb35a2a890394c6af5efb9ae98fabc12f392`  `outputs/tables_v2/table_s_m1_nwicu_seen_unseen_split.csv`
- `3c11d671935a17c79533d8bb38438ad6584322f4954f0c95d89e0dba317087d4`  `outputs/tables_v2/table_s_clockB_icu24h_sensitivity.csv`
- `4fa28cb7d952f5892e1c7bc6b7d7e649d5ca83d0365c0af82bd538353f59cf7d`  `outputs/tables_v2/table_s_vpt_icu24h_sensitivity.csv`

### v5 Figures (`outputs/figures_v5/`, PNG + PDF)

- `ccd090c3fa04b6d1f57a7a184b2ced2d2d819372c37edf3da9ac2d53827d4e6d`  `outputs/figures_v5/Fig1_v5_workflow_architecture.pdf`
- `20dc92e281e84de1ca594ea0c03ad63d171ae141612252b790a3ea76881b3831`  `outputs/figures_v5/Fig1_v5_workflow_architecture.png`
- `6ece955f7aa3efdc2dd247c2e4148798b2f281c55919bb21d5432f9904c40511`  `outputs/figures_v5/Fig2_v5_concordance_and_formulary_cloud.pdf`
- `562a6b52f5b25378caf2a504dc30fd410b47d7bedfd1bedfa443bf2fbe966874`  `outputs/figures_v5/Fig2_v5_concordance_and_formulary_cloud.png`
- `a175ff51d62f76cbb29e66a14433f000645d1f3420b1f1b252397ba3d3d7dd13`  `outputs/figures_v5/Fig3_v5_pharmacodynamic_and_feedback.pdf`
- `0c5a33a5ae9a51b04e94bdb09c028cba8e7b95b7665b027b2e12e62fa2c7563a`  `outputs/figures_v5/Fig3_v5_pharmacodynamic_and_feedback.png`
- `c34c7ca77c47025dd1138b952becd29d545c846e89ee8e399d9ead8a90d3aaff`  `outputs/figures_v5/Fig4_v5_landmark_distortion_and_pipelines.pdf`
- `25845bb4eb387668cd435133b20a8a2f0493f88199081cb03a09e4f4b6ee606d`  `outputs/figures_v5/Fig4_v5_landmark_distortion_and_pipelines.png`
- `887e5f55a3ae4ef104a030a539958fa448e52f939ca7838f5c4d438a348edb62`  `outputs/figures_v5/Fig5_v5_workflow_mechanisms_and_nwicu.pdf`
- `4c02a749038b6248ea0f2f8e047b311d0cf72d2806ed1b3d03337a4dda82e10e`  `outputs/figures_v5/Fig5_v5_workflow_mechanisms_and_nwicu.png`
- `8a91fef04303ab6f297a7be8074afa3319c53e899c0d1f139fa79d2116d1acc2`  `outputs/figures_v5/Fig6_v5_published_study_reanalysis.pdf`
- `e9fb7666f84ca3e50709ca9786d585aa4957b4494604ece92d7a11c284147f68`  `outputs/figures_v5/Fig6_v5_published_study_reanalysis.png`
- `5eaf9b02767e56ca6da9fcef704cc1b87f4f1a76e6c2511631393d5d236e6659`  `outputs/figures_v5/FigS1_v5_prisma_scr_flow.pdf`
- `163c906f3b681f6781bc4acaa7d18473c4c3f4acd3677bb6d0d6cbb4c1e26534`  `outputs/figures_v5/FigS1_v5_prisma_scr_flow.png`
- `3058bb91fa7936d5b711b85a7125fc8e91c3d7629793388e17f27b91ca055563`  `outputs/figures_v5/FigS2_v5_nwicu_confirmed_forensics.pdf`
- `3884f2c1125556971d17ebb71fdbdc46e7d4cd7824ac5ac748a82871725f81d3`  `outputs/figures_v5/FigS2_v5_nwicu_confirmed_forensics.png`
- `acc48b1ac1e675d8c5abf3ca77fa7899d18705bb87a2b7dcc5d10b5dec7d01a4`  `outputs/figures_v5/FigS3_v5_qba_sensitivity_and_tipping.pdf`
- `0444e3a4152b385bc8aafadc5ff6da363f4f15ff53b9f967c1c94bdc0f75004c`  `outputs/figures_v5/FigS3_v5_qba_sensitivity_and_tipping.png`
- `ef8e627766d844476fb0c86e3df01d32421c0de3ededcc92c133592e51ccd505`  `outputs/figures_v5/FigS4_v5_replication_equiv_and_structural.pdf`
- `aa73e78c61343b915c6d523f4e2cb44378dcf119154aec79c6cf29a1a92eede4`  `outputs/figures_v5/FigS4_v5_replication_equiv_and_structural.png`

### JMIR Manuscript

- `356e682cdfda4c61158db1b4e027de761b1fbc0b7d03a987ad155ea592f0a2f1`  `manuscript/rx2mar_jmir_manuscript.md`

### Companion Supplement & Round-3 Audit Deliverables (Additive)

- `8654db4f2bd17670dc5a5c8a2813c554b241984cac5577900ddf5fef39849322`  `outputs/replication_v2/EXTENDED_METHODS_AND_SENSITIVITIES_APPENDIX.md`
- `02102ee79405e893624a298a79d1d8e702cd9ead4ac9ea6567c42e19efea0808`  `outputs/tables_v2/table_s_formulary_728_selection_rationale_en.csv`
- `de4f6b21ef535d52c0fec8ce4dfd0185725ac755bd9ac1a5ecbefa5eaa043176`  `outputs/replication_v2/table_s_11studies_design_and_adaptation_matrix.csv`
- `dbdada07a18b091cba0e241b576c86664954acc09c89500a5ebc725dfc9c0b2b`  `outputs/replication_v2/codex_jmir_v25_round3_audit.md`
- `a4151d98a90dcdf2bb8e804b31be6dc94f066466fa785027377c32709b209e9a`  `outputs/replication_v2/codex_rx2mar_code_audit.md`
