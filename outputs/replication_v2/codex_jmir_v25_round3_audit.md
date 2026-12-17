# Round-3 Scientific and JMIR Audit

**Overall Verdict — FAIL**

The numerical foundation is largely sound. Both new supplementary CSVs pass their core integrity checks, and all 22 primary rows in Tables 2 and 3 agree with their respective master files. Several factual, methodological, and citation errors still require correction before submission.

**Read-only compliance:** All local checks used Python in read-only mode with bytecode generation disabled. No repository files were created, modified, or deleted. No patient-level records are reproduced in this report.

The following abbreviations identify files throughout this audit.

| Label | File |
|---|---|
| M | `manuscript/rx2mar_jmir_manuscript.md` |
| A | `EXTENDED_METHODS_AND_SENSITIVITIES_APPENDIX.md` |
| F | `table_s_formulary_728_selection_rationale_en.csv` |
| D | `table_s_11studies_design_and_adaptation_matrix.csv` |

All line numbers refer to the current live files.

---

## 1. Critical / Factual Errors

### C1. Public-release exposure risk

**M101, M543**

The workspace contains **13 patient-level Parquet files** across `outputs/warehouse/` and `outputs/warehouse_v2/`, including 298,008 MIMIC-IV cohort rows and 4,179,894 laboratory rows. No root `.gitignore` was present.

Exclude both directories from GitHub and Zenodo distribution. Verify the actual publication manifest before pushing. This is a release blocker independent of manuscript quality. [PhysioNet data-use restrictions](https://physionet.org/news/post/llm-responsible-use/)

### C2. Agniel citation materially misstates the denominator

**M67, M457 — Reference 2**

The manuscript implies that ordering processes outperformed laboratory values in 68% of all 272 tests.

The original study reports:

- 272 investigated test types.
- 210 eligible for the two-consecutive-test survival analysis.
- 174 with improved prediction from either information source.
- **118/174 (68%)** favoring healthcare-process information.

Correct both occurrences and retain the conditional denominator. [Agniel et al, BMJ 2018](https://www.bmj.com/content/361/bmj.k1479)

### C3. Preregistration chronology is overstated

**M169, M497**

The assertion that all protocols were archived before outcome inspection contradicts `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md:1–7`.

That amendment explicitly acknowledges inspection of the first five studies before subsequent fidelity corrections and expansion.

Distinguish the original prespecified criteria from postexecution corrections and later additions. The original protocol also sets a substantive AUROC-change threshold of 0.02 (§6, lines 76–84). Neither Ross nor Bolton reaches it on the primary AUROC contrast.

### C4. Pipeline paragraph mixes incompatible denominators

**M321, A34**

The reported omission and false-positive counts belong to the full high-coverage cohort. The surrounding RD estimates belong to restricted landmark cohorts.

| Quantity | Full cohort | Corresponding landmark cohort |
|---|---:|---:|
| Raw eMAR insulin false positives | 11,141 | **6,836** |
| Clean eMAR-only MgSO₄ omissions | 781 | **427** |
| Clean eMAR-only KCl omissions | 476 | **354** |
| Clean eMAR-only insulin omissions | 258 | **152** |

Verified against `table_p2_five_paradigm_benchmark.csv:4–5,49–50,54–55` and independently recomputed from the live warehouse using the landmark eligibility criteria.

Retain the full-cohort counts only with an explicit denominator change.

### C5. KCl interpretation contradicts the sensitivity analysis

**M299, M445**

`table_p3a_clockA_triangulation.csv:41,43` shows:

| KCl analysis | 11 | 01 | 10 |
|---|---:|---:|---:|
| Primary | 76.0% | 79.4% | 81.4% |
| Excluding maintenance fluids | 75.0% | 78.5% | 81.3% |

The 11-versus-10 continuous comparison is statistically significant in both analyses, in the opposite direction to the expected pharmacodynamic response (*P*=.000074 and .000030).

Replace “no separation because of concurrent maintenance potassium” with **no separation in the expected direction, persisting after maintenance-fluid exclusion**.

### C6. Wang equivalence results are assigned to the wrong database scope

**A47**

`table_m3_p5_exact_meq_and_authoritative_benchmarks_v24.csv:14–18` contains three MIMIC-IV contrasts and two NWICU contrasts.

| Scope | Within ×1.10 | Within ×1.25 |
|---|---:|---:|
| MIMIC-IV | **2/3** | **3/3** |
| NWICU | **2/2** | **2/2** |
| Combined selected contrasts | **4/5** | **5/5** |

The calculations and M629 are correct. Remove the MIMIC-IV-only attribution in A47.

**M415** also calls +0.03 and +0.17 pp adjusted RDs. These are **differences between adjusted RDs**. The underlying NWICU estimates are +0.135→+0.164 pp and −0.688→−0.513 pp.

### C7. Ross worklist denominator is incorrect in Discussion

**M473**

The 8.64% applies to **2,211 prioritized patient-days**, involving 1,294 admissions and 1,245 unique patients.

Source: `R2_PMC13635169_ivos_worklist_audit.csv:3`.

Replace “8.64% of prioritized patients” with “8.64% of prioritized patient-days.”

### C8. Formulary rationale contains inaccurate endpoint and precision descriptions

**F12, F14, F647–709**

- **F12:** Methylprednisolone acute PD uses a glucose increase ≥40 mg/dL with baseline glucose <180 mg/dL. The ≥200 mg/dL threshold belongs to the landmark outcome. See `scripts/v2_12_pillar3_clockA_triangulation.py:208–213`.
- **F14:** Hyperkalemia-related insulin is grouped descriptively with systemic insulin, but MIMIC-IV landmark analyses explicitly exclude flagged hyperkalemia rescue. The rationale omits this distinction. The source token has 78.2% IV, 0% SC, and 21.8% unresolved routes, with a minimum patient denominator of 1,041.
- **F647–709:** All 63 tokens with a zero minimum denominator receive the generic confidence-interval half-width explanation. For these tokens, one discordance rate is undefined. Specifically, 46 lack an Rx denominator and 17 lack an administration denominator.

### C9. Methods and Figure 1 disagree about the architecture

**M125, M219, M733, A17**

- Figure 1 lists five visual source groups and seven physical tables.
- The warehouse additionally queries `poe_detail`, bringing the listed medication-source tables to eight when this route-resolution dependency is included.
- The five stages described in M125 differ from the five stages actually displayed in Figure 1.
- A17 claims conflicting detail routes are flagged in both package and warehouse. The package explicitly detects conflicts, but `scripts/v2_10a_build_mimic4.py:287–310` uses `MAX()` for route aggregation.

Reconcile the physical-table count, stage definitions, and package-versus-warehouse implementation claims.

### C10. SHA-256 appendix claim is stale

**A3, Protocol v2.5:44,110**

Beyond the expected manuscript mismatch, the appendix digest embedded in v2.5 line 44 is also stale.

| Artifact | Recorded SHA prefix | Live SHA prefix |
|---|---|---|
| Manuscript | `0bf3f7884cce` | `42a0264111b2` |
| Appendix | `746ddb53d3e3` | `0f7f19f0d9dc` |

The appendix digest is outside the formal 45-entry registry. Both new supplementary CSVs are also outside that registry.

Update the final closure manifest after corrections.

---

## 2. Moderate Rigor / Statistical Precision Items

| Location | Finding and recommended correction |
|---|---|
| M67, M465 | Wang’s 32-trial benchmark found higher agreement in a **post hoc exploratory subgroup of 16 closely emulated trials**. “Demonstrated that agreement hinges on” is too categorical. [Original JAMA article](https://jamanetwork.com/journals/jama/fullarticle/2804067) |
| M133, M239, M441 | The *r*1 and *r*2 identities are mathematically correct relative to the operational reference. State that qualification at first definition. *r*3 measures admission-level upstream evidence among `Rx−/Admin+` admissions. It cannot establish a specific failed join or prove that a corresponding valid order existed. |
| M137, A14 | The 13 curated tokens represent **10 ingredient families**, with heparin split into two scenarios. Scenario construction uses broader ontology matching. For example, the separate `kcl` token is Tier 3 but contributes relevant ICU records. Describe the 13 as representative core flags. |
| M145, M299, M347 | Mann–Whitney tests apply to continuous changes. In NWICU methylprednisolone, 11-versus-10 gives *P*=.000250, but 01-versus-10 gives **.001149**. Identify the comparison explicitly. |
| M299 | Vancomycin 337/3944 is the **testing fraction (8.54%)**. The 95.5% positivity rate uses 337 tested admissions. Correct the parenthetical placement. |
| M299, M433, M445 | “Confirmed” genuine exposure exceeds the biomarker evidence. MIMIC-IV MgSO₄, warfarin and therapeutic heparin fail equivalence testing (*P*=.581, .107 and .999). The MIMIC-IV methylprednisolone adjusted 11-versus-10 and 01-versus-10 comparisons also yield *P*=.309 and .120. |
| M149 | Aalen–Johansen CIFs are calculated descriptively in `v2_13_pillar3_clockB_distortion_and_competing.py:70–91`. The claim that all competing-risk estimates underwent 1000 bootstraps is unsupported. Stage ≥2 and 48-hour active-comparator analyses use **250** bootstraps. |
| M149, M315, A30 | The warehouse retains exits at exactly 24 hours, including 36 primary admissions. Specify the inclusive convention. The 24-hour landmark includes exposure from −6 hours, a 30-hour ascertainment window. |
| M315, M445, A33 | The 333 CSURG patients are verified, but the warehouse identifies the admitting service and ICU timing without demonstrating elective admission status. The post hoc adjustment supports sensitivity to case mix. “Driven by” and “stemmed from” are stronger than warranted. |
| M315, M465 | ACORN evaluated a randomized treatment comparison using highest AKI stage or death by day 14, OR 0.95 (95% CI 0.80–1.13). An exposure-source ΔRD is a different estimand. Remove “directionally aligned.” [ACORN trial](https://pubmed.ncbi.nlm.nih.gov/37837651/) |
| M329, M441, M449 | Workflow Shapley shares quantify explained variation. They cannot establish which clinical processes governed discordance or whether intrinsic pharmacology carries cross-hospital rankings. |
| M333, M449 | Calibration slopes exist for **10/25** cells. All 25 have valid draws. PPV drift is a plausible contributor to QBA failure, with methylprednisolone providing an explicit counterexample to a deterministic explanation. |
| M345, A38 | NWICU biochemical summaries use **maximum** 6–36-hour laboratory values minus baseline. State this explicitly. Confirmed-only methylprednisolone has just 24 observations, SE 17.23. Avoid implying biological confirmation of nonexecution. |
| M359, M413, M433 | Define “4/4 drifted” as detectable paired differences in selected structural/operational contrasts. Ross’s joint-yield measure explicitly adds an eligibility condition. Bolton’s frozen FPR-targeting thresholds yielded empirical FPRs of 10.65% and 9.59%. |
| M395, M417 | The 66 blinded-drug exclusions belong to **full v3.1**, not the v2.2 approximation. Jagesar’s reference is steroid-order positivity. The observed loss does not establish missed administered treatment at the original ≥120 mg threshold. |
| M169, A43–46 | Specify the algorithmic prescreen and LLM-assisted screening of 579 candidates. Distinguish the original 147-record negative-control snapshot from the later expanded **174-record** audit, including 18 XML inspections. Protocol v1.4:64 explicitly distinguishes them. |
| D5, A18 | D5 promises all seven Bolton adaptations in Appendix S1. A18 does not enumerate them. The complete list exists in the frozen scorecard’s `key_caveat` field. |
| A36 | The 99.62% `verifiedtime=entertime` claim lacks an independently auditable numerator and denominator in the supplied aggregate CSVs/JSONs. Provide supporting evidence or remove it. |

**Additional inference limitation:** Acute ANCOVA uses HC3 errors, and differential-misclassification tests use admission-level Fisher/χ² tests. Neither accounts for repeated admissions within patients. Disclose this alongside the patient-clustered landmark inference and the absence of multiplicity adjustment.

---

## 3. Minor Polish / Typos / JMIR Style

### References

- **M643, Ref 1:** Published initials are Girbes **A** and Elbers **P**, rather than ARJ and PWG. [PubMed](https://pubmed.ncbi.nlm.nih.gov/36154811/)
- **M647, Ref 3:** Correct the byline to **Wang SV, Schneeweiss S, RCT-DUPLICATE Initiative**. Franklin is a collaborator, not the third named byline author. [JAMA](https://jamanetwork.com/journals/jama/fullarticle/2804067)
- **M697, Ref 28:** **No typo.** `CAnonical Time-series CHaracteristics` is the publisher’s exact title and intentional capitalization. [Springer](https://link.springer.com/article/10.1007/s10618-019-00647-x)
- **M661, M663, M669:** Add an access date to the repository citation and persistent URLs or identifiers for references 11 and 14. [JMIR reference guidance](https://support.jmir.org/hc/en-us/articles/115001333067-How-should-references-be-formatted-Which-journal-style-should-I-choose-when-using-EndNote-or-other-reference-management-software)

### Formatting and wording

- **M321, M333:** Six literal tab characters have corrupted LaTeX `\text{...}` expressions. Restore the missing backslashes.
- **M71:** No direct numerical result spoiler remains. “Nowhere is the gap ... sharper” and “routinely receive” remain unsupported generalizations.
- **M145:** TOST appears before its expansion in the same paragraph.
- **M43:** Expand MIMIC-IV independently in the abstract.
- **M413–473:** Expand AUROC, MAP@3, TPR and FPR at first narrative use for readability. XML and STAT also deserve clarification.
- **M555–621:** PRISMA-ScR occurs twice before the abbreviation list and four times counting the appendix descriptions. No listed abbreviation falls below three when all manuscript components are counted. AI, API, SQL, IQR, CI and SE are recognized exceptions. [JMIR abbreviation guidance](https://support.jmir.org/hc/en-us/articles/360000249272-Which-abbreviations-don-t-need-to-be-expanded)
- **M315–349:** Standardize `.060` to `.06`, `.090` to `.09`, `.010` to `.01`, and `.018` to `.02` where appropriate. [JMIR statistical guidance](https://support.jmir.org/hc/en-us/articles/360019690851-Guidelines-for-Reporting-Statistics)
- **A31:** The *r*2 90th percentile is 32.43% using the rounded atlas rates and **32.42%** using full-precision counts. Document the rounding convention.
- **M629:** Clarify that 19.20 million represents all NWICU eMAR rows, of which 9.78 million are `Confirmed`.
- **M733–753:** Include figures in the initial review manuscript and upload separate high-resolution files. [JMIR supplementary-file guidance](https://support.jmir.org/hc/en-us/articles/115002199367-What-are-the-guidelines-for-supplementary-files-figures-multimedia-appendices-additional-material-for-reviewers-editors-only)

---

## 4. Verified Clean Checks

| Audit item | Result |
|---|---|
| Formulary arithmetic | **PASS** — 13+22+235+438+20=728. Remaining 715=22+235+438+20. |
| New English formulary CSV | **PASS** — 728 unique tokens, exact 708+20 union, zero missing rationales, zero Chinese characters, zero discrepancies across shared source fields. |
| Embedded exclusion percentages | **PASS** — calcium gluconate sliding scale 95.04%/94.70%, glucose gel 98.69%. |
| Formulary structure | **PASS** — 541 parents, tiers 161/109/438, route tracks 213/467/28, 442 residual unresolved-route tokens. |
| Cohort counts | **PASS** — MIMIC-IV 152,394/82,976, historical 145,614/80,327, NWICU 56,492/25,156, eICU 109,253/151 hospitals. |
| Table 1 | **PASS** — all nine commit prefixes and corresponding source classifications agree. |
| Formulary distributions | **PASS** — 270 tokens, 240 parents, both medians/IQRs, 114/60/137 threshold counts, 48-hour medians 10.17%/6.39%. |
| Table 2 | **PASS** — all 11 rows agree with master and scenario CSVs, including therapeutic heparin 2.62%/5.08%. |
| Withholding strata | **PASS** — independently reproduced warfarin 2603 admissions/1667 patients, 189/500, insulin 21,362 admissions, 4507/8058, 3988/4507 and six timestamp ties. |
| Clock B | **PASS** — independently reproduced all six MIMIC-IV ΔRDs, Shapley contributions and 30 pipeline estimates. Reported primary CIs and empirical P values agree. |
| Active comparators | **PASS** — −3.56/−4.91 pp, intersections 4128/1570, reclassifications 8/1, stage ≥2 −2.37 pp and 48-hour −1.70 pp. |
| MgSO₄ CSURG | **PASS** — 151/333 events, 26/59 neither exposed, 135/302 administration-negative, 274/333 Rx, 31/333 Admin. Refit −0.9523, −0.0800 and −0.2359 pp. |
| Workflow models | **PASS** — independently reproduced *R*²=.738642/.492754, leading Shapley shares, AMEs, seven-variable timing Δ*R*²=.011474/.022786, broad .031673/.029410 and eight-variable *P*=.113945. |
| QBA | **PASS** — patient-disjoint holdout, 19/20 prevalence improvements, 1/5 unanimous RD improvements, five PPV-gap pairs and both tipping-point ranges. |
| NWICU | **PASS** — 19,196,614 total rows, 9,783,138 Confirmed, 7,123,564 Applied. All reported forensic percentages and nine biochemical means/SEs reproduced. |
| Rank transfer | **PASS** — overall and unseen correlations, calibration, MAEs and shared-parent counts 14/108 and 13/102 agree. |
| PMC screening | **PASS** — 1142 unique records →579→89→85→11 after applying the v2.4 reclassification overlay. Four NWICU matches, two eligible, both evaluated. |
| New 11-study matrix | **PASS** — all 11 IDs, PMCIDs, source fields, analytical scopes, primary estimates, CIs and verbatim caveats match the frozen scorecard. Nine MIMIC-IV-only and two dual-database evaluations. |
| Table 3 | **PASS** — all 11 primary contrasts and available CI boundaries match. Jiang meets ×1.10. Ross, Bolton, Wang and both forensic studies agree numerically. |
| Citation sequencing | **PASS** — 1–41 strictly sequential on expanded first appearance, zero abstract citations and zero heading citations. All named pairings and Figure 2 references [21]/[22] match. |
| JMIR structure | **PASS** — 124-character non-result title, seven authors, four equal-contribution markers, IMRaD H3 counts 7/7/6, all three tables six columns. |
| Word counts | **PASS** — abstract 429 words excluding labels and 434 including labels. Approximately 9036 words including figure legends under a Word-like counting convention, below JMIR’s recommended 10,000 words. [JMIR word-count guidance](https://support.jmir.org/hc/en-us/articles/115002798327-Manuscript-Length-and-Word-Count-Guidelines) |
| Text cleanup | **PASS** — zero leading-zero P values, zero `2.5-layer`, zero `Box 1`, zero replication protocol IDs outside Table 3 and its footnote. |
| Protocol v2.4 | **PASS — 46/46** SHA-256 digests verified, including bare filenames. |
| Protocol v2.5 | **PASS for expected scope — 44/45** registry entries verified. The manuscript is the sole formal-registry mismatch. |

Numerical verification included independent aggregate recalculation and selected model refits. Bootstrap confidence intervals were checked against frozen outputs without rerunning the entire bootstrap workflow.

---

## 5. Expected Pre-Submission Placeholders

These are acknowledged and excluded from the critical-defect count.

| Location | Remaining item |
|---|---|
| M9 | `[confirm Qin vs Tan]` |
| M21 | `[Degree]` |
| M21 | `[confirm institutional email & phone]` |
| M23 | Author degrees, ORCIDs, email and authorship confirmation note |
| M543 | `[REPOSITORY URL / ZENODO DOI TO BE INSERTED]` |
| M551 | CRediT authors’ contributions |

The funding statement is present at M527. Grant ownership and author identities require human confirmation. Disclose the documented AI-assisted screening through JMIR’s submission disclosure process. [JMIR generative AI policy](https://support.jmir.org/hc/en-us/articles/13387268671771-JMIR-Publications-Editorial-Policy-on-the-use-of-generative-AI-during-manuscript-preparation)

---

**Final recommendation:** Hold the public push and submission until the factual corrections, publication-file exclusions and final hash refresh are complete. The verified numerical results support retaining the main scientific findings with more precise interpretation. A wholesale analytical rerun is unnecessary on the evidence reviewed.