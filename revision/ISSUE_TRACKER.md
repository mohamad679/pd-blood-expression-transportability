# Revision issue tracker

Status as of phase-2 local drafting, 22 October 2026. `DONE` means the phase-1 extraction or audit is complete; it does not mean the manuscript change or later diagnostic analysis is complete. PPMI aggregates and full number trace remain in `~/PPMI_private/revision_outputs/`. The earlier allegation that the manuscript lacked a title was withdrawn: both inventoried versions have titles, and the author confirmed `MANUSCRIPT_PRIVATE_REVISED.md` as canonical. The obsolete I-17 entry was removed. No `MJ-11` entry exists in the repository files; any external review checklist carrying that allegation must likewise be corrected before use.

| ID | Phase-1 status | Evidence / next action |
|---|---|---|
| I-01 | FUTURE | Representation versus transport mechanism: phase 2 design, phase 3 diagnostics. The low-end λ choices raise an overfitting hypothesis, not a resolved explanation. |
| I-02 | PARTIAL | GEO characteristics and private PPMI candidate aggregates extracted; disease duration, H&Y, individual treatment timing and reliable subcohort assignment not in current candidate bundle. |
| I-03 | FUTURE | Estimand and unconditional uncertainty: phase 2/3/4. Phase 3 must independently reproduce private Table 3 from the locked models and locked input matrix because post-lock prediction files lack a public pre-score reference hash. |
| I-04 | DONE FOR P1 | Pooled model specification, coefficients, gene list and 26 boundary decisions extracted; manuscript update is phase 4. |
| I-05 | FUTURE | Baseline contrasts and calibration analysis: phase 2/3. |
| I-06 | FUTURE | Secondary metric intervals: phase 2/3. |
| I-07 | FUTURE | Literature and framing: phase 4. |
| I-08 | DONE FOR P1 | PROBE chip proxy computed post hoc, GEO-only, from frozen outer splits; below-chance CV is not evidence that chip has no effect. |
| I-09 | DONE FOR P1 | Nine eligible within-batch × fold cells reported with weighted and unweighted means. |
| I-10 | PARTIAL | M4/M5 panel coefficients and marker union extracted; CBC validation and panel ablation are later phases. |
| I-11 | NOT AVAILABLE | Only the 239 selected GENEPARK rows are present in prepared metadata; comparison with 199 excluded rows requires full 438-record source metadata. |
| I-12 | DONE FOR P1 | 173 panel memberships, 172 distinct IDs; ENSG00000196663 occurs in two panels. |
| I-13 | FUTURE | Primary gene-candidate eligibility and panel exclusion: phase 2/3/4. |
| I-14 | FUTURE | Tuning-scale diagnostic: phase 2/3/4. |
| I-15 | FUTURE | Deliberate limitation, not a primary-analysis change. |
| I-16 | DONE FOR P1 | Two source-trained age controls and source-specific correlations identified; manuscript update later. |
| I-18 | FUTURE | Declarations and author details: phase 4/5. |
| I-19 | FUTURE | Methods structure: phase 4. |
| I-20 | DONE FOR P1 | GitHub repository currently private; second-lock ZIP contains 22 selected files, not a full public code snapshot. |
| I-21 | FUTURE | References: phase 4. |
| I-22 | FUTURE | Calibration figure revision: phase 3/4. |
| I-23 | FUTURE | Overclaim edit, including title scope (one MAD-filtered linear workflow was tested): phase 4. |
| I-24 | FUTURE | TRIPOD+AI: phase 4/5. |
| I-25 | PARTIAL | Available sample-row and selected-participant counts assembled; missing group-specific pre-QC and complete donor-level flow. |
| I-26 | FUTURE | Abstract: phase 4. |
| I-27 | FUTURE | Table footnotes and terminology: phase 4. |
| I-28 | PARTIAL | Midrank/tie rule, annotation and pooled tuning identified; median/IQR zero-count fraction cannot be reconstructed from rank-only candidate bundle. |
| I-29 | DONE FOR P1 | Of 93 missing collection months, 30 have a matched record with blank month and 63 have no matched baseline collection record. |
| I-30 | FUTURE | Permutation reporting: phase 4. |
| I-31 | FUTURE | Keywords: phase 4. |
| I-32 | FUTURE | Panel rationale: phase 4. |
| I-33 | E3 SCOPE APPROVED; EXECUTION PRECHECK PENDING | On 1 December 2026 the investigator supplied the DPC's approval of the amended data-use request. E3 may proceed as a post-primary exploratory analysis after the original approval email and submitted attachment are retained, technical isolation is verified, and the E3-only preflight passes. Separate manuscript review and E9 eligibility remain distinct. See `reports/PHASE_2_ACCESS_GATE.md`. |
| I-34 | FUTURE | Journal and submission package: phase 5. |
| I-35 | DONE FOR P1 | Existing figure and Online Resource files inventoried; completeness/integration is phase 4/5. |

Phase-1 number trace remains **partial**: the full private census has 463 numeric tokens, 65 without a candidate numeric source, and all matched candidates require statistic-level verification. See `reports/PHASE_1_REPORT.md`.

The author requested no further Phase-1 number-trace pass; complete tracing is deferred to the Phase-4 manuscript review. The two identified individual-level auxiliary exports were moved from Downloads to `~/PPMI_private/source_exports/`, verified by SHA-256, and their Downloads copies removed before any Phase-2 work.
