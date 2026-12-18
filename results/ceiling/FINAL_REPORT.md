# Corrected ceiling audit: final report

Date: 2026-12-16. Paper rev22 was not edited. Nothing was submitted, pushed, uploaded, posted, emailed, or sent.

## Bottom line

1. Recoverable signal exists in the frozen reduced graph plus training supervision. It is concentrated by disease group, not uniform.
2. A target-label-free ensemble of gradient boosting, matrix factorization, and phenotype donor vote reached five-seed macro13 mean reciprocal rank 0.022720 plus or minus 0.001873. BioPathNet scored 0.012229. Degree plus PageRank consensus scored 0.012066.
3. The ensemble beat BioPathNet on macro13 and micro mean reciprocal rank in every seed. Micro values were ensemble 0.014626 plus or minus 0.000322 and model 0.012526. Six-group macro values were ensemble 0.027989 plus or minus 0.002814 and model 0.013585.
4. The ensemble beat the model in 9 of 13 units and 4 of 6 co-withholding groups. It lost in progeria and maturity-onset diabetes groups. This is mixed evidence, not a universal model verdict.
5. No universal ceiling was established. Oracle donor values are test-label-selected benchmarks with matched-random calibration. They are not upper bounds.
6. The fine indistinguishability ceiling is vacuous. Rich profiles make almost every gene unique, so an oracle ordering can place test genes first without proving deployable signal.

## Toy example

Suppose 100 genes share one profile and one gene is true. A profile-only rule must tie all 100. Its expected reciprocal rank is about 0.052. That is a real profile ceiling. If each gene has a unique profile, the same calculation gives a ceiling near 1. That only proves genes are distinguishable. It does not prove a deployable rule knows which unique gene is true.

## Exact inputs and leakage audit

1. Beast route verified, HEAD 04bb3da. Beast is not deeprig.
2. Exact exports: `/path/to/regrade/extract/persist/data_processed/m2/lodo_exports/<unit>_keep_disphe/`.
3. Saved baselines: `/path/to/regrade/outputs/baselines/<unit>_keep_disphe.npz`.
4. `train1.txt` is byte-identical in all 13 units, 1,431,945 rows, SHA-256 `b8896bb43d1daf2b02ac6223cb249a871a7936cfdbf2a64a9cb79fbf69d99ef7`.
5. Strip `counts.train1` is 1,420,095. The 11,850-row gap equals disease-phenotype rows retained in `keep_disphe`. The strip count is stale for the shipped file.
6. Eligible donors are retained `train2.txt` sources, 547 to 637 per unit. Overlap with target, cluster mates, ancestors, and overlap-stripped diseases is zero in every unit.
7. Target train2 rows are zero. No direct background edge from target to test, valid, or known positive genes exists. Background `ASSOCIATED_WITH` rows are phenotype to gene only.
8. Six co-withholding groups: c1_progeria, c2_ad_familial, c3_pd, c4_mody, c5_ndm, c6_singletons. Rev22 Supplementary Table S3 omits Alzheimer disease 18 from the familial Alzheimer withheld set. Strip list governs.
9. Valid labels were used only as known-positive filtering and final grading or labelled diagnostics. They were not used for features, training, donor selection, weights, or tuning in deployable arms.
10. Eligibility itself is test-informed by design because strip lists used withheld-key overlap. Correct wording is no additional target-label use, not fully test-blind.

## Locked grading reproduction

1. Disease to gene only, export-gene candidates, non-target known positives removed, pessimistic ties.
2. Model macro13: mean reciprocal rank 0.012229, Hits at 10 0.019993, Hits at 100 0.088397.
3. Consensus macro13: 0.012066, 0.025059, 0.102006.
4. Degree macro13 mean reciprocal rank 0.003737. PageRank diffusion macro13 mean reciprocal rank 0.006650.
5. Independent recount matched claimed aggregates at tolerance 1e-9. Degree, PageRank, and consensus reproduced exactly in multiple arms.

## Deployable signal

1. Single-seed ensemble macro13 mean reciprocal rank was 0.024724, Hits at 10 0.043482, Hits at 100 0.157437.
2. Five-seed paired rerun lowered the estimate to macro13 mean reciprocal rank 0.022720 plus or minus 0.001873. Use the five-seed value.
3. Gradient boosting alone fell to five-seed macro13 0.017557 plus or minus 0.001946. Original single-seed 0.020115 was above every paired seed.
4. Components were each below the model on micro mean reciprocal rank in every seed. Ensemble micro advantage is a combination effect.
5. Ensemble mean rank remained worse than model and consensus. The advantage is top-rank recovery, not whole-list ranking.
6. Disclosed-band removal lowered ensemble macro13 mean reciprocal rank by 0.001201 plus or minus 0.001529, about 5.3 percent. Band-removed ensemble remained above the model in every seed. Correct wording is partial band dependence, not band-driven and not band-independent.
7. Removing all 768,844 phenotype-to-gene edges left ensemble macro13 at 0.021238 plus or minus 0.001556. Gradient boosting alone fell to 0.011860 plus or minus 0.000999 and no longer beat the model. Ensemble advantage does not depend only on phenotype-to-gene edges. Gradient boosting advantage does.
8. Target-agnostic gradient boosting scored macro13 0.006842. Generic popularity does not explain the ensemble result.
9. Hyperparameter predeclaration timing remains unverifiable from artifacts. Nested validation was not rerun in the robustness arm.

## Donor oracle calibration

1. Controls top-K oracle true macro13 mean reciprocal rank was 0.054025. Degree-by-distance matched-random mean was 0.015720. Rich supervision-degree matched-random mean was 0.023760. True values were at or above the 95th percentile in 10 of 13 units under both nulls.
2. Greedy donor oracle refined true macro13 mean reciprocal rank was 0.141778. Degree-by-distance random mean was 0.061225. Rich random mean was 0.098785. True macro exceeded all 1,000 paired rich macro replicates.
3. Rich per-unit greedy percentiles were at or above 95 in 9 of 13 units. Hutchinson-Gilford progeria was 12.0, Fontaine progeroid 82.0, mandibular hypoplasia-deafness-progeroid 91.4, transient neonatal diabetes 3 86.8.
4. Band-excluded greedy true macro13 was 0.132735 against rich band-excluded random mean 0.096621. Eight of 13 units were at or above the 95th percentile.
5. Selection multiplicity is large. Random greedy search alone reached macro13 mean reciprocal rank 0.098785 under rich matching, about 8.1 times the model. Never quote 0.141778 without its random level.
6. Oracle excess supports transferable structure in most units. It does not prove a deployable rule can find the donors without answers.

## Controls

1. Sixteen ranking, tie, filtering, donor exclusion, and random-repetition unit tests passed.
2. Planted synthetic disease control passed 13 of 13 with oracle mean reciprocal rank 1.0.
3. Visible-disease control passed 13 of 13 with oracle mean reciprocal rank 1.0. These validate plumbing, not sensitivity.
4. Partial-copy controls passed exact tie arithmetic in 780 replicates. Oracle mean reciprocal rank rose from 0.0368 at copy fraction 0.25 to 0.1023 at 0.75.
5. Matched-random arms used 1,000 sets per unit. Full oracle selection repeated on every set.

## Indistinguishability ladder

| Profile | Classes per unit, mean | Median test class size | Average-tie MRR value |
|---|---:|---:|---:|
| Primary fine, 55 features | 16,537 | 1.0 | 0.998442 |
| Moderate, 20 features | 15,246 | 1.0 | 0.962585 |
| Core, 8 features | 6,206 | 2.2 | 0.511504 |
| Coarse ladder 1, 8 features | 1,254 | 38.9 | 0.114406 |
| Coarse ladder 2, 4 features | 31 | 1,893.8 | 0.003414 |

1. Fine and moderate profiles are near injective. Their values are vacuous as signal evidence.
2. Average-tie value is expected performance under random within-class ordering for a stated profile, with an attainable ordering and assignment bound reported in the arm. It is not a universal ceiling.
3. Only the very coarse 31-class profile falls below the model. That bounds only that coarse profile.
4. Adamic-Adar common-neighbor scoring reached macro13 mean reciprocal rank 0.011552 and Hits at 10 0.0270, close to model and consensus.
5. Distance and two-hop arms were near zero under pessimistic ties because most test genes share distance 2 with about fifteen thousand blockers. That is a tie penalty, not proof proximity has no signal.

## Per-disease verdicts

1. Signal above rich greedy oracle null: Werner syndrome, Alzheimer disease 3, Parkinson disease 25, late-onset Parkinson disease, renal cysts and diabetes syndrome, maternally inherited diabetes and deafness, permanent neonatal diabetes with pancreatic and cerebellar agenesis, permanent neonatal diabetes mellitus, permanent neonatal diabetes mellitus 1.
2. No oracle excess: Hutchinson-Gilford progeria syndrome. Greedy rich percentile 12.0 and controls rich percentile 58.9.
3. Mixed or unresolved oracle excess: Fontaine progeroid syndrome, mandibular hypoplasia-deafness-progeroid syndrome, transient neonatal diabetes mellitus 3.
4. Deployable ensemble was weakest in progeria units and transient neonatal diabetes 3. It was strongest in Alzheimer disease 3, Parkinson units, and permanent neonatal diabetes mellitus.

## AGY and Kimi adjudication

1. Both reviewers rejected universal ceiling language. Accepted.
2. Both required oracle family naming and matched-random calibration. Done for top-K and greedy families, including rich and band-excluded arms.
3. Both required valid-label ruling. Done: filter and grading only.
4. Both flagged fine profile vacuity. Accepted. Ladder belongs in appendix with class sizes.
5. AGY flagged unpaired band RNG and single-seed strong result. Fixed with paired five-seed rerun. Band independence claim was corrected to partial dependence.
6. Kimi required target-label-free wording, macro plus micro plus six-group reporting, and mixed claim. Accepted.
7. Remaining limits: hyperparameter timing unverifiable, nested validation not rerun, phenotype provenance cannot be separated from legitimate background knowledge by ablation alone, percentiles lack multiplicity and dependence adjustment.

## Rev23 placement recommendation

1. Main text: compact strong ensemble result with five-seed mean, micro and six-group values, mixed groups, partial band dependence, and no universal ceiling claim.
2. Main text if space: calibrated oracle excess, true value beside rich random mean, never oracle level alone.
3. Appendix: input audit, controls, rich nulls, donor selections, profile ladder, nested validation, pathway diagnostic, AGY and Kimi adjudication.
4. Omit: uncalibrated oracle level, fine profile ceiling as evidence, old 0.906 value, universal impossibility claim.
5. Rev22 central claim needs narrowing if rev23 uses this audit. BioPathNet still trails consensus on primary filtered shortlists, but frozen inputs contain more extractable signal than BioPathNet or consensus captured.

## Files

1. Protocol: `PROTOCOL_FROZEN.md`.
2. Final summary: `merged/final_summary.json` and `merged/final_per_unit.csv`.
3. Inputs: `inputs/INPUTS_REPORT.md`.
4. Donor: `donor/DONOR_REPORT.md`.
5. Controls: `controls/REPORT.md`.
6. Indistinguishability: `indistinguishability/REPORT.md`.
7. Strong method: `strong-method/REPORT.md` and `merged/strong-robustness/REPORT.md`.
8. Calibration: `merged/calibration/CALIBRATION_REPORT.md`, `merged/rich-null/REPORT.md`, `merged/greedy-rich-null/REPORT.md`.
9. Recount: `recount/HOSTILE_REVIEW.md` and `merged/recount-final/REPORT.md`.
10. Reviews: `agy/AGY_REPORT.md`, `kimi/KIMI_REPORT.md`, `merged/review2-agy/AGY2_REPORT.md`, `merged/review2-kimi/REPORT.md`.
