# OptimusKG v2.0 edge accounting (rev71 verification)

Sources: source per-label counts `~/workspace/sina-platform-pull/reports/m1/trackd_characterization.md` (Edge labels table) and `~/workspace/sina-platform-pull/configs/m2_trackd_relations.yaml` (same counts, measured 2026-07-24). Kept per-label counts `~/workspace/sina-platform-pull/reports/SINA_PAPER.md:51` and `~/workspace/sina-platform-pull/reports/reviewer_response_phase0.md` section 3 (ten families summing to 1,431,945); cross-checked against train1 relation rows in `~/workspace/disease-held-out-benchmark/public-repo/results/inputs/inputs_relations.csv` / `INPUTS_REPORT.md` section 7 (ASSOCIATED_WITH 768,844 = PHE-GEN kept; INTERACTS_WITH 642,963 = GEN-GEN 275,220 + BPO-GEN 147,477 + CCO-GEN 94,150 + MFN-GEN 82,362 + PWY-GEN 43,754; PHENOTYPE_PRESENT 11,850 = DIS-PHE kept; PARENT 1,125 = DIS-DIS kept; remaining small drug relations sum to 7,163 = DRG-GEN 5,310 + DRG-DIS 1,853). Trimming rule: `~/workspace/disease-held-out-benchmark/public-repo/code/exports/m2_build_trimmed_taskg.py` `_select_brg_edges` with `message_passing_labels` in `public-repo/configs/m2_trimmed_taskg.yaml`. Supervision pool 191,953: `~/workspace/sina-platform-pull/reports/m2b/trimmed_taskg_report.md`. Anatomy CNS add-back 1,397,674: `~/workspace/sina-platform-pull/configs/m2c_ana_cns.yaml` (kept_ana_edges; anatomy_gene_rows 8,787,955).

| label | source | kept background | supervision pool | omitted anatomy-gene | other omitted |
|---|---:|---:|---:|---:|---:|
| ANA-ANA | 17,082 | 0 | 0 | 0 | 17,082 |
| ANA-GEN | 8,787,955 | 0 | 0 | 8,787,955 | 0 |
| BPO-BPO | 44,494 | 0 | 0 | 0 | 44,494 |
| BPO-GEN | 158,410 | 147,477 | 0 | 0 | 10,933 |
| CCO-CCO | 4,639 | 0 | 0 | 0 | 4,639 |
| CCO-GEN | 105,309 | 94,150 | 0 | 0 | 11,159 |
| DIS-DIS | 44,215 | 1,125 | 0 | 0 | 43,090 |
| DIS-GEN | 9,734,774 | 0 | 191,953 | 0 | 9,542,821 |
| DIS-PHE | 157,144 | 11,850 | 0 | 0 | 145,294 |
| DRG-BPO | 62 | 0 | 0 | 0 | 62 |
| DRG-DIS | 70,380 | 1,853 | 0 | 0 | 68,527 |
| DRG-DRG | 1,345,376 | 0 | 0 | 0 | 1,345,376 |
| DRG-GEN | 20,694 | 5,310 | 0 | 0 | 15,384 |
| DRG-PHE | 13,758 | 0 | 0 | 0 | 13,758 |
| EXP-BPO | 2,260 | 0 | 0 | 0 | 2,260 |
| EXP-CCO | 13 | 0 | 0 | 0 | 13 |
| EXP-DIS | 2,391 | 0 | 0 | 0 | 2,391 |
| EXP-EXP | 2,443 | 0 | 0 | 0 | 2,443 |
| EXP-GEN | 2,989 | 0 | 0 | 0 | 2,989 |
| EXP-MFN | 47 | 0 | 0 | 0 | 47 |
| GEN-GEN | 327,924 | 275,220 | 0 | 0 | 52,704 |
| MFN-GEN | 90,933 | 82,362 | 0 | 0 | 8,571 |
| MFN-MFN | 12,587 | 0 | 0 | 0 | 12,587 |
| PHE-GEN | 793,279 | 768,844 | 0 | 0 | 24,435 |
| PHE-PHE | 24,862 | 0 | 0 | 0 | 24,862 |
| PWY-GEN | 46,977 | 43,754 | 0 | 0 | 3,223 |
| PWY-PWY | 2,819 | 0 | 0 | 0 | 2,819 |
| **TOTAL** | **21,813,816** | **1,431,945** | **191,953** | **8,787,955** | **11,401,963** |

Check: 1,431,945 + 191,953 + 8,787,955 + 11,401,963 = 21,813,816 exactly. Kept background is 6.56% of source edges. Supervision pool is a subset of DIS-GEN (191,953 of 9,734,774); the other 9,542,821 DIS-GEN edges (non-cluster diseases) sit in other omitted. ANA-ANA (17,082, anatomy hierarchy) is in other omitted, not in the anatomy-gene bucket; anatomy family total including ANA-ANA would be 8,805,037. Hierarchy labels (BPO-BPO, CCO-CCO, MFN-MFN, PWY-PWY, PHE-PHE, ANA-ANA) and DRG-PHE are in the allowed message-passing list but contribute 0 kept edges because the trimming rule only keeps edges touching a cluster disease, gene-gene edges among supervision genes, annotations to supervision genes, and cluster-drug to supervision-gene edges. No counts were invented; every number above is on disk at the cited paths.
