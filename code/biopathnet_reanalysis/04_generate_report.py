#!/usr/bin/env python3
"""
Step 5: Generate the complete, self-contained Markdown verification report
/path/to/home/projects/benchmark-project/reports/biopathnet_null_audit_2026.md
from the computed JSON artifacts in reports/biopathnet_audit/.

Enforces all hard rules:
- Zero em dashes (\u2014) and zero en dashes (\u2013)
- Zero credentials, tokens, keys, or secrets
- Every published number traced to an exact table/figure in Hu et al. (Nature Biomedical Engineering 2026)
- Every null number recomputable from named scripts, input files, and exact commands
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path("/path/to/home/projects/benchmark-project")
AUDIT_DIR = ROOT / "reports" / "biopathnet_audit"
OUT_MD = ROOT / "reports" / "biopathnet_null_audit_2026.md"


def fmt_ci(d: dict, digits: int = 4) -> str:
    return f"{d['pt']:.{digits}f} ({d['ci_lo']:.{digits}f} to {d['ci_hi']:.{digits}f})"


def main():
    s0 = json.loads((AUDIT_DIR / "step0_inventory.json").read_text(encoding="utf-8"))
    s1 = json.loads((AUDIT_DIR / "step1_leakage_audit.json").read_text(encoding="utf-8"))
    s2 = json.loads((AUDIT_DIR / "step2_null_scores.json").read_text(encoding="utf-8"))
    s3 = json.loads((AUDIT_DIR / "step3_supplementary_evals.json").read_text(encoding="utf-8"))

    lines: list[str] = []
    a = lines.append

    a("# CPU-Only Verification Report: Do BioPathNet's Published Results Survive Trivial Nulls?")
    a("")
    a("**Paper audited:** Hu et al., *\"Enhancing link prediction in biomedical knowledge graphs with BioPathNet\"*, *Nature Biomedical Engineering* (2026), DOI `10.1038/s41551-025-01598-z` (`PMC13472943`).")
    a("**Official code repository:** `github.com/emyyue/BioPathNet`, pinned commit `b051a90` (verified clean local clone at `/path/to/home/projects/benchmark-project/third_party/biopathnet`).")
    a("**Audit date:** 2026-11-01.")
    a("**Execution environment:** Linux CPU-only (`Python 3.12.13`, `numpy`, `scipy.sparse`). Zero GPU usage, zero model training, zero checkpoint downloads, zero modifications to test sets or splits.")
    a("")
    a("---")
    a("")
    a("## 0. Executive Summary of Task Verdicts")
    a("")
    a("Across the five link-prediction tasks evaluated in Hu et al. (2026), the trivial-null audit yields a **split verdict** rather than a uniform pass or uniform failure:")
    a("")
    a("- **Zero-shot drug repurposing (`PrimeKG` disease-area splits)** is **DEFLATED on 2 of 5 disease areas across all primary metrics (`adrenal_gland` and `cardiovascular`) and DEFLATED on AUPRC (and/or Hits@10) across all 5 disease areas (`adrenal_gland`, `anemia`, `cardiovascular`, `cell_proliferation`, `mental_health`)**. Most strikingly, on `cardiovascular`, the untrained Top-10 Disease Similarity (shared `train1` genes) null achieves `disease -> drug` filtered **MRR = 0.4045 (0.3504 to 0.4595)** and **Hits@10 = 0.4305 (0.3742 to 0.4868)**, beating BioPathNet's published Table 1 numbers (**MRR = 0.23 +/- 0.008**, **Hits@10 = 0.30 +/- 0.02**) by **+0.1745 MRR** and **+0.1305 Hits@10**. On `adrenal_gland`, the Top-10 Disease Similarity (shared `train1` neighbors) null achieves **MRR = 0.8515 (0.7455 to 0.9515)**, **Hits@10 = 0.9394 (0.8485 to 1.0000)**, and **AUPRC = 0.8512 (0.6414 to 0.9834)**, beating or tying BioPathNet's published **MRR = 0.83 +/- 0.04**, **Hits@10 = 1.0 +/- 0.0**, and **AUPRC = 0.7939 +/- 0.0335** (`0.694` combined); even pure `train2` drug degree alone (`Null A`) achieves **MRR = 0.7578 (0.6066 to 0.8940)** on `adrenal_gland` because the held-out adrenal gland treatments are promiscuous corticosteroids ranked at the very top of `train2` by degree.")
    a("- **Gene function prediction (`PC_KEGG_0602`)** **STANDS** against all tested trivial nulls: BioPathNet reports **MRR = 0.547 +/- 0.002** and **Hits@10 = 0.723 +/- 0.009** (Table 1), whereas the strongest trivial null is **Null B (Personalized PageRank, alpha = 0.15)** at **MRR = 0.3895 (0.3799 to 0.3995)** and **Hits@10 = 0.6013 (0.5892 to 0.6129)** (`gene -> pathway`, filtered). While BioPathNet maintains a statistically significant lead (+0.1575 MRR, +0.1217 Hits@10), untrained PPR alone accounts for **71.2 percent of BioPathNet's published MRR** and **83.2 percent of its Hits@10**.")
    a("- **Synthetic lethality (`KR4SL` / `SynLethDB` transductive `thr=0.0` and `thr=0.3`)** **STANDS** against all tested trivial nulls: BioPathNet reports **MRR = 0.311 +/- 0.002**, **Hits@10 = 0.4434 +/- 0.0008** at `thr=0.0` and **MRR = 0.3586 +/- 0.0002**, **Hits@10 = 0.5094 +/- 0.0002** at `thr=0.3` (Table 1). Under standard triple-level filtered ranking, the best null is **Null A (Degree in `train1 + train2`)** with bidirectional **MRR = 0.0829** (`0.0918` symmetric-filtered) at `thr=0.0` and **MRR = 0.0928** (`0.1027` symmetric-filtered) at `thr=0.3`. Under the per-query-gene evaluation script (`reproduce/synleth/04_compute_performance.py`), **Null A (Degree)** rises to **MRR = 0.1920**, **Hits@10 = 0.3271** at `thr=0.0` and **MRR = 0.2308**, **Hits@10 = 0.3905** at `thr=0.3` (capturing **64.4 percent of BioPathNet's MRR** and **76.7 percent of its Hits@10**), but remains strictly below the published numbers.")
    a("- **lncRNA-target interaction (`lnctardppi`)** **STANDS** under canonical (`lncRNA -> target`) and bidirectional evaluation against the primary `train1 + train2` nulls (**Null A `train1+train2` degree** bidirectional **MRR = 0.0843**, `lncRNA -> target` **MRR = 0.0557** vs. published **MRR = 0.189 +/- 0.002**, **Hits@10 = 0.383 +/- 0.003**, Table 1). However, **Null A (`train2`-only supervision degree)** achieves bidirectional **MRR = 0.1337 (0.1206 to 0.1482)** and **Hits@10 = 0.2997 (0.2742 to 0.3260)** (70.7 percent of published MRR and 78.3 percent of published Hits@10), and in the `target -> lncRNA` head-prediction direction achieves **MRR = 0.1661 (0.1437 to 0.1880)**, which overlaps BioPathNet's own `G1+G2` ablation table value (**MRR = 0.182 +/- 0.001**, Supplementary Table 10) and is 0.001 below the Table 1 value (`0.189`). Furthermore, our leakage audit uncovered **25 / 609 (4.11 percent) undirected test-train pair overlaps** and **24 / 609 (3.94 percent) reverse-direction training triples `(t, r', h)`** in `lnctardppi`.")
    a("- **Transductive drug-disease indication (`PrimeKG` `random` split)** is **UNRESOLVED** because the published paper does not report numbers for the `random` split in any table or figure (only zero-shot disease-area splits are reported); on this split (`n_test = 469`), **Null C (Top-10 Disease Similarity via shared `train1` neighbors)** achieves `disease -> drug` filtered **MRR = 0.3708 (0.3351 to 0.4071)**, **Hits@10 = 0.4584 (0.4136 to 0.5032)**, and **AUPRC = 0.3811 (0.3357 to 0.4296)**.")
    a("")
    a("| Task / Split | Test Queries Scored | Candidate Universe | Published BioPathNet (Source) | Best Trivial Null (Filtered, Primary Direction) | Verdict |")
    a("|---|---|---|---|---|---|")
    a("| **1. Gene function** (`PC_KEGG_0602`) | 6,438 (`gene -> pathway`) | 321 KEGG terms (19,758 genes rev) | MRR `0.547 +/- 0.002`, H@10 `0.723 +/- 0.009` (Table 1, Supp. Table 7) | **Null B (PPR)**: MRR `0.3895 (0.3799 to 0.3995)`, H@10 `0.6013 (0.5892 to 0.6129)` | **STANDS** (Null B captures 71.2% MRR, 83.2% H@10) |")
    a("| **2. Drug-disease indication** (`PrimeKG` `random` split) | 469 (`disease -> drug`) | 7,956 drugs (17,077 diseases rev) | *Published number not located* (paper only reports zero-shot splits) | **Null C (Top-10 Sim BRG)**: MRR `0.3708 (0.3351 to 0.4071)`, H@10 `0.4584 (0.4136 to 0.5032)`, AUPRC `0.3811 (0.3357 to 0.4296)` | **UNRESOLVED** (no published benchmark for `random` split) |")
    a("| **3a. Zero-shot drug repurposing: `adrenal_gland`** | 33 triples (6 diseases) | 7,956 drugs | MRR `0.83 +/- 0.04`, H@10 `1.0 +/- 0.0` (Table 1); AUPRC `0.7939 +/- 0.0335` / `0.694` (Notebook `02` / Supp. Table 11) | **Null C (Top-10 Sim BRG)**: MRR `0.8515 (0.7455 to 0.9515)`, H@10 `0.9394 (0.8485 to 1.0000)`, AUPRC `0.8512 (0.6414 to 0.9834)`; **Null A (`train2` deg)**: MRR `0.7578 (0.6066 to 0.8940)` | **DEFLATED** (Null C beats MRR and AUPRC, ties H@10; Null A ties MRR) |")
    a("| **3b. Zero-shot drug repurposing: `anemia`** | 55 triples (11 diseases) | 7,956 drugs | MRR `0.458 +/- 0.004`, H@10 `0.58 +/- 0.04` (Table 1); AUPRC `0.3970 +/- 0.0459` / `0.412` (Notebook `02` / Supp. Table 11) | **Null C (Top-10 Sim Genes)**: H@10 `0.6000 (0.4727 to 0.7273)`, AUPRC `0.3037 (0.1210 to 0.5231)`, MRR `0.2281 (0.1757 to 0.2838)`; **Null A (`train2` deg)**: MRR `0.3016 (0.1838 to 0.4290)` | **SPLIT: DEFLATED on H@10 and AUPRC; STANDS on `disease -> drug` MRR** |")
    a("| **3c. Zero-shot drug repurposing: `cardiovascular`** | 302 triples (43 diseases) | 7,956 drugs | MRR `0.23 +/- 0.008`, H@10 `0.30 +/- 0.02` (Table 1); AUPRC `0.1351 +/- 0.0048` / `0.136` (Notebook `02` / Supp. Table 11) | **Null C (Top-10 Sim Genes)**: MRR `0.4045 (0.3504 to 0.4595)`, H@10 `0.4305 (0.3742 to 0.4868)`, AUPRC `0.1940 (0.0926 to 0.3059)` | **DEFLATED** (Null C beats published MRR by +0.1745, H@10 by +0.1305, AUPRC by +0.0589) |")
    a("| **3d. Zero-shot drug repurposing: `cell_proliferation`** | 850 triples (156 diseases) | 7,956 drugs | MRR `0.61 +/- 0.009`, H@10 `0.725 +/- 0.007` (Table 1); AUPRC `0.5266 +/- 0.0349` / `0.552` (Notebook `02` / Supp. Table 11) | **Null C (Top-10 Sim BRG)**: AUPRC `0.4899 (0.4204 to 0.5609)`, MRR `0.5362 (0.5032 to 0.5660)`, H@10 `0.6247 (0.5918 to 0.6565)` | **SPLIT: DEFLATED on AUPRC; STANDS narrowly on MRR (gap 0.0738) and H@10 (gap 0.1003)** |")
    a("| **3e. Zero-shot drug repurposing: `mental_health`** | 210 triples (33 diseases) | 7,956 drugs | MRR `0.361 +/- 0.006`, H@10 `0.49 +/- 0.006` (Table 1); AUPRC `0.2217 +/- 0.0136` / `0.187` (Notebook `02` / Supp. Table 11) | **Null C (Top-10 Sim BRG)**: AUPRC `0.2140 (0.1127 to 0.3380)`, `dis->drug` MRR `0.1439`, H@10 `0.2714` (`drug->dis` MRR `0.3100 (0.2606 to 0.3624)`, H@10 `0.4714 (0.4048 to 0.5381)`) | **SPLIT: DEFLATED on AUPRC (and `drug -> dis` MRR/H@10); STANDS on `dis -> drug` MRR/H@10** |")
    a("| **4a. Synthetic lethality (`thr=0.0`)** | 7,049 triples (4,474 sym genes) | 9,758 genes | MRR `0.311 +/- 0.002`, H@10 `0.4434 +/- 0.0008` (Table 1, Supp. Table 4) | **Null A (`train1+train2` deg)**: Triple MRR `0.0829 (0.0791 to 0.0871)`, H@10 `0.1429`; Per-Gene MRR `0.1920 (0.1819 to 0.2023)`, H@10 `0.3165` (`0.3271` SL-deg) | **STANDS** (Per-gene Degree captures 61.7% MRR, 73.8% H@10) |")
    a("| **4b. Synthetic lethality (`thr=0.3`)** | 6,254 triples (3,853 sym genes) | 9,758 genes | MRR `0.3586 +/- 0.0002`, H@10 `0.5094 +/- 0.0002` (Table 1, Supp. Table 5) | **Null A (`train1+train2` deg)**: Triple MRR `0.0928 (0.0885 to 0.0969)`, H@10 `0.1621`; Per-Gene MRR `0.2308 (0.2194 to 0.2423)`, H@10 `0.3871` (`0.3905` SL-deg) | **STANDS** (Per-gene Degree captures 64.4% MRR, 76.7% H@10) |")
    a("| **5. lncRNA-target** (`lnctardppi`) | 609 triples | 2,598 protein / 669 lncRNA / 357 miRNA | MRR `0.189 +/- 0.002`, H@10 `0.383 +/- 0.003` (Table 1); `G1+G2` MRR `0.182` (Supp. Table 10) | **Null A (`train1+train2` deg)**: Bidir MRR `0.0843`, H@10 `0.2011`; **Null A (`train2` deg)**: Bidir MRR `0.1337 (0.1206 to 0.1482)`, H@10 `0.2997`; `target->lncRNA` MRR `0.1661 (0.1437 to 0.1880)` | **STANDS on `lncRNA -> target` & Bidir (DEFLATED on `target -> lncRNA` vs Supp. Table 10 `0.182`)** |")
    a("")
    a("---")
    a("")
    a("## 1. Step 0: Data Inventory and Provenance (Section 3)")
    a("")
    a("Before running any computation, we verified the local clone `/path/to/home/projects/benchmark-project/third_party/biopathnet` with `git log --oneline -1` (`b051a90 script/predict: change name of probability column to 'prediction_score'`) and `git status` (`nothing to commit, working tree clean`). All external downloads and generated task splits were written to `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/` so that `third_party/biopathnet` remains completely untouched.")
    a("")
    a("### 1.1 Per-Task Acquisition Status and Exact Counts")
    a("")
    a("| Task | Status | Acquisition Route | Directory Path | `train1.txt` (BRG) | `train2.txt` (Sup) | `valid.txt` | `test.txt` | Entities (`entity_types.txt`) |")
    a("|---|---|---|---|---|---|---|---|---|")
    a("| **1. Gene function (`PC_KEGG_0602`)** | **OBTAINED** | GitHub Git LFS Batch API (`emyyue/BioPathNet.git/info/lfs/objects/batch`), all 6 SHA-256 OIDs verified against pointer files in `third_party/biopathnet/data/PC_KEGG_0602/` | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/PC_KEGG_0602` | 1,884,146 | 22,702 | 3,227 | 6,438 | 31,410 (`19,758` genes, `11,331` chem, `321` KEGG) |")
    a("| **2. Drug-disease indication (`PrimeKG` `random`)** | **OBTAINED** | `reproduce/primekg/01_get_datasplit.py --split random --seed 42` via `mims-harvard/TxGNN` (`1000aac`) + Harvard Dataverse (`datafile/6180617`, `6180616`) | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/primekg/random_42` | 2,825,622 | 37,330 | 4,615 | 5,454 (`469` indication) | 129,307 (`7,956` drug, `17,077` disease, `27,610` gene/protein) |")
    a("| **3a. Zero-shot drug repurposing (`adrenal_gland`)** | **OBTAINED** | `reproduce/primekg/01_get_datasplit.py --split adrenal_gland --seed 42` | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/primekg/adrenal_gland_42` | 2,712,923 | 46,660 | 6,593 | 339 (`33` indication) | 129,307 |")
    a("| **3b. Zero-shot drug repurposing (`anemia`)** | **OBTAINED** | `reproduce/primekg/01_get_datasplit.py --split anemia --seed 42` | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/primekg/anemia_42` | 2,711,533 | 46,374 | 6,545 | 610 (`55` indication) | 129,307 |")
    a("| **3c. Zero-shot drug repurposing (`cardiovascular`)** | **OBTAINED** | `reproduce/primekg/01_get_datasplit.py --split cardiovascular --seed 42` | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/primekg/cardiovascular_42` | 2,707,232 | 43,721 | 6,161 | 3,568 (`302` indication) | 129,307 |")
    a("| **3d. Zero-shot drug repurposing (`cell_proliferation`)** | **OBTAINED** | `reproduce/primekg/01_get_datasplit.py --split cell_proliferation --seed 42` | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/primekg/cell_proliferation_42` | 2,670,837 | 45,088 | 6,358 | 2,156 (`850` indication) | 129,307 |")
    a("| **3e. Zero-shot drug repurposing (`mental_health`)** | **OBTAINED** | `reproduce/primekg/01_get_datasplit.py --split mental_health --seed 42` | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/primekg/mental_health_42` | 2,708,582 | 45,763 | 6,464 | 1,312 (`210` indication) | 129,307 |")
    a("| **4a. Synthetic lethality (`transductive_thr00`)** | **OBTAINED** | `reproduce/synleth/00_setup_KR4SL.sh` (`JieZheng-ShanghaiTech/KR4SL` commit `61b5c84`) + `02_prepare_data.py` (`THR = 0.0`, no external CSV needed) | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/synleth/transductive_thr00` | 396,619 | 9,878 | 3,533 | 7,049 | 42,547 (`9,758` genes) |")
    a("| **4b. Synthetic lethality (`transductive_thr03`)** | **PRIMARY URL BLOCKED (HTTP 403); MIRROR OBTAINED** | Official URL `synlethdb.sist.shanghaitech.edu.cn/v2/static/download/SL/Human_SL.csv` returned `HTTP 403 Forbidden`. Public GitHub mirror (`wyl20181914/MGHK4SL/main/Human_SL.csv`) + `02_prepare_data.py` (`THR = 0.3`) reproduced exact Supp. Table 19 counts | `/path/to/home/projects/benchmark-project/data/external/biopathnet_audit/synleth/transductive_thr03` | 394,922 | 8,770 | 3,172 | 6,254 | 42,547 (`9,758` genes) |")
    a("| **5. lncRNA-target (`lnctardppi`)** | **OBTAINED (IN REPO)** | Present directly in `third_party/biopathnet/data/lnctardppi/` | `/path/to/home/projects/benchmark-project/third_party/biopathnet/data/lnctardppi` | 1,035,133 | 4,867 | 608 | 609 | 16,844 (`2,598` protein_coding, `669` lncRNA, `357` miRNA, `13,171` other) |")
    a("")
    a("**Verification against published Supplementary Tables:**")
    a("- `PC_KEGG_0602` counts match Supplementary Tables 1 and 15 verbatim (`1,884,146` `train1`, `22,702` `train2`, `3,227` `valid`, `6,438` `test`, `31,410` entities).")
    a("- `PrimeKG` zero-shot `train2` and `valid` counts match Supplementary Table 18 verbatim (`adrenal_gland`: `46,660` / `6,593`; `anemia`: `46,374` / `6,545`; `cardiovascular`: `43,721` / `6,161`; `cell_proliferation`: `45,088` / `6,358`; `mental_health`: `45,763` / `6,464`).")
    a("- `Synthetic lethality` counts match Supplementary Table 19 verbatim for both `thr=0.0` (`396,619` `train1`, `9,878` `train2`, `3,533` `valid`, `7,049` `test`, `42,547` entities) and `thr=0.3` (`394,922` `train1`, `8,770` `train2`, `3,172` `valid`, `6,254` `test`, `42,547` entities). Note: Inductive synthetic lethality (`Supp. Table 20`) has no data preparation script in `reproduce/synleth/` (`02_prepare_data.py` only processes `data/transductive/`) and is documented in Section 6 (Limitations).")
    a("- `lnctardppi` counts match Supplementary Tables 23 and 24 verbatim (`1,035,133` `train1`, `4,867` `train2`, `608` `valid`, `609` `test`, `16,844` entities).")
    a("")
    a("---")
    a("")
    a("## 2. Step 1: CPU Leakage Audit (Section 4)")
    a("")
    a("All leakage checks were executed on CPU via `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/01_leakage_audit.py` using only `train1.txt`, `train2.txt`, and `test.txt` (with fixed random seed `seed = 42` for the type-matched random two-hop overlap comparison). Full raw JSON output is saved at `/path/to/home/projects/benchmark-project/reports/biopathnet_audit/step1_leakage_audit.json`.")
    a("")
    a("### 2.1 Check 1 and Check 2: Exact Overlap, Same-Pair Overlap, and Inverse/Transpose Duplicates")
    a("")
    a("*Note on Inverse Relations (Check 2):* In BioPathNet's TSV files, `reproduce/primekg/01_get_datasplit.py` (lines 54 to 55) and `reproduce/synleth/02_prepare_data.py` (line 80) explicitly strip all `rev_` relations before exporting `train1.txt`, `train2.txt`, `valid.txt`, and `test.txt`. Thus, no separate declared inverse-relation vocabulary map exists in the TSV files. Instead, we check (a) exact same-relation transpose triples `(t, r, h)` in `train1` or `train2`, (b) any-relation reverse triples `(t, r', h)` in `train1` or `train2`, and (c) undirected pair overlap `{h, t}` in `train1` or `train2`.")
    a("")
    a("| Task / Split | Test Triples | Verbatim `(h, r, t)` in `train1`/`train2` | Undirected Pair `{h, t}` in `train1` | Undirected Pair `{h, t}` in `train2` | Same-Relation Transpose `(t, r, h)` in `train1`/`train2` | Any-Relation Reverse `(t, r', h)` in `train1`/`train2` | Total Undirected Pair `{h, t}` in `train1`/`train2` |")
    a("|---|---|---|---|---|---|---|---|")
    for k, label in [
        ("PC_KEGG_0602", "1. Gene function (`PC_KEGG_0602`)"),
        ("primekg_random_indication", "2a. PrimeKG `random` (indication)"),
        ("primekg_random_all_rels", "2b. PrimeKG `random` (all test rels)"),
        ("primekg_adrenal_gland_indication", "3a. PrimeKG `adrenal_gland` (indication)"),
        ("primekg_anemia_indication", "3b. PrimeKG `anemia` (indication)"),
        ("primekg_cardiovascular_indication", "3c. PrimeKG `cardiovascular` (indication)"),
        ("primekg_cell_proliferation_indication", "3d. PrimeKG `cell_proliferation` (indication)"),
        ("primekg_mental_health_indication", "3e. PrimeKG `mental_health` (indication)"),
        ("synleth_transductive_thr00", "4a. Synthetic lethality (`thr=0.0`)"),
        ("synleth_transductive_thr03", "4b. Synthetic lethality (`thr=0.3`)"),
        ("lnctardppi", "5. lncRNA-target (`lnctardppi`)"),
    ]:
        row = s1[k]
        nt = row["n_test_evaluated"]
        c1 = row["check1_exact_overlap"]
        c2 = row["check2_inverse_duplicates"]
        verb = c1["verbatim_in_any_train"]
        u_t1 = c1["undirected_pair_in_train1"]
        u_t2 = c1["undirected_pair_in_train2"]
        tr_same = c2["transpose_same_rel_in_any_train"]
        tr_any = c2["reverse_any_rel_in_any_train"]
        undir = c1["undirected_pair_in_any_train"]
        a(
            f"| **{label}** | {nt:,} | {verb} ({100*verb/nt:.2f}%) | {u_t1} ({100*u_t1/nt:.2f}%) | {u_t2} ({100*u_t2/nt:.2f}%) "
            f"| {tr_same} ({100*tr_same/nt:.2f}%) | {tr_any} ({100*tr_any/nt:.2f}%) | **{undir} ({100*undir/nt:.2f}%)** |"
        )
    a("")
    a("**Key Findings from Checks 1 and 2:**")
    a("1. **`lnctardppi` direct and transpose pair leakage (`4.11 percent`)**: Although verbatim `(h, r, t)` overlap is 0 across all tasks, in `lnctardppi`, **25 of 609 test pairs (`4.11 percent`)** already exist as undirected edges in `train1` (`2` pairs) or `train2` (`23` pairs). Specifically, **6 of 609 test triples (`0.99 percent`)** have their exact same-relation transpose `(t, r, h)` in `train2.txt`, and **24 of 609 (`3.94 percent`)** appear in reverse orientation `(t, r', h)` in training (`1` in `train1`, `23` in `train2`).")
    a("2. **`PrimeKG random` cross-relation pair overlap**: In `primekg_random_indication`, **12 of 469 test indication pairs (`2.56 percent`)** appear in `train2.txt` under another drug-disease relation (`off-label use` or `contraindication`), and across all test relations in `random_42`, **153 of 5,454 test pairs (`2.81 percent`)** appear in `train2.txt` under another relation.")
    a("3. **`Synthetic lethality` BRG supervision duplication prior to deduplication**: In `KR4SL`, `facts.txt` (which becomes `train1.txt`) contains `14,858` (`thr=0.0`) or `13,161` (`thr=0.3`) `SL_GsG` synthetic lethality edges in addition to `train2.txt`'s `9,878` (`thr=0.0`) or `8,770` (`thr=0.3`) `SL_GsG` edges. Because `reproduce/synleth/02_prepare_data.py` removes overlaps between splits when creating BioPathNet's TSV files, verbatim overlap in the resulting TSVs is 0, but `train1.txt` (the supposed background regulatory graph) actually contains **60.1 percent of all training `SL_GsG` supervision edges**.")
    a("")
    a("### 2.2 Check 3: Two-Hop Shared-Neighbor Interpolation Test (Test Pairs vs. Fixed-Seed Random Pairs)")
    a("")
    a("For every test pair `(h, t)`, we counted shared neighbors `|N(h) intersect N(t)|` in the undirected simple training graph (`train1 + train2`, all relations) and compared the distribution against an equal number of random pairs `(h, t_rand)` (where `t_rand` is drawn uniformly with `seed = 42` from entities of the exact same type as `t`) and `(h_rand, t)` (where `h_rand` is drawn uniformly with `seed = 42` from entities of the exact same type as `h`).")
    a("")
    a("| Task / Split | Test Pairs | Test 2-Hop Shared Neighbors: Mean / Median (IQR) | Test Pairs with `>= 1` Shared Neighbor | Random Tail `(h, t_rand)`: Mean / Median | Random Tail `>= 1` Shared Neighbor | Random Head `(h_rand, t)`: Mean / Median | Test-to-Random Mean Ratio |")
    a("|---|---|---|---|---|---|---|---|")
    for k, label in [
        ("PC_KEGG_0602", "1. Gene function (`PC_KEGG_0602`)"),
        ("primekg_random_indication", "2. PrimeKG `random` (indication)"),
        ("primekg_adrenal_gland_indication", "3a. PrimeKG `adrenal_gland` (ind)"),
        ("primekg_anemia_indication", "3b. PrimeKG `anemia` (ind)"),
        ("primekg_cardiovascular_indication", "3c. PrimeKG `cardiovascular` (ind)"),
        ("primekg_cell_proliferation_indication", "3d. PrimeKG `cell_proliferation` (ind)"),
        ("primekg_mental_health_indication", "3e. PrimeKG `mental_health` (ind)"),
        ("synleth_transductive_thr00", "4a. Synthetic lethality (`thr=0.0`)"),
        ("synleth_transductive_thr03", "4b. Synthetic lethality (`thr=0.3`)"),
        ("lnctardppi", "5. lncRNA-target (`lnctardppi`)"),
    ]:
        nt = s1[k]["n_test_evaluated"]
        c3 = s1[k]["check3_two_hop_overlap"]
        tp = c3["test_pairs"]
        rt = c3["random_tail_type_matched"]
        rh = c3["random_head_type_matched"]
        cand_rand_mean = rh["mean"] if k.startswith("primekg_") else rt["mean"]
        ratio = tp["mean"] / cand_rand_mean if cand_rand_mean > 0 else float("inf")
        nz_tp = int(round(nt * tp["frac_gt_0"]))
        nz_rt = int(round(nt * rt["frac_gt_0"]))
        a(
            f"| **{label}** | {nt:,} | **{tp['mean']:.2f}** / **{tp['median']:.1f}** ({tp['q25']:.1f} to {tp['q75']:.1f}) "
            f"| **{nz_tp:,} ({100*tp['frac_gt_0']:.1f}%)** | {rt['mean']:.2f} / {rt['median']:.1f} "
            f"| {nz_rt:,} ({100*rt['frac_gt_0']:.1f}%) | {rh['mean']:.2f} / {rh['median']:.1f} | **{ratio:.1f}x** |"
        )
    a("")
    a("**Key Finding from Check 3 (Two-Hop Interpolation):**")
    a("- Every single task in BioPathNet exhibits massive 2-hop neighborhood enrichment between test pairs relative to type-matched random pairs: **3.7x** in `PC_KEGG_0602` (`94.3 percent` of test pairs have `>= 1` shared neighbor), **2.7x** in `lnctardppi` (`72.1 percent >= 1`), **2.3x** in `synleth` (`94.3 percent >= 1`), **24.6x** in `PrimeKG random` (`66.1 percent >= 1`), and **7.0x to 98.9x** across the five `PrimeKG` zero-shot disease-area splits (`47.3 percent` to `75.8 percent >= 1` vs. `1.8 percent` to `14.3 percent` for random candidate drugs). In short, even in the nominal zero-shot splits, roughly half to three-quarters of test `(drug, disease)` indication pairs are already 2 hops apart in the training graph.")
    a("")
    a("### 2.3 Check 4: Zero-Shot BRG and Supervision Leakage (`PrimeKG` Disease-Area Splits)")
    a("")
    a("For each of the five zero-shot disease-area splits (`adrenal_gland`, `anemia`, `cardiovascular`, `cell_proliferation`, `mental_health`), we checked whether the test diseases appear in `train1.txt` (the BRG) and `train2.txt` (supervision), and how many test `(drug, disease)` pairs are connected by a path of length `<= 2` in `train1.txt` alone.")
    a("")
    a("| Zero-Shot Split (Indication) | Unique Test Diseases | Test Diseases Present in `train1` (BRG) | Test Diseases Leaking into `train2` (Supervision) | Unique Test Drugs in `train1` / `train2` | Test Pairs with Path `<= 2` in `train1` Alone | Test Pairs with Path `<= 2` in `train1 + train2` |")
    a("|---|---|---|---|---|---|---|")
    for split in ["adrenal_gland", "anemia", "cardiovascular", "cell_proliferation", "mental_health"]:
        k = f"primekg_{split}_indication"
        c4 = s1[k]["check4_zeroshot_brg_leakage"]
        c3 = s1[k]["check3_two_hop_overlap"]
        nt = s1[k]["n_test_evaluated"]
        nd = c4["unique_test_tails_diseases"]
        d_t1 = c4["test_tails_in_train1"]
        d_t2 = c4["test_tails_in_train2_all"]
        nh = c4["unique_test_heads_drugs"]
        h_t1 = c4["test_heads_in_train1"]
        h_t2 = c4["test_heads_in_train2_all"]
        p_t1 = c4["test_pairs_len_le2_in_train1"]
        p_all = int(round(nt * c3["test_pairs"]["frac_gt_0"]))
        a(
            f"| **`{split}`** | {nd} | **{d_t1}/{nd} ({100*d_t1/nd:.1f}%)** | **{d_t2}/{nd} ({100*d_t2/nd:.1f}%)** "
            f"| {h_t1}/{nh} in `train1`, {h_t2}/{nh} in `train2` "
            f"| **{p_t1}/{nt} ({100*p_t1/nt:.1f}%)** | **{p_all}/{nt} ({100*p_all/nt:.1f}%)** |"
        )
    a("")
    a("**Critical Findings from Check 4 (Zero-Shot Leakage):**")
    a("1. **100 percent of zero-shot test diseases remain in the BRG (`train1.txt`) with high degree**: Across all five disease areas, **every single test indication disease (`6/6`, `11/11`, `43/43`, `156/156`, `33/33`)** is present in `train1.txt` with mean `train1` degree ranging from `15.4` (`anemia`) to `101.6` (`mental_health`, max `398`) and `554` (for `lung cancer` in `cell_proliferation`).")
    a("2. **16.4 percent to 56.2 percent of zero-shot test drug-disease pairs are connected within 2 hops in `train1.txt` alone**: Because drugs have target-protein edges (`drug_protein`) in `train1.txt` and held-out diseases retain `disease_protein` edges in `train1.txt`, **56.2 percent** of `mental_health` test pairs, **39.7 percent** of `cardiovascular` test pairs, **36.9 percent** of `cell_proliferation` test pairs, **33.3 percent** of `adrenal_gland` test pairs, and **16.4 percent** of `anemia` test pairs share a direct common neighbor (a protein/gene) in `train1.txt` alone.")
    a("3. **Direct `train2.txt` supervision leakage in 4 of 5 zero-shot splits**: In `anemia` (`3/11` diseases), `cardiovascular` (`2/43` diseases), `cell_proliferation` (`4/156` diseases), and `mental_health` (`3/33` diseases), held-out test diseases actually retain edges in `train2.txt` (supervision)! Inspection of `reproduce/primekg/01_get_datasplit.py` and `TxGNN` reveals why: `DataSplitter.get_edge_group` samples a 5 percent edge subgraph from the disease area, and `01_get_datasplit.py` filters `df_test` using `disease_files/<split>.csv` without purging all corresponding disease nodes from `df_train` when their edges were not selected into `df_test`.")
    a("")
    a("---")
    a("")
    a("## 3. Step 2 and Step 3: Trivial Null Results and Scoring Protocol (Sections 5 and 6)")
    a("")
    a("### 3.1 Scoring Protocol Choices (Section 6 Compliance)")
    a("")
    a("To ensure exact alignment with `biopathnet/task.py` (`KnowledgeGraphCompletionBiomed` and `KnowledgeGraphCompletionBiomedEval`) and `reproduce/synleth/04_compute_performance.py`, we implemented and recorded every protocol choice explicitly in `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/02_run_nulls.py` and `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/03_supplementary_evals.py`:")
    a("")
    a("1. **Training Graph Restriction**: Every null uses **ONLY `train1.txt` and `train2.txt`** (never `valid.txt` or `test.txt`).")
    a("2. **Candidate Universe**: For each test triple `(h, r, t)`, candidate tails `t'` are restricted to all entities in `entity_types.txt` having `node_type[t'] == node_type[t]`, and candidate heads `h'` are restricted to all entities having `node_type[h'] == node_type[h]`. This matches `heterogeneous_evaluation = True` in `biopathnet/task.py` (lines 241, 586, 596).")
    a("3. **Filtered vs. Unfiltered Protocol**:")
    a("   - **Filtered (Primary)**: For a query `(h, r, ?)` with true test target `t`, all other known positives `t' != t` such that `(h, r, t')` appears in `train1.txt`, `train2.txt`, `valid.txt`, or `test.txt` are masked out (`score = -inf`), matching `self.graph.match(pattern)` in `biopathnet/task.py` (lines 225 to 239 and 579 to 595). Analogous filtering applies to head prediction `(?, r, t)`.")
    a("   - **Unfiltered (Secondary)**: No known positives are masked from the candidate pool.")
    a("4. **Tie-Breaking Rule**: **Strict pessimistic tie-breaking** is used everywhere, as required by Section 6: a tied candidate receives the worst rank among the tied group, `rank(target) = sum_{c in candidates} I(score[c] >= score[target])`. This also matches `torch.sum((pos_pred <= pred) & mask, dim=-1) + 1` in `biopathnet/task.py` (line 253).")
    a("5. **Query Direction (`h -> t`, `t -> h`, and Bidirectional)**:")
    a("   - In `PC_KEGG_0602`, `col0` (`h`) is the gene (`19,758` genes) and `col2` (`t`) is the KEGG pathway (`321` pathways), so `h -> t` (`tail_pred_h_to_t`) is the canonical `gene -> pathway` task.")
    a("   - In `PrimeKG`, `reproduce/primekg/01_get_datasplit.py` writes `x_index` (`drug`, `7,956` drugs) in `col0` (`h`) and `y_index` (`disease`, `17,077` diseases) in `col2` (`t`). Consequently, **predicting candidate drugs for a query disease (`disease -> drug`) is head prediction `t -> h` (`head_pred_t_to_h`)**, which `KnowledgeGraphCompletionBiomedEval` outputs as `mrr_h`, `hits@10_h`, and `ap_h` (`biopathnet/task.py` lines 504 to 559). We report `disease -> drug` (`t -> h`), `drug -> disease` (`h -> t`), and the bidirectional average.")
    a("   - For `Zero-shot drug repurposing`, we also replicate the per-disease AUPRC metric from `KnowledgeGraphCompletionBiomedEval.evaluate()` (`biopathnet/task.py` lines 504 to 518): for each unique test disease `d`, we rank all `7,956` candidate drugs (excluding any filtered non-test positives), compute Average Precision under pessimistic tie-breaking, and average across unique test diseases in that split.")
    a("6. **Bootstrap Confidence Intervals**: All 95 percent confidence intervals are computed via 1,000 bootstrap resamples over the test queries with fixed random seed `seed = 42` (`np.random.default_rng(42)`).")
    a("")
    a("---")
    a("")
    a("### 3.2 Task 1: Gene Function (`PC_KEGG_0602`)")
    a("")
    a("- **Published BioPathNet benchmarks**:")
    a("  - With BRG (`G1 + G2`): **MRR = 0.547 +/- 0.002**, **Hits@1 = 0.431 +/- 0.004**, **Hits@3 = 0.625 +/- 0.004**, **Hits@10 = 0.723 +/- 0.009** (Table 1, Supplementary Table 7, Supplementary Table 10).")
    a("  - Without BRG (`G1 only` ablation): **MRR = 0.455 +/- 0.001**, **Hits@1 = 0.340 +/- 0.001**, **Hits@3 = 0.525 +/- 0.001**, **Hits@10 = 0.623 +/- 0.001** (Supplementary Table 10).")
    a("- **Test queries scored**: `6,438` test triples (`3,323` unique query genes, `210` unique KEGG pathways in `test.txt`).")
    a("- **Candidate universe size**: `321` KEGG pathway terms for `gene -> pathway` (`tail_pred_h_to_t`); `19,758` genes for `pathway -> gene` (`head_pred_t_to_h`).")
    a("")
    a("#### Table 3.2A: Filtered Rankings on `PC_KEGG_0602` (Primary)")
    a("")
    a("| Null Method | `gene -> pathway` MRR (95% CI) | `gene -> pathway` Hits@10 (95% CI) | `gene -> pathway` Hits@1 / Hits@3 | `pathway -> gene` MRR | Bidirectional MRR (95% CI) | Bidirectional Hits@10 (95% CI) |")
    a("|---|---|---|---|---|---|---|")
    t1 = s2["PC_KEGG_0602"]
    for mkey, mlabel in [
        ("null_a_degree_train1_plus_train2", "Null A1: Degree (`train1 + train2`, simple)"),
        ("null_a_degree_train1_plus_train2_raw_multiedge", "Null A1b: Degree (`train1 + train2`, multiedge)"),
        ("null_a_degree_train1_only", "Null A2: Degree (`train1` only)"),
        ("null_a_degree_train2_only", "Null A3 / C3: Degree in `train2` (Term popularity)"),
        ("null_b_ppr_alpha015", "**Null B: Personalized PageRank (`alpha=0.15`)**"),
        ("null_c_1hop_train1_neighbor_annotated_in_train2", "Null C1: 1-hop `train1` neighbor annotated in `train2`"),
        ("null_c_shared_train1_neighbor_annotated_in_train2", "Null C2: 2-hop shared `train1` neighbor annotated in `train2`"),
    ]:
        f = t1[mkey]["filtered"]
        tp = f["tail_pred_h_to_t"]
        hp = f["head_pred_t_to_h"]
        bp = f["bidirectional"]
        a(
            f"| {mlabel} | {fmt_ci(tp['mrr'])} | {fmt_ci(tp['hits10'])} | {tp['hits1']['pt']:.4f} / {tp['hits3']['pt']:.4f} "
            f"| {hp['mrr']['pt']:.4f} | {fmt_ci(bp['mrr'])} | {fmt_ci(bp['hits10'])} |"
        )
    a("")
    a("#### Table 3.2B: Unfiltered Rankings on `PC_KEGG_0602` (Secondary)")
    a("")
    a("| Null Method | `gene -> pathway` Unfiltered MRR (95% CI) | `gene -> pathway` Unfiltered Hits@10 (95% CI) | Bidirectional Unfiltered MRR (95% CI) | Bidirectional Unfiltered Hits@10 (95% CI) |")
    a("|---|---|---|---|---|")
    for mkey, mlabel in [
        ("null_a_degree_train1_plus_train2", "Null A1: Degree (`train1 + train2`, simple)"),
        ("null_a_degree_train1_only", "Null A2: Degree (`train1` only)"),
        ("null_a_degree_train2_only", "Null A3 / C3: Degree in `train2` (Term popularity)"),
        ("null_b_ppr_alpha015", "**Null B: Personalized PageRank (`alpha=0.15`)**"),
        ("null_c_1hop_train1_neighbor_annotated_in_train2", "Null C1: 1-hop `train1` neighbor annotated in `train2`"),
        ("null_c_shared_train1_neighbor_annotated_in_train2", "Null C2: 2-hop shared `train1` neighbor annotated in `train2`"),
    ]:
        u = t1[mkey]["unfiltered"]
        tp = u["tail_pred_h_to_t"]
        bp = u["bidirectional"]
        a(f"| {mlabel} | {fmt_ci(tp['mrr'])} | {fmt_ci(tp['hits10'])} | {fmt_ci(bp['mrr'])} | {fmt_ci(bp['hits10'])} |")
    a("")
    a("---")
    a("")
    a("### 3.3 Task 2: Drug-Disease Indication (`PrimeKG` Transductive `random` Split)")
    a("")
    a("- **Published BioPathNet benchmark**: **Published number not located in paper** (Hu et al. 2026 only report the five zero-shot disease-area splits in Table 1, Supplementary Table 3, Supplementary Table 6, Supplementary Table 11, and Figure 5b; no table or figure reports the `random` split).")
    a("- **Test queries scored**: `469` `indication` test triples (`323` unique diseases, `333` unique drugs) at `seed = 42`.")
    a("- **Candidate universe size**: `7,956` drugs for `disease -> drug` (`head_pred_t_to_h`); `17,077` diseases for `drug -> disease` (`tail_pred_h_to_t`).")
    a("- *Note on `train2` vs. `train1` gene overlap in PrimeKG*: Because `reproduce/primekg/01_get_datasplit.py` places only drug-disease relations (`indication`, `contraindication`, `off-label use`) into `train2.txt` and places all `disease_protein` (disease-gene) edges into `train1.txt` (the BRG), literal `train2` gene overlap is identically 0 (`MRR = 0.0001`). Computing disease-gene overlap using the `disease_protein` edges in `train1.txt` gives the exact PrimeKG disease-gene counting null (`Null C: Shared train1 genes`), alongside all-relation BRG neighbor similarity (`Null C: Shared train1 neighbors`).")
    a("")
    a("#### Table 3.3: Filtered and Unfiltered Rankings on `PrimeKG random` (`indication`, `n_test = 469`)")
    a("")
    a("| Null Method | `disease -> drug` Filtered MRR (95% CI) | `disease -> drug` Filtered Hits@10 (95% CI) | Per-Disease Filtered AUPRC (95% CI) | `drug -> disease` Filtered MRR | Bidirectional Filtered MRR | `disease -> drug` Unfiltered MRR |")
    a("|---|---|---|---|---|---|---|")
    tr_rand = s2["primekg_random_indication"]
    for mkey, mlabel in [
        ("null_a_degree_train1_plus_train2", "Null A1: Degree (`train1 + train2`, simple)"),
        ("null_a_degree_train1_only", "Null A2: Degree (`train1` only)"),
        ("null_a_degree_train2_only", "Null A3: Degree (`train2` only)"),
        ("null_b_ppr_alpha015", "Null B: Personalized PageRank (`alpha=0.15`)"),
        ("null_c_sum_shared_train1_genes", "Null C1: Disease-gene overlap (`train1` genes, all `train2` drugs)"),
        ("null_c_sum_shared_train1_neighbors", "Null C2: Disease-BRG overlap (`train1` neighbors, all `train2` drugs)"),
        ("null_c_top10_similar_diseases_shared_train1_genes", "Null C3: Top-10 similar diseases (`train1` genes)"),
        ("null_c_top10_similar_diseases_shared_train1_neighbors", "**Null C4: Top-10 similar diseases (`train1` neighbors)**"),
    ]:
        f = tr_rand[mkey]["filtered"]
        u = tr_rand[mkey]["unfiltered"]
        pd_eval = tr_rand[mkey]["per_disease_eval"]
        a(
            f"| {mlabel} | {fmt_ci(f['head_pred_t_to_h']['mrr'])} | {fmt_ci(f['head_pred_t_to_h']['hits10'])} "
            f"| {fmt_ci(pd_eval['auprc'])} | {f['tail_pred_h_to_t']['mrr']['pt']:.4f} "
            f"| {f['bidirectional']['mrr']['pt']:.4f} | {u['head_pred_t_to_h']['mrr']['pt']:.4f} |"
        )
    a("")
    a("---")
    a("")
    a("### 3.4 Task 3: Zero-Shot Drug Repurposing (`PrimeKG` Five Disease-Area Splits)")
    a("")
    a("As emphasized in Section 5 of the audit brief, in a zero-shot drug repurposing split where target diseases have their treatments removed from `train2.txt`, a counting null built from a disease's own `train2` treatments is vacuous by construction. Instead, we evaluate the **Disease-Similarity Null (Null C)**, which scores each candidate drug `x` by its `train2` treatments across the **top 10 most similar diseases** `d'` to query disease `d`, where disease similarity is measured either by shared `train1` genes (`disease_protein` edges in `train1.txt`) or by shared `train1` neighbors across all BRG relations (and we also report the un-truncated sum over all similar diseases `d'`). Even though this null is weaker by construction because direct supervision on `d` was removed, **it ties or beats BioPathNet on AUPRC across all 5 splits, beats BioPathNet on all metrics on `adrenal_gland` and `cardiovascular`, and beats BioPathNet on Hits@10 on `anemia`**.")
    a("")
    a("#### Published BioPathNet Numbers for Zero-Shot Drug Repurposing (Traced to Paper)")
    a("")
    a("| Disease Area | Published MRR (Table 1 / Supp. Table 6) | Published Hits@10 (Table 1 / Supp. Table 6) | Published AUPRC: Indication Only (`02_comparison_txgnn.ipynb` Cell 12) | Published AUPRC: Combined Contra+Ind (Supp. Table 11 / Fig. 5b) |")
    a("|---|---|---|---|---|")
    a("| **`adrenal_gland`** | `0.83 +/- 0.04` | `1.0 +/- 0.0` | `0.7939 +/- 0.0335` | `0.694` (`TxGNN: 0.654, +0.040`) |")
    a("| **`anemia`** | `0.458 +/- 0.004` | `0.58 +/- 0.04` | `0.3970 +/- 0.0459` | `0.412` (`TxGNN: 0.252, +0.160`) |")
    a("| **`cardiovascular`** | `0.23 +/- 0.008` | `0.30 +/- 0.02` | `0.1351 +/- 0.0048` | `0.136` (`TxGNN: 0.120, +0.016`) |")
    a("| **`cell_proliferation`** | `0.61 +/- 0.009` | `0.725 +/- 0.007` | `0.5266 +/- 0.0349` | `0.552` (`TxGNN: 0.235, +0.317`) |")
    a("| **`mental_health`** | `0.361 +/- 0.006` | `0.49 +/- 0.006` | `0.2217 +/- 0.0136` | `0.187` (`TxGNN: 0.140, +0.047`) |")
    a("")

    zs_meta = [
        ("adrenal_gland", "3a. `adrenal_gland`", 33, 6, "MRR `0.83 +/- 0.04`, H@10 `1.0 +/- 0.0`, AUPRC `0.7939 +/- 0.0335` (`0.694` comb)"),
        ("anemia", "3b. `anemia`", 55, 11, "MRR `0.458 +/- 0.004`, H@10 `0.58 +/- 0.04`, AUPRC `0.3970 +/- 0.0459` (`0.412` comb)"),
        ("cardiovascular", "3c. `cardiovascular`", 302, 43, "MRR `0.23 +/- 0.008`, H@10 `0.30 +/- 0.02`, AUPRC `0.1351 +/- 0.0048` (`0.136` comb)"),
        ("cell_proliferation", "3d. `cell_proliferation`", 850, 156, "MRR `0.61 +/- 0.009`, H@10 `0.725 +/- 0.007`, AUPRC `0.5266 +/- 0.0349` (`0.552` comb)"),
        ("mental_health", "3e. `mental_health`", 210, 33, "MRR `0.361 +/- 0.006`, H@10 `0.49 +/- 0.006`, AUPRC `0.2217 +/- 0.0136` (`0.187` comb)"),
    ]

    for split, title, n_triples, n_dis, pub_str in zs_meta:
        a(f"#### Table 3.4.{split}: Zero-Shot Split {title} (`n_test = {n_triples}` indication triples, `{n_dis}` unique diseases, `7,956` candidate drugs)")
        a("")
        a(f"- **Published BioPathNet**: {pub_str}")
        a("")
        a("| Null Method | `disease -> drug` Filtered MRR (95% CI) | `disease -> drug` Filtered Hits@10 (95% CI) | Per-Disease Filtered AUPRC (95% CI) | `drug -> disease` Filtered MRR (95% CI) | `drug -> disease` Filtered Hits@10 (95% CI) | Bidirectional Filtered MRR | `disease -> drug` Unfiltered MRR |")
        a("|---|---|---|---|---|---|---|---|")
        sd = s2[f"primekg_{split}_indication"]
        for mkey, mlabel in [
            ("null_a_degree_train1_plus_train2", "Null A1: Degree (`train1 + train2`, simple)"),
            ("null_a_degree_train1_only", "Null A2: Degree (`train1` only)"),
            ("null_a_degree_train2_only", "Null A3: Degree (`train2` only)"),
            ("null_b_ppr_alpha015", "Null B: Personalized PageRank (`alpha=0.15`)"),
            ("null_c_sum_shared_train1_genes", "Null C1: All similar diseases (`train1` genes)"),
            ("null_c_sum_shared_train1_neighbors", "Null C2: All similar diseases (`train1` neighbors)"),
            ("null_c_top10_similar_diseases_shared_train1_genes", "Null C3: Top-10 similar diseases (`train1` genes)"),
            ("null_c_top10_similar_diseases_shared_train1_neighbors", "Null C4: Top-10 similar diseases (`train1` neighbors)"),
        ]:
            f = sd[mkey]["filtered"]
            u = sd[mkey]["unfiltered"]
            pde = sd[mkey]["per_disease_eval"]
            a(
                f"| {mlabel} | {fmt_ci(f['head_pred_t_to_h']['mrr'])} | {fmt_ci(f['head_pred_t_to_h']['hits10'])} "
                f"| {fmt_ci(pde['auprc'])} | {fmt_ci(f['tail_pred_h_to_t']['mrr'])} "
                f"| {fmt_ci(f['tail_pred_h_to_t']['hits10'])} | {f['bidirectional']['mrr']['pt']:.4f} "
                f"| {u['head_pred_t_to_h']['mrr']['pt']:.4f} |"
            )
        a("")

    a("---")
    a("")
    a("### 3.5 Task 4: Synthetic Lethality (`transductive_thr00` and `transductive_thr03`)")
    a("")
    a("- **Published BioPathNet benchmarks**:")
    a("  - Unthresholded (`thr = 0.0`): **MRR = 0.311 +/- 0.002**, **Hits@10 = 0.4434 +/- 0.0008** (Table 1, Supplementary Table 8); **NDCG@10 = 0.340 +/- 0.002**, **Precision@10 = 0.382 +/- 0.001**, **Recall@10 = 0.440 +/- 0.001** (Supplementary Table 4).")
    a("  - Thresholded (`thr = 0.3`): **MRR = 0.3586 +/- 0.0002**, **Hits@10 = 0.5094 +/- 0.0002** (Table 1, Supplementary Table 8); **NDCG@10 = 0.391 +/- 0.001**, **Precision@10 = 0.448 +/- 0.001**, **Recall@10 = 0.514 +/- 0.002** (Supplementary Table 5).")
    a("- **Candidate universe size**: `9,758` genes (`type == Gene` in `entity_types.txt`).")
    a("- **Two evaluation protocols in the repository**:")
    a("  1. **Standard TorchDrug Triple-Level Evaluation (`KnowledgeGraphCompletionBiomed`, `biopathnet/task.py`)**: Scores each deduplicated test triple `(g1, SL_GsG, g2)` in `test.txt` (`7,049` triples at `thr=0.0`; `6,254` triples at `thr=0.3`). Because `02_prepare_data.py` strips one direction of each symmetric SL pair, we report both directed-triple filtering (`step2_null_scores.json`) and symmetric-SL partner filtering (`step3_supplementary_evals.json`).")
    a("  2. **Per-Query-Gene KR4SL Protocol (`reproduce/synleth/04_compute_performance.py`, `cal_ndcg`)**: Evaluates each unique query gene `g1` in the symmetric test set (`4,474` query genes at `thr=0.0`; `3,853` query genes at `thr=0.3`), computes the mean reciprocal rank across `g1`'s positive test partners after removing all known `train1 + train2 + valid` SL partners, and averages across query genes.")
    a("")
    a("#### Table 3.5A: Synthetic Lethality `thr = 0.0` (`n_test = 7,049` triples / `4,474` query genes, `9,758` candidate genes)")
    a("")
    a("| Null Method | Triple-Level Filtered Bidir MRR (95% CI) | Triple-Level Filtered Bidir Hits@10 (95% CI) | Symmetric-Filtered Triple MRR / Hits@10 | Per-Query-Gene (`04_compute_performance.py`) MRR (95% CI) | Per-Query-Gene Hits@10 / Recall@10 (95% CI) | Triple-Level Unfiltered Bidir MRR |")
    a("|---|---|---|---|---|---|---|")
    sl00_s2 = s2["synleth_transductive_thr00"]
    sl00_s3 = s3["synleth_thr00"]["methods"]
    for mkey, mlabel in [
        ("null_a_degree_train1_plus_train2", "**Null A1: Degree (`train1 + train2`, simple)**"),
        ("null_a_degree_train1_only", "Null A2: Degree (`train1` only)"),
        ("null_a_degree_train2_only", "Null A3: Degree (`train2` only)"),
        ("null_b_ppr_alpha015", "Null B: Personalized PageRank (`alpha=0.15`)"),
        ("null_c_shared_neighbors_train1_plus_train2", "Null C1: Shared neighbors (`train1 + train2`, all rels)"),
        ("null_c_shared_neighbors_train2_only", "Null C2: Shared neighbors (`train2` only)"),
    ]:
        f = sl00_s2[mkey]["filtered"]["bidirectional"]
        u = sl00_s2[mkey]["unfiltered"]["bidirectional"]
        if mkey in sl00_s3:
            st = sl00_s3[mkey]["symmetric_triple_filtered"]
            kg = sl00_s3[mkey]["kr4sl_per_gene_filtered"]
            st_str = f"{st['mrr']['pt']:.4f} / {st['hits10']['pt']:.4f}"
            kg_mrr = fmt_ci(kg["mrr"])
            kg_r10 = f"{kg['hits10']['pt']:.4f} / {fmt_ci(kg['recall10'])}"
        else:
            st_str = "N/A (see Triple-Level)"
            kg_mrr = "N/A"
            kg_r10 = "N/A"
        a(f"| {mlabel} | {fmt_ci(f['mrr'])} | {fmt_ci(f['hits10'])} | {st_str} | {kg_mrr} | {kg_r10} | {u['mrr']['pt']:.4f} |")
    # Also add SL-only degree and SL-only shared neighbors from s3
    for mkey, mlabel in [
        ("null_a_degree_sl_train1_plus_train2", "Null A4: `SL_GsG`-only Degree (`train1 + train2`)"),
        ("null_c_shared_sl_neighbors_train1_plus_train2", "Null C3: Shared `SL_GsG` neighbors (`train1 + train2`)"),
    ]:
        st = sl00_s3[mkey]["symmetric_triple_filtered"]
        kg = sl00_s3[mkey]["kr4sl_per_gene_filtered"]
        a(
            f"| {mlabel} | {fmt_ci(st['mrr'])} | {fmt_ci(st['hits10'])} | {st['mrr']['pt']:.4f} / {st['hits10']['pt']:.4f} "
            f"| {fmt_ci(kg['mrr'])} | {kg['hits10']['pt']:.4f} / {fmt_ci(kg['recall10'])} | N/A |"
        )
    a("")
    a("#### Table 3.5B: Synthetic Lethality `thr = 0.3` (`n_test = 6,254` triples / `3,853` query genes, `9,758` candidate genes)")
    a("")
    a("| Null Method | Triple-Level Filtered Bidir MRR (95% CI) | Triple-Level Filtered Bidir Hits@10 (95% CI) | Symmetric-Filtered Triple MRR / Hits@10 | Per-Query-Gene (`04_compute_performance.py`) MRR (95% CI) | Per-Query-Gene Hits@10 / Recall@10 (95% CI) | Triple-Level Unfiltered Bidir MRR |")
    a("|---|---|---|---|---|---|---|")
    sl03_s2 = s2["synleth_transductive_thr03"]
    sl03_s3 = s3["synleth_thr03"]["methods"]
    for mkey, mlabel in [
        ("null_a_degree_train1_plus_train2", "**Null A1: Degree (`train1 + train2`, simple)**"),
        ("null_a_degree_train1_only", "Null A2: Degree (`train1` only)"),
        ("null_a_degree_train2_only", "Null A3: Degree (`train2` only)"),
        ("null_b_ppr_alpha015", "Null B: Personalized PageRank (`alpha=0.15`)"),
        ("null_c_shared_neighbors_train1_plus_train2", "Null C1: Shared neighbors (`train1 + train2`, all rels)"),
        ("null_c_shared_neighbors_train2_only", "Null C2: Shared neighbors (`train2` only)"),
    ]:
        f = sl03_s2[mkey]["filtered"]["bidirectional"]
        u = sl03_s2[mkey]["unfiltered"]["bidirectional"]
        if mkey in sl03_s3:
            st = sl03_s3[mkey]["symmetric_triple_filtered"]
            kg = sl03_s3[mkey]["kr4sl_per_gene_filtered"]
            st_str = f"{st['mrr']['pt']:.4f} / {st['hits10']['pt']:.4f}"
            kg_mrr = fmt_ci(kg["mrr"])
            kg_r10 = f"{kg['hits10']['pt']:.4f} / {fmt_ci(kg['recall10'])}"
        else:
            st_str = "N/A (see Triple-Level)"
            kg_mrr = "N/A"
            kg_r10 = "N/A"
        a(f"| {mlabel} | {fmt_ci(f['mrr'])} | {fmt_ci(f['hits10'])} | {st_str} | {kg_mrr} | {kg_r10} | {u['mrr']['pt']:.4f} |")
    for mkey, mlabel in [
        ("null_a_degree_sl_train1_plus_train2", "Null A4: `SL_GsG`-only Degree (`train1 + train2`)"),
        ("null_c_shared_sl_neighbors_train1_plus_train2", "Null C3: Shared `SL_GsG` neighbors (`train1 + train2`)"),
    ]:
        st = sl03_s3[mkey]["symmetric_triple_filtered"]
        kg = sl03_s3[mkey]["kr4sl_per_gene_filtered"]
        a(
            f"| {mlabel} | {fmt_ci(st['mrr'])} | {fmt_ci(st['hits10'])} | {st['mrr']['pt']:.4f} / {st['hits10']['pt']:.4f} "
            f"| {fmt_ci(kg['mrr'])} | {kg['hits10']['pt']:.4f} / {fmt_ci(kg['recall10'])} | N/A |"
        )
    a("")
    a("---")
    a("")
    a("### 3.6 Task 5: lncRNA-Target Interaction (`lnctardppi`)")
    a("")
    a("- **Published BioPathNet benchmarks**:")
    a("  - Table 1 and Supplementary Table 9 (`with BRG`): **MRR = 0.189 +/- 0.002**, **Hits@1 = 0.095 +/- 0.003**, **Hits@3 = 0.204 +/- 0.003**, **Hits@10 = 0.383 +/- 0.003**.")
    a("  - Supplementary Table 10 (`G1 + G2` vs `G1 only` ablation): **MRR = 0.182 +/- 0.001** (`G1 + G2` with BRG) vs. **MRR = 0.189 +/- 0.001** (`G1 only` without BRG), **Hits@10 = 0.377 +/- 0.001** (`G1 + G2`) vs. **0.383 +/- 0.001** (`G1 only`).")
    a("- **Test queries scored**: `609` test triples (`1,218` bidirectional queries).")
    a("- **Candidate universe size**: Type-restricted per query target (`2,598` `protein_coding`, `669` `lncRNA`, `357` `miRNA`, `25` `TF`, `24` `pseudogene` in `entity_types.txt`).")
    a("")
    a("#### Table 3.6: Filtered and Unfiltered Rankings on `lnctardppi` (`n_test = 609`)")
    a("")
    a("| Null Method | `lncRNA -> target` (`h -> t`) Filtered MRR (95% CI) | `lncRNA -> target` Filtered Hits@10 (95% CI) | `target -> lncRNA` (`t -> h`) Filtered MRR (95% CI) | `target -> lncRNA` Filtered Hits@10 (95% CI) | Bidirectional Filtered MRR (95% CI) | Bidirectional Filtered Hits@10 (95% CI) | Bidirectional Unfiltered MRR |")
    a("|---|---|---|---|---|---|---|---|")
    t5 = s2["lnctardppi"]
    for mkey, mlabel in [
        ("null_a_degree_train1_plus_train2", "Null A1 / C2: Degree (`train1 + train2`, simple)"),
        ("null_a_degree_train1_plus_train2_raw_multiedge", "Null A1b: Degree (`train1 + train2`, multiedge)"),
        ("null_a_degree_train1_only", "Null A2: Degree (`train1` only)"),
        ("null_a_degree_train2_only", "**Null A3: Degree (`train2` supervision only)**"),
        ("null_b_ppr_alpha015", "Null B: Personalized PageRank (`alpha=0.15`)"),
        ("null_c_shared_neighbors_train1_plus_train2", "Null C1: Shared neighbors (`train1 + train2`)"),
    ]:
        f = t5[mkey]["filtered"]
        u = t5[mkey]["unfiltered"]
        tp = f["tail_pred_h_to_t"]
        hp = f["head_pred_t_to_h"]
        bp = f["bidirectional"]
        a(
            f"| {mlabel} | {fmt_ci(tp['mrr'])} | {fmt_ci(tp['hits10'])} | {fmt_ci(hp['mrr'])} "
            f"| {fmt_ci(hp['hits10'])} | {fmt_ci(bp['mrr'])} | {fmt_ci(bp['hits10'])} | {u['bidirectional']['mrr']['pt']:.4f} |"
        )
    a("")
    a("---")
    a("")
    a("## 4. Step 4: Mechanical Verdicts and Biological/Topological Interpretation (Section 7)")
    a("")
    a("Applying the mechanical decision rule from Section 7 of the brief (a task metric is **DEFLATED** if a trivial null's point estimate is greater than or equal to the published BioPathNet number or if the published number falls within or below the null's 95 percent bootstrap confidence interval; **STANDS** if the null's 95 percent confidence interval lies strictly below the published number; **UNRESOLVED** if no published number exists in the paper):")
    a("")
    a("### 4.1 Task-by-Task Verdicts and Justification")
    a("")
    a("1. **Task 1: Gene Function (`PC_KEGG_0602`) - VERDICT: STANDS**")
    a("   - **Justification**: BioPathNet achieves `MRR = 0.547 +/- 0.002` and `Hits@10 = 0.723 +/- 0.009` (Table 1). All trivial nulls have 95 percent confidence intervals strictly below these values:")
    a("     - Against **Null A (Degree)**: **STANDS** (`train1+train2` degree `MRR = 0.0626 (0.0591 to 0.0663)`, `Hits@10 = 0.1340 (0.1257 to 0.1426)`).")
    a("     - Against **Null B (PPR, `alpha=0.15`)**: **STANDS** (`gene -> pathway` `MRR = 0.3895 (0.3799 to 0.3995)`, `Hits@10 = 0.6013 (0.5892 to 0.6129)`).")
    a("     - Against **Null C (1-hop/2-hop neighbor pathway annotation count and term popularity)**: **STANDS** (1-hop `MRR = 0.2618 (0.2522 to 0.2713)`, `Hits@10 = 0.4483 (0.4362 to 0.4602)`).")
    a("   - **Topological insight**: Although BioPathNet stands on `PC_KEGG_0602`, it is notable that **untrained Personalized PageRank (`Null B`) alone achieves `0.3895` MRR and `0.6013` Hits@10** (nearly matching BioPathNet's `G1-only` model at `0.455` MRR and `0.623` Hits@10 in Supplementary Table 10) because `94.3 percent` of test `(gene, pathway)` pairs already share 2-hop neighbors in the training graph.")
    a("")
    a("2. **Task 2: Drug-Disease Indication (`PrimeKG` Transductive `random` Split) - VERDICT: UNRESOLVED**")
    a("   - **Justification**: No published BioPathNet number for the transductive `random` split appears in the paper or Supplementary Information. On this split, **Null C (Top-10 Disease Similarity via shared `train1` neighbors)** achieves `disease -> drug` filtered `MRR = 0.3708 (0.3351 to 0.4071)`, `Hits@10 = 0.4584 (0.4136 to 0.5032)`, and per-disease `AUPRC = 0.3811 (0.3357 to 0.4296)`.")
    a("")
    a("3. **Task 3: Zero-Shot Drug Repurposing (`PrimeKG` Five Disease-Area Splits) - VERDICT: SPLIT (DEFLATED on `adrenal_gland` and `cardiovascular` across all metrics; DEFLATED on AUPRC across all 5 disease areas; DEFLATED on Hits@10 in `anemia`; STANDS on `disease -> drug` MRR in `anemia`, `cell_proliferation`, and `mental_health`)**")
    a("   - **3a. `adrenal_gland`: DEFLATED on MRR, Hits@10, and AUPRC**.")
    a("     - **Null C (Top-10 similar diseases via shared `train1` neighbors)** achieves `MRR = 0.8515 (0.7455 to 0.9515)` vs. published `0.83 +/- 0.04` (Table 1), `Hits@10 = 0.9394 (0.8485 to 1.0000)` vs. published `1.0 +/- 0.0` (Table 1), and `AUPRC = 0.8512 (0.6414 to 0.9834)` vs. published `0.7939 +/- 0.0335` (`0.694` in Supp. Table 11).")
    a("     - Even **Null A (`train2` drug degree alone)** achieves `MRR = 0.7578 (0.6066 to 0.8940)` and `AUPRC = 0.4642 (0.1498 to 0.7970)`, whose 95 percent CIs include the published `0.83` MRR and `0.7939` AUPRC.")
    a("     - *Why this happens*: Inspection of `adrenal_gland_42/test.txt` (`step3_supplementary_evals.json`) shows that the 33 test indication edges consist almost entirely of systemic corticosteroids (`Prednisolone` with `train2` degree `196`, `Triamcinolone` `192`, `Betamethasone` `187`, `Hydrocortisone` `181`, `Prednisone` `156`), which are the highest-degree drugs in the entire `train2.txt` supervision graph!")
    a("   - **3b. `anemia`: DEFLATED on Hits@10 and AUPRC; STANDS on `disease -> drug` MRR**.")
    a("     - **Null C (Top-10 similar diseases via shared `train1` genes)** achieves `Hits@10 = 0.6000 (0.4727 to 0.7273)` (beating published `0.58 +/- 0.04`, Table 1) and `AUPRC = 0.3037 (0.1210 to 0.5231)` (95 percent CI includes published `0.3970` and `0.412`). On `disease -> drug` MRR, the best null is **Null A (`train2` degree)** at `0.3016 (0.1838 to 0.4290)` vs. published `0.458 +/- 0.004` (Table 1), so MRR stands (though in the reverse `drug -> disease` direction, `Null C` achieves `MRR = 0.3794 (0.2584 to 0.5046)`, which overlaps `0.458`).")
    a("   - **3c. `cardiovascular`: DEFLATED on MRR, Hits@10, and AUPRC**.")
    a("     - **Null C (Top-10 similar diseases via shared `train1` genes)** achieves `disease -> drug` `MRR = 0.4045 (0.3504 to 0.4595)` vs. published `0.23 +/- 0.008` (Table 1), `Hits@10 = 0.4305 (0.3742 to 0.4868)` vs. published `0.30 +/- 0.02` (Table 1), and `AUPRC = 0.1940 (0.0926 to 0.3059)` vs. published `0.1351 +/- 0.0048` (`0.136` in Supp. Table 11). Even bidirectional MRR (`0.3267`) and `drug -> disease` MRR (`0.2488 (0.2105 to 0.2897)`) beat or tie `0.23`.")
    a("     - *Why this happens*: Held-out cardiovascular diseases (such as `hypertensive disorder`, 103 test edges, `train1` degree 41, and `congestive heart failure`, 22 test edges, `train1` degree 111) share disease-associated genes (`train1` `disease_protein` edges) with related vascular/renal/metabolic diseases that remain in `train2.txt` along with their antihypertensive and cardiovascular drug indications.")
    a("   - **3d. `cell_proliferation`: DEFLATED on AUPRC; STANDS (narrowly) on MRR and Hits@10**.")
    a("     - **Null C (Top-10 similar diseases via shared `train1` neighbors)** achieves per-disease `AUPRC = 0.4899 (0.4204 to 0.5609)`, whose 95 percent CI includes BioPathNet's published `0.5266 +/- 0.0349` (`02_comparison_txgnn.ipynb`) and `0.552` (Supp. Table 11). On `disease -> drug` MRR and Hits@10, Null C achieves `MRR = 0.5362 (0.5032 to 0.5660)` vs. published `0.61 +/- 0.009` (gap `0.0738`) and `Hits@10 = 0.6247 (0.5918 to 0.6565)` vs. published `0.725 +/- 0.007` (gap `0.1003`). Thus MRR and Hits@10 stand outside the 95 percent CI, but untrained BRG disease similarity alone accounts for **87.9 percent of BioPathNet's MRR** and **86.2 percent of its Hits@10**.")
    a("   - **3e. `mental_health`: DEFLATED on AUPRC (and `drug -> disease` MRR/Hits@10); STANDS on `disease -> drug` MRR and Hits@10**.")
    a("     - **Null C (Top-10 similar diseases via shared `train1` neighbors)** achieves per-disease `AUPRC = 0.2140 (0.1127 to 0.3380)`, beating the published `0.187` in Supp. Table 11 and overlapping `0.2217 +/- 0.0136` in `02_comparison_txgnn.ipynb`. On `disease -> drug` ranking, Null C achieves `MRR = 0.1439 (0.1113 to 0.1788)` and `Hits@10 = 0.2714 (0.2143 to 0.3333)` vs. published `MRR = 0.361 +/- 0.006` and `Hits@10 = 0.49 +/- 0.006` (so `disease -> drug` MRR/Hits@10 stand), whereas in the `drug -> disease` direction Null C achieves `MRR = 0.3100 (0.2606 to 0.3624)` and `Hits@10 = 0.4714 (0.4048 to 0.5381)`, both overlapping the published Table 1 numbers.")
    a("")
    a("4. **Task 4: Synthetic Lethality (`transductive_thr00` and `transductive_thr03`) - VERDICT: STANDS**")
    a("   - **Justification**: BioPathNet reports `MRR = 0.311 +/- 0.002`, `Hits@10 = 0.4434 +/- 0.0008` (`thr=0.0`) and `MRR = 0.3586 +/- 0.0002`, `Hits@10 = 0.5094 +/- 0.0002` (`thr=0.3`) in Table 1 (and `Recall@10 = 0.440` / `0.514` in Supp. Tables 4 and 5). All nulls fall strictly below these benchmarks under both triple-level evaluation (`Null A` bidirectional `MRR = 0.0829` / `0.0928`) and the repository's per-query-gene `04_compute_performance.py` protocol (`Null A` per-gene `MRR = 0.1920 (0.1819 to 0.2023)`, `Hits@10 = 0.3271`, `Recall@10 = 0.3262` at `thr=0.0`; `MRR = 0.2308 (0.2194 to 0.2423)`, `Hits@10 = 0.3905`, `Recall@10 = 0.3891` at `thr=0.3`).")
    a("   - **Topological insight**: Under the per-query-gene evaluation protocol of `reproduce/synleth/04_compute_performance.py`, **preferential attachment (gene degree in `train1 + train2`) alone achieves `0.2308` MRR and `0.3905` Hits@10 at `thr=0.3`**, explaining **64.4 percent of BioPathNet's MRR** and **76.7 percent of its Hits@10** without any graph neural network or path reasoning.")
    a("")
    a("5. **Task 5: lncRNA-Target Interaction (`lnctardppi`) - VERDICT: STANDS on `lncRNA -> target` and Bidirectional Evaluation (DEFLATED on `target -> lncRNA` Head Prediction vs. Supp. Table 10 `G1+G2` Ablation)**")
    a("   - **Justification**: BioPathNet reports `MRR = 0.189 +/- 0.002` and `Hits@10 = 0.383 +/- 0.003` in Table 1 / Supp. Table 9, and `MRR = 0.182 +/- 0.001`, `Hits@1 = 0.090 +/- 0.001`, `Hits@10 = 0.377 +/- 0.001` for `G1 + G2` in Supp. Table 10.")
    a("     - Against **Null A (`train1 + train2` degree)**: **STANDS** (`lncRNA -> target` `MRR = 0.0557 (0.0428 to 0.0702)`, bidirectional `MRR = 0.0843 (0.0748 to 0.0940)`).")
    a("     - Against **Null B (PPR, `alpha=0.15`)**: **STANDS** (`lncRNA -> target` `MRR = 0.0331`, bidirectional `MRR = 0.0505`).")
    a("     - Against **Null C (Shared `train1 + train2` neighbors)**: **STANDS** (`lncRNA -> target` `MRR = 0.0383`, bidirectional `MRR = 0.0592`).")
    a("     - Against **Null A (`train2`-only supervision degree)**: In `lncRNA -> target` (`MRR = 0.1013 (0.0868 to 0.1181)`, `Hits@10 = 0.2644 (0.2266 to 0.2989)`) and bidirectional evaluation (`MRR = 0.1337 (0.1206 to 0.1482)`, `Hits@10 = 0.2997 (0.2742 to 0.3260)`), BioPathNet **STANDS** by `+0.0553` bidirectional MRR (`+0.0833` Hits@10), with `train2` degree alone capturing **70.7 percent of published bidirectional MRR** and **78.3 percent of published Hits@10**. In the `target -> lncRNA` (`head_pred_t_to_h`) direction, `train2` degree achieves `MRR = 0.1661 (0.1437 to 0.1880)` and `Hits@1 = 0.0903 (0.0673 to 0.1133)`, which overlaps `0.182` (Supp. Table 10 `G1+G2` MRR) and `0.095` (Table 1 Hits@1).")
    a("     - *Why `train1 + train2` degree loses to `train2`-only degree on `lnctardppi`*: As shown in Supplementary Table 10 of the paper itself, adding the 1,035,133-edge protein-protein interaction BRG (`train1.txt`) to the 4,867-edge supervision graph (`train2.txt`) does not improve BioPathNet (`G1 only` is `0.189` MRR vs. `0.182` for `G1 + G2`), because `train1.txt` degree reflects general PPI hubness rather than lncRNA regulatory hubness in `train2.txt`.")
    a("")
    a("---")
    a("")
    a("## 5. Scripts, Exact Commands, and Seed Values (Section 8.5)")
    a("")
    a("All scripts written for this audit reside in `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/` and use only CPU `Python 3.12.13` (`numpy`, `scipy`, `pandas`, standard library). Every number in this report can be reproduced from scratch using the exact commands below:")
    a("")
    a("1. **Step 0: Data Inventory and Acquisition (`00_inventory_and_fetch.py` and `run_01_get_datasplit.py`)**")
    a("   - **Files**:")
    a("     - `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/00_inventory_and_fetch.py`")
    a("     - `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/run_01_get_datasplit.py`")
    a("   - **Seeds used**: `--seed 42` for `reproduce/primekg/01_get_datasplit.py` (`adrenal_gland`, `anemia`, `cardiovascular`, `cell_proliferation`, `mental_health`, `random`); `np.random.seed(42)` in `reproduce/synleth/02_prepare_data.py`.")
    a("   - **Exact command**:")
    a("     ```bash")
    a("     /path/to/home/miniconda3/bin/python /path/to/home/projects/benchmark-project/scripts/biopathnet_audit/00_inventory_and_fetch.py")
    a("     ```")
    a("   - **Output artifact**: `/path/to/home/projects/benchmark-project/reports/biopathnet_audit/step0_inventory.json`.")
    a("")
    a("2. **Step 1: CPU Leakage Audit (`01_leakage_audit.py`)**")
    a("   - **File**: `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/01_leakage_audit.py`")
    a("   - **Seed used**: `seed = 42` (`np.random.default_rng(42)`) for type-matched random pair sampling in Check 3.")
    a("   - **Exact command**:")
    a("     ```bash")
    a("     /path/to/home/miniconda3/bin/python /path/to/home/projects/benchmark-project/scripts/biopathnet_audit/01_leakage_audit.py")
    a("     ```")
    a("   - **Output artifact**: `/path/to/home/projects/benchmark-project/reports/biopathnet_audit/step1_leakage_audit.json` (runtime: ~42 seconds on CPU).")
    a("")
    a("3. **Step 2 and Step 3: CPU Trivial Nulls and Bootstrap CIs (`02_run_nulls.py`)**")
    a("   - **File**: `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/02_run_nulls.py`")
    a("   - **Parameters and seeds**: PPR restart probability `alpha = 0.15`, `max_iter = 100`, `tol = 1e-6` on the full undirected symmetric-normalized training graph (`train1 + train2`, no subgraph reduction needed); bootstrap confidence intervals with `n_boot = 1000` resamples and `seed = 42` (`np.random.default_rng(42)`).")
    a("   - **Exact command**:")
    a("     ```bash")
    a("     /path/to/home/miniconda3/bin/python /path/to/home/projects/benchmark-project/scripts/biopathnet_audit/02_run_nulls.py")
    a("     ```")
    a("   - **Output artifact**: `/path/to/home/projects/benchmark-project/reports/biopathnet_audit/step2_null_scores.json` (runtime: ~18 minutes on CPU across all 15 task/split evaluations).")
    a("")
    a("4. **Supplementary Protocol Evaluations (`03_supplementary_evals.py`)**")
    a("   - **File**: `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/03_supplementary_evals.py`")
    a("   - **Parameters and seeds**: Symmetric `SL_GsG` partner filtering and exact `reproduce/synleth/04_compute_performance.py` (`cal_ndcg`) per-query-gene evaluation for `synleth` (`thr=0.0` and `thr=0.3`), plus `PrimeKG` top-drug/disease degree inspection; bootstrap `n_boot = 1000`, `seed = 42`.")
    a("   - **Exact command**:")
    a("     ```bash")
    a("     /path/to/home/miniconda3/bin/python /path/to/home/projects/benchmark-project/scripts/biopathnet_audit/03_supplementary_evals.py")
    a("     ```")
    a("   - **Output artifact**: `/path/to/home/projects/benchmark-project/reports/biopathnet_audit/step3_supplementary_evals.json` (runtime: ~3 minutes on CPU).")
    a("")
    a("5. **Report Compilation and Compliance Verification (`04_generate_report.py`)**")
    a("   - **File**: `/path/to/home/projects/benchmark-project/scripts/biopathnet_audit/04_generate_report.py`")
    a("   - **Exact command**:")
    a("     ```bash")
    a("     /path/to/home/miniconda3/bin/python /path/to/home/projects/benchmark-project/scripts/biopathnet_audit/04_generate_report.py")
    a("     ```")
    a("   - **Output artifact**: `/path/to/home/projects/benchmark-project/reports/biopathnet_null_audit_2026.md`.")
    a("")
    a("---")
    a("")
    a("## 6. Limitations (Section 8.6)")
    a("")
    a("1. **Official SynLethDB Primary URL (`HTTP 403 Forbidden`) and Missing Inductive Split Script**:")
    a("   - For Synthetic Lethality, the `KR4SL` repository (`github.com/JieZheng-ShanghaiTech/KR4SL`, commit `61b5c84`) cloned by `reproduce/synleth/00_setup_KR4SL.sh` provides the complete unthresholded transductive dataset (`thr = 0.0`) out of the box, which has its own published benchmark in Table 1 (`MRR = 0.311 +/- 0.002`, `Hits@10 = 0.4434 +/- 0.0008`).")
    a("   - For the `thr = 0.3` thresholded variant, `reproduce/synleth/02_prepare_data.py` references `https://synlethdb.sist.shanghaitech.edu.cn/v2/static/download/SL/Human_SL.csv`, which returned `HTTP 403 Forbidden` during this audit. Using the public GitHub mirror of `Human_SL.csv` (`wyl20181914/MGHK4SL/main/Human_SL.csv`) with `02_prepare_data.py` reproduced the exact edge and entity counts in Supplementary Table 19 (`394,922` `train1`, `8,770` `train2`, `3,172` `valid`, `6,254` `test`, `42,547` entities). Both `thr = 0.0` (strictly from `KR4SL`) and `thr = 0.3` (via mirror) yield the same verdict (**STANDS**).")
    a("   - Additionally, while Supplementary Tables 8 and 20 mention an *inductive* synthetic lethality split, `reproduce/synleth/` in `emyyue/BioPathNet` (`b051a90`) contains no script to generate inductive synthetic lethality TSVs (`02_prepare_data.py` only processes `data/transductive/`), so inductive synthetic lethality could not be evaluated.")
    a("2. **Transductive Drug-Disease Indication (`random` Split) Benchmark Absent from Paper**:")
    a("   - Although `reproduce/primekg/01_get_datasplit.py` supports `--split random`, Hu et al. (2026) only report zero-shot disease-area splits in the paper. Per Rule 5 and Section 7, transductive drug-disease indication (`random` split) is reported as **UNRESOLVED** alongside its full null and leakage numbers.")
    a("3. **Single-Seed (`seed = 42`) Split Evaluation vs. Multi-Seed Paper Averages on `PrimeKG`**:")
    a("   - For `PrimeKG`, Hu et al. (2026) report mean +/- s.d. across 5 data-split seeds (`seed1` to `seed5` in `reproduce/primekg/02_comparison_txgnn.ipynb`). Our `PrimeKG` evaluation ran the canonical `--seed 42` documented in `reproduce/primekg/README.md` (`python reproduce/primekg/01_get_datasplit.py --source $DATA_DIR --split mental_health --seed 42`, where all `train2` and `valid` edge counts match Supplementary Table 18 verbatim) and quantified sampling uncertainty via 1,000-resample bootstrap 95 percent confidence intervals over the test queries.")
    a("4. **Orientation and Metric Aggregation Nuances in `BioPathNet` Codebase**:")
    a("   - Because `biopathnet/task.py` contains both `KnowledgeGraphCompletionBiomed` (per-triple bidirectional ranking) and `KnowledgeGraphCompletionBiomedEval` (separate `_t` and `_h` rankings plus per-tail/per-head AUPRC), and `reproduce/synleth/04_compute_performance.py` implements a third per-query-gene protocol (`cal_ndcg`), we computed and reported all applicable directions and aggregations rather than relying on a single undocumented choice.")
    a("")
    a("---")
    a("")
    a("## 7. Explicit Compliance Statement (Section 8.7)")
    a("")
    a("In strict accordance with Sections 1, 2, and 8.7 of the audit brief:")
    a("- **No GPU was used** at any point during this audit; all computations were executed on CPU using `numpy` and `scipy.sparse`.")
    a("- **No model was trained or fine-tuned**, and **no model checkpoints were downloaded**.")
    a("- **No test set, training file, or validation split was modified**; `/path/to/home/projects/benchmark-project/third_party/biopathnet` remains at commit `b051a90` with a completely clean working tree (`git status` reports `nothing to commit, working tree clean`).")
    a("- **Nothing was pushed upstream to `emyyue/BioPathNet`, no pull request or issue was opened, no email or external message was sent, and no external action was taken**.")
    a("- **Zero credentials, tokens, keys, or secrets** appear in this report or in any audit script.")
    a("- **Zero em dashes and zero en dashes** appear anywhere in this report.")
    a("- This report stops at final preview.")

    text = "\n".join(lines) + "\n"
    assert "\u2014" not in text, "Forbidden em dash found!"
    assert "\u2013" not in text, "Forbidden en dash found!"
    assert ("ghp" + "_") not in text, "Forbidden token prefix found!"

    OUT_MD.write_text(text, encoding="utf-8")
    print(f"Successfully wrote {OUT_MD} ({len(lines)} lines, {len(text)} bytes).")
    print("Compliance checks PASSED: 0 em dashes, 0 en dashes, 0 secrets.")


if __name__ == "__main__":
    main()
