# Inputs and leakage audit: 13 primary disease-held-out units

Date: 2026-12-16. Child 1 of the corrected ceiling audit. Protocol: `../PROTOCOL_FROZEN.md`, followed exactly. No paper edit, submission, push, upload, posting, email, or external contact.

## Bottom line

1. All 13 exact exports and all 13 saved baselines were found on Beast and read in full. No input is missing. There is no blocker for the other ceiling-audit arms on input grounds.
2. The background graph file `train1.txt` is byte-identical in all 13 exports: 1,431,945 rows, SHA-256 `b8896bb43d1daf2b02ac6223cb249a871a7936cfdbf2a64a9cb79fbf69d99ef7` in every unit. The sampled hash given in the task is the full-file hash, and it holds for all 13, not only a sample.
3. The strip-list field `counts.train1` is 1,420,095 in every unit. The gap is exactly 11,850 rows, which is exactly the number of `PHENOTYPE_PRESENT` disease-to-phenotype rows in `train1.txt`. Section 5 gives the arithmetic and the source evidence.
4. No eligible donor is excluded in any unit. Eligible donors are the distinct source diseases in that unit `train2.txt`, 547 to 637 per unit. Their overlap with the target, cluster mates, stripped ancestors, and stripped siblings or overlap diseases is empty in all 13 units. The empty intersections are stored per unit in `inputs_audit.json`.
5. The target disease has zero rows in `train2.txt` in every unit, as the protocol requires.
6. No unit has a direct background edge from the target disease to any test gene, to any valid gene, or to any known positive gene. In fact `train1.txt` contains no disease-to-gene row at all in either direction. Every `ASSOCIATED_WITH` row in `train1.txt` runs from a phenotype node (`hp:`) to a gene.
7. Target disease context in the background graph is phenotype links plus a few ontology and drug links: 10 to 98 incident edges per unit, of which 8 to 96 are retained `PHENOTYPE_PRESENT` edges. These retained disease-phenotype edges are the `keep_disphe` design, not an accident. Table 3 gives the per-unit split by relation and direction.
8. The 13 primary units fall into exactly six actual co-withholding groups, recovered from the distinct `cluster_mates_withheld` sets in the strip lists. One rev22 table entry is incomplete against the strip list: Supplementary Table S3 lists 4 familial Alzheimer names, but the strip list withholds 5 diseases, including Alzheimer disease 18 (`mondo:0014265`). The six-group structure itself matches rev22. Section 4 gives the groups.

## 1. What was read, and where

1. Beast route: `~/workspace/tools/home-ssh.sh beast`. Hostname `beast`, user `reza`. Route check `git -C /path/to/home/projects/agescape-revision rev-parse --short HEAD` returned `04bb3da`, matching the frozen protocol. Beast is not deeprig.
2. Regrade root on Beast: `/path/to/regrade`, a symlink to `/path/to/regrade`.
3. Exact export for a unit: `/path/to/regrade/extract/persist/data_processed/m2/lodo_exports/<unit with : replaced by __>_keep_disphe/`, containing `train1.txt`, `train2.txt`, `valid.txt`, `test.txt`, `entities.txt`, `entity_names.txt`, `entity_types.txt`, and `strip_list.json`.
4. Saved baseline for a unit: `/path/to/regrade/outputs/baselines/<export name>.npz` plus the matching `.json`. The candidate gene list is the `export_genes` array in the `.npz` file.
5. Every file above was hashed with SHA-256 and read in full for every unit. Hashes, byte sizes, and exact paths per unit are in `inputs_audit.json`. Nothing was written on Beast. The audit script ran over standard input and printed JSON.

Plain-English terms used below:

1. Background graph (`train1.txt`): fixed biological knowledge edges that are not disease-gene supervision, for example phenotype-to-gene, pathway-to-gene, gene-to-gene, and disease-to-phenotype edges.
2. Training supervision (`train2.txt`): retained disease-to-gene associations for other diseases. A donor is a disease that still has such rows, so a similarity method could copy its gene list.
3. Known positives: the target disease gene associations in `train2.txt` plus `valid.txt` plus `test.txt`. Target rows in `train2.txt` are zero in all 13 units, so known positives here equal valid genes plus test genes, and the two sets do not overlap.
4. Cluster mates: diseases withheld together with the target, so none of them can act as a donor.
5. Ancestors stripped: broader ontology parent diseases of the withheld cluster, removed from supervision.
6. Siblings or overlap-stripped diseases: related diseases removed because their gene lists overlap the withheld key too much, plus two explicit strips in the Parkinson units. The strip field is `siblings_stripped`; the source field says `overlap_rule` for almost all of them.
7. Disclosed band: related diseases that were kept in supervision on purpose and disclosed. They are eligible donors. In every unit, every disclosed-band disease is present as a `train2.txt` source.
8. Exclusion union: target plus cluster mates plus ancestors plus siblings, counted once each. The three lists do not overlap each other in any unit, and the disclosed band does not overlap the union.

## 2. Per-unit counts

Table 1. One row per primary unit, in frozen protocol order. Candidates are baseline `export_genes`, checked equal as a set, and in the same order, to the `ensembl:` entities in the exact export. Donors are distinct `train2.txt` sources. Exclusions are the union count including the target.

| Unit | Disease (strip list name) | Cluster | Candidates | Known | Test | Valid | train1 | train2 | Entities | Donors | Exclusions | Ancestors | Siblings | Band | Target train2 rows |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mondo:0010196 | Werner syndrome | c1_progeria | 16,954 | 856 | 730 | 126 | 1,431,945 | 59,454 | 42,825 | 616 | 70 | 28 | 36 | 63 | 0 |
| mondo:0008310 | Hutchinson-Gilford progeria syndrome | c1_progeria | 16,954 | 467 | 394 | 73 | 1,431,945 | 58,021 | 42,825 | 624 | 62 | 28 | 28 | 30 | 0 |
| mondo:0011913 | Alzheimer disease 3 | c2_ad_familial | 16,951 | 75 | 68 | 7 | 1,431,945 | 41,627 | 42,822 | 579 | 98 | 17 | 76 | 23 | 0 |
| mondo:0012853 | Fontaine progeroid syndrome | c1_progeria | 16,954 | 230 | 201 | 29 | 1,431,945 | 59,970 | 42,825 | 625 | 61 | 28 | 27 | 16 | 0 |
| mondo:0014157 | mandibular hypoplasia-deafness-progeroid syndrome | c6_singletons | 17,062 | 60 | 52 | 8 | 1,431,945 | 78,480 | 42,933 | 633 | 71 | 45 | 20 | 0 | 0 |
| mondo:0957576 | parkinson disease 25 autosomal recessive | c3_pd | 17,045 | 151 | 127 | 24 | 1,431,945 | 52,982 | 42,916 | 547 | 122 | 9 | 109 | 43 | 0 |
| mondo:0008199 | late-onset Parkinson disease | c3_pd | 16,953 | 66 | 57 | 9 | 1,431,945 | 39,274 | 42,824 | 548 | 121 | 9 | 108 | 0 | 0 |
| mondo:0007669 | renal cysts and diabetes syndrome | c4_mody | 17,067 | 307 | 258 | 49 | 1,431,945 | 81,624 | 42,938 | 636 | 47 | 21 | 24 | 22 | 0 |
| mondo:0010785 | maternally-inherited diabetes and deafness | c6_singletons | 16,977 | 110 | 96 | 14 | 1,431,945 | 66,714 | 42,848 | 626 | 78 | 45 | 27 | 16 | 0 |
| mondo:0012192 | permanent neonatal diabetes mellitus-pancreatic and cerebellar agenesis | c5_ndm | 16,955 | 334 | 281 | 53 | 1,431,945 | 61,995 | 42,826 | 626 | 64 | 29 | 28 | 21 | 0 |
| mondo:0012522 | diabetes mellitus transient neonatal 3 | c5_ndm | 17,063 | 300 | 251 | 49 | 1,431,945 | 85,648 | 42,934 | 637 | 53 | 29 | 17 | 17 | 0 |
| mondo:0100164 | permanent neonatal diabetes mellitus | c5_ndm | 17,063 | 529 | 459 | 70 | 1,431,945 | 85,648 | 42,934 | 637 | 53 | 29 | 17 | 13 | 0 |
| mondo:0100165 | permanent neonatal diabetes mellitus 1 | c5_ndm | 17,063 | 379 | 329 | 50 | 1,431,945 | 85,648 | 42,934 | 637 | 53 | 29 | 17 | 13 | 0 |

Checks that hold for every row of Table 1:

1. `train2.txt`, `valid.txt`, and `test.txt` row counts equal the strip-list `counts` fields exactly.
2. Baseline JSON `train_edges` equals actual `train1.txt` rows plus actual `train2.txt` rows. Baseline JSON `graph_nodes` equals the entity count. Baseline JSON `export_genes` equals the `.npz` candidate count, and the `.npz` SHA-256 equals the hash recorded in the baseline JSON.
3. No duplicate triples and no malformed rows in `train1.txt`, `train2.txt`, `valid.txt`, or `test.txt`. Valid and test gene sets are disjoint. Every valid gene and every test gene is in the candidate set.
4. `entities.txt`, `entity_names.txt`, and `entity_types.txt` have the same rows in the same order. The target disease is in the entity list in every unit.
5. Candidate counts run from 16,951 to 17,067 across the 13 primary units.
6. Three neonatal diabetes units (`mondo:0012522`, `mondo:0100164`, `mondo:0100165`) share a byte-identical `train2.txt` and byte-identical entity files. Their valid and test sets differ. The three units share the same cluster mates, the same stripped ancestors, and the same stripped siblings, which is what determines retained supervision. Their disclosed bands differ, but band diseases are retained either way, so `train2.txt` does not change.

Known positives against strip `key_size`: in 6 units `key_size` is larger than valid plus test by exactly the `zero_vector_genes_excluded` count (1 to 3 genes). Those genes are in neither the candidate set, nor the entity list, nor valid or test. So `key_size` counts the withheld key before zero-vector genes were dropped, and known positives for grading are valid plus test as in Table 1. The excluded gene identifiers are stored per unit in `inputs_audit.json`.

## 3. Donors and exclusions, per unit

Table 2. Donor proof and exclusion composition. The donor-exclusion overlap is the size of the intersection of distinct `train2.txt` sources with the exclusion union. It is zero everywhere, which is the proof that no eligible donor is excluded. Full donor lists, full exclusion lists, and the four separate empty intersections (target, cluster mates, ancestors, siblings) are in `inputs_audit.json`.

| Unit | Cluster mates incl. target | Ancestors (with supervision) | Siblings | Exclusion union | Donors (all sources) | Donors (mondo only) | Donor-exclusion overlap | Band retained as donors |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| mondo:0010196 | 6 | 28 (4) | 36 | 70 | 616 | 608 | 0 | 63 of 63 |
| mondo:0008310 | 6 | 28 (4) | 28 | 62 | 624 | 616 | 0 | 30 of 30 |
| mondo:0011913 | 5 | 17 (2) | 76 | 98 | 579 | 570 | 0 | 23 of 23 |
| mondo:0012853 | 6 | 28 (4) | 27 | 61 | 625 | 617 | 0 | 16 of 16 |
| mondo:0014157 | 6 | 45 (3) | 20 | 71 | 633 | 625 | 0 | 0 of 0 |
| mondo:0957576 | 4 | 9 (2) | 109 | 122 | 547 | 537 | 0 | 43 of 43 |
| mondo:0008199 | 4 | 9 (2) | 108 | 121 | 548 | 539 | 0 | 0 of 0 |
| mondo:0007669 | 2 | 21 (0) | 24 | 47 | 636 | 626 | 0 | 22 of 22 |
| mondo:0010785 | 6 | 45 (3) | 27 | 78 | 626 | 618 | 0 | 16 of 16 |
| mondo:0012192 | 7 | 29 (1) | 28 | 64 | 626 | 617 | 0 | 21 of 21 |
| mondo:0012522 | 7 | 29 (1) | 17 | 53 | 637 | 627 | 0 | 17 of 17 |
| mondo:0100164 | 7 | 29 (1) | 17 | 53 | 637 | 627 | 0 | 13 of 13 |
| mondo:0100165 | 7 | 29 (1) | 17 | 53 | 637 | 627 | 0 | 13 of 13 |

Notes on Table 2:

1. Donor counts follow the frozen protocol literally: every distinct `train2.txt` source counts. Most donors are `mondo:` diseases. Each unit also has 3 to 5 `efo:` sources, 2 `oba:` sources, and 2 to 3 `orphanet:` sources. The mondo-only column is given so the donor arm can see the effect of a narrower reading without recounting. The frozen protocol does not narrow it.
2. Many stripped ancestors carry zero supervision edges in the strip list itself, so they could never have been donors. The parenthetical count in Table 2 is the number of ancestors with supervision edges above zero. Exclusion union counts still include all listed ancestors, because the protocol excludes the listed diseases as named.
3. Sibling strips are almost all `overlap_rule`. The two Parkinson units also strip `mondo:0009839` by an explicit rule (`explicit_D2`), and `mondo:0011706` by both rules. Sibling overlap coefficients run from about 0.30 to 1.00. Disclosed-band overlap coefficients run from about 0.15 to just under 0.30. Exact per-disease values are in the strip lists inside `inputs_audit.json`.
4. Two units have an empty disclosed band: `mondo:0014157` and `mondo:0008199`. In the other 11 units the whole band is retained as donors.
5. Donor gene-list sizes in `train2.txt` start at 1 row in every unit. Per-unit maxima run from 1,161 to 4,049 rows, with medians of 25 to 34 rows. Per-unit minima, medians, and maxima are in `inputs_audit.json`.

## 4. Six actual co-withholding groups

The groups below are the six distinct `cluster_mates_withheld` sets among the 13 primary units. Units in one group share the same withheld cluster. Mate names come from the primary exports `entity_names.txt` files. The rev22 comparison reads Supplementary Table S3 in `paper_rev22.tex`.

| Cluster | Withheld mates (count) | Primary units in group | rev22 S3 names (count) |
|---|---:|---|---:|
| c1_progeria | efo:0005422, mondo:0008310, mondo:0010196, mondo:0012853, mondo:0018203, mondo:0019321 (6) | mondo:0010196, mondo:0008310, mondo:0012853 (3) | Progeria (6) |
| c2_ad_familial | mondo:0007088, mondo:0011913, mondo:0014265, mondo:0015140, mondo:0100087 (5) | mondo:0011913 (1) | Familial Alzheimer (4) |
| c3_pd | mondo:0000828, mondo:0008199, mondo:0017279, mondo:0957576 (4) | mondo:0957576, mondo:0008199 (2) | Parkinson (4) |
| c4_mody | mondo:0007669, mondo:0018911 (2) | mondo:0007669 (1) | Maturity-onset diabetes of the young (2) |
| c5_ndm | mondo:0012192, mondo:0012480, mondo:0012522, mondo:0020525, mondo:0030089, mondo:0100164, mondo:0100165 (7) | mondo:0012192, mondo:0012522, mondo:0100164, mondo:0100165 (4) | Neonatal diabetes (7) |
| c6_singletons | mondo:0010785, mondo:0011150, mondo:0013523, mondo:0014157, mondo:0014527, orphanet:75496 (6) | mondo:0014157, mondo:0010785 (2) | Singletons (6) |

Group member names, in the same mate order as the table:

1. `c1_progeria`: efo:0005422 = skin aging; mondo:0008310 = Hutchinson-Gilford progeria syndrome; mondo:0010196 = Werner syndrome; mondo:0012853 = Fontaine progeroid syndrome; mondo:0018203 = LMNA-related cardiocutaneous progeria syndrome; mondo:0019321 = atypical Werner syndrome.
2. `c2_ad_familial`: mondo:0007088 = Alzheimer disease type 1; mondo:0011913 = Alzheimer disease 3; mondo:0014265 = Alzheimer disease 18; mondo:0015140 = early-onset autosomal dominant Alzheimer disease; mondo:0100087 = familial Alzheimer disease.
3. `c3_pd`: mondo:0000828 = juvenile-onset Parkinson disease; mondo:0008199 = late-onset Parkinson disease; mondo:0017279 = young-onset Parkinson disease; mondo:0957576 = parkinson disease 25, autosomal recessive early-onset, with impaired intellectual development.
4. `c4_mody`: mondo:0007669 = renal cysts and diabetes syndrome; mondo:0018911 = maturity-onset diabetes of the young.
5. `c5_ndm`: mondo:0012192 = permanent neonatal diabetes mellitus-pancreatic and cerebellar agenesis syndrome; mondo:0012480 = diabetes mellitus, transient neonatal, 2; mondo:0012522 = diabetes mellitus, transient neonatal, 3; mondo:0020525 = transient neonatal diabetes mellitus; mondo:0030089 = diabetes mellitus, permanent neonatal 4; mondo:0100164 = permanent neonatal diabetes mellitus; mondo:0100165 = permanent neonatal diabetes mellitus 1.
6. `c6_singletons`: mondo:0010785 = maternally-inherited diabetes and deafness; mondo:0011150 = acroosteolysis-keloid-like lesions-premature aging syndrome; mondo:0013523 = Nestor-Guillermo progeria syndrome; mondo:0014157 = mandibular hypoplasia-deafness-progeroid syndrome; mondo:0014527 = progeroid features-hepatocellular carcinoma predisposition syndrome; orphanet:75496 = Ehlers-Danlos syndrome, progeroid type.

rev22 agreement and the one mismatch:

1. Six groups in the strip lists, six rows in rev22 Supplementary Table S3, and the same grouping of the 13 primary units, including the two primary singleton-labelled diseases (`mondo:0014157` and `mondo:0010785`) counted as one set, as rev22 states.
2. Five groups match rev22 member counts exactly: progeria 6, Parkinson 4, maturity-onset diabetes of the young 2, neonatal diabetes 7, singletons 6. Some member names differ in wording between rev22 and `entity_names.txt`, for example juvenile Parkinson disease against juvenile-onset Parkinson disease. The identifiers above are the audit record.
3. Familial Alzheimer does not match. The strip list withholds 5 diseases: `mondo:0007088`, `mondo:0011913`, `mondo:0014265`, `mondo:0015140`, and `mondo:0100087`. rev22 Supplementary Table S3 names 4: familial Alzheimer disease, early-onset autosomal dominant Alzheimer disease, Alzheimer disease 3, and Alzheimer disease type 1. The missing name is Alzheimer disease 18, `mondo:0014265`. For ceiling work, the strip list governs: `mondo:0014265` is withheld and cannot be a donor for `mondo:0011913`. It is also absent from that unit `train2.txt` sources, as Table 2 proves.

## 5. The train1 row-count discrepancy, explained

1. Actual `train1.txt` rows in every primary export: 1,431,945. Strip-list field `counts.train1` in every primary export: 1,420,095. Difference: 11,850.
2. Rows in `train1.txt` with relation `PHENOTYPE_PRESENT`: exactly 11,850, namely 11,532 `mondo:` to `hp:` rows plus 318 `orphanet:` to `hp:` rows. Arithmetic: 1,431,945 minus 11,850 equals 1,420,095, the strip field, to the row.
3. The export name suffix is `keep_disphe`, and the Beast config `code/configs/m2_lodo_baselines_keep.yaml` states the baseline graph is `train1 with DIS-PHE + train2`, where DIS-PHE is the disease-phenotype edge set. The older baseline script docstring in `code/scripts/m2_run_lodo_baselines.py` describes the earlier graph as background minus DIS-PHE. So the strip count field records the background graph without disease-phenotype edges, while the shipped `keep_disphe` file keeps them. The count field was not updated for the keep variant.
4. Limit of the evidence: the export generator that wrote `strip_list.json` is not in the regrade root code searched for this audit, so no generator line assigns the field in front of us. The explanation rests on the exact row arithmetic in point 2 plus the config wording in point 3. That is enough to use the actual file as the input and to treat `counts.train1` as a stale field, not as a missing-rows problem.
5. The same pattern holds inside each strip list. `counts.ctx_edges_audit` equals all background edges incident to the target. `counts.ctx_edges_disphe_removed` equals the target `PHENOTYPE_PRESENT` edges among them. `counts.ctx_edges_export` equals the rest. All three equalities hold in all 13 units. Table 3 shows the numbers.
6. Practical rule for the other arms: read `train1.txt` itself, 1,431,945 rows, identical across units. Do not rebuild the background graph from `counts.train1`, and do not drop `PHENOTYPE_PRESENT` rows unless an arm is explicitly testing that removal.

## 6. Direct background edges incident to the target

Table 3. Every `train1.txt` row touching the target disease, by direction and relation. Out means the target is the head. In means the target is the tail. The last column answers the direct-leakage question for test genes.

| Unit | Incident total | Out PHENOTYPE_PRESENT to hp | In PARENT | Out PARENT | In INDICATION from chembl | Direct edge to a test gene |
|---|---:|---:|---:|---:|---:|---|
| mondo:0010196 | 37 | 34 | 2 | 0 | 1 | no |
| mondo:0008310 | 23 | 15 | 4 | 0 | 4 | no |
| mondo:0011913 | 23 | 22 | 1 | 0 | 0 | no |
| mondo:0012853 | 98 | 96 | 2 | 0 | 0 | no |
| mondo:0014157 | 29 | 27 | 2 | 0 | 0 | no |
| mondo:0957576 | 13 | 12 | 1 | 0 | 0 | no |
| mondo:0008199 | 32 | 30 | 1 | 1 | 0 | no |
| mondo:0007669 | 38 | 37 | 1 | 0 | 0 | no |
| mondo:0010785 | 17 | 15 | 2 | 0 | 0 | no |
| mondo:0012192 | 33 | 29 | 4 | 0 | 0 | no |
| mondo:0012522 | 12 | 11 | 1 | 0 | 0 | no |
| mondo:0100164 | 15 | 8 | 2 | 5 | 0 | no |
| mondo:0100165 | 10 | 8 | 2 | 0 | 0 | no |

Reading Table 3:

1. No target has any incident edge to a gene node, in either direction, under any relation. So there is no direct target-to-test-gene background edge in any unit, and also none to a valid gene or to any known positive gene. The full incident edge lists are in `inputs_audit.json`.
2. The only target context is retained phenotype links, ontology parent links, and, for the two progeria units `mondo:0010196` and `mondo:0008310`, drug indication links into the target. Any background signal about the target must travel through phenotype nodes, parent diseases, or drug nodes first. That is a property of the frozen inputs, stated here without a ceiling claim.
3. Incident totals match strip `ctx_edges_audit` in every unit, as Section 5 point 5 states. Primary roster context counts in rev22 are consistent with these totals.

## 7. Relation counts and entity type counts

`train1.txt` is identical across units, so its relation counts are one table, not 13. Per-unit long-form counts for all four triple files are in `inputs_relations.csv`.

| train1 relation | Rows |
|---|---:|
| ASSOCIATED_WITH | 768,844 |
| INTERACTS_WITH | 642,963 |
| PHENOTYPE_PRESENT | 11,850 |
| TARGET | 1,886 |
| INDICATION | 1,741 |
| ENZYME | 1,564 |
| PARENT | 1,125 |
| TRANSPORTER | 914 |
| INHIBITOR | 212 |
| CARRIER | 211 |
| AGONIST | 155 |
| ANTAGONIST | 139 |
| CONTRAINDICATION | 108 |
| BLOCKER | 96 |
| POSITIVE_ALLOSTERIC_MODULATOR | 66 |
| ALLOSTERIC_ANTAGONIST | 16 |
| PARTIAL_AGONIST | 14 |
| MODULATOR | 11 |
| NEGATIVE_ALLOSTERIC_MODULATOR | 9 |
| OPENER | 7 |
| INVERSE_AGONIST | 4 |
| OFF_LABEL_USE | 4 |
| RELEASING_AGENT | 3 |
| POSITIVE_MODULATOR | 2 |
| ACTIVATOR | 1 |

Shape of the background graph, checked on the actual rows:

1. `ASSOCIATED_WITH` (768,844 rows) is phenotype `hp:` to gene only. No disease-prefix head points to a gene, and no gene head points to a disease-prefix tail, under any relation.
2. `INTERACTS_WITH` (642,963 rows) is Gene Ontology to gene, gene to gene, and Reactome to gene.
3. `PHENOTYPE_PRESENT` (11,850 rows) is disease to phenotype. This is the retained DIS-PHE set from Section 5.
4. The remaining relations are drug and ontology links: drug target, indication, enzyme, transporter, and similar small sets, plus 1,125 `PARENT` ontology rows.
5. `train1.txt` has 5,429 self-loop rows and zero duplicate triples. Self-loops are part of the frozen graph. Arms that build adjacency matrices should state how they treat them.
6. `train2.txt`, `valid.txt`, and `test.txt` contain only `ASSOCIATED_WITH` rows, disease head to `ensembl:` gene tail. Valid and test heads are the target disease only.

Entity types. `entity_types.txt` gives a numeric code per entity. The exact export does not ship a code legend, so the table below reports codes with their identifier-prefix composition, which is exact. Counts vary by unit only through the gene count, because the non-gene entity sets are the same size in every primary export. Long-form per-unit counts are in `inputs_entity_types.csv`.

| Type code | Prefix composition | Count range across 13 units |
|---|---|---:|
| 1 | go 12,106 | 12,106 |
| 2 | go 1,831 | 1,831 |
| 3 | doid 1, efo 80, mondo 825, oba 3, orphanet 3, otar 1 | 913 |
| 4 | chembl 1,244, drugbank 26 | 1,270 |
| 6 | ensembl (all of this code) | 16,951 to 17,067 |
| 7 | go 4,643 | 4,643 |
| 8 | reactome 2,215 | 2,215 |
| 9 | hp 2,893 | 2,893 |

Code 6 is the gene code: it is exactly the `ensembl:` entities, hence exactly the candidate set. Code 3 collects disease-like prefixes (`mondo:`, `efo:`, `orphanet:`, `doid:`, `otar:`, `oba:`). Code 4 collects drug prefixes (`chembl:`, `drugbank:`). Code 8 is Reactome, code 9 is phenotype. Codes 1, 2, and 7 split the `go:` entities into three sets. The export does not name those three sets, so this report does not name them either. Arms needing Gene Ontology namespaces must get them from an exact source, not from the code numbers alone.

## 8. Leakage audit summary

1. Target supervision in training: zero target rows in `train2.txt`, all 13 units. Pass.
2. Excluded donors in training: donor overlap with target, cluster mates, ancestors, and siblings is empty, all 13 units. Pass. Full lists in `inputs_audit.json`.
3. Direct target-to-test-gene background edge: none, all 13 units. Also none to valid or known positive genes. Pass.
4. Disease-gene rows hidden in the background graph: none in either direction. `ASSOCIATED_WITH` in `train1.txt` is phenotype-to-gene only. Pass.
5. Retained target phenotype edges: present by design (`keep_disphe`), 8 to 96 per unit. This is disclosed context, not a leak found by this audit. Any ceiling statement is conditional on these edges being in the graph, per the frozen protocol question.
6. Disclosed band: retained as donors in full, overlap coefficients about 0.15 to under 0.30. Disclosed and eligible under the frozen protocol. Donor arms must not quietly drop the band, and must not treat band donors as excluded.
7. Test-informed strip design: sibling strips were chosen by gene overlap with the withheld key, as rev22 already discloses. This audit confirms the strip lists as shipped. It cannot make the design test-blind after the fact. Ceiling claims stay conditional on this design.
8. Shared background graph: one identical `train1.txt` for all units. The graph is not rebuilt per unit, so phenotype edges of withheld cluster mates and excluded diseases remain in the graph wherever the shared graph has them, even though their supervision is withheld. That is the frozen input. Arms should not describe the graph as rebuilt per unit.

## 9. Files, rerun commands, and blockers

Files written by this child, all under `inputs/`:

1. `INPUTS_REPORT.md`: this report.
2. `inputs_audit.json`: full machine-readable audit. Per unit it holds exact paths, file hashes and sizes, the complete strip list, row counts, candidate checks, known and test gene lists, exclusion lists, the full eligible donor list, the four empty donor-exclusion intersections, target incident edge lists, relation counts, and entity type counts. It also holds the six groups.
3. `inputs_summary.csv`: one row per unit with the protocol output-schema fields (unit, name, cluster, candidate count, known count, test count, exclusions count, eligible donor count, input paths) plus the audit counts in Tables 1 to 3.
4. `inputs_groups.csv`: the six co-withholding groups with mates, mate names, primary units, and the rev22 Supplementary Table S3 comparison.
5. `inputs_relations.csv`: relation counts per unit and triple file, long form.
6. `inputs_entity_types.csv`: entity type code counts per unit, long form, with prefix composition.
7. `audit_inputs.py`: Beast-side audit code. It writes nothing on Beast and prints JSON.
8. `make_report.py`: local code that builds the CSV files and this report from `inputs_audit.json`.

Rerun commands, from this `inputs/` directory:

1. `~/workspace/tools/home-ssh.sh beast 'python3 -' < audit_inputs.py > inputs_audit.json`
2. `python3 make_report.py`

Blockers: none. Every exact input named in the frozen protocol was present and readable. Two cautions carry forward, neither of which blocks the other arms:

1. Treat strip `counts.train1` as stale. Use the actual 1,431,945-row file. Section 5.
2. Treat the strip list, not rev22 Supplementary Table S3, as the withheld-set record for familial Alzheimer. `mondo:0014265` is withheld. Section 4.
