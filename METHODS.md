# Methods

## Benchmark design

1. Source graph: OptimusKG version 2.0 (190,531 nodes, 21,813,816 edges), reduced to a 1,431,945-edge background graph. Disease-gene edges are supervision, never background edges.
2. Disease names harmonized with the Mondo Disease Ontology. Primary units are 13 aging-related diseases in 6 co-withholding groups; 16 secondary units give 29 evaluated units.
3. For each unit, the target disease cluster, ontology ancestors, and related diseases (gene-overlap coefficient at least 0.3 and at least 20 shared genes, plus explicit strips) are withheld from training supervision. This removes 55.4% to 79.5% of supervision per primary fold.
4. Phenotype context remains. Between 41.7% and 94.2% of test positives are within two background-graph hops of the target.

## Grading protocol (common to every method)

1. Direction: disease to gene only.
2. Candidates: export genes, 16,951 to 17,067 per primary unit. The exact export gene universe differs per fold because export entities depend on retained supervision after withholding; a gene appearing only through removed supervision is absent from that fold export.
3. Test genes are graded one at a time. The known positives are the target disease own validation and test genes (retained target training supervision is zero). While grading one true target test gene, the other true target validation and test genes are removed from its competitors. False candidates remain, and genes known for other diseases also remain.
4. Ties are pessimistic: rank = 1 + number of remaining competitors scoring at least as high as the graded gene.
5. Reciprocal rank is computed per test gene and averaged within each disease; macro13 averages the 13 disease MRRs equally. Toy: ranks 3 and 1 give disease MRR (1/3 + 1)/2 = 0.667. Filtered Hits@10 and Hits@100 are the shares of test genes with rank at most 10 and at most 100 after this filter. They are recovery shares, not raw precision or an inspectable top list, because other true target genes are removed during each gene grading.
6. Macro13 averages 13 units equally. Micro averages 3,303 test associations. Six-group macro averages the 6 group means equally.

## Methods compared

1. BioPathNet: six layers, hidden dimension 32, DistMult messages, principal neighbourhood aggregation, binary cross-entropy, 64 negatives per positive, Adam, one full pass. Based on the Neural Bellman-Ford Network. Three seeds per primary unit. Longer training was tested: four-epoch Parkinson completion peaked at epoch 1; a second disease-held-out pass on three probes was mixed.
2. Degree: total incident edges in background graph plus training supervision.
3. Personalized PageRank: restart probability 0.5 from the target disease, undirected edges, duplicate edges summed, symmetric normalization.
4. Consensus: equal average of degree and PageRank percentile ranks. Not prespecified.
5. Ensemble: equal percentile-rank average of gradient boosting (24 graph-profile features), rank-64 phenotype-mapped matrix factorization, and phenotype-similarity voting. Target-label-free, not prespecified, five seeds. No hidden target labels used for features, training, training-disease selection, weights, or tuning.

## Calibrated training-disease selection benchmark

Answer-guided training-disease selection is reported only beside matched-random levels from the identical search. Greedy answer-guided training-disease oracle macro13 MRR 0.141778 against rich matched-random mean 0.098785. Oracle values are calibrated test-label-selected benchmarks, not ceilings and not deployable methods.

## Published BioPathNet split reanalysis

Released BioPathNet drug-repurposing splits were reanalysed without retraining. Test diseases remained in training supervision in four of five disease areas through other drug-disease relations. A no-training disease-similarity rule (drugs ranked by use in the ten diseases most similar by shared genes) exceeded published cardiovascular performance, nearly tied adrenal performance, and trailed BioPathNet by large mean-rank margins in anemia, cell proliferation, and mental health. Exact values are in `results/biopathnet_reanalysis/` and verified by `scripts/verify_headline.py`.

## Code map

1. `code/regrade/` common-protocol inference and grading.
2. `code/consensus/` consensus recomputation from baseline vectors.
3. `code/ensemble/` five-seed ensemble (`robust_method.py`) and single-seed predecessor.
4. `code/donor/`, `code/controls/`, `code/profile/`, `code/inputs/` ceiling and control analyses.
5. `code/training/`, `code/configs/`, `code/src/benchmark/` original training and baseline code.
6. `code/biopathnet_reanalysis/` published-split leakage and null-model analysis.

## Terminology note

Public text uses **training disease** for a disease whose known gene associations remained in retained supervision, **phenotype-similarity voting** for similarity-weighted voting by those diseases, and **transfer from training diseases** for the mechanism. Some code paths, identifiers, and result filenames retain the legacy word `donor` (for example `code/donor/` and `results/donor/`) to preserve exact reproduction paths; they mean the same training-disease concepts.
