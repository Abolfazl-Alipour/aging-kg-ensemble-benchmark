# Published BioPathNet splits: CPU methods check

Date: 2026-12-19. CPU only on Beast. No GPU. No paper edit.

## Verdict

No kill shot. Equal-percentile adapted ensemble did not beat published BioPathNet overall. Similarity top-10 remains only clear MRR/Hits@10 win, cardiovascular. Adapted ensemble with matrix factorization nearly tied anemia MRR and beat published anemia Hits@10, but lost badly cardiovascular and mental health because weak PageRank/counting percentile ranks diluted similarity signal.

## Data and protocol

1. Released PrimeKG disease-area splits in the released PrimeKG disease-area split download (set PRIMEKG_DIR) for 5 areas and 5 seeds.
2. Indication relation only. Disease to drug ranking. Drug candidates only.
3. Filtered grading: known indication positives from train2, validation, and test removed except graded positive. Pessimistic ties.
4. Test labels used only for grading and known-positive filtering, matching prior audit protocol.
5. Methods prespecified before run: indication counting in train2, degree train1+train2, personalized PageRank alpha 0.15, degree+PageRank percentile consensus, similarity top-10 shared genes weighted, equal percentile ensemble similarity+PageRank+counting, same plus matrix factorization.
6. Matrix factorization: rank-64 SVD of donor-disease by drug indication matrix, gene-profile TF-IDF kernel ridge mapping to factors, lambda 1.0.
7. Five seeds gave identical values to 4 decimals in every area. Split files appear effectively identical for these deterministic methods; seed variation in published values is model training variance.
8. AUPRC here is disease-mean indication AUPRC. Published supplementary AUPRC averages indication and contraindication, so AUPRC comparison is approximate, not exact.

## Results, MRR / Hits@10 / disease-mean AUPRC

| Area | Published BioPathNet MRR/Hits@10 | Counting | Degree | PageRank | Consensus | Similarity top-10 | Ensemble sim+PPR+count | Ensemble + MF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Adrenal | 0.830 / 1.000 | 0.789/0.788/0.469 | 0.002/0.000/0.005 | 0.188/0.394/0.400 | 0.005/0.000/0.011 | 0.829/0.849/0.811 | 0.707/0.879/0.586 | 0.786/0.879/0.691 |
| Anemia | 0.458 / 0.580 | 0.311/0.309/0.176 | 0.002/0.000/0.007 | 0.283/0.473/0.303 | 0.003/0.000/0.008 | 0.219/0.564/0.275 | 0.291/0.418/0.261 | 0.452/0.673/0.418 |
| Cardiovascular | 0.230 / 0.300 | 0.032/0.030/0.028 | 0.007/0.003/0.009 | 0.038/0.056/0.044 | 0.010/0.013/0.021 | 0.385/0.431/0.186 | 0.051/0.070/0.077 | 0.048/0.083/0.079 |
| Cell proliferation | 0.610 / 0.725 | 0.108/0.129/0.061 | 0.002/0.000/0.005 | 0.132/0.269/0.238 | 0.008/0.007/0.032 | 0.462/0.593/0.418 | 0.400/0.499/0.331 | 0.422/0.551/0.359 |
| Mental health | 0.361 / 0.490 | 0.001/0.000/0.003 | 0.029/0.071/0.043 | 0.079/0.143/0.117 | 0.046/0.105/0.072 | 0.134/0.205/0.190 | 0.042/0.091/0.073 | 0.059/0.105/0.092 |

## Interpretation

1. Similarity top-10 beat published BioPathNet cardiovascular MRR 0.385 versus 0.230 and Hits@10 0.431 versus 0.300. It nearly tied adrenal MRR 0.829 versus 0.830.
2. Ensemble plus MF nearly tied anemia MRR 0.452 versus 0.458 and beat Hits@10 0.673 versus 0.580.
3. Equal ensemble failed cardiovascular: 0.048 versus similarity alone 0.385. Percentile averaging with weak scorers destroyed sparse similarity signal.
4. Counting alone was strong adrenal 0.789 and anemia 0.311, weak elsewhere.
5. Degree and degree+PageRank consensus were near zero. Consensus formula that worked on OptimusKG disease-gene task does not transfer to PrimeKG drug ranking, where degree is anti-informative.
6. Any weighted ensemble tuned now would be post hoc on test areas. Honest next step would prespecify similarity-heavy or validation-tuned weights using validation split only, then grade test once.
7. Leakage caveat unchanged: test diseases remained in training supervision in 4 of 5 areas in prior audit. Beating published values on these splits would not prove unseen-disease discovery.

## Files

1. `run.py` prespecified CPU script.
2. `results.json` summary and by-seed values.
3. `results.txt` raw run output.
