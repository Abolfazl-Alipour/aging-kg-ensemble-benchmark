# Consensus simple-rule baseline check

Date: December 15, 2026

## Question

The per-unit best of degree and personalized PageRank is test-selected. Reza proposed a deployable consensus of the two simple rules instead.

## Method

1. Source scores were the saved degree and personalized PageRank vectors from the December 12 common-protocol regrade on Beast.
2. Each score was converted to a percentile rank within the unit candidate universe. Tied scores received average ranks.
3. The consensus score was the equal average of degree percentile and personalized PageRank percentile.
4. Grading used the locked common protocol: disease to gene only, export-gene candidates, identical known-positive filtering, and pessimistic ties.
5. Reciprocal rank fusion with constant 60 was checked as a second fixed consensus formula.
6. This is a post hoc sensitivity analysis. The formula was fixed before computing its result in this check, but it was not in the original prespecified protocol.

## Primary units, 13 diseases

1. Model: mean reciprocal rank 0.012229, Hits at 10 0.019993, Hits at 100 0.088397.
2. Degree: mean reciprocal rank 0.003737, Hits at 10 0.007897, Hits at 100 0.057360.
3. Personalized PageRank: mean reciprocal rank 0.006650, Hits at 10 0.014109, Hits at 100 0.078269.
4. Equal rank-average consensus: mean reciprocal rank 0.012066, Hits at 10 0.025059, Hits at 100 0.102006.
5. Model mean reciprocal rank exceeded consensus by 0.000163, but model won only 4 of 13 units. Exact Wilcoxon p was 0.635.
6. Reciprocal rank fusion: mean reciprocal rank 0.009598, Hits at 10 0.018737, Hits at 100 0.088954. Model won 7 of 13 units.

## Secondary units, 16 diseases

1. Model: mean reciprocal rank 0.015980, Hits at 10 0.024988, Hits at 100 0.125704.
2. Equal rank-average consensus: mean reciprocal rank 0.012872, Hits at 10 0.027815, Hits at 100 0.114993.
3. Model won 8 of 16 units on mean reciprocal rank. Exact Wilcoxon p was 0.940.
4. Reciprocal rank fusion: mean reciprocal rank 0.011078, Hits at 10 0.014926, Hits at 100 0.093106.

## Interpretation

1. A fixed, deployable consensus of popularity and diffusion nearly ties the model on primary mean reciprocal rank.
2. The consensus beats the model on primary Hits at 10 and Hits at 100.
3. The per-unit oracle is not the only hard simple bar. Combining the two rules creates a stronger practical baseline than either rule alone.
4. This strengthens the paper conclusion that the model shows no useful shortlist advantage.
5. It should be reported as a post hoc sensitivity analysis, not silently substituted for the prespecified per-unit best bar.
