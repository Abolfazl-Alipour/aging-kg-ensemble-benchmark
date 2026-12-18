#!/usr/bin/env python3
"""Hand-checkable unit tests for controls_audit.py.

Every expected number below is computed by hand in the comments.
Run: python3 -m unittest test_controls -v
"""

import collections
import random
import unittest

import numpy as np

from controls_audit import (
    degree_band,
    dist_group,
    donor_order,
    eligible_donor_names,
    grade,
    oracle_cells,
    ranks_from_scores,
    sample_matched,
    select_oracle_cell,
    summarize_random,
)


def known_mask(n, idx):
    mask = np.zeros(n, dtype=bool)
    mask[list(idx)] = True
    return mask


class TestRankingDirection(unittest.TestCase):
    def test_higher_score_ranks_first(self):
        # Scores 50,40,30,20,10. Target is gene 4 (score 10, lowest).
        # Competitors with score >= 10: all 4 others. Rank = 1+4 = 5.
        scores = np.array([50.0, 40.0, 30.0, 20.0, 10.0])
        ranks = ranks_from_scores(scores, [4], known_mask(5, [4]))
        self.assertEqual(ranks.tolist(), [5.0])
        self.assertAlmostEqual(grade(scores, [4], known_mask(5, [4]))["mrr"], 0.2)
        # Target gene 0 (highest score): no competitor >= 50, rank 1.
        ranks = ranks_from_scores(scores, [0], known_mask(5, [0]))
        self.assertEqual(ranks.tolist(), [1.0])

    def test_distance_ranks_ascending_via_negation(self):
        # Distances 1,2,3,4,5; score = -distance, so nearest ranks first.
        scores = -np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertEqual(
            ranks_from_scores(scores, [0], known_mask(5, [0])).tolist(), [1.0])
        self.assertEqual(
            ranks_from_scores(scores, [4], known_mask(5, [4])).tolist(), [5.0])


class TestTies(unittest.TestCase):
    def test_pessimistic_ties(self):
        # Target gene 0 score 5. Competitors: 5, 5, 4, 6.
        # Competitors >= 5: three (5, 5, 6). Pessimistic rank = 1+3 = 4.
        scores = np.array([5.0, 5.0, 5.0, 4.0, 6.0])
        ranks = ranks_from_scores(scores, [0], known_mask(5, [0]),
                                  tie="pessimistic")
        self.assertEqual(ranks.tolist(), [4.0])
        m = grade(scores, [0], known_mask(5, [0]))
        self.assertAlmostEqual(m["mrr"], 0.25)
        self.assertEqual(m["hits10"], 1.0)

    def test_average_ties(self):
        # Same setup. Sorted descending: 6, then three 5s in positions
        # 2,3,4. Average position of a 5 is 3. Formula: 1 + greater(1)
        # + equal_competitors(2)/2 = 3.
        scores = np.array([5.0, 5.0, 5.0, 4.0, 6.0])
        ranks = ranks_from_scores(scores, [0], known_mask(5, [0]),
                                  tie="average")
        self.assertEqual(ranks.tolist(), [3.0])
        m = grade(scores, [0], known_mask(5, [0]), tie="average")
        self.assertAlmostEqual(m["mrr"], 1.0 / 3.0)

    def test_two_targets_both_tie_rules(self):
        # Targets A,B score 5,5 (known, removed as competitors).
        # Competitors: 5, 6, 4. Per target: pessimistic rank
        # 1 + #(>=5)=2 -> 3, MRR 1/3. Average rank 1 + 1 + 1/2 = 2.5,
        # MRR 0.4. The other target never counts as a competitor.
        scores = np.array([5.0, 5.0, 5.0, 6.0, 4.0])
        mask = known_mask(5, [0, 1])
        self.assertEqual(
            ranks_from_scores(scores, [0, 1], mask).tolist(), [3.0, 3.0])
        self.assertEqual(
            ranks_from_scores(scores, [0, 1], mask, tie="average").tolist(),
            [2.5, 2.5])
        self.assertAlmostEqual(grade(scores, [0, 1], mask)["mrr"], 1.0 / 3.0)
        self.assertAlmostEqual(
            grade(scores, [0, 1], mask, tie="average")["mrr"], 0.4)


class TestFilteredHits(unittest.TestCase):
    def test_known_positives_removed_before_hits(self):
        # Gene 0: target, score 5. Genes 1-5: non-target known positives,
        # score 100. Genes 6-14: 9 competitors scoring 14 down to 6.
        # Gene 15: competitor scoring 1.
        # Filtered rank = 1 + 9 = 10, so Hits@10 = 1. Unfiltered rank
        # would be 15 and Hits@10 would be 0. The target itself is
        # retained and graded (n_test = 1).
        scores = np.array([5.0] + [100.0] * 5
                          + [float(x) for x in range(14, 5, -1)] + [1.0])
        mask = known_mask(16, [0, 1, 2, 3, 4, 5])
        m = grade(scores, [0], mask)
        self.assertEqual(m["mean_rank"], 10.0)
        self.assertEqual(m["hits10"], 1.0)
        self.assertEqual(m["hits100"], 1.0)
        self.assertAlmostEqual(m["mrr"], 0.1)
        self.assertEqual(m["n_test"], 1)


class TestDonorExclusion(unittest.TestCase):
    STRIP = {
        "unit": "mondo:target",
        "cluster_mates_withheld": ["mondo:mate", "mondo:target"],
        "ancestors_stripped": [{"curie": "mondo:ancestor"}],
        "siblings_stripped": [{"curie": "mondo:sibling"}],
        "disclosed_band": [{"curie": "mondo:disclosed"}],
    }

    def test_eligible_donors_exclude_every_strip_list(self):
        sources = ["mondo:target", "mondo:mate", "mondo:ancestor",
                   "mondo:sibling", "mondo:good1", "mondo:good2",
                   "mondo:good1", "mondo:disclosed"]
        eligible, excl = eligible_donor_names(sources, self.STRIP)
        # Disclosed-band donor was not stripped, so it stays eligible.
        self.assertEqual(eligible,
                         ["mondo:disclosed", "mondo:good1", "mondo:good2"])
        for bad in ("mondo:target", "mondo:mate", "mondo:ancestor",
                    "mondo:sibling"):
            self.assertIn(bad, excl)
            self.assertNotIn(bad, eligible)

    def test_excluded_perfect_donor_cannot_be_selected(self):
        # Eligible donors: good1 = {0,1}, good2 = {2,3}. An excluded
        # donor equal to S = {0,1} is not in the pool at all, so the
        # top oc donor must be good1 (index 0), intersection 2, oc 1.
        donor_arrays = [np.array([0, 1]), np.array([2, 3])]
        dsize = np.array([2.0, 2.0])
        inv = [[0], [0], [1], [1]]
        cells, tops, inter, sims = oracle_cells(
            donor_arrays, dsize, inv, np.array([0, 1]),
            known_mask(4, [0, 1]), 4, ks=[1, "all"])
        self.assertEqual(int(tops["oc"][0]), 0)
        self.assertEqual(int(inter[0]), 2)
        self.assertAlmostEqual(float(sims["oc"][0]), 1.0)
        # oc:1 scores genes 0,1 at 1.0 and competitors 2,3 at 0.
        # Each target rank = 1 + 0 = 1, MRR = 1.
        self.assertAlmostEqual(cells["oc:1"]["mrr"], 1.0)

    def test_donor_order_tie_breaks(self):
        # sim all 0.5. Intersections 2,5,5: the two 5s come first;
        # between them smaller donor (size 4, index 2) before size 10
        # (index 1); index 0 last. Expected order [2, 1, 0].
        order = donor_order(np.array([0.5, 0.5, 0.5]),
                            np.array([2, 5, 5]),
                            np.array([10.0, 10.0, 4.0]))
        self.assertEqual(order.tolist(), [2, 1, 0])


class TestMatchedRandomOracleRepetition(unittest.TestCase):
    # Donors: D0={0,1,2,3}, D1={4,5,6,7}, D2={0,4,8,9}. 10 genes.
    DONORS = [np.array([0, 1, 2, 3]), np.array([4, 5, 6, 7]),
              np.array([0, 4, 8, 9])]
    DSIZE = np.array([4.0, 4.0, 4.0])
    INV = [[0, 2], [0], [0], [0], [1, 2], [1], [1], [1], [2], [2]]

    def test_selection_recomputed_per_random_set(self):
        # Random set A = {0,1}: oc(D0)=2/min(4,2)=1, oc(D2)=1/2=0.5,
        # oc(D1)=0. Top oc donor is D0. cos(D0)=2/sqrt(8)=0.7071,
        # cos(D2)=1/sqrt(8)=0.3536. Cell cos:3 scores: gene0
        # 0.7071+0.3536=1.0607, gene1 0.7071, competitors gene2,3
        # 0.7071, gene4,8,9 0.3536, rest 0. Target 0 rank 1 (no
        # competitor >= 1.0607); target 1 rank 1+2=3 (genes 2,3 tie).
        # MRR = (1 + 1/3)/2 = 2/3, the best value. Cell oc:3 ties it
        # (oc sims 1 and 0.5 give gene0 1.5, gene1 1.0, competitors
        # 2,3 at 1.0: ranks 1 and 3), so the tie rule picks oc:3:
        # smallest K among the maxima, oc before cos.
        cells_a, tops_a, _, _ = oracle_cells(
            self.DONORS, self.DSIZE, self.INV, np.array([0, 1]),
            known_mask(10, [0, 1]), 10, ks=[1, 3, "all"])
        self.assertEqual(int(tops_a["oc"][0]), 0)
        key_a, sel_a = select_oracle_cell(cells_a)
        self.assertEqual(key_a, "oc:3")
        self.assertAlmostEqual(sel_a["mrr"], 2.0 / 3.0)
        # oc:1 for set A: genes 0-3 score 1, competitors 2,3 tie at 1,
        # each target rank 3, MRR 1/3.
        self.assertAlmostEqual(cells_a["oc:1"]["mrr"], 1.0 / 3.0)

        # Random set B = {4,5}: by symmetry top oc donor is now D1,
        # proving donor selection is repeated, not reused from set A.
        cells_b, tops_b, _, _ = oracle_cells(
            self.DONORS, self.DSIZE, self.INV, np.array([4, 5]),
            known_mask(10, [4, 5]), 10, ks=[1, 3, "all"])
        self.assertEqual(int(tops_b["oc"][0]), 1)
        key_b, sel_b = select_oracle_cell(cells_b)
        self.assertEqual(key_b, "oc:3")
        self.assertAlmostEqual(sel_b["mrr"], 2.0 / 3.0)

    def test_sample_matched_exact_strata(self):
        need = collections.Counter({(7, 2): 2, (8, 3): 1})
        pool = {(7, 2): [10, 11, 12], (8, 3): [20, 21]}
        sample, n_exact = sample_matched(random.Random(7), need, pool)
        self.assertEqual(len(sample), 3)
        self.assertEqual(n_exact, 3)
        self.assertEqual(sum(1 for g in sample if g in (10, 11, 12)), 2)
        self.assertEqual(sum(1 for g in sample if g in (20, 21)), 1)
        self.assertEqual(len(set(sample)), 3)  # without replacement
        # Same seed reproduces the same sample.
        sample2, _ = sample_matched(random.Random(7), need, pool)
        self.assertEqual(sample, sample2)

    def test_sample_matched_fallback_nearest_band_same_distance(self):
        # Need 2 from (band 9, dist 2) but pool has only gene 1 there.
        # Fallback must take a band-8 dist-2 gene (2 or 3), not the
        # band-9 dist-3 gene 4. Exact matches = 1.
        need = collections.Counter({(9, 2): 2})
        pool = {(9, 2): [1], (8, 2): [2, 3], (9, 3): [4]}
        sample, n_exact = sample_matched(random.Random(3), need, pool)
        self.assertEqual(len(sample), 2)
        self.assertIn(1, sample)
        self.assertTrue(set(sample) <= {1, 2, 3})
        self.assertEqual(n_exact, 1)


class TestPositiveControlToys(unittest.TestCase):
    def test_planted_copy_recovers_exactly(self):
        # Donors D0={0,1,2}, D1={3,4,5,6}; gene 7 is a valid gene.
        # Planted S = copy of D0 = {0,1,2}; known = S + {7}.
        # oc(D0) = 3/min(3,3) = 1 (top), oc(D1) = 0. Cell oc:1 scores
        # S at 1.0, all competitors at 0, so every rank is 1, MRR 1.
        donors = [np.array([0, 1, 2]), np.array([3, 4, 5, 6])]
        dsize = np.array([3.0, 4.0])
        inv = [[0], [0], [0], [1], [1], [1], [1], []]
        cells, tops, _, _ = oracle_cells(
            donors, dsize, inv, np.array([0, 1, 2]),
            known_mask(8, [0, 1, 2, 7]), 8, ks=[1, "all"])
        self.assertEqual(int(tops["oc"][0]), 0)
        key, sel = select_oracle_cell(cells)
        self.assertEqual(key, "oc:1")  # MRR tie -> smallest K, oc first
        self.assertAlmostEqual(sel["mrr"], 1.0)
        self.assertAlmostEqual(sel["hits100"], 1.0)

    def test_visible_self_score_recovers_exactly(self):
        # Visible disease genes {3,4,5,6}, self-score indicator,
        # known = visible + valid {7}. Competitors score 0, ranks 1.
        scores = np.zeros(8)
        scores[[3, 4, 5, 6]] = 1.0
        m = grade(scores, [3, 4, 5, 6], known_mask(8, [3, 4, 5, 6, 7]))
        self.assertAlmostEqual(m["mrr"], 1.0)
        self.assertAlmostEqual(m["mean_rank"], 1.0)


class TestMatchingBinsAndSummary(unittest.TestCase):
    def test_degree_band_and_dist_group(self):
        # Half-log2 bands: 1->0, 2->2, 3->3 (2*log2(3)=3.17), 4->4,
        # 511->17 (2*log2(511)=17.99), 512->18, 5393->24 (capped).
        self.assertEqual([degree_band(d) for d in (1, 2, 3, 4, 511, 512, 5393)],
                         [0, 2, 3, 4, 17, 18, 24])
        self.assertEqual([dist_group(d) for d in (-1, 0, 2, 4, 7)],
                         [99, 0, 2, 4, 4])

    def test_summarize_random_hand_arithmetic(self):
        # True MRR 0.5; random MRRs 0.1, 0.5, 0.9.
        # Mean 0.5, sd 0.4, p95 (linear): position 0.95*2=1.9 in
        # sorted [0.1,0.5,0.9] -> 0.5 + 0.9*0.4 = 0.86.
        # Mid-rank percentile: (1 below + 0.5*1 equal)/3 = 50.
        # Exceedance p: (1 + 2 at-or-above)/(3+1) = 0.75.
        true_m = {"mrr": 0.5, "hits10": 0.0, "hits100": 1.0}
        rand = [{"mrr": v, "hits10": 0.0, "hits100": 1.0}
                for v in (0.1, 0.5, 0.9)]
        s = summarize_random(true_m, rand)["mrr"]
        self.assertAlmostEqual(s["random_mean"], 0.5)
        self.assertAlmostEqual(s["random_sd"], 0.4)
        self.assertAlmostEqual(s["random_p95"], 0.86)
        self.assertAlmostEqual(s["true_percentile_midrank"], 50.0)
        self.assertAlmostEqual(s["exceedance_p"], 0.75)


if __name__ == "__main__":
    unittest.main()
