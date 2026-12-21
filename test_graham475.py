#!/usr/bin/env python3
"""Small-prime tests: reference solver vs brute force vs Burnside counts.
Run: python3 -m unittest test_graham475 -v   (in this directory)"""
import itertools
import random
import unittest

from graham475 import (
    burnside_orbits, canonical_representatives, complete_dfs_ordering,
    elements, greedy_ordering, is_canonical, mask_of, sweep_layer,
    verify_ordering,
)


def brute_force_has_ordering(A, p):
    return any(verify_ordering(A, perm, p) for perm in itertools.permutations(A))


class TestBurnside(unittest.TestCase):
    def test_known_values(self):
        # p=37 total over t>=2 reported by farev note (2026-08-30): 1,908,881,898
        self.assertEqual(sum(burnside_orbits(37, t) for t in range(2, 37)),
                         1_908_881_898)
        # p=41, t>=28 reported: 227,999,052 ; t=27 (our target): 300,830,572
        self.assertEqual(sum(burnside_orbits(41, t) for t in range(28, 41)),
                         227_999_052)
        self.assertEqual(burnside_orbits(41, 27), 300_830_572)
        # symmetry t <-> p-1-t (complement bijection on orbits)
        for t in range(1, 41):
            self.assertEqual(burnside_orbits(41, t), burnside_orbits(41, 40 - t))


class TestCanonical(unittest.TestCase):
    def test_counts_match_burnside_small_p(self):
        for p in (5, 7, 11, 13):
            for t in range(1, p):
                reps = list(canonical_representatives(p, t))
                self.assertEqual(len(reps), burnside_orbits(p, t), (p, t))
                self.assertTrue(all(is_canonical(m, p) for m in reps))

    def test_every_subset_in_exactly_one_orbit(self):
        p, t = 11, 5
        reps = set(canonical_representatives(p, t))
        for A in itertools.combinations(range(1, p), t):
            # exactly one canonical rep per orbit (several c may hit it when
            # A has nontrivial dilation stabilizer, e.g. quadratic residues)
            hits = {mask_of([c * a % p for a in A]) for c in range(1, p)} & reps
            self.assertEqual(len(hits), 1, A)


class TestOrdering(unittest.TestCase):
    def test_verify_rejects_bad(self):
        self.assertTrue(verify_ordering([1, 2], [1, 2], 3))    # sums 1,0 distinct
        self.assertTrue(verify_ordering([1, 2], [1, 2], 5))
        self.assertTrue(verify_ordering([1, 4], [1, 4], 5))    # sums 1,0 distinct
        self.assertFalse(verify_ordering([1, 2, 3], [1, 2, 3], 5))  # sums 1,3,1 collision
        self.assertFalse(verify_ordering([1, 2], [1, 1], 5))   # not a permutation

    def test_greedy_and_dfs_agree_with_brute_force(self):
        rng = random.Random(7)
        for p in (5, 7, 11):
            for t in range(1, p):
                for A in itertools.combinations(range(1, p), t):
                    expected = brute_force_has_ordering(A, p)
                    w, _ = complete_dfs_ordering(A, p)
                    self.assertEqual(w is not None, expected, (p, A))
                    if w is not None:
                        self.assertTrue(verify_ordering(A, w, p))
                    g = greedy_ordering(A, p, rng, restarts=500)
                    if g is not None:
                        self.assertTrue(verify_ordering(A, g, p))

    def test_sweep_small_layers_no_failures(self):
        for p, t in [(13, 6), (13, 12), (17, 8), (17, 13)]:
            receipt = sweep_layer(p, t)
            self.assertEqual(receipt.failures, [], (p, t))
            self.assertEqual(receipt.orbits_found, burnside_orbits(p, t))
            for mask, ordering in receipt.samples:
                self.assertTrue(verify_ordering(elements(mask, p), ordering, p))


if __name__ == "__main__":
    unittest.main()
