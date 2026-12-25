import random
import unittest
from fractions import Fraction

from tradeprophet.core import (
    class_zero_dist,
    compare_per_step,
    complete_bipartite,
    covering_distribution_check,
    covering_number,
    cyclic_classes,
    cyclic_cover,
    cycle_edges,
    dist_from_weights,
    exchangeable_totals,
    first_interval_fixed,
    is_downward_closed,
    k_subsets,
    knapsack_family,
    matchings,
    partition_family,
    path_edges,
    prophet_per_step,
    ratios_iid,
    star,
    star_cover,
    three_point_dist,
)


class TestFamiliesAndCovering(unittest.TestCase):
    def test_downward_closed(self):
        self.assertTrue(is_downward_closed(matchings(complete_bipartite(3)), 9))
        self.assertTrue(is_downward_closed(k_subsets(5, 2), 5))
        self.assertTrue(is_downward_closed(knapsack_family([1, 2, 3], 3), 3))

    def test_covering_numbers(self):
        self.assertEqual(covering_number(k_subsets(1, 1), 1), 1)
        self.assertEqual(covering_number(k_subsets(5, 2), 5), Fraction(5, 2))
        self.assertEqual(covering_number(matchings(star(4)), 4), 4)
        self.assertEqual(covering_number(matchings(complete_bipartite(2)), 4), 2)
        self.assertEqual(covering_number(matchings(complete_bipartite(3)), 9), 3)
        self.assertEqual(covering_number(matchings(path_edges(5)), 4), 2)
        # odd cycle: each edge covered at most 2/5, so D = 5/2 > Delta = 2
        self.assertEqual(covering_number(matchings(cycle_edges(5)), 5), Fraction(5, 2))
        self.assertEqual(covering_number(matchings(cycle_edges(6)), 6), 2)
        self.assertEqual(
            covering_number(partition_family([[0, 1], [2, 3, 4]], [1, 1]), 5), 3
        )
        self.assertEqual(covering_number(knapsack_family([1, 2, 3], 3), 3), 2)

    def test_cover_certificates(self):
        self.assertEqual(
            covering_distribution_check(matchings(star(3)), star_cover(3), 3),
            Fraction(1, 3),
        )
        self.assertEqual(
            covering_distribution_check(
                matchings(complete_bipartite(3)), cyclic_cover(3), 9
            ),
            Fraction(1, 3),
        )


class TestSharpFamilies(unittest.TestCase):
    def test_three_point_single_item(self):
        fam = k_subsets(1, 1)
        for eps in (Fraction(1, 4), Fraction(1, 10), Fraction(1, 100)):
            r = ratios_iid(fam, three_point_dist(eps), 1)
            # one-sample tie ratio is exactly 1/2; known-law tends to 1/2
            self.assertEqual(r["os_tie_ratio"], Fraction(1, 2))
            self.assertGreater(r["known_law_ratio"], Fraction(1, 2))
        r = ratios_iid(fam, three_point_dist(Fraction(1, 1000)), 1)
        self.assertLess(r["known_law_ratio"], Fraction(51, 100))

    def test_class_zero_star_limits(self):
        for d in (2, 3, 4):
            fam = matchings(star(d))
            classes = [(i,) for i in range(d)]
            bound = Fraction(1, 1 + d)
            prev_tie = None
            for q in (Fraction(1, 2), Fraction(9, 10), Fraction(99, 100)):
                r = ratios_iid(fam, class_zero_dist(classes, q, d), d, star_cover(d))
                # deterministic dip collapses like (1-q)/d
                self.assertEqual(r["os_det_ratio"], (1 - q) / d)
                # cover-dip is exactly 1/(2d) on this family
                self.assertEqual(r["coverdip_ratio"], Fraction(1, 2 * d))
                # tie-randomised one-sample stays above the bound, decreasing to it
                self.assertGreater(r["os_tie_ratio"], bound)
                if prev_tie is not None:
                    self.assertLess(r["os_tie_ratio"], prev_tie)
                prev_tie = r["os_tie_ratio"]
                # known-law tends to 1/d, strictly above the bound
                self.assertGreater(r["known_law_ratio"], Fraction(1, d))

    def test_class_zero_complete_bipartite(self):
        for d in (2, 3):
            fam = matchings(complete_bipartite(d))
            m = d * d
            r = ratios_iid(
                fam,
                class_zero_dist(cyclic_classes(d), Fraction(99, 100), m),
                m,
                cyclic_cover(d),
            )
            # uniform tie-break over ALL maximisers falls below the bound
            # for K_d,d; uniform over maximal maximisers stays above it
            self.assertLess(r["os_tie_ratio"], Fraction(1, 1 + d))
            self.assertGreater(r["os_maximal_ratio"], Fraction(1, d) - Fraction(1, 50))
            self.assertLess(r["os_det_ratio"], Fraction(1, 50))


class TestCensus(unittest.TestCase):
    def test_random_distributions_respect_bound(self):
        rng = random.Random(20261226)
        for fam, m, cover, d, trials in (
            (matchings(star(3)), 3, star_cover(3), 3, 150),
            (matchings(complete_bipartite(2)), 4, cyclic_cover(2), 2, 150),
        ):
            bound = Fraction(1, 1 + d)
            for _ in range(trials):
                k = rng.randint(2, 6)
                vecs = [tuple(rng.randint(0, 3) for _ in range(m)) for _ in range(k)]
                dist = dist_from_weights(vecs, [rng.randint(1, 6) for _ in range(k)])
                r = ratios_iid(fam, dist, m, cover)
                if not r["prophet"]:
                    continue
                self.assertGreaterEqual(r["known_law_ratio"], bound)
                self.assertGreaterEqual(r["os_mix_ratio"], bound)
                self.assertGreaterEqual(r["coverdip_ratio"], Fraction(1, 2 * d))

    def test_coverdip_identity(self):
        rng = random.Random(5)
        fam, m, cover, d = matchings(star(3)), 3, star_cover(3), 3
        for _ in range(40):
            k = rng.randint(2, 5)
            vecs = [tuple(rng.randint(0, 3) for _ in range(m)) for _ in range(k)]
            dist = dist_from_weights(vecs, [rng.randint(1, 5) for _ in range(k)])
            profit = compare_per_step(fam, dist, m, "coverdip", cover)
            coord = sum(
                (
                    p * q * max(w[i] - v[i], 0)
                    for v, p in dist
                    for w, q in dist
                    for i in range(m)
                ),
                Fraction(0),
            )
            self.assertEqual(profit, coord / (2 * d))

    def test_ablations_lose(self):
        # momentum / current-best / previous-best never beat the prophet bound
        # on the class+zero family and are typically negative
        fam, m = matchings(star(3)), 3
        dist = class_zero_dist([(i,) for i in range(3)], Fraction(1, 2), 3)
        r = ratios_iid(fam, dist, m, star_cover(3))
        self.assertLess(r["momentum_ratio"], 0)
        self.assertLess(r["curbest_ratio"], 0)
        self.assertLessEqual(r["prevbest_ratio"], 0)


class TestExchangeable(unittest.TestCase):
    def test_single_item_exact_ratio(self):
        fam = k_subsets(1, 1)
        for vecs in (
            [(0,), (1,), (3,)],
            [(0,), (2,), (2,), (5,)],
            [(1,), (4,), (4,), (9,), (0,)],
        ):
            n = len(vecs)
            tot, pr = exchangeable_totals(fam, vecs, 1, "tie")
            self.assertEqual(tot / pr, Fraction(n - 2, 2 * (n - 1)))

    def test_first_interval_zero(self):
        fam = matchings(star(3))
        vecs = [(0, 1, 2), (3, 0, 1), (1, 1, 0), (2, 2, 2)]
        for x in (0, 1, 2, 4):
            self.assertEqual(first_interval_fixed(fam, vecs, 3, x), 0)

    def test_finite_exchangeable_can_break_bound(self):
        # a concrete multiset where successive comparison with uniform
        # tie-breaking falls below (n-2)/((n-1)(1+D)) in the lab model:
        # finite exchangeability is weaker than i.i.d./extendable prices
        fam, m, d, n = matchings(star(3)), 3, 3, 4
        vecs = [(2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 0, 0)]
        tot, pr = exchangeable_totals(fam, vecs, m, "tie")
        self.assertLess(tot / pr, Fraction(n - 2, (n - 1) * (1 + d)))


if __name__ == "__main__":
    unittest.main()


class TestMoreIdentities(unittest.TestCase):
    def test_k_subset_covering_formula(self):
        for m, k in ((4, 1), (5, 2), (4, 4)):
            self.assertEqual(
                covering_number(k_subsets(m, k), m), Fraction(m, k)
            )

    def test_prophet_separable_on_path(self):
        fam, m = matchings(complete_bipartite(2)), 4
        path = [(0, 2, 1, 0), (3, 0, 0, 1), (1, 1, 4, 2), (0, 0, 0, 0)]
        from tradeprophet.core import best_value

        separable = sum(
            best_value(fam, [path[t + 1][i] - path[t][i] for i in range(m)])
            for t in range(len(path) - 1)
        )
        # brute force over all portfolio sequences
        best = None
        for x0 in fam:
            for x1 in fam:
                for x2 in fam:
                    val = sum(
                        sum(
                            path[t + 1][i] - path[t][i]
                            for i in range(m)
                            if x >> i & 1
                        )
                        for t, x in enumerate((x0, x1, x2))
                    )
                    best = val if best is None or val > best else best
        self.assertEqual(separable, best)

    def test_known_law_is_per_step_optimal(self):
        # no strategy that is a function of the current price alone beats KL
        fam, m = matchings(star(3)), 3
        dist = class_zero_dist([(i,) for i in range(3)], Fraction(1, 3), 3)
        r = ratios_iid(fam, dist, m, star_cover(3))
        self.assertGreaterEqual(r["known_law_ratio"], r["os_maximal_ratio"])
        self.assertGreaterEqual(r["known_law_ratio"], r["coverdip_ratio"])

    def test_maximal_tie_star_exact(self):
        for d in (2, 3, 4):
            fam = matchings(star(d))
            for q in (Fraction(1, 2), Fraction(9, 10)):
                r = ratios_iid(
                    fam,
                    class_zero_dist([(i,) for i in range(d)], q, d),
                    d,
                    star_cover(d),
                )
                self.assertEqual(r["os_maximal_ratio"], Fraction(1, d))

    def test_deterministic_floor_formula_below_randomised(self):
        for d in (1, 2, 3):
            for n in range(3, 30):
                det = Fraction((n - 2) // (d + 1), n - 1)
                rand = Fraction(n - 2, (n - 1) * (1 + d))
                self.assertLessEqual(det, rand)

    def test_empty_portfolio_zero(self):
        fam, m = matchings(star(3)), 3
        dist = class_zero_dist([(i,) for i in range(3)], Fraction(1, 2), 3)
        from tradeprophet.core import fixed_portfolio_per_step

        self.assertEqual(fixed_portfolio_per_step(fam, dist, m, "empty"), 0)
