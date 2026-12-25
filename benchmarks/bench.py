"""Benchmark tables for tradeprophet-lab (exact Fractions throughout).

Run:  python3 -m benchmarks.bench
"""
import random
from fractions import Fraction
from itertools import combinations

from tradeprophet.core import (
    class_zero_dist,
    compare_per_step,
    complete_bipartite,
    covering_number,
    cyclic_classes,
    cyclic_cover,
    cycle_edges,
    dist_from_weights,
    exchangeable_totals,
    first_interval_fixed,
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


def fmt(fr):
    return f"{fr} ({float(fr):.4f})" if isinstance(fr, Fraction) else str(fr)


def random_dist(rng, m, kmax=6, vmax=3):
    k = rng.randint(2, kmax)
    vecs = [tuple(rng.randint(0, vmax) for _ in range(m)) for _ in range(k)]
    weights = [rng.randint(1, 6) for _ in range(k)]
    return dist_from_weights(vecs, weights)


def table1():
    print("== 1. Fractional covering number D (exact dual LP) ==")
    rows = [
        ("single item", k_subsets(1, 1), 1),
        ("2-subsets of 5", k_subsets(5, 2), 5),
        ("1-subsets of 4 (star K1,4 matchings)", matchings(star(4)), 4),
        ("matchings K2,2", matchings(complete_bipartite(2)), 4),
        ("matchings K3,3", matchings(complete_bipartite(3)), 9),
        ("matchings path P5 (4 edges)", matchings(path_edges(5)), 4),
        ("matchings cycle C5", matchings(cycle_edges(5)), 5),
        ("matchings cycle C6", matchings(cycle_edges(6)), 6),
        ("partition caps (1,1) blocks 2+3", partition_family([[0, 1], [2, 3, 4]], [1, 1]), 5),
        ("knapsack weights 1,2,3 cap 3", knapsack_family([1, 2, 3], 3), 3),
    ]
    for name, fam, m in rows:
        d = covering_number(fam, m)
        print(f"  {name:42s} |F|={len(fam):4d}  D={fmt(d)}  1/(1+D)={fmt(1/(1+d))}")


def table2():
    print("== 2. I.i.d. census: known-law and one-sample ratios vs 1/(1+D) ==")
    rng = random.Random(20261226)
    for name, fam, m, cover, d in [
        ("star3 (D=3)", matchings(star(3)), 3, star_cover(3), 3),
        ("K2,2 (D=2)", matchings(complete_bipartite(2)), 4, cyclic_cover(2), 2),
        ("K3,3 (D=3)", matchings(complete_bipartite(3)), 9, cyclic_cover(3), 3),
    ]:
        bound = Fraction(1, 1 + d)
        mins = {}
        viol = {"known_law": 0, "os_tie": 0, "os_maximal": 0, "os_mix": 0}
        trials = 300 if m <= 4 else 120
        for _ in range(trials):
            dist = random_dist(rng, m)
            r = ratios_iid(fam, dist, m, cover)
            if not r["prophet"]:
                continue
            for key in ("known_law", "os_tie", "os_maximal", "os_mix", "os_det", "coverdip"):
                ratio = r[key + "_ratio"]
                if key not in mins or ratio < mins[key]:
                    mins[key] = ratio
                if key in viol and ratio < bound:
                    viol[key] += 1
        print(f"  {name}: bound={fmt(bound)} trials={trials}")
        for key in ("known_law", "os_tie", "os_maximal", "os_mix", "os_det", "coverdip"):
            print(f"    min {key:10s} ratio = {fmt(mins[key])}")
        print(f"    violations of bound: KL={viol['known_law']} OS-tie={viol['os_tie']} OS-maximal={viol['os_maximal']} OS-mix={viol['os_mix']}")


def table3():
    print("== 3. Class+zero sharp family, star K1,d (q = P(price = 0)) ==")
    for d in (2, 3, 4):
        fam = matchings(star(d))
        classes = [(i,) for i in range(d)]
        for q in (Fraction(1, 2), Fraction(3, 4), Fraction(9, 10), Fraction(99, 100)):
            r = ratios_iid(fam, class_zero_dist(classes, q, d), d, star_cover(d))
            print(
                f"  d={d} q={q}: KL={fmt(r['known_law_ratio'])} "
                f"OS-tie={fmt(r['os_tie_ratio'])} OS-max={fmt(r['os_maximal_ratio'])} OS-det={fmt(r['os_det_ratio'])} "
                f"coverdip={fmt(r['coverdip_ratio'])} bound={Fraction(1,1+d)}"
            )


def table4():
    print("== 4. Sharp families: three-point single item; class+zero K_d,d ==")
    fam = k_subsets(1, 1)
    for eps in (Fraction(1, 4), Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)):
        r = ratios_iid(fam, three_point_dist(eps), 1)
        print(
            f"  single eps={eps}: KL={fmt(r['known_law_ratio'])} "
            f"OS-tie={fmt(r['os_tie_ratio'])} (bound 1/2)"
        )
    for d in (2, 3):
        fam = matchings(complete_bipartite(d))
        m = d * d
        for q in (Fraction(1, 2), Fraction(9, 10), Fraction(99, 100)):
            r = ratios_iid(
                fam, class_zero_dist(cyclic_classes(d), q, m), m, cyclic_cover(d)
            )
            print(
                f"  K{d},{d} q={q}: KL={fmt(r['known_law_ratio'])} "
                f"OS-tie={fmt(r['os_tie_ratio'])} OS-max={fmt(r['os_maximal_ratio'])} OS-det={fmt(r['os_det_ratio'])} "
                f"bound={Fraction(1,1+d)}"
            )


def table5():
    print("== 5. Exchangeable finite permutations: successive comparison ==")
    rng = random.Random(7)
    for name, fam, m, d in [
        ("star3 (D=3)", matchings(star(3)), 3, 3),
        ("K2,2 (D=2)", matchings(complete_bipartite(2)), 4, 2),
        ("path P5 (D=2)", matchings(path_edges(5)), 4, 2),
    ]:
        for n in (4, 5):
            bound = Fraction(n - 2, (n - 1) * (1 + d))
            worst = {}
            below = {"tie": 0, "maximal": 0, "mix": 0, "det": 0}
            trials = 150
            for _ in range(trials):
                vecs = [tuple(rng.randint(0, 2) for _ in range(m)) for _ in range(n)]
                for mode in ("tie", "maximal", "mix", "det"):
                    tot, pr = exchangeable_totals(fam, vecs, m, mode)
                    if not pr:
                        continue
                    ratio = tot / pr
                    if mode not in worst or ratio < worst[mode]:
                        worst[mode] = ratio
                    if ratio < bound:
                        below[mode] += 1
            print(
                f"  {name} n={n}: bound={fmt(bound)} worst tie={fmt(worst['tie'])} "
                f"maximal={fmt(worst['maximal'])} det={fmt(worst['det'])} "
                f"below-bound tie={below['tie']} maximal={below['maximal']} mix={below['mix']} "
                f"det={below['det']} /{trials}"
            )


def table6():
    print("== 6. Single item, exchangeable: exact ratio (n-2)/(2(n-1)) ==")
    fam = k_subsets(1, 1)
    for vecs in (
        [(0,), (1,), (3,)],
        [(0,), (2,), (2,), (5,)],
        [(1,), (4,), (4,), (9,), (0,)],
        [(0,), (0,), (7,), (7,), (7,), (2,)],
    ):
        n = len(vecs)
        tot, pr = exchangeable_totals(fam, vecs, 1, "tie")
        print(
            f"  prices={[v[0] for v in vecs]} n={n}: SC={fmt(tot)} prophet={fmt(pr)} "
            f"ratio={fmt(tot/pr)} formula={Fraction(n-2,2*(n-1))}"
        )


def table7():
    print("== 7. First interval and n-scaling of the abstract's ratios ==")
    fam = matchings(star(3))
    vecs = [(0, 1, 2), (3, 0, 1), (1, 1, 0), (2, 2, 2)]
    for x in (0, 1, 2, 4):
        print(f"  fixed first portfolio mask={x}: E[first profit]={first_interval_fixed(fam, vecs, 3, x)}")
    for d in (1, 2, 3):
        row = []
        for n in (3, 4, 5, 8, 13):
            rand_ratio = Fraction(n - 2, (n - 1) * (1 + d))
            det_ratio = Fraction((n - 2) // (d + 1), n - 1)
            row.append(f"n={n}: rand={rand_ratio} det-match={det_ratio}")
        print(f"  D={d}: " + " | ".join(row))


def table8():
    print("== 8. Ablations on random i.i.d. distributions (star3, K2,2) ==")
    rng = random.Random(99)
    for name, fam, m, cover in [
        ("star3", matchings(star(3)), 3, star_cover(3)),
        ("K2,2", matchings(complete_bipartite(2)), 4, cyclic_cover(2)),
    ]:
        keys = ("known_law", "os_tie", "os_maximal", "os_mix", "os_det", "coverdip", "momentum", "curbest", "prevbest")
        sums = {k: Fraction(0) for k in keys}
        mins = {}
        trials = 200
        for _ in range(trials):
            dist = random_dist(rng, m)
            r = ratios_iid(fam, dist, m, cover)
            if not r["prophet"]:
                continue
            for k in keys:
                sums[k] += r[k + "_ratio"]
                if k not in mins or r[k + "_ratio"] < mins[k]:
                    mins[k] = r[k + "_ratio"]
        print(f"  {name} ({trials} distributions): mean / min ratio")
        for k in keys:
            print(f"    {k:10s} mean={float(sums[k]/trials):.4f} min={fmt(mins[k])}")


def table9():
    print("== 9. Cover-dip identity: profit = (1/(2D)) * sum_i E[(c_i-b_i)+] ==")
    rng = random.Random(1234)
    for name, fam, m, cover, d in [
        ("star3", matchings(star(3)), 3, star_cover(3), 3),
        ("K2,2", matchings(complete_bipartite(2)), 4, cyclic_cover(2), 2),
        ("K3,3", matchings(complete_bipartite(3)), 9, cyclic_cover(3), 3),
    ]:
        worst_gap = Fraction(0)
        min_ratio = None
        for _ in range(60):
            dist = random_dist(rng, m)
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
            gap = abs(profit - coord / (2 * d))
            worst_gap = max(worst_gap, gap)
            pr = prophet_per_step(fam, dist, m)
            if pr:
                ratio = profit / pr
                if min_ratio is None or ratio < min_ratio:
                    min_ratio = ratio
        print(
            f"  {name}: max |profit - coord/(2D)| = {worst_gap}, "
            f"min ratio = {fmt(min_ratio)} (guarantee 1/(2D)={Fraction(1,2*d)})"
        )


def table10():
    print("== 10. Value of one sample / previous price as n grows (star3, q=9/10) ==")
    d = 3
    fam = matchings(star(d))
    dist = class_zero_dist([(i,) for i in range(d)], Fraction(9, 10), d)
    r = ratios_iid(fam, dist, d, star_cover(d))
    print(f"  per-step ratios: KL={fmt(r['known_law_ratio'])} OS-max={fmt(r['os_maximal_ratio'])}")
    for n in (3, 4, 5, 8, 13, 21):
        # successive comparison trades n-2 of n-1 intervals; one sample trades all
        sc_total = Fraction(n - 2, n - 1) * r["os_maximal_ratio"]
        print(
            f"  n={n:2d}: SC total ratio={fmt(sc_total)}  "
            f"one-sample total ratio={fmt(r['os_maximal_ratio'])}  "
            f"known-law total ratio={fmt(r['known_law_ratio'])}  "
            f"abstract bound={Fraction(n-2,(n-1)*(1+d))}"
        )


if __name__ == "__main__":
    for fn in (table1, table2, table3, table4, table5,
               table6, table7, table8, table9, table10):
        fn()
