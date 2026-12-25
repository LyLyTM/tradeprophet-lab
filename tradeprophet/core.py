"""Exact small-scale laboratory for trading prophets under downward-closed
constraints, self-formalised from the abstract of Schaller (arXiv:2612.39816).

Model (lab convention; the paper's exact definitions need the full text):
  * m items, a downward-closed family F of feasible portfolios (bitmasks).
  * n dates with price vectors p_1..p_n (nonnegative, exact rationals).
  * After seeing p_t the trader holds a feasible portfolio x_t; profit is
        sum_{t=1}^{n-1} <x_t, p_{t+1} - p_t>.
  * The prophet knows the whole path; since the profit separates per step,
    prophet profit is sum_t max_{x in F} <x, p_{t+1} - p_t> (>= 0, empty set).
  * Fractional covering number D: smallest D so that some distribution over F
    covers every item with probability >= 1/D.  By LP duality
        1/D = min_{w >= 0, sum w = 1} max_{x in F} <w, x>,
    computed exactly by vertex enumeration over the rationals.

Strategies evaluated exactly (expected profit as Fractions):
  * known-law (KL): x_t = argmax_x <x, mu - p_t>, mu = E[p] (per-step optimal
    under a known i.i.d. law).
  * one-sample / successive comparison (OS/SC): compare the current price b
    with one extra i.i.d. sample (or the previous price) a and hold a
    maximiser of <x, a - b>; variants: deterministic tie-break, uniform
    tie-break among all maximisers (including the empty portfolio).
  * cover-dip: draw a random covering portfolio S, hold {i in S: a_i > b_i}
    (ties held with probability 1/2).
  * ablations: momentum argmax <x, b - a>, current-best argmax <x, b>,
    previous-best argmax <x, a>, empty portfolio.
"""
from fractions import Fraction
from itertools import combinations, permutations

F0 = Fraction(0)


# ---------------------------------------------------------------- families
def all_subsets(m):
    return list(range(1 << m))


def k_subsets(m, k):
    return [mask for mask in range(1 << m) if bin(mask).count("1") <= k]


def matchings(edges):
    """All matchings of a graph given by its edge list, as edge-bitmasks."""
    out = []
    for mask in range(1 << len(edges)):
        used = set()
        ok = True
        for i, (u, v) in enumerate(edges):
            if mask >> i & 1:
                if u in used or v in used:
                    ok = False
                    break
                used.add(u)
                used.add(v)
        if ok:
            out.append(mask)
    return out


def star(d):
    return [(0, i + 1) for i in range(d)]


def complete_bipartite(d):
    return [(i, d + j) for i in range(d) for j in range(d)]


def path_edges(n):
    return [(i, i + 1) for i in range(n - 1)]


def cycle_edges(n):
    return [(i, (i + 1) % n) for i in range(n)]


def partition_family(blocks, caps):
    """At most caps[b] items from each block (blocks partition range(m))."""
    m = sum(len(b) for b in blocks)
    out = []
    for mask in range(1 << m):
        if all(
            sum(1 for i in block if mask >> i & 1) <= cap
            for block, cap in zip(blocks, caps)
        ):
            out.append(mask)
    return out


def knapsack_family(weights, capacity):
    m = len(weights)
    return [
        mask
        for mask in range(1 << m)
        if sum(weights[i] for i in range(m) if mask >> i & 1) <= capacity
    ]


def is_downward_closed(family, m):
    s = set(family)
    for mask in family:
        for i in range(m):
            if mask >> i & 1 and (mask & ~(1 << i)) not in s:
                return False
    return 0 in s


# ------------------------------------------------------------------- basics
def dot(mask, w):
    return sum((w[i] for i in range(len(w)) if mask >> i & 1), F0)


def best_value(family, w):
    return max(dot(mask, w) for mask in family)


def argmaxima(family, w):
    vals = [(dot(mask, w), mask) for mask in family]
    mx = max(v for v, _ in vals)
    return [mask for v, mask in vals if v == mx]


def mean_vector(dist, m):
    return [sum((p * v[i] for v, p in dist), F0) for i in range(m)]


# ------------------------------------------------- fractional covering number
def _solve_linear(rows, rhs):
    """Exact Gaussian elimination; returns solution list or None if singular."""
    n = len(rhs)
    aug = [list(rows[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [x - f * y for x, y in zip(aug[r], aug[col])]
    return [aug[i][n] for i in range(n)]


def covering_number(family, m):
    """Exact D via the dual LP  min t  s.t.  <w,x> <= t for all x in F,
    w >= 0, sum w = 1;  D = 1/t*.  Vertex enumeration over active sets."""
    # variables (w_0..w_{m-1}, t); equality sum w = 1 always active.
    # inequality constraints as (coeffs, rhs) meaning coeffs . vars <= rhs
    ineqs = []
    # only maximal portfolios matter: w >= 0 makes <w,.> monotone, so a
    # non-maximal mask's constraint is dominated by a maximal superset
    maximal = [
        mask
        for mask in family
        if mask and not any(mask != other and mask & other == mask for other in family)
    ]
    for mask in maximal:
        coeffs = [Fraction(1) if mask >> i & 1 else F0 for i in range(m)] + [Fraction(-1)]
        ineqs.append((coeffs, F0))
    for i in range(m):  # -w_i <= 0
        coeffs = [F0] * (m + 1)
        coeffs[i] = Fraction(-1)
        ineqs.append((coeffs, F0))
    best_t = None
    # a vertex: equality + m active inequalities (m+1 variables)
    for active in combinations(range(len(ineqs)), m):
        rows = [[Fraction(1)] * m + [F0]]
        rhs = [Fraction(1)]
        for idx in active:
            rows.append(ineqs[idx][0])
            rhs.append(ineqs[idx][1])
        sol = _solve_linear(rows, rhs)
        if sol is None:
            continue
        if all(
            sum((c * x for c, x in zip(coeffs, sol)), F0) <= r for coeffs, r in ineqs
        ):
            t = sol[m]
            if best_t is None or t < best_t:
                best_t = t
    if best_t is None or best_t <= 0:
        raise ValueError("covering LP has no positive optimum")
    return Fraction(1, 1) / best_t


def covering_distribution_check(family, dist, m):
    """Smallest item-coverage probability of a distribution over F."""
    return min(
        sum((p for mask, p in dist.items() if mask >> i & 1), F0) for i in range(m)
    )


# ------------------------------------------------------------- distributions
def dist_from_weights(vecs, weights):
    s = sum(weights)
    return [(tuple(v), Fraction(w, s)) for v, w in zip(vecs, weights)]


def prophet_per_step(family, dist, m):
    return sum(
        (p * q * best_value(family, [w[i] - v[i] for i in range(m)])
         for v, p in dist for w, q in dist),
        F0,
    )


def known_law_per_step(family, dist, m):
    mu = mean_vector(dist, m)
    return sum(
        (p * best_value(family, [mu[i] - v[i] for i in range(m)]) for v, p in dist),
        F0,
    )


def portfolio_distribution(family, w, mode, cover=None):
    """Distribution over portfolios held when the comparison weight is w
    (w = a - b for dip/OS/SC; sign flips give the ablations)."""
    if mode == "det":
        return {argmaxima(family, w)[0]: Fraction(1)}
    if mode == "tie":
        arg = argmaxima(family, w)
        return {mask: Fraction(1, len(arg)) for mask in arg}
    if mode == "maximal":
        # uniform among maximisers that are maximal in F (not a strict
        # subset of another maximiser); the empty portfolio only survives
        # when it is the unique maximiser
        arg = argmaxima(family, w)
        maximal = [
            x for x in arg if not any(x != y and x & y == x for y in arg)
        ]
        return {mask: Fraction(1, len(maximal)) for mask in maximal}
    if mode == "mix":
        # coin flip between uniform-over-maximisers and
        # uniform-over-maximal-maximisers
        arg = argmaxima(family, w)
        maximal = [
            x for x in arg if not any(x != y and x & y == x for y in arg)
        ]
        out = {}
        for x in arg:
            out[x] = out.get(x, F0) + Fraction(1, 2 * len(arg))
        for x in maximal:
            out[x] = out.get(x, F0) + Fraction(1, 2 * len(maximal))
        return out
    if mode == "coverdip":
        out = {}
        for s_mask, p in cover.items():
            ties = [i for i in range(len(w)) if s_mask >> i & 1 and w[i] == 0]
            base = sum(
                1 << i for i in range(len(w)) if s_mask >> i & 1 and w[i] > 0
            )
            for sub in range(1 << len(ties)):
                x = base + sum(1 << ties[j] for j in range(len(ties)) if sub >> j & 1)
                out[x] = out.get(x, F0) + p / Fraction(2 ** len(ties))
        return out
    raise ValueError(mode)


def compare_per_step(family, dist, m, mode="tie", cover=None, sign=1):
    """Expected per-step profit of the comparison strategy under i.i.d.
    prices: sample/previous a and current b i.i.d. from dist, hold a
    (possibly randomised) maximiser of <x, sign*(a-b)>, earn <x, mu-b>."""
    mu = mean_vector(dist, m)
    total = F0
    for a, pa in dist:
        for b, pb in dist:
            w = [sign * (a[i] - b[i]) for i in range(m)]
            xd = portfolio_distribution(family, w, mode, cover)
            gain = [mu[i] - b[i] for i in range(m)]
            total += pa * pb * sum(
                (px * dot(x, gain) for x, px in xd.items()), F0
            )
    return total


def fixed_portfolio_per_step(family, dist, m, mode):
    """Ablations whose weight does not compare a with b:
    'curbest' argmax <x,b>, 'prevbest' argmax <x,a>, 'empty'."""
    mu = mean_vector(dist, m)
    total = F0
    for a, pa in dist:
        for b, pb in dist:
            if mode == "curbest":
                x = argmaxima(family, list(b))[0]
            elif mode == "prevbest":
                x = argmaxima(family, list(a))[0]
            elif mode == "empty":
                x = 0
            else:
                raise ValueError(mode)
            total += pa * pb * dot(x, [mu[i] - b[i] for i in range(m)])
    return total


def ratios_iid(family, dist, m, cover=None):
    """Dict of exact per-step expected profits and ratios to the prophet."""
    pr = prophet_per_step(family, dist, m)
    out = {"prophet": pr}
    vals = {
        "known_law": known_law_per_step(family, dist, m),
        "os_tie": compare_per_step(family, dist, m, "tie"),
        "os_maximal": compare_per_step(family, dist, m, "maximal"),
        "os_mix": compare_per_step(family, dist, m, "mix"),
        "os_det": compare_per_step(family, dist, m, "det"),
        "momentum": compare_per_step(family, dist, m, "det", sign=-1),
        "curbest": fixed_portfolio_per_step(family, dist, m, "curbest"),
        "prevbest": fixed_portfolio_per_step(family, dist, m, "prevbest"),
    }
    if cover is not None:
        vals["coverdip"] = compare_per_step(family, dist, m, "coverdip", cover)
    for k, v in vals.items():
        out[k] = v
        out[k + "_ratio"] = v / pr if pr else None
    return out


# ------------------------------------------------- exchangeable (permutation)
def exchangeable_totals(family, vecs, m, mode="tie"):
    """Exact expected total profit over a uniform random permutation of the
    multiset vecs (n dates).  Successive comparison starts at t=2 (the first
    interval has no previous price); the prophet trades every interval."""
    n = len(vecs)
    tot = F0
    pr = F0
    cnt = 0
    for perm in set(permutations(vecs)):
        cnt += 1
        for t in range(n - 1):
            d = [perm[t + 1][i] - perm[t][i] for i in range(m)]
            pr += best_value(family, d)
            if t >= 1:
                w = [perm[t - 1][i] - perm[t][i] for i in range(m)]
                xd = portfolio_distribution(family, w, mode)
                tot += sum((px * dot(x, d) for x, px in xd.items()), F0)
    return tot / cnt, pr / cnt


def first_interval_fixed(family, vecs, m, x):
    """Expected first-interval profit of a fixed portfolio x over a uniform
    random permutation: identically zero for every x."""
    n = len(vecs)
    tot = F0
    cnt = 0
    for perm in set(permutations(vecs)):
        cnt += 1
        tot += dot(x, [perm[1][i] - perm[0][i] for i in range(m)])
    return tot / cnt


# ------------------------------------------------------------ sharp families
def class_zero_dist(classes, q, m):
    """Price is the zero vector with probability q, else the indicator of a
    uniformly random class (classes: list of item-index tuples)."""
    d = len(classes)
    dist = [(tuple([0] * m), q)]
    for cls in classes:
        v = [0] * m
        for i in cls:
            v[i] = 1
        dist.append((tuple(v), (1 - q) / d))
    return dist


def cyclic_classes(d):
    """Edge-index classes of K_{d,d} (cyclic shifts), each a perfect matching."""
    return [tuple(i * d + (i + c) % d for i in range(d)) for c in range(d)]


def cyclic_cover(d):
    return {
        sum(1 << i for i in cls): Fraction(1, d) for cls in cyclic_classes(d)
    }


def star_cover(d):
    return {1 << i: Fraction(1, d) for i in range(d)}


def three_point_dist(eps):
    """Single item: values 0,1,2 with probabilities eps, 1-2eps, eps."""
    return [((0,), eps), ((1,), 1 - 2 * eps), ((2,), eps)]
