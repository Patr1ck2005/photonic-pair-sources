"""Exact test of the eight-site sum-of-squares certificate. No packages needed.

An index is an unordered edge of K8 in lexicographic order.
A monomial is a pair of sorted edge lists for z and conjugate(z).
The entries in a Gram vector are integer linear combinations of monomials.
"""

import json
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path


def require(ok, *detail):
    if not ok:
        raise ArithmeticError(detail)


V = tuple(range(8))
E = list(combinations(V, 2))
W = range(28)


def mon(x, y):
    return tuple(sorted(x)), tuple(sorted(y))


def match(v):
    if not v:
        yield ()
    else:
        for k in range(1, len(v)):
            for p in match(v[1:k] + v[k + 1 :]):
                yield (E.index((v[0], v[k])),) + p


def norm_power(edges, t):
    for m in combinations_with_replacement(edges, t):
        yield m, factorial(t) // prod(factorial(c) for c in Counter(m).values())


def lhs(den):
    # 3830 s^4 - 9835 s^2 sum d_i^2 + 26950 s sum d_i^3
    # - 29155 sum d_i^4 - 294 s T - 24696 sum d_i rho_i.
    P = Counter()
    for m, u in norm_power(W, 4):
        P[m, m] += den * 3830 * u
    for i in V:
        star = [j for j in W if i in E[j]]
        for k, t in ((2, -9835), (3, 26950), (4, -29155)):
            for a, u in norm_power(star, k):
                for b, v in norm_power(W, 4 - k):
                    m = tuple(sorted(a + b))
                    P[m, m] += den * t * u * v
    for i, j in E:
        M = list(match(tuple(u for u in V if u not in (i, j))))
        require(len(M) == 15, "complementary matchings")
        for e in W:
            k = -294 - 24696 * ((i in E[e]) + (j in E[e]))
            for a, b in product(M, repeat=2):
                P[mon(a + (e,), b + (e,))] += den * k
    return P


def gram(tri, n):
    require(n > 0 and len(tri) == n * (n + 1) // 2, "matrix shape")
    require(all(type(t) is int for t in tri), "matrix type")
    G = [
        [tri[max(i, j) * (max(i, j) + 1) // 2 + min(i, j)] for i in range(n)] for j in range(n)
    ]
    A = [row[:] for row in G]
    prev = 1
    for i in range(n):
        v = A[i][i]
        require(v > 0, "nonpositive leading principal minor", i, v)
        for j, k in product(range(i + 1, n), repeat=2):
            A[j][k], rest = divmod(v * A[j][k] - A[j][i] * A[i][k], prev)
            require(not rest, "inexact integer division")
        prev = v
    return G


def subtract(P, d):
    M = list(match(V))
    require(len(M) == 105 and type(d["ideal"]) is int, "ground ideal")
    for a, b in product(M, repeat=2):
        P[mon(a, b)] -= d["ideal"]
    require(type(d["plain"]) is int and 0 <= d["plain"] <= len(d["grams"]), "block split")
    n = 0
    for k, (polys, tri) in enumerate(d["grams"]):
        plain = k < d["plain"]
        for vec in polys:
            for a, b, c in vec:
                require(
                    type(c) is int
                    and len(a) + len(b) == (4 if plain else 3)
                    and all(type(i) is int and i in W for i in a + b),
                    "monomial",
                )
        G = gram(tri, len(polys))
        n += len(G)
        terms = Counter()
        for i, j in product(range(len(G)), repeat=2):
            for (a, b, u), (c, z, v) in product(polys[i], polys[j]):
                terms[mon(a + z, b + c)] += G[i][j] * u * v
        if plain:
            for m, w in terms.items():
                P[m] -= w
        else:
            for (x, y), w in terms.items():
                for e in W:
                    P[mon(x + (e,), y + (e,))] -= w * (1 - 3 * int(7 in E[e]))
    return n


def orbits(P):
    def transposition(i):
        p = list(V)
        p[i], p[i + 1] = p[i + 1], p[i]
        return [E.index(tuple(sorted((p[u], p[v])))) for u, v in E]

    gs = [transposition(i) for i in range(7)]

    @lru_cache(None)
    def neighbors(m):
        return [tuple(sorted((g[m[0]], g[m[1]], g[m[2]], g[m[3]]))) for g in gs]

    # All monomials in the support have degree four on each side. This is
    # checked here instead of being assumed in the orbit routine.
    require(all(len(a) == len(b) == 4 for a, b in P), "bidegrees")
    unseen = set(P)
    cnt = total = 0
    while unseen:
        first = unseen.pop()
        todo = [first]
        seen = {first}
        t = 0
        for a, b in todo:
            t += P[a, b]
            adj = list(zip(neighbors(a), neighbors(b)))
            adj.append((b, a))
            for pair in adj:
                if pair not in seen:
                    seen.add(pair)
                    unseen.discard(pair)
                    todo.append(pair)
        require(t == 0, "nonzero orbit sum", first, t)
        cnt += 1
        total += len(seen)
    return cnt, total


def check(d):
    den = d["den"]
    require(type(den) is int and den > 0, "denominator")
    P = lhs(den)
    pivots = subtract(P, d)
    cnt, total = orbits(P)
    require((cnt, total) == (69, 438445), "coverage", cnt, total)
    print(
        "ordinary",
        d["plain"],
        "localized",
        len(d["grams"]) - d["plain"],
        "positive minors",
        pivots,
        "orbits",
        cnt,
        "monomials",
        total,
        "residual 0",
    )


if __name__ == "__main__":
    check(json.loads(Path(__file__).with_name("eight.json").read_bytes()))
