"""Exact proof checker for the two six-site inequalities. Python >= 3.9.

No SDP software, floating-point arithmetic or search-code imports.
All pairs (a,b) denote z^a conjugate(z)^b, with multiplicity in
the sorted lists of edge indices. Edges are ordered lexicographically.
"""

from collections import Counter
from itertools import combinations
from pathlib import Path
import json


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


vertices = tuple(range(6))
edges = list(combinations(vertices, 2))
edge = range(15)


def pm(S):
    if not S:
        yield ()
        return
    for j in range(1, len(S)):
        e = edges.index((S[0], S[j]))
        for m in pm(S[1:j] + S[j + 1 :]):
            yield (e,) + m


haf = list(pm(vertices))
require(len(haf) == 15, "perfect matchings")


def mon(a, b):
    return tuple(sorted(a)), tuple(sorted(b))


def square_terms(lines):
    return Counter(mon(a, b) for a in lines for b in lines)


def mul(P, Q):
    result = Counter()
    for (a, b), u in P.items():
        for (c, d), v in Q.items():
            result[mon(a + c, b + d)] += u * v
    return result


def add(P, t, Q):
    for ab, u in Q.items():
        P[ab] += t * u


def polynomial(high):
    s = Counter({((e,), (e,)): 1 for e in edge})
    s2 = mul(s, s)
    s4 = mul(s2, s2)
    T = Counter()
    rho = [Counter() for _ in vertices]
    for i, j in edges:
        rest = tuple(v for v in vertices if v not in (i, j))
        term = square_terms(list(pm(rest)))
        add(T, 1, term)
        add(rho[i], 1, term)
        add(rho[j], 1, term)
    P = Counter()
    for R in rho:
        add(P, 3000, mul(R, R))
    add(P, -2000, mul(T, T))
    add(P, -2740 if high else -1300, mul(s2, T))
    add(P, 909 if high else 405, s4)
    if high:
        add(P, -1, mul(s, Counter({mon(m, m): 1 for m in haf})))
    else:
        P = Counter({ab: 3 * c for ab, c in P.items()})
        add(P, -1, s4)
    return P


def positive_matrix(packed, m):
    require(m > 0 and len(packed) == m * (m + 1) // 2, "triangle dimensions")
    require(all(type(z) is int for z in packed), "matrix integrality")
    G = [
        [packed[max(i, j) * (max(i, j) + 1) // 2 + min(i, j)] for j in range(m)]
        for i in range(m)
    ]
    D = [row[:] for row in G]
    # Fraction-free symmetric elimination. Pivots are leading minors.
    previous = 1
    for k in range(m):
        pivot = D[k][k]
        require(pivot > 0, ("nonpositive pivot", k))
        for i in range(k + 1, m):
            for j in range(k + 1, m):
                v, r = divmod(pivot * D[i][j] - D[i][k] * D[k][j], previous)
                require(r == 0, "fraction-free division")
                D[i][j] = v
        previous = pivot
    return G


def valid(a):
    return all(type(i) is int and i in edge for i in a)


def subtract(P, data):
    for line, t in data["ideal"]:
        require(valid(line) and len(line) == 4 and type(t) is int, "ideal")
        for m in haf:
            P[mon(m + (14,), tuple(line))] -= t
    pivots = 0
    for polys, packed in data["grams"]:
        G = positive_matrix(packed, len(polys))
        pivots += len(G)
        for poly in polys:
            for a, b, c in poly:
                require(valid(a + b) and len(a + b) == 4 and type(c) is int, "term")
        for i, U in enumerate(polys):
            for j, W in enumerate(polys):
                # (z^a bar z^b) * conjugate(z^c bar z^d).
                for a, b, u in U:
                    for c, d, v in W:
                        P[mon(a + d, b + c)] -= G[i][j] * u * v
    return pivots


def check_orbits(P):
    # The adjacent vertex transpositions and conjugation generate the averaging
    # group. For each orbit, its total is zero iff every averaged coefficient is.
    gens = []
    for i in range(5):
        p = list(vertices)
        p[i], p[i + 1] = p[i + 1], p[i]
        gens.append([edges.index(tuple(sorted((p[u], p[v])))) for u, v in edges])
    unseen = set(P)
    num = 0
    coverage = 0
    while unseen:
        start = unseen.pop()
        todo = [start]
        orbit = {start}
        total = 0
        while todo:
            a, b = todo.pop()
            total += P[a, b]
            others = [(b, a)]
            for perm in gens:
                others.append(mon([perm[i] for i in a], [perm[j] for j in b]))
            for q in others:
                if q not in orbit:
                    orbit.add(q)
                    unseen.discard(q)
                    todo.append(q)
        require(total == 0, ("nonzero averaged residual", start, total))
        coverage += len(orbit)
        num += 1
    return num, coverage


def check(high):
    name = "high" if high else "low"
    data = json.loads(Path(__file__).with_name(name + ".json").read_text(encoding="ascii"))
    den = data["den"]
    require(type(den) is int and den > 0, "positive denominator")
    require(data["slack"] == ([1, 1] if high else [1, 3]), "slack metadata")
    P = polynomial(high)
    for ab in P:
        P[ab] *= den
    pivots = subtract(P, data)
    num, cover = check_orbits(P)
    require((num, cover) == (57, 20970), "orbit coverage")
    print(
        name,
        "positive matrices",
        len(data["grams"]),
        "pivots",
        pivots,
        "orbits",
        num,
        "monomials",
        cover,
        "residual 0",
    )


if __name__ == "__main__":
    check(False)
    check(True)
