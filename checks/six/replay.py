"""Second exact audit of the six-site certificates; standard library only.

Independently constructs every (4,4)-coefficient of the left side, computes
the sums of the right coefficients over all 720 site permutations and both
conjugations, and certifies matrix positivity by rational Schur complements.
No imports from verify.py or the SDP programs.
"""

import itertools as it
import json
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path


def must(flag):
    if not flag:
        raise ValueError("inconsistent certificate")


V = range(6)
E = [(i, j) for i in V for j in V if i < j]
W = range(len(E))


def sorted4(m):
    must(len(m) == 4)
    return tuple(sorted(m))


def signature(m):
    return tuple(sum(i in E[e] for e in m) for i in V)


def terms():
    # C_e is a sum of three products: the disjoint pairs missing precisely e.
    c = [[] for _ in W]
    for a, b in it.combinations(W, 2):
        absent = tuple(i for i in V if i not in E[a] and i not in E[b])
        if len(absent) == 2:
            c[E.index(absent)].append((a, b))
    must(all(len(k) == 3 for k in c))
    matched = [(e,) + m for e in W if 0 in E[e] for m in c[e]]
    return c, matched


def expected(high, c, matched):
    z = defaultdict(int)
    # The expansion here uses ordered edges in |z|^8 and directly counts
    # incidence intersections for the square of the row-strength vector.
    for ab in it.product(W, repeat=4):
        i = sorted4(ab)
        z[i, i] += 909 if high else 1214
    for a in W:
        for u, v in it.product(c[a], repeat=2):
            for i, j in it.product(W, repeat=2):
                z[sorted4(u + (i, j)), sorted4(v + (i, j))] -= 2740 if high else 3900
            for b in W:
                common = len(set(E[a]) & set(E[b]))
                t = (3000 * common - 2000) * (1 if high else 3)
                for l, r in it.product(c[b], repeat=2):
                    z[sorted4(u + l), sorted4(v + r)] += t
    if high:
        for edge in W:
            for m in matched:
                q = sorted4(m + (edge,))
                z[q, q] -= 1
    return z


def audit_matrix(L):
    while L:
        pivot = L[0][0]
        must(pivot > 0)
        L = [[x - Q(row[0] * y, pivot) for x, y in zip(row[1:], L[0][1:])] for row in L[1:]]


def rhs(data, matched):
    z = defaultdict(int)
    for line, t in data["ideal"]:
        for m in matched:
            z[sorted4((14,) + m), sorted4(line)] += t
    for columns, triangle in data["grams"]:
        k = len(columns)
        must(len(triangle) * 2 == k * (k + 1))
        L = [[0] * k for _ in range(k)]
        for i, j in it.combinations_with_replacement(range(k), 2):
            L[i][j] = L[j][i] = triangle[j * (j + 1) // 2 + i]
        audit_matrix([row[::-1] for row in L[::-1]])
        for i, j in it.combinations_with_replacement(range(k), 2):
            g = L[i][j]
            for (a, b, u), (c, d, v) in it.product(columns[i], columns[j]):
                l = sorted4(a + d)
                r = sorted4(b + c)
                z[l, r] += g * u * v
                if i != j:
                    z[r, l] += g * u * v
    return z


def permutations():
    # All 6!, generated directly rather than by transposition closure.
    for p in it.permutations(V):
        yield [E.index(tuple(sorted((p[i], p[j])))) for i, j in E]


def main():
    c, matched = terms()
    deg = defaultdict(list)
    for mon in it.combinations_with_replacement(W, 4):
        deg[signature(mon)].append(mon)
    basis = {(a, b) for same in deg.values() for a, b in it.product(same, repeat=2)}
    perms = list(permutations())
    must(len(perms) == 720 and len(basis) == 20970)
    orbits = []
    unused = basis.copy()
    while unused:
        a, b = next(iter(unused))
        orbit = []
        for p in perms:
            u = sorted4([p[i] for i in a])
            v = sorted4([p[i] for i in b])
            orbit.append((u, v))
            orbit.append((v, u))
        unused.difference_update(orbit)
        orbits.append(orbit)
    for which in ("low", "high"):
        data = json.loads(Path(__file__).with_name(which + ".json").read_bytes())
        must(0 < data["den"] and type(data["den"]) is int)
        target = expected(which == "high", c, matched)
        z = rhs(data, matched)
        must(set(z) <= basis and set(target) <= basis)
        verified = 0
        for orbit in orbits:
            total = sum(z.get(m, 0) for m in orbit)
            for m in set(orbit):
                must(len(orbit) * data["den"] * target.get(m, 0) == total)
                verified += 1
        must(verified == len(basis))
        print(which, verified, "coefficient equalities hold, all rational pivots positive")


if __name__ == "__main__":
    main()
