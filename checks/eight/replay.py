"""An independent rational reconstruction by sorted degree profiles.

Use the stabilizer of each sorted degree list, not a traversal of the
orbit of all monomials. Left coefficients follow from falling factorials;
right coefficients come from the stored quadratic forms. No external modules.
"""

import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, groupby, permutations, product
from math import comb, factorial, prod
from pathlib import Path


def test(flag, *info):
    if not flag:
        raise ValueError(info)


V = range(8)
E = [(i, j) for i in V for j in V if i < j]
M = range(len(E))


def edge(i, j):
    return (15 - min(i, j)) * min(i, j) // 2 + abs(i - j) - 1


test([edge(*e) for e in E] == list(M))


@lru_cache(None)
def profile(a):
    return tuple(sum(i in E[t] for t in a) for i in V)


def transform(p):
    return [edge(p[i], p[j]) for i, j in E]


def act(p, a):
    return tuple(sorted(p[t] for t in a))


def stabilizer(d):
    groups = [list(y) for _, y in groupby(V, key=d.__getitem__)]
    for blocks in product(*(permutations(g) for g in groups)):
        yield transform(sum(blocks, ()))


def size(d):
    return factorial(8) // prod(factorial(n) for n in Counter(d).values())


def expected(a, b, d):
    # Incident stars in an ordered list of 4 edges contribute k-subsets
    # in proportion to C(incidence,k)/C(4,k).
    coef = 0
    if a == b:
        mult = 24 // prod(factorial(n) for n in Counter(a).values())
        coef = 3830 * mult
        for k, w in ((2, -9835), (3, 26950), (4, -29155)):
            num = mult * sum(comb(t, k) for t in d)
            test(num % comb(4, k) == 0)
            coef += w * (num // comb(4, k))
    # A coincident edge can supply the norm factor precisely when
    # removing it leaves a three-edge matching on both sides.
    for t in set(a) & set(b):
        rem = [x - (i in E[t]) for i, x in enumerate(d)]
        if max(rem) == 1:
            coef -= 294 + 24696 * sum(rem[i] == 0 for i in E[t])
    return coef


def ordinary_forms(blocks, start):
    out = Counter()
    for idx, (cols, tri) in enumerate(blocks):
        test(type(tri) == list and all(type(t) is int for t in tri))
        k = len(cols)
        test(k * (k + 1) // 2 == len(tri) and k > 0)
        G = [[0] * k for _ in cols]
        ptr = iter(tri)
        for i in range(k):
            for j in range(i + 1):
                G[i][j] = G[j][i] = next(ptr)
        # Eliminate from the last row upwards using exact rational pivots.
        H = G
        while H:
            diag = H[-1][-1]
            test(diag > 0, "Schur pivot")
            H = [
                [a - Q(row[-1] * b, diag) for a, b in zip(row[:-1], H[-1][:-1])]
                for row in H[:-1]
            ]
        tmp = Counter()
        for i, x in enumerate(cols):
            for j, y in enumerate(cols):
                if i < j:
                    continue
                h = G[i][j] * (1 if i == j else 2)
                for (a, b, u), (c, f, v) in product(x, y):
                    # Symmetry under conjugation permits doubling i>j.
                    left = tuple(sorted(a + f))
                    right = tuple(sorted(b + c))
                    test(len(left) == len(right) == (4 if idx < start else 3))
                    tmp[left, right] += h * u * v
        if idx < start:
            for m, v in tmp.items():
                out[m] += v
        else:
            for (a, b), v in tmp.items():
                for e, (i, j) in enumerate(E):
                    x = tuple(sorted((*a, e)))
                    y = tuple(sorted((*b, e)))
                    out[x, y] += v * (-2 if j == 7 else 1)
    return out


def audit(d):
    den = d["den"]
    test(type(den) is int and den > 0)
    co = ordinary_forms(d["grams"], d["plain"])
    # Bring the ideal term to the left. |haf|^2 has coefficient one
    # exactly on the degree profile consisting of eight ones.
    vals = defaultdict(Counter)
    canon = {}
    for (a, b), v in co.items():
        g = profile(a)
        test(g == profile(b), "mismatched site degrees")
        if g not in canon:
            p = [0] * 8
            for i, j in enumerate(sorted(V, key=g.__getitem__)):
                p[j] = i
            canon[g] = (tuple(sorted(g)), transform(p))
        sig, t = canon[g]
        vals[sig][act(t, a), act(t, b)] += v
    mon = defaultdict(list)
    for a in combinations_with_replacement(M, 4):
        g = profile(a)
        if tuple(sorted(g)) == g:
            mon[g].append(a)
    test(vals.keys() <= mon.keys())
    count = 0
    num = 0
    for sig, mm in mon.items():
        group = list(stabilizer(sig))
        test(len(group) * size(sig) == factorial(8))
        rem = set(product(mm, repeat=2))
        while rem:
            a, b = next(iter(rem))
            conj = {(act(g, a), act(g, b)) for g in group}
            conj |= {(y, x) for x, y in conj}
            test(conj <= rem)
            rem -= conj
            card = size(sig) * len(conj)
            w = expected(a, b, sig) * den - (d["ideal"] if sig == (1,) * 8 else 0)
            test(sum(vals[sig][u] for u in conj) == w * card, "coefficient", a, b)
            count += card
            num += 1
    test((num, count) == (69, 438445))
    print(
        "profiles",
        len(mon),
        "orbits",
        num,
        "verified coefficients",
        count,
        "all rational Schur pivots positive",
    )


if __name__ == "__main__":
    audit(json.loads(Path(__file__).with_name("eight.json").read_bytes()))
