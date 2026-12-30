"""Exact verification of the ten-site polynomial certificate. Python 3.9+.

The compact.py entry point supplies already decoded columns.
It uses the group acting on the marked site only for terms with the
extra factor s-4 d_9. Each orbit is checked by an integer coefficient sum.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, prod


def need(p, *why):
    if not p:
        raise ArithmeticError(why)


E = list(combinations(range(10), 2))
W = range(len(E))


@lru_cache(None)
def degree(x):
    return tuple(sum(i in E[e] for e in x) for i in range(10))


def labels(order):
    p = [order.index(i) for i in range(10)]
    return [E.index(tuple(sorted((p[u], p[v])))) for u, v in E]


def image(p, x):
    return tuple(sorted(p[u] for u in x))


def pairings(slots):
    # Pair labelled half-edges, then forget the labels of repeated vertices.
    if not slots:
        yield ()
    else:
        for i in range(1, len(slots)):
            if slots[0] == slots[i]:
                continue
            e = E.index((slots[0], slots[i]))
            for x in pairings(slots[1:i] + slots[i + 1 :]):
                yield tuple(sorted((e,) + x))


class Terms:
    def __init__(self, marked):
        self.profiles = {}
        self.reps = []
        self.free = 9 if marked else 10
        k = 4 if marked else 5
        for top in combinations_with_replacement(range(k + 1), self.free):
            r = 2 * k - sum(top)
            if r < 0 or r > k or (not marked and r):
                continue
            d = top + (r,) if marked else top
            m = tuple(i for i, v in enumerate(d) for _ in range(v))
            basis = sorted(set(pairings(m)))
            if not basis:
                continue
            ids = {x: i for i, x in enumerate(basis)}
            order = list(range(10))
            # Adjacent equal degree transpositions generate the stabilizer.
            moves = []
            for i in range(self.free - 1):
                if d[i] and d[i] == d[i + 1]:
                    q = order[:]
                    q[i], q[i + 1] = q[i + 1], q[i]
                    p = labels(q)
                    moves.append([ids[image(p, x)] for x in basis])
            size = len(basis)
            counts = factorial(self.free) // prod(factorial(t) for t in Counter(top).values())
            M = [[-1] * size for _ in basis]
            for i, x in enumerate(basis):
                for j in range(i + 1):
                    if M[i][j] >= 0:
                        continue
                    tag = len(self.reps)
                    todo = [(i, j)]
                    M[i][j] = M[j][i] = tag
                    for u, v in todo:
                        for g in moves:
                            a, b = g[u], g[v]
                            if M[a][b] < 0:
                                M[a][b] = M[b][a] = tag
                                todo.append((a, b))
                    card = counts * len(todo) * (1 if i == j else 2)
                    self.reps.append((d, x, basis[j], card))
            self.profiles[d] = (ids, M)
        self.sums = [0] * len(self.reps)
        self.size = sum(c for d, x, y, c in self.reps)
        need(
            (len(self.reps), self.size) == ((262, 4192560) if marked else (406, 141569568)),
            "basis",
        )

    def section(self, d):
        p = sorted(range(self.free), key=d.__getitem__)
        if self.free == 9:
            p.append(9)
        sig = tuple(d[i] for i in p)
        ids, tags = self.profiles[sig]
        return labels(p), ids, tags

    def index(self, x, y):
        need(degree(x) == degree(y))
        p, ids, tags = self.section(degree(x))
        return tags[ids[image(p, x)]][ids[image(p, y)]]

    def table(self, ch, parts):
        # Within one charge class all products have equal vertex degrees
        # on each side. Group by the conjugated monomial for fast lookup.
        lines = defaultdict(set)
        for cols, tri in parts:
            for col in cols:
                for a, b, c in col:
                    lines[tuple(b)].add(tuple(a))
        inds = {}
        lists = {}
        for b, vals in lines.items():
            z = sorted(vals)
            start = len(inds)
            lists[b] = (start, z)
            for a in z:
                inds[a, b] = len(inds)
        out = [[None] * len(inds) for _ in inds]
        for b, (k, x) in lists.items():
            for d, (l, y) in lists.items():
                sig = tuple(i + j + r for i, j, r in zip(ch, degree(b), degree(d)))
                p, ids, tags = self.section(sig)
                j = [ids[image(p, v + b)] for v in y]
                for u, a in enumerate(x):
                    row = tags[ids[image(p, a + d)]]
                    out[k + u][l : l + len(y)] = [row[r] for r in j]
        return inds, out

    def apply(self, ch, parts):
        inds, tags = self.table(ch, parts)
        total = self.sums
        pivots = 0
        for cols, tri in parts:
            G = positive(tri, len(cols))
            pivots += len(cols)
            v = [[(inds[tuple(a), tuple(b)], c) for a, b, c in col] for col in cols]
            for i, left in enumerate(v):
                for j in range(i + 1):
                    factor = G[i][j] * (1 if i == j else 2)
                    if not factor:
                        continue
                    right = v[j]
                    for a, x in left:
                        row = tags[a]
                        w = x * factor
                        for b, y in right:
                            total[row[b]] += w * y
        return pivots


def positive(tri, n):
    need(n and len(tri) == n * (n + 1) // 2 and all(type(v) is int for v in tri), "Gram shape")
    M = [
        [tri[max(i, j) * (max(i, j) + 1) // 2 + min(i, j)] for i in range(n)] for j in range(n)
    ]
    H = [row[:] for row in M]
    denom = 1
    for r in range(n):
        v = H[r][r]
        need(v > 0, "nonpositive leading minor", r)
        for i in range(r + 1, n):
            for j in range(r + 1, n):
                H[i][j], rem = divmod(v * H[i][j] - H[i][r] * H[r][j], denom)
                need(not rem, "nonexact elimination")
        denom = v
    return M


def add_blocks(bank, groups, k):
    bycharge = defaultdict(list)
    for block in groups:
        charge = set()
        for col in block[0]:
            for a, b, c in col:
                need(type(c) is int and len(a) + len(b) == k)
                need(all(type(e) is int and e in W for e in a + b))
                charge.add(tuple(u - v for u, v in zip(degree(tuple(a)), degree(tuple(b)))))
        need(len(charge) == 1, "inhomogeneous site charges")
        bycharge[charge.pop()].append(block)
    return sum(bank.apply(ch, parts) for ch, parts in bycharge.items())


def lhs(d, x, y):
    # The constant, squared degree, cubed degree and fourth degree terms.
    q = Fraction(0)
    if x == y:
        mult = 120 // prod(factorial(c) for c in Counter(x).values())
        q += Fraction(1807, 7) * mult
        for k, c in (
            (2, Fraction(-5778, 7)),
            (3, Fraction(152685, 56)),
            (4, Fraction(-200475, 56)),
        ):
            q += c * mult * Fraction(sum(comb(r, k) for r in d), comb(5, k))
    # Each shared edge whose deletion leaves two matchings on eight
    # vertices supplies one term of s T and one for each missed endpoint
    # in the expansion of sum_i d_i rho_i.
    for e in set(x) & set(y):
        miss = [i for i in range(10) if d[i] - int(i in E[e]) == 0]
        if len(miss) == 2:
            q -= Fraction(41472, 1225) + Fraction(1492992, 245) * sum(i in miss for i in E[e])
    return q


def check(data, ordinary=33):
    need(
        (data["degree"], data["tangent"], data["scale"], data["plain"]) == (5, 7, 14, ordinary)
    )
    den = data["den"]
    need(type(den) is int and den > 0 and type(data["ideal"]) is int)
    big = Terms(False)
    small = Terms(True)
    ng = data["plain"]
    gram = data["grams"]
    piv = add_blocks(big, gram[:ng], 5)
    piv += add_blocks(small, gram[ng:], 4)
    for v, (d, x, y, t) in zip(small.sums, small.reps):
        # small.sums has already aggregated each marked orbit, so one
        # representative suffices before averaging over all ten sites.
        for e in W:
            i = big.index(x + (e,), y + (e,))
            big.sums[i] += v * (1 - 4 * int(9 in E[e]))
    for (d, x, y, t), v in zip(big.reps, big.sums):
        ideal = data["ideal"] if d == (1,) * 10 else 0
        need(t * (14 * den * lhs(d, x, y) - ideal) == v, "coefficient", d, x, y)
    print("ordinary", ng, "localized", len(gram) - ng, "positive minors", piv)
    print(
        "marked orbits",
        len(small.sums),
        "full orbits",
        len(big.sums),
        "monomials",
        big.size,
        "residual 0",
    )
