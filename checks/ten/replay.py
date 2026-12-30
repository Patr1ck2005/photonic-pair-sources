"""Second exact replay of the 10-site identity.

Build the left side by directed ordered edges and actual matchings. The
right side uses explicit permutations within degree classes and a separate
cycle decomposition on pairs of matchings. Uses Python standard library only.
"""

from collections import defaultdict, Counter
from itertools import combinations, permutations, product, groupby
from fractions import Fraction as F
from math import factorial, prod
from functools import lru_cache


def must(flag, *why):
    if not flag:
        raise ValueError(why)


vertices = tuple(range(10))
edges = tuple((i, j) for i in vertices for j in vertices if i < j)


def edge(i, j):
    if i > j:
        i, j = j, i
    return (19 - i) * i // 2 + j - i - 1


must(list(map(lambda e: edge(*e), edges)) == list(range(45)))


def permute(p):
    return tuple(edge(p[i], p[j]) for i, j in edges)


def move(p, x):
    return tuple(sorted(p[i] for i in x))


@lru_cache(None)
def deg(x):
    b = [0] * 10
    for t in x:
        i, j = edges[t]
        b[i] += 1
        b[j] += 1
    return tuple(b)


@lru_cache(None)
def graphs(degree):
    if not any(degree):
        return ((),)
    i = next(u for u, v in enumerate(degree) if v)
    out = []
    for j in range(i + 1, 10):
        if not degree[j]:
            continue
        d = list(degree)
        d[i] -= 1
        d[j] -= 1
        e = edge(i, j)
        for y in graphs(tuple(d)):
            if not y or y[0] >= e:
                out.append((e,) + y)
    return tuple(out)


def vertex_orders(d, marked):
    # Zero-degree vertices do not affect an edge. Preserve the marked vertex.
    groups = [
        list(g) for _, g in groupby([i for i in range(10 - marked) if d[i]], key=d.__getitem__)
    ]
    for blocks in product(*(permutations(x) for x in groups)):
        p = list(vertices)
        for block, img in zip(groups, blocks):
            for i, j in zip(block, img):
                p[i] = j
        yield permute(p)


def cycles(x, y, marked):
    # The union of two matchings has even alternating cycles; record
    # their half-lengths, including doubled edges and the marked cycle.
    refs = list(range(10))
    for e in x + y:
        u, v = edges[e]
        a, b = refs[u], refs[v]
        if a != b:
            refs = [a if t == b else t for t in refs]
    count = Counter(refs[edges[e][0]] for e in x)
    star = count.pop(refs[9], 0) if marked else 0
    return star, tuple(sorted(count.values()))


class Registry:
    def __init__(self, marked):
        self.marked = marked
        self.names = []
        self.totals = []
        self.tables = {}
        self.cached = {}

    def new(self, a, b):
        t = len(self.names)
        self.names.append((a, b))
        self.totals.append(0)
        return t

    def section(self, g):
        if g in self.cached:
            return self.cached[g]
        t = 10 - self.marked
        order = sorted(range(t), key=g.__getitem__) + list(range(t, 10))
        d = tuple(g[i] for i in order)
        p = permute([order.index(i) for i in vertices])
        if d not in self.tables:
            lines = graphs(d)
            ix = {x: i for i, x in enumerate(lines)}
            grid = [[None] * len(lines) for _ in lines]
            if max(d) == 1:
                # The disjoint union of alternating cycles of the same
                # type is isomorphic, including after exchanging colors.
                ids = {}
                for i, a in enumerate(lines):
                    for j in range(i + 1):
                        b = lines[j]
                        tag = cycles(a, b, self.marked)
                        if tag not in ids:
                            ids[tag] = self.new(a, b)
                        grid[i][j] = grid[j][i] = ids[tag]
            else:
                group = list(vertex_orders(d, self.marked))
                for i, a in enumerate(lines):
                    for j in range(i + 1):
                        if grid[i][j] != None:
                            continue
                        b = lines[j]
                        v = self.new(a, b)
                        for u in group:
                            r = ix[move(u, a)]
                            c = ix[move(u, b)]
                            grid[r][c] = grid[c][r] = v
            self.tables[d] = (ix, grid)
        result = (p, *self.tables[d])
        self.cached[g] = result
        return result

    def tag(self, a, b):
        da = deg(a)
        must(da == deg(b))
        p, ix, T = self.section(da)
        return T[ix[move(p, a)]][ix[move(p, b)]]

    def multiply(self, lines):
        # Lines share their charge. Each choice of the two conjugate
        # parts fixes the degree profile of the product.
        group = defaultdict(list)
        for i, (u, v) in enumerate(lines):
            group[v].append((u, i))
        rows = [[None] * len(lines) for _ in lines]
        for v, X in group.items():
            for y, Y in group.items():
                d = deg(X[0][0] + y)
                must(d == deg(Y[0][0] + v))
                p, ix, T = self.section(d)
                col = [(ix[move(p, a + v)], j) for a, j in Y]
                for a, i in X:
                    t = T[ix[move(p, a + y)]]
                    row = rows[i]
                    for r, j in col:
                        row[j] = t[r]
        return rows


def gram(tri, k):
    must(k > 0 and len(tri) == k * (k + 1) // 2)
    G = [[0] * k for x in range(k)]
    for i in range(k):
        for j in range(i + 1):
            v = tri[i * (i + 1) // 2 + j]
            must(type(v) is int)
            G[i][j] = G[j][i] = v
    A = G
    while A:
        q = A[-1][-1]
        must(q > 0, "rational pivot")
        A = [[a - F(row[-1] * b, q) for a, b in zip(row[:-1], A[-1][:-1])] for row in A[:-1]]
    return G


def grams(R, data, q):
    buckets = defaultdict(list)
    for cols, tri in data:
        chars = set()
        for x in cols:
            for a, b, c in x:
                must(len(a) + len(b) == q and type(c) is int)
                must(all(type(j) is int and j in range(45) for j in a + b))
                chars.add(tuple(i - j for i, j in zip(deg(tuple(a)), deg(tuple(b)))))
        must(len(chars) == 1)
        buckets[chars.pop()].append((cols, tri))
    for blocks in buckets.values():
        basis = sorted(
            {(tuple(a), tuple(b)) for cols, _ in blocks for vec in cols for a, b, c in vec}
        )
        ids = {m: i for i, m in enumerate(basis)}
        table = R.multiply(basis)
        total = R.totals
        for cols, tri in blocks:
            G = gram(tri, len(cols))
            # Rebuild sparse columns by monomial and contract one side
            # of the Gram form before multiplying by the second side.
            byline = defaultdict(list)
            for i, vec in enumerate(cols):
                for a, b, c in vec:
                    byline[ids[tuple(a), tuple(b)]].append((i, c))
            bycol = [[(ids[tuple(a), tuple(b)], c) for a, b, c in vec] for vec in cols]
            for k, source in byline.items():
                row = table[k]
                vals = [sum(v * G[i][j] for i, v in source) for j in range(len(cols))]
                for u, other in zip(vals, bycol):
                    if u:
                        for j, v in other:
                            total[row[j]] += u * v


def directed(v=(), size=0):
    # Restricted-growth labels of ordered endpoints, with no loops.
    if len(v) == 10:
        yield tuple(edge(v[j], v[j + 1]) for j in range(0, 10, 2)), factorial(10) // factorial(
            10 - size
        )
        return
    for i in range(size + 1):
        if len(v) % 2 and i == v[-1]:
            continue
        yield from directed(v + (i,), max(size, i + 1))


def target(R, data):
    # Derive the rational polynomial directly from the tangent at z=7.
    z = F(7)
    K = F(9 * 105**2, 36**4)
    h = 360
    a = F(2, 9)
    H = h * 72 * (z + 19) / ((z + 1) * (z + 9) ** 2)
    b = H * (1 / (z + 19) - 1 / (z + 1) - 2 / (z + 9)) * 180 / z
    c = H - b * (z * z - 1) / 360
    f = (1, 52 + c * a * a, -72 + b * a * a - 2 * c * a, c - 2 * a * b, b)
    # For each ordered tuple, the common endpoints of its first k edges
    # count the placements of d_i^k. Forgetting orientations divides by 32.
    ordered = Counter()
    for x, mult in directed():
        common = set(vertices)
        v = F(-82 + 20)
        for i in range(4):
            common.intersection_update(edges[x[i]])
            v += 2 * f[i + 1] * len(common)
        ordered[tuple(sorted(x))] += mult * v / 32
    res = Counter()
    for x, v in ordered.items():
        res[R.tag(x, x)] += v
    S = graphs((1,) * 8 + (0, 0))
    P = graphs((1,) * 10)
    must(len(S) == 105 and len(P) == 945)
    # Fix the deleted pair and first matching. All others follow by
    # relabelling. Compute the two cofactor terms simultaneously.
    for m in S:
        for e, (i, j) in enumerate(edges):
            k = int(i >= 8) + int(j >= 8)
            res[R.tag(S[0] + (e,), m + (e,))] -= 45 * 105 * (2 + 360 * k) / K
    factor = data["den"] * 14
    for tag, v in res.items():
        R.totals[tag] -= v * factor
    for m in P:
        R.totals[R.tag(P[0], m)] += 945 * data["ideal"]


def run(data, ordinary=33):
    must(type(data["den"]) is int and data["den"] > 0 and type(data["ideal"]) is int)
    must((data["scale"], data["plain"], data["tangent"]) == (14, ordinary, 7))
    big = Registry(False)
    small = Registry(True)
    grams(big, data["grams"][:ordinary], 5)
    grams(small, data["grams"][ordinary:], 4)
    for (a, b), v in zip(small.names, small.totals):
        for i, e in enumerate(edges):
            j = big.tag(a + (i,), b + (i,))
            big.totals[j] += v * (-3 if 9 in e else 1)
    target(big, data)
    must(len(big.names) == 406, "main orbits")
    must(all(t == 0 for t in big.totals), "coefficient discrepancy")
    print(
        len(big.names),
        "main orbits",
        len(small.names),
        "marked orbits, ordered expansion and reverse Schur pivots verified",
    )
