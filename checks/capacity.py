"""Exact finite checks for the ancilla construction in capacity.pdf.

Run python -I -B checks/capacity.py from the repository root. Standard library.
We enumerate matchings directly at the smallest rectangular instance. No
exponential or quotient-algebra identity is used by the matching evaluator.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd


def add(v, k, value):
    v[k] = v.get(k, 0) + value
    if not v[k]:
        del v[k]


def evaluator(matrix):
    """Raw recursive hafnian. Vertex i is present if and only if bit i is set."""
    rows = [tuple((1 << j, x) for j, x in row.items() if x) for row in matrix]

    @lru_cache(None)
    def haf(mask):
        if not mask:
            return 1
        bit = mask & -mask
        rest = mask ^ bit
        return sum(x * haf(rest ^ j) for j, x in rows[bit.bit_length() - 1] if rest & j)

    return haf


def test_box():
    # For each subset of four guests, include that subset as actual vertices.
    seen = []
    for n in range(5):
        m = [dict() for _ in range(4 + n)]
        for i, j, x in [(0, 1, -1), (2, 3, 1)] + [
            (i, j, 1) for i in range(4) for j in range(4, 4 + n)
        ]:
            m[i][j] = m[j][i] = x
        seen.append(evaluator(m)((1 << len(m)) - 1))
    assert seen == [-1, 0, 0, 0, 24]
    return seen


def edges(a):
    """List a real, integer table, including all direct compensation edges.

    Each of the four distinguished sites keeps its own colour coordinate.
    An extra vertex has only the coordinate None. For efficiency the ordinary
    pairs come first, then the hubs, then the actual system vertices.
    """
    G = a + 2
    pairs = a * a + 2 * a + 1
    base = 2 * pairs + G
    assert base == 2 * a * a + 5 * a + 4
    hubs = [(2 * pairs + i, None) for i in range(G)]
    table = {}
    terminals = {}
    spares = {}

    def wire(i, j, value):
        if i[0] != j[0]:
            add(table, tuple(sorted((i, j))), value)

    for i, j in combinations(range(G), 2):
        wire(hubs[i], hubs[j], -(G - 2) if (i, j) == (0, 1) else 1)

    def site(i, colour):
        return base + i, colour

    idx = 0

    def make_pair(g, left, right):
        # left is the qudit part at c, right the qudit part at b.
        nonlocal idx
        c = (2 * idx, None)
        b = (2 * idx + 1, None)
        idx += 1
        L = dict(left)
        L[hubs[g]] = 1
        wire(c, b, 1)
        for i, x in L.items():
            wire(c, i, x)
        for j, y in right.items():
            wire(b, j, y)
            for i, x in L.items():
                wire(i, j, -x * y)
        return c[0], b[0]

    for p in range(a):
        for t in range(2):
            for j in range(0, a, 2):
                right = {
                    site(0, p): (-1) ** t,
                    site(2, p): 1,
                    site(1, j): p + 1,
                    site(3, 2 * ((j + p) % a) + t): 1,
                }
                left = {site(1, j + 1): p + 1, site(3, 2 * ((j + p + 1) % a) + t): 1}
                c, b = make_pair(p, left, right)
                terminals[p, j, t] = c
                terminals[p, j + 1, t] = b
    for p in range(a):
        c, b = make_pair(a, {}, {site(0, p): 1, site(2, p): 1})
        terminals[a, p, 0] = c
    for g in range(a + 1):
        c, b = make_pair(g, {}, {})
        spares[g] = b
    assert idx == pairs
    return table, base, terminals, spares


def directions(a, terminals, spares):
    """Take integer combinations of derivatives in individual edge weights."""
    tags = [(p, j, t) for p in range(a) for j in range(a) for t in range(2)]
    requests = [((a, x, 0), tag) for x in range(a) for tag in tags]
    requests += [(u, v) for u in tags for v in tags if u[0] < v[0]]
    assert len(requests) == 2 * a**4

    def adjusted(tag):
        z = [(terminals[tag], 1)]
        if tag[0] != a and tag[1] % 2:
            z.append((spares[tag[0]], -1))
        return z

    for u, v in requests:
        assert u[0] != v[0]
        terms = [((1 << i) | (1 << j), b * c) for i, b in adjusted(u) for j, c in adjusted(v)]
        yield u, v, terms


def rank_integer(A):
    """Exact fraction-free elimination. Row-content removal only controls size."""
    pivots = {}
    for row in A:
        x = row[:]
        for j in range(len(x)):
            if not x[j]:
                continue
            if j not in pivots:
                pivots[j] = x
                break
            y = pivots[j]
            x = [y[j] * s - x[j] * t for s, t in zip(x, y)]
            g = gcd(*x)
            if g:
                x = [s // g for s in x]
    return len(pivots)


def tail(a, p, j, t):
    return 2 * ((j + p) % a) + t


def dual_block(a, p, q, j, t, k, u):
    """The two contributions in the pair of off-diagonal cells (p,q),(q,p)."""
    cols = [{}, {}]
    for x, z, h in ((p, q, (-1) ** t), (q, p, (-1) ** u)):
        add(cols[0], (x, j, z, tail(a, q, k, u)), h)
        add(cols[1], (x, k, z, tail(a, p, j, t)), h)
    return cols


def raw_test():
    a = 2
    table, base, terminals, spares = edges(a)
    full = (1 << (base + 4)) - 1
    wanted = list(directions(a, terminals, spares))
    rows = []
    count = 0
    for w in product(range(a), range(a), range(a), range(2 * a)):
        adj = [dict() for _ in range(base + 4)]
        for ((i, x), (j, y)), weight in table.items():
            if (x is None or w[i - base] == x) and (y is None or w[j - base] == y):
                add(adj[i], j, weight)
                add(adj[j], i, weight)
        hf = evaluator(adj)
        assert hf(full) == 0
        row = []
        for (p, j, t), (q, k, u), terms in wanted:
            d = sum(scale * hf(full ^ remove) for remove, scale in terms)
            row.append(d)
            # Only on the two off-diagonal cells, compare to the predicted formula.
            if w[0] != w[2]:
                expected = 0
                if p < q:
                    left, right = dual_block(a, p, q, j, t, k, u)
                    # The only remaining hubs are 2,3 with edge 1. Each
                    # deletion contributes a factor -2 to the cross terms.
                    expected = 4 * ((p + 1) * left.get(w, 0) + (q + 1) * right.get(w, 0))
                assert d == expected, (w, p, q, j, t, k, u, d, expected)
        rows.append(row)
        count += hf.cache_info().misses
        hf.cache_clear()
    assert len(rows) == 32 and rank_integer(rows) == 32
    return base, len(table), count


def test_blocks(a):
    count = 0
    # Diagonal cells. First use even j, then eliminate the even row
    # in each odd-j column. The remaining words must be all a*(2a) labels.
    seen = set()
    for parity in range(2):
        for p, j, t in product(range(a), range(parity, a, 2), range(2)):
            if parity:
                assert (j - 1, tail(a, p, j, t)) in seen
            index = j, tail(a, p, j - parity, t)
            assert index not in seen
            seen.add(index)
    assert len(seen) == 2 * a**2
    # Off-diagonal cells. Verify the two separate Gram matrices exactly.
    for p, q in combinations(range(a), 2):
        gram = [defaultdict(int), defaultdict(int)]
        for j, t, k, u in product(range(a), range(2), range(a), range(2)):
            for block, col in zip(gram, dual_block(a, p, q, j, t, k, u)):
                for x, sx in col.items():
                    for y, sy in col.items():
                        block[x, y] += sx * sy
        for block in gram:
            assert all(v == (2 if x == y else 0) for (x, y), v in block.items())
            assert sum(x == y for x, y in block) == 4 * a**2
        count += 1
    return count


def test_digits():
    # Integer version of the rounding rule used for the port labels.
    cases = 0
    for n, d in product(range(3, 30), (2, 3, 5, 12, 23)):
        if n <= 5:
            group = [1] * n
        else:
            group = [n // 3 + (j < n % 3) for j in range(3)]
        a = 1
        for j, m in enumerate(group):
            assert n <= 5 * m and 7 * m <= 3 * n
            D = d**m
            ratio = 2 if j == 0 else 1
            width = 2 if j == 0 else 1
            b = width
            while ratio * b**4 < D:
                b += width
            assert ratio * (b - width) ** 4 < D <= ratio * b**4
            a *= b
        assert a % 2 == 0 and 2 * a**4 >= d**n
        cases += 1
    return cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    print("four-terminal gate sums", test_box())
    anc, nw, sub = raw_test()
    print("raw graph:", anc, "ancillas,", nw, "nonzero entries,", sub, "subproblems")
    print("32 zero amplitudes, 32 independent directions (exact integers)")
    print(sum(test_blocks(a) for a in (2, 4, 6, 8, 10)), "off-diagonal cell pairs")
    print(test_digits(), "rounding examples")
