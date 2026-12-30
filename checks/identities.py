"""Exact algebra behind the rate, four-site expansion and certificate targets.

The Gram certificates themselves are checked separately. All divisions in
this file are rational. Named equations refer to w-state.pdf.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, prod


def check(p, *message):
    if not p:
        raise ArithmeticError(*message)


def pairings(sites):
    if not sites:
        yield ()
    else:
        for j in range(1, len(sites)):
            for rest in pairings(sites[1:j] + sites[j + 1 :]):
                yield ((sites[0], sites[j]),) + rest


def root_graph(n):
    """Enumerate matching products with the common factor 1/sqrt(G) suppressed."""
    N, m = n - 1, n // 2
    G = N * N + 1
    # Each table lists a word mask and an integer numerator. Exciting
    # site i gives bit i. Each matching has exactly one nonunit denominator.
    pairs = {
        (i, j): [(1, 1), (1 << j, N)] if i == 0 else [(0, 1)]
        for i, j in combinations(range(n), 2)
    }
    strength = sum(
        Q(sum(v * v for _, v in terms), G if i == 0 else 1) for (i, j), terms in pairs.items()
    )
    check(strength == m * N)
    output = Counter()
    for matching in pairings(tuple(range(n))):
        for terms in product(*(pairs[e] for e in matching)):
            output[sum(k for k, _ in terms)] += prod(v for _, v in terms)
    count = factorial(n) // (2**m * factorial(m))
    check(output == {1 << j: count for j in range(n)})
    return sum(x * x for x in output.values()) / strength**m / G


def six():
    # Three points suffice for each quadratic in T or b.
    a = Q(81, 260)

    def g(t):
        return Q(52, 15) * (t - a) ** 2 + Q(3, 10) * (t - a)

    def one(t):
        return Q(13, 30) * t - Q(27, 200)

    def two(t):
        return Q(137, 150) * t - Q(303, 1000)

    mid = Q(7, 20)
    check(
        g(a) == one(a) == 0 and g(mid) == one(mid) == two(mid) and g(Q(9, 20)) == two(Q(9, 20))
    )
    for b in [Q(0), Q(1), Q(2)]:
        bound = Q(13, 4) * b + Q(9, 52)
        check(bound**2 - 9 * b * b - 5 * a * b == (Q(5, 4) * b - Q(9, 52)) ** 2)
        check((13 * b * b + 5 * a * b + 4 * b * bound) / 25 == Q(3, 10) * g(a + b))
        check(9000 * one(b) + 1 == 3900 * b - 1214)
        check(3000 * two(b) == 2740 * b - 909)


def target(n, z0):
    """Derive the six coefficients used by the two larger Gram certificates."""
    m = n // 2
    N, q = n - 1, m - 1
    h = N * q * n
    a = Q(2, N)
    u = Q((N - 1) * (3 * N - 1), 4)
    v = Q(N * (N - 1) ** 2, 8)

    def H(z):
        return h * v * (z + 2 * N + 1) / ((z + 1) * (z + N) ** 2)

    # After clearing the three linear factors, both polynomials in z have
    # degree at most seven, so eight exact specializations prove equality.
    for i in range(8):
        z = Q(i)
        x = (z * z - 1) / h
        check(z - 1 - u * x + v * x * x == x * (x - a) ** 2 * H(z))
    z = Q(z0)
    B = H(z) * (1 / (z + 2 * N + 1) - 1 / (z + 1) - 2 / (z + N)) * h / (2 * z)
    A = H(z) - B * (z * z - 1) / h
    K = Q(N * prod(range(1, N, 2)) ** 2, (N * q) ** q)
    linear = u + A * a * a
    # Sum b_i=2 sigma. The final two coefficients multiply sigma T and sum b_i rho_i.
    return (
        2 * n - (N * N + 1) + 4 * linear,
        2 * (-v + B * a * a - 2 * A * a),
        2 * (A - 2 * B * a),
        2 * B,
        -2 / K,
        -h / K,
    )


def four_site_identity():
    """Coefficient proof of (25). Each term uses at most four distinct sites."""
    V = tuple(range(4))
    edges = list(combinations(V, 2))
    forms = list(pairings(V))
    residual = Counter()

    def add(c, a, b):
        residual[tuple(sorted(a)), tuple(sorted(b))] += c

    def edge(i, j):
        return min(i, j), max(i, j)

    for x, y in product(forms, repeat=2):
        add(4, x, y)
    for e, f in product(edges, repeat=2):
        # Unordered edges give factors 2 and 2 for the full matrix norm.
        coeff = -2 + 4 * len(set(e).intersection(f)) - 4 * int(e == f)
        add(coeff, (e, f), (e, f))
    for i, j, k, l in product(V, repeat=4):
        if len({i, k}.intersection({j, l})) == 0:
            add(-1, (edge(i, j), edge(k, l)), (edge(k, j), edge(i, l)))
    check(all(v == 0 for v in residual.values()), "four-site expansion")
    return len(residual)


if __name__ == "__main__":
    rates = [root_graph(n) for n in (4, 6, 8, 10, 12)]
    check(rates == [Q(1, 10), Q(1, 65), Q(9, 3136), Q(49, 83025), Q(3675, 28579232)])
    print("rates, 4 to 12:", *rates)
    six()
    check(tuple(25 * x for x in target(8, 5)) == (3830, -9835, 26950, -29155, -294, -24696))
    check(
        target(10, 7)
        == (
            Q(1807, 7),
            -Q(5778, 7),
            Q(152685, 56),
            -Q(200475, 56),
            -Q(41472, 1225),
            -Q(1492992, 245),
        )
    )
    print("six-site parabolas and both polynomial targets verified")
    print("quartic expansion:", four_site_identity(), "monomial pairs on four labels")
