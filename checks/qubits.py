"""Checks for the quadratic and four-qubit constructions. Standard library only.

The Boolean word mask uses bit i for site i.  A table indexed by i<j lists
amplitudes for 00,10,01,11 (the first bit is site i). The function quadratic
constructs a table for general small n by iteration. The integer, rational
and symbolic checks below do not depend on a convergence tolerance.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import sqrt
from random import Random


def e(i, j):
    return (i, j) if i < j else (j, i)


def matchings(I):
    if not I:
        yield ()
        return
    i = I[0]
    for t, j in enumerate(I[1:], 1):
        for tail in matchings(I[1:t] + I[t + 1 :]):
            yield ((i, j),) + tail


def exhaustive(n, table):
    """Independent matching enumerator. No normalized deletion ratios."""
    v = [0] * (1 << n)
    for m in matchings(list(range(n))):
        p = [(0, 1)]
        for i, j in m:
            op = zip((0, 1 << i, 1 << j, (1 << i) + (1 << j)), table[i, j])
            p = [(w | u, f * x) for u, x in op if x for w, f in p]
        for w, f in p:
            v[w] += f
    return v


def linear(C, I, rhs):
    rows = [[C[e(i, j)] if i != j else 0 for j in I] + [rhs[i]] for i in I]
    for t in range(len(I)):
        k = max(range(t, len(I)), key=lambda j: abs(rows[j][t]))
        rows[k], rows[t] = rows[t], rows[k]
        u = rows[t][t]
        if not u:
            raise ValueError("singular deletion matrix")
        rows[t] = [x / u for x in rows[t]]
        for j in range(len(I)):
            if j != t:
                v = rows[j][t]
                rows[j] = [x - v * y for x, y in zip(rows[j], rows[t])]
    return dict(zip(I, (row[-1] for row in rows)))


def stars(a, y, b, A, C, beta, eps, ell):
    """The two distinguished sites are 0 and 1. Return the unscaled graph."""
    I = list(range(2, len(y)))
    u = linear(C, I, {i: eps * y[i] for i in I})
    r = linear(C, I, {i: eps * b[0, i] for i in I})
    Cs = {i: eps * b[1, i] / beta[i] for i in I}
    s = linear(C, I, Cs)
    E = {edge: (x, 0, 0, 0) for edge, x in A.items()}
    for i in I:
        E[0, i] = (u[i], r[i], beta[i], ell.get(i, 0))
        E[1, i] = (0, s[i], 1, 0)
    E[0, 1] = (
        eps * a,
        eps * y[0],
        eps * y[1] - sum(u[i] * Cs[i] for i in I),
        eps * b[0, 1] - sum(r[i] * Cs[i] for i in I),
    )
    return E


def minors(I, A):
    @lru_cache(None)
    def haf(T):
        if not T:
            return 1
        return sum(A[T[0], j] * haf(T[1:k] + T[k + 1 :]) for k, j in enumerate(T[1:], 1))

    H = haf(tuple(I))
    return H, {ij: haf(tuple(i for i in I if i not in ij)) / H for ij in A}


def quadratic(a, y, b, extra=0):
    """Output a graph for constant a, list y, double dictionary b, extra mass.

    n=len(y) is even and >=4. Indices in b are increasing pairs. For modest
    scales and n only. Halve epsilon if the local iteration fails. The
    tolerance and this finite cap are numerical choices, not a proof.
    """
    n = len(y)
    if n < 4 or n % 2 or extra < 0:
        raise ValueError("need even n>=4 and nonnegative extra mass")
    b = {ij: b.get(ij, 0) for ij in combinations(range(n), 2)}
    I = list(range(2, n))
    P = {(i, j): int((i ^ 1) == j) for i, j in combinations(I, 2)}
    eps = 0.25 / max([1] + [abs(x) for x in b.values()])
    for trial in range(25):
        beta = {}
        for i in I[::2]:
            beta[i] = i // 2
            beta[i + 1] = eps * b[i, i + 1] - beta[i]
        C = {ij: (1 if x else eps * b[ij] / (beta[ij[0]] + beta[ij[1]])) for ij, x in P.items()}
        A = dict(P)
        for _ in range(40):
            H, G = minors(I, A)
            delta = {ij: C[ij] - G[ij] for ij in A}
            residual = max(abs(x) for x in delta.values())
            if residual <= 5e-15:
                norm2 = abs(eps * b[1, 2] / beta[2]) ** 2 + sum(
                    abs(C[2, i]) ** 2 for i in I[1:]
                )
                E = stars(a, y, b, A, C, beta, eps, {2: eps * sqrt(extra / norm2)})
                for ij in E:
                    if 0 in ij:
                        E[ij] = tuple(x / (eps * H) for x in E[ij])
                return E
            if residual > 0.6:
                break
            A = {
                (i, j): x + (-delta[i, j] if P[i, j] else delta[e(i ^ 1, j ^ 1)])
                for (i, j), x in A.items()
            }
        eps /= 2
    raise ArithmeticError("use higher precision or a smaller starting step")


def derivative():
    checks = 0
    for m in (2, 4, 6, 8, 10):
        I = list(range(m))
        pairs = list(combinations(I, 2))

        def remaining(removed):
            return int(all((i in removed) == (i + 1 in removed) for i in I[::2]))

        for i, j in pairs:
            for k, l in pairs:
                omit = {i, j, k, l}
                second = remaining(omit) if len(omit) == 4 else 0
                val = second - remaining({i, j}) * remaining({k, l})
                pred = (-1 if j == (i ^ 1) else 1) * int(e(i ^ 1, j ^ 1) == (k, l))
                assert val == pred
                checks += 1
    return checks


def rational_graphs():
    # Generate A first, then normalize the matched entries of G by scaling
    # one endpoint of each matched edge. This reverses the analytic inverse step.
    rng = Random(922)
    count = 0
    for n in (4, 6, 8):
        I = list(range(2, n))
        for z in range(6):
            A = {
                (i, j): Q(1) if (i ^ 1) == j else Q(0) if z == 0 else Q(rng.randint(-3, 3), 23)
                for i, j in combinations(I, 2)
            }
            H, C = minors(I, A)
            scale = {i: C[i, i + 1] if i % 2 == 0 else Q(1) for i in I}
            A = {(i, j): x * scale[i] * scale[j] for (i, j), x in A.items()}
            H, C = minors(I, A)
            assert all(C[i, i + 1] == 1 for i in I[::2])
            eps = Q(1, 7)
            beta = {
                i: Q(i // 2) if i % 2 == 0 else -Q(i // 2) + eps * Q((i + z) % 4, 3) for i in I
            }
            a = Q(-1, 9)
            y = [Q(3 - i, 7) for i in range(n)]
            b = {
                (i, j): C[i, j] * (beta[i] + beta[j]) / eps if i >= 2 else Q(i - 3 * j, 11)
                for i, j in combinations(range(n), 2)
            }
            ell = Q(z, 17)
            E = stars(a, y, b, A, C, beta, eps, {2: ell})
            v = exhaustive(n, E)
            assert all(type(x) in (int, Q) for x in v)
            ref = [0] * (1 << n)
            ref[0] = a
            for i, x in enumerate(y):
                ref[1 << i] = x
            for (i, j), x in b.items():
                ref[(1 << i) | (1 << j)] = x
            for j in I[1:]:
                ref[5 | (1 << j)] = ell * C[2, j] / eps
            ref[7] = ell * b[1, 2] / beta[2]
            assert v == [x * eps * H for x in ref]
            count += 1
    return count


def four_normal():
    # All operations inside Q[x]/(B x^2+(c^2-b^2-AB)x+A b^2), including
    # double roots. No numerical square root or choice of branch.
    count = repeated = 0
    for a, b, c, d in product((1, 2, 3), (1, 2, -3), (1, -2, 3), (0, 1, 2)):
        a, b, c, d = map(Q, (a, b, c, d))
        h = next(Q(v) for v in range(1, 5) if v != a and d * d != a * v) if d else Q(0)
        k = d * d / h if h else Q(0)
        A, B = a - h, a - k
        P, R = (A * B + b * b - c * c) / B, -A * b * b / B
        repeated += int(P * P + 4 * R == 0)

        def mul(x, y):
            r, s = x
            u, v = y
            return (r * u + R * s * v, r * v + s * u + P * s * v)

        def plus(x, y):
            return (x[0] + y[0], x[1] + y[1])

        zero = (Q(0), Q(0))
        z = (Q(0), Q(1))
        # b^2/z = -B(z-P)/A since z^2-Pz=R.
        v = (B * P / A, -B / A)
        rectangles = [
            (z, (b, 0), v),
            ((A, -1), (c, 0), (B - v[0], -v[1])),
            ((h, 0), (d, 0), (k, 0)),
        ]
        totals = [zero for _ in range(16)]
        for pair, (x, f, y) in zip((3, 5, 9), rectangles):
            assert mul(x, y) == mul(f, f)
            for bits, term in ((0, x), (pair, f), (15 ^ pair, f), (15, y)):
                totals[bits] = plus(totals[bits], term)
        assert totals[0] == totals[15] == (a, 0)
        for bits, f in zip((3, 5, 9), (b, c, d)):
            assert totals[bits] == totals[15 ^ bits] == (f, 0)
        assert all(t == zero for i, t in enumerate(totals) if bin(i).count("1") % 2)
        count += 1
    return count, repeated


def matrix_tests():
    # Four Bell vectors before normalization, using exact Gaussian integers.
    E = [(1, 0, 0, 1), (1j, 0, 0, -1j), (0, 1j, 1j, 0), (0, 1, -1, 0)]

    def g(x, y):
        return x[0] * y[3] + x[3] * y[0] - x[1] * y[2] - x[2] * y[1]

    for i, x in enumerate(E):
        for j, y in enumerate(E):
            assert g(x, y) == 2 * int(i == j)
        assert all(x[j] * x[k] == x[3 - j] * x[3 - k] for j in range(4) for k in range(4))

    # T is expressed between product bases.  Check both incidence conditions,
    # including T v = 0, using singular tensors in different local bases.
    rng = Random(313)

    def kron(a, b):
        return [u * v for u in a for v in b]

    def parallel(a, b):
        return all(a[i] * b[j] == a[j] * b[i] for i, j in combinations(range(4), 2))

    ntest = 0
    for mode in range(3):
        for _ in range(20):

            def frame():
                x, y = rng.randint(-2, 2), rng.randint(-3, 3)
                return [(1, x), (y, 1 + x * y)]

            F = [frame() for i in range(4)]
            a = kron(F[0][0], F[1][0])
            b = kron(F[2][0], F[3][0])
            M = [[0] * 4 for _ in range(4)]
            for t in product((0, 1), repeat=4):
                if sum(t) > 2:
                    continue
                c = rng.randrange(-3, 4)
                if t[2] == t[3] == 1:
                    c = int(mode == 0)
                if t[0] == t[1] == 1:
                    c = int(mode != 2)
                x, y, z, w = [V[i] for V, i in zip(F, t)]
                for j, u in enumerate(kron(x, y)):
                    for k, v in enumerate(kron(z, w)):
                        M[j][k] += c * u * v
            Tb = [g(row, b) for row in M]
            Ta = [g(col, a) for col in zip(*M)]
            assert g(a, a) == g(b, b) == 0 and parallel(Tb, a) and parallel(Ta, b)
            assert any(Tb) == (mode == 0) and any(Ta) == (mode != 2)
            ntest += 1
    return ntest


def numerical():
    rng = Random(514)
    count = 0
    err = 0.0
    for n in (4, 6, 8, 10):
        for run in range(10):

            def val():
                return rng.randint(-6, 6) + (1j * rng.randint(-5, 5) if run % 2 else 0)

            a = val()
            y = [val() for _ in range(n)]
            b = {
                ij: (val() if rng.randrange(3) or run > 2 else 0)
                for ij in combinations(range(n), 2)
            }
            if run in (0, 9):
                b = dict.fromkeys(b, 0)
            q = run if run % 3 else 0
            E = quadratic(a, y, b, q)
            v = exhaustive(n, E)
            ref = {0: a}
            ref.update({1 << i: x for i, x in enumerate(y)})
            ref.update({(1 << i) | (1 << j): x for (i, j), x in b.items()})
            err = max(
                err,
                max(abs(v[w] - t) for w, t in ref.items()),
                abs(sum(abs(t) ** 2 for w, t in enumerate(v) if w not in ref) - q),
            )
            assert not any(t for w, t in enumerate(v) if bin(w).count("1") > 3)
            assert err < 1e-9
            count += 1
    return count, err


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    print(derivative(), "Jacobian entries,", rational_graphs(), "rational tables")
    print("quadratic-algebra cases, including repeated roots", four_normal())
    print("Bell Gram matrix and", matrix_tests(), "product-incidence checks")
    count, error = numerical()
    print(count, "numerical graphs, largest residual", format(error, ".3g"))
