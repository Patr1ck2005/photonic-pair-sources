"""One four-block verification covering every even n=12,...,100.
Standard library only. See Sections 5 to 8 of w-state.pdf.
"""

from fractions import Fraction as Q
from math import isqrt

M = 10**11
CUT = Q(183, 200)
HUB = Q(83, 100)


def check(test, *context):
    if not test:
        raise ArithmeticError(*context)


def down(v):
    check(isinstance(v, (int, Q)))
    return Q((v * M) // 1, M)


def up(v):
    return -down(-v)


def sqrt_lo(v):
    check(isinstance(v, (int, Q)) and v >= 0)
    return Q(isqrt(v * M**2 // 1), M)


def sqrt_hi(v):
    return sqrt_lo(v) + Q(1, M)


def power_lo(v, k):
    check(0 < v <= 1 and k >= 3)
    l, r = 0, M + 1
    while l + 1 < r:
        mid = (l + r) // 2
        if mid**k <= v * M**k:
            l = mid
        else:
            r = mid
    check(Q(l, M) ** k <= v < Q(r, M) ** k)
    return Q(l, M)


def mass(n, total, W, r):
    """Largest allowed sum of r entries, given mass and reciprocal cap."""
    D = total * W
    check(D >= n * n and 0 < r < n)
    return up((D - n * (n - 2 * r) + sqrt_hi((D - n * n) * (D - (n - 2 * r) ** 2))) / (2 * W))


def angle(n, U, J, c):
    """s_i <= c, sum s_i <= J. Return a lower bound for xi."""
    check(c > 0 and J >= 0)
    t0 = up(J / c)
    j = t0 // 1
    if j >= n:
        return 1 - 2 * c
    gains = []
    for t in (Q(1), Q(101, 100), Q(11, 10), Q(2), Q(5)):
        a = j * sqrt_lo(t - 1) + (n - j - 1) * sqrt_lo(t) + sqrt_lo(t - t0 + j)
        gains.append(1 + c * (a * a / U - 2 * t))
    return down(max(gains))


def residual(n, x, y, l, r):
    N = n - 1
    s = N - 1
    W = (N * N + 1) * y
    u = min(Q(1), mass(n, 2, W, 1))
    h = min(r, u)
    if n >= 16:
        h = min(h, (1 - Q(2, s)) / x)
    if l > h:
        return "mass", 0, l - h
    v = mass(n, 2, W, 2)
    check(h >= Q(2, n) and u >= Q(2, n))
    cf = up(u * u + (2 - u) ** 2 / N)
    cy = cf
    if W * h > n:
        cy = min(cy, up(2 * h - (n * h - 2) ** 2 / (W * h - n)))
    f = u
    if l > 0:
        check(2 * l >= v)
        inside = (2 - l) * (W - 1 / h) - N * N
        if inside < 0:
            return "other rows", 0, -inside
        f = min(
            f,
            up(
                1 / (W * l)
                + (N * sqrt_hi(h) + sqrt_hi(2 * (1 - l) * inside)) ** 2 / ((2 - h) ** 2 * W)
            ),
        )
    A = n - 4 + cf
    C = cy
    D = 2 - (cf + cy) / 2
    # The two PSD tests have coordinates (11,12*alpha), (1,-12*alpha).
    alpha = Q(6, 5) if n >= 16 and 10 * x < 7 else Q(1)
    a = Q(5, 2 * s)
    p = 6 * alpha / s
    cA = Q(-71, 48) + a - Q(50, 48 * s)
    cC = alpha**2 * (3 - Q(6, s))
    cD = -8 * alpha + p + 5 * alpha / s
    check(cD < 0 and 2 * min(cA, cC) >= cD and a < 1 and p < 4 * alpha)
    base = (
        Q(s * s, 2)
        + 2 * alpha * s
        + cA * A
        + cC * C
        + cD * D
        + (5 * s - 24 * alpha) ** 2 / (48 * N * s)
    )
    rad = x * alpha * (n / (s + 2 * alpha)) ** ((n % 4) // 2)
    target = Q(3 * (N - 1) * (N - 2) * (N + 1), 2 * N) * power_lo(rad, n // 4)
    p = 4 * alpha - p
    budget = up(base + (1 - a) * s * s + p * s - target)
    g = up(budget / ((1 - a) * s))
    if 2 * g >= s:
        return None
    zmin = Q(2, 2 * N + 1)
    lin = 1 + zmin - 2 * n / W
    check(lin > 0)
    for step in range(81):
        if n * g < s:
            return "spectral", step, Q(s, n) - g
        b = down(N - g - 1 / (N - g))
        check(b > 1)
        z = up(1 / (b + 1))
        k = up(g - 1 + (n - b) * z)
        check(k > 0 and z >= zmin)
        m = k + 2 - n * n / W
        J = up(2 * m / (lin + sqrt_lo(lin * lin + 4 * m / W)))
        check(J >= 0 and J**2 / W + lin * J >= m)
        cap = min(Q(1), up((k + z) / (2 * (1 + zmin - u))))
        xi = max(0, angle(n, W, J, Q(1)), angle(n, W, J, cap), 1 - J * h)
        if J <= 2 and 2 * h >= v:
            xi = max(xi, 1 - h - max(0, J - 1) * (v - h))
        if l > 0:
            peak = min(Q(1), up((k + z) / (2 * (1 + zmin - f))))
            xi = max(xi, 1 - peak * h - max(0, J - peak) * (v - l))
        y1 = sqrt_lo(s - g)
        y2 = sqrt_lo((N - 1) * (n * g - s))
        top = (y1 + y2) / N
        top_hi = top + Q(2, N * M)
        e = up(top_hi**2)
        e4 = up(top_hi**4 + (y1 + Q(1, M) - top) ** 4 / (N - 1) ** 3)
        check(s - g >= e and y1 + Q(1, M) >= top)
        g1 = up(
            (budget + (1 - a) * e4 + p * (e - (s - g - e) * xi)) / ((1 - a) * (2 * s - g) + p)
        )
        if g1 >= g:
            return None
        g = g1
    return None


def cover(n, x, y, l, r, depth=0):
    value = residual(n, x, y, l, r)
    if value:
        yield depth, value
        return
    check(depth < 26, "unresolved", n, x, y, l, r)
    if not l or r - l < 2 * (y - x):
        m = (x + y) / 2
        yield from cover(n, x, m, l, r, depth + 1)
        yield from cover(n, m, y, l, r, depth + 1)
    else:
        m = (l + r) / 2
        yield from cover(n, x, y, l, m, depth + 1)
        yield from cover(n, x, y, m, r, depth + 1)


def core(n, x, y, parts=300):
    N = n - 1
    q = (N - 1) // 2
    W = (N * N + 1) * y - 1
    v = HUB * x
    check((1 - Q(3, 10 * q)) ** q < v)
    check(parts % 10 == 0)
    scores = []
    for j in range(parts * 3 // 10):
        d, h = Q(j, parts), Q(j + 1, parts)
        if (1 + h) * W < N * N or (1 - d / q) ** q < v:
            continue
        t = 1 - h / q
        a = Q(N * (N - 1), 2 * (N - 2))
        b = N * (N / t - N + 1) / (N - 2) ** 2
        f = mass(N, 1 + h, W, 1)
        B = max(Q(1), (N * (N - 3 + 2 * f) / ((N - 1) * (N - 2))) ** q)
        small = (1 - t**q) / h
        slope = (a + b) * h / t
        tax = (-a * h * small + b * (B - 1) + 2 * B / (N - 2)) / t
        if not d:
            check(2 * slope < 1)
            margin = small / 2 - slope * small - tax
        else:
            high = (1 - v) / d
            if high < small:
                continue
            mid = max(small, min(high, 2 * (1 - x) / d))
            margin = min(
                max(w / 2, w - (1 - x) / d) - slope * w - tax for w in (small, mid, high)
            )
        check(margin > 0, "root criterion", n, x, y, d, h, margin)
        scores.append(down(margin))
    return len(scores), min(scores)


def one_root(n):
    # Strong-row test (23) and outside mass bound (44).
    N = n - 1
    s = n - 2
    q = s // 2
    theta = 1 - Q(2, s)
    d = (1 - theta) / theta
    r = 1 - d / q
    f = min(Q(1), mass(N, 1 + d, N * N, 1))
    B = max(Q(1), (N * (N - 3 + 2 * f) / ((N - 1) * (N - 2))) ** q)
    a = Q(N * s, 2 * (N - 2)) * (1 - theta)
    b = N * (N / r - N + 1) * (B - theta) / (N - 2) ** 2 + 2 * B / (N - 2)
    ratio = (a + b) ** 2 / (4 * a * (1 - d / 2) * r)
    check(r > 0 and 0 < d < 1 and 2 * ratio < 1, n, ratio)
    return up(ratio)


def verify():
    for start, stop in [(12, 14), (14, 16), (16, 102)]:
        sizes = range(start, stop, 2)
        cells = []
        endgame = []
        for n in sizes:
            e = Q(n * n, 2 * ((n - 1) ** 2 + 1))
            if n >= 16:
                domains = [(e, Q(1), Q(0), Q(1))]
                endgame.append(one_root(n))
            else:
                domains = [(e, Q(1), Q(0), HUB), (e, CUT, HUB, Q(1))]
                for x, y in [(CUT, Q(37, 40)), (Q(37, 40), Q(1))]:
                    print(n, "core", x, y, *core(n, x, y), flush=True)
            for domain in domains:
                done = list(cover(n, *domain))
                check(sum(Q(1, 2**d) for d, _ in done) == 1)
                cells.extend(done)
        print(
            start,
            stop - 2,
            "sites",
            len(sizes),
            "cells",
            len(cells),
            "depth",
            max(d for d, _ in cells),
            "updates",
            max(v[1] for d, v in cells),
            flush=True,
        )
        for why in sorted({v[0] for d, v in cells}):
            margins = [v[2] for d, v in cells if v[0] == why]
            print("  ", why, len(margins), "min", min(margins), flush=True)
        if endgame:
            print("  largest endgame ratio", max(endgame), flush=True)


if __name__ == "__main__":
    verify()
