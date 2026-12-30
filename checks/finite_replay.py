"""Check the interval cover of Sections 5 to 8 without the search code.

Only the shapes of binary trees are read. Every inequality and endpoint is
recomputed. This replay uses binary enclosures, the uncollected four-site
expression, the exact diagonal shift, and a quadratic spectral step.
"""

from fractions import Fraction as R
from math import isqrt, comb
from pathlib import Path

UNIT = 1 << 48


def require(test, *detail):
    if not test:
        raise ArithmeticError(*detail)


def ceil_grid(x):
    """Round a rational upward to the nearest multiple of 2^-48."""
    require(isinstance(x, (int, R)))
    return R(-((-x * UNIT) // 1), UNIT)


def root_bounds(value, degree=2):
    """Find a certified binary bracket. No floating-point estimates."""
    require(isinstance(value, (int, R)) and value >= 0)
    a, b = value.numerator, value.denominator
    target = a * (UNIT**degree)
    if degree == 2:
        low = isqrt(target // b)
    else:
        low, high = 0, 1
        while b * high**degree <= target:
            high *= 2
        while high - low > 1:
            mid = (low + high) // 2
            if b * mid**degree > target:
                high = mid
            else:
                low = mid
    require(b * low**degree <= target < b * (low + 1) ** degree)
    return R(low, UNIT), R(low + 1, UNIT)


def mass(k, total, cap, count=1):
    # Cap times v^2 - middle times v + count^2 times total <= 0.
    require(cap * total >= k * k and cap > 0)
    middle = cap * total - k * (k - 2 * count)
    disc = middle**2 - 4 * cap * total * count**2
    bound = ceil_grid((middle + root_bounds(disc)[1]) / (2 * cap))
    require(
        2 * cap * bound >= middle and cap * bound**2 - middle * bound + count**2 * total >= 0
    )
    return bound


def square_mass(n, cap, h):
    # Sum (a_i-b)^2 <= h sum (a_i-b)^2/a_i, using a rational b.
    require(h * n >= 2)
    b = (h * n - 2) / (h * cap - n) if h * cap > n else R(0)
    return ceil_grid(2 * h * (1 - n * b) + 4 * b + b * b * (h * cap - n))


def row_bound(n, cap, left, high, upper):
    # Formula (41), used only when a positive lower bound for t is supplied.
    rad = (2 - left) * (cap - 1 / high) - (n - 1) ** 2
    if rad < 0:
        return None
    top = (n - 1) * root_bounds(high)[1] + root_bounds(2 * (1 - left) * rad)[1]
    return min(upper, ceil_grid(1 / (cap * left) + top**2 / (cap * (2 - high) ** 2)))


def deficit(n, x, cap, u, h):
    """Reassemble (26) with both Gram tests and the projection (28)."""
    s = n - 2
    alpha = R(1) if n in (12, 14) or x >= R(7, 10) else R(6, 5)
    a = R(5, 2 * s)
    p = alpha * 6 / s
    require(-8 * alpha + p + 5 * alpha / s < 0)
    require(-R(71, 48) + a - R(50, 48 * s) + 4 * alpha - p / 2 - 5 * alpha / (2 * s) > 0)
    f = square_mass(n, cap, u)
    y = min(f, square_mass(n, cap, h))
    A, C, D = n - 4 + f, y, 2 - (f + y) / 2
    # Evaluate the uncollected upper estimate at P=s^2, X=s.
    raw = R(s * s, 2) + 2 * alpha * s - 4 * A - 8 * alpha * D + s * s + 4 * alpha * s
    gram = (121 * A + 144 * alpha**2 * C) / 48 - a * (s * s - A) - p * (s - D)
    r_sq = 25 * A + 144 * alpha**2 * C - 120 * alpha * D
    projected = (2 * r_sq / s - (5 * s - 24 * alpha) ** 2 / ((n - 1) * s)) / 48
    rad = alpha * x
    if n % 4:
        rad *= n / (s + 2 * alpha)
    lower = R(36 * comb(n, 4), (n - 1) ** 2) * root_bounds(rad, n // 4)[0]
    return ceil_grid(raw + gram - projected - lower), 1 - a, 4 * alpha - p


def shift(n, gamma):
    # z+1/z=n-gamma. Use the root in (0,1).
    v = n - gamma
    a, b = root_bounds(v * v - 4)
    require(v > 2 and 2 / (v + a) < R(1, 2))
    return 2 / (v + b), 2 / (v + a)


def fourth(n, g):
    """A dual quadratic majorant, valid also at rounded interpolation points."""
    s, N = n - 2, n - 1
    L, U = root_bounds(s - g)
    top = ceil_grid((U + root_bounds((N - 1) * (n * g - s))[1]) / N)
    t = max(0, (L - top) / (N - 1))
    # (z-top)(z-t)^2(z+top+2t) <= 0 on [0, top].
    bound = (
        (top**2 + 2 * top * t + 3 * t**2) * g
        - 2 * t * (top + t) ** 2 * L
        + N * top * t * t * (top + 2 * t)
    )
    return ceil_grid(top**2), ceil_grid(bound)


def loss(n, cap, J, c):
    """Control the overlap by the extremal vector under the coordinate cap."""
    require(c > 0 and J >= 0)
    count = J // c
    best = 1 - 2 * c
    if count >= n:
        return best
    # The comparison vector has 'count' entries c, one remainder, then zeros.
    rest = J - count * c
    require(0 <= rest < c)
    for v in (R(1), R(101, 100), R(11, 10), R(2), R(5)):
        norm = (
            count * root_bounds(c * (v - 1))[0]
            + root_bounds(c * v - rest)[0]
            + (n - 1 - count) * root_bounds(c * v)[0]
        )
        best = max(best, 1 + norm * norm / cap - 2 * c * v)
    return best


def check_leaf(n, x, y, l, r):
    s = n - 2
    cap = ((n - 1) ** 2 + 1) * y
    u = min(R(1), mass(n, 2, cap))
    h = min(r, u)
    if n > 14:
        h = min(h, R(s - 2, s) / x)
    if l > h:
        return 0
    pair = mass(n, 2, cap, 2)
    peak = u
    if l:
        peak = row_bound(n, cap, l, h, u)
        if peak is None:
            return 0
        require(2 * l >= pair)
    B, rho, nu = deficit(n, x, cap, u, h)
    require(0 < rho < 1 and nu > 0)
    floor = R(s, n)
    z0 = shift(n, floor)[0]
    g = ceil_grid(B / (rho * s))
    for step in range(100):
        if g < floor:
            return step + 1
        require(g * 2 < s, "initial bound", n, x, y, g)
        z = shift(n, g)[1]
        tau = ceil_grid(g - 2 + (n + 1) * z)
        require(tau >= 0)
        # Solve (38) in J using the larger root, then check its side.
        b = cap * (1 + z0) - 2 * n
        a = cap * (tau + 2) - n * n
        if a < 0 and b >= 0:
            return step + 1
        J = ceil_grid((root_bounds(b * b + 4 * a)[1] - b) / 2)
        require(J >= 0 and 2 * J + b >= 0 and J * (J + b) >= a)

        def coordinate(maxrow):
            return min(R(1), ceil_grid((tau + z) / (2 * (1 + z0 - maxrow))))

        c = coordinate(u)
        xi = max(0, 1 - J * h, loss(n, cap, J, R(1)), loss(n, cap, J, c))
        if J <= 2:
            xi = max(xi, 1 - h - max(J - 1, 0) * (pair - h))
        if l:
            co = coordinate(peak)
            xi = max(xi, 1 - co * h - max(J - co, 0) * (pair - l))
        if xi > 1:
            return step + 1
        xi = -ceil_grid(-xi)
        e, e4 = fourth(n, g)
        require(s - g - e >= 0)
        # Keep gamma^2. A feasible gamma must satisfy
        # -rho gamma^2 + linear gamma - cost <= 0 on [s/n,g].
        linear = 2 * rho * s + nu * (1 - xi)
        cost = B + rho * e4 + nu * (e - (s - e) * xi)
        require(linear > 2 * rho * g)
        if floor * (linear - rho * floor) > cost:
            return step + 1
        require(g * (linear - rho * g) > cost, "no improvement", n, x, y, g)
        disc = linear * linear - 4 * rho * cost
        updated = ceil_grid((linear - root_bounds(disc)[0]) / (2 * rho))
        require(updated < g and updated * (linear - rho * updated) >= cost, "root")
        g = updated
    raise ValueError("step limit")


def core_limit(n, H, y):
    N = n - 1
    cap = (N * N + 1) * y - 1
    if (1 + H) * cap < N * N:
        return None
    u = min(R(1), mass(N, 1 + H, cap))
    # Ground strength after removing two sites, divided by remaining edge count.
    q = (N - 1) // 2
    return max(R(1), (N * (q - 1 + u) / comb(N - 1, 2)) ** q)


def core(n):
    N = n - 1
    q = (N - 1) // 2
    A = R(N * (N - 1), 2 * (N - 2))
    if n > 14:
        target = 1 - R(1, q)
        d = 1 / target - 1
        r = 1 - d / q
        require(0 < d < 1 and r > 0)
        c = core_limit(n, d, R(1))
        # Strict negativity of the quadratic discriminant proves (23).
        b = N * (1 + N * d / (q * r)) / (N - 2) ** 2
        w = A * (1 - target) + b * (c - target) + 2 * c / (N - 2)
        require(w * w < A * (1 - target) * (2 - d) * r, "strong-row test", n)
        return 1
    # A separate, finer cover of (45). We evaluate the two affine
    # branches directly instead of assembling their slopes except at L=0.
    cuts = [R(183, 200), R(37, 40), R(19, 20), R(39, 40), R(1)]
    tested = 0
    for x, y in zip(cuts, cuts[1:]):
        minimum = x * R(83, 100)
        require((1 - R(3, 10 * q)) ** q < minimum)
        for j in range(180):
            L, H = R(j, 600), R(j + 1, 600)
            c = core_limit(n, H, y)
            if c is None or (1 - L / q) ** q < minimum:
                continue
            r = 1 - H / q
            b = N * (1 + N * H / (q * r)) / (N - 2) ** 2
            lo = sum(r**i for i in range(q)) / q

            def right(w):
                return (A * H * (w - lo) + b * (c - 1 + H * w) + 2 * c / (N - 2)) / r

            if L:
                hi = (1 - minimum) / L
                if hi < lo:
                    continue
                kink = 2 * (1 - x) / L
                for w in (lo, hi, kink):
                    if lo <= w <= hi:
                        require(right(w) < max(w / 2, w - (1 - x) / L), n, x, y, L, w)
            else:
                require(right(lo) < lo / 2 and right(lo + 2) - right(lo) < 1)
            tested += 1
    return tested


def tree(n, word, box):
    tokens = iter(word)
    result = []

    def read(x, y, l, r):
        t = next(tokens)
        if t == ".":
            result.append(check_leaf(n, x, y, l, r))
        elif t == "E":
            m = (x + y) / 2
            read(x, m, l, r)
            read(m, y, l, r)
        elif t == "T":
            m = (l + r) / 2
            read(x, y, l, m)
            read(x, y, m, r)
        else:
            raise ValueError("tree symbol")

    read(*box)
    require(next(tokens, None) is None and result, "unused symbols")
    return result


def main():
    data = Path(__file__).with_name("cover.txt").read_text(encoding="ascii").splitlines()
    require(len(data) == 45)
    all_steps = []
    tests = []
    for n, line in zip(range(12, 102, 2), data):
        label, *rows = line.split()
        x = R(n**2, 2 * ((n - 1) ** 2 + 1))
        if n in (12, 14):
            boxes = [(x, R(1), R(0), R(83, 100)), (x, R(183, 200), R(83, 100), R(1))]
        else:
            boxes = [(x, R(1), R(0), R(1))]
        require(label == str(n) and len(rows) == len(boxes))
        for word, box in zip(rows, boxes):
            all_steps.extend(tree(n, word, box))
        tests.append(core(n))
    require(len(all_steps) == 1572)
    print(
        "binary replay:",
        len(all_steps),
        "leaves,",
        sum(all_steps),
        "spectral bounds, maximum",
        max(all_steps),
    )
    print(
        "strong-row replay:",
        tests[0],
        tests[1],
        "small intervals and",
        sum(tests[2:]),
        "larger sizes, all strict",
    )


if __name__ == "__main__":
    main()
