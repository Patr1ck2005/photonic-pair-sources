"""Hand-checkable implications in Section 9 of w-state.pdf. All decimals become rationals.
The proof itself needs no computation or subdivision of an interval.
"""

from fractions import Fraction
from collections import Counter

totals = Counter()


def F(s):
    if isinstance(s, float):
        raise TypeError("pass the written decimal as a string")
    return Fraction(s)


def le(left, right, ref):
    if isinstance(left, float) or isinstance(right, float) or left > right:
        raise ArithmeticError(ref, left, right)
    totals[ref] += 1


x = F("0.01")
le((8 + 7 * x + 37 * x * x) / (1 - F("2.25") * x), F("8.3"), "start")
le(1 / (1 - F("7.3") * x), F("1.08"), "start")

for a, b in [("8.3", "4.1"), ("4.1", "2.4"), ("2.4", "2")]:
    g = F(a)
    k = (g - 1 + (g + F("0.011")) * F("0.0108") + F("0.0002")) / F("0.96")
    u = (
        F(9) / 8
        + (F("7.37") + (F("4.5") + 2 * g) * g + 2 * (6 + 8 * g) + 32 * k + F("0.16")) / 200
    )
    le(u, F(b), "bootstrap")

le(1 / (1 - F("1.08") * x * x), F("1.01"), "7")
le(1 / (1 - 4 * x), F("1.05"), "7")
le(((2 + F("1.01") * x) * F("1.01") + 2 * x) / (1 - 4 * x), F("2.15"), "7")
le(F("1.88"), 2 - 11 * x, "7")
le(3 + (10 + 26 * x) * x / 2, F("3.06"), "7")
le((-F("1.5") + 53 * x) / 2, -F("0.45"), "7")
le(F("15.5") * x / 2, F("0.08"), "7")

le(-F("0.45") + (F("7.52") * F("2.15") + F("3.76")) * x, -F("0.25"), "8")
le(F("7.52") * x * F("1.05"), F("0.079"), "8")
le(F("1.18") / (F("0.92") - F("0.079")), F("1.41"), "8")
le(F("1.05") * F("0.41"), F("0.44"), "8")
le(4 * x * F("0.44"), 1 - F("0.982"), "8")
le((4 * F("2.15") + 2) * x, F("0.106"), "8")
le((1 - F("0.982")) / (1 - 4 * x), F("0.019"), "8")
le(F("0.106") / (1 - 4 * x), F("0.111"), "8")

le((1 + F("1.01") * x) * F("1.01"), F("1.023"), "9")
le(F("1.41") * F("1.01"), F("1.43"), "9")
le(F("1.85"), F("1.88") - F("2.1") * F("1.01") * x, "9")
le(
    F("1.06")
    + F("0.08") * F("1.41")
    + x * (F("1.43") + 2 * (F("0.111") + F("1.01") * F("0.019"))),
    F("1.19"),
    "9",
)
le(F("0.573") + 2 * F("1.01") * F("0.111") * x, F("0.58"), "9")

for dl, a, b, r in [("1", "0.76", "0.36", "2.1"), ("0.021", "0.65", "0.32", "1.29")]:
    den = F("1.85") - F("0.22") * F(dl)
    le((F("1.19") + F("0.038") * F(dl)) / den, F(a), "10")
    le(F("0.58") / den, F(b), "10")
    le((F("0.106") + F(b)) / (F("0.982") - F(a)), F(r), "10")
le(F("0.65") * F("1.29") + F("0.32"), F("1.16"), "10")
le(F("0.44") * F("1.29") + F("2.15"), F("2.72"), "10")

le(
    (F("1.16") + 2 * (1 + F("1.29") * x) * F("2.72") * x) / (1 - F("2.72") * x),
    F("1.27"),
    "root",
)
d = 3 * x / (1 - 3 * x)
r = 1 - 2 * x * d
le(F("0.999"), r, "root")
le(F(3) / 2 * (1 + x) / (1 - x), F("1.54"), "root")
le(2 * (1 + x) * d / r, F("0.064"), "root")
le(x * (1 + x) / (1 - x) ** 2 * F("1.064") * F("2.03") + 6 * x / (1 - x), F("0.09"), "root")
le(F("0.984"), 1 - d / 2, "root")
le(F("1.63") ** 2 / (6 * F("0.984") * F("0.999")), F("0.46"), "root")

print("checked", sum(totals.values()), "rational bounds", dict(totals))
