"""Two exact checks of the smaller ten-site certificate, Python 3.9+, standard library.

The file lists one signed copy of each distinct monomial, not one per
permutation in its stabilizer. Site labels in symmetry groups are 1..10.
Edge labels in monomials are 0..44 in lexicographic order.
"""

from itertools import combinations, permutations, product
from functools import lru_cache
from math import prod
from pathlib import Path
import gc
import json
import runpy

ROOT = Path(__file__).resolve().parent
EDGES = list(combinations(range(1, 11), 2))


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


@lru_cache(None)
def adjacent(a, b):
    labels = list(range(11))
    labels[a], labels[b] = b, a
    return [EDGES.index(tuple(sorted((labels[u], labels[v])))) for u, v in EDGES]


def closure(groups, seeds):
    """Follow signed adjacent swaps in each orbit until closed."""
    generators = [
        (adjacent(abs(i), abs(j)), -1 if i < 0 else 1)
        for row in groups
        for i, j in zip(row, row[1:])
    ]
    result = {}
    for a, b, m in seeds:
        seen = {(tuple(a), tuple(b)): m}
        todo = list(seen)
        for x, y in todo:
            for p, sign in generators:
                tag = (tuple(sorted(p[u] for u in x)), tuple(sorted(p[v] for v in y)))
                val = seen[x, y] * sign
                if tag not in seen:
                    seen[tag] = val
                    todo.append(tag)
                require(seen[tag] == val, "alternating orbit with an odd stabilizer")
        require(result.keys().isdisjoint(seen), "repeated seed")
        result.update(seen)
    return result


def permutations_of(group):
    sites = [abs(i) - 1 for i in group]
    for order in permutations(range(len(sites))):
        p = [sites[i] for i in order]
        odd = (
            group[0] < 0 and sum(x > y for i, x in enumerate(order) for y in order[i + 1 :]) % 2
        )
        yield dict(zip(sites, p)), -1 if odd else 1


def enumerate_group(groups, seeds):
    """Independently use every permutation, its parity and an arithmetic edge index."""
    edges = [(i, j) for i in range(10) for j in range(i + 1, 10)]

    def idx(i, j):
        lo, hi = (i, j) if i < j else (j, i)
        return (19 - lo) * lo // 2 + hi - lo - 1

    table = {}
    for factors in product(*(permutations_of(g) for g in groups)):
        p = list(range(10))
        for r, _ in factors:
            for i, j in r.items():
                p[i] = j
        parity = prod(q for _, q in factors)
        move = [idx(p[i], p[j]) for i, j in edges]
        for a, b, c in seeds:
            pair = (
                tuple(sorted(map(move.__getitem__, a))),
                tuple(sorted(map(move.__getitem__, b))),
            )
            require(
                table.setdefault(pair, c * parity) == c * parity, "conflicting signed images"
            )
    return table


def unpack(data):
    require(data["format"] == "signed-site-orbits-v1", "unknown format")
    require(
        (
            data["degree"],
            data["scale"],
            data["tangent"],
            data["den"],
            data["ideal"],
            data["plain"],
        )
        == (5, 14, 7, 500000, -395199367104, 33),
        "metadata or normalization",
    )
    out = []
    nseed = nterm = ncol = 0
    for columns, tri in data["grams"]:
        polys = []
        for groups, seeds in columns:
            sites = [abs(i) for g in groups for i in g]
            require(
                len(set(sites)) == len(sites) and all(j in range(1, 11) for j in sites),
                "non-disjoint groups or bad site",
            )
            for g in groups:
                require(
                    len(g) >= 2 and all(type(j) is int and j * g[0] > 0 for j in g),
                    "invalid sign class",
                )
            for a, b, m in seeds:
                require(
                    a == sorted(a)
                    and b == sorted(b)
                    and type(m) is int
                    and m != 0
                    and all(type(j) is int and 0 <= j < 45 for j in a + b),
                    "seed",
                )
            first = closure(groups, seeds)
            require(first == enumerate_group(groups, seeds), "decoders disagree")
            nseed += len(seeds)
            nterm += len(first)
            ncol += 1
            polys.append([(a, b, m) for (a, b), m in sorted(first.items())])
        out.append((polys, tri))
    require((len(out), ncol, nseed, nterm) == (46, 246, 501, 10693), "unexpected counts")
    print(nseed, "seeds ->", nterm, "terms in", ncol, "polynomials, both decoders agree")
    return dict(data, grams=out)


if __name__ == "__main__":
    d = unpack(json.loads((ROOT / "compact.json").read_bytes()))
    runpy.run_path(str(ROOT / "verify.py"))["check"](d, ordinary=33)
    gc.collect()
    runpy.run_path(str(ROOT / "replay.py"))["run"](d, ordinary=33)
