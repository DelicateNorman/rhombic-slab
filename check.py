"""Exact checks for a clamped rhombus. Python 3.10+, standard library."""

import gzip
import json
import sys
from fractions import Fraction as Q


def require(b, label):
    if not b:
        raise ValueError(label)


def ints(v, n):
    require(
        type(v) is list and len(v) == n and all(type(t) is int for t in v),
        "integer row",
    )


def moment(data):
    require(type(data) is list and len(data) == 4, "header")
    p, d, k, table = data
    ints(data[:3], 3)
    require(p >= 2 and d > 0 and k > 0, "positive parameters")
    require(
        type(table) is list and len(table) == (p + 1) * (p + 2) // 2, "table length"
    )
    for v in table:
        ints(v, 3)
        a, b, c = v
        for s in [-1, 1]:
            require(
                d + s * a >= 0
                and d + s * c >= 0
                and (d + s * a) * (d + s * c) >= b * b,
                "yield",
            )

    def t(i, j):
        return table[i * (2 * p + 3 - i) // 2 + j]

    for i in range(p + 1):
        require(t(0, i)[1] == t(i, 0)[1] == 0, "odd component")
        if i < p:
            require(
                t(0, i)[0] == t(1, i)[0] and t(i, 0)[2] == t(i, 1)[2],
                "normal derivative",
            )
    for i in range(p - 1):
        for j in range(p - 1 - i):
            a, b, c = t(i, j)
            r, s, _ = t(i + 1, j)
            _, u, v = t(i, j + 1)
            xx = t(i + 2, j)[0] - 2 * r + a
            xy = t(i + 1, j + 1)[1] - s - u + b
            yy = t(i, j + 2)[2] - 2 * v + c
            require(xx + 4 * xy + 4 * yy == -k, "load")
    return Q(5 * p * (p - 1) * k, 4 * d)


def val(f, x):
    return f[0] - f[1] * x[0] - f[2] * x[1]


def clip(poly, f):
    # Closed half-plane f >= 0, counterclockwise vertices.
    out = []
    for x, y in zip(poly, poly[1:] + poly[:1]):
        a, b = val(f, x), val(f, y)
        if a >= 0:
            out.append(x)
        if (a > 0 > b) or (a < 0 < b):
            out.append(tuple(Q(a * v - b * u, a - b) for u, v in zip(x, y)))
    return out


def cells(data):
    require(type(data) is list and len(data) > 0, "planes")
    for p in data:
        ints(p, 3)
        require(p[0] > 0 and min(p[1:]) >= 0, "cap")
    planes = list(map(tuple, data))
    require(len(set(planes)) == len(planes), "duplicate")
    # Check vanishing on the entire oblique edge by maximizing
    # the lower envelope there, or equivalently checking the footprint.
    start = [(0, 0), (2, 0), (0, 1)]
    for f in planes:
        start = clip(start, f)
    for x in start:
        if x[0] + 2 * x[1] == 2:
            require(min(val(f, x) for f in planes) == 0, "edge value")
    # An edge segment between two zero vertices may have positive interior.
    edge = [x for x in start if x[0] + 2 * x[1] == 2]
    if len(edge) > 1:
        require(any(all(val(f, x) == 0 for x in edge) for f in planes), "edge segment")
    for f in planes:
        poly = start
        for g in planes:
            if f != g:
                poly = clip(poly, tuple(b - a for a, b in zip(f, g)))
        if len(poly) > 2:
            yield f, poly


def cap(data):
    # Integral by a signed fan from the origin. D counts boundary turns only.
    V, D = Q(0), Q(0)
    for f, poly in cells(data):
        twice = sum(
            x[0] * y[1] - x[1] * y[0] for x, y in zip(poly, poly[1:] + poly[:1])
        )
        if not twice:
            continue
        require(twice > 0, "orientation")
        for x, y in zip(poly, poly[1:] + poly[:1]):
            a, b = val(f, x), val(f, y)
            V += Q((x[0] * y[1] - x[1] * y[0]) * (f[0] + a + b), 6)
            if a == b == 0:
                D += f[1] * (y[1] - x[1]) - f[2] * (y[0] - x[0])
    require(V > 0 and D > 0, "volume and work")
    return 10 * D / V


def show(name, r):
    n = r * 10**10
    print(name, "in units 1e-10:", n // 1, "to", -((-n) // 1))


if __name__ == "__main__":
    lo, hi = sys.argv[1:] or ("moment.json.gz", "roof.json")
    with gzip.open(lo, "rt") as f:
        lower = moment(json.load(f))
    with open(hi) as f:
        upper = cap(json.load(f))
    require(lower <= upper, "crossing")
    show("lower", lower)
    show("upper", upper)
