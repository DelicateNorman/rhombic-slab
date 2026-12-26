"""Independent checks of the published data. Run with assertions enabled."""

import gzip
import json
import random
from fractions import Fraction as F
from collections import Counter
from copy import deepcopy
from check import cap, moment

if not __debug__:
    raise RuntimeError("enable assertions")


def stress(data):
    # Scatter each term of the barycentric expansion into its differentiated
    # coefficients, using twice the three physical gradients.
    p, d, k, rows = data
    g = [(-1, -2), (1, 0), (0, 2)]
    L = Counter()
    md = 4 * d * d
    for (i, j), (a, b, c) in zip(
        ((i, j) for i in range(p + 1) for j in range(p + 1 - i)), rows, strict=True
    ):
        margin = (2 * d - abs(a + c)) ** 2 - (a - c) ** 2 - 4 * b * b
        assert abs(a + c) <= 2 * d and margin >= 0
        md = min(md, margin)
        for r, (x, y) in enumerate(g):
            for s, (u, v) in enumerate(g):
                idx = i - (r == 1) - (s == 1)
                J = j - (r == 2) - (s == 2)
                if idx >= 0 and J >= 0 and idx + J <= p - 2:
                    L[idx, J] += a * x * u + b * (y * u + x * v) + c * y * v
    assert set(L.values()) == {-k} and len(L) == p * (p - 1) // 2
    print(len(rows), "yield checks by discriminant, minimum scaled slack", md)
    print(len(L), "scattered coefficients, common numerator", -k)
    return F(-5 * p * (p - 1) * L[0, 0], 4 * d)


def edge_check(A):
    # Enumerate all lines and find intervals on them by 1D inequalities.
    # Faces: f=c+a*x+b*y; constraints are C+A*x+B*y >= 0.
    P = [(c, -a, -b) for c, a, b in A]
    V6 = D = I2 = area = 0
    cells = boundary = 0
    for i, (c, a, b) in enumerate(P):
        eq = [(c, a, b), (0, 1, 0), (0, 0, 1)]
        eq.extend((h - c, j - a, k - b) for h, j, k in P if (h, j, k) != (c, a, b))
        twice = 0
        spans = []
        for t, (h, j, k) in enumerate(eq):
            # Tangent (k,-j) has inward normal (j,k).
            n = j * j + k * k
            if not n:
                if h < 0:
                    twice = 0
                    break
                continue
            lo, hi = None, None
            for H, J, K in eq:
                r = H * n - h * (J * j + K * k)
                m = J * k - K * j
                if not m and r < 0:
                    break
                if m > 0:
                    lo = F(-r, m) if lo is None else max(lo, F(-r, m))
                if m < 0:
                    hi = F(-r, m) if hi is None else min(hi, F(-r, m))
            else:
                if lo is not None and hi is not None and lo < hi:
                    length = (hi - lo) / n
                    twice += length * h
                    spans.append((t, n * length))
        if twice == 0:
            continue
        assert twice > 0
        cells += 1
        V6 += twice * c
        area += twice / 2
        for t, z in spans:
            if t == 0:
                D += z
                boundary += 1
            elif t == 1:
                I2 += 2 * abs(a) * z
            elif t == 2:
                I2 += 2 * abs(b) * z
            else:
                I2 += z
    # Each internal line appears twice; an axis hinge belongs half to this quadrant.
    assert I2 == 2 * D
    return (5 * (D + I2 / 2) * 6 / V6, area, cells, boundary)


def fails(fn, z):
    try:
        fn(z)
    except ValueError:
        return 1
    raise AssertionError("accepted invalid data")


def run():
    with gzip.open("moment.json.gz", "rt") as f:
        v = json.load(f)
    with open("roof.json") as f:
        w = json.load(f)
    lower = stress(v)
    assert lower == moment(v) and lower > F("61.06514")
    h, A, n, b = edge_check(w)
    print("quadrant area", float(A), "active planes", n, "boundary segments", b)
    assert h == cap(w) and h < F("61.34859")
    print("independent ratios", float(lower), float(h))
    rejects = 0
    for z in [
        None,
        [],
        [[1, 0, 0]],
        [[2, 1, 0], [1, 0, 1]],
        [[1, 0, -1]],
        [[2, 1, 2]] * 2,
        [[2, True, 2]],
        [[2, 1, 2.0]],
        [[0, 1, 2]],
        [[10, 1, 1]],
        [[1, 2, 3, 4]],
    ]:
        rejects += fails(cap, z)
    p, d, k, T = v
    for z in [
        [p, d, k + 1, T],
        [p, d, k, T[:-1]],
        [p, d, -k, T],
        [p, d, 1.0, T],
        [p, d // 2, k, T],
    ]:
        rejects += fails(moment, z)
    for i, a, dx in [
        (0, 1, 1),
        (1, 2, 1),
        (p + 1, 0, -1),
        (p + 4, 1, 1),
        (3 * p + 19, 0, 1),
        (0, 0, 4 * d),
    ]:
        Z = deepcopy(v)
        Z[-1][i][a] += dx
        rejects += fails(moment, Z)
    print(rejects, "invalid inputs rejected")
    rng = random.Random(3067)
    for _ in range(100):
        z = [[140, 70, 140]] + [
            [rng.randrange(100, 210), rng.randrange(20, 190), rng.randrange(20, 190)]
            for i in range(6)
        ]
        if len(set(map(tuple, z))) != len(z):
            raise ValueError()
        assert cap(z) == edge_check(z)[0]
    assert cap([[2, 1, 2]]) == 75
    print("100 extra roofs and the full pyramid checked")


if __name__ == "__main__":
    run()
