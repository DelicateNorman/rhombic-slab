"""Optional: turn floating search output into rational candidates. See check.py."""

import gzip
import json
import sys
import numpy as np
from double import split


def field(raw, p):
    # Store the full moment tensor 2B-I, with no rounding of the balance law.
    u = 10**13
    den = 4 * u
    k = 4 * round(den * 2 * raw[-1] * (1 - 1.0e-6) / (p * (p - 1)))
    t = {}
    for (a, b, h), (i, j) in zip(
        raw[:-1].reshape(-1, 3),
        ((i, j) for i in range(p + 1) for j in range(p + 1 - i)),
        strict=True,
    ):
        t[i, j] = [
            4 * round(u * (2 * x - d) * (1 - 1.0e-6))
            for x, d in [(a, 1), (b, 0), (h, 1)]
        ]
    for j in range(p):
        t[1, j][0] = t[0, j][0]
        t[j, 1][2] = t[j, 0][2]
    for j in range(p + 1):
        t[0, j][1] = t[j, 0][1] = 0
    for i in range(p - 1):
        for j in range(p - i - 1):
            dx = t[i + 2, j][0] - 2 * t[i + 1, j][0] + t[i, j][0]
            xy = t[i + 1, j + 1][1] - t[i + 1, j][1] - t[i, j + 1][1] + t[i, j][1]
            t[i, j + 2][2] = 2 * t[i, j + 1][2] - t[i, j][2] + (-k - dx - 4 * xy) // 4
    return [p, den, k, list(t.values())]


def roof(raw):
    scale = 10**9
    planes = [[scale, scale // 2, scale]]
    for z, (a, b) in zip(np.split(raw, 2), [(2, 1), (1, 2)]):
        x, y, s, t, c, L, ar = split(z, a, b)
        for m, r, d in zip(s[1:], c[1:], L[1:]):
            if a == 1:
                planes.append([scale, round(scale * m / r), round(scale / r)])
            else:
                planes.append(
                    [round(scale * d * r), round(scale * d), round(scale * d * m)]
                )
    return planes


if __name__ == "__main__":
    if sys.argv[1:] == ["search"]:
        from double import run
        from roof import run as initial
        from fieldsearch import solve

        np.save("local-roof24.npy", initial(24))
        np.save("local-double24.npy", run(24))
        np.save("local-field320.npy", solve(320))
    elif sys.argv[1:]:
        raise SystemExit("option: search")
    raw = field(np.load("local-field320.npy"), 320)
    with gzip.open("moment.json.gz", "wt") as f:
        json.dump(raw, f, separators=(",", ":"))
    with open("roof.json", "w") as f:
        json.dump(roof(np.load("local-double24.npy")), f, indent=1)
        f.write("\n")
