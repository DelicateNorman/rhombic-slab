from scipy.sparse import coo_matrix, csc_matrix
import numpy as np
import clarabel


def nodes(p):
    return [(i, j) for i in range(p + 1) for j in range(p - i + 1)]


def solve(p):
    pts = nodes(p)
    index = {q: i for i, q in enumerate(pts)}
    n = len(pts) * 3 + 1
    rows = []
    b = []

    def add(rhs, *pairs):
        rows.append(list(pairs))
        b.append(rhs)

    def f(i, j, a):
        return 3 * index[(i, j)] + a

    for i, j in nodes(p - 2):
        add(
            0,
            (n - 1, 1 / (p * (p - 1))),
            (f(i + 2, j, 0), 0.25),
            (f(i + 1, j, 0), -0.5),
            (f(i, j, 0), 0.25),
            (f(i + 1, j + 1, 1), 1),
            (f(i + 1, j, 1), -1),
            (f(i, j + 1, 1), -1),
            (f(i, j, 1), 1),
            (f(i, j + 2, 2), 1),
            (f(i, j + 1, 2), -2),
            (f(i, j, 2), 1),
        )
    for i in range(p + 1):
        add(0, (f(i, 0, 1), 1))
        if i:
            add(0, (f(0, i, 1), 1))
        if i < p:
            add(0, (f(1, i, 0), 1), (f(0, i, 0), -1))
            add(0, (f(i, 1, 2), 1), (f(i, 0, 2), -1))
    cones = [clarabel.ZeroConeT(len(rows))]
    for i, j in pts:
        x, y, z = [f(i, j, k) for k in range(3)]
        for sign in [1, -1]:
            add(1 - sign, (x, -sign), (z, -sign))
            add(0, (x, 1), (z, -1))
            add(0, (y, 2))
            cones.append(clarabel.SecondOrderConeT(3))
    idx, J, V = zip(*[(r, c, t) for r, row in enumerate(rows) for c, t in row])
    A = coo_matrix((V, (idx, J)), shape=(len(rows), n)).tocsc()
    opts = clarabel.DefaultSettings()
    opts.verbose = False
    opts.max_threads = 1
    res = clarabel.DefaultSolver(
        csc_matrix((n, n)), np.r_[np.zeros(n - 1), -1], A, np.array(b), cones, opts
    ).solve()
    print("field", p, res.status, res.x[-1] * 5, res.iterations, flush=True)
    return np.array(res.x)


if __name__ == "__main__":
    for p in [3, 5, 8, 12, 20, 32, 48, 64, 96]:
        np.save("local-field%d.npy" % p, solve(p))
