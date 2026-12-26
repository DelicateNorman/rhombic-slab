import numpy as np
from scipy.optimize import minimize


def split(w, a0=2.0, b0=1.0):
    n = (len(w) - 1) // 2
    y = w[0] * np.linspace(1, 0, n + 1)
    s = np.r_[a0 / b0, w[1 : n + 1]]
    t = w[n + 1 :]
    a = np.r_[a0, a0 + np.cumsum(y[:-1] * np.diff(s))]
    x = a - s * y
    L = np.r_[1 / a0, 1 / a0 * np.cumprod((a[:-1] - t) / (a[1:] - t))]
    tt = np.r_[0, t, a[-1]]
    area = 0.5 * ((a - tt[:-1]) * np.r_[b0, y[:-1]] - (a - tt[1:]) * y)
    return x, y, s, t, a, L, area


def parts(w, a0, b0):
    x, y, s, t, a, L, area = split(w, a0, b0)
    D = L @ (np.r_[b0 - y[0], -np.diff(y)] * (1 + s * s))
    E = (L * a) @ area / 3
    return D, E


def value(w):
    u, v = np.split(w, 2)
    a, b = parts(u, 2.0, 1.0)
    c, d = parts(v, 1.0, 2.0)
    return 5 * (a + c - 2.5) / (b + d - 1.0 / 3)


def jac(w):
    return np.imag([value(q) for q in w + 1.0e-22j * np.eye(len(w))]) / 1.0e-22


def run(n):
    a = np.load("local-roof%d.npy" % n)
    guess = np.r_[a, 0.24, np.linspace(0.41, 0.018, n), 0.2 + np.linspace(0, 0.1, n)]

    def cx(w):
        return np.r_[-np.diff(w[1 : 1 + n]), np.diff(w[1 + n :])]

    opt = minimize(
        value,
        guess,
        method="SLSQP",
        jac=jac,
        bounds=[(0.1, 0.54)]
        + [(0.0, 1.9999)] * n
        + [(0, 0.79)] * n
        + [(0.0001, 0.90)]
        + [(0, 0.49999)] * n
        + [(0, 0.50)] * n,
        constraints=dict(
            type="ineq", fun=lambda w: np.r_[cx(w[: len(a)]), cx(w[len(a) :])]
        ),
        options=dict(maxiter=500, ftol=1e-11),
    )
    print(n, opt.success, opt.fun, opt.nit, flush=True)
    for w, A, B in [(opt.x[: len(a)], 2, 1), (opt.x[len(a) :], 1, 2)]:
        x, y, s, t, al, L, area = split(w, A, B)
        print(
            "edge", x[0], y[0], "nodes", t[0], t[-1], "minarea", area.min(), flush=True
        )
    return opt.x


if __name__ == "__main__":
    for n in [2, 4, 8, 12, 16, 24]:
        np.save("local-double%d.npy" % n, run(n))
