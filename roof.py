import numpy as np
from scipy.optimize import minimize


def split(w):
    n = (len(w) - 1) // 2
    y = w[0] * np.linspace(1, 0, n + 1)
    s = np.r_[2.0, w[1 : n + 1]]
    t = w[n + 1 :]
    a = np.r_[2.0, 2 + np.cumsum(y[:-1] * np.diff(s))]
    x = a - s * y
    L = np.r_[0.5, 0.5 * np.cumprod((a[:-1] - t) / (a[1:] - t))]
    tt = np.r_[0, t, a[-1]]
    area = 0.5 * ((a - tt[:-1]) * np.r_[1, y[:-1]] - (a - tt[1:]) * y)
    return x, y, s, t, a, L, area


def value(w):
    x, y, s, t, a, L, area = split(w)
    D = L @ (np.r_[1 - y[0], -np.diff(y)] * (1 + s * s))
    E = (L * a) @ area / 3
    return 5 * D / E


def jac(w):
    return np.imag([value(q) for q in w + 1.0e-20j * np.eye(len(w))]) / 1.0e-20


def run(n):
    guess = np.r_[0.48, np.linspace(1.6, 0.03, n), 0.28 + np.linspace(0, 0.1, n)]

    def cx(w):
        return np.r_[-np.diff(w[1 : 1 + n]), np.diff(w[1 + n :])]

    opt = minimize(
        value,
        guess,
        method="SLSQP",
        jac=jac,
        bounds=[(0.1, 0.65)] + [(0.0, 1.975)] * n + [(0, 0.6)] * n,
        constraints=dict(type="ineq", fun=cx),
        options=dict(maxiter=500, ftol=1e-11),
    )
    x, y, s, t, a, L, area = split(opt.x)
    print(n, opt.success, opt.fun, area.min(), x[-1], opt.nit, flush=True)
    if n <= 8:
        print("s", s.round(4), "t", t.round(4), "y", y[0])
    return opt.x


if __name__ == "__main__":
    for n in [2, 4, 8, 12, 16, 24]:
        np.save("local-roof%d.npy" % n, run(n))
