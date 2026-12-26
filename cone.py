"""Interval signs for the two free arcs of the optimal cone."""

from flint import arb, ctx

ctx.prec = 180


def sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ArithmeticError("unresolved interval sign")


def value(k, verbose=False):
    d = arb(k) * 2 / 75  # 4/5 times k/30
    J = arb(0)
    for M in [arb(2), arb(1) / 2]:

        def residual(m):
            a = (d + (1 + d) * m * m).sqrt()
            return m.atan() + (m / a).atanh() / a - M.atan()

        lower, r = arb(0), M
        if sign(residual(lower)) != -1 or sign(residual(r)) != 1:
            raise ArithmeticError("bracket")
        for _ in range(100):
            u = (lower + r) / 2
            if sign(residual(u)) > 0:
                r = u
            else:
                lower = u
        m = lower.union(r)
        t = M.atan() - m.atan()
        J += (1 + d) * ((1 + m * m) * t - m)
        if verbose:
            print("matching slope", m.str(17), "free angle", t.str(17))
    return J


if __name__ == "__main__":
    for k in ["30.79479", "30.79481"]:
        J = value(k, True)
        print("half coefficient", k, "action", J.str(14), "sign", sign(J))
