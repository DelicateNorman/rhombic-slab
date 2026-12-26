"""Illustration and independent floating-point shooting check. Not used as a certificate."""

import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
import matplotlib.pyplot as plt
from check import cells


def shoot(w, ret=False):
    c = w[0] / 60
    err = []
    D, V = 0.0, 0.0
    curves = []
    for i, M in enumerate([2.0, 0.5]):
        r, t = w[1 + 2 * i : 3 + 2 * i]

        def ode(x, y):
            return [y[1], -c * np.exp(2 * y[0]), 1 + y[1] ** 2, np.exp(2 * y[0]) / 6]

        sol = solve_ivp(
            ode,
            [0, t],
            [np.log(r), 0, 0, 0],
            dense_output=True,
            rtol=1.0e-12,
            atol=2.0e-14,
            method="DOP853",
        )
        f, g, h, q = sol.y[:, -1]
        s = np.arctan(M) - t
        err.extend([np.exp(f) * np.cos(s) - 2 / np.sqrt(5), g + np.tan(s)])
        D += h + np.tan(s)
        V += q + (4 / 5) * np.tan(s) / 6
        a = np.linspace(0, t, 401)
        if i == 1:
            a_angle = np.pi / 2 - a
        else:
            a_angle = a
        curves.append(
            (np.array([np.cos(a_angle), np.sin(a_angle)]) * np.exp(sol.sol(a)[0])).T
        )
    err.append(10 * D / V - w[0])
    return np.vstack([curves[0], curves[1][::-1]]) if ret else err


def plot():
    z = root(shoot, [61.5, 1.35, 0.46, 0.94, 0.25], tol=1.0e-11)
    print("shooting", z.x, "residual", np.max(np.abs(shoot(z.x))))
    if abs(z.x[0] - 61.58959) > 1.0e-5 or not z.success:
        raise ArithmeticError()
    arc = shoot(z.x, True)
    with open("roof.json") as f:
        faces = list(cells(json.load(f)))
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.15))
    blue = "#153551"
    green = "#007668"
    orange = "#c35529"
    for ax, title, sub in zip(
        axes,
        ["Best single apex", "Distributed hinges"],
        ["61.5896    /    common origin", "61.3486    /    feasible cap"],
    ):
        ax.axis("off")
        ax.set_aspect("equal")
        ax.set_xlim(-2.09, 2.09)
        ax.set_ylim(-1.14, 1.55)
        ax.text(-2, 1.36, title, color=blue, fontsize=16, weight="bold")
        ax.text(-2, 1.13, sub, color=green, fontsize=12)
        ax.fill([2, 0, -2, 0], [0, 1, 0, -1], color="#edeff2")
        ax.plot([2, 0, -2, 0, 2], [0, 1, 0, -1, 0], lw=1.35, color=blue)
    for sx in [-1, 1]:
        for sy in [-1, 1]:
            q = arc * [sx, sy]
            axes[0].fill(np.r_[0, q[:, 0]], np.r_[0, q[:, 1]], color="#d4ebe5")
            axes[0].plot(*q.T, color=green, lw=1.6)
            for pt in q[::25]:
                axes[0].plot([0, pt[0]], [0, pt[1]], lw=0.58, color=green)
            for plane, poly in faces:
                p = np.asarray(poly, float) * [sx, sy]
                axes[1].fill(*p.T, fc="#d4ebe5", ec=green, lw=0.45)
    axes[0].scatter([0], [0], s=30, color=orange, zorder=10)
    axes[1].plot([-0.365, 0.365], [0, 0], lw=2.7, color=orange)
    fig.text(
        0.5,
        0.042,
        "Same scale   /   gray corners stay at rest   /   orange marks the apex or central ridge segment",
        ha="center",
        color=blue,
        fontsize=11,
    )
    fig.subplots_adjust(left=0.02, right=0.98, wspace=0.06, top=0.99, bottom=0.08)
    fig.savefig("hinges.png", dpi=200)


if __name__ == "__main__":
    plot()
