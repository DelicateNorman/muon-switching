"""Illustrate the exact first-line identity and second-line splitting."""

from direct import recover, matrices
from scipy.integrate import solve_ivp
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

params = recover()


def run(h, X, s, t):
    D, Kt, p = matrices(h, X)
    D, Kt, p = [np.array(v.tolist(), float) for v in (D, Kt, p)]
    return solve_ivp(
        lambda t, y: (Kt - (s + t) * D) @ y,
        (0.0, t[-1]),
        p.flatten(),
        t_eval=t,
        method="DOP853",
        rtol=2e-13,
        atol=2e-15,
    ).y.sum(axis=0)


navy, teal, rust, gray = "#162f4c", "#056457", "#ad4418", "#465f71"
fig = plt.figure(figsize=(10, 5.35))


def label(x, y, s, fs=11, c=navy, b=False):
    fig.text(
        x, y, s, fontsize=fs, va="top", color=c, fontweight="bold" if b else "normal"
    )


label(0.05, 0.95, "Two switching environments, one common decay law", 18, navy, True)
label(
    0.05,
    0.86,
    "Inverse energy x = 1/E   /   Survival to x, with injection at x = s",
    11,
    gray,
)
for i in range(2):
    x = [0.095, 0.59][i]
    ax = fig.add_axes([x, 0.23, 0.36, 0.455])
    t = np.linspace(0, 0.7, 500)
    a, b = [run(h, p, i + 1, t) for h, p in params]
    if i == 0:
        label(x, 0.75, "A    Injection at s = 1", 12, navy, True)
        ax.plot(t, a, c=teal, lw=3, label="Family A")
        ax.plot(t, b, c=navy, lw=1.45, ls="--", label="Family B")
        ax.legend(frameon=False)
        ax.set_ylabel("Survival probability", color=gray)
        exact = np.exp(-7.5 * t - 3 * t * t) * (1 + 0.7 * t + t * t / 14)
        print(
            "first-line max numerical error", np.max(np.abs(np.array([a, b]) - exact))
        )
    else:
        label(x, 0.75, "B    Injection at s = 2", 12, navy, True)
        delta = (a - b) * 1e9
        print("second-line sampled difference x 1e9", min(delta), max(delta))
        ax.plot(t, delta, c=rust, lw=2.4)
        ax.axhline(0, c=gray, lw=0.8)
        ax.set_ylabel("Survival difference (A − B) × 10⁹", color=gray)
    ax.set_xlabel("Inverse energy increment x − s", color=gray, labelpad=7)
    ax.grid(axis="y", alpha=0.23)
    ax.spines[:].set_visible(False)
    ax.tick_params(colors=gray)
label(
    0.05,
    0.062,
    "Numerical curves at the central parameter values. The box proof uses exact equality at s = 1 and curvature at s = 2.",
    9,
    gray,
)
fig.savefig("survival.png", dpi=190)
