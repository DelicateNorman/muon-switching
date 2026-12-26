"""Independent density-space computation; diagnostic, not interval."""

import mpmath as mp
from pathlib import Path
import json

mp.mp.dps = 70


def matrices(h, x):
    j, k, b, c, s = x
    g = mp.mpf("1.5") - k
    r = s * k * c / (g * b)
    U = mp.matrix([[-k - g, k, g], [b, -b - s, s], [c, r, -c - r]])
    D = mp.diag([6, 6 + h, 6 + j])
    pi = D * mp.matrix([1, k / b, g / c])
    pi /= sum(pi)
    return D, U.T, pi


def jets(h, x, a, n):
    # column probabilities directly, with p'(y) = (Q^T D-yD)p(y)
    D, L, p = matrices(h, x)
    v = 0 * p
    ans = [sum(p)]
    for i in range(n):
        p, v = ((L - a * D) * p - D * v) / (i + 1), p
        ans.append(sum(p))
    return ans


def theory():
    # e^(-15t/2-3t^2) (1+7t/10+t^2/14) at t=x-1
    return mp.taylor(
        lambda t: mp.exp(-mp.mpf("7.5") * t - 3 * t * t)
        * (1 + mp.mpf(".7") * t + t * t / 14),
        0,
        24,
    )


def recover():
    T = theory()
    sols = []
    for i, row in enumerate(json.loads(Path("centers.json").read_text())):
        h = mp.mpf(i + 1) / 2

        def residual(*x):
            u = jets(h, x, 1, 6)
            return tuple(u[j] - T[j] for j in range(1, 6))

        x = mp.findroot(
            residual, [mp.mpf(t) / 10**12 for t in row], tol=mp.mpf("1e-56")
        )
        co = jets(h, x, 1, 24)
        dev = max(abs(a - b) for a, b in zip(co, T))
        print("h", h, "parameters", *[mp.nstr(t, 18) for t in x])
        print("max discrepancy through order 24", mp.nstr(dev, 6))
        assert dev < mp.mpf("1e-43")
        D, L, p = matrices(h, x)
        Q = D**-1 * L.T
        assert mp.norm(Q.T * p) < mp.mpf("1e-60")
        assert mp.norm(mp.diag(p) * Q - Q.T * mp.diag(p)) < mp.mpf("1e-60")
        print("curvature at 2", mp.nstr(2 * jets(h, x, 2, 2)[2], 30))
        sols.append((h, x))
    return sols


if __name__ == "__main__":
    recover()
