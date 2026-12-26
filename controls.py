"""Check the rational comparison on two distinct spectra and malformed inputs."""

from compare import F, check, parse, jet
from copy import deepcopy
from math import factorial

A = [["1", "2", "4"], ["-3", "2", "1"], ["2", "-3", "1"], ["1", "1", "-2"]]
B = [["1", "2", "4"], ["-2", "1", "1"], ["1", "-2", "1"], ["1", "1", "-2"]]


def adjoint(model, s):
    d, q, p = model
    z = range(3)
    # c_{k+1}=c'_k+c_k (Q^T D-xD); polynomial row recurrence.
    row = [[F(1)] * 3]
    out = []
    for k in range(21):
        out.append(
            sum(sum(a[i] * p[i] for i in z) * s**j for j, a in enumerate(row))
            / factorial(k)
        )
        y = [[F(0)] * 3 for _ in range(k + 2)]
        for j, a in enumerate(row):
            for i in z:
                if j:
                    y[j - 1][i] += j * a[i]
                y[j][i] += d[i] * sum(a[b] * q[i][b] for b in z)
                y[j + 1][i] -= d[i] * a[i]
        row = y
    return out


for data in (A, B):
    m = parse(data)
    for s in [1, 2]:
        assert jet(m, s) == adjoint(m, s)
        assert jet(m, s)[1] == -s * F(7, 3)
cases = [[A, A], [A, B], [B, A], [], [A]]
for i, j, val in [(0, 0, "0"), (0, 1, "4"), (0, 2, 5), (1, 0, "-4"), (1, 2, "1/0")]:
    bad = deepcopy(B)
    bad[i][j] = val
    cases.append([A, bad])
bad = deepcopy(B)
bad[1] = ["-3", "2", "1"]
cases.append([A, bad])
for pair in cases:
    try:
        check(pair)
    except (ValueError, ZeroDivisionError):
        continue
    raise RuntimeError("invalid acceptance")
print("probability and adjoint recurrences agree exactly: 84 coefficients")
print(len(cases), "invalid or unequal pairs rejected")
