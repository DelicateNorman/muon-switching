"""Certify two parameterized three-state families by interval contraction."""

from pathlib import Path
import json
from flint import arb as R, arb_mat as Mat, arb_series as S, ctx

ctx.prec = 160
ctx.cap = 3


def equations(h, j, k, b, c, s):
    a = R(3) / 2 - k
    r = s * k * c / (a * b)

    def action(y):
        z, w, v = y
        return [
            k * (w - z) + a * (v - z) + R(3) / 2 * z,
            b * (z - w) + s * (v - w) + (R(3) / 2 - h) * w,
            c * (z - v) + r * (w - v) + (R(3) / 2 - j) * v,
        ]

    d = [6, 6 + h, 6 + j]
    u = action(d)
    v = action(u)
    C = v[0] / 2
    m = k / b * d[1]
    n = a / c * d[2]
    t = d[0] + m + n
    return [
        v[1] - h * d[1],
        v[2] - j * d[2],
        b * C - h * u[1],
        c * C - j * u[2],
        m * h + n * j - t * R(4) / 5,
        (m * h * h + n * j * j) / t,
    ]


def jac(x):
    rows = []
    for i in range(6):
        y = equations(*[S([z, int(i == j)], prec=2) for j, z in enumerate(x)])
        rows.append([a[1] for a in y])
    return Mat(rows).transpose()


def interval(x, r):
    return R(x, r)


def one(data, i):
    if (
        type(data) is not list
        or len(data) != 5
        or not all(type(n) is int and 0 < n < 10**14 for n in data)
    ):
        raise ValueError("format")
    mid = [R(i + 1) / 2] + [R(n) / 10**12 for n in data]
    radius = R("1e-9")
    band = R("1e-13")
    box = [interval(z, radius if r else band) for r, z in enumerate(mid)]
    h, j, k, b, c, s = box
    if not (0 < h < j and 0 < k < R(3) / 2 and b > 0 and c > 0 and s > 0):
        raise ValueError("domain")

    two = s * s * k * c / ((R(3) / 2 - k) * b * (j - h))
    low = (R(3) / 2 - k) * c / j + two
    high = k * b / h - two
    if not (high < 1 and ((i == 0 and low < 2) or (i == 1 and 30 < low < 31))):
        raise ValueError("plane cuts")
    print("cuts {1,2},{1,3}", low, high)

    def part(A):
        return Mat([[A[i, j] for j in range(1, 6)] for i in range(5)])

    inv = part(jac(mid)).inv()
    C = Mat([[inv[i, j].mid() for j in range(5)] for i in range(5)])
    K = jac(box)
    Z = C * part(K)
    q = max(
        sum(abs(Z[row, m] - int(row == m)).upper() for m in range(5))
        for row in range(5)
    )
    d = C * Mat([[a] for a in equations(h, *mid[1:])[:5]])
    delta = max(abs(a).upper() for a in d.entries())
    print("band", i, "residual", float(delta), "derivative norm", float(q))
    if not (q < R(".1") and delta < radius / 2):
        raise ValueError("contraction")
    shift = equations(*box)[5]
    slope = K[5, 0]
    grad = part(K).solve(Mat([[-K[row, 0]] for row in range(5)]))
    slope += sum(K[5, row + 1] * grad[row, 0] for row in range(5))
    print("shifted second moment", shift, "slope", slope)
    return shift, slope


def validate(data):
    if type(data) is not list or len(data) != 2:
        raise ValueError("format")
    x, v = one(data[0], 0)
    y, w = one(data[1], 1)
    if not (v < -R("1e-5") and w < -R("1e-5")):
        raise ValueError("slope")
    if not x - y > R(".00003"):
        raise ValueError("no separation")


if __name__ == "__main__":
    import sys

    path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).with_name("centers.json")
    )
    validate(json.loads(path.read_text()))
    print("PASS")
