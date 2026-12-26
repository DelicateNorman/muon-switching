"""Exact test for a proposed rational counterexample in Section 2."""

import json
import sys
from fractions import Fraction as F
from pathlib import Path


def vector(items):
    if (
        type(items) is not list
        or len(items) != 3
        or any(type(x) is not str for x in items)
    ):
        raise ValueError("use triples of rational strings")
    return tuple(F(x) for x in items)


def parse(row):
    if type(row) is not list or len(row) != 4:
        raise ValueError("give d, then three generator rows")
    d = vector(row[0])
    q = tuple(map(vector, row[1:]))
    if not 0 < d[0] < d[1] < d[2]:
        raise ValueError("state ordering")
    idx = range(3)
    if any(sum(v) != 0 for v in q) or any(
        q[i][j] <= 0 for i in idx for j in idx if i != j
    ):
        raise ValueError("generator")
    a = (F(1), q[0][1] / q[1][0], q[0][2] / q[2][0])
    p = tuple(v / sum(a) for v in a)
    if any(p[i] * q[i][j] != p[j] * q[j][i] for i in idx for j in idx):
        raise ValueError("balance")
    return d, q, p


def jet(model, s):
    d, q, p = model
    idx = range(3)
    prev = (F(0),) * 3
    vals = [sum(p)]
    for k in range(20):
        p, prev = (
            tuple(
                (sum(q[j][i] * d[j] * p[j] for j in idx) - d[i] * (s * p[i] + prev[i]))
                / (k + 1)
                for i in idx
            ),
            p,
        )
        vals.append(sum(p))
    return vals


def check(pair):
    if type(pair) is not list or len(pair) != 2:
        raise ValueError("two models required")
    a, b = map(parse, pair)
    if a == b:
        raise ValueError("same model")
    for s in (1, 2):
        for k, (x, y) in enumerate(zip(jet(a, s), jet(b, s))):
            if x != y:
                raise ValueError(f"injection {s}, different coefficient of order {k}")


if __name__ == "__main__":
    check(json.loads(Path(sys.argv[1]).read_text()))
    print("PASS: rational counterexample, under the finite test in Section 8")
