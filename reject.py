"""Control cases for the parameter boxes."""

import contextlib
import io
import json
from pathlib import Path
from copy import deepcopy
from box import validate

data = json.loads(Path("centers.json").read_text())
validate(data)
tests = [data[:1], data[::-1], data[1:] + data[1:], data + data[:1]]
for i in range(2):
    for j in range(5):
        for step in (-20000000, 20000000):
            v = deepcopy(data)
            v[i][j] += step
            tests.append(v)
for val in (True, "1", 0, -1):
    v = deepcopy(data)
    v[0][3] = val
    tests.append(v)
for i, c in enumerate(tests):
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            validate(c)
    except ValueError:
        continue
    raise RuntimeError(f"accepted mutation {i}")
print(len(tests), "mutations rejected")
