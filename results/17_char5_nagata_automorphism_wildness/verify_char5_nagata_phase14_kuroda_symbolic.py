"""Finite independent coefficient, rank, reflection and orbit controls."""
import ast
import itertools
import json
from pathlib import Path
import sys


class CheckError(RuntimeError):
    pass


# === BEGIN PRODUCTION CORE ===
def root_tower(poly):
    height = 0
    cur = {ij: c % 5 for ij, c in poly.items() if c % 5}
    if not any(i + j for i, j in cur):
        return None
    while all(i % 5 == j % 5 == 0 for i, j in cur):
        cur = {(i // 5, j // 5): c for (i, j), c in cur.items()}
        height += 1
    return height, cur


def root_ceiling(u, m, r, d, e):
    root = (r + 7 * m) * (2 * u) + m * d
    return 5 ** e * root <= 15 * u


def reflected(a, beta, b, c, y, z):
    gy = (y + a * z + b) % 5
    jz = (z + beta * y + c) % 5
    return jz, (-gy - y) % 5


def coordinate(a, b, left, right, x, y):
    j = (x + a * y + left) % 5
    s = (1 - b * a) % 5
    d = (right - b * left) % 5
    return s, (s * y + b * j + d) % 5, d


def norm(x, h):
    return (x ** 5 - h ** 4 * x) % 5
# === END PRODUCTION CORE ===


def require(ok, msg):
    if not ok:
        raise CheckError(msg)


def exercise(ns):
    cases = [0] * 5
    require(ns["root_tower"]({(0, 0): 3, (3, 5): 10}) is None, "collected constant")
    for i, j, e in itertools.product(range(6), range(6), range(5)):
        if not (i % 5 or j % 5):
            continue
        n = 5 ** e
        root = {(0, 0): 4, (i, j): 2, (j + 8, i + 3): 1}
        source = {(s * n, t * n): 5 + c for (s, t), c in root.items()}
        root_data = ns["root_tower"](source)
        require(root_data == (e, root), "maximal common root vs direct inflation")
        cases[0] += 1
    for u, m, r, d, e in itertools.product(range(1, 6), range(1, 19), range(4), range(2, 11), range(4)):
        cap = ns["root_ceiling"](u, m, r, d, e)
        require(cap == (e == 0 and m == 1 and r == 0 and d <= u), "iterated integer wall")
        cases[1] += 1
    for a, beta, b, c in itertools.product(range(1, 5), range(5), range(5), range(5)):
        fibres = {}
        for y, z in itertools.product(range(5), repeat=2):
            j, delta = ns["reflected"](a, beta, b, c, y, z)
            require(j == (z + beta * y + c) % 5 and delta == (-2 * y - a * z - b) % 5, "affine values")
            fibres.setdefault(j, set()).add(delta)
        require(all(len(f) == 1 for f in fibres.values()) == (a * beta % 5 == 2), "iff via all fibres")
        cases[2] += 1
    for a, b, x, y, z in itertools.product(range(5), repeat=5):
        left, right = (z * z + 2) % 5, (z ** 3 + 3 * z) % 5
        pivot, lower, offset = ns["coordinate"](a, b, left, right, x, y)
        want = (y + b * x + right) % 5
        require(lower == want and (pivot + a * b) % 5 == 1, "actual previous y and pivot")
        if not pivot:
            j = (x + a * y + left) % 5
            require((b * j + offset) % 5 == want, "switched affine axis")
            require((pow(b, 3, 5) * (want - offset)) % 5 == j, "switched inverse")
        cases[3] += 1
    for x, h in itertools.product(range(5), repeat=2):
        orbit = [(x + i * h) % 5 for i in range(5)]
        values = [ns["norm"](s, h) for s in orbit]
        expect = 1
        for s in orbit:
            expect = (expect * s) % 5
        require(values == [expect] * 5, "five-factor orbit norm")
        cases[4] += 1
    return cases


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    body = Path(__file__).read_bytes().decode("utf-8")
    src = body.split("# === BEGIN " + "PRODUCTION CORE ===\n")[1].split("# === END " + "PRODUCTION CORE ===\n")[0]
    targets = {
        "root_tower": [("height += 1", "height += 2"), ("j // 5): c", "j // 5): 1")],
        "root_ceiling": [("r + 7 * m", "r + 6 * m"), ("<= 15 * u", "< 15 * u")],
        "reflected": [("a * z + b", "a * z - b"), ("beta * y + c", "beta * y - c")],
        "coordinate": [("1 - b * a", "1 + b * a"), ("right - b * left", "right + b * left")],
        "norm": [("x ** 5", "x ** 4"), ("h ** 4 * x", "h ** 3 * x")],
    }
    tree = ast.parse(src, feature_version=(3, 9))
    funcs = {f.name: ast.get_source_segment(src, f) for f in tree.body if isinstance(f, ast.FunctionDef)}
    require(set(funcs) == set(targets), "exact production coverage")
    baseline = {}
    exec(compile(src, "<original>", "exec"), baseline)
    counts = exercise(baseline)
    kills = 0
    for name, pairs in targets.items():
        require(len(set(pairs)) >= 2, "coverage per function")
        for old, new in pairs:
            require(src.count(old) == funcs[name].count(old) == 1, "anchor " + old)
            altered = {}
            exec(compile(src.replace(old, new), "<variant>", "exec"), altered)
            try:
                exercise(altered)
            except CheckError:
                kills += 1
            else:
                raise CheckError("survived: " + old)
    print(json.dumps({"cases": counts, "functions": len(funcs), "mutants": kills}, sort_keys=True))


if __name__ == "__main__":
    main()
