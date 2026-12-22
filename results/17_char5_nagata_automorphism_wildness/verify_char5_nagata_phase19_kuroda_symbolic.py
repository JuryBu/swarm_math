"""Finite exact models of the local geometric calculations; no field extension."""
import ast
import itertools
import json
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


# BEGIN CORE
def add(a, b):
    out = dict(a)
    for i, c in b.items():
        out[i] = (out.get(i, 0) + c) % 5
    return {i: c for i, c in out.items() if c != 0}


def product(a, b):
    out = {}
    for i, a0 in a.items():
        for j, b0 in b.items():
            t = tuple(x + y for x, y in zip(i, j))
            out[t] = (out.get(t, 0) + a0 * b0) % 5
    return {i: c for i, c in out.items() if c}


def power(a, n):
    out = {(0, 0, 0, 0): 1}
    for _ in range(n):
        out = product(out, a)
    return out


def shift(a, u, v):
    return {(i + u, j + v, z, t): c for (i, j, z, t), c in a.items()}


def source(k, m, n, r, s, h, a, b, c):
    inner = shift(add(a, shift(b, s + 1, 0)), m, 0)
    return add(shift(power(inner, n), r, k), shift(c, 0, k + 1 + h))


def chart_slot(q, d, u, v):
    x = q * (u + 1) - 1 - q * d + 6
    y = q * (v + 1) - 2
    return x + 3 * y, -x - 2 * y


def face_scan(x, y, i):
    scalar = (-y[i] * pow(x[i], 3, 5)) % 5
    failed = tuple(j for j in range(len(x)) if (y[j] + scalar * x[j]) % 5)
    return scalar, failed


def ranks(polys, weight):
    return tuple(max([0] + [sum(i * j for i, j in zip(k[:3], weight)) for k in p]) for p in polys)
# END CORE


def check(ok, msg):
    if not ok:
        raise CheckError(msg)


def check_model(fn):
    one = {(0, 0, 0, 0): 1}
    a = {(0, 0, 0, 0): 2, (1, 0, 0, 0): 1}
    b = {(0, 0, 0, 0): 3, (0, 1, 1, 0): 1}
    c = {(0, 0, 0, 0): 3, (2, 0, 0, 0): 4}
    check(fn["add"](a, b) == {(1, 0, 0, 0): 1, (0, 1, 1, 0): 1}, "sum with cancellation")
    check(fn["product"](a, a) == {(0, 0, 0, 0): 4, (1, 0, 0, 0): 4, (2, 0, 0, 0): 1}, "convolution")
    check(fn["power"](a, 0) == one and fn["power"](a, 2) == fn["product"](a, a), "power")
    check(fn["shift"](a, 2, 3) == {(2, 3, 0, 0): 2, (3, 3, 0, 0): 1}, "translate")
    cases = 0
    for x in itertools.product(range(5), repeat=2):
        for y in itertools.product(range(5), repeat=2):
            for i in range(2):
                if not x[i]:
                    continue
                scalar, residual = fn["face_scan"](x, y, i)
                expected = [b0 for b0 in range(5) if all((yi + b0 * xi) % 5 == 0 for xi, yi in zip(x, y))]
                check(expected == ([] if residual else [scalar]), "forced scalar")
                check(residual == tuple(j for j in range(2) if (y[j] + scalar * x[j]) % 5), "residual locations")
                cases += 1
    boundary = 0
    for e in (0, 1, 2):
        q = 5 ** e
        k = q - 1
        for n in range(4):
            for m in range(4):
                r = k - m * n
                if r < 0:
                    continue
                for s, h, d in ((0, 0, 2), (2, 1, -3)):
                    p = fn["source"](k, m, n, r, s, h, a, b, c)
                    u, v = fn["chart_slot"](q, d, d - 6, 1)
                    check((u, v) == (k, k) and p.get((u, v, 0, 0), 0) == pow(2, n, 5), "cleared slot")
                    tail = {(i, j, z, t): val for (i, j, z, t), val in p.items() if j >= k + 1}
                    if n == 0:
                        check(tail == {(0, k + h + 1, 0, 0): 3, (2, k + h + 1, 0, 0): 4}, "outer tail")
                    boundary += 1
    check(fn["source"](0, 0, 1, 0, 2, 0, one, one, {}) == {(0, 0, 0, 0): 1, (3, 0, 0, 0): 1}, "inner perturbation")
    x = {(1, 0, 0, 0): 1}
    y = {(0, 1, 0, 0): 1}
    z = {(0, 0, 1, 0): 1}
    t = {(0, 0, 0, 1): 1}
    a2 = fn["product"](t, fn["power"](z, 2))
    a3 = fn["product"](t, fn["power"](z, 3))
    upper = (fn["add"](x, a2), fn["add"](y, a3), z)
    mid = (upper[0], fn["add"](upper[1], {j: (-val) % 5 for j, val in a3.items()}), z)
    lower = (fn["add"](mid[0], {j: (-val) % 5 for j, val in a2.items()}), mid[1], z)
    check(lower == (x, y, z), "actual shear endpoint")
    stages = [fn["ranks"](p, w) for p, w in ((upper, (1, 1, 2)), (mid, (1, 1, 2)), (mid, (1, 1, 1)), (lower, (1, 1, 1)))]
    check(stages == [(4, 6, 2), (4, 1, 2), (2, 1, 1), (1, 1, 1)], "two-weight ranks")
    return cases, boundary


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    script = Path(__file__).read_text(encoding="utf-8", errors="strict")
    core = script.split("# BEGIN CORE\n", 1)[1].split("# END CORE", 1)[0]
    table = {
        "add": [("out = dict(a)", "out = {}"), (" + c) % 5", " - c) % 5")],
        "product": [("x + y for", "x - y for"), ("a0 * b0", "a0 + b0")],
        "power": [("range(n)", "range(n + 1)"), ("(0, 0, 0, 0): 1", "(0, 0, 0, 0): 2")],
        "shift": [("i + u", "i - u"), ("j + v", "j - v")],
        "source": [("s + 1, 0", "s + 2, 0"), ("k + 1 + h", "k + 2 + h")],
        "chart_slot": [("- q * d + 6", "- q * d + 5"), ("(v + 1) - 2", "(v + 1) - 1")],
        "face_scan": [("-y[i] *", "y[i] *"), ("y[j] + scalar", "y[j] - scalar")],
        "ranks": [("k[:3]", "k[1:4]"), ("i * j for", "i + j for")],
    }
    defs = {node.name: ast.get_source_segment(core, node) for node in ast.parse(core).body if isinstance(node, ast.FunctionDef)}
    check(set(defs) == set(table), "production coverage")
    cases, boundary = check_model(globals())
    rejected = 0
    for name, pairs in table.items():
        for old, new in pairs:
            check(core.count(old) == 1 and defs[name].count(old) == 1, "nonunique mutation anchor: " + old)
            ns = {}
            exec(compile(core.replace(old, new), "<controlled mutation>", "exec"), ns)
            try:
                check_model(ns)
            except CheckError:
                rejected += 1
                continue
            raise CheckError("undetected mutation: " + name)
    print(json.dumps(dict(functions=len(table), mutants=rejected, face_pivots=cases, source_cases=boundary, ranks=[12, 7, 4, 3]), sort_keys=True))


if __name__ == "__main__":
    main()
