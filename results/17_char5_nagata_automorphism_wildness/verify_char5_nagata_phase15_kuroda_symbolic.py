"""Independent exact finite controls for block coefficients, degree and oriented rows."""
import ast
from itertools import permutations, product
import json
from math import comb
from pathlib import Path
import sys


class CheckError(RuntimeError):
    pass


# BEGIN CORE
def hasse(rows, base, order):
    return sum(c * comb(i, order) * pow(base, i - order, 5) for i, c in rows if i >= order) % 5


def collect_blocks(q, blocks):
    acc = {}
    for r, rows in blocks:
        for k, value in rows:
            n = q * k + r
            acc[n] = (acc.get(n, 0) + value) % 5
    return {n: c for n, c in acc.items() if c}


def rank(weights, rows):
    seen = {}
    for i, c in rows:
        seen[i] = (seen.get(i, 0) + c) % 5
    return max([0] + [sum(w * a for w, a in zip(weights, i)) for i, c in seen.items() if c])


def multiply(left, right):
    out = {}
    for (i, j), a in left.items():
        for (k, l), b in right.items():
            key = (i + k, j + l)
            out[key] = (out.get(key, 0) + a * b) % 5
    return {z: n for z, n in out.items() if n}


def extract(poly, m, n, r):
    boundary = {(r, 0): 1}
    shifted = {(m + i, j): a for (i, j), a in poly.items()}
    for _ in range(n):
        boundary = multiply(boundary, shifted)
    return {j: a for (i, j), a in boundary.items() if i == m * n + r}


def determinant(f, g, h):
    a, b, c = f
    d, e, u = g
    x, y, z = h
    return a * (e * z - u * y) - b * (d * z - u * x) + c * (d * y - e * x)
# END CORE


def need(ok, name):
    if not ok:
        raise CheckError(name)


def exercise(ns):
    counts = [0] * 6
    for x, n in product(range(5), range(13)):
        row = [(0, 2), (1, 3), (4, 1), (6, 4), (12, 2), (12, 4)]
        work = [0] * 13
        for power, a in row:
            coeffs = [1]
            for _ in range(power):
                coeffs = [(x * v + u) % 5 for v, u in zip(coeffs + [0], [0] + coeffs)]
            work = [(v + a * (coeffs[i] if i < len(coeffs) else 0)) % 5 for i, v in enumerate(work)]
        need(ns["hasse"](row, x, n) == work[n], "Horner translation")
        counts[0] += 1
    for q in (5, 25, 125):
        middle = [(0, [(1, 3), (1, 4), (2, 1)]), (2, [(1, 3), (4, 2)])]
        low = ns["collect_blocks"](q, middle)
        mix = ns["collect_blocks"](q, [(1, list(low.items())), (3, [(1, 2), (2, 1)])])
        for i in range(q * (4 * q + 3) + 2):
            a, b = divmod(i, q)
            u, v = divmod(a, q)
            expected = {(1, 0, 1): 2, (1, 0, 2): 1, (1, 2, 1): 3, (1, 2, 4): 2}.get((b, v, u), 0)
            if b == 3:
                expected = {1: 2, 2: 1}.get(a, 0)
            need(mix.get(i, 0) == expected, "two distinct low digits")
        counts[1] += 1
    for weights in product((1, 2, 4), repeat=3):
        x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
        coords = [[(x, 1), (y, -1)], [(y, 1)], [(z, 1)]]
        by_rank = sum(ns["rank"](weights, row) for row in coords)
        need(by_rank == max(weights[:2]) + weights[1] + weights[2], "original shear")
        need(ns["rank"](weights, coords[0] + [(y, 6)]) == weights[0], "cancellation")
        need(ns["rank"](weights, [((2, 1, 3), 3)]) == 2 * weights[0] + weights[1] + 3 * weights[2], "mixed degrees")
        counts[2] += 1
    for i, j, k, l in product(range(3), repeat=4):
        test = ns["multiply"]({(i, j): 2}, {(k, l): 4})
        need(test == {(i + k, j + l): 3}, "monomial multiplication")
        counts[3] += 1
    for m, n, r in product((1, 5, 11), range(7), (0, 2, 4)):
        poly = {(0, 0): 2, (0, 1): 1, (2, 0): 1, (3, 2): 4}
        want = {i: comb(n, i) * pow(2, n - i, 5) % 5 for i in range(n + 1)}
        need(ns["extract"](poly, m, n, r) == {i: v for i, v in want.items() if v}, "F5[t] coefficient, no root")
        counts[4] += 1
    for seed in range(96):
        v = [((seed + 3) * (i + 2) ** 2 + (i // 3 + 1) ** (i % 3 + 1) + seed // (i + 1)) % 7 - 3 for i in range(9)]
        f, g, h = v[:3], v[3:6], v[6:]
        p, q = seed % 5, (seed * 3 + 1) % 5
        k = [z - p * x - q * y for x, y, z in zip(f, g, h)]
        signed = 0
        for a, b, c in permutations(range(3)):
            parity = ((a > b) + (a > c) + (b > c)) % 2
            signed += (1 - 2 * parity) * f[a] * g[b] * h[c]
        need(ns["determinant"](f, g, h) == signed, "permutations")
        need(ns["determinant"](k, f, h) == q * signed, "oriented row identity")
        counts[5] += 1
    return counts


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    body = Path(__file__).read_bytes().decode("utf-8")
    core = body.split("# BEGIN " + "CORE\n")[1].split("# END " + "CORE\n")[0]
    tree = ast.parse(core, feature_version=(3, 9))
    funcs = {f.name: ast.get_source_segment(core, f) for f in tree.body if isinstance(f, ast.FunctionDef)}
    targets = {
        "hasse": [("comb(i, order)", "1"), ("if i >= order", "if i > order")],
        "collect_blocks": [("q * k + r", "q * k + 2 * r"), ("acc.get(n, 0) + value", "value")],
        "rank": [("w * a for w", "w + a for w"), ("seen.get(i, 0) + c", "c")],
        "multiply": [("i + k, j + l", "i + l, j + k"), ("+ a * b", "+ a + b")],
        "extract": [("m + i, j", "m + i + 1, j"), ("i == m * n + r", "i == m * n")],
        "determinant": [("e * z - u * y", "e * z + u * y"), ("d * y - e * x", "d * y + e * x")],
    }
    need(set(funcs) == set(targets), "production coverage")
    initial = {"comb": comb}
    exec(compile(core, "<baseline>", "exec"), initial)
    counts = exercise(initial)
    kills = 0
    for name, rows in targets.items():
        need(len(set(rows)) >= 2, "two distinct targets")
        for old, new in rows:
            need(core.count(old) == funcs[name].count(old) == 1, "unique anchor: " + old)
            edited = {"comb": comb}
            exec(compile(core.replace(old, new), "<changed>", "exec"), edited)
            try:
                exercise(edited)
            except CheckError:
                kills += 1
            else:
                raise CheckError("survived " + old)
    print(json.dumps({"cases": counts, "functions": len(funcs), "mutants": kills}, sort_keys=True))


if __name__ == "__main__":
    main()
