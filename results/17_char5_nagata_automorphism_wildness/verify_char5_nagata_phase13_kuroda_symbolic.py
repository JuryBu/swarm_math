"""Exact finite diagnostics for collision layers, derivatives, reflected endpoints and coupled words."""
import ast
import itertools
import json
from pathlib import Path
import sys


class CheckError(RuntimeError):
    pass


# BEGIN PRODUCTION
def divide_cusp(p, k):
    rem = dict(p)
    quotient = {}
    for i in reversed(range(5, 1 + max((a for a, b in p), default=0))):
        for (a, b), c in list(rem.items()):
            if a == i and c:
                quotient[a - 5, b] = c
                del rem[a, b]
                t = (a - 5, b + 3)
                rem[t] = (rem.get(t, 0) + k * c) % 5
    return quotient, {t: c for t, c in rem.items() if c}


def wall(u, r, d, m):
    return (r + 7 * m) * (2 * u) + m * d <= 15 * u


def partial(p, axis):
    deriv = {}
    for (i, j), c in p.items():
        n = (i, j)[axis]
        if n * c % 5:
            deriv[i - int(axis == 0), j - int(axis == 1)] = n * c % 5
    return deriv


def compress(p):
    if any(i % 5 or j % 5 for i, j in p):
        return None
    return {(i // 5, j // 5): c for (i, j), c in p.items()}


def reflection(y, z, b, c):
    gy = (y + z + b) % 5
    jz = (z + 2 * y + b + c) % 5
    return gy, jz, -gy % 5


def repair(a, b, xnew, y, left, right):
    d = (1 - b * a) % 5
    if d == 0:
        return None
    correction = (b * xnew + right - b * left) % 5
    return d, correction, (d * y + correction) % 5


def inverse(d, q, v):
    inv = pow(d, 3, 5)
    return inv * (v - q) % 5
# END PRODUCTION


def require(ok, text):
    if not ok:
        raise CheckError(text)


def collect(terms):
    p = {}
    for i, j, c in terms:
        p[i, j] = p.get((i, j), 0) + c
    return {t: c % 5 for t, c in p.items() if c % 5}


def add(*parts):
    return collect((i, j, c * n) for n, p in parts for (i, j), c in p.items())


def mul(p, q):
    return collect((i + a, j + b, c * d) for (i, j), c in p.items() for (a, b), d in q.items())


def power(p, n):
    q = {(0, 0): 1}
    for _ in range(n):
        q = mul(q, p)
    return q


def evaluate(p, f, g):
    return add(*[(c, mul(power(f, i), power(g, j))) for (i, j), c in p.items()])


def dual(p, axis):
    terms = []
    for (i, j), c in p.items():
        exps = (i, j)
        for h in range(exps[axis]):
            terms.append((i - (axis == 0), j - (axis == 1), c))
    return collect(terms)


def wedge(p, q):
    return add((1, mul(dual(p, 0), dual(q, 1))), (-1, mul(dual(p, 1), dual(q, 0))))


def exercise(ns):
    x, y, one = {(1, 0): 1}, {(0, 1): 1}, {(0, 0): 1}
    divs = 0
    for k, seed in itertools.product(range(1, 5), range(24)):
        p = collect((3 * s + seed % 4, (s * s + seed) % 11, seed + s + 1) for s in range(9))
        cusp = {(5, 0): 1, (0, 3): -k % 5}
        q, r = ns["divide_cusp"](p, k)
        require(all(i < 5 for i, j in r) and add((1, mul(cusp, q)), (1, r)) == p, "principal division")
        oracle = collect((i % 5, j + 3 * (i // 5), c * pow(k, i // 5, 5)) for (i, j), c in p.items())
        require(r == oracle, "first and subsequent fibre collisions")
        divs += 1
    walls = 0
    for u, r, d, m in itertools.product(range(1, 9), range(5), range(2, 14), range(1, 5)):
        require(ns["wall"](u, r, d, m) == (m == 1 and r == 0 and d <= u), "entire sub-five budget slice")
        walls += 1
    ds = 0
    for i, j, c in itertools.product(range(11), range(12), range(1, 5)):
        p = add((c, {(i, j): 1}), (2, {(5, 10): 1}))
        l, r = ns["partial"](p, 0), ns["partial"](p, 1)
        require(l == dual(p, 0) and r == dual(p, 1), "dual coefficients")
        root = ns["compress"](p)
        require((root is not None) == (not l and not r), "joint derivative kernel")
        if root is not None:
            require(power(root, 5) == p, "recover fifth power by five ordinary products")
        ds += 1
    forms = 0
    f = add((1, x), (1, power(y, 2)))
    g = add((1, y), (1, power(f, 2)))
    for i, j in itertools.product(range(3), range(1, 5)):
        p = add((2, {(5, 0): 1}), (3, {(i, j): 1}))
        val = evaluate(p, f, g)
        py = evaluate(ns["partial"](p, 1), f, g)
        require(wedge(val, f) == mul(py, wedge(g, f)), "transposed exterior identity")
        forms += 1
    mirrors = 0
    for u, v, b, c in itertools.product(range(5), repeat=4):
        gy, jz, hy = ns["reflection"](u, v, b, c)
        require(gy == (u + v + b) % 5 and jz == (2 * gy - (v + b) + c) % 5, "affine reflected axis")
        require((hy - u) % 5 == (c - jz) % 5, "second membership")
        mirrors += 1
    words = 0
    for a, b, x0, y0, z in itertools.product(range(5), repeat=5):
        left, right = (z * z + 1) % 5, (z ** 3 + 3 * z) % 5
        xnew = (x0 + a * y0 + left) % 5
        repaired = ns["repair"](a, b, xnew, y0, left, right)
        pivots = [c for c in range(1, 5) if (c + b * a) % 5 == 1]
        require((repaired is not None) == bool(pivots), "invertible row coefficient")
        if repaired is not None:
            d, q, got = repaired
            require(d == pivots[0] and got == (y0 + b * x0 + right) % 5, "original lower coordinate recovered")
            require(ns["inverse"](d, q, got) == y0 and (d * ns["inverse"](d, q, y0) + q) % 5 == y0, "two-sided inverse")
        words += 1
    return [divs, walls, ds, forms, mirrors, words]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_bytes().decode("utf-8").split("# BEGIN " + "PRODUCTION\n")[1].split("# END " + "PRODUCTION\n")[0]
    sites = {
        "divide_cusp": [("b + 3", "b + 2"), ("+ k * c", "- k * c")],
        "wall": [("7 * m", "6 * m"), ("<= 15 * u", "< 15 * u")],
        "partial": [("(i, j)[axis]", "(j, i)[axis]"), ("j - int(axis == 1)", "j + int(axis == 1)")],
        "compress": [("i % 5 or j % 5", "i % 5 and j % 5"), ("j // 5): c", "j // 5): 1")],
        "reflection": [("y + z + b", "y + z - b"), ("2 * y + b + c", "2 * y + b - c")],
        "repair": [("1 - b * a", "1 + b * a"), ("right - b * left", "right + b * left")],
        "inverse": [("pow(d, 3, 5)", "pow(d, 2, 5)"), ("v - q", "v + q")],
    }
    funcs = {f.name: ast.get_source_segment(src, f) for f in ast.parse(src, feature_version=(3, 9)).body if isinstance(f, ast.FunctionDef)}
    require(set(funcs) == set(sites), "production coverage")
    counts = exercise(globals())
    kills = 0
    for name, pairs in sites.items():
        require(len(pairs) >= 2, "coverage floor")
        for old, new in pairs:
            require(funcs[name].count(old) == src.count(old) == 1, "unique source anchor: " + old)
            copy = {}
            exec(compile(src.replace(old, new), "<mutant>", "exec"), copy)
            try:
                exercise(copy)
            except CheckError:
                kills += 1
            else:
                raise CheckError("survived: " + old)
    print(json.dumps({"cases": counts, "functions": len(funcs), "mutants": kills}, sort_keys=True))


if __name__ == "__main__":
    main()
