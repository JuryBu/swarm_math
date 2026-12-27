"""Exact finite tests for the reflected-digit orbit map; no numerical libraries."""

import ast
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def gray(t, r, d):
    if d == 0:
        return ()
    size = r ** (d - 1)
    a, u = divmod(t, size)
    if a % 2:
        u = size - 1 - u
    return (a,) + gray(u, r, d - 1)


def ungray(v, r):
    if not v:
        return 0
    a = v[0]
    size = r ** (len(v) - 1)
    u = ungray(v[1:], r)
    if a % 2 != 0:
        u = size - u - 1
    return a * size + u


def layer(x, r, d, ell):
    scale = r ** ell
    out = [scale * z for z in x[:d]]
    for h in range(ell):
        coords = gray(x[d + h], r, d)
        for i, z in enumerate(coords):
            out[i] += (r ** h) * z
    return tuple(out)


def unlayer(y, r, d, ell):
    b = r ** ell
    top = tuple(z // b for z in y)
    lower = tuple(z % b for z in y)
    extra = []
    for h in range(ell):
        digits = tuple((z // (r ** h)) % r for z in lower)
        extra.append(ungray(digits, r))
    return top + tuple(extra)


def encode(x, radices, d, ell):
    acc = [0] * d
    place = 1
    for r in radices:
        q = r ** d
        digit = tuple(u % q for u in x)
        x = tuple(u // q for u in x)
        part = layer(digit, r, d, ell)
        for i in range(d):
            acc[i] += place * part[i]
        place *= r ** (d + ell)
    return tuple(acc)


def decode(y, radices, d, ell):
    x = [0] * (d + ell)
    weight = 1
    for r in radices:
        big = r ** (d + ell)
        sub = tuple(z % big for z in y)
        y = tuple(z // big for z in y)
        v = unlayer(sub, r, d, ell)
        for i in range(len(x)):
            x[i] += weight * v[i]
        weight *= r ** d
    return tuple(x)


def bound(radices, d, ell):
    prev = prod(radices[:-1]) ** (d + ell)
    b = radices[-1] ** ell
    return prev * b + d * (prev - 1)


def bad_fraction(L, step):
    denominator = L ** len(step)
    inside = prod(max(0, L - abs(z)) for z in step)
    return Fraction(denominator - inside, denominator)


# Test instruments. Mutation targets are confined to the production part above.
class Wrong(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Wrong(label)


def dist(x, y):
    return sum(abs(u - v) for u, v in zip(x, y))


def cube(L, n):
    return product(range(L), repeat=n)


def path(r, d):
    rows = [()]
    for _ in range(d):
        rows = [(i,) + tail for i in range(r) for tail in (rows if i % 2 == 0 else rows[::-1])]
    return rows


def reference(x, radices, d, ell):
    if not radices:
        return (0,) * d
    pre = prod(radices[:-1])
    small, large = pre ** d, pre ** (d + ell)
    r = radices[-1]
    high = [z // small for z in x]
    inner = reference(tuple(z % small for z in x), radices[:-1], d, ell)
    table = path(r, d)
    result = []
    for i, coord in enumerate(high[:d]):
        for z in reversed(high[d:]):
            coord = r * coord + table[z][i]
        result.append(large * coord + inner[i])
    return tuple(result)


def probe():
    for d in (1, 2, 3):
        for r in (2, 3, 4):
            rows = path(r, d)
            for i, v in enumerate(rows):
                check(gray(i, r, d) == v, "gray")
                check(ungray(v, r) == i, "ungray")
                if i:
                    check(dist(rows[i - 1], v) == 1, "gray adjacency")
    for d, ell, rs in ((1, 2, (2, 3)), (2, 1, (2, 3)), (3, 2, (3, 2))):
        n = d + ell
        r = rs[0]
        for t in range(120):
            u = tuple((t * (i + 1) + i * i + t // (i + 2)) % (r ** d) for i in range(n))
            z = reference(u, (r,), d, ell)
            check(layer(u, r, d, ell) == z, "layer")
            check(unlayer(z, r, d, ell) == u, "unlayer")
            full = prod(rs) ** d
            x = tuple((t * (i + 3) + i + t // (i + 1)) % full for i in range(n))
            y = reference(x, rs, d, ell)
            check(encode(x, rs, d, ell) == y, "encode")
            check(decode(y, rs, d, ell) == x, "decode")
        B = r ** n
        check(bound(rs, d, ell) == B * (rs[1] ** ell) + (B - 1) * d, "bound")
    for step in ((0, 0), (1, 0), (2, -1), (-4, 1), (6, -5)):
        count = sum(any(not 0 <= x + z < 4 for x, z in zip(v, step)) for v in cube(4, len(step)))
        check(bad_fraction(4, step) == Fraction(count, 16), "fraction")


def exhaustive(d, ell, rs):
    n = d + ell
    L, B = prod(rs) ** d, prod(rs) ** n
    image = {x: encode(x, rs, d, ell) for x in cube(L, n)}
    check(len(image) == L ** n == B ** d, "size")
    check(len(set(image.values())) == L ** n, "injectivity")
    check(all(all(0 <= z < B for z in y) for y in image.values()), "range")
    check(all(decode(y, rs, d, ell) == x for x, y in image.items()), "inverse")
    maximum, edges, wrapped = 0, 0, 0
    last = rs[-1]
    one = len(rs) == 1
    M = bound(rs, d, ell)
    previous = prod(rs[:-1]) ** d
    wraps = [[0, 0] for _ in range(n)]
    group_gen = tuple((1, -2, 0, 1, -1)[i] for i in range(n))
    group_bad = 0
    Lsmall = previous if previous > 1 else L
    Msmall = bound(rs[:-1], d, ell) if previous > 1 else M
    tails = 0
    for x, y in image.items():
        group_bad += int(any(not 0 <= u + s < L for u, s in zip(x, group_gen)))
        for i in range(n):
            for sign, delta in enumerate((-1, 1)):
                v = x[i] + delta
                periodic = x[:i] + (v % L,) + x[i + 1:]
                length = dist(y, image[periodic])
                crosses = not 0 <= (x[i] % Lsmall) + delta < Lsmall
                if length >= Msmall + 1:
                    check(crosses, "threshold classification")
                    tails += 1
                if not 0 <= v < L:
                    wraps[i][sign] += 1
                    wrapped += 1
                    continue
                maximum = max(maximum, length)
                check(length <= M, "internal edge bound")
                if one:
                    exact = last ** (ell if i < d else i - d)
                    check(length == exact, "single-layer exactness")
                edges += 1
    for row in wraps:
        check(all(Fraction(u, len(image)) == Fraction(1, L) for u in row), "oriented face probability")
    check(bad_fraction(L, group_gen) == Fraction(group_bad, len(image)), "multistep face probability")
    check(edges == 2 * n * (L - 1) * L ** (n - 1), "directed internal edges")
    check(wrapped + edges == 2 * n * L ** n, "total faces")
    check(Fraction(tails, len(image)) <= Fraction(2 * n, Lsmall), "periodic extension bound")
    print("grid", d, ell, rs, "points", L ** n, "edges", edges, "max", maximum, "bound", M,
          "wrap", wrapped, "exception", str(Fraction(group_bad, len(image))))


MUTATIONS = (
    ("size = r ** (d - 1)", "size = r ** d", "gray"),
    ("if a % 2:", "if a % 2 == 0:", "gray"),
    ("u = size - 1 - u", "u = size - u", "gray"),
    ("return (a,) + gray(u, r, d - 1)", "return gray(u, r, d - 1) + (a,)", "gray"),
    ("a = v[0]", "a = v[-1]", "ungray"),
    ("u = ungray(v[1:], r)", "u = ungray(v[:-1], r)", "ungray"),
    ("u = size - u - 1", "u = size - u", "ungray"),
    ("return a * size + u", "return a + size * u", "ungray"),
    ("scale = r ** ell", "scale = r ** d", "layer"),
    ("out = [scale * z for z in x[:d]]", "out = [scale * z for z in x[:d][::-1]]", "layer"),
    ("coords = gray(x[d + h], r, d)", "coords = gray(x[h], r, d)", "layer"),
    ("out[i] += (r ** h) * z", "out[i] += (r ** (ell - 1 - h)) * z", "layer"),
    ("top = tuple(z // b for z in y)", "top = tuple(z % b for z in y)", "unlayer"),
    ("lower = tuple(z % b for z in y)", "lower = tuple(z // b for z in y)", "unlayer"),
    ("extra.append(ungray(digits, r))", "extra.insert(0, ungray(digits, r))", "unlayer"),
    ("return top + tuple(extra)", "return tuple(extra) + top", "unlayer"),
    ("digit = tuple(u % q for u in x)", "digit = tuple(u // q for u in x)", "encode"),
    ("x = tuple(u // q for u in x)", "x = tuple(u % q for u in x)", "encode"),
    ("acc[i] += place * part[i]", "acc[i] += part[i]", "encode"),
    ("place *= r ** (d + ell)", "place *= r ** d", "encode"),
    ("sub = tuple(z % big for z in y)", "sub = tuple(z // big for z in y)", "decode"),
    ("y = tuple(z // big for z in y)", "y = tuple(z % big for z in y)", "decode"),
    ("x[i] += weight * v[i]", "x[i] += v[i]", "decode"),
    ("weight *= r ** d", "weight *= r ** (d + ell)", "decode"),
    ("prev = prod(radices[:-1]) ** (d + ell)", "prev = prod(radices[:-1]) ** d", "bound"),
    ("b = radices[-1] ** ell", "b = radices[-1] ** d", "bound"),
    ("return prev * b + d * (prev - 1)", "return prev * b", "bound"),
    ("inside = prod(max(0, L - abs(z)) for z in step)", "inside = prod(max(0, L - z) for z in step)", "fraction"),
    ("return Fraction(denominator - inside, denominator)", "return Fraction(inside, denominator)", "fraction"),
)


def lint(raw):
    check(raw.endswith(b"\n") and b"\r" not in raw and raw.isascii(), "ASCII/LF")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "line layout")
    tree = ast.parse(raw.decode("ascii"))
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float")


def mutants():
    raw = Path(__file__).read_bytes()
    lint(raw)
    src, sep, tests = raw.decode("ascii").partition("# Test instruments.")
    check(bool(sep), "mutation region")
    counts = [0, 0]
    with TemporaryDirectory() as tmp:
        for index, (old, new, label) in enumerate(MUTATIONS):
            check(src.count(old) == 1, "unique mutation target: " + old)
            edited = (src.replace(old, new) + sep + tests).encode("ascii")
            ast.parse(edited)
            mutant = Path(tmp, "mutant_%02d.py" % index)
            mutant.write_bytes(edited)
            for optimized in (0, 1):
                args = [sys.executable, "-B", "-S"] + (["-O"] if optimized else []) + [str(mutant), "--probe"]
                run = subprocess.run(args, capture_output=True, timeout=25)
                want = ("detected " + label + "\n").encode("ascii")
                check(run.returncode == 31 and run.stdout == want and not run.stderr,
                      "undetected or wrong detector: %d, %s" % (index + 1, run.stdout + run.stderr))
                counts[optimized] += 1
    check(min(counts) >= 22, "mutation coverage")
    print("physical mutants: normal %d/%d; optimized %d/%d" % (counts[0], len(MUTATIONS),
                                                              counts[1], len(MUTATIONS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    probe()
    if sys.argv[1:] == ["--probe"]:
        return
    for d, ell, rs in ((1, 1, (2, 3, 2)), (1, 2, (2, 3)), (2, 1, (2, 3)), (2, 2, (2, 2))):
        for m in range(1, len(rs) + 1):
            exhaustive(d, ell, rs[:m])
    if sys.argv[1:] != ["--grids"]:
        mutants()
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Wrong as exc:
        print("detected", exc)
        sys.exit(31)
