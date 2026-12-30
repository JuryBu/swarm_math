"""Exact finite checks for the graded Taft invariant criterion (Python 3.9+)."""
import ast
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def need(ok, why):
    if not ok:
        raise ValueError(why)


def parameters(n, k):
    r = k + 1
    s = 2 * k + 1
    return r, s, math.gcd(n, r), math.gcd(n, s)


def formula(n, k):
    r, s, d, e = parameters(n, k)
    if e == 1:
        x = 2 * r + d * s
        shift = 2 * d + 2
    else:
        x = e * r + d * s
        shift = e + 2 * d
    return x % n == 0, shift


def box(n, k):
    b = n // math.gcd(k + 1, n)
    c = n // math.gcd(2 * k + 1, n)
    points = []
    for layer in range(2):
        for i in range(b):
            for j in range(c):
                weight = (k + 1) * (i - layer) + (2 * k + 1) * j
                if weight % n == 0:
                    points.append((layer, i, j))
    return b, c, points


def product(x, y, b, c):
    a, i, j = (u + v for u, v in zip(x, y))
    if a >= 2 or i >= b or j >= c:
        return None
    return a, i, j


def artin(n, k):
    b, c, p = box(n, k)
    pos = [x for x in p if x != (0, 0, 0)]
    socle = [x for x in p if all(product(x, v, b, c) is None for v in pos)]
    top = tuple(max(x[h] for x in p) for h in range(3))
    need((socle == [top]) == (len(socle) == 1), "monomial socle")
    r, s, d, e = parameters(n, k)
    expected = (1, b - (1 if e == 1 else e - 1), c - d)
    need(top == expected, "coordinate maxima")
    need(len(p) * n == 2 * b * c, "box cardinality")
    poly = [0] * (2 * n + b + 2 * c)
    for a, i, j in p:
        poly[(2 * n - 1) * a + i + 2 * j] += 1
    while not poly[-1]:
        poly.pop()
    is_gor, shift = formula(n, k)
    need(is_gor == (len(socle) == 1), "formula versus multiplication")
    need(is_gor == (poly == poly[::-1]), "Stanley reciprocity")
    if is_gor:
        need(shift == b + 2 * c + 2 * n - len(poly) + 1, "reciprocity exponent")
    return poly


def trace_check(n, k, expected):
    # Multiply the published four geometric series in the integral character ring.
    b = n // math.gcd(n, k + 1)
    c = n // math.gcd(n, 2 * k + 1)
    limit = b + 2 * c + 4 * n + 6
    v = [[0] * n for t in range(limit + 1)]
    v[0][0] = 1
    variables = ((1, k + 1), (2, 2 * k + 1), (2 * n - 1, -k - 1), (2 * n, 0))
    for deg, wt in variables:
        for t in range(deg, limit + 1):
            row, prev = v[t], v[t - deg]
            for h in range(n):
                row[h] += prev[(h - wt) % n]
    rel_deg = 4 * n - 2
    rel_weight = -2 * (k + 1)
    h0 = [v[t][0] for t in range(limit + 1)]
    for t in range(rel_deg, limit + 1):
        h0[t] -= v[t - rel_deg][-rel_weight % n]
    for deg in (b, 2 * c, 2 * n):
        for t in range(limit, deg - 1, -1):
            h0[t] -= h0[t - deg]
    need(h0 == expected + [0] * (len(h0) - len(expected)), "character projection")


def baseline():
    source = Path(__file__).read_bytes()
    need(source.isascii() and b"\r" not in source and source.endswith(b"\n"), "encoding")
    need(not source.startswith(b"#!") and max(map(len, source.splitlines())) <= 115, "layout")
    tree = ast.parse(source)
    need(not any(isinstance(v, (ast.Div, ast.Assert)) for v in ast.walk(tree)), "syntax")
    need(not any(isinstance(v, ast.Constant) and isinstance(v.value, float) for v in ast.walk(tree)), "float")
    rows = ((1,), (0, 1, 2), (3,), (2, 3, 4), (1, 4, 5), (1, 3, 6), (7,),
            (1, 4, 5, 6, 8), (1, 2, 7, 9), (2, 5, 10), (1, 3, 4, 7, 11),
            (6, 9, 12), (3, 10, 11, 13), (2, 3, 4, 5, 7, 12, 14), (15,))
    for n, row in enumerate(rows, 2):
        need(tuple(k for k in range(n) if formula(n, k)[0]) == row, "printed table")
    cases, trace_cases, hit = 0, 0, 0
    for n in range(2, 49):
        for k in range(n):
            poly = artin(n, k)
            if n <= 16:
                trace_check(n, k, poly)
                trace_cases += 1
            hit += int(formula(n, k)[0])
            cases += 1
    for m in range(1, 13):
        n = 2 ** m
        need([k for k in range(n) if formula(n, k)[0]] == [n - 1], "dyadic")
    for p in (3, 5, 7, 11, 13, 17, 19):
        for m in range(1, 5):
            n = p ** m
            need(sum(formula(n, k)[0] for k in range(n)) == 2 * m + 1, "odd prime powers")
    print("published rows=15; exact Artin products and reciprocity=%d; positive=%d" % (cases, hit))
    print("independent character-ring projections=%d; dyadic=12; odd prime powers=28" % trace_cases)


def mutations():
    # Replace executable expressions in separate physical source files.
    return (
        ("r = k + 1", "r = k + 2"),
        ("s = 2 * k + 1", "s = 2 * k - 1"),
        ("x = 2 * r + d * s", "x = r + d * s"),
        ("x = e * r + d * s", "x = e * r + s"),
        ("if e == 1:", "if e != 1:"),
        ("shift = 2 * d + 2", "shift = 2 * d"),
        ("shift = e + 2 * d", "shift = e + d"),
        ("x % n == 0", "x % n == 1"),
        ("for layer in range(2):", "for layer in range(1):"),
        ("(i - layer)", "(i + layer)"),
        ("if weight % n == 0:", "if weight % n == 1:"),
        ("a >= 2 or i >= b", "a >= 3 or i >= b"),
        ("i >= b or j >= c", "i > b or j >= c"),
        ("or j >= c:", "or j > c:"),
        ("c - d)", "c - 1)"),
        ("e - 1), c - d", "e), c - d"),
        ("(2 * n - 1) * a", "(2 * n + 1) * a"),
        ("+ i + 2 * j]", "+ i + j]"),
        ("(1, k + 1), (2,", "(1, k - 1), (2,"),
        ("(2, 2 * k + 1), (2 * n", "(2, 2 * k - 1), (2 * n"),
        ("(2 * n - 1, -k - 1)", "(2 * n - 1, k + 1)"),
        ("rel_deg = 4 * n - 2", "rel_deg = 4 * n"),
        ("rel_weight = -2 * (k + 1)", "rel_weight = 2 * (k + 1)"),
        ("(b, 2 * c, 2 * n):", "(b, c, 2 * n):"),
        ("== 2 * m + 1,", "== 2 * m - 1,"),
    )


def mutate():
    source = Path(__file__).read_bytes()
    marker = b"\ndef mutations():\n"
    main, rest = source.split(marker, 1)
    switches = ("-B", "-S", "-O") if sys.flags.optimize else ("-B", "-S")
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(mutations(), 1):
            old, new = old.encode("ascii"), new.encode("ascii")
            need(main.count(old) == 1, "ambiguous edit %d" % i)
            changed = main.replace(old, new) + marker + rest
            path = Path(td).joinpath("mutation_%02d.py" % i)
            path.write_bytes(changed)
            need(path.read_bytes() == changed and source != changed, "disk edit")
            proc = subprocess.run([sys.executable, *switches, str(path)], capture_output=True)
            need(proc.returncode == 1 and b"ValueError:" in proc.stderr, "surviving edit %d" % i)
    print("physical mutants rejected=%d/%d" % (len(mutations()), len(mutations())))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        need(not sys.argv[1:], "unknown argument")
        baseline()
