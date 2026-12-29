"""Finite exact checks accompanying a separate analytic Baire-category argument."""
import ast
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Wrong(Exception):
    pass


def need(value, label):
    if not value:
        raise Wrong(label)


def words(d):
    return ["".join(t) for t in product("01", repeat=d)]


def bases(d):
    return [s for k in range(d + 1) for s in words(k)]


def contains(u, s):
    return s.startswith(u)


def code(u, v, s, t):
    return Q(int(contains(u, s)) + int(contains(v, t)), 2)


def witness(s, t, h):
    return (s[:h], t[:h])


def axis(s, t, a, b):
    return s == a or t == b


def tail(n):
    return Q(1, 2 ** n)


def rho(x, p):
    return sum(abs(z) ** k for z, k in zip(x, p))


def doubled(x):
    return tuple(2 * v for v in x)


def address(u, n, last):
    return u + "0" * (last - len(u)) + "1"


def graph(rects):
    last_s = last_t = 0
    res = []
    for n, (u, v) in enumerate(rects, 1):
        last_s = max(len(u), last_s + 1)
        last_t = max(len(v), last_t + 1)
        s = address(u, n, last_s)
        t = address(v, n, last_t)
        res.append((s, t))
    return res


def pick(p, length):
    i = 0
    out = []
    for k in range(1, length + 1):
        while i < len(p) and p[i] < k:
            i += 1
        if i == len(p):
            break
        out.append(i)
        i += 1
    return out


def translate(x, y):
    return tuple(a - b for a, b in zip(x, y))


def product_checks(d):
    pts = words(d)
    cols = bases(d)
    need(len(pts) == 2 ** d and len(set(pts)) == len(pts), "leaves")
    need(set(cols) == {s[:k] for s in pts for k in range(d + 1)}, "bases")
    rects = list(product(cols, repeat=2))
    for u in cols:
        for s in pts:
            need(contains(u, s) == (u == s[:len(u)]), "cylinder")
    for u, v in rects:
        for s, t in product(pts, repeat=2):
            z = code(u, v, s, t)
            need(z * 2 == (s[:len(u)] == u) + (t[:len(v)] == v), "scaled indicator")
    directed = 0
    for s, t, a, b in product(pts, repeat=4):
        need(axis(s, t, a, b) == (2 - int(s != a) - int(t != b) >= 1), "matching axes")
        if s != a and t != b:
            u, v = witness(s, t, d)
            delta = code(u, v, s, t) - code(u, v, a, b)
            need(delta == 1, "peak")
            directed += 1
        elif s == a and t != b:
            need(code("", t, s, t) - code("", t, a, b) == Q(1, 2), "vertical")
        elif t == b and s != a:
            need(code(s, "", s, t) - code(s, "", a, b) == Q(1, 2), "horizontal")
    need(directed == len(pts) ** 2 * (len(pts) - 1) ** 2, "peak count")
    pts2 = graph(rects)
    need(len(pts2) == len(rects), "graph size")
    ss, tt = zip(*pts2)
    need(len(set(ss)) == len(set(tt)) == len(rects), "row and column uniqueness")
    for (a, b), (u, v) in zip(pts2, rects):
        need(a.startswith(u) and b.startswith(v), "density")
        need(a[-1] == b[-1] == "1", "nonzero endpoints")
    return directed


def arithmetic():
    for p in product((1, 2, 5), repeat=3):
        x = (Q(-3, 8), Q(2, 7), Q(1, 3))
        need(rho(x, p) == sum(Q(n ** k, m ** k) for n, m, k in zip((3, 2, 1), (8, 7, 3), p)), "rho")
        need(doubled(x) == tuple(z + z for z in x), "double")
        need(rho(doubled(x), p) <= 2 ** max(p) * rho(x, p), "bounded doubling")
        y = tuple(reversed(x))
        dy = translate(x, y)
        need(all(z + b == a for z, b, a in zip(dy, y, x)), "translated origin")
    for k in range(1, 18):
        q = k + 1
        x = (Q(1, 2),)
        need(rho(x, (q,)) == Q(1, 2 ** q) and rho(doubled(x), (q,)) == 1, "Delta2 failure")
        need(tail(k) == sum(Q(1, 2 ** j) for j in range(k + 1, k + 7)) + Q(1, 2 ** (k + 6)), "tail")
        need(tail(k) > tail(k + 1), "tail descent")
    p = (3, 1, 1, 2, 2, 2, 1, 9, 1, 1, 1, 5, 1, 10)
    idx = pick(p, 8)
    need(idx == [0, 3, 7, 11, 13], "least sparse indices")
    need(all(p[i] >= j for j, i in enumerate(idx, 1)), "subsequence exponent")
    need(sum(Q(1, 2 ** p[i]) for i in idx) <= 1, "summable half tail")


def modular_witnesses():
    # Finite prefixes of a shell approaching a vector of modular less than one.
    for last in range(3, 18):
        p = tuple(range(3, last + 2))
        x = (Q(1, 2),) * len(p)
        y = x[:-1] + (Q(1),)
        need(rho(x, p) < Q(1, 4), "small shell limit")
        need(rho(y, p) >= 1, "shell")
        need(rho(translate(y, x), p) == Q(1, 2 ** p[-1]), "shell convergence")
    # Exact finite sums on selected cylinder pairs and a slice past an agreement prefix.
    rects = list(product(bases(2), repeat=2))
    p = tuple(range(2, len(rects) + 2))
    def vec(a, b):
        return tuple(code(u, v, a, b) for u, v in rects)
    x = vec("00", "00")
    need(rho(tuple(z * Q(1, 2) for z in x), p) < 1, "membership at scale one half")
    for s, t in product(words(2), repeat=2):
        diff = translate(vec(s, t), x)
        val = rho(diff, p)
        if s != "00" and t != "00":
            need(val >= 1, "full modular simultaneous change")
        elif val:
            first = next(i for i, z in enumerate(diff) if z)
            need(val <= tail(first), "first tail bound on slice")
        else:
            need(s == t == "00", "injectivity")
    # Small bounded-modular vectors stay small upon scaling by 1/epsilon.
    eps = Q(1, 2)
    for p in product((1, 2, 4), repeat=2):
        for x in product((Q(1, 16), Q(-1, 8), Q(1, 2), Q(0)), repeat=2):
            if rho(x, p) < eps ** max(p):
                need(rho(tuple(2*z for z in x), p) < 1, "Luxemburg bound")


def audit():
    path = Path(__file__)
    raw = path.read_bytes()
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "source")
    need(max(map(len, raw.splitlines())) <= 115, "width")
    tree = ast.parse(raw)
    need(not any(isinstance(v, (ast.Div, ast.Assert)) for v in ast.walk(tree)), "forbidden AST")
    need(not any(isinstance(v, ast.Constant) and isinstance(v.value, float) for v in ast.walk(tree)), "float")


def replacements():
    return [
        ('product("01",', 'product("00",'),
        ("range(d + 1) for s", "range(d) for s"),
        ("return s.startswith(u)", "return s.endswith(u)"),
        ("return s.startswith(u)", "return u.startswith(s)"),
        ("int(contains(v, t)), 2)", "int(contains(v, s)), 2)"),
        ("int(contains(u, s)) +", "int(contains(u, t)) +"),
        ("int(contains(v, t)), 2)", "int(contains(v, t)), 3)"),
        ("int(contains(u, s)) +", "int(contains(u, s)) -"),
        ("(s[:h], t[:h])", "(s[:h-1], t[:h])"),
        ("(s[:h], t[:h])", "(s[:h], t[:h-1])"),
        ("(s[:h], t[:h])", "(t[:h], s[:h])"),
        ("s == a or t == b", "s == a and t == b"),
        ("s == a or t == b", "s != a or t == b"),
        ("s == a or t == b", "s == a or t != b"),
        ("return Q(1, 2 ** n)", "return Q(1, 3 ** n)"),
        ("return Q(1, 2 ** n)", "return Q(1, 2 ** (n+1))"),
        ("sum(abs(z) ** k", "sum(z ** k"),
        ("sum(abs(z) ** k", "sum(abs(z) ** (k+1)"),
        ("sum(abs(z) ** k", "sum(abs(z) ** 1"),
        ("tuple(2 * v for", "tuple(3 * v for"),
        ("tuple(2 * v for", "tuple(v for"),
        ('+ "1"\n', '+ "0"\n'),
        ("max(len(u), last_s + 1)", "max(len(u), 1)"),
        ("max(len(v), last_t + 1)", "max(len(v), 1)"),
        ("res.append((s, t))", "res.append((t, s))"),
        ("p[i] < k:", "p[i] <= k:"),
        ("out.append(i)", "out.append(i + 1)"),
        ("tuple(a - b for", "tuple(b - a for"),
        ("tuple(a - b for", "tuple(a + b for"),
    ]


def mutate():
    src = Path(__file__).read_text(encoding="ascii")
    body, rest = src.split("def replacements():", 1)
    pairs = replacements()
    with tempfile.TemporaryDirectory() as d:
        path = Path(d, "changed.py")
        for i, (old, new) in enumerate(pairs):
            need(body.count(old) == 1, "site " + str(i))
            changed = body.replace(old, new) + "def replacements():" + rest
            compile(changed, "<mutation>", "exec")
            path.write_bytes(changed.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            rc = subprocess.run(cmd + [os.fspath(path), "--case"], capture_output=True)
            need(rc.returncode == 3 and rc.stdout.startswith(b"REJECT ") and not rc.stderr, "survivor " + str(i))
    print("PASS physical single-site mathematical mutations:", len(pairs))


def main():
    args = sys.argv[1:]
    if args == ["--mutate"]:
        audit()
        mutate()
    elif args in ([], ["--case"]):
        if not args:
            audit()
        arithmetic()
        modular_witnesses()
        totals = [product_checks(d) for d in (1, 2, 3)]
        print("PASS directed two-axis witnesses:", *totals, "bounded exponent triples: 27; half-tail levels: 17")
    else:
        raise Wrong("unknown arguments")


if __name__ == "__main__":
    try:
        main()
    except Wrong as exc:
        print("REJECT", exc)
        sys.exit(3)
