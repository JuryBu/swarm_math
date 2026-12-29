"""Exact finite shadows of coefficient change. Read manuscript.md for the infinite-dimensional arguments."""
import ast
import contextlib
import io
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(test, label):
    if not test:
        raise ValueError(label)


def basis(sizes, widths):
    return [(b, i, j) for b, sz in enumerate(sizes) for i in range(sz) for j in range(widths[b])]


def ract(x, e):
    b, i, j = x
    c, u, v = e
    return (b, i, v) if b == c and j == u else None


def lactstar(x, e):
    b, i, j = x
    c, u, v = e
    return (b, v, j) if b == c and i == u else None


def kernels(dom, cod, alg, act):
    """Unknown coefficients indexed by (output,input). Equations identify coefficients or force zero."""
    z = (None, None)
    nodes = [(t, s) for t in cod for s in dom]
    par = {u: u for u in nodes + [z]}

    def root(u):
        while u != par[u]:
            par[u] = par[par[u]]
            u = par[u]
        return u

    for e in alg:
        inverse = {ract(t, e): t for t in cod if ract(t, e) is not None}
        for s, t in itertools.product(dom, cod):
            nxt = act(s, e)
            left = (t, nxt) if nxt is not None else z
            right = (inverse[t], s) if t in inverse else z
            par[root(left)] = root(right)
    free = {}
    for node in nodes:
        q = root(node)
        if q != root(z):
            free.setdefault(q, []).append(node)
    return tuple(frozenset(c) for c in free.values())


def riesz(x, dom):
    b, i, j = x
    return frozenset(((b, j, v), (b, i, v)) for c, k, v in dom if c == b and k == i)


def multiplier(x, alg):
    b, i, j = x
    return frozenset(((b, i, v), (b, j, v)) for c, k, v in alg if c == b and k == j)


def induced(f, e):
    return frozenset((v, s) for t, s in f for v in [lactstar(t, e)] if v is not None) or None


def evaluation(x, maps):
    return frozenset(((b, j, i), f) for f in maps for (b, i, j), s in f if s == x)


def block_test(sizes, ns):
    mod = basis(sizes, ns)
    alg = basis(ns, ns)
    dual = kernels(mod, alg, alg, ract)
    can = [riesz(x, mod) for x in mod]
    check(set(can) == set(dual), "first-dual spans")
    for x, f in zip(mod, can):
        for e in alg:
            y = ract(x, e)
            target = riesz(y, mod) if y is not None else None
            check(induced(f, e) == target, "twisted dual right action")
    double = kernels(dual, alg, alg, induced)
    check(set(double) == {evaluation(x, dual) for x in mod}, "bidual via evaluation")
    mult = kernels(alg, mod, alg, ract)
    check(set(mult) == {multiplier(x, alg) for x in mod}, "multipliers via matrix units")
    check(len(mod) == len(dual) == len(double) == len(mult), "ranks")
    return len(mod)


def partitions(n):
    rows = [()]
    for _ in range(n):
        rows = [a + (j,) for a in rows for j in range(max(a, default=0) + 2)]
    return rows


def inside(a, colors):
    return all(not v or k != 0 for v, k in zip(a, colors)) and all(
        a[i] == a[j] for i in range(len(a)) for j in range(i) if colors[i] == colors[j]
    )


def commutative():
    total = pairs = both = 0
    for n in range(1, 7):
        hs = list(itertools.product(range(2), repeat=n))
        units = [tuple(int(i == j) for i in range(n)) for j in range(n)]
        for k in partitions(n):
            act = [tuple(int(t == j) for t in k) for j in set(k) if j]
            singles = {i for i in range(n) if k[i] and k.count(k[i]) == 1}
            zeros = {i for i in range(n) if k[i] == 0}
            for h in hs:
                supp = {i for i in range(n) if h[i]}
                ideal = all(inside(tuple(x * y for x, y in zip(h, e)), k) for e in units)
                ann = all(not any(x * y for x, y in zip(h, d)) for d in act)
                check(ideal == (supp <= singles), "compactification core")
                check(ann == (supp <= zeros), "commutative annihilator")
                check(not (ideal and ann and supp), "disjoint extensions")
                pairs += 1
            total += 1
            both += int(not singles and not zeros)
    check(total == 1154, "number of partial partitions")
    return total, pairs, both


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def unit(n, i, j):
    return tuple(tuple(int(s == i and t == j) for t in range(n)) for s in range(n))


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def tr(a):
    return tuple(zip(*a))


def matrix_rank(rows):
    piv = {}
    for row in rows:
        r = list(row)
        for i in sorted(piv):
            if r[i]:
                s = piv[i]
                q, h = r[i], s[i]
                r = [h * x - q * y for x, y in zip(r, s)]
        for i, x in enumerate(r):
            if x:
                g = math.gcd(*r)
                piv[i] = [y // g for y in r]
                break
    return len(piv)


def flatten(x):
    return tuple(t for row in x for t in row)


def linear_kernel(images):
    return len(images) - matrix_rank(images)


def d_equations(m, tags):
    """D is the subspace constant on each nonzero entry label and zero on zero labels."""
    known = {}
    eq = []
    for x, tag in zip(flatten(m), flatten(tags)):
        if tag:
            if tag in known:
                eq.append(x - known[tag])
            else:
                known[tag] = x
        else:
            eq.append(x)
    return eq


def matrix_case(tags, expected):
    n = len(tags)
    u = [unit(n, i, j) for i, j in itertools.product(range(n), repeat=2)]
    labels = sorted(set(flatten(tags)) - {0})
    ds = [tuple(tuple(int(t == k) for t in row) for row in tags) for k in labels]
    for x in ds:
        check(not any(d_equations(tr(x), tags)), "star closed")
        for y in ds:
            check(not any(d_equations(mm(x, y), tags)), "product closed")
    core = [tuple(k for a in u for k in d_equations(mm(x, a), tags)) for x in u]
    ann = [tuple(k for a in ds for k in flatten(mm(x, a))) for x in u]
    both = [c + l for c, l in zip(core, ann)]
    dims = (linear_kernel(core), linear_kernel(ann), linear_kernel(both))
    check(dims == expected, "matrix core and left annihilator")
    return dims


def tensor(a, b):
    return tuple(tuple(x * y for x in r for y in s) for r in a for s in b)


def calkin():
    for n in (2, 3, 4):
        p = unit(n, 0, 0)
        e = unit(n, 0, 1)
        # E01 annihilates p on the right but not on the left.
        check(not any(flatten(mm(e, p))) and mm(p, e) == e, "one-sided corona witness")
        for k in (1, 2, 4):
            rep = tensor(e, eye(k))
            check(matrix_rank(rep) == k, "unbounded ranks of amplifications")
            check(mm(tr(rep), rep) == tensor(unit(n, 1, 1), eye(k)), "amplified partial isometry")
        # Finite stages of (M_n tensor 1) inside M_(2n), with an extra diagonal projection.
        test = tensor(eye(n), unit(2, 0, 0))
        ds = [flatten(tensor(unit(n, i, j), eye(2))) for i, j in itertools.product(range(n), repeat=2)]
        check(matrix_rank(ds + [flatten(test)]) == n * n + 1, "proper unital replica")
    return 9


def tail_test(k):
    """k periodic phases modulo c0; the top-left entry of the algebra has one common scalar limit."""
    zero = ((0, 0), (0, 0))
    a = (unit(2, 0, 0),) * k
    one = [tuple(unit(2, i, j) if v == b else zero for v in range(k))
           for b, i, j in itertools.product(range(k), range(2), range(2))]

    def prod(x, y):
        return tuple(mm(v, w) for v, w in zip(x, y))

    def rel(x):
        other = [m[i][j] for m in x for i, j in ((0, 1), (1, 0), (1, 1))]
        return other + [m[0][0] - x[0][0][0] for m in x[1:]]

    def crel(x):
        return rel(prod(x, a)) + rel(prod(a, x))

    lm = [a] + [x for x in one if any(m[0][1] or m[1][1] for m in x)]
    cm = [a] + [x for x in one if any(m[1][1] for m in x)]
    check(linear_kernel([rel(prod(x, a)) for x in one]) == 1 + 2 * k, "tail LM dimension")
    check(all(not any(rel(prod(l, a))) for l in lm), "tail LM membership")
    check(linear_kernel([crel(x) for x in one]) == 1 + k, "tail two-sided multiplier dimension")
    check(all(not any(crel(x)) for x in cm), "tail two-sided basis")
    r = [tuple(y for l in lm for y in crel(prod(l, t))) for t in cm]
    check(linear_kernel(r) == 1 and not any(r[0]), "tail bidual conductor")
    check(any(crel(prod((unit(2, 0, 1),) * k, (unit(2, 1, 1),) * k))), "tail upper-right witness")
    return len(lm), len(cm)


def gm(z, w):
    a, b = z
    c, d = w
    return (a * c - b * d, a * d + b * c)


def star(z):
    return (z[0], -z[1])


def gaussian():
    grid = tuple(itertools.product(range(-1, 2), repeat=2))
    for z, w, b in itertools.product(grid, repeat=3):
        u = gm(star(z), w)
        check(gm(star(gm(z, b)), w) == gm(star(b), u), "complex dual action")
        check(gm(star(w), z) == star(u), "complex evaluation conjugation")
        check(gm(star(z), z) == (sum(t * t for t in z), 0), "positive norm square")
    return len(grid) ** 3


def verify():
    d = sum(block_test((r,), (n,)) for n in (1, 2, 3) for r in (1, 2, 3))
    d += block_test((1, 2, 3), (2, 1, 2))
    d += block_test((0, 1), (2, 3))
    check(d == 49, "total dimensions")
    tails = [tail_test(k) for k in (2, 3, 4, 5)]
    check(tails == [(5, 3), (7, 4), (9, 5), (11, 6)], "tail bases")
    n, pairs, both = commutative()
    dims = [
        matrix_case(((0, 0), (0, 0)), (0, 4, 0)),
        matrix_case(((1, 0), (0, 0)), (0, 2, 0)),
        matrix_case(((1, 0), (0, 1)), (0, 0, 0)),
        matrix_case(((1, 0), (0, 2)), (0, 0, 0)),
        matrix_case(((1, 2), (3, 4)), (4, 0, 0)),
        matrix_case(((1, 2, 0), (3, 4, 0), (0, 0, 0)), (0, 3, 0)),
        matrix_case(((1, 2, 0, 0), (3, 4, 0, 0), (0, 0, 1, 2), (0, 0, 3, 4)), (0, 0, 0)),
    ]
    print("matrix-unit systems=11; dimension total=%d; modular dual, evaluation bidual, multipliers equal" % d)
    print("partial partitions=%d; binary supports tested=%d; double-zero configurations=%d" % (n, pairs, both))
    print("four periodic one-sided multiplier models: bidual conductor dimension 1 in each")
    counts = len(dims), calkin(), gaussian()
    print("matrix subalgebras=%d; amplified ranks=%d; Gaussian scalar triples=%d" % counts)
    print("finite linear identities only; no finite test certifies infinite-dimensional reflexivity")


CHANGES = (
    ("m[0][0] - x[0][0][0]", "m[0][0] + x[0][0][0]"),
    ("m[0][1] or m[1][1]", "m[1][0] or m[1][1]"),
    ("crel(prod(l, t))", "crel(prod(t, l))"),
    ("return rel(prod(x, a)) + rel(prod(a, x))", "return rel(prod(x, a)) + rel(prod(x, a))"),
    ("j == u else None", "j == v else None"),
    ("(b, v, j) if b == c", "(b, u, j) if b == c"),
    ("if q != root(z):", "if q == root(z):"),
    ("if c == b and k == i)", "if c == b and k == j)"),
    ("(b, i, v), (b, j, v)", "(b, j, v), (b, i, v)"),
    ("((b, j, i), f)", "((b, i, j), f)"),
    ("if colors[i] == colors[j]", "if colors[i] != colors[j]"),
    ("k.count(k[i]) == 1", "k.count(k[i]) == 2"),
    ("if k[i] == 0}", "if k[i] != 0}"),
    ("ann == (supp <= zeros)", "ann == (supp <= singles)"),
    ("return len(images) - matrix_rank(images)", "return matrix_rank(images)"),
    ("eq.append(x - known[tag])", "eq.append(x + known[tag])"),
    ("d_equations(mm(x, a), tags)", "d_equations(x, tags)"),
    ("for a in ds for k in flatten(mm(x, a))", "for a in ds for k in flatten(x)"),
    ("int(s == i and t == j)", "int(s == i and t == i)"),
    ("rep = tensor(e, eye(k))", "rep = tensor(e, unit(k, 0, 0))"),
    ("test = tensor(eye(n), unit(2, 0, 0))", "test = tensor(eye(n), eye(2))"),
    ("(a * c - b * d, a * d + b * c)", "(a * c + b * d, a * d + b * c)"),
    ("return (z[0], -z[1])", "return (z[0], z[1])"),
)


def scan(data):
    check(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "source bytes")
    check(not data.startswith(b"#!") and max(map(len, data.splitlines())) <= 115, "source shape")
    nodes = ast.walk(ast.parse(data))
    check(not any(isinstance(v, (ast.Assert, ast.Div)) or
                  (isinstance(v, ast.Constant) and isinstance(v.value, (float, complex))) for v in nodes), "AST")


def mutate():
    src = Path(__file__).read_bytes()
    scan(src)
    body, controls = src.decode("ascii").split("\nCHANGES = ", 1)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    mode = "%d%d%d" % (int(sys.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)
    env = dict(os.environ, CHECK_CHILD_MODE=mode)
    with tempfile.TemporaryDirectory() as td:
        path = Path(td).joinpath("trial.py")
        for old, new in CHANGES:
            check(body.count(old) == 1 and "\n" not in old + new, "single physical substitution: " + old)
            trial = body.replace(old, new, 1) + "\nCHANGES = " + controls
            data = trial.encode("ascii")
            check(sum(a != b for a, b in zip(src.splitlines(), data.splitlines())) == 1, "one changed line")
            path.write_bytes(data)
            proc = subprocess.run([sys.executable] + flags + [str(path), "--child"], env=env, capture_output=True)
            ok = proc.returncode == 41 and proc.stderr == b"" and proc.stdout.startswith(b"KILLED: ")
            check(ok, "escaped: " + old)
    print("physical one-line mutants killed: %d/%d; child flags checked" % (len(CHANGES), len(CHANGES)))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", errors="strict", newline="\n")
    if sys.argv[1:] == ["--child"]:
        mode = "%d%d%d" % (int(sys.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)
        check(mode == os.environ.get("CHECK_CHILD_MODE"), "mode propagation")
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                verify()
        except ValueError as exc:
            print("KILLED: " + str(exc))
            return 41
        return 0
    scan(Path(__file__).read_bytes())
    verify()
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        check(not sys.argv[1:], "arguments")
    return 0


if __name__ == "__main__":
    sys.exit(main())
