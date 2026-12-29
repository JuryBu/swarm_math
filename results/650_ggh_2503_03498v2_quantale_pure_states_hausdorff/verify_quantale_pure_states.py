"""Offline exact finite certificates for the quantized pure-state separation test."""
import ast
import itertools as it
import os
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(tag, truth):
    if not truth:
        raise ValueError("certificate:" + tag)


def g(a=0, b=0):
    return (F(a), F(b))


Z, ONE, II = g(), g(1), g(0, 1)


@lru_cache(None)
def add(x, y):
    a, b = x
    c, d = y
    return a + c, b + d


@lru_cache(None)
def mul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def neg(x):
    return -x[0], -x[1]


def conj(x):
    return x[0], -x[1]


def inv(x):
    d = x[0]**2 + x[1]**2
    return F(x[0], d), F(-x[1], d)


def dot(x, y):
    s = Z
    for a, b in zip(x, y):
        s = add(s, mul(a, b))
    return s


def row(n, i):
    return tuple(ONE if j == i else Z for j in range(n))


@lru_cache(None)
def basis(rows):
    a = [list(r) for r in rows if any(z != Z for z in r)]
    if not a:
        return ()
    m = 0
    for j in range(len(a[0])):
        p = next((k for k in range(m, len(a)) if a[k][j] != Z), None)
        if p is None:
            continue
        a[p], a[m] = a[m], a[p]
        scale = inv(a[m][j])
        a[m] = [mul(scale, t) for t in a[m]]
        for k in range(len(a)):
            if k != m:
                z = neg(a[k][j])
                a[k] = [add(x, mul(z, y)) for x, y in zip(a[k], a[m])]
        m += 1
    return tuple(tuple(r) for r in a[:m])


def contained(a, b):
    return basis(a + b) == b


def meet(a, b, n):
    return annihilator(basis(annihilator(a, n) + annihilator(b, n)), n)


def annihilator(a, n):
    piv = [next(j for j, z in enumerate(v) if z != Z) for v in a]
    rows = []
    for j in range(n):
        if j not in piv:
            v = list(row(n, j))
            for i, k in enumerate(piv):
                v[k] = neg(a[i][j])
            rows.append(tuple(v))
    return basis(tuple(rows))


def matrices(w, n):
    zero = (Z,) * n
    return tuple(tuple(u if i == k else zero for i in range(n)) for k in range(n) for u in w)


def mm(a, b):
    return tuple(tuple(dot(r, c) for c in zip(*b)) for r in a)


def star(a):
    return tuple(tuple(conj(x) for x in c) for c in zip(*a))


def ideal_product(a, b):
    return b if a else ()


O, B, L, R, C, T = 0, 1, 3, 5, 7, 15
Q = (O, B, L, R, C, T)
TAB = ((0, 0, 0, 0, 0, 0), (0, 1, 1, 5, 5, 5), (0, 3, 3, 15, 15, 15),
       (0, 1, 1, 5, 5, 5), (0, 3, 3, 15, 15, 15), (0, 3, 3, 15, 15, 15))


def lid(x):
    return int(bool(x & 2))


def rid(x):
    return int(bool(x & 4))


def rect(i, j):
    return ((B, R), (L, T))[i][j]


def times(x, y):
    return rect(lid(x), rid(y)) if x and y else O


def twin(x):
    return (x & 9) | ((x & 2) << 1) | ((x & 4) >> 1)


def le(x, y):
    return (x | y) == y


def h(w, v):
    if not w:
        return O
    return T if any(dot(u, v) != Z for u in w) else L


def checks_matrix(n):
    e = tuple(row(n, j) for j in range(n))
    t = tuple(II if j == 1 else ONE for j in range(n))
    fam = {(), e, basis((t,)), basis((t, e[-1]))}
    fam.update(basis(tuple(e[j] for j in range(n) if m & (1 << j))) for m in range(1 << n))
    fam.update(annihilator(w, n) for w in tuple(fam))
    fam = sorted(fam)
    for u in fam:
        check("double-annihilator", annihilator(annihilator(u, n), n) == u)
        for a in matrices(u, n):
            check("star-star", star(star(a)) == a)
            check("right-column", all(contained(basis((tuple(conj(z) for z in c),)), u) for c in zip(*star(a))))
        for v in fam:
            w = meet(u, v, n)
            check("meet-rank", len(w) + len(basis(u + v)) == len(u) + len(v))
            check("meet-order", contained(w, u) and contained(w, v))
            support = [set() for j in range(n)]
            for x, y in it.product(matrices(u, n), matrices(v, n)):
                q = mm(x, y)
                check("anti-multiplication", star(q) == mm(star(y), star(x)))
                check("single-row", sum(any(z != Z for z in r) for r in q) <= 1)
                for k, r in enumerate(q):
                    if any(z != Z for z in r):
                        support[k].add(r)
            check("product", all(basis(tuple(sorted(s))) == ideal_product(u, v) for s in support))
            for p in fam:
                if p != e and contained(ideal_product(u, v), p):
                    check("prime", contained(ideal_product(u, e), p) or contained(ideal_product(e, v), p))
    for x in e + (t,):
        m = annihilator(basis((x,)), n)
        check("maximal", len(m) == n - 1 and all(dot(r, x) == Z for r in m))
        check("h-full", h(e, x) == T and h((), x) == O and h(m, x) == L)
    return len(fam)


def qcheck():
    for i, x in enumerate(Q):
        for j, y in enumerate(Q):
            check("six-table", times(x, y) == TAB[i][j])
            check("six-dual", times(twin(y), twin(x)) == twin(times(x, y)))
            check("normalize", times(x, y) == times(times(x, T), times(T, y)))
            check("join", (x | y) in Q and twin(x | y) == (twin(x) | twin(y)))
            for z in Q:
                check("associative", times(x, times(y, z)) == times(times(x, y), z))
                check("distribute", times(x, y | z) == (times(x, y) | times(x, z)))


def bitpack(v):
    return sum(x << (4*i) for i, x in enumerate(v))


def unpack(k, n):
    return tuple((k >> (4*i)) & 15 for i in range(n))


def hull_flats(points, n):
    return {annihilator(basis(tuple(p for i, p in enumerate(points) if m & (1 << i))), n)
            for m in range(1 << len(points))}


def profiles(points, n):
    # All traces of h on this finite set: enlarge a common kernel to the span of its sampled rays.
    # A nonzero ideal may vanish on every sampled ray only if the sampled rays fail to span.
    flats = hull_flats(points, n)
    return {tuple(h(w, v) for v in points) for w in flats | {()}}


def pixelwise(x, y):
    return tuple(times(a, b) for a, b in zip(x, y))


def all_opens(points, n):
    hs = profiles(points, n)
    k = len(points)
    left, right = (L,)*k, (R,)*k
    atoms = set()
    for hh, gg in it.product(hs, repeat=2):
        block = pixelwise(tuple(twin(a) for a in gg), hh)
        one = pixelwise(right, block)
        for z in (block, one, pixelwise(block, left), pixelwise(one, left)):
            atoms.add(bitpack(z))
    opens = {0}
    for a in sorted(atoms):
        opens.update({a | b for b in opens})
    return {unpack(a, k) for a in opens}


def join(xs):
    z = O
    for x in xs:
        z |= x
    return z


def topology(points, n, expected, reduced):
    fs = all_opens(points, n)
    k = len(points)
    full = (T,)*k
    right = {pixelwise(f, full) for f in fs}
    left = {pixelwise(full, f) for f in fs}
    check("saturation", right <= fs and left <= fs)
    sep = set()
    for r, l in it.product(right, left):
        diag = join(pixelwise(r, l))
        for i, j in it.permutations(range(k), 2):
            if not le(times(r[i], l[j]), diag):
                sep.add((i, j))
    pairs = set(it.permutations(range(k), 2))
    check("strong", sep == (pairs if expected else set()))
    check("frechet", all(any(not le(f[i], f[j]) for f in fs) for i, j in pairs))
    check("regularized-ordinary", all(times(a, b) == times(times(a, T), times(T, b)) for a, b in it.product(Q,Q)))
    check("reduced", all(len(basis(points[:i] + points[i+1:])) < len(basis(points)) for i in range(k)) == reduced)
    witnesses = {(i, j) for i, j in pairs if any(
        a[i] == T and b[j] == T and not any(s == t == T for s, t in zip(a, b))
        for a, b in it.product(profiles(points, n), repeat=2))}
    check("kernel-cover", witnesses == sep)
    return (len(fs), len(sep))


def run():
    check("imaginary", mul(II, II) == g(-1) and conj(II) == g(0, -1))
    check("inverse", mul(g(2, -3), inv(g(2, -3))) == ONE)
    qcheck()
    counts = [checks_matrix(n) for n in (2, 3)]
    e, f = row(2, 0), row(2, 1)
    p, q = (ONE, ONE), (ONE, II)
    check("orthogonal", dot(e, f) == Z and dot(e, p) == ONE)
    cases = [topology((e, f), 2, True, True), topology((e, p), 2, True, True),
             topology((e, f, p), 2, False, False), topology((e, f, p, q), 2, False, False)]
    square = tuple((ONE, g(i), g(j)) for i, j in it.product((0, 1), repeat=2))
    cases += [topology(square, 3, True, False)]
    print("exact Gaussian rational row-ideal families:", *counts)
    print("quantale: 36 scalar products; restrictions (open count, ordered witness count):", cases)


# Mutation cases, applied to the implementation prefix only.
CHANGES = (
    ("gaussian-product", "a*c - b*d", "a*c + b*d"),
    ("conjugation", "return x[0], -x[1]", "return x[0], x[1]"),
    ("inverse", "F(-x[1], d)", "F(x[1], d)"),
    ("scalar-product", "s = add(s, mul(a, b))", "s = add(s, mul(conj(a), b))"),
    ("nullspace", "v[k] = neg(a[i][j])", "v[k] = a[i][j]"),
    ("matrix-product", "dot(r, c) for c in zip(*b)", "dot(c, r) for c in b"),
    ("ideal-product", "return b if a else ()", "return a if b else ()"),
    ("zero-ideal", "return b if a else ()", "return b"),
    ("meet", "return annihilator(basis(annihilator(a, n) + annihilator(b, n)), n)", "return basis(a + b)"),
    ("containment", "return basis(a + b) == b", "return basis(a + b) == a"),
    ("left-bit", "return int(bool(x & 2))", "return int(bool(x & 4))"),
    ("right-bit", "return int(bool(x & 4))", "return int(bool(x & 2))"),
    ("bottom-product", "if x and y else O", "if x and y else B"),
    ("rectangle", "((B, R), (L, T))", "((B, L), (R, T))"),
    ("involution", "(x & 9) | ((x & 2) << 1) | ((x & 4) >> 1)", "x"),
    ("order", "return (x | y) == y", "return (x | y) == x"),
    ("h-low", "for u in w) else L", "for u in w) else R"),
    ("h-zero", "if not w:\n        return O", "if not w:\n        return L"),
    ("support", "any(dot(u, v) != Z for u in w)", "all(dot(u, v) != Z for u in w)"),
    ("diagonal-join", "        z |= x", "        z &= x"),
    ("reduced-rank", "< len(basis(points))", "<= len(basis(points))"),
    ("cover", "not any(s == t == T", "not all(s == t == T"),
)


def selfcheck(src):
    check("ascii", src.isascii() and "\r" not in src)
    check("columns", max(map(len, src.splitlines())) <= 115)
    for node in ast.walk(ast.parse(src)):
        check("syntax", type(node).__name__ not in ("Div", "Assert"))
        if isinstance(node, ast.Constant):
            check("numeric-kind", type(node.value) in (str, bool, int, bytes, type(None), type(Ellipsis)))
    check("shebang", not src.startswith("#!"))


def flags():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutate(src):
    a, b = src.split("# Mutation cases,", 1)
    f = flags()
    opts = (["-B"] if f[0] else []) + (["-S"] if f[1] else []) + (["-" + "O"*f[2]] if f[2] else [])
    env = os.environ.copy()
    env["PURE_CHILD_FLAGS"] = ",".join(map(str, f))
    killed = []
    with tempfile.TemporaryDirectory() as d:
        for name, old, new in CHANGES:
            check("unique-" + name, a.count(old) == 1)
            blob = (a.replace(old, new) + "# Mutation cases," + b).encode("ascii")
            file = Path(d, "case.py")
            file.write_bytes(blob)
            proc = subprocess.run([sys.executable, *opts, str(file), "--child"], env=env, capture_output=True)
            check("kill-" + name, proc.returncode == 7 and proc.stderr == b"" and proc.stdout.startswith(b"KILL "))
            killed.append((name, proc.stdout.decode("ascii").strip()))
    for name, msg in killed:
        print(name, msg)
    print("physical mathematical changes:", len(killed), "killed;", 0, "survivors")


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        check("child-flags", os.environ.get("PURE_CHILD_FLAGS") == ",".join(map(str, flags())))
        try:
            run()
        except ValueError as err:
            if not str(err).startswith("certificate:"):
                raise
            print("KILL", str(err))
            sys.exit(7)
    else:
        code = Path(__file__).read_bytes().decode("ascii")
        selfcheck(code)
        if sys.argv[1:] == ["--mutate"]:
            mutate(code)
        else:
            check("command", len(sys.argv) == 1)
            run()
