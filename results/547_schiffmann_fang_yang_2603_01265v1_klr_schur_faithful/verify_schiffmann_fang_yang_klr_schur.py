"""Exact certificates for the HN-local polynomial representation calculation (Python 3.9+)."""
import ast
import itertools as it
import math
import os
import pathlib
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, label):
    if not ok:
        raise ValueError("CHECK:" + label)


def chi(a, b):
    r, d = a
    s, e = b
    return r * s + r * e - s * d


def kr(a, b):
    x, y = a
    u, v = b
    return x * u + y * v - 2 * y * u


def tilt(a):
    r, d = a
    return (r + d, d)


def mat(p, q):
    a = (p, q)
    b = (2 - p, -q)
    return (a, b, b, a)


def positive(x):
    return x[0] > 0 or (x[0] == 0 and x[1] >= 0)


def cell_dim(c):
    return -sum(chi(c[j], c[i]) for i in range(4) for j in range(4)
                if i // 2 <= j // 2 and i % 2 <= j % 2)


def fiber_cap(p, q, b):
    return -p * b <= q <= (4 - p) * b


def balanced(deg, rank):
    return tuple((deg + j) // rank for j in range(rank))


def witness(p, q, b):
    # Return ambient line degrees, torsion length, intersection and common quotient.
    if p == 2:
        n = -q
        return balanced(-n, 2) * 2, 2 * n, (2, -n), (2, -n)
    if p == 1 and q < 0:
        return (q, q, -q, -q), 0, (1, q), (1, q)
    if p == 1:
        return (q,) + balanced(-q, 3), 0, (1, q), (1, q)
    a = min(q, 2 * b)
    return balanced(-a, 2) + balanced(a - q, 2), q, (0, q), (0, q)


def arithmetic():
    for r, s, d, e in it.product(range(4), range(4), range(-4, 5), range(-4, 5)):
        a, b = (r, d), (s, e)
        ck(chi(a, b) == kr(tilt(a), tilt(b)), "quiver Euler")
        ck(chi(a, b) + chi(b, a) == 2 * r * s, "symmetric Euler")
        ck(chi((1, d), (1, e)) == max(0, e-d+1) - max(0, d-e-1), "line cohomology")
    for t in range(10):
        count = 0
        span = 4 * t + 6
        for p, q in it.product(range(-1, 4), range(-span, span+1)):
            c = mat(p, q)
            adm = all(positive(x) for x in c)
            ck(adm == (p == 1 or (p == 0 and q >= 0) or (p == 2 and q <= 0)), "positive margins")
            if not adm:
                continue
            ck(cell_dim(c) == (-8, -9, -12)[p], "cell dimension")
            if not fiber_cap(p, q, t):
                continue
            lines, tors, meet, quot = witness(p, q, t)
            ck(sum(lines) + tors == 0 and len(lines) == 4, "ambient weight")
            ck(min(lines) >= -t and tors >= 0 and meet == quot == (p, q), "generated twist")
            count += 1
        ck(count == 10*t+3, "sharp global window")


def exps(bounds):
    return tuple(it.product(*(range(n + 1) for n in bounds)))


def alloc(total, slots):
    if not slots:
        if total == 0:
            yield ()
        return
    for n in range(total+1):
        for tail in alloc(total-n, slots-1):
            yield (n,) + tail


def fixed(degs, t, word):
    r = len(degs)
    s = len(word)
    for b in it.product(range(s), repeat=r):
        if tuple(b.count(j) for j in range(s)) != tuple(a for a, d in word):
            continue
        for v in it.product(range(s), repeat=t):
            def rec(j, future):
                if j < 0:
                    yield (b, v, tuple(sorted(future)))
                    return
                born = sum(degs[i] - sum(k for a, l, k in future if a == i)
                           for i in range(r) if b[i] == j)
                rem = word[j][1] - v.count(j) - born
                old = [i for i in range(r) if b[i] < j]
                for parts in alloc(rem, len(old)):
                    add = tuple((i, j, k) for i, k in zip(old, parts) if k)
                    yield from rec(j - 1, future + add)
            yield from rec(s-1, ())


def plus(a, b, factor=1):
    c = dict(a)
    for key, val in b.items():
        c[key] = c.get(key, 0) + factor * val
        if not c[key]:
            del c[key]
    return c


def prod(a, b, ds):
    out = {}
    for e, v in a.items():
        for f, w in b.items():
            g = tuple(x+y for x, y in zip(e, f))
            if all(x <= y for x, y in zip(g, ds)):
                out[g] = out.get(g, 0) + v*w
    return {k: v for k, v in out.items() if v}


def power(a, n, ds):
    z = {(0,)*len(ds): 1}
    for _ in range(n):
        z = prod(z, a, ds)
    return z


def variable(ds, j):
    return {tuple(int(i == j) for i in range(len(ds))): 1}


def scale_pow(t, n):
    return t ** n if n >= 0 else 0


def chars(degs, t, field, component, j, n):
    b, v, cuts = component
    ds = (1,)*t + tuple(k for i, l, k in cuts)
    unit = {(0,)*len(ds): 1}
    a, w = {}, {}
    for i, d in enumerate(degs):
        if b[i] > j:
            continue
        lin = plus({}, unit, field[i])
        for no, (row, stage, num) in enumerate(cuts):
            if row == i and stage > j:
                lin = plus(lin, variable(ds, t + no), -1)
                d -= num
        a = plus(a, power(lin, n, ds))
        if n:
            w = plus(w, power(lin, n-1, ds), n*d)
    for ix, birth in enumerate(v):
        if birth > j:
            continue
        u = field[len(degs)+ix]
        z = variable(ds, ix)
        linear = n * scale_pow(u, n-1)
        quad = n * (n-1) * scale_pow(u, n-2)
        a = plus(a, z, linear)
        w = plus(w, unit, linear)
        w = plus(w, z, -quad)
    return a, w


def primitive(d):
    g = math.gcd(*d.values()) if d else 1
    return {i: n // g for i, n in d.items()}


class Span:
    def __init__(self):
        self.rows = {}

    def add(self, v):
        v = primitive(v)
        while v:
            j = min(v)
            u = self.rows.get(j)
            if u is None:
                self.rows[j] = v
                return True
            v = primitive(plus({i: n * u[j] for i, n in v.items()}, u, -v[j]))
        return False


def components(degs, t, word):
    cs = list(fixed(degs, t, word))
    ds = [(1,)*t + tuple(k for i, j, k in c[2]) for c in cs]
    return cs, ds


def algebra_span(degs, t, word):
    cs, bounds = components(degs, t, word)
    weights = (2, 5, 11, 17, 23)[:len(degs)+t]
    size = sum(math.prod(k+1 for k in ds) for ds in bounds)
    unit = {(i, (0,)*len(ds)): 1 for i, ds in enumerate(bounds)}
    mon = Span()
    original = []
    def insert(v):
        if mon.add(v):
            original.append(v)
            return True
        return False
    insert(unit)
    for j in range(len(word)):
        for n in range(1, 2 + len(weights)*(2 + max((sum(ds) for ds in bounds), default=0))):
            pair = [chars(degs, t, weights, c, j, n) for c in cs]
            for flavor in range(2):
                gen = {(i, e): val for i, aw in enumerate(pair) for e, val in aw[flavor].items()}
                insert(gen)
    gens = original[:]
    for x in original:
        if len(mon.rows) == size:
            break
        for y in gens:
            val = {}
            for (i, e), a in x.items():
                for (l, f), b in y.items():
                    if i != l:
                        continue
                    g = tuple(h+k for h, k in zip(e, f))
                    if all(h <= k for h, k in zip(g, bounds[i])):
                        val[(i, g)] = val.get((i, g), 0) + a*b
            insert({i: a for i, a in val.items() if a})
    ck(len(mon.rows) == size, "global input span")
    return len(cs), size


def action_rank(t, dims):
    # Basis kernel h^base Out^a In^b acts through integration over In only.
    base = exps((1,)*t)
    rows = [(i, a) for i, ds in enumerate(dims) for a in exps(ds)]
    nr = len(rows)
    span = Span()
    for v, (i, a), (j, b) in it.product(base, rows, rows):
        op = {}
        for k, (l, c) in enumerate(rows):
            if l != j or tuple(x+y for x, y in zip(b, c)) != dims[j]:
                continue
            for w in base:
                f = tuple(x+y for x, y in zip(v, w))
                if max(f, default=0) <= 1:
                    op[((i, a, f), (k, w))] = 1
        ck(span.add(op), "convolution columns")
    ck(len(span.rows) == len(base)*nr*nr, "full correspondence rank")
    return len(span.rows)


def math_checks():
    arithmetic()
    ck(list(alloc(2, 2)) == [(0, 2), (1, 1), (2, 0)], "weak compositions")
    ck(balanced(-5, 2) == (-3, -2), "balanced degrees")
    ck(plus({1: 3}, {1: 2}, -1) == {1: 1}, "integral addition")
    ck(prod({(1,): 3}, {(0,): 2}, (2,)) == {(1,): 6}, "cup product")
    ck(prod({(1,): 1}, {(1,): 1}, (1,)) == {}, "nilpotence")
    ck(power({(1,): 2}, 2, (3,)) == {(2,): 4}, "power")
    ck(primitive({1: 6, 2: -9}) == {1: 2, 2: -3}, "primitive row")
    ck(variable((1, 2), 1) == {(0, 1): 1}, "variable")
    c = ((0,), (1,), ((0, 1, 2),))
    tmp = chars((4,), 1, (3, 7), c, 0, 2)
    ck(tmp == ({(0, 0): 9, (0, 1): -6, (0, 2): 1}, {(0, 0): 12, (0, 1): -4}), "line moments")
    tmp = chars((4,), 1, (3, 7), c, 1, 2)
    ck(tmp == ({(0, 0): 9, (1, 0): 14}, {(0, 0): 38, (1, 0): -2}), "torsion moments")
    results = []
    data = [((0,), 0), ((-1, 0), 1), ((0,), 1), ((0, 0), 1), ((-1,), 2)]
    for degs, t in data:
        r, d = len(degs), sum(degs) + t
        words = [((r, d),), ((r, d-1), (0, 1)), ((0, 1), (r, d-1))]
        dims = []
        sizes = []
        for w in words:
            cs, ds = components(degs, t, w)
            pieces, width = algebra_span(degs, t, w)
            ck(pieces == len(cs), "component count")
            dims.extend(x[t:] for x in ds)
            sizes.append(width)
        rk = action_rank(t, dims)
        expected = (2**t)*(1+2*r+2*t)**2
        ck(rk == expected, "opposite mixed flag ranks")
        results.append((r, d, t, sizes, rk))
    many = [((0, 1), 0, ((1, -1), (0, 2), (1, 0))),
            ((0,), 1, ((1, -2), (0, 1), (0, 2))),
            ((0,), 1, ((0, 1), (1, -2), (0, 2))),
            ((), 2, ((0, 1), (0, 1)))]
    for degs, t, w in many:
        ck(algebra_span(degs, t, w)[1] > 0, "long-flag span")
    pure = [((0, 2),), ((0, 1), (0, 1))]
    tors_dims = []
    sz = []
    for word in pure:
        cs, ds = components((), 2, word)
        sz.append(algebra_span((), 2, word)[1])
        tors_dims.extend(x[2:] for x in ds)
    rank = action_rank(2, tors_dims)
    ck(sz == [4, 8] and rank == 36, "length two torsion action")
    results.append((0, 2, 2, sz, rank))
    return results


# Physical mutations are applied to the executable prefix only.
MUTS = [
    ("r * e - s * d", "r * e + s * d"),
    ("2 * y * u", "2 * x * v"),
    ("(r + d, d)", "(r - d, d)"),
    ("(2 - p, -q)", "(2 - p, q)"),
    ("x[1] >= 0", "x[1] > 0"),
    ("i % 2 <= j % 2", "i % 2 < j % 2"),
    ("-p * b <= q", "-p * b < q"),
    ("(4 - p) * b", "(3 - p) * b"),
    ("(deg + j) // rank", "(deg - j) // rank"),
    ("2 * n, (2, -n)", "n, (2, -n)"),
    ("(q, q, -q, -q)", "(q, q, q, -q)"),
    ("balanced(-q, 3)", "balanced(q, 3)"),
    ("balanced(a - q, 2)", "balanced(q - a, 2)"),
    ("if total == 0:", "if total == 1:"),
    ("range(total+1)", "range(total)"),
    ("word[j][1] - v.count(j)", "word[j][1] + v.count(j)"),
    ("if b[i] < j]", "if b[i] > j]"),
    ("c.get(key, 0) + factor", "c.get(key, 0) - factor"),
    ("out.get(g, 0) + v*w", "out.get(g, 0) + v+w"),
    ("all(x <= y for x, y", "all(x < y for x, y"),
    ("in range(n):", "in range(n+1):"),
    ("int(i == j)", "int(i != j)"),
    ("d -= num", "d += num"),
    ("if b[i] > j:", "if b[i] >= j:"),
    ("if birth > j:", "if birth >= j:"),
    ("t + no), -1", "t + no), 1"),
    ("n-1, ds), n*d", "n-1, ds), n+d"),
    ("linear = n *", "linear = (n+1) *"),
    ("quad = n * (n-1)", "quad = n * (n+1)"),
    ("plus(w, z, -quad)", "plus(w, z, quad)"),
    ("n // g for i", "n * g for i"),
    ("!= dims[j]:", "== dims[j]:"),
    ("if max(f, default=0) <= 1:", "if max(f, default=0) < 1:"),
    ("2 * r * s", "r * s"),
    ("10*t+3", "10*t+1"),
    ("(-8, -9, -12)[p]", "(-8, -10, -12)[p]"),
    ("(1+2*r+2*t)**2", "(1+2*r+t)**2"),
    ("rank == 36", "rank == 32"),
]


def main():
    if sys.argv[1:]:
        sys.stderr.write("ERROR: unexpected CLI arguments\n")
        sys.exit(2)
    if (sys.flags.dont_write_bytecode, sys.flags.no_site) != (1, 1) or sys.flags.optimize not in (0, 1):
        sys.stderr.write("ERROR: run with -B -S (and optional -O)\n")
        sys.exit(3)
    source = pathlib.Path(__file__).read_bytes()
    ck(
        b"\r" not in source
        and source.endswith(b"\n")
        and not source.startswith(b"#!")
        and (b"bit_" + b"count") not in source
        and max(map(len, source.splitlines())) <= 115,
        "source format",
    )
    src = source.decode("ascii")
    tree = ast.parse(src, feature_version=(3, 9))
    ck(not any(type(x).__name__ in ("Div", "Assert") for x in ast.walk(tree)), "source syntax")
    ck(not any(type(getattr(x, "value", None)).__name__ == "fl" + "oat" for x in ast.walk(tree)), "numbers")
    answer = math_checks()
    prefix, tail = src.split("# Physical mutations", 1)
    drv_src = (
        "import importlib.util, sys\n"
        "sp = importlib.util.spec_from_file_location('mut', sys.argv[1])\n"
        "m = importlib.util.module_from_spec(sp)\n"
        "sp.loader.exec_module(m)\n"
        "m.math_checks()\n"
        "print('survived')\n"
    )
    with tempfile.TemporaryDirectory() as td:
        p = pathlib.Path(td).joinpath("mutant.py")
        drv = pathlib.Path(td).joinpath("run_mut.py")
        drv.write_bytes(drv_src.encode("ascii"))
        for a, b in MUTS:
            ck(prefix.count(a) == 1 and "\n" not in a+b, "mutation selector " + a)
            p.write_bytes((prefix.replace(a, b) + "# Physical mutations" + tail).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if not __debug__:
                cmd.append("-O")
            cmd.extend([str(drv), str(p)])
            run = subprocess.run(cmd, capture_output=True, timeout=45)
            err = run.stderr.splitlines()[-1:] or [b""]
            ck(run.returncode != 0 and err[0].startswith(b"ValueError: CHECK:"), "mutation survived " + a)
            ck(err[0].split(b":")[-1] not in (b"numbers", b"source syntax", b"source format"), "format kill")
    print("Sharp Example 2.14 windows checked: B=0..9; Euler and cell families checked.")
    for r, d, t, sz, rk in answer:
        print("alpha=(%d,%d) torsion=%d flag dimensions=%s kernel rank=%d" % (r, d, t, sz, rk))
    print("Extra multiple-jump, repeated-divisor and pure torsion input spans: full.")
    print("Physical one-line mathematical mutants rejected: %d." % len(MUTS))


if __name__ == "__main__":
    main()
