"""Exact witnesses, finite identities and mutation controls; no numerical proof of universality."""
import ast
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def fail(tag):
    raise ValueError("CHECK:" + tag)


def chk(tag, condition):
    if not condition:
        fail(tag)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def outer(v):
    return [[i * j for j in v] for i in v]


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def add(a, b, k=1):
    return [[x + k * y for x, y in zip(row, col)] for row, col in zip(a, b)]


def scale(k, a):
    return [[k * x for x in row] for row in a]


def diag(v):
    return [[x * int(i == j) for j in range(len(v))] for i, x in enumerate(v)]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def msum(xs, n):
    v = scale(0, eye(n))
    for a in xs:
        v = add(v, a)
    return v


def pw(a, k):
    y = eye(len(a))
    for _ in range(k):
        y = mm(y, a)
    return y


def distinct(ms, r):
    """Boolean subset recurrence counts every order, even for equal matrix values."""
    n = len(ms[0])
    rows = {0: eye(n)}
    for _ in range(r):
        new = {}
        for used, val in rows.items():
            for i, a in enumerate(ms):
                bit = 1 << i
                if used & bit:
                    continue
                nxt = used | bit
                old = new.get(nxt, scale(0, eye(n)))
                new[nxt] = add(old, mm(val, a))
        rows = new
    return sum(tr(v) for v in rows.values())


def cubic(ms):
    s = msum(ms, len(ms[0]))
    a = sum(tr(pw(f, 3)) for f in ms)
    b = sum(tr(mm(pw(f, 2), s)) for f in ms)
    t = tr(pw(s, 3))
    d = distinct(ms, 3)
    e = sum(tr(mm(f, pw(add(scale(4, f), s, -3), 2))) for f in ms)
    chk("cubic inclusion", d == t - 3 * b + 2 * a)
    chk("cubic square", 8 * d + t == e)
    chk("negativity criterion", (d < 0) == (e < t))
    chk("upper deficit", t - d == a + 3 * (b - a) and b >= a > 0)
    return d, t, e


def witnesses():
    simplex = [outer(v) for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    d, t, e = cubic(simplex)
    chk("tetrahedron", (d, t, e) == (-24, 192, 0))
    chk("tetrahedron Gram", msum(simplex, 3) == scale(4, eye(3)))
    seed = [outer(v) for v in ((1, 0), (1, 2), (1, -2))]
    chk("planar", cubic(seed)[:2] == (-18, 539))
    for r in range(3, 9):
        ms = seed + [eye(2) for _ in range(r - 3)]
        chk("padded sign", distinct(ms, r) == -3 * math.factorial(r))
        s = msum(ms, 2)
        chk("padded mass", tr(pw(s, r)) == r ** r + (r + 5) ** r)
    for n, r in ((5, 2), (9, 4), (7, 3), (3, 4)):
        ds = distinct([[[1]]] * n, r)
        chk("falling", ds == math.prod(range(n - r + 1, n + 1)))
    chk("strict cubic upper", cubic([[[2]], [[1]], [[3]], [[4]]])[0] == 300)


def point_cycle(ps):
    """Rank-one coordinate blocks. P1[i_r,i_1] P2[i_1,i_2] ... Pr[i_{r-1},i_r]."""
    ans = 0
    for key in itertools.permutations(range(len(ps[0])), len(ps)):
        term = 1
        for k, p in enumerate(ps):
            term *= p[key[k - 1]][key[k]]
        ans += term
    return ans


def alternating(ps, z, den):
    v = mm(ps[0], z)
    for p in ps[1:]:
        refl = add(scale(2, p), eye(len(z)), -den)
        v = mm(mm(v, refl), z)
    return tr(v)


def weight(signs):
    p = [1]
    for s in signs:
        q = p + [0]
        for k, u in enumerate(p):
            q[k + 1] += s * u
        p = q
    return p


def layers():
    n = 5
    h = [[5 * int(i == j) - 2 for j in range(n)] for i in range(n)]
    den = 25
    chk("Householder", mm(h, h) == scale(den, eye(n)))
    ps = [msum((outer(v) for v in h[:k]), n) for k in range(1, n + 1)]
    for k, p in enumerate(ps, 1):
        chk("projection", mm(p, p) == scale(den, p) and tr(p) == k * den)
    for ranks in ((1, 3, 2), (2, 4, 2, 3), (1, 2, 4, 3, 1), (1, 2, 3, 4, 5, 2)):
        r = len(ranks)
        seq = [ps[k - 1] for k in ranks]
        target = point_cycle(seq)
        coeffs = [0] * (n + 1)
        lim = min(ranks) * den ** r
        for signs in itertools.product((-1, 1), repeat=n):
            v = alternating(seq, diag(signs), den)
            chk("anchor trace norm", abs(v) <= lim)
            if len(set(signs)) == 1:
                chk("aligned endpoints", v == signs[0] ** r * lim)
            for j, u in enumerate(weight(signs)):
                coeffs[j] += v * u
        lead = (coeffs + [0])[r]
        chk("leading extraction", lead == 2 ** (n + r - 1) * target)
        chk("degree", not any(coeffs[r + 1:]))
        chk("signed layers", (2 - r) * lim <= r * target <= r * lim)
    # Integrate a finite step spectrum: all triples of thresholds, not just identical slots.
    chosen = (ps[3], ps[1], ps[0])
    g = msum(chosen, n)
    terms = [point_cycle(q) for q in itertools.product(chosen, repeat=4)]
    chk("mixed layer integral", sum(terms) == point_cycle([g] * 4))
    volume = sum(min(q) for q in itertools.product((4, 2, 1), repeat=4))
    chk("minimum layer volume", den ** 4 * volume == tr(pw(g, 4)))
    chk("quartic signed", -tr(pw(g, 4)) <= 2 * sum(terms) <= 2 * tr(pw(g, 4)))


def chebyshev():
    u, v = [1], [0, 1]
    for r in range(2, 14):
        q = [0] + [2 * t for t in v]
        for j, t in enumerate(u):
            q[j] -= t
        u, v = v, q
        chk("Chebyshev leading", v[-1] == 1 << (r - 1))
        chk("Chebyshev endpoints", sum(v) == 1 and sum(t * (-1) ** j for j, t in enumerate(v)) == (-1) ** r)


def verify():
    witnesses()
    layers()
    chebyshev()


# MUTATION TABLE: edits affect only the executable prefix above this marker.
EDITS = [
    ("x * y for x, y", "x + y for x, y"),
    ("x + k * y", "x - k * y"),
    ("sum(row[i]", "sum(row[0]"),
    ("new[nxt] = add(old, mm(val, a))", "new[nxt] = mm(val, a)"),
    ("if used & bit:", "if not used & bit:"),
    ("d == t - 3 * b + 2 * a", "d == t - 2 * b + 2 * a"),
    ("8 * d + t == e", "7 * d + t == e"),
    ("s, -3), 2)", "s, -2), 2)"),
    ("(e < t)", "(e > t)"),
    ("a + 3 * (b - a)", "a + 2 * (b - a)"),
    ("(-1, -1, 1))", "(-1, 1, 1))"),
    ("(1, -2))", "(1, -1))"),
    ("eye(2) for _ in range(r - 3)", "scale(2, eye(2)) for _ in range(r - 3)"),
    ("-3 * math.factorial(r)", "-3 * math.factorial(r - 1)"),
    ("(r + 5) ** r", "(r + 4) ** r"),
    ("p[key[k - 1]][key[k]]", "p[key[k]][key[k]]"),
    ("ans += term", "ans -= term"),
    ("scale(2, p), eye(len(z)), -den", "scale(3, p), eye(len(z)), -den"),
    ("v = mm(mm(v, refl), z)", "v = mm(v, refl)"),
    ("q[k + 1] += s * u", "q[k + 1] -= s * u"),
    ("5 * int(i == j) - 2", "5 * int(i == j) - 1"),
    ("for v in h[:k]", "for v in h[:k - 1]"),
    ("v == signs[0] ** r * lim", "v == lim"),
    ("2 ** (n + r - 1) * target", "2 ** (n + r) * target"),
    ("min(q) for q", "max(q) for q"),
    ("terms = [point_cycle(q)", "terms = [point_cycle([q[0]] * 4)"),
    ("[2 * t for t in v]", "[3 * t for t in v]"),
    ("q[j] -= t", "q[j] += t"),
]


def style(path):
    raw = path.read_bytes()
    chk("ascii-lf", raw.isascii() and b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"))
    chk("width", max(map(len, raw.splitlines())) <= 115)
    tree = ast.parse(raw)
    chk("no bare assert", not any(isinstance(n, ast.Assert) for n in ast.walk(tree)))
    chk("no div", not any(isinstance(n, ast.Div) for n in ast.walk(tree)))
    chk("no floats", not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)))


def mutants(path):
    mark = "# MUTATION TABLE:"
    head, tail = path.read_text(encoding="ascii").split(mark, 1)
    with tempfile.TemporaryDirectory(prefix="hr-reflections-") as tmp:
        for i, (before, after) in enumerate(EDITS, 1):
            chk("unique edit " + str(i), head.count(before) == 1)
            p = Path(tmp).joinpath("m%02d.py" % i)
            p.write_bytes((head.replace(before, after, 1) + mark + tail).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            out = subprocess.run(cmd + [os.fspath(p), "--child"], capture_output=True)
            chk("semantic kill " + str(i), out.returncode == 1 and out.stderr.startswith(b"CHECK:"))
            print("M%02d" % i, out.stderr.decode("ascii").strip())
    print("KILLED", len(EDITS))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    path = Path(__file__)
    if "--child" not in sys.argv:
        style(path)
    verify()
    if "--mutate" in sys.argv:
        mutants(path)
    print("PASS: cubic SOS; sharp simplex; planar padding; signed anchors; coefficient and spectral layers.")


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        sys.exit(1)
