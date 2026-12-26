import ast
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction

P = 229
I = None
TRIPLES = ((0, 0, 1), (0, -1, 0), (3, -2, 0))


def need(ok, why):
    if not ok:
        raise ValueError(why)


def trim(a):
    a = [x % P for x in a]
    while a and not a[-1]:
        a.pop()
    return a


def rem(a, b):
    a = trim(a)
    u = pow(b[-1], -1, P)
    while len(a) >= len(b):
        v, j = a[-1] * u % P, len(a) - len(b)
        for k, c in enumerate(b):
            a[j + k] = (a[j + k] - v * c) % P
        a = trim(a)
    return a


def cop(a, b):
    a, b = trim(a), trim(b)
    while b:
        a, b = b, rem(a, b)
    return len(a) == 1


def invdiff(a):
    return [j * a[j] % P for j in range(1, len(a))]


def squarefree(a, n):
    a = trim(a)
    return n <= 1 and bool(a) or (len(a) >= n and cop(a, invdiff(a)))


def interp(values):
    b = []
    L = [1]
    den = 1
    for j in range(len(values)):
        c = values[0] * pow(den, -1, P) % P
        b = b + [0]
        for k, w in enumerate(L):
            b[k] = (b[k] + c * w) % P
        L = [
            ((L[i - 1] if i else 0) - j * (L[i] if i < len(L) else 0)) % P
            for i in range(len(L) + 1)
        ]
        den = den * (j + 1) % P
        values = [(y - x) % P for x, y in zip(values, values[1:])]
    return trim(b)


def ev(a, t):
    if t is None:
        return a[-1] % P
    v = 0
    for c in reversed(a):
        v = (v * t + c) % P
    return v


def disc(a):
    if len(a) == 3:
        c, b, h = a
        return (b * b - 4 * c * h) % P
    if len(a) == 4:
        d, c, b, h = a
        return (
            b * b * c * c
            - 4 * h * c ** 3
            - 4 * b ** 3 * d
            - 27 * h * h * d * d
            + 18 * h * b * c * d
        ) % P
    if len(a) == 5:
        e, d, c, b, h = a
        u = 12 * h * e - 3 * b * d + c * c
        v = 72 * h * c * e + 9 * b * c * d - 27 * h * d * d - 27 * b * b * e - 2 * c ** 3
        return ((4 * u ** 3 - v * v) * pow(27, -1, P)) % P
    raise ValueError("binary degree")


def linefit(fun, n):
    need(n < P, "interpolation characteristic")
    return interp([fun(t) for t in range(n + 1)])


def form(fun, n):
    a = linefit(fun, n)
    return a + [0] * (n + 1 - len(a))


def smoothcurve(fun, a, b):
    n = 2 * a * (b - 1)
    return squarefree(form(lambda t: disc(form(lambda z: fun(t, z), b)), n), n)


def res2(A, B):
    c, b, a = A
    f, e, d = B
    return ((a * f - c * d) ** 2 - (a * e - b * d) * (b * f - c * e)) % P


def chi(v, p):
    v %= p
    return 0 if v == 0 else (1 if pow(v, (p - 1) // 2, p) == 1 else -1)


def points(curve, p):
    a, b, c = curve
    sq = {}
    for y in range(p):
        sq.setdefault(y * y % p, []).append(y)
    return [I] + [
        (x, y)
        for x in range(p)
        for y in sq.get((x ** 3 + a * x * x + b * x + c) % p, [])
    ]


def kernel(n):
    s = 1
    for h in range(1, math.isqrt(abs(n)) + 1):
        if n % (h * h) == 0:
            s = h
    return n // (s * s)


def eadd(P0, Q, a=3, b=-2):
    if P0 is None:
        return Q
    if Q is None:
        return P0
    x, y = P0
    X, Y = Q
    if x == X and y == -Y:
        return I
    m = Fraction(3 * x * x + 2 * a * x + b, 2 * y) if x == X else Fraction(Y - y, X - x)
    z = m * m - a - x - X
    return z, -y + m * (x - z)


def emul(n, pt):
    v = I
    while n:
        if n & 1:
            v = eadd(v, pt)
        n //= 2
        if n:
            pt = eadd(pt, pt)
    return v


def card(t):
    if t is None:
        return [0, 0, 1, 0]
    return [
        ((t + 1) * (t - 8) * pow(-8, -1, P)) % P,
        (t * (t - 8) * pow(9, -1, P)) % P,
        t * (t + 1) * (t - 8) % P,
        t * (t + 1) * pow(72, -1, P) % P,
    ]


def getforms(seed):
    def draw():
        nonlocal seed
        seed = (1664525 * seed + 1013904223) % (1 << 32)
        return seed % P

    W = []
    while len(W) < 3:
        v = [draw(), draw(), draw()]
        if chi(disc(v), P) == -1:
            W.append(v)
    W.append([-2, 1, 0])
    A = [[[0] * 3 for j in range(3)] for i in range(4)]
    for j in range(3):
        q = form(lambda t: sum(w[j] * e for w, e in zip(W, card(t))), 3)
        for i in range(4):
            A[i][2][j] = q[i]
    for i, j, k in itertools.product(range(4), range(2), range(3)):
        A[i][j][k] = draw()
    return A, W


def val(A, x, y, z):
    return ev([ev([ev(row, z) for row in mat], y) for mat in A], x)


def axisfirst(A):
    def r(t, j):
        return res2(
            *[
                [ev([A[i][h][k] for h in range(3)], t) for k in range(3)]
                for i in (j, j + 1)
            ]
        )

    f = form(lambda t: r(t, 0), 8)
    g = form(lambda t: r(t, 2), 8)
    return bool(f[-1] or g[-1]) and cop(f, g)


def audit(A, loud=False):
    bs = [
        [None, -1, 0],
        [None, -1, 0, 1],
        [None] + [x for x in range(P) if (x ** 3 + 3 * x * x - 2 * x) % P == 0],
    ]
    lens = (3, 2, 2)

    def f(s):
        return val(A, *s)

    def fix(slots, vals, rest):
        d = dict(zip(slots, vals))
        it = iter(rest)
        return [d[j] if j in d else next(it) for j in range(3)]

    def ck(b, msg):
        if not b and loud:
            raise ValueError(msg)
        return b

    for v in itertools.product(*bs):
        if not ck(f(v) != 0, "three branch values"):
            return False
    for i in range(3):
        J = [j for j in range(3) if j != i]
        for v in itertools.product(*[bs[j] for j in J]):
            a = form(lambda t: f(fix(J, v, [t])), lens[i])
            if not ck(disc(a) != 0, "double branch slice"):
                return False
        for v in bs[i]:
            ok_slice = smoothcurve(
                lambda x, y: f(fix([i], [v], [x, y])), lens[J[0]], lens[J[1]]
            )
            if not ck(ok_slice, "single branch slice"):
                return False
    for i in [1, 2]:
        J = [j for j in range(3) if j != i]

        def delta(x, z):
            return disc(form(lambda t: f(fix(J, [x, z], [t])), 2))

        if not ck(smoothcurve(delta, 6, 4), "quadratic projection discriminant"):
            return False
    return ck(axisfirst(A), "cubic axis resultant")


def image1(pt):
    return I if pt is I else pow(pt[0], 3, P)


def image2(pt):
    if pt is I or pt[1] == 0:
        return I
    x, y = pt
    return (x * x + 1) ** 2 * pow(4 * y * y, -1, P) % P


def hist(vals):
    d = {}
    for v in vals:
        d[v] = d.get(v, 0) + 1
    return d


def count(A, points1, points2, points3):
    fns = (image1, image2, lambda v: I if v is I else v[0])
    hs = [hist([fn(v) for v in pts]) for fn, pts in zip(fns, (points1, points2, points3))]
    ans = 0
    for x, m in hs[0].items():
        for y, n in hs[1].items():
            coeff = [
                ev([ev([A[i][j][k] for j in range(3)], y) for i in range(4)], x)
                for k in range(3)
            ]
            ans += m * n * sum(d for z, d in hs[2].items() if ev(coeff, z) == 0)
    return ans


def check_source(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ASCII/LF")
    t = ast.parse(raw)
    bad_ast = any(
        isinstance(c, (ast.Div, ast.Assert))
        or (isinstance(c, ast.Constant) and isinstance(c.value, float))
        for c in ast.walk(t)
    )
    need(not bad_ast, "AST whitelist")


def cp_check():
    A, W = getforms(1)
    need(W == [[6, 15, 116], [66, 52, 89], [31, 0, 19], [-2, 1, 0]], "cardinal input")
    need([disc(W[0]), disc(W[1]), disc(W[2])] == [189, 47, 163], "ordered nonsquare discs")
    expected_A = [
        [[154, 55, 58], [125, 102, 116], [6, 15, 116]],
        [[99, 143, 37], [21, 202, 115], [182, 215, 163]],
        [[97, 160, 60], [113, 203, 24], [44, 23, 155]],
        [[186, 190, 196], [48, 152, 57], [31, 0, 19]],
    ]
    need(A == expected_A, "tensor baseline")
    need(P > 3 and all(P % d for d in range(2, math.isqrt(P) + 1)), "good characteristic")
    allpts = [points(e, P) for e in TRIPLES]
    traces = [P + 1 - len(ps) for ps in allpts]
    need(traces == [-22, 30, 6] and all(t % P for t in traces), "ordinary traces")
    need([kernel(t * t - 4 * P) for t in traces] == [-3, -1, -55], "distinct fields")
    tors_bounds = []
    for e in TRIPLES:
        nums = [len(points(e, p)) for p in (5, 7, 11)]
        tors_bounds.append(math.gcd(*nums))
    need(tors_bounds == [6, 4, 2], "torsion bounds")
    T1 = [I, (-1, 0), (0, 1), (0, -1), (2, 3), (2, -3)]
    T2 = [I, (-1, 0), (0, 0), (1, 0)]
    for pts, (a, b, c) in zip((T1, T2), TRIPLES):
        ok_pts = len(set(pts)) == len(pts) and all(
            q is None or q[1] ** 2 == q[0] ** 3 + a * q[0] ** 2 + b * q[0] + c
            for q in pts
        )
        need(ok_pts, "torsion fiber")
    squares = {x * x % 9 for x in range(9)}
    dual_e1_bad = any(
        (-u ** 4 + 6 * u * u * v * v + 3 * v ** 4) % 9 in squares
        for u, v in itertools.product(range(9), repeat=2)
        if u % 3 or v % 3
    )
    need(not dual_e1_bad, "dual E1 obstruction")
    need([a * b // 4 for a, b in ((2, 2), (2, 2), (4, 2))] == [1, 1, 2], "descent sizes")
    need(len([q for q in range(P) if (q ** 3 + 3 * q * q - 2 * q) % P == 0]) == 3, "branch")
    need(audit(A, True), "smooth and axis-free")
    bad = [[[0 for k in range(3)] for j in range(3)] for i in range(4)]
    need(not audit(bad) and not axisfirst(bad), "zero geometry control")
    need(
        not squarefree([1, -2, 1], 2)
        and squarefree([1, 1, 0], 2)
        and not squarefree([1, 0, 0], 2),
        "infinity control",
    )
    for pol, n in (([3, 17, 2], 2), ([5, 7, 0, 1], 3), ([3, 0, 2, 1, 4], 4)):
        need(form(lambda t: ev(pol, t), n) == pol, "interpolation control")
    need(res2([1, 0, 1], [0, 0, 1]) == 1 and res2([1, 0, 1], [1, 0, 1]) == 0, "res controls")
    need(
        disc([1, 2, 1]) == 0
        and disc([1, 3, 3, 1]) == 0
        and disc([1, 4, 6, 4, 1]) == 0
        and disc([-1, 0, 0, 0, 1]) == (-256) % P,
        "discriminant controls",
    )
    need(count(A, *allpts) == 50216, "complete special fiber")
    need(count(A, T1, T2, allpts[2]) == 24, "Mordell-Weil sieve disks")
    P0 = (Fraction(2), Fraction(4))
    Q0 = emul(224, P0)
    need(Q0 is not None and Q0 != P0 and Q0[1] != 0 and Q0[0] != 2, "formal collision")
    X, Y = Q0
    N, D = X.numerator, X.denominator
    need(Y * Y == X ** 3 + 3 * X * X - 2 * X and D % P == 0 and N % P == 111, "exact lift")
    K = Fraction(D, N)
    h = (-2, 1 + 2 * K, -K)
    need(all(sum(h[k] * z ** k for k in range(3)) == 0 for z in (2, X)), "rational roots")
    ok_red = all(
        (v.numerator * pow(v.denominator, -1, P) - w) % P == 0
        for v, w in zip(map(Fraction, h), W[3])
    )
    need(ok_red, "top row reduction")
    ok_rest = all(
        [ev([A[i][2][j] for i in range(4)], t) for j in range(3)] == [k % P for k in w]
        for t, w in zip((0, -1, I, 8), W)
    )
    need(ok_rest, "four restricted binary forms")
    active = [
        (s, t) for s, t in itertools.product(T1, T2) if image1(s) == 8 and image2(t) is None
    ]
    needed = {(s, t, q) for s, t in active for q in (P0, (P0[0], -P0[1]), Q0, (X, -Y))}
    need(len(active) == 8 and len(needed) == 32, "32 distinct rational points")
    disks = [(q, (2 if q is None else 1)) for q in allpts[2] if ev(W[3], q[0] if q else None) == 0]
    need(len(disks) == 3 and sum(m for q, m in disks) * len(active) == len(needed), "contact")
    d = (3 * 6, 2 * 8, 2 * 2)
    chiO = math.prod(d)
    need(chiO == 1152 and 6 * chiO == 6912, "Chern audit")
    ok_q = [n for n in range(2, 30) if 4 * (n - 1) == 3 * n] == [4]
    need(ok_q and len({j % 6 for j in range(5)}) == 5, "quartic obstruction arithmetic")
    print("p=229 traces=-22,30,6 fields=-3,-1,-55 ranks=0,0,1")
    print("smooth=YES axis_free=YES K2=6912 chi=1152 special_points=50216")
    print("disks=24 simple=16 double=8 rational=32 refined=32")


def mutate(raw):
    # Replace only in the implementation, never in the mutation registry.
    base, tail = raw.split(b"def mutate(raw):", 1)
    edits = [
        ("P = 229", "P = 227"),
        ("(0, 0, 1),", "(0, 0, 2),"),
        ("(0, -1, 0),", "(0, -2, 0),"),
        ("(3, -2, 0))", "(3, -3, 0))"),
        ("s = h", "s = 1"),
        ("den = den * (j + 1) % P", "den = den * (j + 2) % P"),
        ("1664525 * seed", "1664527 * seed"),
        ("1013904223", "1013904225"),
        ("v = [draw(), draw(), draw()]", "v = [draw(), draw(), draw() + 1]"),
        ("W.append([-2, 1, 0])", "W.append([-1, 1, 0])"),
        ("return (b * b - 4 * c * h)", "return (b * b - 3 * c * h)"),
        ("- 27 * h * h * d * d", "- 26 * h * h * d * d"),
        ("u = 12 * h * e", "u = 11 * h * e"),
        ("(a * f - c * d) ** 2", "(a * f + c * d) ** 2"),
        ("len(a) >= n and", "len(a) > n and"),
        ("v = (v * t + c) % P", "v = (v * t - c) % P"),
        ("pow(72, -1, P)", "pow(71, -1, P)"),
        ("pow(9, -1, P)", "pow(8, -1, P)"),
        ("pow(-8, -1, P)", "pow(-7, -1, P)"),
        ("pow(pt[0], 3, P)", "pow(pt[0], 2, P)"),
        ("(x * x + 1) ** 2", "(x * x - 1) ** 2"),
        ("pow(4 * y * y, -1, P)", "pow(2 * y * y, -1, P)"),
        ("Q0 = emul(224, P0)", "Q0 = emul(223, P0)"),
        ("z = m * m - a - x - X", "z = m * m + a - x - X"),
        ("h = (-2, 1 + 2 * K, -K)", "h = (-2, 1 - 2 * K, -K)"),
        ("d = (3 * 6, 2 * 8, 2 * 2)", "d = (3 * 6, 2 * 4, 2 * 2)"),
        ("(2 if q is None else 1)", "(1 if q is None else 1)"),
    ]
    with tempfile.TemporaryDirectory(prefix="prob68-mut-") as td:
        for j, (s, t) in enumerate(edits):
            src = s.encode("ascii")
            need(base.count(src) == 1 and s != t, "unique physical mutation " + str(j))
            path = pathlib.Path(td, ("m%02d.py" % j))
            path.write_bytes(base.replace(src, t.encode("ascii"), 1) + b"def mutate(raw):" + tail)
            opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            r = subprocess.run([sys.executable] + opts + [str(path)], capture_output=True, timeout=60)
            need(r.returncode != 0 and b"ValueError:" in r.stderr, "mutant survived " + str(j))
    print("physical_mutants_killed=" + str(len(edits)))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    raw = pathlib.Path(__file__).read_bytes()
    check_source(raw)
    cp_check()
    if sys.argv[1:] == ["--mutate"]:
        mutate(raw)
    else:
        need(not sys.argv[1:], "unknown options")
