"""Independent exact spot checks; no network, external modules or source manuscript required."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Reject(Exception):
    pass


def ck(tag, x, y):
    if x != y:
        raise Reject(tag)


def determinant(a):
    n = len(a)
    val = 0
    for s in itertools.permutations(range(n)):
        inv = sum(i < j and s[i] > s[j] for i in range(n) for j in range(n))
        val += (-1) ** inv * math.prod(a[i][s[i]] for i in range(n))
    return val


def prod(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def dress():
    m = [[2, 1], [3, 2]]
    u = [[2, -1], [-3, 2]]
    h = [[1, 3], [-2, 4]]
    x = [[5, 2], [1, 7]]
    i = [[1, 0], [0, 1]]
    o = [[0, 0], [0, 0]]

    def neg(a):
        return [[-e for e in row] for row in a]

    def block(a, b, c, d):
        return [v + w for v, w in zip(a + c, b + d)]

    p = block(x, m, neg(u), o)
    pi = block(o, neg(m), u, prod(prod(u, x), m))
    ck("Pinverse", prod(p, pi), block(i, o, o, i))
    d = prod(pi, block(i, o, o, o))
    ck("P' left", d, block(o, o, u, o))
    conj = prod(prod(block(i, neg(h), o, i), d), block(i, h, o, i))
    ck("four blocks", conj, block(neg(prod(h, u)), neg(prod(prod(h, u), h)), u, prod(u, h)))


def geom(x, y, k):
    head = y ** k if k >= 0 else x ** (-k)
    return head * F(1, 1 - x * y)


def coeff(x, y, s, t, k):
    # Independent four simple fractions for the full integrand, NOT a resolvent formula.
    return sum(F(h * j, (h - v) * (j - w)) * geom(h, j, k)
               for h, v in ((x, s), (s, x)) for j, w in ((y, t), (t, y)))


def arm(k, i, s, u):
    return (s ** (k - i) if k >= i else u ** (i - k)) * F(1, 1 - s * u)


def examples():
    u, v, d, e = F(1, 3), F(1, 4), F(-27, 20), F(1, 2)
    ga = (1 + d * u) * (1 + e * v) + d * e
    d0 = geom(v, u, 0) * (1 + d * e) + d * geom(v, u, 1) + e * geom(v, u, -1)
    ck("singular Gram", ga, F(-9, 160))
    ck("all amplitudes", d0, 0)
    ck("transverse per g", geom(v, u, 1) + e * geom(v, u, 0), F(10, 11))
    vals = []
    for n in (2, 3):
        ss = [F(i + 1, 11 + i) for i in range(n)]
        tt = [F(i + 2, 13 + 2 * i) for i in range(n)]
        mat = [[coeff(v, u, ss[i], tt[j], i - j) for j in range(n)] for i in range(n)]
        gram = []
        for i, s in enumerate(ss):
            row = []
            for j, t in enumerate(tt):
                k0 = max(i, j)
                terms = [arm(k, i, s, u) * arm(k, j, t, v) for k in range(k0 + 1)]
                row.append(sum(terms[:-1]) + terms[-1] * F(1, 1 - s * t))
            gram.append(row)
        # Kernel K = uv e0 e0^T.  det(I-L) follows from the bordered finite rank Schur system.
        dr = [arm(0, i, s, u) for i, s in enumerate(ss)]
        dc = [arm(0, j, t, v) for j, t in enumerate(tt)]
        border = [row + [p] for row, p in zip(gram, dr)]
        border.append([-u * v * g for g in dc] + [1 - u * v])
        gg, dd = determinant(gram), determinant(mat)
        ff = F(determinant(border), gg)
        ck("Gram, moment, compression", dd * (1 - u * v), gg * ff)
        ck("nontrivial chart", dd != 0 and gg != 0 and ff != 1, True)
        vals.append((dd, gg, ff))
    return vals


# Formal symmetric two-time flow on a ray, modulo t^5. Coefficients are derivatives at zero.
J = 4


def add(a, b):
    out = a.copy()
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def mul(a, b):
    out = {}
    for (i, k), x in a.items():
        for (j, l), y in b.items():
            if i + j <= J:
                ij = (i + j, k + l)
                out[ij] = out.get(ij, 0) + math.comb(i + j, i) * x * y
    return {k: v for k, v in out.items() if v}


def expo(gen):
    # Build the exact unscaled coefficients of exp(t GEN) in derivative coordinates.
    lay = {0: 1}
    out = {}
    for t in range(J + 1):
        out.update({(t, k): v for k, v in lay.items() if v})
        fresh = {}
        for k, v in lay.items():
            for l, w in gen.items():
                fresh[k + l] = fresh.get(k + l, 0) + v * w
        lay = fresh
    return out


def shift(x, n):
    return {(i, k + n): v for (i, k), v in x.items()}


def cut(x, m=None):
    return {(i, k): v for (i, k), v in x.items() if k >= 0 and (m is None or k < m)}


def neg(x):
    return {k: -v for k, v in x.items()}


def bil(x, y):
    out = [0] * (J + 1)
    for (i, k), v in x.items():
        for j in range(J + 1 - i):
            out[i + j] += math.comb(i + j, i) * v * y.get((j, k), 0)
    return tuple(out)


def seven():
    p = expo({1: 1, 2: -2})
    pinv = expo({1: -1, 2: 2})
    m = expo({-1: 1, -2: -2})
    minv = expo({-1: -1, -2: 2})
    b = mul(m, pinv)
    phi = expo({1: 1, -1: 1, 2: -2, -2: -2})

    def t(sym, v):
        return cut(mul(sym, v))

    def hank(v):
        return cut(mul(b, {(d, -k - 1): x for (d, k), x in v.items()}))

    def q(v):
        kv = hank(hank(v))
        return add(add(v, kv), hank(hank(kv)))

    def unit(i):
        return {(0, i): 1}

    def row(i, v):
        return bil(unit(i), t(p, v))

    def col(i):
        return t(m, unit(i))

    def entry(v, i):
        return bil(unit(i), v)

    for i, j in itertools.product(range(3), range(4)):
        qc = q(col(j))
        rectangle = t(phi, unit(j))
        ck("I", row(i, qc), entry(rectangle, i))
        for r in (1, 2):
            lhs = row(i, cut(shift(qc, -r)))
            finite = cut(shift(cut(t(pinv, rectangle), 3 + r), -r))
            ck("II", lhs, entry(t(p, finite), i))
            ck("III", row(i, q(shift(col(j), r))), row(j, cut(shift(q(col(i)), -r))))
            for a in range(r):
                ej = unit(a)
                h = hank(cut(shift(b, r - a - 1)))
                iv = row(i, q(ej))
                ck("IV", iv, entry(t(phi, t(minv, ej)), i))
                actual = row(i, q(h))
                ck("V eq7", actual, entry(neg(cut(shift(p, a - r))), i))
                ck("VI", bil(ej, qc), row(j, q(ej)))
                ck("VII", bil(h, qc), row(j, q(h)))


# Scalar meromorphic data: dictionary p -> {exponent: coefficient}, infinity is None.
# Finite powers are negative, infinity powers positive. Local expansions use z-p or z at infinity.
def choose(n, j):
    return F(math.prod(n - k for k in range(j)), math.factorial(j))


def power_at(src, n, dst, k):
    if src == dst:
        return int(k == n)
    if dst is None:
        j = n - k
        return choose(n, j) * (-src) ** j if j >= 0 else 0
    base = dst if src is None else dst - src
    if k < 0 or (n >= 0 and k > n):
        return 0
    return choose(n, k) * base ** (n - k)


def tau_bare(rs, ds, logs, vel):
    loc = list(rs)
    # JMU residues: regular derivative times singular variation.
    form = 0
    for p in loc:
        tangent = ds[p].copy()
        if p is not None:
            for n, c in rs[p].items():
                tangent[n - 1] = tangent.get(n - 1, 0) - n * c * vel[p]
            tangent[-1] = tangent.get(-1, 0) - logs[p] * vel[p]
        for n, v in tangent.items():
            k = -1 - n
            reg = sum(h * c * power_at(q, h - 1, p, k)
                      for q in loc if q != p for h, c in rs[q].items())
            reg += sum(w * power_at(q, -1, p, k) for q, w in logs.items() if q != p)
            if p is None and k == -1:
                reg -= sum(logs.values())
            form += (1 if p is None else -1) * reg * v
    # Different path: differentiate (8) at a moving evaluation point. Each rational
    # interaction is read as the jet of the other principal part, not a JMU product.
    closed = 0
    for idx, p in enumerate(loc[:-1]):
        for q in loc[idx + 1:]:
            motion = vel[p] - (vel[q] if q is not None else 0)
            for n, c in rs[p].items():
                k = -1 - n
                for h, val in rs[q].items():
                    jet = h * power_at(q, h - 1, p, k)
                    jetdot = h * (h - 1) * power_at(q, h - 2, p, k) * motion
                    closed -= (ds[p][n] * val + c * ds[q][h]) * jet + c * val * jetdot
        for q in loc:
            if q == p:
                continue
            motion = vel[p] - (vel[q] if q is not None else 0)
            for h, val in rs[q].items():
                a = power_at(q, h, p, 0)
                ap = h * power_at(q, h - 1, p, 0)
                closed += logs[p] * (ds[q][h] * a + val * ap * motion)
        for q in loc[idx + 1:-1]:
            closed += logs[p] * logs[q] * F(vel[p] - vel[q], p - q)
    ck("bare rational/log interactions", form, closed)
    return form


def tau_tests():
    p, q = F(3), F(5)
    logs = {p: F(1, 2), q: F(-2, 3)}
    rs = {p: {-1: 2, -2: -3, -4: 1}, q: {-1: 3, -3: -2}, None: {1: 2, 2: -1, 5: 1}}
    zeros = {v: {k: 0 for k in a} for v, a in rs.items()}
    vpq = {p: 0, q: 0}
    for x in (p, q):
        vel = dict(vpq)
        vel[x] = 1
        tau_bare(rs, zeros, logs, vel)
    for x in rs:
        for k in rs[x]:
            diff = {v: dict(a) for v, a in zeros.items()}
            diff[x][k] = 1
            tau_bare(rs, diff, logs, vpq)
    justlogs = {p: {}, q: {}, None: {}}
    ck("log-only", tau_bare(justlogs, justlogs, logs, {p: 1, q: 0}), F(1, 6))
    ck("braid exponent modulo integers", F(1, 2) * F(1, 3), F(1, 6))


def tau_shift(irregular):
    # a0=(z-b)^(-1), phi holomorphic on disk. M=phi(b), Hout=-M/(z-b).
    # We need only phi'/phi and dlog(phi), not special-function approximations.
    a, b = F(3), F(1, 4)
    lam = F(2, 3)
    coeffs = ({-1: 2, -2: -1}, {1: 2, 2: -3}) if irregular else ({}, {})
    s, w = coeffs
    for idx in range(4 + len(s) + len(w)):
        da, db, dc = (int(idx == k) for k in range(3))
        ds = {k: int(idx == j + 3) for j, k in enumerate(s)}
        dw = {k: int(idx == j + 3 + len(s)) for j, k in enumerate(w)}
        def grad():
            h = lam * F(1, b - a)
            return (h + sum(k * c * (b - a) ** (k - 1) for k, c in s.items())
                    + sum(k * c * b ** (k - 1) for k, c in w.items()))
        dm = dc + grad() * db - lam * da * F(1, b - a)
        dm += sum(ds[k] * (b - a) ** k - k * c * da * (b - a) ** (k - 1) for k, c in s.items())
        dm += sum(dw[k] * b ** k for k in w)
        # At the inside pole b use Hin(b)/M=grad. Others are exterior.
        dun = grad() * db
        sing = dict(ds)
        sing[-1] = sing.get(-1, 0) - lam * da
        for k, c in s.items():
            sing[k - 1] = sing.get(k - 1, 0) - k * c * da
        for k, c in sing.items():
            dun -= power_at(b, -1, a, -1 - k) * c
        for k, c in dw.items():
            dun += power_at(b, -1, None, -1 - k) * c
        ck("dressed JMU", dun, dm - dc)


def reductions():
    # The numerator of d_phi times dz is differentiated at fixed z.  The checks
    # below use actual monomials in local coordinates; degree is NOT a pole order.
    for lam in (-3, 0, 1, 4):
        for k in range(1, 8):
            h = {(-k - 1): -k}
            h[-k - 1] += lam
            ck("regular pivot", h[-k - 1] == 0, k == lam)
    for rho in (-6, -2, -1, 0, 3):
        for k in range(1, 9):
            # Exact derivative of z^rho z^k, divided by z^rho.
            ck("infinity exception", (k + rho == 0, k - 1 == -rho - 1),
               (k == -rho, k == -rho))
    # Symbol b=(1-uz)/(1-v/z), c=(1-v/z)/(1-uz). Read each Fourier
    # coefficient from two shifted geometric series, then contract the Hankels.
    u, v = F(1, 3), F(1, 4)
    def tail(x, k):
        return x ** k if k >= 0 else 0
    def pos(k):
        return tail(v, -k) - u * tail(v, 1 - k)
    def negc(k):
        return tail(u, k) - v * tail(u, k + 1)
    for i, j in itertools.product(range(7), repeat=2):
        got = sum(pos(i + l + 1) * negc(-j - l - 1) for l in range(3))
        ck("Hankel support", got, u * v if i == j == 0 else 0)


def tests():
    reductions()
    dress()
    data = examples()
    seven()
    tau_tests()
    tau_shift(False)
    tau_shift(True)
    return data


def lift():
    w, z, bw, cz = F(1, 3), F(5, 2), F(-2, 3), F(7, 8)
    u, v = (2, 3), (-1, 4)
    fo = (bw, 0, 0, 0, 0, 0)
    go = (0, 1, *v, *(z * x for x in v))
    fi = (0, -1, *(-w * x for x in u), *u)
    gi = (cz, 0, 0, 0, 0, 0)

    def pair(a, b):
        return sum(x * y for x, y in zip(a, b))

    ck("outer-inner", F(pair(fo, gi), z - w), F(bw * cz, z - w))
    ck("inner-outer", F(pair(fi, go), w - z), F(1, z - w) - pair(u, v))
    ck("diagonal", (pair(fi, gi), pair(fo, go)), (0, 0))


# A mutation changes a single line of actual mathematical code in a physical file.
# Only the program prefix is edited, never the mutation list or harness.
MUTATIONS = [
    ("neg(u), o)", "u, o)"),
    ("neg(prod(h, u)), neg", "prod(h, u), neg"),
    ("prod(prod(u, x), m)", "prod(prod(m, x), u)"),
    ("1 - x * y)", "1 + x * y)"),
    ("if k >= 0 else x ** (-k)", "if k >= 0 else y ** (-k)"),
    ("t), (t, y))", "t), (t, -y))"),
    ("1 - s * u)", "1 + s * u)"),
    ("+ d * e\n", "- d * e\n"),
    ("k0 = max(i, j)", "k0 = min(i, j)"),
    ("1 - s * t))", "1 + s * t))"),
    ("-u * v * g", "u * v * g"),
    ("[1 - u * v]", "[1 + u * v]"),
    ("(d, -k - 1): x", "(d, -k): x"),
    ("kv = hank(hank(v))", "kv = neg(hank(hank(v)))"),
    ("return add(add(v, kv), hank(hank(kv)))", "return add(v, kv)"),
    ("i), t(p, v))", "i), t(pinv, v))"),
    ("return t(m, unit(i))", "return t(minv, unit(i))"),
    ("shift(qc, -r)", "shift(qc, r)"),
    ("3 + r), -r)", "3 + r), 1 - r)"),
    ("q(shift(col(j), r))", "q(shift(col(j), -r))"),
    ("t(phi, t(minv, ej))", "t(phi, t(m, ej))"),
    ("shift(b, r - a - 1)", "shift(b, r - a)"),
    ("shift(p, a - r)", "shift(p, r - a)"),
    ("bil(ej, qc)", "bil(ej, col(j))"),
    ("bil(h, qc)", "bil(h, col(j))"),
    ("j = n - k", "j = k - n"),
    ("(-src) ** j", "src ** j"),
    ("- n * c * vel[p]", "+ n * c * vel[p]"),
    ("- logs[p] * vel[p]", "+ logs[p] * vel[p]"),
    ("(1 if p is None else -1)", "(-1 if p is None else 1)"),
    ("if q != p for h, c in rs[q].items()", "if q != p for h, c in rs[q].items() if h != -2"),
    ("jetdot = h * (h - 1)", "jetdot = h * (h + 1)"),
    ("ap * motion)", "ap * (-motion))"),
    ("grad() * db\n", "-grad() * db\n"),
    ("sing.get(-1, 0) - lam * da", "sing.get(-1, 0) + lam * da"),
    ("dun += power_at(", "dun -= power_at("),
    ("dun, dm - dc", "dun, dm + dc"),
    ("*(-w * x for x in u)", "*(w * x for x in u)"),
    ("*(z * x for x in v)", "*(-z * x for x in v)"),
]


def aud(data):
    s = data.decode("ascii")
    ck("physical format", (b"\r" not in data, data.endswith(b"\n"), data[:2] != b"#!"), (True, True, True))
    ck("columns", max(map(len, s.splitlines())) <= 115, True)
    tree = ast.parse(s)
    for node in ast.walk(tree):
        ck("integer arithmetic", type(node).__name__ in ("Div", "Assert"), False)
        if isinstance(node, ast.Constant):
            ck("integer literals", isinstance(node.value, (int, str, bytes, type(None))), True)
    return s


def real_mutations(s):
    where = s.index("# A mutation changes")
    prefix, rest = s[:where], s[where:]
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as home:
        for idx, (old, new) in enumerate(MUTATIONS):
            ck("unique mutation site " + str(idx), (prefix.count(old), old != new), (1, True))
            edited = prefix.replace(old, new, 1) + rest
            ck("one changed line", sum(x != y for x, y in zip(edited.splitlines(), s.splitlines())), 1)
            f = Path(home, "mut_%02d.py" % idx)
            f.write_bytes(edited.encode("ascii"))
            res = subprocess.run([sys.executable, *flags, str(f), "child", str(sys.flags.optimize)],
                                 capture_output=True, check=False, timeout=20)
            valid = (res.returncode == 17 and res.stdout.startswith(b"SEMANTIC:") and res.stderr == b"")
            ck("mutation escaped " + str(idx) + " " + repr(res.stdout[:50]), valid, True)


def main():
    if sys.argv[1:2] == ["child"]:
        if (not sys.flags.dont_write_bytecode or not sys.flags.no_site
                or sys.flags.optimize != int(sys.argv[2])):
            return 4
        try:
            tests()
            lift()
        except Reject as exc:
            print("SEMANTIC:" + str(exc))
            return 17
        return 0
    vals = tests()
    lift()
    s = aud(Path(__file__).read_bytes())
    real_mutations(s)
    print("Ambient section: Gram=-9/160; D/g=0; (dD/dd)/g=10/11")
    for n, triple in enumerate(vals, start=2):
        print("N=%d D=%s Gamma_det=%s det(I-L)=%s" % (n, *triple))
    print("Two-circle numerators, collective shift, seven Laurent blocks through degree 4: PASS")
    print("Bare and dressed JMU: Fuchsian, finite order 1/2/3/4 phases, polynomial infinity: PASS")
    print("Physical single-line mutants semantically rejected: %d/%d" % (len(MUTATIONS), len(MUTATIONS)))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Reject as error:
        print("FAIL:" + str(error))
        sys.exit(2)
