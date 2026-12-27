"""Independent, exact audit. Run with -B -S, optionally -O, optionally --mutations."""
import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Reject(Exception):
    pass


def ck(ok, why):
    if not ok:
        raise Reject(why)


def inv(x):
    return x.inv() if isinstance(x, Jet) else Q(x) ** -1


def cubic(x):
    return ((3 * x - Q(9, 2)) * x + Q(5, 2)) * x


def rat(x, c):
    return (1 + c) * x * inv(1 + c * x)


class Jet:
    """Taylor polynomial modulo z^3. Slots are coefficients, not derivatives."""
    def __init__(self, a=0, b=0, c=0):
        self.a, self.b, self.c = Q(a), Q(b), Q(c)

    @staticmethod
    def lift(x):
        return x if isinstance(x, Jet) else Jet(x)

    def __add__(self, x):
        d = self.lift(x)
        return Jet(self.a + d.a, self.b + d.b, self.c + d.c)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.a, -self.b, -self.c)

    def __sub__(self, x):
        return self + -self.lift(x)

    def __rsub__(self, x):
        return self.lift(x) + -self

    def __mul__(self, x):
        d = self.lift(x)
        return Jet(self.a * d.a, self.a * d.b + self.b * d.a,
                   self.a * d.c + self.b * d.b + self.c * d.a)

    __rmul__ = __mul__

    def inv(self):
        v = inv(self.a)
        return Jet(v, -self.b * v ** 2, self.b ** 2 * v ** 3 - self.c * v ** 2)


class Poly(dict):
    """Sparse polynomial in (c,x); exact coefficient equality via cleaned dictionaries."""
    def __init__(self, x=0):
        if isinstance(x, dict):
            super().__init__({k: v for k, v in x.items() if v})
        else:
            super().__init__({(0, 0): Q(x)} if x else {})

    def __add__(self, b):
        r = dict(self)
        for k, v in Poly(b).items():
            r[k] = r.get(k, 0) + v
        return Poly(r)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, b):
        return self + -Poly(b)

    def __rsub__(self, b):
        return Poly(b) + -self

    def __mul__(self, b):
        r = {}
        for (i, j), u in self.items():
            for (k, l), v in Poly(b).items():
                t = (i + k, j + l)
                r[t] = r.get(t, 0) + u * v
        return Poly(r)

    __rmul__ = __mul__

    def __pow__(self, n):
        r = Poly(1)
        for _ in range(n):
            r = r * self
        return r

    def dx(self):
        return Poly({(i, j - 1): j * u for (i, j), u in self.items() if j})


def symbolic():
    c, x = Poly({(1, 0): 1}), Poly({(0, 1): 1})
    d, b = 1 + c * x, (1 + c) * x
    h = d - b
    p = b.dx() * d - b * d.dx()
    pp = p.dx() * d - 2 * p * d.dx()
    ck(h == 1 - x and p == 1 + c, "first derivatives")
    ck(pp == -2 * c * (1 + c), "second derivative")
    nw = 3 * p ** 2 + 2 * h * pp
    ck(nw == (1 + c) * (3 - c + 4 * c * x), "curvature numerator")
    # theta=x*p/(d*h); chi over common denominator 2*d*h*p.
    denom = 2 * d * h * p
    chi = denom + 2 * x * p ** 2 + x * pp * h
    ck(chi * (1 - x) == denom, "chi identity")
    ck(x * p * (1 - x) == (1 + c) * x * h, "theta identity")
    cm = 2 * chi - denom - 2 * x * p ** 2
    ck(cm * d * (1 - x) == (1 + c * x ** 2) * denom, "uniform barrier")
    ck(Q(5 - 3, 4 * 5) == Q(1, 10), "curvature interval")


def data(f, y):
    g = f(Jet(y, 1))
    h = 1 - g.a
    L = g.b * inv(h)
    th = y * L
    return L, th, 1 + th + y * g.c * inv(g.b)


def factors(f, xx):
    x = [1] + list(xx) + [0]
    return [inv(a * (1 - f(b))) for a, b in zip(x, x[1:])]


def coord(x, t, speed):
    return Jet(x, speed, (2 - t) * speed ** 2 * inv(2 * x))


def hessian():
    count = 0
    grid = [Q(1, 17), Q(2, 5), Q(3, 4)]
    for f in (cubic, lambda x: rat(x, 5)):
        for x, y, ti, tj in itertools.product(grid, grid, (1, 2, Q(3, 2)), (0, 1, 2, Q(2, 3))):
            L, th, chi = data(f, y)
            dd = (2 * chi - tj) * inv(th)
            for A, B in ((1, 0), (0, 1), (1, 1), (-2, 3)):
                X, Y = coord(x, ti, x * A), coord(y, tj, B * inv(L))
                F = inv(X * (1 - f(Y)))
                got = 2 * F.c * inv(F.a)
                want = ti * A ** 2 - 2 * A * B + dd * B ** 2
                ck(got == want, "internal Hessian")
                E = inv(1 - f(Y))
                ck(2 * E.c * inv(E.a) == dd * B ** 2, "entrance Hessian")
                Z = inv(coord(x, 0, x * A))
                ck(Z.c == 0, "affine exit")
                count += 1
    return count


def pivots():
    # Exact irreducible PSD example, including the zero final Schur complement.
    d = Q(2)
    arr = [d]
    for j in (2, 3):
        d = 2 - 2 * inv(d)
        arr.append(d)
    ck(arr == [2, 1, 0], "zero last pivot")
    # Synthetic coefficient family chi=1+x, theta=4(1+x), n=2 (not claimed to be a law).
    # d1 approaches 2 strictly from above; d2 tends to zero without attaining it.
    for k in (2, 10, 100, 10000):
        x, y = Q(1, k), Q(1, 5)
        d1 = 2 * (1 + x)
        d2 = 2 * (1 + y) - 4 * (1 + y) * inv(d1)
        ck(0 < d2 == 2 * (1 + y) * x * inv(1 + x), "unattained infimum")
    for n in range(1, 18):
        d = None
        for j in range(n):
            q = Q(1 + (j * 7 % 16), 19)
            _, theta, chi = data(lambda v: rat(v, 5), q)
            d = 2 * chi if d is None else 2 * chi - theta * inv(d)
            ck(d > 1, "actual positive pivots")


def Qform(f, e, w):
    p = [Q(1)]
    diagonal, cross = Q(0), Q(0)
    for i, (x, v) in enumerate(zip(e, w)):
        _, th, chi = data(f, x)
        p.append(p[-1] * th)
        diagonal += p[-1] * chi * v ** 2
        if i:
            cross += p[-1] * w[i - 1] * v
    return (diagonal - cross) * inv(sum(p))


def shoot(f, r, rates):
    y = 0
    result = []
    for l in reversed(rates):
        y = r * inv(l * (1 - f(y)))
        result.append(y)
    return result


def jets():
    count = 0
    for n, f, offset in itertools.product(range(1, 6), (cubic, lambda x: rat(x, 5)), (0, 1)):
        e = [Q(1 + (3 * i + offset) % 6, 8) for i in range(n)]
        for w in ([(-1) ** i * (i + 1) for i in range(n)], list(range(2, n + 2))):
            P = factors(f, [Jet(x, x * a) for x, a in zip(e, w)])
            M = factors(f, [Jet(x, -x * a) for x, a in zip(e, w)])
            levels = [(u + v) * Q(1, 2) for u, v in zip(P, M)]
            ck(all(v.b == 0 for v in levels), "odd midpoint")
            # Find the degree-two coefficient by implicit shooting, without invoking log-gradients.
            U = shoot(f, Jet(1, 0, 0), levels)[-1]
            V = shoot(f, Jet(1, 0, 1), levels)[-1]
            ck(U.a == V.a == 1 and U.b == V.b == 0 and V.c > U.c, "shoot monotone")
            z = -U.c * inv(V.c - U.c)
            ck(z == Qform(f, e, w), "midpoint coefficient")
            count += 1
    return count


def segment():
    # Pull the forward and backward one-forms to a common unit interval.
    # Compare cleared polynomial coefficients, not samples or a quadrature.
    s = Poly({(0, 1): 1})
    sigma = 3 * s ** 2 - 2 * s ** 3
    back = 1 - (3 * (1 - s) ** 2 - 2 * (1 - s) ** 3)
    ck(back == sigma, "profile reflection")
    count = 0
    for n in range(2, 6):
        a = [Q(i + 1, 2 * n + 4) for i in range(n)]
        diff = [Q((-1) ** j * (j + 2), 8 * n + 16) for j in range(n)]
        times = (3, 7)
        forward = [Poly(1)] + [u + v * sigma for u, v in zip(a, diff)] + [Poly(0)]
        rev = [Poly(1)] + [u + v * back for u, v in zip(a, diff)] + [Poly(0)]
        prev = None
        for i in range(n + 1):
            cf = forward[i] * (1 - cubic(forward[i + 1]))
            cb = rev[i] * (1 - cubic(rev[i + 1]))
            tail = sum(diff[i:], Q(0))
            qf = 1 + tail * sigma.dx() * inv(times[0])
            qb = 1 - tail * back.dx() * inv(times[1])
            ck((qf - 1) * times[0] * cb + (qb - 1) * times[1] * cf == Poly(0), "oriented pullbacks")
            if prev is not None:
                ck((prev - qf) * times[0] == forward[i].dx(), "edge balance")
            prev = qf
            count += 1
        ck(prev == Poly(1), "constant exit")
    return count


def witness():
    e = [Q(1, 3)] * 3
    w = [1, 2, 4]
    ck(data(cubic, e[0])[1:] == (Q(3, 10), Q(3, 10)), "cubic invariants")
    form = Qform(cubic, e, w)
    ck(form < 0, "mode")
    ends = [[x * (1 + sign * Q(v, 16)) for x, v in zip(e, w)] for sign in (-1, 1)]
    mn, mx = ends
    L = [(a + b) * Q(1, 2) for a, b in zip(factors(cubic, mn), factors(cubic, mx))]
    cert = [Q(7634944, 4245109), Q(3956736, 733975), Q(20992, 3913), Q(16, 5)]
    ck(L == cert, "chord midpoint")
    lo, hi = Q(9999, 10000), Q(19999, 20000)
    yl = shoot(cubic, lo, L)
    yu = shoot(cubic, hi, L)
    ck(all(0 < y < 1 for y in yl[:-1] + yu[:-1]), "shoot interior")
    ck(yl[-1] < 1 < yu[-1], "shoot bracket")
    # Derivative 6s(1-s)=3/2-6(s-1/2)^2 on [0,1], physical width five.
    s = Poly({(0, 1): 1})
    v = (3 * s ** 2 - 2 * s ** 3).dx()
    ck(v == Q(3, 2) - 6 * (s - Q(1, 2)) ** 2, "ramp derivative")
    speed = Q(3, 2) * inv(5)
    width = sum(b - a for a, b in zip(mn, mx))
    ck(width == Q(7, 24) and speed == Q(3, 10), "travel")
    qmin = 1 - width * speed
    ck(qmin == Q(73, 80) and qmin > 0, "strict currents")
    ck(min(mn) == Q(1, 4) and max(mx) == Q(5, 12) < Q(1, 2), "state enclosure")
    ck(cubic(s).dx() == 9 * (s - Q(1, 2)) ** 2 + Q(1, 4), "monotone cubic")
    cap = inv(min(mn) * (1 - cubic(Q(1, 2))))
    ck(cap == 8 and min(L) > 1, "edge upper bound")
    eta = Q(2 * 5, 10 ** 7)
    margin = 1 - (1 + cap * eta) * hi
    ck(margin > Q(1, 25000), "gain margin")
    return form, margin


def audit():
    symbolic()
    pivots()
    H, J, E = hessian(), jets(), segment()
    ck((H, J, E) == (864, 40, 18), "coverage")
    form, margin = witness()
    return "PASS symbolic; pivots; Hessians=%d midpoint-jets=%d pullbacks=%d Q=%s margin>%s" % (
        H, J, E, form, margin)


# Each edit changes arithmetic in the actual calculation; no sentinel or file checksum gates mutants.
MUT = [
    ("(1 + c) * x * inv(1 + c * x)", "(2 + c) * x * inv(1 + c * x)"),
    ("- Q(9, 2)) * x", "- Q(7, 2)) * x"),
    ("self.b * d.b + self.c", "2 * self.b * d.b + self.c"),
    ("self.b ** 2 * v ** 3 -", "self.b ** 2 * v ** 2 -"),
    ("- 2 * p * d.dx()", "- 3 * p * d.dx()"),
    ("3 * p ** 2 + 2 * h * pp", "3 * p ** 2 + h * pp"),
    ("3 - c + 4 * c * x", "3 - c + 3 * c * x"),
    ("+ x * pp * h", "- x * pp * h"),
    ("1 + c * x ** 2", "1 + c * x ** 3"),
    ("th = y * L", "th = 2 * y * L"),
    ("y * g.c * inv(g.b)", "2 * y * g.c * inv(g.b)"),
    ("(2 - t) * speed", "(3 - t) * speed"),
    ("B * inv(L)", "B * L"),
    ("2 * chi - tj", "2 * chi + tj"),
    ("- 2 * A * B", "+ 2 * A * B"),
    ("coord(x, 0, x * A)", "coord(x, 1, x * A)"),
    ("d = 2 - 2 * inv(d)", "d = 2 - inv(d)"),
    ("4 * (1 + y) * inv(d1)", "3 * (1 + y) * inv(d1)"),
    ("p.append(p[-1] * th)", "p.append(p[-1] * (1 + th))"),
    ("diagonal - cross", "diagonal + cross"),
    ("z = -U.c * inv", "z = U.c * inv"),
    ("Jet(x, -x * a)", "Jet(x, x * a)"),
    ("for l in reversed(rates):", "for l in rates:"),
    ("tail = sum(diff[i:]", "tail = sum(diff[i + 1:]"),
    ("qb = 1 - tail", "qb = 1 + tail"),
    ("3 * (1 - s) ** 2 - 2", "3 * (1 - s) ** 2 - 3"),
    ("w = [1, 2, 4]", "w = [1, 2, 3]"),
    ("7634944, 4245109", "7634945, 4245109"),
    ("Q(19999, 20000)", "Q(19998, 20000)"),
    ("Q(3, 2) * inv(5)", "Q(3, 2) * inv(4)"),
    ("qmin = 1 - width", "qmin = 1 + width"),
    ("Q(2 * 5, 10 ** 7)", "Q(2 * 5, 10 ** 6)"),
]


def mutations(src):
    head, sep, tail = src.partition("\nMUT = [")
    ck(bool(sep), "mutation boundary")
    with tempfile.TemporaryDirectory() as temp:
        for k, (old, new) in enumerate(MUT):
            ck(head.count(old) == 1, "mutation anchor %d" % k)
            target = pathlib.Path(temp, "variant_%02d.py" % k)
            target.write_bytes((head.replace(old, new, 1) + sep + tail).encode("ascii"))
            for opt in ([], ["-O"]):
                res = subprocess.run([sys.executable, "-B", "-S"] + opt + [str(target)], capture_output=True)
                ck(res.returncode == 1 and res.stderr == b"" and res.stdout.startswith(b"FAIL "),
                   "surviving or abnormal mutant %d %s: %s %s" % (k, opt, res.stdout, res.stderr))
    return "PASS physical mutants=%d normal=%d optimized=%d zero-stderr" % ((len(MUT),) * 3)


def main():
    raw = pathlib.Path(__file__).read_bytes()
    src = raw.decode("ascii")
    ck(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "format")
    ck(max(map(len, raw.splitlines())) <= 115, "width")
    for node in ast.walk(ast.parse(src)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "forbidden node")
        ck(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")
    print(audit(), flush=True)
    if sys.argv[1:] == ["--mutations"]:
        print(mutations(src))
    else:
        ck(not sys.argv[1:], "arguments")


if __name__ == "__main__":
    try:
        main()
    except Reject as e:
        print("FAIL", e)
        sys.exit(1)
