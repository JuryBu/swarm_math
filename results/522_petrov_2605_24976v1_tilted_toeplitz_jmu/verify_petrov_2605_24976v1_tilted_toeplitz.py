import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
L = 4


def ck(x, label):
    if not x:
        print("REJECT " + label)
        raise SystemExit(7)


def rec(x):
    if isinstance(x, J):
        return x.inv()
    x = F(x)
    return F(x.denominator, x.numerator)


class J:
    def __init__(self, a):
        if isinstance(a, J):
            self.a = a.a
        elif isinstance(a, (tuple, list)):
            self.a = tuple(a)
        else:
            self.a = (a,) + (0,) * L

    def __add__(self, b):
        return J(tuple(x + y for x, y in zip(self.a, J(b).a)))

    __radd__ = __add__

    def __neg__(self):
        return J(tuple(-x for x in self.a))

    def __sub__(self, b):
        return self + (-J(b))

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        y = J(b).a
        v = [0] * (L + 1)
        for i, x in enumerate(self.a):
            if x:
                for k in range(L + 1 - i):
                    if y[k]:
                        v[k + i] += x * y[k]
        return J(v)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            return self.inv() ** (-n)
        v = ONE
        for _ in range(n):
            v = v * self
        return v

    def __eq__(self, b):
        return self.a == J(b).a

    def inv(self):
        a = rec(self.a[0])
        v = [a]
        for n in range(1, L + 1):
            v.append(-a * sum(self.a[k] * v[n - k] for k in range(1, n + 1)))
        return J(v)

    def diff(self):
        return J([i * self.a[i] for i in range(1, L + 1)] + [0])


ONE = J(1)
T = J([0, 1] + [0] * (L - 1))


def mat(n, m, f):
    return [[f(i, j) for j in range(m)] for i in range(n)]


def eye(n):
    return mat(n, n, lambda i, j: int(i == j))


def mul(a, b):
    return mat(len(a), len(b[0]), lambda i, j: sum(x * y[j] for x, y in zip(a[i], b) if x != 0 and y[j] != 0))


def minus(a, b):
    return mat(len(a), len(a[0]), lambda i, j: a[i][j] - b[i][j])


def tr(a):
    return sum(r[i] for i, r in enumerate(a))


def piv(x):
    return x.a[0] if isinstance(x, J) else x


def elim(m, inverse=False):
    n = len(m)
    a = [list(x) + y for x, y in zip(m, eye(n))]
    det = 1
    for j in range(n):
        k = next(i for i in range(j, n) if piv(a[i][j]) != 0)
        if k != j:
            a[j], a[k] = a[k], a[j]
            det = -det
        p = a[j][j]
        det *= p
        ip = rec(p)
        a[j] = [x * ip for x in a[j]]
        for i in range(n):
            if i != j and a[i][j] != 0:
                c = a[i][j]
                a[i] = [x - c * y for x, y in zip(a[i], a[j])]
    return [r[n:] for r in a] if inverse else det


def leib(m):
    n = len(m)
    ans = 0
    for p in itertools.permutations(range(n)):
        s = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        ans += (-1) ** s * math.prod(m[i][p[i]] for i in range(n))
    return ans


def side(k, v, form):
    if not 0 <= k <= L:
        return 0
    if form == "exp":
        return F(v ** k, math.factorial(k))
    if form == "geom":
        return v ** k
    return (1, v)[k] if k <= 1 else 0


@lru_cache(None)
def coeff(k, v, w, form, other):
    return J([sum(side(i, v, form) * side(j, w, other) for i in range(d + 1)
                  for j in [d - i] if i - j == k) for d in range(L + 1)])


def agree(a, b):
    return J(a).a[:L] == J(b).a[:L]


def hardy(n, exp):
    m = n + L + 1
    v, w = (1, 1) if exp else (2, 3)
    shape = "exp" if exp else "geom"
    invshape = "exp" if exp else "linear"

    @lru_cache(None)
    def s(k, a, typ):
        return side(k, a, typ) * T ** k if 0 <= k <= L else 0

    def h(k):
        return coeff(k, v, w, shape, shape)

    def bp(k):
        return coeff(k, -v, w, invshape, shape)

    def cm(k):
        return coeff(k, v, -w, shape, invshape)

    def x(j, k):
        typ = "geom" if j % 2 == 0 else "linear"
        return s(k, j + 2, typ) + F(j + 2, 11) * s(k - 1, j + 2, typ)

    def th(i, k):
        typ = "linear" if i % 2 == 0 else "geom"
        return s(k, -i - 1, typ) + F(i + 1, 13) * s(k - 1, -i - 1, typ)

    xi = mat(m, n, lambda k, j: x(j, k - j))
    theta = mat(n, m, lambda i, k: th(i, k - i))
    r = mul(theta, mat(m, m, lambda i, j: s(i - j, v, shape)))
    c = mul(mat(m, m, lambda i, j: s(j - i, w, shape)), xi)
    gram = mul(r, c)
    gd = elim(gram)
    ginv = elim(gram, True)
    pi = minus(eye(m), mul(mul(c, ginv), r))
    k = mul(mat(m, m, lambda i, j: bp(i + j + 1)), mat(m, m, lambda i, j: cm(-i - j - 1)))
    f = elim(minus(eye(m), mul(pi, k)))
    ck(J(f).a[2] != 0, "nontrivial projected kernel")
    fd = gd * f
    d = leib(mat(n, n, lambda i, j: sum(th(i, a) * x(j, b) * h(i - j + a - b)
                                         for a in range(L + 2) for b in range(L + 2))))
    z = (ONE + T ** 2 + F(1, 2) * T ** 4) if exp else rec(ONE - v * w * T ** 2)
    ck(d == z * fd, "Fredholm versus direct")
    ck(gd == leib(mul(mul(theta, mul(mat(m, m, lambda i, j: s(i - j, v, shape)),
                                     mat(m, m, lambda i, j: s(j - i, w, shape)))), xi)), "Gram")
    ck(elim(minus(eye(m), k)) * z == ONE, "Szego")
    wi, zo = F(2, 5), F(3, 2)
    uu = [[zo ** (-i - 1)] for i in range(m)]
    vv = [[wi ** i for i in range(m)]]
    sep = mul(mul(mul(mul(vv, c), ginv), r), uu)[0][0]
    direct = mul(mul(vv, pi), uu)[0][0] + (wi * rec(zo)) ** m * rec(zo - wi)
    num = -ONE - wi * sep + zo * sep
    ck(direct * (wi - zo) == num, "contour numerator")
    return d


def irregular(n):
    def weight(i, j, shift):
        return sum(a * coeff(i - j - p - shift, 1, 1, "exp", "exp")
                   for p, a in [(0, 1), (-1, i + 1), (1, 2 + j), (0, (i + 1) * (2 + j))])
    m = mat(n, n, lambda i, j: weight(i, j, 0))
    md = leib(m)
    u = elim(m, True)
    c0 = mat(n, n, lambda i, j: weight(i, j, -1))
    m1 = mat(n, n, lambda i, j: weight(i, j, 1))
    dh = tr(mul(u, c0)) + tr(mul(u, m1))
    ez = ONE - T ** 2 + F(1, 2) * T ** 4
    oblique = md * ez
    ck(agree(oblique.diff() * rec(oblique), dh - 2 * T), "irregular JMU difference")
    # Compute both Laurent pole residues from the actual normalized prefactors.
    cz = mat(n, n, lambda i, j: weight(i, j, -2))
    m2 = mat(n, n, lambda i, j: weight(i, j, 2))
    h = mul(m1, u)
    top = mat(n, n, lambda i, j: -h[i][j])
    bot = mat(n, n, lambda i, j: -u[i][j])
    right = minus(mul(top, c0), mat(n, n, lambda i, j: -m[i][j]))
    y = [t + r for t, r in zip(top, right)] + [t + r for t, r in zip(bot, mul(bot, c0))]
    dr = minus(c0, mul(h, cz))
    zero = mat(n, n, lambda i, j: 0)
    dy = [t + r for t, r in zip(eye(n), dr)] + [t + r for t, r in zip(zero, mul(bot, cz))]
    at0 = mul(elim(y, True), dy)
    # Coefficient of 1/z in the regular framed Y at infinity, not its value on the contour.
    rt = minus(mul(h, m1), m2)
    atinf = [t + r for t, r in zip(top, rt)] + [t + r for t, r in zip(bot, mul(u, m1))]
    om0 = sum(-2 * T - (2 + j) - F(1, 2 + j) for j in range(n))
    om1 = om0 + sum(at0[j][j] + atinf[j][j] for j in range(n, 2 * n))
    ck(agree(oblique.diff() * rec(oblique), om1 - om0 - 2 * T), "framed irregular JMU")
    return md


def fuchs(n):
    u = F(1, 4) + T
    v = F(1, 7)
    d = [F(i + 1, 4 * n + 1) for i in range(n)]
    e = [F(j + 2, 5 * n + 3) for j in range(n)]
    den = rec(1 - u * v)
    a = rec(u)
    adot = -(a ** 2)

    def mom(k):
        return den * (u ** (-k - 1) if k <= -1 else v ** (k + 1))

    def cau(k, z, inside):
        if inside:
            if k < 0:
                return den * u ** (-k) * rec(1 - u * z)
            sm = sum(v ** (k - m) * z ** m for m in range(k))
            return den * (sm + z ** k * rec(1 - u * z))
        if k >= 0:
            return -den * v ** (k + 1) * rec(z - v)
        q = -k
        sm = sum(u ** (q - m) * z ** (-m) for m in range(1, q + 1))
        return -den * (sm + z ** (-q) * v * rec(z - v))

    def block(fn, s=0):
        def cell(i, j):
            k = j - i - 1 + s
            return (1 + d[i] * e[j]) * fn(k) + d[i] * fn(k - 1) + e[j] * fn(k + 1)
        return mat(n, n, cell)

    m = block(mom)
    m1 = block(mom, 1)
    mi = elim(m, True)
    h = mul(m1, mi)
    ident = eye(n)
    points = [0, v, a] + [-x for x in d] + [-rec(x) for x in e]
    residues, bare = [], []
    for l, p in enumerate(points):
        c = block(lambda k: cau(k, p, l != 2 and l < n + 3))
        top = mat(n, n, lambda i, j: p * ident[i][j] - h[i][j])
        right = minus(mul(top, c), mat(n, n, lambda i, j: -m[i][j]))
        b = mat(n, n, lambda i, j: -mi[i][j])
        y = [t + r for t, r in zip(top, right)] + [t + r for t, r in zip(b, mul(b, c))]
        lam = [-(i + 2) if l == 0 else int(l == 3 + i) for i in range(n)]
        lam += [-(j + 1) if l == 0 else int(l in (1, 2)) - int(l == n + 3 + j) for j in range(n)]
        diag = mat(2 * n, 2 * n, lambda i, j: lam[i] * int(i == j))
        bare.append(diag)
        residues.append(mul(mul(y, diag), elim(y, True)))

    def hamilton(r):
        return sum(tr(mul(r[2], b)) * rec(a - points[i]) for i, b in enumerate(r) if i != 2)

    ha, h0 = hamilton(residues), hamilton(bare)
    fd = leib(m) * (1 - u * v)
    expected = adot * (ha - h0) - n * a - v * den
    ck(agree(fd.diff() * rec(fd), expected), "full Fuchsian JMU Hamiltonian")
    for l, p in enumerate(points):
        if l == 2:
            continue
        al, aa = residues[l], residues[2]
        comm = minus(mul(al, aa), mul(aa, al))
        for i, j in itertools.product(range(2 * n), repeat=2):
            gauge = (int(i >= n) - int(j >= n)) * a * al[i][j]
            rhs = adot * rec(p - a) * comm[i][j] + gauge
            ck(agree(J(al[i][j]).diff(), rhs), "Schlesinger with infinity gauge")
    return fd


def boundary():
    m = L + 5
    b = lambda k: coeff(k, -1, 1, "exp", "exp")
    hank = mat(m, m, lambda i, j: b(i + j + 1))
    kernel = mul(hank, hank)
    q = elim(minus(eye(m), kernel), True)
    rp = mat(3, m, lambda i, j: F(1, math.factorial(i - j)) * T ** (i - j) if i >= j else 0)
    for j in (-1, -2, -3):
        h = mul(hank, [[b(i + j + 1)] for i in range(m)])
        y = mul(mul(rp, q), h)
        for i in range(3):
            ck(y[i][0] == -F(1, math.factorial(i - j)) * T ** (i - j), "negative-column boundary")


def suite(child):
    if child == "f":
        fuchs(2)
    elif child == "h":
        for exp in (False, True):
            hardy(3, exp)
    elif child == "b":
        boundary()
    elif child == "i":
        irregular(3)
    else:
        boundary()
        for n in (2, 3, 4):
            for exp in (False, True):
                hardy(n, exp)
            irregular(n)
            fuchs(n)


def main():
    if len(sys.argv) > 1:
        suite(sys.argv[1])
        return
    suite("")
    with open(__file__, encoding="ascii") as src:
        body = src.read()
    cases = mutations()
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "negative.py")
        for mode, old, new in cases:
            head, tail = body.rsplit("def mutations():", 1)
            ck(head.count(old) == 1, "unique mutation site: " + old)
            with open(path, "w", encoding="ascii", newline="\n") as out:
                out.write(head.replace(old, new) + "def mutations():" + tail)
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cmd = [sys.executable] + flags + [path, mode]
            p = subprocess.run(cmd, capture_output=True)
            ck(p.returncode == 7 and not p.stderr and p.stdout.startswith(b"REJECT "), "mutant: " + old)
    print("PASS N=2,3,4; Taylor degree 4; Fredholm/Gram/IIKS, irregular residues, Fuchsian JMU/Schlesinger")
    print("PASS %d physical semantic negatives" % len(cases))


def mutations():
    return [
        ("i", "dr = minus(c0, mul(h, cz))", "dr = minus(cz, mul(h, c0))"),
        ("i", "zip(bot, mul(u, m1))", "zip(bot, mul(u, m2))"),
        ("b", "b(i + j + 1)]", "b(i + j + 2)]"),
        ("b", "kernel = mul(hank, hank)", "kernel = hank"),
        ("h", "return coeff(k, -v, w", "return coeff(k, v, w"),
        ("h", "return coeff(k, v, -w", "return coeff(k, v, w"),
        ("h", "bp(i + j + 1)", "bp(i + j + 2)"),
        ("h", "cm(-i - j - 1)", "cm(-i - j - 2)"),
        ("h", "i - j + a - b", "i - j - a - b"),
        ("h", "x(j, k - j))", "x(j, k - j + int(k > j)))"),
        ("h", "th(i, k - i))", "th(i, k - i + int(k > i)))"),
        ("h", "v * w * T ** 2", "v * w * T ** 3"),
        ("h", "wi * sep + zo", "zo * sep + zo"),
        ("h", "zo ** (-i - 1)", "zo ** (-i - 2)"),
        ("h", "rec(zo - wi)", "rec(zo + wi)"),
        ("h", "math.factorial(k)", "math.factorial(k + int(k > 1))"),
        ("i", "weight(i, j, -1)", "weight(i, j, -2)"),
        ("i", "weight(i, j, 1)", "weight(i, j, 2)"),
        ("i", "dh - 2 * T", "dh + 2 * T"),
        ("i", "ONE - T ** 2", "ONE + T ** 2"),
        ("f", "adot = -(a ** 2)", "adot = a ** 2"),
        ("f", "k - m) * z ** m", "k - m + 1) * z ** m"),
        ("f", "q - m) * z ** (-m)", "q - m + 1) * z ** (-m)"),
        ("f", "v ** (k + 1) * rec(z", "v ** (k + 2) * rec(z"),
        ("f", "h = mul(m1, mi)", "h = mul(mi, m1)"),
        ("f", "p * ident[i][j] - h", "p * ident[i][j] + h"),
        ("f", "lam = [-(i + 2)", "lam = [-(i + 3)"),
        ("f", "lam += [-(j + 1)", "lam += [-(j + 2)"),
        ("f", "n * a - v * den", "n * a + v * den"),
        ("f", "ha - h0", "ha + h0"),
        ("f", "+ gauge", "- gauge"),
        ("f", "rec(p - a) * comm", "rec(a - p) * comm"),
    ]


if __name__ == "__main__":
    main()
