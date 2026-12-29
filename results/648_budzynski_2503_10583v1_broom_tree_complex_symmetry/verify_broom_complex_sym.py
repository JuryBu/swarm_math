"""Exact finite controls for broom symmetry. Infinite domain statements use proof, not truncation."""
import sys
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb

sys.stdout.reconfigure(encoding="ascii", errors="strict", newline="\n")
sys.stderr.reconfigure(encoding="ascii", errors="strict", newline="\n")


@dataclass(frozen=True)
class G:
    r: F = F(0)
    i: F = F(0)

    def __add__(self, b):
        return G(self.r + b.r, self.i + b.i)

    def __mul__(self, b):
        return G(self.r * b.r - self.i * b.i, self.i * b.r + self.r * b.i)

    def bar(self):
        return G(self.r, -self.i)


O = G()
I = G(1)


class Rejected(Exception):
    pass


def eq(a, b, name):
    if a != b:
        raise Rejected(name)


def blank(n):
    return [[O for j in range(n)] for i in range(n)]


def eye(n):
    m = blank(n)
    for i in range(n):
        m[i][i] = I
    return m


def diag(a):
    n = len(a)
    return [[a[i] if j == i else O for j in range(n)] for i in range(n)]


def t(a):
    return [list(z) for z in zip(*a)]


def bar(a):
    return [[z.bar() for z in row] for row in a]


def adj(a):
    return t(bar(a))


def mul(a, b):
    return [[sum((u * v for u, v in zip(row, col)), O) for col in zip(*b)] for row in a]


def outer(a, b):
    return [[u * v for v in b] for u in a]


def finite():
    n = 5
    m, s = blank(n), blank(n)
    g = (F(3, 5), F(4, 5))
    for i in range(2):
        m[0][3 + i] = m[3 + i][0] = G(g[i])
        s[1 + i][0] = G(5 * g[i])
        s[3 + i][1 + i] = G(5)
        for j in range(2):
            h = g[i] * g[j]
            m[1 + i][1 + j] = G(h)
            m[1 + i][3 + j] = m[3 + j][1 + i] = G(int(i == j) - h)
    phases = (G(0, 1), G(F(3, 5), F(4, 5)), G(-1), G(0, -1), G(F(5, 13), F(-12, 13)))
    q = diag(phases)
    return mul(mul(q, s), adj(q)), mul(mul(q, m), t(q))


def check_matrix(s, m):
    n = len(s)
    eq(t(m), m, "transpose")
    eq(mul(adj(m), m), eye(n), "Gram")
    eq(mul(m, bar(m)), eye(n), "involution")
    eq(mul(adj(s), m), mul(m, bar(s)), "intertwining")
    form = mul(t(s), bar(m))
    eq(t(form), form, "bilinear")
    eq(mul(mul(s, s), s), blank(n), "cube")


def finite_polar(change=None):
    k = [G(F(4, 5)), G(F(-3, 5))]
    v = [G(F(3, 5)), G(F(-4, 5))]
    b = diag([G(3), G(F(16, 3))])
    d = diag([G(F(1, 3)), G(F(3, 16))])
    p, h, w = outer(k, k), outer(v, v), outer(k, v)
    if change is not None:
        i, j = change
        w[i][j] = w[i][j] + I
    eq(mul(t(w), w), h, "initial projection")
    eq(mul(w, t(w)), p, "final projection")
    eq(mul(b, w), t(mul(b, w)), "inverse symmetry")
    eq(mul(w, d), t(mul(w, d)), "forward symmetry")
    eq(mul(p, b), mul(w, mul(b, w)), "polar factorization")
    if h == eye(2):
        raise Rejected("finite initial space cannot be full")


def add(a, b):
    return [(a[j] if j < len(a) else 0) + (b[j] if j < len(b) else 0) for j in range(max(len(a), len(b)))]


def diff(a):
    return [j * a[j] for j in range(1, len(a))]


def reflect(a):
    return [(-1) ** j * sum(comb(k, j) * a[k] for k in range(j, len(a))) for j in range(len(a))]


def ip(a, b):
    return sum((F(u * v, i + j + 1) for i, u in enumerate(a) for j, v in enumerate(b)), F())


def moment(a):
    # Integral against exp(-t) on the unit interval, in the basis one and exp(-1).
    p, q, u, v = 1, -1, 0, 0
    for j, c in enumerate(a):
        if j:
            p, q = j * p, j * q - 1
        u, v = u + c * p, v + c * q
    return u, v


def continuum(change=None):
    data = []
    for j in range(7):
        u = [0] * (j + 1) + [1, -1]
        if change == "left" and not j:
            u[0] = 1
        der = diff(u)
        z = add(der, [(-c if change == "sign" else c) for c in u])
        tu = z if change == "reflection" else reflect(z)
        eq(moment(tu), (0, 0), "defect orthogonality")
        data.append((u, der, tu))
    for u, du, tu in data:
        for v, dv, tv in data:
            eq(ip(tu, v), ip(u, tv), "symmetric differential form")
            eq(ip(tu, tv), ip(du, dv) + ip(u, v), "modulus form")


def mutate():
    s, m = finite()
    killed = 0

    def refused(f, *args):
        try:
            f(*args)
        except Rejected:
            return 1
        raise RuntimeError("mutant survived")

    for i in range(5):
        for j in range(5):
            a = [r[:] for r in m]
            a[i][j] = a[i][j] + I
            killed += refused(check_matrix, s, a)
    for i, j in ((1, 0), (2, 0), (3, 1), (4, 2)):
        a = [r[:] for r in s]
        a[i][j] = a[i][j] + G(0, 1)
        killed += refused(check_matrix, a, m)
    for i in range(2):
        for j in range(2):
            killed += refused(finite_polar, (i, j))
    for change in ("left", "sign", "reflection"):
        killed += refused(continuum, change)
    eq(killed, 36, "mutation coverage")
    print("MUTANTS 36 KILLED 36 SURVIVED 0")


def main():
    check_matrix(*finite())
    finite_polar()
    continuum()
    print("PASS Gaussian broom Gram, involution, intertwining, all basis pairs")
    print("PASS rational projected inverse polar block and finite rank defect")
    print("PASS seven Dirichlet polynomial probes, 49 ordered pairs, exact exponential defect")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:]:
        raise SystemExit("usage: verify_broom_complex_sym.py [--mutate]")


if __name__ == "__main__":
    main()
