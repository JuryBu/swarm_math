"""Exact finite witnesses for the Lie-ball chart, group action, and invariant planes."""
import itertools
import operator
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class G:
    def __init__(self, x=0, y=0):
        if isinstance(x, G):
            self.x, self.y = x.x, x.y
        else:
            self.x, self.y = F(x), F(y)

    def __add__(self, y):
        y = G(y)
        return G(self.x + y.x, self.y + y.y)

    __radd__ = __add__

    def __neg__(self):
        return G(-self.x, -self.y)

    def __sub__(self, y):
        return self + (-G(y))

    def __rsub__(self, y):
        return G(y) + (-self)

    def __mul__(self, y):
        y = G(y)
        return G(self.x*y.x - self.y*y.y, self.x*y.y + self.y*y.x)

    __rmul__ = __mul__

    def __eq__(self, y):
        y = G(y)
        return self.x == y.x and self.y == y.y

    def bar(self):
        return G(self.x, -self.y)

    def sq(self):
        return self.x*self.x + self.y*self.y

    def inv(self):
        return self.bar() * F(1, self.sq())


I = G(0, 1)
ONE = G(1)
E = (ONE, G(), G())
M = (G(F(1, 2)), I*F(1, 2), G())


def scale(k, x):
    return tuple(k*a for a in x)


def add(x, y):
    return tuple(map(operator.add, x, y))


def bar(x):
    return tuple(a.bar() for a in x)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), G())


def inn(x, y):
    return dot(x, bar(y))


def q(x):
    return dot(x, x)  # !quad


def triple(x, y, z):
    return add(add(scale(inn(x, y), z), scale(inn(z, y), x)), scale(-dot(x, z), bar(y)))  # !trip


def quasi(z, a):
    d = 1 + 2*inn(z, a) + q(z)*q(a).bar()  # !den
    return scale(d.inv(), add(z, scale(q(z), bar(a))))  # !qnum


def maximal(z, t):
    return add(scale(t, E), scale(1-t*t, quasi(z, scale(t, E))))  # !max


def minimal(z, t, k):
    zeta, eta = 2*inn(z, M), 2*inn(z, bar(M))
    rest = add(add(z, scale(-zeta, M)), scale(-eta, bar(M)))
    out = add(scale(t+zeta, M), scale(eta+t*q(z), bar(M)))  # !min
    return scale((1+t*zeta).inv(), add(out, scale(k, rest)))  # !minrest


def lift(z):
    return ((1+q(z))*F(1, 2), I*(1-q(z))*F(1, 2)) + z  # !lift


def decode(w):
    return scale((w[0]-I*w[1]).inv(), w[2:])  # !decode


def b(w, v):
    return w[0]*v[0] + w[1]*v[1] - dot(w[2:], v[2:])  # !indef


def ori(w):
    return w[0].x*w[1].y - w[0].y*w[1].x  # !det


def closed(z):
    return q(z).sq() <= 1 and 2*inn(z, z).x <= 1+q(z).sq()  # !closed


def boost(w, t):
    k = F(1, 1-t*t)
    c, s = (1+t*t)*k, 2*t*k  # !boost
    u, v, x, y, z = w
    return (c*u+s*x, v, s*u+c*x, y, z)  # !mix


def rot(w):
    a, k = F(3, 5), F(4, 5)
    u, v, x, y, z = w
    return (a*u-k*v, k*u+a*v, a*x-k*y, k*x+a*y, z)  # !rot


def graphs(t, a, b0, u, v):
    k = F(1, 1-t*t)
    c, s = (1+t*t)*k, 2*t*k
    m, n = c+s*a, s*b0
    p, r = s+c*a, c*b0
    new = (p*F(1, m), r-p*n*F(1, m), u*F(1, m), v-u*n*F(1, m))  # !graph
    return (m, n, new)


checks = 0


def test(ok, label):
    global checks
    checks += 1
    if not ok:
        raise ValueError(label)


def suite():
    test(triple(E, E, E) == E and inn(E, E) == 1 and q(E) == 1, "maximal")
    test(triple(M, M, M) == M and inn(M, M) == F(1, 2) and q(M) == 0, "minimal")
    test(triple(M, M, bar(M)) == scale(0, M), "orthogonal tripotents")
    for a, b0 in itertools.product((F(0), F(1, 3), F(1, 2), F(1)), repeat=2):
        z = (G(a), I*b0, G())
        h = a*a + b0*b0
        test(q(z) == a*a-b0*b0 and inn(z, z) == h, "quadratic and Hilbert norms")
        test((h*h-q(z).sq()) == (2*a*b0)**2, "discriminant")
        test(h+2*a*b0 == (a+b0)**2 and closed(z) == (a+b0 <= 1), "spin unit test")
    for j, k in itertools.product((-2, 0, 1), (-1, 1)):
        z = (G(F(j, 9), F(k, 12)), G(F(k, 11), F(j, 15)), G(F(j+k, 13)))
        a = (G(F(1, 8), F(-1, 11)), G(F(j, 7), F(1, 9)), G(F(k, 12)))
        y = quasi(z, a)
        test(add(y, triple(z, a, y)) == z, "quasi inverse via defining system")
        w = lift(z)
        test(b(w, w) == 0 and decode(w) == z, "isotropic chart")
        minus, plus = w[0]-I*w[1], w[0]+I*w[1]
        test(minus == 1 and plus == q(z), "affine chart")
        test(4*ori(w) == minus.sq()-plus.sq(), "chart orientation")
        test(2*b(w, bar(w)) == 1+q(z).sq()-2*inn(z, z), "Hermitian chart test")
        for t, k0 in ((F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13))):
            u = boost(w, t)
            test(b(u, u) == 0 and b(u, bar(u)) == b(w, bar(w)), "boost form")
            test(maximal(z, t) == decode(u), "boost vs maximal transvection")
            test(maximal(maximal(z, t), -t) == z, "maximal inverse")
            test(minimal(minimal(z, t, k0), -t, k0) == z, "minimal inverse")
            y = quasi(z, scale(t, M))
            yz, ye = 2*inn(y, M), 2*inn(y, bar(M))
            rest = add(add(y, scale(-yz, M)), scale(-ye, bar(M)))
            check = add(add(scale(t+(1-t*t)*yz, M), scale(ye, bar(M))), scale(k0, rest))
            test(minimal(z, t, k0) == check, "minimal vs Peirce square root")
            h0, h1 = F(3, 5), F(4, 5)
            spinrot = (h0*z[0]-h1*z[1], h1*z[0]+h0*z[1], z[2])
            test(decode(rot(w)) == scale(G(h0, h1), spinrot), "scalar times orthogonal")
    for t, z in itertools.product((F(3, 5), F(5, 13)), (E, M, add(M, scale(F(1, 2), bar(M))))):
        test(closed(z) and closed(maximal(z, t)), "boundary preservation")
        test(decode(boost(lift(z), t)) == maximal(z, t), "closed formula")
    for a, b0, u, v in ((0, 0, 0, 0), (1, 0, 0, 0), (1, 0, 0, 1), (F(1, 3), F(1, 5), F(-1, 7), 0)):
        t = F(3, 5)
        m, n, (p, r, h, k) = graphs(t, a, b0, u, v)
        test(m > 0, "orientation on graph")
        for i, j in ((1, 0), (0, 1), (2, -3)):
            w = tuple(map(G, (i, j, a*i+b0*j, u*i+v*j, 0)))
            f = boost(w, t)
            test(f == tuple(map(G, (m*i+n*j, j, p*(m*i+n*j)+r*j, h*(m*i+n*j)+k*j, 0))), "graph equation")
    for w in ((ONE, I, G(), G(), G()), (ONE, G(), ONE, G(), G()), (ONE, I, ONE, I, G())):
        test(b(w, w) == 0 and closed(decode(w)), "three ranks have chart points")
    t = F(3, 5)
    w = (ONE, G(), ONE, G(), G())
    test(decode(boost(w, t)) == E, "invariant radical")
    w = (ONE, I, ONE, I, G())
    test(decode(rot(w)) == decode(w) and ori(w) > 0 and ori(bar(w)) < 0, "null graph eigenline")
    for t in (F(1, 3), F(3, 5), F(5, 13)):
        r, s = (1-t*t)*F(1, 1+t*t), 2*t*F(1, 1+t*t)  # !shift
        test(r*r+s*s == 1 and 0 < r < 1, "bilateral shift fixed series")
        for n in (1, 2, 5, 11):
            test(sum(s*s*r**(2*j) for j in range(n)) + r**(2*n) == 1, "shift tail")
    for t in (F(1, 3), F(3, 5), F(5, 13)):
        c, s = (1+t*t)*F(1, 1-t*t), 2*t*F(1, 1-t*t)
        for a, b0 in ((0, 1), (F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13))):
            x, y, mass = F(3, 4), F(-4, 7), F(0)
            initial = x*x+y*y
            for n in range(8):
                x, y = (a*x+b0*y)*F(1, c), -b0*x+a*y  # !phaseinv
                mass += s*s*x*x  # !phasemass
                test(mass+x*x+y*y == initial, "isometric graph telescoping")
    t, a = F(3, 5), F(1, 3)
    b2 = 1-2*t*a+a*a
    den = 1+2*t*a+t*t*(a*a-b2)
    test(b2 > (1-a)**2, "claimed radial example outside ball")
    test(F(1, 1+2*t*a)*(1-t*t) != den, "claimed radial identity fails")


MUTANTS = (
    ("phaseinv", "F(1, c)", "c"),
    ("phasemass", "s*s*x*x", "s*s*y*y"),
    ("quad", "dot(x, x)", "inn(x, x)"),
    ("trip", "-dot(x, z)", "dot(x, z)"),
    ("den", "2*inn", "3*inn"),
    ("den", "q(a).bar()", "q(a)"),
    ("qnum", "bar(a)", "a"),
    ("max", "1-t*t", "1+t*t"),
    ("min", "eta+t*q(z)", "eta-t*q(z)"),
    ("minrest", "scale(k, rest)", "scale(k*k, rest)"),
    ("lift", "I*(1-q(z))", "I*(1+q(z))"),
    ("decode", "w[0]-I*w[1]", "w[0]+I*w[1]"),
    ("indef", "- dot", "+ dot"),
    ("det", "- w[0].y", "+ w[0].y"),
    ("closed", "<= 1+q(z).sq()", "< 1+q(z).sq()"),
    ("boost", "2*t*k", "t*k"),
    ("mix", "s*u+c*x", "s*u-c*x"),
    ("rot", "k*u+a*v", "k*u-a*v"),
    ("graph", "r-p*n", "r+p*n"),
    ("graph", "v-u*n", "v+u*n"),
    ("shift", "2*t*F", "t*F"),
)


def mutants():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (tag, before, after) in enumerate(MUTANTS):
            ix = [j for j, s in enumerate(lines) if s.endswith("# !"+tag)]
            if len(ix) != 1 or lines[ix[0]].count(before) != 1:
                raise ValueError("bad mutation anchor")
            copy = lines[:]
            copy[ix[0]] = copy[ix[0]].replace(before, after)
            p = Path(tmp, "case_%02d.py" % i)
            p.write_bytes(("\n".join(copy)+"\n").encode("ascii"))
            opt = ["-O"] if sys.flags.optimize else []
            run = subprocess.run([sys.executable, "-B", "-S"]+opt+[str(p)], capture_output=True, check=False)
            if run.returncode != 1 or run.stderr or not run.stdout.startswith(b"FAIL: "):
                raise ValueError("mutant escaped or crashed: "+tag)
    print("Rejected %d single-line mathematical mutants." % len(MUTANTS))


if __name__ == "__main__":
    try:
        suite()
        print("Verified %d exact checks." % checks)
        if sys.argv[1:] == ["--mutate"]:
            mutants()
        elif sys.argv[1:]:
            raise ValueError("unexpected argument")
    except (ValueError, ZeroDivisionError) as err:
        print("FAIL:", err)
        sys.exit(1)
