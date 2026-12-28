import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

from fractions import Fraction
from math import gcd


class Bad(Exception):
    pass


active = ""
count = 0
sites = {}
group = ""


def need(label, good):
    global count
    count += 1
    if not good:
        raise Bad(label)


def knob(name, expected, replacement, alarm):
    sites[name] = (group, alarm)
    return replacement if active == name else expected


class P:
    """Sparse polynomial over Q in x,y. No symbolic library or expression simplifier."""

    def __init__(self, a=0):
        if isinstance(a, P):
            self.c = a.c
        elif isinstance(a, dict):
            self.c = {k: v for k, v in a.items() if v}
        else:
            self.c = {(0, 0): a} if a else {}

    def __bool__(self):
        return bool(self.c)

    def __eq__(self, other):
        return self.c == P(other).c

    def __add__(self, other):
        d = self.c.copy()
        for k, v in P(other).c.items():
            d[k] = d.get(k, 0) + v
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        d = {}
        for (i, j), a in self.c.items():
            for (l, m), b in P(other).c.items():
                k = (i + l, j + m)
                d[k] = d.get(k, 0) + a * b
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative polynomial power")
        base = self
        ans = P(1)
        while n:
            if n % 2:
                ans = ans * base
            n //= 2
            if n:
                base = base * base
        return ans

    def diff(self, k):
        d = {}
        for (i, j), a in self.c.items():
            if k == 0 and i:
                d[i - 1, j] = a * i
            if k == 1 and j:
                d[i, j - 1] = a * j
        return P(d)

    def sub(self, s, t):
        return sum((v * s**i * t**j for (i, j), v in self.c.items()), P())

    def deg(self):
        return max(i + j for i, j in self.c)

    def val(self):
        return min(i for i, j in self.c)

    def lc(self):
        lo = self.val()
        return P({(0, j): a for (i, j), a in self.c.items() if i == lo})


class F:
    """Exact fractions of sparse polynomials; equality by cross multiplication."""

    def __init__(self, n=0, d=1):
        self.n, self.d = P(n), P(d)
        if not self.d:
            raise ZeroDivisionError("zero polynomial denominator")
        if not self.n:
            self.d = P(1)
        else:
            # Cancel common monomial and common integer content to keep certificates small.
            mi = min(k[0] for k in self.n.c)
            mj = min(k[1] for k in self.n.c)
            mi = min(mi, min(k[0] for k in self.d.c))
            mj = min(mj, min(k[1] for k in self.d.c))
            content = 0
            for poly in (self.n, self.d):
                for a in poly.c.values():
                    if not isinstance(a, int):
                        content = 1
                        break
                    content = gcd(content, abs(a))
            if mi or mj or content > 1:
                def norm(poly):
                    return P({(i - mi, j - mj): v if content <= 1 else v // content
                              for (i, j), v in poly.c.items()})
                self.n, self.d = norm(self.n), norm(self.d)

    @staticmethod
    def co(a):
        return a if isinstance(a, F) else F(a)

    def __eq__(self, other):
        b = F.co(other)
        return self.n * b.d == self.d * b.n

    def __add__(self, other):
        b = F.co(other)
        return F(self.n * b.d + b.n * self.d, self.d * b.d)

    __radd__ = __add__

    def __neg__(self):
        return F(-self.n, self.d)

    def __sub__(self, other):
        return self + (-F.co(other))

    def __rsub__(self, other):
        return F.co(other) + (-self)

    def __mul__(self, other):
        b = F.co(other)
        return F(self.n * b.n, self.d * b.d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            return F(self.d ** (-n), self.n ** (-n))
        return F(self.n**n, self.d**n)

    def diff(self, i):
        return F(self.n.diff(i) * self.d - self.n * self.d.diff(i), self.d**2)

    def order(self):
        return self.n.val() - self.d.val()

    def lead(self):
        return F(self.n.lc(), self.d.lc())


x = P({(1, 0): 1})
y = P({(0, 1): 1})
X, Y = F(x), F(y)


def jac(a, b):
    return a.diff(0) * b.diff(1) - a.diff(1) * b.diff(0)


def jump():
    for m in (3, 4, 5, 6):
        d = m + m
        # Ambient polynomial 1+x^(2m)-y^(2m); use u=(x-y)^2,v=y/(x-y).
        L = x - y
        u, v = F(L**knob("u_power", 2, 3, "cover jacobian")), F(y, L)
        need("cover jacobian", jac(u, v) == 2)
        P0 = 1 + y
        H = P0**d - y**knob("root_multiplicity", d, d - 1, "term at infinity")
        need("term at infinity", H.deg() == d - 1)
        A = 1 + x**m * H
        G = knob("upper_factor", 2, -2, "upper flag") * A
        # Independent homogeneous clearing, no evaluation at sample points.
        lifted = sum((b * (L**2)**i * y**j * L**(d - j) for (i, j), b in G.c.items()), P())
        need("upper flag", lifted == 2 * L**d * (1 + x**d - y**d))
        need("achieved height", G.deg() == 3 * m - knob("degree_drop", 1, 0, "achieved height"))
        U = x * P0**2
        V = x * P0 * y
        W = x * y**2
        need("cone relation", U * W == V**knob("cone_square", 2, 3, "cone relation"))
        c = knob("bracket orientation", 2, -2, "cone bracket")
        need("cone bracket", G * jac(U, V) == c * U * (1 + x**m * (P0**d - y**d)))
        need("invariant generators", u * (1 + v)**2 == X**2 and u * v * (1 + v) == X * Y)
        # Projection to the direction has d totally ramified fibers of degree d.
        twice_g_minus_2 = -2*d + d*(d-1)
        g = (d-1)*(d-2)//2
        need("upstairs genus", 2*g-2 == twice_g_minus_2 and 2*g > (d-2)*(d-3))
        need("quotient genus", 2*g-2 == 2*(2*(m-1)**2-2) + d)
    # A constant a and two independent affine linears cannot generate via their quadratics.
    p, q = x + y + 1, x - y - 2
    s = knob("involution center", 1, -1, "affine involution") - x
    t = -3 - y
    need("affine involution", p.sub(s, t) == -p and q.sub(s, t) == -q and s != x)
    need("D=2 obstruction", all(z.sub(s, t) == z for z in (p*p, p*q, q*q)) and jac(p, q) != 0)
    need("dependent boundary", jac(p, 7 * p + 3) == 0 and jac(P(1), q) == 0)
    # Test equality/strictness for a root at infinity or no such root, including l=0,
    # equal n=l with nonproportional highest parts, and proportional parts before shear.
    h = x*x + 1
    r = 3 * h + y
    reduced = r - knob("leading shear", 3, 2, "leading shear") * h
    need("leading shear", reduced.deg() == 1)
    for m in (3, 4, 5, 6):
        for p, q, a in ((P(1), y, x), (x, y, x + y), (reduced, h, P(2)), (P(1), x*y, P(2))):
            n, l = q.deg(), p.deg()
            D = a.deg() + 2*n
            need("boundary D", D >= knob("D cutoff", 3, 4, "boundary D"))
            for at_inf in (0, 1):
                b = p if at_inf else P(1)
                for j in range(2*m-at_inf):
                    b = b * (q - (j + 2) * p)
                bound = m*D - (n-l)
                deg = (1 + a**m * b).deg()
                exact = m*D - at_inf*(n-l)*knob("exception count", 1, 2, "boundary degree")
                need("boundary degree", deg == exact and deg >= bound and bound > 0)


def local():
    # z=x is the uniformizer, y a separating residue variable. Allow a nonconstant unit.
    for e in (1, 2, 4):
        for d in (1, 2, 3):
            t = X**e * (1 + X + Y)
            s = Y**d + X
            j = jac(t, s)
            for k in (-4, -2, -1, 0, 1, 3):
                eta = (t**k) * (1 + s) * j
                expected = e*(k + 1) - knob("different shift", 1, 0, "valuative pullback")
                need("valuative pullback", eta.order() == expected)
                if k == -1:
                    base = (1 + Y**d) * (Y**d).diff(1)
                    need("simple residue", eta.lead() == knob("ramification sign", e, -e, "simple residue") * base)
    # One degree-two map exhibits all three ways of distributing e and residue degree.
    # The target coordinates (u,v)=(x^2,y), at u=0, v=0 and u=1 respectively.
    res = (X**2)**(-1) * jac(X**2, Y)
    need("ramified single divisor", res.order() == -1 and res.lead() == 2)
    # Renaming (x,y)=(residue variable,uniformizer) reverses orientation in this chart.
    eta = X**(-1) * jac(Y**2, X)
    need("residue degree two", eta.order() == -1 and eta.lead() == -2*Y)
    for root in (-1, 1):
        u = (root + X)**2
        zeta = (u-1)**(-1) * jac(u, Y)
        need("split prime", zeta.order() == -1 and zeta.lead() == 1)
    # Nonintegral scalar and genuine unit over a generic residue field.
    eta = F(Fraction(2, 3)) * X**(-1) * Y
    need("scalar in residue", eta.order() == -1 and eta.lead() == F(Fraction(2, 3))*Y)
    # Pull back a two-form, not just its coefficient, by y=x*t.
    u, v = X, X*Y
    for i in range(-4, 4):
        for j in range(-4, 4):
            eta = (u**i) * (v**j) * (1 + u + 2*v) * jac(u, v)
            need("blowup order", eta.order() == i + j + knob("exceptional shift", 1, -1, "blowup order"))
            if eta.order() == -1:
                exponent = knob("residue exponent", j, j+1, "exceptional residue")
                need("exceptional residue", eta.lead() == Y**exponent)
                need("two marked ends", j + (-2-j) == -2)
    # Infinity: x=1/t,y=s/t, versus x=1/t,y=t*z.
    a = X**(-1)
    need("Weyl infinity", jac(a, Y*a) == knob("infinity sign", -1, 1, "Weyl infinity") * X**(-3))
    w = jac(a, Y*X)
    need("simple exact", w.order() == -1 and w.lead() == knob("exact residue sign", -1, 1, "simple exact"))
    # At a smooth isolated simple pole a free blowup never produces another pole;
    # at a toric corner every intersection blowup does. Check all strata recursively.
    def visit(i, j, depth, lower):
        if not depth:
            return
        e = i + j + 1
        need("smooth pole tree", e >= lower)
        for aa, bb in ((i, e), (e, j), (i, 0), (j, 0), (e, 0), (0, 0)):
            visit(aa, bb, depth-1, lower)
    visit(-1, 0, 4, 0)
    visit(-1, -1, 4, -1)
    # Two successive point blowups, second on the first exceptional; diagonalize
    # the strict-transform intersection form by passing to total transforms.
    def sq(a, b):
        return -2*a*a + 2*a*b - b*b
    for a in range(-4, 5):
        for b in range(-4, 5):
            need("exceptional form", sq(a, b) == -a*a - (b-a)**2)


def low():
    # Examples of classifications below and obstructions at infinity; all identities are symbolic.
    u, v = X**2, Y * X**(-1)
    need("Weyl cover", jac(u, v) == knob("Weyl degree", 2, 1, "Weyl cover"))
    u = X**3 + X
    v = Y * u.diff(0)**(-1)
    need("non-Galois control", jac(u, v) == 1 and (u.n.deg() == 3))
    # Log-torus: signed integer multiples, and a nonmonomial exact proper self-map.
    for d in (-4, -1, 1, 2, 3):
        u, v = X, Y**d
        need("toric parameter", X*Y*jac(u, v) == knob("det sign", d, -d, "toric parameter")*u*v)
    # At a root of a target toric coordinate, pullback of dlog has nonzero point residue.
    for ram in (1, 2, 4):
        b = X**ram*(1+X)
        dlog = b.diff(0)*b**(-1)
        need("curve log obstruction", dlog.order() == -1 and dlog.lead() == ram)
    # In d(a t^j) a pole of order exactly one would require j=0, whose coefficient dies.
    for j in range(-6, 7):
        term = (X**j).diff(0)
        need("exact term no residue", term == 0 or term.order() != -1)
    h = (Y - Y**(-1))**(-1)
    f, g = h*(X*Y - (X*Y)**(-1)), h*(X - X**(-1))
    bracket = X*Y*jac(g, f)
    need("proper toric", bracket == knob("toric orientation", 1, -1, "proper toric")*f*g)
    inv_h = (Y**(-1) - Y)**(-1)
    need("nontrivial deck", inv_h*(X**(-1)-X) == g and inv_h*((X*Y)**(-1)-X*Y) == f and X**(-1) != X)
    # Eight singular anticanonical plane cubic types. Pick the line at infinity conveniently.
    # Triple line, double+simple, concurrent triple; linear charts normalize the remaining univariate flag.
    for flag in (F(1), X, X*(X-1)):
        need("Euclidean flags", flag*jac(X, Y*flag**(-1)) == 1)
    need("triangle", X*Y*jac(X, Y) == X*Y)
    parab = Y-X**2
    need("tangent conic", parab*jac(X*parab**(-1), parab) == 1)
    hyper = X*Y-1
    need("secant conic", hyper*jac(X, hyper) == X*hyper)
    # Nodal/cuspidal: invert the pencil of lines through the singular point.
    u, v = Y*X**(-1), X**(-1)
    for eps in (0, 1):
        flag = Y**2-X**3-eps*X**2
        w = (u*u-eps)*v-1
        need("singular pencil", flag*jac(u, v) == w)
        if eps:
            t = (u-1)*(u+1)**(-1)
            need("nodal torus", flag*jac(t, w) == knob("nodal factor", 2, -2, "nodal torus")*t*w)
        else:
            t = -(u*w)**(-1)
            need("cusp Weyl", flag*jac(t, w) == knob("cuspidal sign", 1, -1, "cusp Weyl"))
    # Smooth cubic y^2=x^3-x: squarefree cubic, infinity smooth (Y^2 Z coefficient 1).
    # At finite branch points use dy/P'(x); at infinity the pole orders of x,y are 2,3.
    cubic = x**3-x
    for a in (-1, 0, 1):
        need("elliptic branch", cubic.sub(P(a), y) == 0 and cubic.diff(0).sub(P(a), y) != 0)
    orders = (-2, -3)
    need("elliptic residue", orders[0]-1-orders[1] == knob("infinity differential", 0, 1, "elliptic residue"))
    # Pullback of rho=t^a dt at a point of local degree n, including poles below -1.
    for a in range(-4, 4):
        for n in (1, 2, 4):
            z = X**n
            coeff = z**a * z.diff(0)
            need("curve residue order", coeff.order() == n*(a+1)-1)
            if a:
                need("marked support", coeff.order() != 0)
    for n in range(2, 12):
        need("three marks", knob("mark threshold", 3, 2, "three marks")*(n-1) > 2*n-2)
        need("hyperbolic RH", all(n*(2*g-2) > 2*g-2 for g in (2, 3, 11)))
    sols = [(e, s) for e in range(1, 10) for s in range(1, 13) if e*e*s == 1]
    need("elliptic multiplier", sols == [(1, 1)])


def four():
    # Write R=N/D. Differentiate by the quotient rule, clear denominators independently.
    n = (x**2 + knob("Lattes numerator", 1, -1, "duplication"))**2
    d = knob("Lattes denominator", 4, 2, "duplication")*(x**3-x)
    h = n.diff(0)*d - n*d.diff(0)
    lhs = knob("duplication scale", 4, -4, "duplication")*(n**3-n*d**2)*d
    need("duplication", lhs == (x**3-x)*h**2)
    # Denominator splits into these distinct roots; no cancellation at any of them.
    for a in (-1, 0, 1):
        need("degree no cancellation", d.sub(P(a), y) == 0 and n.sub(P(a), y) != 0)
    R = F(n, d)
    need("generic degree", max(n.deg(), d.deg()) == knob("generic degree knob", 4, 3, "generic degree"))
    # Show a matching lower bound: four distinct fractional-linear elements in a generic fiber.
    # The polynomial N(T)-uD(T) gives the upper bound four over the transcendental inverse-image parameter.
    maps = [X, -X**(-1), (X+1)*(X-1)**(-1), (1-X)*(X+1)**(-1)]
    for i, t in enumerate(maps):
        need("distinct witnesses", all(t != b for b in maps[:i]))
        nt = (t**2+1)**2
        dt = 4*(t**3-t)
        need("generic fiber witnesses", nt == R*dt)
    # z/R' is linear in z over k(x); check Jacobian without relying on the asserted formula.
    derivative = F(h, d**2)
    V = Y * derivative**knob("fiber derivative power", -1, 1, "lift Jacobian")
    need("lift Jacobian", jac(R, V) == 1)
    ratio = F(n**3-n*d**2, d**3)
    need("fiber power", (V**2)*ratio == F(y**2*(x**3-x), knob("flag multiplier", 4, 2, "fiber power")))
    # Symbolic scalar group: a term 4^i*c^j equals 1 if (i,j) is an integral
    # multiple of (-a,2a-1). Handles negative powers and a=0 without choosing any roots.
    special = F(y*y*(x**3-x))
    z = -(special * Y**(-1))**(-1)
    need("a=1 Weyl chart", special * jac(X, z) == 1)
    for a in range(-9, 10):
        b = 2*a-1
        i, j = -a, 2*a-knob("Poisson exponent", 1, 0, "scalar relation")
        need("scalar relation", b != 0 and j % b == 0 and i == -a*(j//b))


def main():
    global group, active
    suites = {"jump": jump, "local": local, "low": low, "four": four}
    for group, fun in suites.items():
        fun()
    baseline = count
    cases = sorted(sites.items())
    for name, (group, alarm) in cases:
        active = name
        try:
            suites[group]()
        except Bad as err:
            if str(err) != alarm:
                raise RuntimeError("wrong failure for " + name + ": " + str(err))
        else:
            raise RuntimeError("surviving mutant: " + name)
    active = ""
    need("mutation floor", len(cases) >= 25)
    print("Independent exact identities: %d passed" % baseline)
    print("Height pairs: (6,8) (8,11) (10,14) (12,17); generic extension degree: 4")
    print("Distinct one-site mutations caught at their designated checks: %d/%d" % (len(cases), len(cases)))


if __name__ == "__main__":
    main()
