"""Run with python3 -B -S [ -O ] verify_blind_referee_pintea.py."""
import ast
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathError(Exception):
    pass


def ck(value, label):
    if not value:
        raise MathError(label)


# Sparse integer polynomials; coefficients can also be fractions.
class P:
    def __init__(self, n, terms):
        self.n = n
        self.a = {m: c for m, c in terms.items() if c}

    def lift(self, b):
        if isinstance(b, P):
            if b.n != self.n:
                raise ValueError("ring mismatch")
            return b
        return P(self.n, {(0,) * self.n: b})

    def __add__(self, b):
        out = self.a.copy()
        for m, c in self.lift(b).a.items():
            out[m] = out.get(m, 0) + c
        return P(self.n, out)

    __radd__ = __add__

    def __neg__(self):
        return P(self.n, {m: -c for m, c in self.a.items()})

    def __sub__(self, b):
        return self + (-self.lift(b))

    def __rsub__(self, b):
        return self.lift(b) + (-self)

    def __mul__(self, b):
        out = {}
        for m, a in self.a.items():
            for t, c in self.lift(b).a.items():
                mt = tuple(i + j for i, j in zip(m, t))
                out[mt] = out.get(mt, 0) + a * c
        return P(self.n, out)

    __rmul__ = __mul__

    def __pow__(self, k):
        return math.prod([self] * k, start=self.lift(1))

    def __eq__(self, b):
        return self.a == self.lift(b).a

    def d(self, j=0):
        out = {}
        for m, c in self.a.items():
            if m[j]:
                k = list(m)
                k[j] -= 1
                out[tuple(k)] = c * m[j]
        return P(self.n, out)

    def at(self, *v):
        return sum(c * math.prod(z**i for i, z in zip(m, v)) for m, c in self.a.items())


def variables(n):
    return [P(n, {tuple(int(i == j) for i in range(n)): 1}) for j in range(n)]


def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return a


def rem(a, b):
    a = trim(a)
    while len(a) >= len(b):
        k = len(a) - len(b)
        c = Q(a[-1], b[-1])
        for i in range(len(b)):
            a[k + i] -= c * b[i]
        a = trim(a)
    return a


def sturm(p):
    # -/+ infinity are encoded by strings throughout.
    v = [p.a.get((i,), 0) for i in range(max(m[0] for m in p.a) + 1)]
    a = [trim(v), trim([i * x for i, x in enumerate(v)][1:])]
    while a[-1]:
        a.append([-t for t in rem(a[-2], a[-1])])
    return a[:-1]


def sign(v):
    return int(v > 0) - int(v < 0)


def variation(chain, z):
    signs = []
    for a in chain:
        if z == "-":
            val = a[-1] * (-1)**(len(a) - 1)
        elif z == "+":
            val = a[-1]
        else:
            val = sum(c * z**i for i, c in enumerate(a))
        if val:
            signs.append(sign(val))
    return sum(u != v for u, v in zip(signs, signs[1:]))


def roots(p, a="-", b="+"):
    chain = sturm(p)
    return variation(chain, a) - variation(chain, b)


def algebraic(p, side):
    # Evaluate at x=side/sqrt(3), in the basis (1,1/sqrt(3)).
    return tuple(sum(c * Q(side**m[0], 3**(m[0] // 2)) for m, c in p.a.items()
                     if m[0] % 2 == j) for j in (0, 1))


def intersects(l, r, a, b):
    # Open Hessian interval (l,r), finite closed sublevel [a,b].
    return (r is None or a < r) and (l is None or l < b)


def one_dim():
    x, = variables(1)
    f = x**6 - 25*x**4 + 135*x**2 - 500*x  # @25~24
    y = 6*x**5 - 100*x**3 + 270*x  # @100~101
    grad = f.d()
    ck(grad == y - 500, "sextic derivative")
    h = 30*(x*x-1)*(x*x-9)  # @30~29
    ck(grad.d() == h and roots(h) == 4, "sextic Hessian factorization")
    poles = (-3, -1, 1, 3)  # @-3~-4
    vals = tuple(y.at(i) for i in poles)
    ck(vals == (432, -176, 176, -432), "sextic turning values")
    test = (-4, -2, 0, 2, 4)  # @-2~-3
    ck(tuple(sign(h.at(i)) for i in test) == (1, -1, 1, -1, 1), "sextic branch signs")
    for a, b in zip(("-",) + poles, poles + ("+",)):
        ck(roots(y, a, b) == 1, "five simple unshifted roots")
    ck(roots(grad) == roots(grad, 3, 4) == 1 and grad.at(3) < 0 < grad.at(4), "unique sextic minimum")
    ck(max(vals) < 500, "decreasing throughout the defect")
    s = f.at(-3)  # @-3~3
    ck(s == 1419 and all(f.at(i) <= s for i in poles), "supremum from the open defect")
    p = f - s
    ck(roots(p) == 2 and roots(p, 5, 6) == 1 and p.at(-3) == 0, "sextic sublevel endpoints")
    ck(len(sturm(p)[-1]) == 1 and p.at(0) < 0, "sextic regularity")
    intervals = ((None, -3), (-1, 1), (3, None))  # @(-1, 1)~(-3, -1)
    rng = [(None if a is None else y.at(a), None if b is None else y.at(b)) for a, b in intervals]
    val = sum((a is None or a < 0) and (b is None or 0 < b) for a, b in rng)
    # b belongs to (5,6); no Hessian endpoint between 5 and b.
    triple = val, roots(grad, 3, 4), sum(intersects(a, b, -3, 5) for a, b in intervals)
    ck(triple == (3, 1, 2) and val == len(intervals), "sextic restricted triple")
    g = x**4 - 2*x**2 - 4*x  # @2*x~3*x
    u = 4*x**3 - 4*x  # @4*x**3~5*x**3
    v = g.d()
    ck(v == u - 4, "quartic derivative")
    k = 4*(3*x*x-1)  # @3*x~4*x
    ck(v.d() == k and roots(k) == 2 and k.at(0) < 0 < k.at(1), "quartic signs")
    hi = algebraic(u, -1)  # @-1~1
    ck(hi == (0, Q(8, 3)) and algebraic(u, 1) == (0, -hi[1]), "quartic two turning values")
    ck(hi[1]**2 < 3*4**2 and roots(v) == roots(v, 1, 2) == 1, "quartic unique positive minimum")
    ac, bc = algebraic(g, -1)  # @-1~1
    ck((ac, bc) == (Q(-5, 9), 4), "quartic exact supremum")
    # H=(g-ac)^2-bc^2/3 has both conjugate levels, with no repeated or common critical root.
    hnorm = 3*(g-ac)**2 - bc**2  # @3*~4*
    ck(roots(hnorm) == 4 and len(sturm(hnorm)[-1]) == 1, "quartic conjugate regular levels")
    ck(rem([hnorm.a.get((i,), 0) for i in range(9)], [-1, 0, 3]) == [], "quartic endpoint norm")
    ck(bc > 0 and 3*(g.at(2)-ac)**2 < bc**2 < 3*(g.at(3)-ac)**2, "quartic right endpoint (2,3)")
    ck(g.at(3) > ac and v.at(-1) == v.at(1) == -4 and k.at(-1) == k.at(1) == 8, "quartic fiber")
    # Ordered Hessian endpoints are algebraic: use ranks rather than floating values.
    domains = ((None, 0), (1, None))  # @None, 0~None, 1
    ck((len(domains), roots(v), sum(intersects(a, b, 0, 2) for a, b in domains)) == (2, 1, 1),
       "quartic residual triple")
    tilt = 4*x**3 - 4*x - 10  # @10~11
    ck(tilt == u - 10 and roots(tilt) == roots(tilt, 1, 2) == 1, "Cassini axial critical point")


def det(a):
    n = len(a)
    out = 0
    for p in itertools.permutations(range(n)):
        inv = sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
        out += (-1)**inv * math.prod(a[i][p[i]] for i in range(n))
    return out


def cassini(n):
    w = variables(n)
    x = w[0]
    z2 = sum(t*t for t in w[1:])
    u = x*x + z2  # @+ z2~- z2
    f = u*u - 2*x*x + 2*z2 - 10*x  # @+ 2*z2~- 2*z2
    grad = [f.d(i) for i in range(n)]
    ax = 4*x*(u-1) - 10  # @u-1~u+1
    trans = [4*(u+1)*v for v in w[1:]]  # @u+1~u-1
    ck(grad == [ax] + trans, "Cassini gradient")
    h = [[grad[i].d(j) for j in range(n)] for i in range(n)]
    diag = [4*(u-1)] + [4*(u+1)]*(n-1)  # @4*(u+1)~3*(u+1)
    for i, j in itertools.product(range(n), repeat=2):
        rank_one = 8*w[i]*w[j]  # @8*w~7*w
        ck(h[i][j] == rank_one + (diag[i] if i == j else 0), "Cassini full Hessian")
    for k in range(1, n+1):
        for part in itertools.combinations(range(n), k):
            a = [[h[i][j] for j in part] for i in part]
            base = math.prod(diag[i] for i in part)
            inc = sum(8*w[i]**2 * math.prod(diag[j] for j in part if j != i) for i in part)  # @8*w~4*w
            ck(det(a) == base + inc, "all principal minors via rank one")
    delta = 3*u*u + 2*x*x - 2*z2 - 1  # @- 2*z2~+ 2*z2
    fulldet = 4**n * (u+1)**(n-2) * delta  # @4**n~3**n
    ck(det(h) == fulldet, "inertia from positive transverse block and determinant")
    for side in (-1, 1):
        site = (side,) + (0,)*(n-1)
        ck([a.at(*site) for a in grad] == [-10] + [0]*(n-1), "Cassini common regular gradient")
        hh = [[a.at(*site) for a in row] for row in h]
        ck(hh == [[8*int(i == j) for j in range(n)] for i in range(n)], "Cassini positive endpoint Hessian")
    ck(f.at(1, *([0]*(n-1))) == -11 and f.at(*([0]*n)) == 0, "level and minimum separation")
    # Independent arbitrary-vector certificate in the 2n+1 variable polynomial ring.
    vars_ = variables(2*n+1)
    wp, v, t = vars_[:n], vars_[n:2*n], vars_[-1]
    a = sum(s*s for s in wp)
    b = sum(s*s for s in v)
    c = sum(i*j for i, j in zip(wp, v))
    q0 = -4*v[0]**2 + 4*sum(s*s for s in v[1:])  # @-4*v~4*v
    qw = sum(h[i][j].at(*wp)*v[i]*v[j] for i in range(n) for j in range(n))
    tw = [t*s for s in wp]
    qt = sum(h[i][j].at(*tw)*v[i]*v[j] for i in range(n) for j in range(n))
    increase = 4*a*b + 8*c*c  # @8*c~6*c
    ck(qw == q0 + increase, "quadratic form decomposition")
    ck(qw-qt == (1-t*t)*increase, "strict radial contraction by sum of squares")
    ck(qw-4*(a-1)*b == 8*sum(s*s for s in v[1:]) + 8*c*c, "positive outside the unit ball")


def polar():
    # Free jets; formal chain derivation represents angular differentiation at arbitrary angle.
    r, h, h1, h2, q, q1, q2 = variables(7)

    def dt(a):
        return a.d(1)*h1 + a.d(2)*h2 + a.d(4)*q1 + a.d(5)*q2

    f = Q(1, 2)*(r-1)**2 + h + (r-1)*q  # @1, 2~1, 3
    fr, ft = f.d(), dt(f)
    rr = fr.d()
    mixed = r*dt(fr) - ft  # @- ft~+ ft
    angular = r*fr + dt(ft)  # @+ dt~- dt
    ck(rr == 1 and mixed == q1-h1, "polar rr and r^2 mixed")
    e = q+h2  # @+h2~-h2
    ck(angular == (r-1)*(r+q+q2) + e, "polar r^2 angular")
    s = q1 - h1  # @- h1~+ h1
    dd = r*r*rr*angular - mixed*mixed  # @- mixed~+ mixed
    slack1 = r*r*(r-1)*(q+q2+Q(1, 2))  # @1, 2~1, 4
    slack2 = r*r*(e-s*s)  # @e-s~e+s
    slack3 = (r*r-1)*s*s  # @r*r-1~r*r+1
    lower = r*r*(r-1)*(r-Q(1, 2))  # @1, 2~1, 4
    ck(dd-lower == slack1+slack2+slack3, "polar determinant lower bound certificate")
    amp, w, b, b1, h_1, h_2, h_3 = variables(7)
    hx2 = amp*h_2  # @amp*h_2~amp*h_3
    qv = amp*(b*b-h_2)  # @b*b~b
    ck(hx2+qv == amp*b*b, "cutoff cancellation")
    wmix = amp*(-h_3+2*b*b1-w*w*h_1)  # @2*b~3*b
    ck(wmix == amp*(-h_3+2*b*b1)-w*w*amp*h_1, "scaled mixed derivative")
    center = qv.at(2, 1, 1, 0, 0, 2, 0)  # @0, 2, 0~0, 1, 0
    ck(center == -2 and fr.at(3, 0, 0, 0, center, 0, 0) == 0, "positive exterior critical radius")


def math_checks():
    one_dim()
    polar()
    for n in (2, 3, 4):
        cassini(n)


def flags(opt):
    return (sys.flags.dont_write_bytecode == 1 and sys.flags.no_site == 1
            and sys.flags.optimize == opt and opt in (0, 1))


def main():
    args = sys.argv[1:]
    opt = sys.flags.optimize
    child = len(args) == 2 and args[0] == "--child"
    if not flags(int(args[1]) if child else opt) or (args and not child):
        print("FLAG_OR_ARGUMENT_ERROR")
        return 64
    try:
        math_checks()
    except MathError as err:
        print("MATH_FAIL:" + str(err))
        return 86
    if child:
        print("NO_MATHEMATICAL_CHANGE_DETECTED")
        return 1
    data = pathlib.Path(__file__).read_bytes()
    src = data.decode("ascii")
    lines = src.splitlines(True)
    if data.startswith(b"#!") or "\r" in src or not src.endswith("\n") or max(map(len, src.splitlines())) > 115:
        raise ValueError("format")
    banned = (ast.Div, ast.Assert)
    nodes = ast.walk(ast.parse(src))
    if any(isinstance(nd, banned) or isinstance(getattr(nd, "value", None), float) for nd in nodes):
        raise ValueError("syntax constraint")
    if "bit_" + "count" in src:
        raise ValueError("source constraint")
    flagv = ["-B", "-S"] + (["-O"] if opt else [])
    edits = []
    token = "  # " + "@"
    for i, line in enumerate(lines):
        if token in line:
            before, rule = line.rstrip("\n").split(token)
            old, new = rule.split("~")
            if before.count(old) != 1:
                raise ValueError("ambiguous source edit at " + str(i+1))
            edits.append((i, before.replace(old, new) + token + rule + "\n"))
    if len(edits) < 34:
        raise ValueError("insufficient independent edited lines")
    with tempfile.TemporaryDirectory() as d:
        for k, (i, replacement) in enumerate(edits):
            path = pathlib.Path(d, "variant_" + str(k+1) + ".py")
            path.write_bytes(("".join(lines[:i]) + replacement + "".join(lines[i+1:])).encode("ascii"))
            run = subprocess.run([sys.executable] + flagv + [os.fspath(path), "--child", str(opt)],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
            if run.returncode != 86 or run.stderr or not run.stdout.startswith(b"MATH_FAIL:"):
                evidence = repr((run.returncode, run.stdout, run.stderr))
                raise ValueError("mutant at line " + str(i+1) + ": " + evidence)
    print("Sextic: s=1419; restricted triple=(3,1,2); two simple level crossings.")
    print("Quartic: s=-5/9+4/sqrt(3); restricted triple=(2,1,1); positive critical root.")
    print("Cassini: n=2,3,4 all principal minors and radial contraction verified identically.")
    print("Polar: independent free jets, determinant bound, cutoff identities, exterior critical center.")
    print("Physical mathematical single-line mutations killed: " + str(len(edits)) + "/" + str(len(edits)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
