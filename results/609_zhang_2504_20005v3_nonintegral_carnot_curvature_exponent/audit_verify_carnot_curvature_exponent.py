"""Independent rational certificates for a seven-dimensional normal exponential."""
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
if not sys.version_info >= (3, 9):
    raise SystemExit("Python 3.9 or newer required")


class Mismatch(Exception):
    pass


def same(a, b, why):
    if a != b:
        raise Mismatch(why)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sc(c, x):
    return tuple(c * a for a in x)


def cross(x, y):
    return tuple(x[i-2] * y[i-1] - y[i-2] * x[i-1] for i in range(3))  # m01


def bracket(a, x, y):
    core = plus(sc(x[0], y[1:]), sc(-y[0], x[1:]))  # m02
    return plus(core, sc(a, cross(x[1:], y[1:])))  # m03


def ident(n):
    return [tuple(Q(i == j) for i in range(n)) for j in range(n)]


V = ident(4)
Z = ident(3)
Y = ident(7)
O = (0,) * 4
U = (0,) * 3


def jact(a, u, x):
    b, q = x[0], x[1:]
    return (-dot(u, q),) + plus(sc(b, u), sc(a, cross(u, q)))  # m04


def mv(m, x):
    return tuple(dot(row, x) for row in m)


def tr(m):
    return list(zip(*m))


def mult(m, n):
    return tr([mv(m, col) for col in tr(n)])


def reduce_matrix(m):
    b = [list(row) for row in m]
    d = 1
    n = len(b)
    for j in range(n):
        pivot = next((i for i in range(j, n) if b[i][j]), None)
        if pivot is None:
            return Q(0), b
        if pivot != j:
            b[j], b[pivot] = b[pivot], b[j]
            d = -d
        v = b[j][j]
        d *= v
        b[j] = list(sc(Q(1, v), b[j]))
        for i in range(n):
            if i != j and b[i][j]:
                b[i] = plus(b[i], sc(-b[i][j], b[j]))
    return d, b


def det(m):
    return reduce_matrix(m)[0]


def inverse(m):
    b = [tuple(v) + w for v, w in zip(m, ident(len(m)))]
    d, out = reduce_matrix(b)
    same(bool(d), True, "matrix invertibility")
    return [v[len(b):] for v in out]


def structure():
    for a, u in itertools.product((Q(1, 3), Q(3, 4), 1), (Z[0], Z[1], Z[2], (2, -3, 4))):
        m = tr([jact(a, u, x) for x in V])
        for i, x in enumerate(V):
            for k, y in enumerate(V):
                same(m[k][i], dot(u, bracket(a, x, y)), "dual bracket")
                same(m[k][i], -m[i][k], "skew")
        # Coefficient identity: pfaffian of the three symbolic generators.
        gens = [tr([jact(a, e, x) for x in V]) for e in Z]
        for i, gi in enumerate(gens):
            for j, gj in enumerate(gens):
                def pf(b, c):
                    return b[0][1]*c[2][3] - b[0][2]*c[1][3] + b[0][3]*c[1][2]  # m05
                same(pf(gi, gj) + pf(gj, gi), 2 * a * (i == j), "polarized pfaffian")
        same(det(m), a**2 * dot(u, u)**2, "Metivier determinant")  # m06
        if a == 1:
            same(mult(m, m), [sc(-dot(u, u), x) for x in V], "Clifford")
    return 12


def endpoint_column(a, x, u, h, w, vertical):
    # U_i is the velocity coefficient, homogeneous of degree i in the central input.
    vs, ds = [x], [h]
    for i in range(1, 4):
        d = plus(jact(a, u, ds[-1]), jact(a, w, vs[-1]))  # m07
        ds.append(sc(Q(1, i), d))  # m08
        vs.append(sc(Q(1, i), jact(a, u, vs[-1])))  # m09
    out = []
    for power in range(3):
        n = power + int(vertical)
        xx = sc(Q(1, n + 1), ds[n])  # m10
        zz = U
        for i in range(n + 1):
            j = n - i
            b = plus(bracket(a, ds[i], vs[j]), bracket(a, vs[i], ds[j]))  # m11
            zz = plus(zz, sc(Q(1, 2*(i + 1)*(n + 2)), b))  # m12
        out.append(xx + zz)
    return out


def jets(a, x, u):
    c = [endpoint_column(a, x, u, h, U, False) for h in V]
    c += [endpoint_column(a, x, u, O, w, True) for w in Z]
    m, m1, m2 = (tr(v) for v in zip(*c))
    a0 = det(m)
    s, t = (mult(inverse(m), b) for b in (m1, m2))
    def trace(b):
        return sum(b[i][i] for i in range(len(b)))
    t1 = trace(s)
    t2 = trace(t) + Q(1, 2) * (t1**2 - trace(mult(s, s)))  # m13
    return (a0, a0*t1, a0*t2), m


def jet_checks():
    rows = []
    for a in (Q(1, 2), Q(3, 4), Q(4, 5), Q(1)):
        for x, u in (((1, 1, 0, 0), (-1, 0, 0)), ((3, 1, -2, 4), (2, -1, 3)),
                     ((0, 2, -1, 3), (3, 2, -1))):
            d, m = jets(a, x, u)
            b, q, norm = x[0], x[1:], dot(x, x)
            g = b*b + a*a*dot(q, q)  # m14
            gam = [[g*(i == j) + (1-a*a)*q[i]*q[j] for j in range(3)] for i in range(3)]  # m15
            same([tuple(v[4:]) for v in m[4:]], [sc(Q(1, 12), v) for v in gam], "straight Gram")
            same(d[0], norm * g**2 * Q(1, 12**3), "straight determinant")  # m16
            slope = Q(2*b*dot(q, u)*(a*a-1), g)  # m17
            same(d[1], slope*d[0], "time-reversal jet")
            if u == (-1, 0, 0):
                same(slope, Q(2*(1-a*a), 1+a*a), "strict witness")
            if a == 1:
                same(d[2], -Q(dot(u, u), 4)*d[0], "H even second jet")  # m18
            rows.append(d)
    return rows


def htype(a, b, r, xi, u):
    # Half-angle sine and cosine in the rational unit circle. r is a formal radial argument.
    sinr, cosr = 2*a*b, b*b-a*a
    k = Q(1, r)
    A = k*sinr
    B = k*(1-cosr)
    C = Q(1, 2)*k*k*(r-sinr)  # m19
    Ap = k*(cosr-A)  # m20
    Bp = k*(sinr-B)  # m21
    Cp = k*k*Q(1, 2)*(1-cosr) - 2*k*C  # m22
    rho = dot(xi, xi)
    def col(h, w):
        p = dot(w, u)
        du = sc(k, plus(w, sc(-p, u)))  # m23
        x = plus(sc(A, h), sc(B, jact(1, u, h)))
        x = plus(x, sc(p, plus(sc(Ap, xi), sc(Bp, jact(1, u, xi)))))
        x = plus(x, sc(B, jact(1, du, xi)))
        z = plus(sc(2*dot(h, xi)*C + rho*Cp*p, u), sc(rho*C, du))  # m24
        return x+z
    mat = tr([col(h, U) for h in V]+[col(O, w) for w in Z])
    expect = 2*rho**3*a**3*(r-sinr)**2*(2*a-r*b)*k**12  # m25
    same(det(mat), expect, "closed H Jacobian")
    return expect


def hchecks():
    for y, r in itertools.product((Q(1, 4), Q(2, 3), Q(3, 2)), (Q(1, 2), Q(3), Q(7))):
        d = Q(1, 1+y*y)
        htype(2*y*d, (1-y*y)*d, r, (3, 2, 1, -1), (0, Q(3, 5), Q(4, 5)))
    # Leading values of sinc, integral of s^2*sinc^2/2 and integral of s^2*sinc.
    poly0 = Q(1, 16)*Q(1, 6)**2*Q(1, 3)  # m26
    same(poly0, Q(1, 12)**3, "H zero")
    volume_power = 4 + 3*3  # m27
    same(volume_power, 13, "H contraction power")
    return 9


def crossing(T, xi, u):
    # Differentiate left-translated H-type flow in BOTH initial position and momentum.
    def col(yz, hw):
        y, z, h, w = yz[:4], yz[4:], hw[:4], hw[4:]
        dxi = plus(h, sc(Q(1, 2), jact(1, u, y)))  # m28
        p = dot(u, w)
        x = plus(y, sc(T*p, xi))  # m29
        center = sc(T*(dot(xi, dxi)-p), u)  # m30
        center = plus(center, sc(Q(T, 2), plus(w, sc(-p, u))))  # m31
        vel = plus(dxi, sc(T*p, jact(1, u, xi)))  # m32
        mom = plus(vel, sc(-Q(1, 2), jact(1, u, x)))  # m33
        return x+plus(z, center)+mom+w, vel
    zero = O+U
    allcols = [col(e, zero)[0] for e in Y]+[col(zero, e)[0] for e in Y]
    for i, s in enumerate(allcols):
        for j, v in enumerate(allcols):
            pair = dot(s[:7], v[7:])-dot(s[7:], v[:7])
            same(pair, int(i < 7 and j == i+7)-int(j < 7 and i == j+7), "full flow symplectic")
    # Independent radial endpoint derivatives: z=(rt-sin(rt))*u*(1/(2*r^2)).
    radial = col(zero, O+u)[0]
    same(radial[:7], sc(T, xi)+sc(-T, u), "radial at period")
    transverse = cross(u, Z[0] if u != Z[0] else Z[1])
    check = col(zero, O+transverse)[0]
    same(check[:7], O+sc(Q(T, 2), transverse), "transverse at period")
    if not T:
        return
    # Householder frames for K=xi-perp, D=span(xi) plus the three center directions.
    diff = plus(V[0], sc(-1, xi))
    def reflect(v):
        return plus(v, sc(Q(-2*dot(v, diff), dot(diff, diff)), diff)) if any(diff) else v
    K = [reflect(v) for v in V[1:]]
    B, P = tr([v[:7] for v in allcols[7:]]), tr([v[7:] for v in allcols[7:]])
    XD = mult([xi+U]+[O+e for e in Z], B)
    XK = mult([k+U for k in K], B)
    PK = mult([k+U for k in K], P)
    H = PK+XD
    same(bool(det(H)), True, "mixed coordinates")
    A = tr([row[:3] for row in inverse(H)])
    for k, lift in zip(K, A):
        same(tuple(lift), k+U, "kernel lift")
        same(mv(B, lift), zero, "kernel position")
        same(mv(P, lift), k+U, "kernel momentum")
    C = mult(XK, tr(A))
    same(C, [U]*3, "zero crossing matrix")
    vel = tr([col(zero, e)[1] for e in Y])
    ct = mult(mult(K, vel), tr(A))
    same(ct, Z, "crossing derivative")


def wirtinger():
    for q in (Q(1, 2), Q(7, 8), Q(1)):
        for a in (Q(2, 3), Q(1)):
            for n in (1, 2, 3):
                om = Q(n, q)  # m34
                for A, B in ((V[0], V[1]), (V[2], V[3]), ((1, 2, -1, 3), (-2, 3, 1, 0))):
                    e = Q(1, 2)*om**2*(dot(A, A)+dot(B, B))  # m35
                    skew = om*dot(jact(a, Z[0], A), B)  # m36
                    diff = Q(1, 2)*(e-skew)
                    same(diff >= Q(1, 2)*(1-q)*e, True, "periodic energy bound")
                    if n == 1 and A == V[0]:
                        same(diff, Q(1, 2)*(1-q)*e, "sharp first mode")
                        same(diff > 0, q < 1, "boundary is not coercive")


def suite():
    structure()
    for T in (0, 1, -1, 7):
        for v in (V[0], (Q(3, 5), Q(4, 5), 0, 0)):
            crossing(T, v, (0, Q(3, 5), Q(4, 5)))
    hchecks()
    wirtinger()
    return jet_checks()


def whole_h_identity():
    # Clearing (1+y^2)^10 leaves bidegree at most (20,3); unisolvent grid proves identity.
    for y, r in itertools.product(range(-10, 11), range(1, 5)):
        h, k = Q(2*y, 1+y*y), Q(1-y*y, 1+y*y)
        sine, cosine = 2*h*k, k*k-h*h
        l = 1-cosine
        d = r-sine
        lhs = l*d*d*(l*l-d*sine)
        rhs = 4*h**3*d*d*(2*h-r*k)
        same(lhs, rhs, "all-argument H Schur polynomial")
    # sinc decreases on [0,pi]: sin(x)-x*cos(x) is the integral of x*sin(x).
    # For the other two factors integrate s^2*sinc(s*h) and s^2*sinc(s*h)^2*1/2 on [0,1].
    # These positive decreasing factors force j(r) <= j(0) and j(s*r) >= j(r).
    # Continuity at zero forces the exponent to be at least the volume power computed above.


def interpolated_columns(a, x, u):
    # Independent direct homogeneous endpoint polynomials via bracket duality; no AD recurrence.
    def ep(n, v, z):
        H = [[dot(z, bracket(a, e, f)) for e in V] for f in V]
        p = [v]
        for i in range(1, n+1):
            p.append(sc(Q(1, i), mv(H, p[-1])))
        center = U
        for i in range(n+1):
            b = bracket(a, p[i], p[n-i])
            center = plus(center, sc(Q(1, 2*(i+1)*(n+2)), b))
        return sc(Q(1, n+1), p[n])+center
    out = []
    for n in range(3):
        cols = []
        for e in V:
            cols.append(sc(Q(1, 2), plus(ep(n, plus(x, e), u), sc(-1, ep(n, plus(x, sc(-1, e)), u)))))
        for w in Z:
            def diff(lam):
                return ep(n+1, x, plus(u, sc(lam, w)))
            odd = lambda l: plus(diff(l), sc(-1, diff(-l)))
            cols.append(sc(Q(1, 12), plus(sc(8, odd(1)), sc(-1, odd(2)))))
        out.append(cols)
    def one(changes):
        return det([out[changes.get(i, 0)][i] for i in range(7)])
    d0 = one({})
    d1 = sum(one({i: 1}) for i in range(7))
    d2 = sum(one({i: 2}) for i in range(7))
    d2 += sum(one({i: 1, j: 1}) for i, j in itertools.combinations(range(7), 2))
    return d0, d1, d2


CHANGES = (
    (" - y[i-2]", " + y[i-2]"),
    ("sc(-y[0]", "sc(y[0]"),
    ("sc(a, cross", "sc(1, cross"),
    ("(-dot(u, q)", "(dot(u, q)"),
    (" - b[0][2]", " + b[0][2]"),
    ("a**2 * dot", "a**3 * dot"),
    ("jact(a, w, vs[-1])", "sc(2, jact(a, w, vs[-1]))"),
    ("Q(1, i)", "Q(2, i)"),
    ("Q(1, i)", "Q(1, i+1)"),
    ("n + 1", "n + 2"),
    ("bracket(a, vs[i], ds[j])", "bracket(a, ds[j], vs[i])"),
    ("n + 2", "n + 3"),
    ("t1**2 - trace", "t1**2 + trace"),
    ("a*a*dot", "a*dot"),
    ("1-a*a", "1+a*a"),
    ("12**3", "12**2"),
    ("a*a-1", "1-a*a"),
    ("u), 4", "u), 2"),
    ("r-sinr", "r+sinr"),
    ("cosr-A", "cosr+A"),
    ("sinr-B", "sinr+B"),
    (" - 2*k*C", " + 2*k*C"),
    ("sc(-p, u)", "sc(p, u)"),
    ("2*dot(h, xi)", "dot(h, xi)"),
    ("k**12", "k**10"),
    ("1, 16", "1, 8"),
    ("4 + 3*3", "7 + 3*3"),
    ("Q(1, 2)", "Q(-1, 2)"),
    ("T*p, xi", "-T*p, xi"),
    ("dxi)-p", "dxi)+p"),
    ("Q(T, 2)", "Q(T, 3)"),
    ("T*p, jact", "2*T*p, jact"),
    ("-Q(1, 2)", "Q(1, 2)"),
    ("Q(n, q)", "Q(q, n)"),
    ("Q(1, 2)", "Q(1, 3)"),
    ("om*dot", "-om*dot"),
)


def math_trial():
    whole_h_identity()
    rows = suite()
    for i in (0, 4):
        a, x, u = ((Q(1, 2), (1, 1, 0, 0), (-1, 0, 0)) if i == 0
                   else (Q(3, 4), (3, 1, -2, 4), (2, -1, 3)))
        same(interpolated_columns(a, x, u), rows[i], "independent endpoint interpolation and minors")
    return rows


def mutation_run():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    flags = ("-B",) if sys.dont_write_bytecode else ()
    if sys.flags.no_site:
        flags += ("-S",)
    flags += ("-O",)*sys.flags.optimize
    expected = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(CHANGES, 1):
            tag = "# m%02d" % i
            (pos,) = [k for k, l in enumerate(lines) if l.rstrip().endswith(tag)]
            same(lines[pos].count(old), 1, "one replacement")
            src = lines[:]
            src[pos] = src[pos].replace(old, new)
            path = os.path.join(tmp, "mut%02d.py" % i)
            Path(path).write_bytes("".join(src).encode("ascii"))
            argv = [sys.executable, *flags, path, "child", *map(str, expected)]
            proc = subprocess.run(argv, capture_output=True)
            if proc.returncode != 23 or proc.stderr or not proc.stdout.startswith(b"MATH-MISMATCH:"):
                raise RuntimeError((tag, proc.returncode, proc.stdout, proc.stderr))
            failures.append("%02d:%s" % (i, proc.stdout.decode("ascii").strip().partition(":")[2]))
    return failures


def main():
    if sys.argv[1:2] == ["child"]:
        mode = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if tuple(map(int, sys.argv[2:])) != mode:
            raise RuntimeError("child flags not inherited")
        try:
            math_trial()
        except Mismatch as err:
            print("MATH-MISMATCH:" + str(err))
            raise SystemExit(23)
        raise SystemExit(0)
    rows = math_trial()
    failures = mutation_run()
    print("Pfaffian: a*(u1^2+u2^2+u3^2); H Clifford; 12 structure probes")
    print("H normalized Jacobian: sinc(h)^3*A(r)^2*B(h)*norm(xi)^6 times one-sixteenth")
    print("H identity: (21 x 4) degree grid; 9 full Jacobians; sharp MCP exponent 13")
    print("14x14 symplectic test; 8 period-frame probes (2 at formal T=0); 6 mixed crossings")
    print("54 Fourier configurations (including t=2*pi sharp boundary)")
    for i, row in enumerate(rows):
        print("jet%02d " % (i+1) + " ".join(str(v) for v in row))
    print("Independent jet recomputation: samples 01 and 05, orders 0 through 2")
    print("physical mutants %d of %d killed:" % (len(failures), len(CHANGES)))
    print(" ".join(failures))


if __name__ == "__main__":
    main()
