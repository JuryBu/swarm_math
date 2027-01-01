"""Exact finite regression witnesses for the Weyl referee report, no external packages."""
import ast
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(label, condition):
    if not condition:
        print("FAIL " + label)
        raise SystemExit(9)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sc(k, x):
    return tuple(k * a for a in x)


def sub(x, y):
    return add(x, sc(-1, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def basis(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def cross(x, y):
    return tuple(x[(k+1)%3] * y[(k+2)%3] - x[(k+2)%3] * y[(k+1)%3] for k in range(3))


def bracket(model, x, y):
    if model == "hor":
        return (0,) + tuple(y[0]*x[i] - x[0]*y[i] for i in range(1, len(x)))
    if model == "su":
        return sc(2, cross(x, y))
    return sc(0, x)


def isot(model, x, y, z):
    if model == "prod":
        # so(m+1) symmetric pair: top-left action of [mx,my]_h.
        v = sub(sc(dot(x[:-1], z[:-1]), y[:-1]), sc(dot(y[:-1], z[:-1]), x[:-1]))
        return v + (0,)
    return sc(0, x)


def lc(model, x, y):
    b = lambda s, t: bracket(model, s, t)
    return tuple(Q(dot(b(x, y), z) - dot(b(y, z), x) + dot(b(z, x), y), 2) for z in basis(len(x)))


def difference(x, y, e):
    d1 = sc(dot(e, x), y)
    d2 = sc(dot(e, y), x)
    d3 = sc(dot(x, y), e)
    return sub(add(d1, d2), d3)


def conn(m, x, y, e):
    return add(lc(m, x, y), difference(x, y, e))


def cur(m, x, y, z, e):
    def w(a, b):
        return conn(m, a, b, e)
    comm = sub(w(x, w(y, z)), w(y, w(x, z)))
    br = w(bracket(m, x, y), z)
    return sub(sub(comm, br), isot(m, x, y, z))


def planes(n):
    b = basis(n)
    for i, j in permutations(range(n), 2):
        yield b[i], b[j]
        k = next((u for u in range(n) if u not in (i, j)), None)
        if k is not None:
            x = add(sc(Q(3, 5), b[i]), sc(Q(4, 5), b[k]))
            perp = sub(sc(Q(3, 5), b[k]), sc(Q(4, 5), b[i]))
            y = add(sc(Q(5, 13), b[j]), sc(Q(12, 13), perp))
            yield x, y


def direct(m, x, y, e):
    if m == "hor":
        r = -1
        part = -e[1] * (x[0]*x[1] + y[0]*y[1])
    elif m == "prod":
        r = 1 - x[-1]**2 - y[-1]**2
        part = 0
    else:
        r = int(m == "su")
        part = 0
    return r - dot(e, e) + dot(e, x)**2 + dot(e, y)**2 - part


def geometry():
    count = 0
    for m, e in (("su", (2, 0, 0)), ("hor", (0, Q(2, 7), 0)), ("flat", (1, 2, -3)),
                 ("prod", (0, 0, 2)), ("prod", (0, 0, 0, -3)), ("flat", (2, 3))):
        n = len(e)
        for x, y in planes(n):
            ck("frame", (dot(x, x), dot(x, y), dot(y, y)) == (1, 0, 1))
            w = lambda s, t: conn(m, s, t, e)
            ck("torsion", sub(w(x, y), w(y, x)) == bracket(m, x, y))
            for z in basis(n):
                lhs = dot(w(x, y), z) + dot(y, w(x, z))
                ck("nonmetricity", lhs == 2*dot(e, x)*dot(y, z))
            k = dot(cur(m, x, y, y, e), x)
            ck("sectional-"+m, k == direct(m, x, y, e))
            if m == "prod":
                ck("sphere-times-circle", k == (1 - e[-1]**2)*(1 - x[-1]**2 - y[-1]**2))
            if m == "hor":
                ck("all-plane-bound-witness", k <= -1 + 2*abs(e[1]) < 0)
            count += 1
        for x, y in permutations(basis(n), 2):
            dtheta = -dot(e, bracket(m, x, y))
            for z in basis(n):
                c = cur(m, x, y, z, e)
                for u in basis(n):
                    ct = cur(m, x, y, u, e)
                    ck("distance-curvature", dot(c, u) + dot(ct, z) == 2*dtheta*dot(u, z))
    return count


def drift():
    t, v, w = basis(3)
    a = 2
    e = sc(a, t)
    # SU(2): along exp(t e0), the normalizer has left-trivial derivative -C.
    # A fundamental field of left translations instead has derivative -2C.
    c = lambda z: cross(t, z)
    vframe = sc(-1, c(v))
    dframe = add(vframe, conn("su", t, v, e))
    ck("normalized-transport", dframe == sc(a, v))
    ck("thermostat-parameter", conn("su", t, t, e) == sc(a, t))
    acc = sc(0, t)
    hs = [0, 0]
    for z in (v, w):
        jleft = sc(-2, c(z))
        xp = add(c(z), jleft)
        xpp = c(c(z))
        r = cur("su", z, t, t, e)
        chk = add(xpp, sc(a, xp))
        ck("normal-jacobi", chk == sc(-1, r))
        ck("drift-not-selfadjoint", r == add(z, sc(a, c(z))))
        hs[0] += dot(r, z)
        hs[1] += dot(xp, xp)
        acc = add(acc, r)
    ck("weighted-trace", hs == [2, 2] and acc != sc(0, t))
    h = (0, Q(2, 7), 0)
    rr = cur("hor", t, v, v, h)
    perp = sub(rr, sc(dot(rr, v), v))
    ck("longitudinal-only", dot(rr, v) == h[1] and dot(perp, v) == 0)


def matmul(x, y):
    return tuple(tuple(dot(r, c) for c in zip(*y)) for r in x)


def mplus(x, y, sign=1):
    return tuple(add(r, sc(sign, s)) for r, s in zip(x, y))


def pairing(x, y):
    return sum(dot(r, s) for r, s in zip(x, y))


def hs_orbit():
    # Independently parametrize a rectangular map by left and right rotations.
    m = ((2, 0, 1), (0, -1, 3))
    u = ((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5)))
    b = ((Q(5, 13), 0, Q(-12, 13)), (0, 1, 0), (Q(12, 13), 0, Q(5, 13)))
    h = matmul(matmul(u, m), list(zip(*b)))
    ck("conjugated-HS", pairing(h, h) == pairing(m, m) == 15)
    l = ((0, -2), (2, 0))
    a = ((0, 0, -3), (0, 0, 0), (3, 0, 0))
    mm = mplus(matmul(l, m), matmul(m, a), -1)
    mpp = mplus(matmul(l, mm), matmul(mm, a), -1)
    ck("mixed-velocity", mm == ((-3, 2, 0), (-5, 0, 2)))
    ck("HS-first", pairing(m, mm) == 0 and pairing(mm, mm) > 0)
    ck("HS-second", pairing(m, mpp) == -pairing(mm, mm))
    # Nonstationary jet checks the algebra even when scalar-drift terms do not sum to zero.
    x, xp, xpp, a0 = (2, -1), (1, 3), (-2, 5), 7
    rx = sc(-1, add(xpp, sc(a0, xp)))
    h1 = 2*dot(x, xp)
    h2 = 2*(dot(xp, xp) + dot(x, xpp))
    ck("drifted-HS", h2 + a0*h1 == 2*(dot(xp, xp) - dot(x, rx)))


def extra():
    # Full isotropy reflection: H0 trivial, H removes the second covector.
    ref = lambda x: (x[0], -x[1])
    ck("full-isotropy", [x for x in basis(2) if ref(x) == x] == [(1, 0)])
    # Circle: flat connection with constant Lee vector, at both antipodal zeros and nonzeros.
    e = (1, 0)
    zeros = (e, sc(-1, e))
    for w in (e, sc(-1, e), (Q(3, 5), Q(4, 5)), (0, 1)):
        f = lambda z: sub(sc(dot(e, z), z), e)
        ck("even-field", f(sc(-1, w)) == f(w) and dot(f(w), w) == 0)
        ck("zero-direction", (f(w) == (0, 0)) == (w in zeros))
    # Symmetric part has a kernel; the nonsymmetric map need not on algebra alone.
    r = ((-1, 3), (-3, 0))
    z = (0, 1)
    rz = tuple(dot(row, z) for row in r)
    ck("only-quadratic", dot(z, rz) == 0 and rz != (0, 0))


def suite():
    n = geometry()
    drift()
    hs_orbit()
    extra()
    return n


# Each ordered pair replaces a complete mathematical source fragment in a temporary file.
CHANGES = (
    ("y[0]*x[i] - x[0]*y[i]", "x[0]*y[i] - y[0]*x[i]"),
    ("sc(2, cross(x, y))", "sc(1, cross(x, y))"),
    ("v = sub(sc(dot(x[:-1]", "v = add(sc(dot(x[:-1]"),
    ("dot(b(x, y), z) - dot(b(y, z), x)", "dot(b(x, y), z) + dot(b(y, z), x)"),
    ("+ dot(b(z, x), y), 2)", "- dot(b(z, x), y), 2)"),
    ("+ dot(b(z, x), y), 2)", "+ dot(b(z, x), y), 3)"),
    ("d1 = sc(dot(e, x), y)", "d1 = sc(-dot(e, x), y)"),
    ("d2 = sc(dot(e, y), x)", "d2 = sc(-dot(e, y), x)"),
    ("sub(add(d1, d2), d3)", "add(add(d1, d2), d3)"),
    ("comm = sub(w(x, w(y, z)), w(y, w(x, z)))", "comm = sub(w(y, w(x, z)), w(x, w(y, z)))"),
    ("sub(sub(comm, br), isot", "sub(add(comm, br), isot"),
    ("sub(sub(comm, br), isot", "add(sub(comm, br), isot"),
    ("r = 1 - x[-1]**2 - y[-1]**2", "r = 1 - x[-1]**2 + y[-1]**2"),
    ("part = -e[1]", "part = e[1]"),
    ("r - dot(e, e) + dot(e, x)**2", "r - dot(e, e) - dot(e, x)**2"),
    ("+ dot(e, y)**2 - part", "+ dot(e, y)**2 + part"),
    ("dtheta = -dot(e, bracket", "dtheta = dot(e, bracket"),
    ("vframe = sc(-1, c(v))", "vframe = sc(1, c(v))"),
    ("jleft = sc(-2, c(z))", "jleft = sc(-1, c(z))"),
    ("xp = add(c(z), jleft)", "xp = sub(c(z), jleft)"),
    ("xpp = c(c(z))", "xpp = sc(-1, c(c(z)))"),
    ("chk = add(xpp, sc(a, xp))", "chk = sub(xpp, sc(a, xp))"),
    ("perp = sub(rr, sc(dot(rr, v), v))", "perp = add(rr, sc(dot(rr, v), v))"),
    ("matmul(m, a), -1)", "matmul(m, a), 1)"),
    ("matmul(mm, a), -1)", "matmul(mm, a), 1)"),
    ("h1 = 2*dot(x, xp)", "h1 = -2*dot(x, xp)"),
    ("h2 = 2*(dot(xp, xp) + dot(x, xpp))", "h2 = 2*(dot(xp, xp) - dot(x, xpp))"),
    ("ref = lambda x: (x[0], -x[1])", "ref = lambda x: (x[0], x[1])"),
    ("f = lambda z: sub(sc(dot(e, z), z), e)", "f = lambda z: add(sc(dot(e, z), z), e)"),
    ("w in zeros", "w == e"),
)


def mutate(src):
    prefix, suffix = src.split("# Each ordered pair", 1)
    with tempfile.TemporaryDirectory() as directory:
        dest = Path(directory).joinpath("witness.py")
        for number, (old, new) in enumerate(CHANGES, 1):
            ck("unique-anchor-" + str(number), prefix.count(old) == 1)
            dest.write_bytes((prefix.replace(old, new) + "# Each ordered pair" + suffix).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable] + flags + [str(dest)], capture_output=True)
            ck("physical-mutant-" + str(number), proc.returncode == 9 and proc.stderr == b""
               and proc.stdout.startswith(b"FAIL ") and proc.stdout.count(b"\n") == 1)
            print("KILL %02d %s" % (number, proc.stdout.decode("ascii").strip()[5:]))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    data = Path(__file__).read_bytes()
    source = data.decode("ascii")
    ck("LF", b"\r" not in data and data.endswith(b"\n"))
    ck("width", max(map(len, source.splitlines())) <= 115 and not source.startswith("#!"))
    bad = (ast.Assert, ast.Div)
    ck("exact-source", not any(isinstance(n, bad) or isinstance(n, ast.Constant)
                               and type(n.value).__name__ == "float" for n in ast.walk(ast.parse(source))))
    ck("arguments", sys.argv[1:] in ([], ["--mutations"]))
    count = suite()
    print("PASS geometry: %d rational frames; torsion, metricity, R, dtheta" % count)
    print("PASS normalized transport, tilted planes, SU(2) constant drift, nonsymmetric Jacobi and constant HS")
    print("PASS flat torus, sphere-circle, horospherical Lee, isotropy and parity controls")
    if sys.argv[1:]:
        mutate(source)
        print("PASS %d distinct physical source substitutions" % len(CHANGES))


if __name__ == "__main__":
    main()
