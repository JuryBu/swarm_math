"""Independent exact witnesses for a smooth WE length calculation; run without arguments."""
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
checks = 0


class Mismatch(Exception):
    pass


def eq(a, b, name):
    global checks
    checks += 1
    if a != b:
        raise Mismatch(name)


def mat(n, fn):
    return tuple(tuple(fn(i, j) for j in range(n)) for i in range(n))


def ident(n):
    return mat(n, lambda i, j: F(i == j))


def trans(a):
    return tuple(zip(*a))


def times(a, b):
    return mat(len(a), lambda i, j: sum(x * y for x, y in zip(a[i], trans(b)[j])))


def add(a, b, factor=1):
    return mat(len(a), lambda i, j: a[i][j] + factor * b[i][j])


def scale(a, k):
    return mat(len(a), lambda i, j: k * a[i][j])


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def det(a):
    if not a:
        return F(1)
    v = 0
    for j, t in enumerate(a[0]):
        v += (-1) ** j * t * det(tuple(row[:j] + row[j + 1:] for row in a[1:]))
    return v


def basis(n, p, q):
    return mat(n, lambda i, j: F((i, j) == (p, q)))


def sh(n, i, j, v):
    return add(ident(n), basis(n, i, j), v)


def collect(n, seq):
    m = ident(n)
    for a in seq:
        m = times(m, a)
    return m


def diag(xs):
    return mat(len(xs), lambda i, j: xs[i] if i == j else F(0))


def inv2(a):
    inv = ((a[1][1], -a[0][1]), (-a[1][0], a[0][0]))
    return scale(inv, F(1, det(a)))


def prodpoly(p, q):
    h = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            h[i + j] += x * y
    return h


def integ(p):
    return sum(v * F(1, i + 1) for i, v in enumerate(p))


def bump():
    # Polynomial core on [0,1]. Affine rescaling to length one quarter followed
    # by convolution with a nonnegative unit-mass smooth kernel of radius 1/32.
    base = [0, 0, 30, -60, 30]
    s = integ(base)
    eq(s, 1, "unit bump")
    m2 = integ(prodpoly(base, base))
    eq(m2, F(10, 7), "square integral")
    jac = F(1, 4)
    h = F(1, jac)
    moment = jac * h ** 2 * m2  # M01
    eq(moment, F(40, 7), "bump rescale")
    mx = 30 * h * F(1, 16)  # M02
    eq(mx, F(15, 2), "bump maximum")
    c = F(1, 2)
    for n in (3, 7, 17, 64):
        delta = F(1, n)
        width = delta * F(1, n)  # M03
        eq(n * width, delta, "strip period")
        # Carry symbols M0=1, M2=moment in the moment equations. Convolution
        # preserves M0, and Jensen bounds its new M2 by the unsmoothed value.
        for m in (m2, moment, F(2)):
            bad1 = delta - 1  # M04
            eq(1 - delta + bad1, 0, "primitive periodicity")
            var = c ** 2 * (n * m - 1)  # M05
            good2 = (1 - delta) * c ** 2
            bad2 = c ** 2 * delta * (1 - 2 * n + n * n * m)
            eq(good2 + bad2, var, "gradient moment")
            shrunk = 2 * delta * c ** 2 * m  # M06
            eq(shrunk, 2 * width * n * delta ** 2 * (n * c) ** 2 * m, "middle leg")
        dist = 2 * c * delta  # M07
        eq(dist ** 2, 4 * c ** 2 * F(1, n * n), "transport upper coefficient")
        # In the bad cell take eta(z)=30*z^2*(1-z)^2 as a polynomial local model.
        # Differentiate the entire composed primitive by coefficients, including both scales.
        def ev(poly, arg):
            return sum(x * arg ** k for k, x in enumerate(poly))
        zoom = F(n, delta)
        ant = [0] + [x * F(1, j + 1) * zoom ** (j + 1) for j, x in enumerate(base)]
        ant[1] -= n
        full = [-F(c, n) * x for x in ant]  # M28
        raw_deriv = [j * full[j] for j in range(1, len(full))]
        for z in (F(1, 5), F(1, 2), F(4, 7)):
            eq(ev(raw_deriv, F(z, zoom)), c * (1 - F(ev(base, z), delta)), "composed primitive")
    last = None
    for e in range(2, 64):
        n = 2 ** e
        tracebound = 2 + (c * mx * n) ** 2  # M08
        eq(tracebound - 2, F(225, 16) * n * n, "relative trace cap")
        eq(tracebound <= 2 ** (4 + 2 * e), True, "dyadic enclosure")
        cap = (4 + 2 * e) ** 2 * F(1, n)
        if last is not None:
            eq(cap <= last * F(25, 32), True, "dyadic geometric decay")
        last = cap


def torus():
    for p, c in itertools.product((F(-5, 3), F(0), F(2), F(11, 9)), (F(-2, 7), F(1, 2))):
        s = sh(2, 0, 1, p)
        g = times(trans(s), s)
        eq(det(g), 1, "torus density")
        k = sh(2, 0, 1, c)
        rel = times(inv2(times(trans(k), k)), g)
        eq(det(rel), 1, "reciprocal spectrum")
        reftrace = 2 + (p - c) ** 2  # M09
        eq(trace(rel), reftrace, "relative logarithm")
        # Exact central derivative of the quadratic Gram curve.
        def gram(q):
            ss = sh(2, 0, 1, q)
            return times(trans(ss), ss)
        e = F(2, 5)
        dg = scale(add(gram(p + e), gram(p - e), -1), F(1, 2 * e))  # M10
        u = times(inv2(g), dg)
        eq(trace(u), 0, "shear trace")
        eq(trace(times(u, u)), 2, "shear squared speed")
        for t in (F(1, 4), F(3, 7)):
            dv = scale(basis(2, 0, 1), -p)
            gt = gram(t * p)
            change = ((0, p), (p, 2 * t * p ** 2))  # M11
            lie = add(times(trans(dv), gt), times(gt, dv))
            eq(add(change, lie), scale(gt, 0), "pure transport cancellation")
    for c, count in ((F(0), 4), (F(1, 2), 2)):
        # |k|<=1 and |j|<=2 for these unit lengths.
        forbox = itertools.product(range(-2, 3), range(-1, 2))
        eq(sum((j + c * k) ** 2 + k ** 2 == 1 for j, k in forbox), count, "systolic multiplicity")


def volume():
    for d in range(1, 8):
        I = ident(d)
        for f, lam, r in ((F(2, 3), F(7, 4), F(3, 5)), (F(-3, 5), F(2, 7), F(5, 3))):
            coeff = F(d, 4) * lam  # M12
            s = F(2, d) * f  # M13
            e = scale(I, s)
            eq(trace(e) * F(1, 2), f, "density variation")
            eq(coeff * trace(times(e, e)), lam * f * f, "lifted vertical energy")
            v = F(-8, 11)
            radial = F(4, d) * v * F(1, r)  # M14
            weight = r ** 2  # M15
            ee = trace(times(scale(I, radial), scale(I, radial))) * weight
            eq(ee, F(16, d) * v ** 2, "radial cost")
            # The determinant polynomial derivative at zero is tr(A) for I+tA.
            xs = [F(2 * i - 3, 5) for i in range(d)]
            p = [1]
            for x in xs:
                p = prodpoly(p, [1, x])
            qprime = r * p[1] * F(1, 4)  # M16
            eq(4 * qprime, r * trace(diag(xs)), "quarter density derivative")
            sq = sum(a ** 2 for a in xs)
            defect = d * sq - sum(xs) ** 2  # M17
            eq(defect, sum((a - b) ** 2 for a, b in itertools.combinations(xs, 2)), "trace inequality")
            z = add(diag(xs), I, -F(sum(xs), d))
            eq(trace(z), 0, "source trace-free")
            eq(trace(times(add(e, z), add(e, z))), d * s * s + trace(times(z, z)), "orthogonal split")
            eq(det(scale(I, r ** 4)), (r ** (2 * d)) ** 2, "density exponent")
            # Independent logarithm calculation in a fixed generalized eigenframe.
            g = diag([F(i + 2, i + 1) for i in range(d)])
            a = sh(d, 0, d - 1, f) if d > 1 else I
            def congr(x):
                return times(trans(a), times(x, a))
            rates = diag(xs)
            h0, dh = congr(g), congr(times(g, rates))
            aux = sh(d, 0, d - 1, -f) if d > 1 else I
            hg = times(aux, times(rates, a))
            eq(times(h0, hg), dh, "spectral log speed similarity")
            eq(trace(times(hg, hg)), sq, "spectral log speed invariant")


def chart():
    for n, i, j in ((2, 0, 1), (3, 1, 2), (4, 3, 0)):
        for ff, fp, t in itertools.product((F(1, 23), F(-1, 29)), (F(1), F(-19)), (F(1, 2), F(1))):
            a, grad = F(5, 4), [F(k + 1, 3) for k in range(n)]
            w = [t * (ff * grad[k] + (a * fp if k == j else 0)) for k in range(n)]  # M18
            D = mat(n, lambda k, l: F(k == l) + (w[l] if k == i else 0))
            J = 1 + t * ff * grad[i]  # M19
            eq(det(D), J, "chart jacobian")
            inv = mat(n, lambda k, l: F(k == l) - (F(w[l], J) if k == i else 0))  # M20
            eq(times(D, inv), ident(n), "inverse rank one")
            v = -F(a * ff, J)  # M21
            eq([D[k][i] * v for k in range(n)], [-a * ff if k == i else 0 for k in range(n)], "inverse flow")
            vv = F(3, 5)
            def mapdir(eps, k):
                # Derivative of a(x+eps e_k)*F(x^j+eps 1_{j=k}) by polarization.
                return (a + eps * grad[k]) * (ff + (eps * fp if k == j else 0))
            for k in range(n):
                spec = t * (mapdir(vv, k) - mapdir(-vv, k)) * F(1, 2 * vv)
                eq(spec, w[k], "chain product and period")
            if fp == 1:
                tgt = sh(n, i, j, t * a)
                pred = mat(n, lambda k, l: (t * ff * grad[l] if k == i else F(0)))
                eq(add(D, tgt, -1), pred, "good strip small derivative error")


def decomp():
    for n in (2, 3, 4):
        for u, z in ((F(1), F(0)), (F(1), F(2, 7)), (F(3, 5), F(1)), (F(13, 8), F(1))):
            for i in range(n - 1):
                j = n - 1
                factors = [sh(n, i, j, u - 1), sh(n, j, i, z)]
                factors += [sh(n, i, j, F(1, u) - 1), sh(n, j, i, -z * u)]  # M22
                ds = [F(1)] * n
                ds[i], ds[j] = u, F(1, u)
                eq(collect(n, factors), diag(ds), "cutoff diagonal")
        # Build a rational special-linear nonsymmetric input near identity by known factors.
        seq = [sh(n, i, j, F(2*i + j + 1, 64)) for i, j in itertools.permutations(range(n), 2)]
        B = collect(n, seq)
        U = B
        undo = []
        moves = [(j, range(j + 1, n)) for j in range(n - 1)]
        moves += [(j, range(j)) for j in reversed(range(1, n))]
        for j, rows in moves:
            for i in rows:
                if U[i][j] == 0:
                    continue
                mag = F(U[i][j], U[j][j])  # M23
                U = times(sh(n, i, j, -mag), U)
                undo.append(sh(n, i, j, mag))
        eq(U, diag([U[i][i] for i in range(n)]), "pivot clearing")
        eq(det(U), 1, "unimodular residual")
        eq(min(U[i][i] for i in range(n)) > 0, True, "positive pivots")
        eq(collect(n, undo + [U]), B, "inverse elimination order")
        g = diag([F(i + 1) for i in range(n)])
        target = times(trans(B), times(g, B))
        for f in seq:
            g = times(trans(f), times(g, f))  # M24
        eq(g, target, "successive fiber endpoint")


def more():
    # A rational squared-speed profile illustrates Jacobian and time-speed factors.
    coef = [0, 6, -6]
    moment = integ(prodpoly(coef, coef))
    eq(integ(coef), 1, "clock normalization")
    for stages in (2, 4, 7):
        action = F(1, stages) * stages ** 2 * moment  # M25
        eq(action, stages * F(6, 5), "clock compression")
    for d in (1, 3, 7):
        cutoff = F(4, d)  # M26
        eq(F(d, 16) * cutoff, F(1, 4), "good set")
        for r in (F(1, 2), F(3, 4), F(2)):
            eq((r - 1) * (r + 1), r ** 2 - 1, "label mass estimate")
    # Nonconstant-density elliptic optimality: exact periodic integrations by parts
    # use u=x^2(1-x)^2 and w=x^3(1-x)^4, zero flux at both endpoints.
    u = [0, 0, 1, -2, 1]
    w = [0, 0, 0, 1, -4, 6, -4, 1]
    rho = [2, 1, -1]
    def deriv(p):
        return [i * p[i] for i in range(1, len(p))]
    wr = prodpoly(rho, w)
    first = integ(prodpoly(deriv(u), wr))
    second = integ(prodpoly(u, deriv(wr)))
    eq(first != 0, True, "nontrivial cross term")
    eq(first + second, 0, "control orthogonality")
    lam = F(7, 3)
    reaction = F(1, lam)  # M27
    eq(first + lam * reaction * second, 0, "reaction weight")


def core():
    bump()
    torus()
    volume()
    chart()
    decomp()
    more()
    return checks


# Marker-addressed edits, each to one executable mathematical formula.
swaps = [
    ("h ** 2", "h ** 3"), ("1, 16", "1, 15"), ("1, n", "1, n + 1"), ("delta - 1", "delta + 1"),
    ("n * m - 1", "n * m + 1"), ("2 * delta", "3 * delta"), ("2 * c", "3 * c"), ("2 +", "3 +"),
    ("p - c", "p + c"), ("2 * e", "3 * e"), ("2 * t", "3 * t"), ("d, 4", "d, 8"),
    ("2, d", "1, d"), ("4, d", "2, d"), ("r ** 2", "r ** 3"), ("1, 4", "1, 2"),
    ("d * sq", "(d + 1) * sq"), ("a * fp", "a + fp"), ("1 + t", "1 - t"), (" - (F", " + (F"),
    ("-F(a", "F(a"), ("-z * u", "-z"), ("U[j][j]", "U[j][j] + 1"),
    ("trans(f), times(g, f)", "f, times(g, trans(f))"),
    ("stages ** 2", "stages"), ("4, d", "2, d"), ("1, lam", "2, lam"), ("F(c, n)", "F(c, n + 1)"),
]


def trials():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    cases = 0
    with tempfile.TemporaryDirectory() as tmp:
        for k, (old, new) in enumerate(swaps, 1):
            marker = "# M" + str(k).zfill(2)
            hits = [i for i, line in enumerate(lines) if line.rstrip().endswith(marker)]
            eq(len(hits), 1, "one physical target")
            i = hits[0]
            eq(lines[i].count(old), 1, "mutation seed matched once")
            mutated = lines[:]
            mutated[i] = mutated[i].replace(old, new)
            out = Path(tmp).joinpath("mut_" + str(k) + ".py")
            out.write_bytes("".join(mutated).encode("ascii"))
            for opt in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opt + [str(out), "core"]
                p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                eq(p.returncode, 17, "controlled semantic rejection at " + marker)
                eq(p.stderr, b"", "empty rejection stderr")
                eq(p.stdout.startswith(b"REJECT: "), True, "named semantic discrepancy")
                cases += 1
    return cases


def main():
    count = core()
    if sys.argv[1:] == ["core"]:
        print("Exact relations:", count)
    elif not sys.argv[1:]:
        pairs = trials()
        print("Exact relations:", count)
        print("Physical mathematical mutants:", len(swaps))
        print("Fresh semantic rejections:", pairs)
    else:
        return 2
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Mismatch as exc:
        print("REJECT:", exc)
        sys.exit(17)
