"""Independent exact referee calculations. No installed packages or network."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import comb, factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys


def ck(truth, tag):
    if not truth:
        raise ValueError(tag)


def vp(n, p):
    n = abs(n)
    ck(n != 0, "zero valuation")
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def val(a, p):
    return vp(a.numerator, p) - vp(a.denominator, p)


def ilog(n, p):
    a = 0
    while n >= p:
        n //= p
        a += 1
    return a


def arithmetic():
    for p in (2, 3, 5):
        zeros = []
        for n in range(1, 513):
            m = n
            s = 0
            while m:
                s += m % p
                m //= p
            single = n - p * vp(n, p)
            fac = n - p * vp(factorial(n), p)
            ck(fac * (p - 1) == p * s - n, "Legendre")
            ck(single >= n - p * ilog(n, p) >= 0, "log bound")
            if single == 0:
                zeros.append(n)
        ck(zeros == ([2, 4] if p == 2 else [p]), "units")
        ck(p * p - p * vp(factorial(p * p), p) == -p, "PD obstruction")


def modgcd(a, b, p):
    def trim(q):
        q = [z % p for z in q]
        while q and q[-1] == 0:
            q.pop()
        return q
    a, b = trim(a), trim(b)
    while b:
        while len(a) >= len(b):
            u = a[-1] * pow(b[-1], -1, p)
            start = len(a) - len(b)
            for j, z in enumerate(b):
                a[start + j] -= u * z
            a = trim(a)
        a, b = b, a
    return len(a) - 1


def prod(a, b, n):
    return [sum(a[i] * b[k - i] for i in range(k + 1) if i < len(a) and k - i < len(b))
            for k in range(n + 1)]


def weights(n):
    # Integral of the Lagrange cardinal polynomials on [0,1].
    nodes = [F(i, n) for i in range(n + 1)]
    out = []
    for i, x in enumerate(nodes):
        poly = [1]
        den = 1
        for j, y in enumerate(nodes):
            if i != j:
                poly = prod(poly, [-y, 1], len(poly))
                den *= x - y
        out.append(sum(F(v, k + 1) for k, v in enumerate(poly)) * F(1, den))
    return list(zip(nodes, out))


def density(x, d, order):
    # z=2y+1, z^2=D(x). Compute z(x)/z(x+s) in two independent ways.
    d0 = 1 + 4 * (x ** d + 2 * x)
    q = [0] + [F((comb(d, j) * x ** (d - j) if j <= d else 0) + 2 * (j == 1), d0)
               for j in range(1, order + 1)]
    h = [0] * (order + 1)
    power = [1]
    for k in range(order + 1):
        for j, z in enumerate(power):
            h[j] += (-1) ** k * comb(2 * k, k) * z
        power = prod(power, q, order)
    D = [1] + [4 * z for z in q[1:]]
    ck(prod(D, prod(h, h, order), order) == [1] + [0] * order, "square-root identity")
    rec = [F(1)]
    for n in range(1, order + 1):
        rec.append(-sum(D[i] * (2 * n - i) * rec[n - i] for i in range(1, n + 1)) * F(1, 2 * n))
    ck(h == rec, "Hasse vs ODE")
    return d0, rec


def gauge(x, a, degree, n):
    # Primitive g_i = h*x^k (regular on the chart).
    h, k = degree
    return h * comb(k, n) * x ** (k - n) * a ** n if n <= k else 0


def cech():
    # Indexed affine cover: finite chart, infinity chart, D(z), D(z*x) in the finite chart.
    # First two local maps identity, others translate x by s or 3s via formal etaleness.
    shifts = (0, 0, 1, 3)
    gauges = ((1, 2), (0, 0), (1, 1), (-1, 2))
    N = 9
    quadrature = weights(N)
    triples = 0
    for d in (3, 5):
        eq = [1, 8] + [0] * (d - 2) + [4]
        for p in (2, 3, 5):
            if p != 2:
                ck(modgcd(eq, [j * eq[j] for j in range(1, d + 1)], p) == 0, "smooth branch")
            for x in (1, 2, 3, 7):
                d0, h = density(x, d, N)
                for n in range(1, N + 1):
                    c = {}
                    for i, j in combinations(range(4), 2):
                        a, b = shifts[i], shifts[j]
                        moment = sum(w * (a + (b - a) * t) ** (n - 1) for t, w in quadrature)
                        reg = (b - a) * moment * h[n - 1]
                        gi, gj = gauges[i], gauges[j]
                        boundary = gauge(x, a, gj, n) - gauge(x, a, gi, n)
                        exact = gauge(x, b, gj, n) - gauge(x, a, gj, n)
                        c[i, j] = (reg, boundary + exact)
                        ck(reg * n == h[n - 1] * (b ** n - a ** n), "endpoint primitive")
                        if d0 % p and reg:
                            ck(n + p * val(reg, p) >= 0, "integral evaluation")
                    for i, j, k in combinations(range(4), 3):
                        for l in (0, 1):
                            ck(c[i, j][l] + c[j, k][l] == c[i, k][l], "Cech triple")
                        triples += 1
    print("Cech: 2 genera, 3 primes, 4 charts, 9 jets; triple coefficient tests", triples)


I = (1, 0, 0, 1)


def mm(a, b):
    return tuple(a[2 * i] * b[j] + a[2 * i + 1] * b[2 + j] for i in (0, 1) for j in (0, 1))


def connection(family, c):
    if family == "L":
        # Lambda=c+s. D*A is numerator matrix, columns are derivatives of the moving basis.
        den = [2 * c * (c - 1), 4 * c - 2, 2]
        top = [(-c, -c, 1, c), (-1, -1, 0, 1)]
    elif family == "O":
        # y^2+xy=x^3+1+s. X=x+1/12, Y=y+x/2; conjugate to the integral basis.
        A, h = F(-1, 48), F(1, 12)
        den = [4 * A ** 3 + 27 * c ** 2, 54 * c, 27]
        S, inv = (1, -h, 0, 1), (1, h, 0, 1)
        fixed = (F(-9, 2) * c, -A * A, -3 * A, F(9, 2) * c)
        slope = (F(-9, 2), 0, 0, F(9, 2))
        top = [mm(inv, mm(t, S)) for t in (fixed, slope)]
    else:
        # a=1+s; after y-translation the cubic is Y^2=x^3+a*x+c.
        den = [4 + 27 * c * c, 12, 12, 4]
        top = [(-1, F(3, 2) * c, F(9, 2) * c, 1), (-2, F(3, 2) * c, 0, 2), (-1, 0, 0, 1)]
    return den, top


def matrix_jets(family, c, N):
    den, top = connection(family, c)
    z = [I]
    for n in range(N):
        t = [0] * 4
        for j in range(min(len(top), n + 1)):
            right = mm(z[n - j], top[j])
            for l in range(4):
                t[l] += right[l]
        for j in range(1, min(len(den), n + 1)):
            for l in range(4):
                t[l] -= den[j] * (n - j + 1) * z[n - j + 1][l]
        z.append(tuple(F(v, den[0] * (n + 1)) for v in t))
    return z


def pf(z, c):
    # Independent scalar period equation (four times to clear its denominators).
    for l in (0, 2):
        y = [row[l] for row in z]
        for n in range(len(y) - 2):
            t0 = 4 * c * (1 - c) * (n + 2) * (n + 1) * y[n + 2]
            t1 = 4 * (1 - 2 * c) * (n + 1) ** 2 * y[n + 1]
            t2 = (2 * n + 1) ** 2 * y[n]
            ck(t0 + t1 == t2, "Picard-Fuchs")


def weier_check(c):
    # Verify the rational-differential reductions from which matrix_jets derives.
    for a in (1, 2, 4):
        D = 4 * a ** 3 + 27 * c * c
        for m, col in enumerate(((-a * a, F(9, 2) * c), (F(3, 2) * a * c, a * a))):
            u, v = [F(z, D) for z in col]
            h = F((m == 1) - 4 * a * v, 3)
            for x in (0, 1, 2, 4, 5):
                f = x ** 3 + a * x + c
                g = h + 2 * u * x - 2 * v * x ** 2
                gp = 2 * u - 4 * v * x
                ck(2 * (u + v * x) * f + 2 * gp * f - g * (3 * x * x + a) == -x ** (m + 1),
                   "reduction mod exact")


def residual(z, p, sign, places):
    # Return four residue vectors in the power basis with pi^p=sign*p.
    result = []
    for l in range(4):
        a = [F(0)] * p
        for n, m in enumerate(z):
            a[n % p] += (sign * p) ** (n // p) * m[l]
        r = []
        for j, u in enumerate(a):
            mod = p ** ((places + p - 1 - j) // p)
            ck(u.denominator % p != 0, "residue integral")
            r.append((u.numerator * pow(u.denominator, -1, mod)) % mod)
        result.append(r)
    return result


def tests_family(p, family, c):
    N = 96
    z = matrix_jets(family, c, N)
    if family == "L":
        ck(c % p not in (0, 1), "good Legendre fibre")
        pf(z, c)
    elif family == "O":
        ck(z[1] == (F(-72, 433), F(12, 433), F(1, 433), F(72, 433)), "ordinary binary tangent")
    else:
        weier_check(c)
        den, _ = connection(family, c)
        for s in (0, 1, 3):
            a = 1 + s
            h = 4 * a ** 3 + 27 * c * c
            u = [-a * a, F(3, 2) * a * c, F(9, 2) * c, a * a]
            diag = sum(v * s ** j for j, v in enumerate(den))
            for k in range(4):
                v = sum(row[k] * s ** j for j, row in enumerate(connection(family, c)[1]))
                ck(v * h == u[k] * diag, "independent Weierstrass system")
        for n in range(1, 4):
            ck(z[1][n] == F(connection(family, c)[1][0][n], den[0]), "initial tangent")
    for n in range(N + 1):
        ck(sum(z[j][0] * z[n - j][3] - z[j][1] * z[n - j][2] for j in range(n + 1)) == (n == 0),
           "unit determinant")
    valuations = [(n + p * val(v, p), n) for n, m in enumerate(z) if n for v in m if v]
    ck(all(a >= n - p * ilog(n, p) for a, n in valuations), "log denominator bound")
    precise = residual(z, p, 1, 80)
    print("mod pi^80 sha256", sha256(repr(precise).encode("ascii")).hexdigest())
    residues = residual(z, p, 1, 6)
    ck(residues == residual(z[:85], p, 1, 6), "truncation stability")
    if p == 2:
        # pi=1+i, pi^2=2*pi-2. Horner on pairs; pi^6 is associated to 8.
        cyc = []
        for k in range(4):
            a, b = F(0), F(0)
            for m in reversed(z):
                a, b = m[k] - 2 * b, a + 2 * b
            ck(a.denominator % 2 and b.denominator % 2, "Gaussian integral")
            cyc.append(tuple((t.numerator * pow(t.denominator, -1, 8)) % 8 for t in (a, b)))
        print("Gaussian pi=1+i", family, "mod pi^6", cyc)
    other = residual(z, p, -1, 6)
    low = sorted(set(n for a, n in valuations if not a))
    print("GM", p, family, str(c), "N", N, "positive-degree unit terms", low, "mod pi^6", residues,
          "negative Eisenstein sign", other)


def run():
    arithmetic()
    cech()
    for p in (3, 5):
        tests_family(p, "L", 2)
        tests_family(p, "W", F(1))
    tests_family(2, "W", F(5, 4))
    tests_family(2, "O", F(865, 864))
    print("PASS")


# The edited subject is the program prefix only. Oracles below are not rewritten.
CHANGES = [
    ("n - p * vp(n, p)", "n - (p + 1) * vp(n, p)"),
    ("n - p * vp(factorial(n), p)", "n - vp(factorial(n), p)"),
    ("s += m % p", "s += m % p + 1"),
    ("zeros.append(n)", "zeros.append(p*n)"),
    ("return len(a) - 1", "return len(a)"),
    ("den *= x - y", "den *= y + x + 1"),
    ("F(v, k + 1) for k, v in enumerate(poly)", "F(v, k + 2) for k, v in enumerate(poly)"),
    ("comb(2 * k, k) * z", "comb(2 * k + 1, k) * z"),
    ("(-1) ** k * comb", "1 ** k * comb"),
    ("4 * z for z in q[1:]", "3 * z for z in q[1:]"),
    ("2 * n - i) * rec", "2 * n + i) * rec"),
    ("F(1, 2 * n))", "F(1, n))"),
    ("a + (b - a) * t", "a + b * t"),
    ("(b - a) * moment", "(b + a) * moment"),
    ("- gauge(x, a, gi, n)", "+ gauge(x, a, gi, n)"),
    ("- gauge(x, a, gj, n)", "+ gauge(x, a, gj, n)"),
    ("2 * c * (c - 1)", "2 * c * (c + 1)"),
    ("4 * c - 2, 2]", "4 * c + 2, 2]"),
    ("(-c, -c, 1, c)", "(-c, c, 1, c)"),
    ("(-1, -1, 0, 1)", "(-1, -1, 1, 1)"),
    ("4 + 27 * c * c", "4 + 25 * c * c"),
    ("12, 12, 4]", "11, 12, 4]"),
    ("(-2, F(3, 2) * c, 0, 2)", "(-2, F(3, 2) * c, 1, 2)"),
    ("right = mm(z[n - j], top[j])", "right = mm(top[j], z[n - j])"),
    ("den[j] * (n - j + 1)", "den[j] * (n - j + 2)"),
    ("den[0] * (n + 1)", "den[0] * (n + 2)"),
    ("(2 * n + 1) ** 2 * y[n]", "(2 * n + 3) ** 2 * y[n]"),
    ("F((m == 1) - 4 * a * v, 3)", "F((m == 1) + 4 * a * v, 3)"),
    ("h + 2 * u * x - 2 * v * x ** 2", "h - 2 * u * x - 2 * v * x ** 2"),
    ("2 * u - 4 * v * x", "2 * u + 4 * v * x"),
]


def mutations():
    source = Path(__file__).read_text(encoding="ascii")
    start = source.index("# The edited subject")
    prefix, rest = source[:start], source[start:]
    with TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(CHANGES):
            ck(prefix.count(old) == 1, "unanchored edit " + str(i))
            target = Path(tmp, "mutant_%02d.py" % i)
            target.write_bytes((prefix.replace(old, new) + rest).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(target)]
            q = subprocess.run(cmd, capture_output=True, timeout=40)
            ck(q.returncode != 0 and b"ValueError:" in q.stderr, "survived or nonspecific failure " + str(i))
    print("Physical mathematical mutants killed:", len(CHANGES), "of", len(CHANGES))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    run()
    if sys.argv[1:] == ["--mutations"]:
        mutations()
