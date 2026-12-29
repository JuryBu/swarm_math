"""Offline exact finite checks; compare independently constructed forms, not finite-section eigenvalues."""
import sys
import tempfile
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Mismatch(label)


def q(x, y):
    return F(x, y)


def w(a, n):
    ans = F(1)
    for i in range(1, n + 1):
        ans *= q(a + i, i)
    return ans


def tsq(a, n):
    return 1 + q(a, n + 1)


def operator():
    for a in [F(1, 4), F(1), F(7, 2)]:
        for r in [F(1, 4), F(1), F(4)]:
            for n in range(7):
                z = tsq(a, n)
                ck(z * w(a, n) == w(a, n + 1), "weights")
                for m in range(8):
                    # Unnormalized monomial matrix elements of (r-z)^*(r-z).
                    def coeff(i, j):
                        return r * (i == j) - (i == j + 1)
                    direct = sum(w(a, i) * coeff(i, n) * coeff(i, m) for i in range(9))
                    diag = r * r + z
                    pair = w(a, n) * diag * (m == n)
                    pair -= r * (w(a, n + 1) * (m == n + 1) + w(a, n) * (m == n - 1))
                    ck(direct == pair, "matrix")
                    if m == n + 1:
                        ck(direct ** 2 == r * r * z * w(a, n) * w(a, m), "offdiagonal")
                        ck(w(a, m) == w(a, n) * z, "adjoint")
    r = F(1, 4)
    trial = r * r + w(1, 1)
    upper = (1 + r) ** 2
    bad_cap = upper + (tsq(1, 0) - 1) * r
    ck((trial, upper, bad_cap) == (F(33, 16), F(25, 16), F(29, 16)), "cap")
    ck(trial > bad_cap > upper, "counterexample")


def equations():
    for a in [F(1, 2), F(1), F(5, 2), F(4)]:
        for r in [F(1, 4), F(1), F(7, 3)]:
            for c in [F(-3), F(5, 4), F(2)]:
                b = c + q(1, c)
                d = q(a, r)
                lam = r * r + 1 - r * b
                h = {0: F(3), -1: F(0), -2: F(0)}
                for n in range(10):
                    h[n + 1] = q(((n + 1) * b + d) * h[n] - (n + 1) * h[n - 1], n + 1 + a)
                    z = tsq(a, n)
                    apply = (r * r + z) * h[n] - r * (z * h[n + 1] + h[n - 1])
                    ck(apply == lam * h[n], "recurrence")
                    ell = 1 - q(a, 2)
                    aa = -q(a, 2)
                    bb = q(a, 2 * r)
                    cc = a
                    d1 = n + cc + 1
                    d2 = (n + cc + ell + aa) * b + 2 * bb
                    d3 = n + cc + 2 * ell - 1
                    ck((d1, d2, d3) == (n + 1 + a, (n + 1) * b + d, n + 1), "pollaczek")
                for m in range(11):
                    deriv = m * h[m] - b * (m - 1) * h[m - 1] + (m - 2) * h[m - 2]
                    mult = a * h[m] - (b + d) * h[m - 1] + 2 * h[m - 2]
                    ck(deriv + mult == a * h[0] * (m == 0), "forcing")
                mu = 1 + q(a * (r - c), r * (c * c - 1))
                nu = 2 - a - mu
                for root, exponent in [(c, mu), (q(1, c), nu)]:
                    num = a - (b + d) * root + 2 * root * root
                    ck(num == exponent * root * (2 * root - b), "residue")


def quad(t2, k, y, p):
    return t2 * y * y - k * y * p + p * p


def boundsqrt(x, scale=1 << 40):
    lo = isqrt((x.numerator * scale * scale) // x.denominator)
    return q(lo, scale), q(lo + 1, scale)


def nonnegative(v, D):
    # Sign of v[0] + v[1] sqrt(D), by squaring only after separating signs.
    a, b = v
    if not b or not a:
        return (a or b) >= 0
    if (a > 0) == (b > 0):
        return a > 0
    return a * a >= b * b * D if a > 0 else a * a <= b * b * D


def sharp(D, DD, z, zz, k, kk):
    delta = abs(kk - k)
    # (1 - |delta|/(2 sqrt(D)))^2 = f - g sqrt(D).
    f, g = 1 + q(delta ** 2, 4 * D), q(delta, D)
    ck(4 * D * (f - 1) == delta * delta and D * g == delta, "sharp")
    def entry(A, B):
        return q(A, DD) - f * q(B, D), g * q(B, D)
    def mul(v, w):
        return v[0] * w[0] + v[1] * w[1] * D, v[0] * w[1] + v[1] * w[0]
    xx, pp, xp = entry(zz, z), entry(1, 1), entry(-q(kk, 2), -q(k, 2))
    a, b = mul(xx, pp)
    c, d = mul(xp, xp)
    ck(delta ** 2 < 4 * D and all(nonnegative(x, D) for x in [xx, pp, (a - c, b - d)]), "sharp")


def transfers():
    # Transfer is t^{-1} times a rational matrix. Compare t^2 times the pulled-back form.
    for a in [F(1, 3), F(1), F(7, 2)]:
        for r in [F(1, 4), F(1), F(3, 2), F(4)]:
            for s in [-1, F(-1, 3), F(2, 5), 1]:
                for n in [250, 999, 2345]:
                    z = tsq(a, n)
                    zz = tsq(a, n + 1)
                    e = r * r + 1 + 2 * s * r
                    k = q(e - r * r - z, r)
                    kk = q(e - r * r - zz, r)
                    u = q(1, n + 1)
                    D = z - q(k * k, 4)
                    DD = zz - q(kk * kk, 4)
                    ck(k == 2 * s - q(a * u, r), "trace")
                    ck(kk - k == q(a, r * (n + 1) * (n + 2)), "trace-difference")
                    ck(z - zz == q(a, (n + 1) * (n + 2)), "weight-difference")
                    limit = 1 - s * s
                    slope = a * (1 + q(s, r))
                    decay = q(a * a, 4 * r * r)
                    ck(D == limit + slope * u - decay * u * u, "discriminant")
                    # For real X, t*T has columns (k,z),(-1,0).
                    tmat = ((k, -1), (z, 0))
                    ck(q(tmat[0][0] * tmat[1][1] - tmat[0][1] * tmat[1][0], z) == 1, "det")
                    for y, p in [(1, 0), (0, 1), (3, -2), (2, k + q(1, 99))]:
                        Y = tmat[0][0] * y + tmat[0][1] * p
                        P = tmat[1][0] * y + tmat[1][1] * p
                        Q = quad(z, k, y, p)
                        ck(quad(z, k, Y, P) == z * Q, "invariance")
                        ck(Q == (p - q(k * y, 2)) ** 2 + D * y * y, "square")
                    if abs(s) != 1 or slope <= 0:
                        continue
                    ck(0 < DD <= D and D >= q(slope * u, 2), "edge order")
                    # Rational uniform-in-X certificate: for beta >= |delta|/(2 sqrt(D)),
                    # compare the PSD matrices of H_next and (1-beta)^2 H after clearing roots.
                    sharp(D, DD, z, zz, k, kk)
                    den, _ = boundsqrt(D)
                    beta = q(abs(kk - k), 2 * den)
                    form = (1 - beta) ** 2
                    xx = q(zz, DD) - form * q(z, D)
                    xp = -q(kk, 2 * DD) + form * q(k, 2 * D)
                    pp = q(1, DD) - q(form, D)
                    ck(0 < beta < 1 and xx >= 0 and pp >= 0 and xx * pp >= xp * xp, "edge factor")


@lru_cache(None)
def radical(x):
    # sqrt(x) = coeff * sqrt(key), key square-free.
    scale, key = 1, x.numerator * x.denominator
    p = 2
    while p * p <= key:
        while key % (p * p) == 0:
            key //= p * p
            scale *= p
        p += 1
    return key, q(scale, x.denominator)


def add(d, x, factor):
    if factor:
        key, val = radical(x)
        d[key] += val * factor


def interval(d):
    lo, hi = 0, 0
    for k, f in d.items():
        p, t = (1, 1) if k == 1 else boundsqrt(F(k))
        v, wv = sorted([f * p, f * t])
        lo += v
        hi += wv
    return lo, hi


def direct_gram(a, r, shift, v, wv):
    acc = defaultdict(F)
    for n, val in v.items():
        add(acc, F(1), (r * r + tsq(a, n) - shift) * val * wv.get(n, 0))
        add(acc, tsq(a, n), -r * val * wv.get(n + 1, 0))
        if n:
            add(acc, tsq(a, n - 1), -r * val * wv.get(n - 1, 0))
    return {k: c for k, c in acc.items() if c}


def tent(a, r, N, s):
    v = {n: N - abs(n - 2 * N) for n in range(N + 1, 3 * N)}
    norm = sum(x * x for x in v.values())
    dif = sum((v.get(n + 1, 0) - v.get(n, 0)) ** 2 for n in range(N, 3 * N))
    ck(norm == q(2 * N ** 3 + N, 3) and dif == 2 * N, "tent")
    sg = {n: (-1 if s == 1 and n % 2 else 1) * t for n, t in v.items()}
    E = (1 + s * r) ** 2
    D = direct_gram(a, r, E, sg, sg)
    # Normalize exactly in a radical basis; false in general that the value itself is rational.
    quotient = {k: q(c, norm) for k, c in D.items()}
    lo, hi = interval(quotient)
    if s == 1:
        estimate = q(a, 3 * N + 1) - q(6 * r, 2 * N * N + 1)
        ck(lo >= estimate > 0, "upper bound")
    else:
        H = defaultdict(F)
        for n in range(N, 3 * N):
            j, jj = v.get(n, 0), v.get(n + 1, 0)
            add(H, tsq(a, n), r * (jj - j) ** 2)
            add(H, F(1), (tsq(a, n) - 1 + 2 * r) * j * j)
            add(H, tsq(a, n), -r * j * j)
            add(H, tsq(a, n - 1), -r * j * j)
        ck({k: c for k, c in H.items() if c} == D, "lower identity")
        tlo, thi = boundsqrt(tsq(a, N))
        ck(tlo > 1 and thi < r, "lower range")
        estimate = q(6 * r * thi, 2 * N * N + 1) - q(a * (r - 1), (3 * N + 1) * (r + 1))
        ck(hi <= estimate < 0, "lower bound")
    return sg


def trials():
    for a, r, N in [(F(1, 2), F(1, 3), 28), (F(2), F(1), 33), (F(3, 2), F(3), 110)]:
        tent(a, r, N, 1)
    for a, r, N in [(F(9, 2), F(3, 2), 74), (F(4), F(2), 35)]:
        tent(a, r, N, -1)
    # t_3=19 and t_4=17 for alpha=1440. Both NON-degenerate N=2 tents have rational quotients.
    for s, expected in [(1, 2085), (-1, 549)]:
        v = {3: 1, 4: -2 * s, 5: 1}
        gram = direct_gram(F(1440), F(32), 0, v, v)
        ck(gram == {1: 6 * expected}, "rational tents")
    a, r = F(4), F(2)
    for s in [1, -1]:
        fam = [tent(a, r, n, s) for n in [36, 110, 332]]
        for i, v in enumerate(fam):
            for j, wv in enumerate(fam):
                if i != j:
                    ck(not set(v).intersection(wv), "norm Gram")
                    ck(not direct_gram(a, r, (1 + s * r) ** 2, v, wv), "energy Gram")


def verify():
    operator()
    equations()
    transfers()
    trials()


MUTATIONS = (
    ("q(a + i, i)", "q(a + i + 1, i)", "weights"),
    ("q(a, n + 1)", "q(a, n + 2)", "weights"),
    ("r * (i == j) - (i == j + 1)", "r * (i == j) + (i == j + 1)", "matrix"),
    ("diag = r * r + z", "diag = r * r - z", "matrix"),
    ("pair -= r", "pair += r", "matrix"),
    ("trial = r * r + w(1, 1)", "trial = r * r + w(1, 0)", "cap"),
    ("upper = (1 + r) ** 2", "upper = (1 - r) ** 2", "cap"),
    ("(tsq(1, 0) - 1) * r", "(tsq(1, 1) - 1) * r", "cap"),
    ("d = q(a, r)", "d = q(a, 2 * r)", "recurrence"),
    ("lam = r * r + 1 - r * b", "lam = r * r + 1 + r * b", "recurrence"),
    ("b + d) * h[n]", "b - d) * h[n]", "recurrence"),
    ("ell = 1 - q(a, 2)", "ell = 1 + q(a, 2)", "pollaczek"),
    ("aa = -q(a, 2)", "aa = q(a, 2)", "pollaczek"),
    ("bb = q(a, 2 * r)", "bb = q(a, r)", "pollaczek"),
    ("cc = a", "cc = a + 1", "pollaczek"),
    ("(m - 2) * h[m - 2]", "(m - 1) * h[m - 2]", "forcing"),
    ("mult = a * h[m]", "mult = -a * h[m]", "forcing"),
    ("a * h[0] * (m == 0)", "-a * h[0] * (m == 0)", "forcing"),
    ("q(a * (r - c)", "q(a * (r + c)", "residue"),
    ("nu = 2 - a - mu", "nu = 2 + a - mu", "residue"),
    ("y * p + p * p", "y * p - p * p", "invariance"),
    ("k = q(e - r * r - z, r)", "k = q(e - r * r + z, r)", "trace"),
    ("kk = q(e - r * r - zz, r)", "kk = q(e - r * r + zz, r)", "trace-difference"),
    ("D = z - q(k * k, 4)", "D = z + q(k * k, 4)", "discriminant"),
    ("DD = zz - q(kk * kk, 4)", "DD = zz + q(kk * kk, 4)", "edge order"),
    ("limit = 1 - s * s", "limit = 1 + s * s", "discriminant"),
    ("slope = a * (1 + q(s, r))", "slope = a * (1 - q(s, r))", "discriminant"),
    ("decay = q(a * a, 4 * r * r)", "decay = q(a * a, 2 * r * r)", "discriminant"),
    ("tmat = ((k, -1), (z, 0))", "tmat = ((k, 1), (z, 0))", "det"),
    ("xx = q(zz, DD)", "xx = -q(zz, DD)", "edge factor"),
    ("xp = -q(kk, 2 * DD)", "xp = q(kk, 2 * DD)", "edge factor"),
    ("q(delta, D)", "q(delta, 2 * D)", "sharp"),
    ("N - abs(n - 2 * N)", "N - abs(n - 2 * N + 1)", "tent"),
    ("tsq(a, n - 1), -r * j * j", "tsq(a, n), -r * j * j", "lower identity"),
)


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    pre, sep, post = source.partition("\nMUTATIONS = (")
    ck(bool(sep), "definition")
    opts = ["-B"] * int(sys.dont_write_bytecode) + ["-S"] * sys.flags.no_site
    if sys.flags.optimize:
        opts.append("-" + "O" * sys.flags.optimize)
    triple = f"{int(sys.dont_write_bytecode)}:{sys.flags.no_site}:{sys.flags.optimize}"
    with tempfile.TemporaryDirectory() as home:
        for i, (old, new, label) in enumerate(MUTATIONS):
            lines = pre.splitlines(keepends=True)
            ids = [j for j, v in enumerate(lines) if old in v]
            # The tsq function and the transfer test both use q(a, n+1) only when formatted identically.
            if old == "q(a, n + 1)":
                ids = [j for j in ids if "return" in lines[j]]
            ck(len(ids) == 1, "locator:" + old)
            j = ids[0]
            lines[j] = lines[j].replace(old, new)
            altered = "".join(lines) + sep + post
            ck(sum(x != y for x, y in zip(altered.splitlines(), source.splitlines())) == 1, "physical")
            dest = Path(home, "mutation_%02d.py" % i)
            dest.write_bytes(altered.encode("ascii"))
            res = subprocess.run([sys.executable, *opts, str(dest), "--child", triple], capture_output=True)
            ck(res.returncode == 7 and res.stdout == ("KILL " + label + "\n").encode() and not res.stderr,
               "survivor or wrong kill: %d %s %r %r" % (i + 1, label, res.stdout, res.stderr))
    print("physical mutants:", len(MUTATIONS), "killed; zero survivors")


if __name__ == "__main__":
    child = sys.argv[1:2] == ["--child"]
    if child:
        flags = f"{int(sys.dont_write_bytecode)}:{sys.flags.no_site}:{sys.flags.optimize}"
        if sys.argv[2:] != [flags]:
            raise SystemExit(9)
    try:
        verify()
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        print("PASS exact operator / recurrence / edge certificates / tent forms / signed 3D Gram")
    except Mismatch as err:
        print(("KILL " if child else "FAIL ") + str(err))
        raise SystemExit(7 if child else 1)
