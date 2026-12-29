"""Exact, independent small-degree disk and unit certificates. Python 3.9 standard library."""
from fractions import Fraction as Q
from functools import lru_cache, reduce
from math import gcd
from operator import mul
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


D = 65536
TABLE = (
    (1, 1, 171576, (8, 8, 2), (1, -3, 1)),
    (1, -1, 106040, (4, 4, 2), (1, -1, -1)),
    (2, 1, 100875, (54, 26, 2), (1, -1, 3, -1, 1)),
    (2, -1, 86002, (16, 8, 2), (1, -1, -1, 1, 1)),
    (3, 1, 86617, (508, 80, 2), (1, -2, 2, -1, 2, -2, 1)),
    (3, -1, 76939, (28, 12, 2), (1, 0, 0, -1, 0, 0, -1)),
    (4, 1, 76631, (4076, 226, 2), (1, 0, 0, -1, 1, -1, 0, 0, 1)),
    (4, -1, 76939, (404, 28, 4), (1, 0, 0, -1, 0, 0, -1)),
    (5, 1, 73775, (41920, 586, 2), (1, 0, 1, -1, 0, -1, 0, -1, 1, 0, 1)),
    (5, -1, 72157, (244, 40, 2), (1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1)),
    (6, 1, 72618, (465486, 1422, 2), (1, -1, 1, 0, -1, 1, -1, 1, -1, 0, 1, -1, 1)),
    (6, -1, 71751, (6480, 80, 2), (1, 0, 0, -1, 0, 0, -1, 0, 0, 1, 0, 0, 1)),
)


class Disagreement(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Disagreement(name)


def times(a, b):
    v = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i+j] += x * y  # M01
    return tuple(v)


def quo(a, b):
    # Descending coefficients; monic inputs. Return None for nondivisibility.
    n = len(a) - len(b) + 1
    if n < 1:
        return None
    r = list(a)
    for i in range(n):
        q = r[i]
        for j in range(1, len(b)):
            r[i+j] -= q * b[j]  # M02
    return None if any(r[n:]) else tuple(r[:n])


def coprime_count(n):
    return sum(gcd(i, n) == 1 for i in range(1, n+1))  # M03


@lru_cache(None)
def unit_factors(d):
    out = {}
    for n in range(1, 2*d*d + 1):
        t = coprime_count(n)
        need(2*t*t >= n, "totient")
        if t <= d:
            f = (1,) + (0,)*(n-1) + (-1,)
            for j, h in out.items():
                if n % j == 0:
                    f = quo(f, h)
                    need(f is not None, "exact divisor")
            need(len(f) == t+1, "unit polynomial degree")
            out[n] = f
    return tuple(out.values())


def strip(f, d):
    for h in unit_factors(d):
        while True:
            q = quo(f, h)
            if q is None:
                break
            f = q
    return f


def schur(f, a, b):
    n = len(f) - 1
    v = [c * a**(n-i) * b**i for i, c in enumerate(f)]  # M04
    while len(v) > 1:
        u, t = v[0], v[-1]
        if abs(t) >= u:  # M05
            return False
        v = [u*x-t*y for x, y in zip(v[:-1], reversed(v))]  # M06
        common = reduce(gcd, v)
        need(common > 0, "nonzero reduction")
        v = [x // common for x in v]
    return True


def maximum(g, e, j, h):
    p, q = h**j, D**j
    return (g * (p*p + e**j * q*q)) // (p*q)  # M07


def enumerate_half(g, lim):
    def visit(c, s):
        k = len(c)
        if k == g+1:
            yield c, s
            return
        inner = sum(map(mul, c[1:], reversed(s[1:])))
        # Choose the trace first, in the correct residue class modulo k.
        first = -lim[k] + (lim[k]-inner) % k  # M08
        for z in range(first, lim[k]+1, k):  # M09
            ck = (-inner-z) // k  # M10
            yield from visit(c+(ck,), s+(z,))
    yield from visit((1,), (0,))


def reflected(c, e, delta):
    g = len(c)-1
    if c[-1] != delta * e**g * c[-1]:  # M11
        return None
    return c + tuple(delta * e**i * c[i] for i in reversed(range(g)))  # M12


def higher(f, first, bounds):
    s = list(first)
    d = len(f)-1
    for j in range(len(s), len(bounds)):
        part = -j*f[j] if j <= d else 0  # M13
        n = min(j-1, d)
        z = part - sum(map(mul, f[1:n+1], reversed(s[-n:])))  # M14
        if abs(z) > bounds[j]:
            return False
        s.append(z)
    return True


def orbit(rep, special):
    neg = tuple(c * (-1)**i for i, c in enumerate(rep))  # M15
    bases = (rep, neg)
    if special:
        return {times(p, (1, 0, t)) for t in (-1, 1) for p in bases}  # M16
    return set(bases)


def row(index, loud):
    g, e, h, demand, rep = TABLE[index]
    d = 2*g
    lim = [0]+[maximum(g, e, j, h) for j in range(1, 3*d+1)]
    count = [0, 0]
    by = [0, 0]
    kept = set()
    for c, s in enumerate_half(g, lim):
        for delta in (1, -1):
            f = reflected(c, e, delta)
            if f is None:
                continue
            count[0] += 1
            by[delta == -1] += 1
            if higher(f, s, lim) and schur(f, h, D):
                count[1] += 1
                if strip(f, d) != (1,):
                    kept.add(f)
    actual = (*count, len(kept))
    need(actual == demand, "counts " + str(index))
    need(kept == orbit(rep, (g, e) == (4, -1)), "orbit " + str(index))
    need(all(not schur(f, h-1, D) for f in kept), "lower disk")
    need((h-1)**2 % D**2 != 0, "lower boundary")
    if loud:
        winners = ";".join(",".join(map(str, f)) for f in sorted(kept))
        print("g=%d eps=%+d h=%d counts=%s det(+,-)=%s winners=%s" % (g, e, h, actual, tuple(by), winners))


def golden_test(x, g):
    # sign of (x**g)^2 - x**g - 1 for positive rational x.
    y = x**g
    return y*y - y - 1  # M17


def unit_checks():
    total_m = 0
    total_k = 0
    for g in range(1, 16, 2):
        den = 2**36
        l, h = den, 2*den
        while h-l > 1:
            mid = (l+h)//2
            if golden_test(Q(mid, den), g) < 0:  # M18
                l = mid
            else:
                h = mid
        a, b = Q(l, den), Q(h, den)
        need(golden_test(a, g) < 0 < golden_test(b, g), "isolation")
        for m in range(1, g):
            # If a proper factor gives relative degree m, its (positive) norm is beta**m.
            # Its conjugate is either plus or minus its inverse; neither trace can be integral.
            lo, hi = a**m, b**m
            need(lo > 1, "positive norm")
            need(hi**2 - 3*hi + 1 < 0, "trace < 3")  # M19
            need(hi**2 - hi - 1 < 0, "trace < 1")  # M20
            need((lo-1)**2 > 0 and lo**2 > 1, "trace lower ends")
            total_m += 1
        for k in range(1, g, 2):
            p, q = h**k, den**k
            need(g * (p*p-q*q) < k*p*q, "first odd bound")  # M21
            total_k += 1
    need((total_m, total_k) == (56, 28), "norm degrees")
    return total_m, total_k


def earlier_table_control():
    # A determinant-positive, nonunit polynomial outside the published topological list.
    f = (1, 1, 0, -1, 1, 1, 0, -1, 1)
    need(reflected(f[:5], -1, 1) == f, "extra sign class")
    need(strip(f, 8) != (1,), "extra nonunit")
    need(not schur(f, 77578, D) and schur(f, 77579, D), "extra house")
    need(77579*5 < 6*D, "extra below 6:5")
    x = Q(6, 5)
    need(x**10 - x**7 - x**3 - 1 < 0, "stretch threshold")


def comparison():
    for i in range(0, 12, 2):
        r, s = TABLE[i][2], TABLE[i+1][2]
        if i == 6:
            need(r < s-1, "reversal interval")
        else:
            need(s < r-1, "usual interval")
    need(76631*100 < 117*D < 76938*100, "integer separation")  # M22
    need(golden_test(Q(117, 100), 3) < 0, "golden separator")
    need(golden_test(Q(76938, D), 3) < 0 < golden_test(Q(76939, D), 3), "sextic isolate")


def controls():
    need(times((1, 0, -2), (1, 1)) == (1, 1, -2, -2), "multiply")
    need(quo((1, 0, -1), (1, 1)) == (1, -1), "divide")
    need(quo((1, 1), (1, -1)) is None, "nonfactor")
    need(strip((1, 0, -2, 0, 1), 4) == (1,), "multiplicity")
    need(coprime_count(2) == 1 and coprime_count(18) == 6, "totient control")
    need(schur((1, -1), 2, 1) and not schur((1, -1), 1, 1), "strict boundary")
    need(schur((1, -3, 2), 3, 1) and not schur((1, -3, 2), 2, 1), "second step")
    need(maximum(2, -1, 1, 2*D) == 3 and maximum(2, -1, 2, 2*D) == 8, "radial")
    need(reflected((1, 2, 3), -1, 1) == (1, 2, 3, -2, 1), "skew completion")
    need(reflected((1, 2, 3), 1, -1) is None, "center zero")
    need(reflected((1, 2, 0), 1, -1) == (1, 2, 0, -2, -1), "minus completion")
    need(higher((1, -3, 2), (0, 3), [0, 3, 5, 9, 17]), "higher exact")
    need(not higher((1, -3, 2), (0, 3), [0, 3, 4, 9, 17]), "higher fail")
    need(len(orbit((1, 3, -1), True)) == 4, "orbit size")
    need(golden_test(Q(2), 3) == 55, "golden polynomial")
    comparison()
    earlier_table_control()
    unit_checks()


# Each replacement changes one mathematical expression in the actual procedure.
# Child outcomes are determined by independent numerical/logical controls, not a source digest.
MUT = [
    (1, 'x * y', 'x + y'), (2, '-=', '+='), (3, '== 1', '!= 1'),
    (4, 'a**(n-i) * b**i', 'a**i * b**(n-i)'), (5, '>=', '>'),
    (6, 'u*x-t*y', 'u*x+t*y'), (7, 'p*p +', 'p*p -'), (7, 'e**j', 'e'),
    (8, '-inner', '+inner'), (9, 'lim[k]+1', 'lim[k]'), (10, '-inner-z', '-inner+z'),
    (11, '!=', '=='), (12, 'e**i', '1'), (12, 'delta *', '1 *'),
    (13, '-j*f[j]', 'j*f[j]'), (14, 'part -', 'part +'), (15, '(-1)**i', '1'),
    (16, '(-1, 1)', '(1, 1)'), (17, 'y*y - y', 'y*y + y'),
    (18, '< 0', '> 0'), (19, '3*hi', '2*hi'), (20, '- hi - 1', '+ hi - 1'),
    (21, 'p*p-q*q', 'p*p+q*q'), (22, '117*D', '118*D'),
    (4, 'a**(n-i)', 'a**0'), (7, '(p*q)', '(p*p)'), (10, '// k', '// 1'),
    (13, 'j <= d', 'j < d'), (8, '% k', '% (k+1)'),
]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = ["-B", "-S"] + ["-O"]*sys.flags.optimize
    check_cmd = [sys.executable] + flags + [__file__, "--child", str(sys.flags.optimize)]
    clean = subprocess.run(check_cmd, capture_output=True)
    need(clean.returncode == 0 and clean.stdout == b"" and clean.stderr == b"", "sibling positive control")
    with TemporaryDirectory() as tmp:
        for ix, (mark, old, new) in enumerate(MUT, 1):
            lines = list(src)
            tag = "  # M%02d" % mark
            matches = [i for i, line in enumerate(src) if line.rstrip().endswith(tag)]
            need(len(matches) == 1, "mutation locator")
            i = matches[0]
            need(src[i].count(old) == 1, "mutation token")
            lines[i] = src[i].replace(old, new)
            f = Path(tmp, "case%02d.py" % ix)
            f.write_bytes("".join(lines).encode("ascii"))
            cmd = [sys.executable] + flags + [str(f), "--child", str(sys.flags.optimize)]
            result = subprocess.run(cmd, capture_output=True)
            need(result.returncode == 73 and result.stderr == b"" and result.stdout == b"", "survivor %02d" % ix)
    print("physical mutants killed=%d" % len(MUT))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    child = sys.argv[1:2] == ["--child"]
    if child and not (len(sys.argv) == 3 and sys.flags.optimize == int(sys.argv[2])):
        return 74
    if not (sys.flags.no_site and sys.dont_write_bytecode and sys.flags.optimize in (0, 1)):
        return 74
    if not child and sys.argv[1:] not in ([], ["--mutate"]):
        return 74
    try:
        controls()
        for i in range(8 if child else 12):
            row(i, not child)
        if child:
            return 0
        print("odd g=1,3,...,15: norm-degree exclusions=56 earlier odd-index exclusions=28")
        print("external Table 5 scope: independent omitted polynomial house in (77578,77579):65536")
        print("g4: 76631*100 < 117*65536 < 76938*100; cyclotomic cutoff<=288")
        if sys.argv[1:]:
            mutate()
        print("PASS")
    except Disagreement as exc:
        if not child:
            print(str(exc), file=sys.stderr)
        return 73
    return 0


if __name__ == "__main__":
    sys.exit(main())
