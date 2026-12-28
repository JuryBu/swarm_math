"""Exact referee checks; finite computations do not prove a prime number theorem."""
import ast
from fractions import Fraction as Q
from math import factorial, gcd, isqrt
from pathlib import Path
import subprocess
import sys
import tempfile


class Difference(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Difference(label)


def vp(n, p):
    if not n:
        raise ValueError("infinite valuation")
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def leg(n, p):
    s = 0
    while n:
        n //= p
        s += n
    return s


def pars(p):
    if p == 3:
        return 2, 2  # A
    if p % 3 == 1:
        return (p - 1) // 3, 1  # B
    return p - 1, 1  # C


def unit(k, p, b):
    return b * k + leg(k, p)  # D


def zero(k, old):
    return 3 * k + old  # E


def merge(p, end):
    m, b = pars(p)
    # Count how many unit entries (including their multiplicities) and zero entries were emitted.
    i = z = 0
    out = []
    for n in range(end + 1):
        a = unit(i // m, p, b)
        if z < n:
            h = zero(z, out[z])
        else:
            h = a + 1
        if a <= h:
            out.append(a)
            i += 1
        else:
            out.append(h)
            z += 1
    return out


def cube(x):
    return x ** 3  # F


def certified(p, count, signed):
    # Rank actual integer cube witnesses, then certify against ALL roots, not just the window.
    # For each root residue x mod p^r the truncated valuations are universal lower bounds.
    # An ambiguous residue splits into all p children. A constant-cost residue needs no children.
    roots = list(range(-160, 161)) if signed else list(range(321))
    pool = {cube(x): 0 for x in sorted(roots, key=lambda t: (abs(t), t))}
    used = []
    out = []
    for _ in range(count):
        y = min(pool, key=pool.get)
        best = pool.pop(y)
        stack = [(0, 1, 0)]
        while stack:
            x, q, r = stack.pop()
            delta = [cube(x) - t for t in used]
            fixed = sum(vp(z, p) for z in delta if z % q)
            unknown = sum(z % q == 0 for z in delta)
            low = fixed + r * unknown
            if low < best:
                need(unknown > 0 and r < best, "shorter global witness")
                stack.extend((x + k * q, q * p, r + 1) for k in range(p))
        used.append(y)
        out.append(best)
        for t in pool:
            pool[t] += vp(t - y, p)
    return out


def triple(n):
    return (3 * n) * (3 * n - 1) * (3 * n - 2)  # G


def change(a, n, p):
    return 2 * a - vp(n, p) - vp(triple(n), p)  # H


def coeff(n, t, p):
    return 2 * t - leg(n, p) - leg(3 * n, p)  # I


def indicator(n, p):
    t = p
    s = 0
    while t <= 3 * n:
        s += int((3 * n) % t in (1, 2))  # J
        t *= p
    return s


def rank(n, p):
    return n // (p - 1)  # K


def envelope(n, p):
    k = rank(n, p)
    return k + leg(k, p) - leg(n, p)  # L


def coarse(n, p):
    return 1 + Q(6 * n, p * p)  # M


def point(n, j):
    return n // j + 1  # N


def wide(n, p):
    return p * p > 4 * n  # O


def floor_gap(n, p):
    return n // (p - 1) - n // p  # P


def chi(p):
    return (0, 1, -1)[p % 3]  # Q


def character(n, p):
    return chi(p) * (leg(3 * n, p) - leg(n, p))  # R


def signed_diff(p, j):
    return chi(p) - chi(p) ** j  # S


def correction(p):
    return Q(-2, p * p - 1)  # T


def rhs(p):
    m, b = pars(p)
    return Q(3 * (b * (p - 1) + 1), m * (p - 1))  # U


def root_parts(p):
    # c = a + sqrt(d); use two rational coefficients, not approximate radicals.
    if p == 3:
        return Q(-3, 2), Q(6)  # V
    return Q(-3, 2), Q(9, 4) + Q(3 * p, (p - 1) ** 2)  # W


def expansion(h):
    # Coefficient of x^k in c^2 + 3c = 3x(1-x)^(-2).
    a = [Q(0)]
    for k in range(1, h + 1):
        convolution = sum(a[j] * a[k - j] for j in range(1, k))
        a.append(Q(3 * k - convolution, 3))  # X
    return a


def residual(k, a):
    return a[k] - 1 - 2 * int(k % 2 == 0)  # Y


def primes(cap):
    return [p for p in range(2, cap + 1) if all(p % q for q in range(2, isqrt(p) + 1))]


def quick():
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        # Enumerate actual unit-cube images modulo p^2 to reconstruct parameters.
        m, b = pars(p)
        u = {pow(k, 3, p * p) for k in range(p * p) if gcd(k, p) == 1}
        need(m == len({k % p for k in u}) and len(u) * p ** b == m * p * p, "balls")
        for k in (0, 1, 3, p, p * p):
            need(unit(k, p, b) == b * k + vp(factorial(k), p), "unit")
            need(zero(k, 5) == k + k + k + 5, "nonunit")
        need(cube(-2) == -8 and cube(0) == 0 and cube(3) == 27, "cube")
        for n in range(1, 45):
            need(triple(n) * factorial(3 * n - 3) == factorial(3 * n), "three steps")
            a = n + 2
            need(change(a, n, p) == 2 * a - vp(n * triple(n), p), "cocycle")
            need(coeff(n, a, p) == 2 * a - vp(factorial(n) * factorial(3 * n), p), "telescoping")
            if p % 3 == 1:
                need(indicator(n, p) == vp((3 * n - 1) * (3 * n - 2), p), "marks")
            k = len(range(p - 1, n + 1, p - 1))
            need(rank(n, p) == k, "unit rank")
            need(envelope(n, p) == vp(p ** k * factorial(k), p) - vp(factorial(n), p), "fine")
            need((coarse(n, p) - 1) * p ** 2 == n * 6, "coarse constant")
            need(wide(n, p) == (isqrt(4 * n) < p), "square cutoff")
            need(floor_gap(n, p) == sum(n < p * j and (p - 1) * j <= n for j in range(1, n + 1)), "gap")
            need(point(n, p) == next(v for v in range(1, n + 2) if v * p > n), "half-open")
            sign = 0 if p == 3 else (1 if (p + 2) % 3 == 0 else -1)
            need(chi(p) == sign, "character class")
            need(character(n, p) == sign * sum(vp(v, p) for v in range(n + 1, 3 * n + 1)), "H")
        for j in range(1, 8):
            want = -2 if p % 3 == 2 and j % 2 == 0 else 0
            need(signed_diff(p, j) == want, "even powers")
        if p % 3 == 2:
            need(correction(p) * (p - 1) * (p + 1) == -2, "Euler tail")
        if p % 3 != 1:
            a, d = root_parts(p)
            need(2 * a + 3 == 0 and a * (a + 3) + d == rhs(p), "quadratic")
            need(d > a * a, "positive root")
        else:
            c = Q(3, p - 1)
            need(c * (c + 3) == rhs(p), "split slope")
    a = expansion(5)
    need(a[:4] == [0, 1, Q(5, 3), Q(17, 9)], "Taylor")
    need([residual(j, a) for j in (1, 2, 3)] == [0, Q(-4, 3), Q(8, 9)], "false cubic decay")


def positive_side(r, z):
    # Is the rational z at least sqrt(r)?
    return z >= 0 and z * z >= r


def finite_rate(n, p, t):
    m, b = pars(p)
    u = b + Q(1, p - 1)
    digit = 1
    power = p
    while power <= n:
        digit += 1
        power *= p
    if p % 3 == 1:
        cn = Q(3 * n, p - 1)
        return t <= cn <= t + u + digit
    a, d = root_parts(p)
    lo = Q(t, n) - a
    hi = Q(t + u + digit, n) - a
    return (lo <= 0 or lo * lo <= d) and positive_side(d, hi)


def large():
    ps = (2, 3, 5, 7, 11, 13, 17, 19)
    for p in ps:
        count = 25
        seq = merge(p, 32768)
        for sign in (False, True):
            need(certified(p, count, sign) == seq[:count], "brute vs renewal")
        for n in (1, 2, 4, 8, 13, 81, 255, 729, 999, 4095, 8192, 32768):
            need(finite_rate(n, p, seq[n]), "two-sided logarithmic local rate")
        sums = 0
        for n in range(1, len(seq)):
            if p % 3 == 1:
                need(seq[n] == leg(3 * n, p), "split")
            if p % 3 == 2:
                e = seq[n] - leg(n, p)
                need(0 <= e <= envelope(n, p) <= coarse(n, p), "inert envelope")
            sums += change(seq[n] - seq[n - 1], n, p)
            need(sums == coeff(n, seq[n], p), "sum d")
            addon = 2 * (seq[n] - leg(n, p)) if p % 3 == 2 else 0
            atom = sums if p == 3 else 0
            need(sums == character(n, p) + addon + atom, "assembly")
    for n in (2, 8, 24, 64, 127, 243, 361, 512, 1024, 2047, 4096):
        occupied = set()
        for p in primes(3 * n + 23):
            if p % 3 != 2 or not wide(n, p):
                continue
            cap = envelope(n, p)
            js = {j for j in range(1, isqrt(n) + 1) if point(n, j) == p}
            need(len(js) == cap == floor_gap(n, p) and not (occupied & js), "tail witnesses")
            occupied |= js
            need(p <= n + 1 or cap == 0, "finite support")
            if cap:
                e = merge(p, n)[-1] - leg(n, p)
                need(0 <= e <= cap, "moving prime")
        need(len(occupied) <= isqrt(n), "tail budget")
    ps = primes(96)
    obj = {p: merge(p, 32) for p in ps}
    ratio = Q(1)
    for n in range(1, 33):
        f = 1
        for p in ps:
            row = obj[p]
            f *= p ** row[n]
            d = change(row[n] - row[n - 1], n, p)
            ratio *= Q(p) ** d
        need(ratio == Q(f * f, factorial(n) * factorial(3 * n)), "product (38)")


# Each change touches exactly one indicated implementation line, not an expected answer or test.
# The harness accepts only an explicit mathematical disagreement from a successfully parsed mutant.
MUT = [
    ("A", "2, 2", "1, 2"), ("A", "2, 2", "2, 1"),
    ("B", "// 3", "// 2"), ("B", ", 1", ", 2"),
    ("C", "- 1", "+ 1"), ("C", ", 1", ", 2"),
    ("D", "b * k", "b + k"), ("D", "+ leg", "- leg"),
    ("E", "3 * k", "2 * k"), ("E", "+ old", "- old"),
    ("F", "** 3", "** 2"), ("F", "x **", "abs(x) **"),
    ("G", "n - 1", "n + 1"), ("G", "n - 2", "n + 2"),
    ("H", "2 * a", "3 * a"), ("H", "- vp(n", "+ vp(n"),
    ("I", "2 * t", "t"), ("I", "- leg(3", "+ leg(3"),
    ("J", "(1, 2)", "(1, 0)"), ("J", "(1, 2)", "(0, 2)"),
    ("K", "p - 1", "p + 1"), ("K", "n //", "(n + 1) //"),
    ("L", "k + leg", "k - leg"), ("L", "- leg(n", "+ leg(n"),
    ("M", "6 * n", "5 * n"), ("M", "1 + Q", "2 + Q"),
    ("N", "+ 1", "+ 2"), ("N", "// j", "// (j + 1)"),
    ("O", "> 4", ">= 4"), ("O", "> 4", "> 3"),
    ("P", "p - 1", "p + 1"), ("P", "- n // p", "+ n // p"),
    ("Q", "0, 1, -1", "0, -1, 1"), ("Q", "0, 1, -1", "1, 1, -1"),
    ("R", "3 * n", "2 * n"), ("R", "- leg(n", "+ leg(n"),
    ("S", "** j", "** (j + 1)"), ("S", "- chi", "+ chi"),
    ("T", "-2", "2"), ("T", "p - 1", "p + 1"),
    ("U", "3 * (b", "2 * (b"), ("U", "+ 1", "+ 2"),
    ("V", "-3, 2", "-2, 2"), ("V", "Q(6)", "Q(7)"),
    ("W", "9, 4", "9, 2"), ("W", "** 2", "** 3"),
    ("X", "- convolution", "+ convolution"), ("X", "3 * k", "2 * k"),
    ("Y", "- 2 *", "+ 2 *"), ("Y", "== 0", "== 1"),
]


def mutants(src):
    lines = src.splitlines(True)
    with tempfile.TemporaryDirectory() as d:
        for num, (mark, old, new) in enumerate(MUT):
            idx, = [i for i, s in enumerate(lines) if s.rstrip().endswith("  # " + mark)]
            need(lines[idx].count(old) == 1, "unique mutation site")
            edited = lines[:]
            edited[idx] = edited[idx].replace(old, new)
            name = Path(d, "M%02d.py" % num)
            name.write_bytes("".join(edited).encode("ascii"))
            need(sum(x != y for x, y in zip(lines, name.read_text("ascii").splitlines(True))) == 1, "physical")
            flags = ["-B", "-S"] + (["-O"] if not __debug__ else [])
            job = subprocess.run([sys.executable] + flags + [str(name), "check"], capture_output=True, timeout=30)
            need((job.returncode, job.stdout, job.stderr) == (19, b"REFUSED\n", b""), "survived M%02d" % num)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["check"]:
        try:
            quick()
        except Difference:
            print("REFUSED")
            return 19
        return 0
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    need(raw.endswith(b"\n") and b"\r" not in raw and not src.startswith("#!"), "file format")
    need(max(map(len, src.splitlines())) <= 115, "width")
    for node in ast.walk(ast.parse(src)):
        need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float")
    quick()
    large()
    mutants(src)
    print("CERTIFIED_GREEDY roots=signed,nonnegative primes=2,3,5,7,11,13,17,19 indices=0..24")
    print("RENEWAL n=0..32768; exact (37),(38), character assembly, moving-tail floor budgets: PASS")
    print("FINITE_RATE exact radical bounds at 12 indices per prime: PASS")
    print("SLOPES exact quadratic; residual = -4/(3p^2) + 8/(9p^3) + O(p^-4); cubic claim: FALSE")
    print("PHYSICAL_MUTANTS refused=%d/%d" % (len(MUT), len(MUT)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
