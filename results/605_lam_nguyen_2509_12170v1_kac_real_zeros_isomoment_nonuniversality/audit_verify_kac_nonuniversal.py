import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def test(flag, label):
    if not flag:
        raise ArithmeticError(label)


def geom():
    # Memoryless equation for raw moments, independent of the factorial-moment derivation.
    for x in (Q(1, 3), Q(2, 3), Q(3, 4), Q(9, 10), Q(15, 16)):
        z = x * x
        h = 1 - z
        raw = [Q(1)]
        for n in range(1, 5):
            tail = sum(math.comb(n, i) * raw[i] for i in range(n))
            raw.append(Q(z * tail, h))
        m = Q(z, h)  # G1
        v = Q(z, h ** 2)  # G2
        m2 = Q(z * (1 + z), h ** 2)  # G3
        m3 = Q(z * (1 + 4 * z + z ** 2), h ** 3)  # G4
        m4 = Q(z * (1 + 11 * z + 11 * z ** 2 + z ** 3), h ** 4)  # G5
        test(raw == [1, m, m2, m3, m4], "raw")
        central = sum(math.comb(4, i) * (-m) ** (4 - i) * raw[i] for i in range(5))
        fourth = 9 + Q(h ** 2, z)  # G6
        test(m2 - m * m == v and central == v * v * fourth, "central")
        norm = 12 + Q(h ** 2, z)  # G7
        test(norm == 1 + 2 + fourth and (z < Q(1, 2) or norm <= 13), "norm")
        sigma = Q(x, h)  # G8
        test(v == sigma * sigma, "sigma")
        # One fixed weighted feature path (not averaged); normalize the Gram matrix by any common factor.
        a, c, d = [sum((1 + k % 3) * z ** k * k ** j for k in range(7)) for j in range(3)]
        gram01 = Q(c - m * a, sigma)  # G9
        gram11 = Q(d - 2 * m * c + a * m ** 2, v)  # G10
        det = a * gram11 - gram01 ** 2  # G11
        speed2 = Q(det, a ** 2 * h ** 2)  # G12
        deriv2 = Q(d, x ** 2 * a) - Q(c, x * a) ** 2
        test(speed2 == deriv2 and speed2 > 0, "speed")


def frob():
    # The centered finite partial sum is centered about its OWN mean, not the infinite identity.
    z, q = Q(9, 16), Q(1, 3)
    p = [(1 - z) * z ** k for k in range(4)]
    u = [Q(k * (1 - z) - z, Q(3, 4)) for k in range(4)]
    second = Q(0)
    for w in itertools.product(range(2), repeat=4):
        prob = q ** sum(w) * (1 - q) ** (4 - sum(w))
        c = [p[i] * (Q(w[i], q) - 1) for i in range(4)]
        f0, f1, f2 = [sum(c[i] * u[i] ** j for i in range(4)) for j in range(3)]
        second += prob * (f0 ** 2 + 2 * f1 ** 2 + f2 ** 2)  # F1
    s = sum(p[i] ** 2 * (1 + u[i] ** 2) ** 2 for i in range(4))  # F2
    expected = Q(1 - q, q) * s  # F3
    test(second == expected, "frob")
    bound = Q(1 - z, q) * sum(p[i] * (1 + u[i] ** 2) ** 2 for i in range(4))
    test(second <= bound and all(t <= 1 - z for t in p), "frob-bound")


def spec():
    # Rational diagonalizations with rotation by a rational point of the unit circle.
    for lo, hi in itertools.combinations_with_replacement([Q(0), Q(1, 4), Q(4, 5), Q(1), Q(6, 5), Q(3)], 2):
        for t in [Q(0), Q(1, 7), Q(2, 3), Q(1)]:
            co = Q(1 - t * t, 1 + t * t)
            si = Q(2 * t, 1 + t * t)
            a = lo * co ** 2 + hi * si ** 2  # S1
            b = (lo - hi) * co * si  # S2
            d = hi * co ** 2 + lo * si ** 2
            det = a * d - b * b  # S3
            e = max(abs(lo - 1), abs(hi - 1))  # S4
            test(det == lo * hi and a + d == lo + hi, "spectrum")
            test(2 * e == abs(lo + hi - 2) + hi - lo, "distance")
            rhs = 1 - 2 * e  # S5
            frac = Q(1 - e, 1 + e)
            test(frac - rhs == Q(2 * e * e, 1 + e), "spectral-price")
            if a > 0:
                test(rhs <= 0 or det >= (a * rhs) ** 2, "spectral")
                test(e >= 1 or (1 - e) ** 2 <= det and a <= 1 + e, "spectral-weyl")


def chord():
    for n in range(2, 17):
        for i in range(n):
            t = Q(i, n)
            u = Q(2 * t, 1 + t ** 2)
            b = Q(1 - t ** 2, 1 + t ** 2)
            test(b > 0 and b * b + u * u == 1, "circle")
            # Differentiate b^2=1-u^2 and b f'=1 for f=arcsin(u).
            bp = -Q(u, b)
            f1 = Q(1, b)  # C1
            f2 = Q(u, b ** 3)  # C2
            test(b * f1 == 1 and b * f2 + bp * f1 == 0 and f2 >= 0, "convex")
            q = u * u
            if 0 < q <= Q(1, 2):
                ratio = Q(1 + b, 1 - b)  # C3
                test(q * ratio == (1 + b) ** 2 <= 4 and b > Q(1, 2), "ratio")
    # Convex f on [0,1] with endpoint values 0, pi/2 lies below its secant;
    # arcsin(u)+arcsin(b)=pi/2 by the first-quadrant complementary angle.


def records():
    for n in range(2, 7):
        rtotal, sigtotal = 0, Q(0)
        for order in itertools.permutations(range(n)):
            r = sum(x == min(order[:i + 1]) for i, x in enumerate(order))
            rtotal += r
            swaps = sum(sum(a != b for a, b in zip(s, s[1:]))
                        for s in itertools.product((0, 1), repeat=r))
            sigtotal += Q(swaps, 2 ** r)  # R1
        harmonic = sum(Q(1, i) for i in range(1, n + 1))  # R2
        perms = math.factorial(n)
        test(perms * harmonic == rtotal and 2 * sigtotal == rtotal - perms, "record")
        q = Q(1, 4 * n)  # R3
        test((1 - q) ** n >= 1 - n * q == Q(3, 4), "retention")
    # Rational exponents U=a/N and U'=c/N: L=T^N. This also displays the proof for real U'>U.
    for k in range(1, 8):
        for i in range(k):
            h = 1 + 2 * (k - i)  # R4
            for t in (h + 1, h + 9):
                d = t ** 2
                old = t ** 3
                multiplier_log = -old + h * d  # R5
                test(multiplier_log == -(t - 1 - 2 * (k - i)) * t ** 2 < 0, "old")
            for j in range(1, 9):
                late = -(2 * j - 1) * d  # R6
                test(late == d - 2 * j * d <= -j and d > 1, "late")
    test(Q(3, 8) > Q(1, 6), "pi>3")


def euler():
    # Base A = symmetric signs; B puts mass 3/4 at zero, 1/8 at +/-2. Both have variance 1.
    # Atoms here are an algebraic test fixture only, not an example for the density assertion.
    for R in (2, 3, 5):
        for k in range(15):
            plus, minus = 1, 1
            for j in range(2, 7):
                power = Q(R) ** (k - 2 * j)  # E1
                plus *= 1 + power  # E2
                minus *= 1 - power  # E3
            sa, sb, z = Q(0), Q(0), Q(0)
            a = int(k % 2 == 0)
            b = 1 if k == 0 else Q(2 ** k, 4) * a
            for r in range(6):
                for J in itertools.combinations(range(2, 7), r):
                    w = Q(1, R ** (2 * sum(J)))  # E4
                    dilation = R ** r  # E5
                    term = w * dilation ** k
                    z += term
                    sa += term * (a if r % 2 == 0 else b)  # E6
                    sb += term * (b if r % 2 == 0 else a)
            test(z == plus and sa - sb == (a - b) * minus and (k > 12 or sa == sb), "parity")
            if k in (0, 2):
                test(sa == sb == plus, "mass-variance")
        for t in (0, 2, 3, 15):
            ratio = Q(1, R ** 2)  # E7
            upper = Q(R) ** (t - 4) * Q(1, 1 - ratio)  # E8
            for N in range(2, 10):
                partial = sum(Q(R) ** (t - 2 * j) for j in range(2, N + 1))
                tail = Q(R) ** (t - 2 * N - 2) * Q(1, 1 - ratio)  # E9
                test(upper == partial + tail > partial and tail > 0, "tail")
            # log(1+y)<=y follows by nonnegative derivative of y-log(1+y).
            for j in range(2, 9):
                y = Q(R) ** (t - 2 * j)
                test(1 - Q(1, 1 + y) == Q(y, 1 + y) >= 0, "log")


GROUPS = (geom, frob, spec, chord, records, euler)

# For each uniquely tagged computational line, replace a mathematical subexpression on that line only.
# No check line, diagnostic, return status, file name or mode flag is a mutation target.
EDITS = (
    ("G1", "Q(z, h)", "Q(1, h)"), ("G2", "h ** 2", "h ** 3"),
    ("G3", "1 + z", "1 - z"), ("G4", "4 * z", "3 * z"), ("G5", "11 * z +", "12 * z +"),
    ("G6", "9 +", "8 +"), ("G7", "12 +", "13 +"), ("G8", "Q(x, h)", "Q(z, h)"),
    ("G9", "c - m", "c + m"), ("G10", "2 * m", "3 * m"), ("G11", "- gram01", "+ gram01"),
    ("G12", "h ** 2", "h ** 3"), ("F1", "2 * f1", "3 * f1"), ("F2", "p[i] ** 2", "p[i] ** 3"),
    ("F3", "1 - q", "1 + q"), ("S1", "lo * co", "hi * co"), ("S2", "lo - hi", "lo + hi"),
    ("S3", "a * d -", "a * d +"), ("S4", "max(", "min("), ("S5", "2 * e", "3 * e"),
    ("C1", "Q(1, b)", "Q(2, b)"), ("C2", "b ** 3", "b ** 2"), ("C3", "1 + b", "2 + b"),
    ("R1", "2 ** r", "2 ** (r + 1)"), ("R2", "Q(1, i)", "Q(1, i + 1)"), ("R3", "4 * n", "5 * n"),
    ("R4", "2 * (k", "3 * (k"), ("R5", "-old +", "-old -"), ("R6", "2 * j - 1", "2 * j + 1"),
    ("E1", "k - 2 * j", "k - j"), ("E2", "1 + power", "2 + power"), ("E3", "1 - power", "1 + power"),
    ("E4", "2 * sum", "3 * sum"), ("E5", "R ** r", "R ** (r + 1)"), ("E6", "r % 2 == 0", "r % 2 == 1"),
    ("E7", "R ** 2", "R ** 3"), ("E8", "t - 4", "t - 5"), ("E9", "N - 2", "N - 1"),
)


def mode():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def token():
    return ":".join(map(str, mode()))


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = ["-B"] * mode()[0] + ["-S"] * mode()[1] + ["-O"] * mode()[2]
    test(len({row[0] for row in EDITS}) == len(EDITS), "duplicate")
    with tempfile.TemporaryDirectory() as temp:
        for tag, before, after in EDITS:
            work = list(src)
            hits = [i for i, s in enumerate(src) if s.rstrip().endswith("  # " + tag)]
            test(len(hits) == 1, "target")
            i = hits[0]
            test(src[i].count(before) == 1 and after != before, "edit")
            work[i] = src[i].replace(before, after)
            path = Path(temp, "variant_" + tag + ".py")
            path.write_bytes("".join(work).encode("ascii"))
            cmd = [sys.executable] + flags + [str(path), "--child", token()]
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            test(p.returncode == 3 and not p.stderr and p.stdout.startswith(b"FAIL math:"), "survived:" + tag)
            print(tag, p.stdout.decode("ascii").strip())
    print("KILLED", len(EDITS))


def main():
    args = sys.argv[1:]
    if args[:1] == ["--child"] and args[1:] != [token()]:
        print("incorrect child flags")
        return 8
    try:
        if args == ["--mutate"]:
            mutate()
        elif not args or args[:1] == ["--child"]:
            for f in GROUPS:
                f()
            print("PASS geom frob spec chord records euler")
        else:
            return 2
    except ArithmeticError as exc:
        print("FAIL math:", str(exc))
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
