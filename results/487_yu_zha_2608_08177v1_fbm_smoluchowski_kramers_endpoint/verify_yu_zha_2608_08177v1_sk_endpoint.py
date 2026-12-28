import ast
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(b, s):
    if not b:
        raise ValueError("FAIL " + s)


def inv(x):
    return Q(1, x)


def gau(n):
    if n % 2:
        return 0
    return math.prod(range(1, n, 2))


def frozen(sig, sp, y, b, mass, noise):
    u = y * inv(sig)  # M01
    a = b * inv(sig)  # M02
    slow = u  # M03
    drag = -u  # M04
    correction = -mass * sp * u ** 2  # M05
    fast = a + drag + correction + noise  # M06
    return slow, fast


def exps(h, g):
    gaussian = h - 1  # M07
    old = g - 1  # M08
    oldquad = 1 + 2 * old  # M09
    quad = 1 + 2 * gaussian  # M10
    layer = 1 + gaussian  # M11
    square_replacement = 1 - h  # M12
    transport_gap = layer - quad  # M13
    energy_moment = 3 * quad  # M14
    impulse_variance = 2 * layer  # M15
    return gaussian, old, oldquad, quad, layer, square_replacement, transport_gap, energy_moment, impulse_variance


def forcing(ap, al, zm, z, u, v, p, r, c, cp, mass):
    comp = p - r + mass * v  # M16
    stable = ap * comp  # M17
    fast = -mass * ap * v  # M18
    mismatch = (ap - al) * r  # M19
    q1 = -mass * cp * p * u ** 2  # M20
    q2 = -2 * mass * c * u * v  # M21
    return stable + fast + mismatch + q1 + q2


def lyap(klo, khi, m):
    beta = klo * inv(2 * khi)  # M22
    w = -klo + beta * khi  # M23
    e = khi + beta * (khi - inv(m))  # M24
    return beta, w, e


def rootdata(alpha, beta):
    m = inv(alpha + beta)  # M25
    kap = alpha * beta * m  # M26
    dis = (beta - alpha) * m  # M27
    return m, kap, dis


def covalg(a, b, xa, xb):
    cross = (a * xa + b * xb) * inv(a + b)  # M28
    d = (b - a) * inv(b + a)  # M29
    v = (xa + xb - 2 * cross) * inv(d ** 2)  # M30
    return cross, v


def taylor(h, k):
    slow = -2 * h * k  # M31
    gap = 2 * k  # M32
    return slow + gap


def gammapref(h):
    triangle = 2 * inv(2)  # M33
    alpha = h * (2 * h - 1)  # M34
    shift = (2 * h) * (2 * h - 1)  # M35
    return triangle * alpha * inv(shift)


def gamma_bounds(j, n, terms):
    # w=z^n, 0<=z<=1; integrate the alternating Taylor polynomial.
    power = 2 * j - n  # M36
    term = lambda i: Q(n * (-1) ** i, math.factorial(i) * (power + n * i))  # M37
    low = sum(term(i) for i in range(terms + 1))  # M38
    high = low + term(terms + 1)  # M39
    # On w>=1, w^(2H-2)<=1, so tail <=exp(-1)<3/8.
    return low, high + Q(3, 8)  # M40


def witness():
    radius = 8  # M41
    local = inv(1 + radius ** 2)  # M42
    bad = Q(2, radius ** 2)  # M43
    retained = Q(1, 2)  # M44
    var_low = Q(1, 9)  # M45
    liminf = Q(1, 2) * Q(1, 2) * local ** 2 * var_low * retained  # M46
    distance = liminf * Q(1, 8)  # M47
    return radius, bad, retained, liminf, distance


def gaussian_id(i, a, b):
    # S=a*x, T=b*x, phi(z)=z^i; primitive and normal-coordinate adjoint.
    lhs = (a ** i - b ** i) * gau(i)  # M48
    adj = (a ** (i + 1) - b ** (i + 1)) * gau(i + 2) * inv((i + 1) * a)  # M49
    rem = b ** i * gau(i) * (b - a) * inv(a)  # M50
    return lhs, adj + rem


def doubled(i, j):
    # Normal-coordinate adjoint squared on weight x^j: phi=x^i.
    rhs = gau(i + j + 2) - (2 * j + 1) * gau(i + j)  # M51
    rhs += j * (j - 1) * gau(i + j - 2)  # M52
    return rhs


def audit():
    for k in range(2, 19):
        s, sp, y, b, m, noise = Q(k + 1, k), Q(3, k), Q(k + 2), Q(k - 1), Q(1, k), Q(-2, k)
        u, f = frozen(s, sp, y, b, m, noise)
        check(u * s == y and s ** 2 * f == (b - y + s * noise) * s - m * sp * y ** 2, "chain")
        ap, al, v, p, r = -2, -3, Q(k, 2), Q(1, k + 1), Q(3, k + 1)
        val = forcing(ap, al, 1, 2, u, v, p, r, sp, s, m)
        check(val == ap * p - al * r - m * (s * p * u * u + sp * (u * v + v * u)), "product")
        lo, hi, mass = Q(1, k), Q(2), Q(1, 20 * k * k)
        wgt, w, e = lyap(lo, hi, mass)
        check(2 * hi * wgt == lo and 2 * w == -lo and mass * (e - hi - wgt * hi) == -wgt, "decay")
        check(w < 0 and e < 0, "stable")
        a, b = Q(k, k + 1), Q(k + 1)
        mass, kap, dis = rootdata(a, b)
        check(mass * a * a - a + kap == mass * b * b - b + kap == 0, "roots")
        check(dis > 0 and dis ** 2 == 1 - 4 * kap * mass, "discriminant")
        xa, xb = Q(1, k), Q(1, k + 3)
        cross, vv = covalg(a, b, xa, xb)
        check((a + b) * cross == a * xa + b * xb and vv * dis == xa - xb, "cross")
    pairs = 0
    for n in range(3, 32):
        for j in range(n // 2 + 1, n):
            h = Q(j, n)
            g = Q(1, 4) + Q(1, 2) * h
            values = exps(h, g)
            numer = (4 * j - 4 * n, 2 * j - 3 * n, 4 * j - 2 * n, 8 * j - 4 * n, 4 * j,
                     4 * n - 4 * j, 4 * n - 4 * j, 24 * j - 12 * n, 8 * j)
            check(tuple(4 * n * x for x in values) == numer, "powers")
            check(gammapref(h) == Q(1, 2) and taylor(h, 3) == Q(6 * (n - j), n), "gamma and slope")
            check(0 < values[2] < values[3] < h < 1 and values[8] > 1, "ordering")
            pairs += 1
    # Independent alternating-integral calculation for the unit interval.
    for j, n in ((2, 3), (3, 4), (4, 5), (6, 7)):
        h = Q(j, n)
        low, high = gamma_bounds(j, n, 9)
        z = 2 * h - 1
        coeff = Q(1)
        val = Q(0)
        for i in range(11):
            val += coeff * inv(z + i)
            if i == 9:
                check(val == low, "odd integral")
            coeff *= Q(-1, i + 1)
        check(high - val == Q(3, 8) and 0 < low < high, "tail")
    # exp(1)>8/3 and exp(1)<3 by bounding the factorial tail geometrically.
    check(sum(Q(1, math.factorial(i)) for i in range(5)) > Q(8, 3), "upper exponential tail")
    check(2 + Q(1, 2) * inv(1 - Q(1, 3)) < 3, "lower exponential")
    r, bad, kept, lower, tv = witness()
    check(r == 8 and bad == Q(1, 32) and kept == Q(1, 2) and 3 * bad < (1 - kept) ** 2, "truncation")
    check(lower * 72 * 65 ** 2 == 1 and tv * 576 * 65 ** 2 == 1, "positive event")
    for i in range(2, 13):
        lhs, rhs = gaussian_id(i, Q(3, 2), Q(5, 3))
        check(lhs == rhs and lhs == (Q(3, 2) ** i - Q(5, 3) ** i) * gau(i), "primitive identity")
        for j in range(2, 8):
            check(doubled(i, j) == i * (i - 1) * gau(i + j - 2), "double adjoint")
    return pairs


def gates(data):
    check(data.isascii() and bytes([13]) not in data and data.endswith(bytes([10])), "ASCII LF")
    check(max(map(len, data.splitlines())) <= 115 and not data.startswith(b"#!"), "layout")
    tree = ast.parse(data)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Div, ast.Assert)), "forbidden AST")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float")
        check(not (isinstance(node, ast.Attribute) and node.attr == "write_text"), "write")


def mutations(data):
    # One physical edit in an identified formula, not in its expected answer.
    changes = [
        ("inv(sig)", "sig"), ("inv(sig)", "sig"), ("= u ", "= -u "), ("-u", "u"),
        ("-mass", "mass"), ("+ noise", "- noise"), ("h - 1", "h + 1"), ("g - 1", "g + 1"),
        ("2 * old", "3 * old"), ("2 * gaussian", "3 * gaussian"), ("1 +", "2 +"), ("1 - h", "2 - h"),
        ("layer - quad", "layer + quad"), ("3 *", "2 *"), ("2 *", "3 *"), ("+ mass", "- mass"),
        ("ap * comp", "al * comp"), ("-mass", "mass"), ("ap - al", "ap + al"), ("-mass", "mass"),
        ("-2 *", "-3 *"), ("2 * khi", "3 * khi"), ("-klo", "klo"), ("- inv(m)", "+ inv(m)"),
        ("alpha + beta", "alpha - beta"), ("* m ", "+ m "), ("beta - alpha", "beta + alpha"),
        ("a * xa", "b * xa"), ("b - a", "b + a"), ("2 * cross", "3 * cross"), ("-2 *", "-3 *"),
        ("2 * k", "3 * k"), ("2 * inv", "3 * inv"), ("2 * h", "3 * h"), ("2 * h - 1", "2 * h + 1"),
        ("2 * j - n", "2 * j + n"), ("(-1) ** i", "(1) ** i"), ("terms + 1", "terms + 2"),
        ("terms + 1", "terms + 2"), ("3, 8", "3, 7"), ("= 8 ", "= 9 "), ("1 + radius", "2 + radius"),
        ("Q(2,", "Q(3,"), ("1, 2", "1, 3"), ("1, 9", "1, 8"), ("1, 2", "1, 3"), ("1, 8", "1, 7"),
        ("a ** i - b", "a ** i + b"), ("gau(i + 2)", "gau(i + 4)"), ("b - a", "b + a"),
        ("2 * j + 1", "2 * j - 1"), ("j - 1", "j + 1"),
    ]
    lines = data.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as folder:
        for n, (old, new) in enumerate(changes, 1):
            tag = "# M%02d" % n
            hits = [i for i, line in enumerate(lines) if line.rstrip().endswith(tag)]
            check(len(hits) == 1, "site")
            i = hits[0]
            check(old in lines[i], "replacement " + tag)
            edited = list(lines)
            edited[i] = edited[i].replace(old, new, 1)
            path = Path(os.path.join(folder, "variant_%02d.py" % n))
            raw = "".join(edited).encode("ascii")
            gates(raw)
            path.write_bytes(raw)
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                p = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=30)
                check(p.returncode != 0 and b"ValueError: FAIL " in p.stderr, "surviving " + tag)
    return len(changes)


if __name__ == "__main__":
    source = Path(__file__).read_bytes()
    gates(source)
    print("rational exponent pairs=%d; kernel, chain, coercivity, IBP, lower witness: PASS" % audit())
    if sys.argv[1:] == ["--mutations"]:
        print("physical formula mutations=%d; normal and optimized rejection: PASS" % mutations(source))
    else:
        check(not sys.argv[1:], "usage")
