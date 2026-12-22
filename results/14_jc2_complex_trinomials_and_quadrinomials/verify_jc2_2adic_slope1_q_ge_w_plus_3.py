"""Exact finite regression tests for the two arithmetic arguments in jc2_slope1."""
import ast
import hashlib
import sys
from fractions import Fraction
from pathlib import Path


def need(test, why):
    if not test:
        raise ValueError(why)


def inv(a, m):
    x, y, u, v = a, m, 1, 0
    while y:
        q = x // y
        x, y, u, v = y, x - q * y, v, u - q * v
    need(x == 1, "unit required")
    return u % m


def power(x):
    return x > 0 and not x & (x - 1)


def val(x):
    if isinstance(x, Fraction):
        return val(x.numerator) - val(x.denominator)
    need(x != 0, "valuation of zero")
    return (x & -x).bit_length() - 1


def threshold(n):
    return n // 4 + 1


def conv(f, g, i):
    return sum(f[j] * g[i - j] for j in range(max(0, i - len(g) + 1), min(i + 1, len(f))))


def original(T, m):
    H = [0]
    for i in range(1, len(T)):
        b = (i - 1) * conv(H, H, i) + 3 * (i == 1) - 3 * T[i]
        b += 6 * conv(T, H, i) - 3 * conv(T, T, i)
        H.append((b * inv(2 * i - 1, m)) % m)
    H[0] = m - 1
    return H


def affine(c, b, y, m):
    v = [0]
    for i in range(1, len(y)):
        rhs = (2 + i) * conv(c, y, i) + y[i]
        rhs += 6 * conv(b, v, i) - 2 * (1 - i) * conv(c, v, i)
        v.append(rhs * inv(2 * i - 1, m) % m)
    return v


def test_affine():
    checks = 0
    m = 1024
    for q in range(5, 20):
        for bbits in (0, 2, 12, 30):
            b = [((bbits >> i) & 1) for i in range(2 * q)]
            c = original(b, m)
            for shape in (1, 3, 5, 14, 15):
                y = [0] * (2 * q)
                for j in range(4):
                    y[q + j] = (shape >> j) & 1
                a = original([x + z for x, z in zip(b, y)], m)
                v = affine(c, b, y, m)
                for i in range(2 * q):
                    need((a[i] - c[i] - y[i] - 2 * v[i]) % m == 0, "linear jet")
                    need((v[i] - y[i] - (i % 2) * conv(c, y, i)) % 2 == 0, "second jet")
                    checks += 1
    return checks


def mul(a, b):
    c = 0
    while a:
        bit = a & -a
        c ^= b << (bit.bit_length() - 1)
        a ^= bit
    return c


def clock_poly(n):
    return sum(1 << i for i in range(2, n + 1) if power(i))


def pole_layers(q, w, low, r):
    d = q + w
    mask = (1 << (d + 1)) - 1
    sm = clock_poly(2 * q - 1) ^ low
    product = mul(r, sm)
    b = product & mask
    r1 = sum(r & (1 << i) for i in range(1, d + 1, 4))
    r3 = r ^ r1
    if r1:
        need((mul(r, r1) ^ mul(r3, r1)) == mul(r1, r1), "mod four split")
        need(mul(b, b) != mul(r, r1), "square top")
    else:
        need(product % (1 << (2 * q)) != 0, "first surviving shift")
    k = sm % (1 << q)
    need(k.bit_length() - 1 > w, "low multiplier")
    need(mul(k, r).bit_length() - 1 > d, "critical degree")
    return (b, r1, k)


def classes(r4, odd, j, F):
    # Scale all valuations by four. For r>1/2 and a nonempty even part,
    # the Gauss norm of U would have to attain 1/2-r.
    bound = min(0, 4 - r4)
    if r4 > 2 and not odd:
        return (2 - r4, bound)
    if 2 < r4 < 4 and odd:
        return (r4 - 4, 0 if F & (1 << j) else 1)
    return (0, bound)


def test_classes():
    done = 0
    for r in (3, 4, 5, 6, 8, 13, 20):
        for j in (8, 16, 32):
            exact, lower = classes(r, False, j, 1 << j)
            need(exact < lower and 2 * exact == 4 - 2 * r, "even valuation")
            if r < 4:
                need(classes(r, True, j, 1 << j)[0] < 0 < 4 - r, "odd factor valuation")
                for a in (1, 5, 13):
                    prod = mul(a << 7, a << 8)
                    need((prod & (1 << j)) == 0, "odd product cannot be a dyadic monomial")
            done += 1
    for d in range(6, 85):
        j = 1 << d.bit_length()
        cp = 1 | 2 | clock_poly(d)
        need((mul(cp, cp) ^ cp ^ 2) == 1 << j, "next dyadic")
        for r in (2, 5, 16, 32, 43):
            e = sum(r & (1 << i) for i in range(0, r.bit_length(), 2))
            if mul(r, e) == 1 << j:
                need(r == 1 << (j // 2), "monomial factorization")
        done += 1
    return done


def ring(x, y):
    return x[0] * y[0] + 2 * x[1] * y[1], x[1] * y[0] + x[0] * y[1]


def critical_one(r, ke, j):
    r1 = sum(r & (1 << i) for i in range(1, r.bit_length(), 4))
    b = mul(r, ke)
    odd = mul(r, ke) ^ b
    even = (1 << j) ^ mul(b, b) ^ mul(r, r1)
    return b, odd, even


def test_one():
    total = 0
    for q in range(5, 30):
        for w in range(1, q - 1):
            d = q + w
            j = 1 << d.bit_length()
            inds = list(range(q + (not q % 2), min(q + 10, d + 1), 2))
            for bits in range(1, 1 << len(inds)):
                r = sum(1 << i for h, i in enumerate(inds) if (bits >> h) & 1)
                ke = clock_poly(q - 1)
                b, o, e = critical_one(r, ke, j)
                r1 = sum(1 << i for i in inds if i % 4 == 1 and (r >> i) & 1)
                full = (1 << j) ^ b ^ mul(b, b) ^ mul(r, ke ^ r1)
                need(not o and e == full and e != 0, "critical pole full identity")
                need(b == mul(ke, r), "odd high identity")
                total += 1
    return total


def boundary_row(q, d, seed):
    k = 2 * q + 2
    e, c, ke, ko = [], [], [], []
    for i in range(d + 1):
        a = (seed * (1 + i) * (q + 1) + 3 * i * i) % 7
        e.append((2 * a + (i == q), a + 1) if i % 2 == 0 else (0, 0))
        c.append((2 * a + (i == 0 or power(i)), 2 * a))
        ke.append((2 * a + (i == q), 1 - a) if i % 2 == 0 else (0, 0))
        ko.append((2 * a + (i == q + 1), 2 * a) if i % 2 else (0, 0))
    coeff = [0, 0]
    for i in range(k - d, d + 1):
        j = k - i
        blocks = ((1 + j, e, e), (-3, c, c), (-6, ke, ke), (-6, ko, ko))
        for h, f, g in blocks:
            x, y = ring(f[i], g[j])
            coeff[0] += h * x
            coeff[1] += h * y
    return coeff


def test_boundary():
    cnt = 0
    for q in (8, 16, 32, 64, 128, 256):
        for d in (q + 1, q + 2, q + q // 2, 2 * q - 1):
            for seed in (0, 1, 3, 8):
                x, y = boundary_row(q, d, seed)
                need(x % 4 == 2 and y % 2 == 0, "obstructing theta coefficient")
                cnt += 1
    return cnt


def shift(q, w):
    j = 1 << (q - 1).bit_length()
    d = q + w
    if j > d:
        return 0, 0
    s = 2
    while s <= d - j:
        s *= 2
    need(d < j + s < 2 * q and s < q and not power(j + s), "critical shift")
    need([i for i in range(1, q) if power(i) and power(j + s - i)] == [s], "missing large digit")
    return j, s


def test_poles():
    cases = 0
    digest = hashlib.sha256()
    for w in range(1, 9):
        for ell in range(4):
            for q in range(2 * max(w + ell, 4) + 1, 2 * max(w + ell, 4) + 9):
                d = q + w
                shift(q, max(w + ell, 4))
                odd = [i for i in range(q, d + 1) if i % 2]
                for bits in range(1, 1 << len(odd)):
                    r = sum(1 << i for j, i in enumerate(odd) if (bits >> j) & 1)
                    low = sum(1 << i for i in range(2, ell + 1, 2))
                    a = pole_layers(q, w, low, r)
                    sm = (clock_poly(2 * q - 1) ^ low)
                    slow = sum((sum((sm >> (k - i)) & 1 for i in odd if i <= k and (r >> i) & 1) % 2) << k for k in range(d + 1))
                    need(a[0] == slow, "odd projection")
                    need(a[1] == sum(1 << i for i in odd if (r >> i) & 1 and (i + 1) % 4 == 2), "odd derivative")
                    digest.update(("%s;" % (a,)).encode("ascii"))
                    cases += 1
    for w in range(2, 64):
        for q in range(2 * w + 1, 3 * w + 1):
            j, s = shift(q, w)
            if j:
                need(s == max(2, 1 << (q + w - j).bit_length()), "strict shift")
    return cases, digest.hexdigest()


def top(s, sign):
    h = 1 + sign * 2 * s
    d = 6 * s * s - 1
    m = 3 * h * (h - 1)
    u = [Fraction(1, h)]
    for i in (1, 2):
        z = sum(u[j] * u[i - j] for j in range(1, i))
        z = (1 - 2 * d + i) * z - 6 * u[-1] + 6 * (i == 1) + 3 * (i == 2)
        u.append(z * Fraction(h, 2 * (m - i)))
    return u


def forced(D, Y, N, m):
    z = [0, 0]
    for n in range(2, N + 1):
        a = 3 * (3 - D * D) * (n == 2)
        a += (6 * (n - 1) - 3 * D * (n - 2)) * z[n - 1]
        a += (n - 1) * conv(z, z, n)
        a += -3 * Y[n] + 6 * (3 - 2 * D) * Y[n - 1]
        a += 6 * conv(Y, z, n) - 3 * conv(Y, Y, n)
        z.append(a * inv(2 * n - 1, m) % m)
    return z


def clear_original(D, Y, z, m):
    N = len(z) - 1
    p = [-2, 6 - 3 * D] + [2 * x for x in z[2:]]
    t = [2 * x for x in Y]
    t[1] = D
    for n in range(N + 1):
        e = (1 - n) * conv(p, p, n) + 2 * p[n] - 12 * (n == 1)
        e += -6 * conv(t, p, n) + 3 * conv(t, t, n) - 6 * t[n]
        need(not e % m, "cleared original equation")


def test_forcing():
    N = 189
    m = 1 << 72
    cnt = 0
    for d in (23, 53, 95, 149):
        for D in (1, 5, 19, -3):
            for deeper in (0, 2):
                y = [0] * (N + 1)
                y[d] = (3 << (threshold(d) + deeper + (d % 4 != 1)))
                y[d - 1] = 5 << (threshold(d - 1) + 1)
                z = forced(D, y, N, m)
                clear_original(D, y, z, m)
                for i in range(2, N + 1):
                    e = threshold(i)
                    need(z[i] % (1 << e) == 0, "clock floor")
                    bit = ((z[i] >> e) & 1)
                    want = power(e) ^ (i == d and d % 4 == 1 and not deeper)
                    need(bit == want, "clock bit")
                    cnt += 1
    return cnt


def test_budget():
    checks = 0
    for s in range(2, 55):
        d = 6 * s * s - 1
        k = d + 2
        for sign in (-1, 1):
            u = top(s, sign)
            need(val(u[0]) == 0 and val(u[1]) >= 1 and val(u[2]) == -1 - val(3 * (1 + sign * 2 * s) * (sign * 2 * s) - 2), "top valuations")
            T = [Fraction(1), Fraction(1)]
            pp = u + [Fraction(0)]
            for j in range(3):
                e = (1 - 2 * d + j) * conv(pp, pp, j) - 6 * conv(T, pp, j) + 3 * conv(T, T, j)
                need(e == 0, "true reversed equation")
            for lam in (-5, -2, -1):
                for a in (-57, -3, 90):
                    tmin = min(-1 + lam, a + d * lam)
                    pmin = min(2 + 6 * lam, a + d * lam + val(u[2]))
                    need(pmin < tmin and 2 * pmin < lam, "weighted norm")
            i = 2
            L = (1 - k) * u[0] - 3
            M = (1 - k) * u[1] - 3
            D = 5
            h2 = 3 - D * D
            h3 = Fraction((12 - 3 * D) * h2, 5)
            for z in (2, 4, 6):
                need(val(L * h2 + z * M * h3) == 1, "high bracket")
                a = Fraction(7, 19)
                c = {2: h2, 3: h3, 4: 7, d - 2: 11, d - 3: 13}
                p = dict(c)
                p.update({d: a * u[0], d - 1: a * z * u[1]})
                t = {d: a, d - 1: a * z}
                ep = (1 - k) * sum(v * p.get(k - j, 0) for j, v in p.items()) - 6 * sum(v * p.get(k - j, 0) for j, v in t.items())
                rhs = (1 - k) * sum(v * c.get(k - j, 0) for j, v in c.items()) + 2 * a * (L * h2 + z * M * h3)
                need(ep == rhs, "high coefficient identity")
            floor = k // 4 + val(d + 1)
            need(floor >= threshold(d) + (d % 4 != 1), "surplus")
            need(threshold(d - 2) - val(u[2]) > threshold(d - 1), "unit z")
            for j in range(4, min(k - 3, 21)):
                need(threshold(j) + threshold(k - j) >= k // 4 + 1, "product budget")
            checks += 1
    return checks


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    p = Path(__file__).read_bytes()
    need(not p.startswith(b"\xef\xbb\xbf") and b"\r" not in p and max(map(len, p.splitlines())) <= 240, "source hygiene")
    src = p.decode("utf-8")
    tree = ast.parse(src)
    for n in ast.walk(tree):
        need(not isinstance(n, (ast.Assert, ast.Div)), "division or assertion")
        need(type(n).__name__ != "Match" and getattr(n, "attr", "") != "bit_count", "new API")
        need(not isinstance(n, ast.Constant) or not isinstance(n.value, float), "float literal")
        need(not isinstance(n, ast.BinOp) or not (isinstance(n.op, ast.Pow) and isinstance(n.right, ast.UnaryOp)), "negative exponent")
    print("jc2_slope1 affine coefficients:", test_affine())
    print("jc2_slope1 valuation classes:", test_classes())
    print("jc2_slope1 dyadic boundary lifts:", test_boundary())
    print("jc2_slope1 monomial critical tests:", test_one())
    count, digest = test_poles()
    print("jc2_slope1 residual polynomial cases:", count, digest)
    print("jc2_slope1 rational top branches:", test_budget(), "forced clock coefficients:", test_forcing())
    changes = [
        ("(2 + i) * conv(c, y, i)", "(1 + i) * conv(c, y, i)", "test_affine"),
        ("+ y[i]\n", "- y[i]\n", "test_affine"),
        ("6 * conv(b, v, i)", "4 * conv(b, v, i)", "test_affine"),
        ("2 * (1 - i) * conv(c, v, i)", "2 * (2 - i) * conv(c, v, i)", "test_affine"),
        ("c ^= b <<", "c |= b <<", "test_poles"),
        ("product & mask", "product & (mask >> 1)", "test_poles"),
        ("range(1, d + 1, 4)", "range(3, d + 1, 4)", "test_poles"),
        ("min(0, 4 - r4)", "min(0, 2 - r4)", "test_classes"),
        ("2 - r4, bound", "3 - r4, bound", "test_classes"),
        ("r4 - 4, 0 if", "4 - r4, 0 if", "test_classes"),
        ("cp = 1 | 2 | clock_poly(d)", "cp = 1 | clock_poly(d)", "test_classes"),
        ("range(1, r.bit_length(), 4)", "range(3, r.bit_length(), 4)", "test_one"),
        ("(1 << j) ^ mul(b, b) ^ mul(r, r1)", "(1 << j) ^ mul(b, b) ^ r1", "test_one"),
        ("odd = mul(r, ke) ^ b", "odd = mul(r, ke) | b", "test_one"),
        ("k = 2 * q + 2", "k = 2 * q + 4", "test_boundary"),
        ("i == q + 1), 2 * a", "i == q + 3), 2 * a", "test_boundary"),
        ("(-6, ko, ko)", "(-4, ko, ko)", "test_boundary"),
        ("(-3, c, c)", "(-3, ko, ko)", "test_boundary"),
        ("s <= d - j", "s < d - j", "test_poles"),
        ("1 << (q - 1).bit_length()", "1 << (q - 2).bit_length()", "test_poles"),
        ("1 - 2 * d + i", "2 - 2 * d + i", "test_budget"),
        ("2 * (m - i)", "2 * (m + i)", "test_budget"),
        ("2 + 6 * lam", "2 - 6 * lam", "test_budget"),
        ("d * lam + val(u[2])", "d * lam - val(u[2])", "test_budget"),
        ("(1 - k) * u[0] - 3", "(2 - k) * u[0] - 3", "test_budget"),
        ("(1 - k) * u[1] - 3", "(2 - k) * u[1] - 3", "test_budget"),
        ("k // 4 + val(d + 1)", "k // 4 - val(d + 1)", "test_budget"),
        ("6 * (3 - 2 * D) * Y[n - 1]", "6 * (3 - D) * Y[n - 1]", "test_forcing"),
        ("-3 * Y[n]", "3 * Y[n]", "test_forcing"),
        ("6 * conv(Y, z, n)", "3 * conv(Y, z, n)", "test_forcing"),
        ("3 * conv(Y, Y, n)", "2 * conv(Y, Y, n)", "test_forcing"),
        ("3 * D * (n - 2)", "3 * D * (n - 1)", "test_forcing"),
        ("return n // 4 + 1", "return n // 4 + 2", "test_forcing"),
    ]
    core = src.split("def main():")[0]
    for old, new, fn in changes:
        need(core.count(old) == 1, "mutation locator: " + old)
        env = {}
        exec(compile(core.replace(old, new), "jc2_slope1_mutant", "exec"), env)
        try:
            env[fn]()
        except (ValueError, ArithmeticError):
            continue
        raise ValueError("surviving source mutation: " + old)
    print("jc2_slope1 genuine source mutations rejected:", len(changes))
    print("PASS jc2_slope1 single GGV slice")


if __name__ == "__main__":
    main()
