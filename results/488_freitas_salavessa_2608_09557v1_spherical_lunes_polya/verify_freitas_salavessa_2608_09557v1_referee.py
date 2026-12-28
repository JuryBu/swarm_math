"""Blind integer and interval checks; run with CPython 3.9 -B -S, optionally -O."""
import ast
import functools
import math
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
D = 10 ** 40
memo = functools.lru_cache(None)


def ck(ok, reason):
    if not ok:
        raise ValueError("CHECK: " + reason)


def ceildiv(a, b):
    return -((-a) // b)


def num(a, b=1):
    return (a * D // b, ceildiv(a * D, b))


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def mul(a, b):
    vals = [x * y for x in a for y in b]
    return (min(vals) // D, ceildiv(max(vals), D))


def by(a, k):
    ck(k > 0, "division by positive integer")
    return (a[0] // k, ceildiv(a[1], k))


def inv(a):
    ck(a[0] > 0, "positive reciprocal")
    return (D * D // a[1], ceildiv(D * D, a[0]))


def quo(a, b):
    return mul(a, inv(b))


def root(a):
    low = math.isqrt(D * a[0])
    up = math.isqrt(D * a[1])
    return (low, up + int(up * up < D * a[1]))


def inside(a, b):
    return b[0] < a[0] <= a[1] < b[1]


def decimal(i, places):
    den = 10 ** places
    sign = "-" if i < 0 else ""
    i = abs(i)
    return sign + str(i // den) + "." + str(i % den).zfill(places)


def disp(a, places):
    grid = D // (10 ** places)
    return (decimal(a[0] // grid, places), decimal(ceildiv(a[1], grid), places))


ONE = num(1)
ZERO = num(0)
QTR = num(1, 4)
HALF = num(1, 2)


def smalllog(a):
    # 2 atanh(v), 55 terms. For t in [1,2], tail < 3*(1/3)^111 < 1 mesh unit.
    v = quo(sub(a, ONE), add(a, ONE))
    vv = mul(v, v)
    s = ZERO
    for k in range(54, -1, -1):
        s = add(num(1, 2 * k + 1), mul(vv, s))
    lo, hi = mul(num(2), mul(v, s))
    return (lo, hi + 1)


LOG2 = smalllog(num(2))


@memo
def pointlog(x):
    ck(x > 0, "positive log")
    k = 0
    while x < D:
        x *= 2
        k -= 1
    while k >= 0 and x > D * (2 << k):
        k += 1
    # If k < 0, the multiplication loop already normalized the sample.
    a = by((x, x), 1 << max(k, 0))
    return add(smalllog(a), mul(num(k), LOG2))


def logi(a):
    return (pointlog(a[0])[0], pointlog(a[1])[1])


def exppos(a):
    # Divide by eight before Taylor. 0<=a<=4, so omitted tail < 2*(1/2)^37/37! < 1 ulp.
    ck(0 <= a[0] <= a[1] <= 4 * D, "exp range")
    t = by(a, 8)
    w = ONE
    for k in range(36, 0, -1):
        w = add(ONE, by(mul(t, w), k))
    w = (w[0], w[1] + 1)
    for j in range(3):
        w = mul(w, w)
    return w


def ep(x):
    return exppos((x, x)) if x >= 0 else inv(exppos((-x, -x)))


def expi(a):
    return (ep(a[0])[0], ep(a[1])[1])


@memo
def integ(s):
    a = add(s, ONE)
    t = ZERO if s == ZERO else mul(s, logi(s))
    return sub(sub(mul(a, logi(a)), t), ONE)


@memo
def zed(s):
    return expi(mul(num(2), integ(s)))


@memo
def ell(s):
    return logi(add(ONE, inv(s)))


def pot(z, l):
    w = mul(z, l)
    return sub(sub(mul(w, w), z), QTR)


def sign(a, b, pos):
    z, l = (zed(a), ell(b)) if pos else (zed(b), ell(a))
    w = pot(z, l)
    return w[0] > 0 if pos else w[1] < 0


def leaves(a, b, pos, depth=0):
    if sign(a, b, pos):
        return 1
    ck(depth < 16, "bisection depth")
    m = by(add(a, b), 2)
    return leaves(a, m, pos, depth + 1) + leaves(m, b, pos, depth + 1)


def contact():
    a, b = num(18, 1000), num(24, 1000)
    early = num(1, 1000)
    ck(zed(ZERO)[0] > num(1, 8)[1] and ell(early)[0] > 6 * D, "near-zero sign")
    ck(pot(num(1, 8), num(6))[0] > 0, "near-zero comparison")
    ck(mul(num(2), mul(ell(a), ell(a)))[1] < inv(mul(b, add(ONE, b)))[0], "strict concavity")
    m = leaves(early, a, True)
    t = leaves(b, num(3, 5), False)
    ck((m, t) == (4, 22), "sign leaves")
    lo = num(210010725183835, 10 ** 16)
    hi = num(210010725183836, 10 ** 16)
    ck(sign(lo, lo, True) and sign(hi, hi, False), "contact endpoints")
    # Tighten root bracket independently before enclosing secondary constants.
    for k in range(44):
        mid = by(add(lo, hi), 2)
        if sign(mid, mid, True):
            lo = mid
        elif sign(mid, mid, False):
            hi = mid
        else:
            break
    u = (lo[0], hi[1])
    z = (zed(lo)[0], zed(hi)[1])
    c = sub(sub(root(add(QTR, z)), HALF), u)
    ck(inside(c, (num(124039982751141, 10 ** 15)[0], num(124039982751142, 10 ** 15)[1])), "slope")
    ck(quo(ONE, mul(num(8), add(HALF, num(3, 5))))[1] < c[0], "Jensen tail")
    l = ell(u)
    ac = add(sub(logi(c), by(logi(mul(u, add(ONE, u))), 2)), by(inv(add(ONE, add(c, u))), 2))
    il, al = inv(l), quo(ac, l)
    ck(inside(il, (num(25, 100)[0], num(26, 100)[1])), "log coefficient")
    ck(inside(al, (num(6, 100)[0], num(8, 100)[1])), "centering constant")
    bp = by(add(inv(add(c, u)), inv(add(ONE, add(c, u)))), 2)
    ck(bp[0] <= l[1] and l[0] <= bp[1], "derivative agreement")
    return u, c, il, al


def cutoff(n, p):
    return max(1, ceildiv(n * n, 4 * (p - 1)))


def count(n, p, k):
    return sum(math.comb(j + n - 1, n - 1) for j in range(k - p, -1, -p))


def eig(n, k):
    return k * (k + n - 1)


def discriminant(n, p, k, order):
    return eig(n, k) ** n - (math.factorial(n) * p * order) ** 2


def finite():
    pairs, degrees, multi, passing, minima = 0, 0, 0, 0, []
    for n in range(3, 41):
        winners = []
        for p in range(2, n):
            pairs += 1
            t = cutoff(n, p)
            ck((t - 1) * 4 * (p - 1) < n * n <= t * 4 * (p - 1), "cutoff exact")
            data = [0] * p
            bad = []
            for k in range(p, p + t):
                value = data[k - p] + math.comb(k - p + n - 1, n - 1)
                data.append(value)
                ck(value == count(n, p, k), "independent block count")
                if discriminant(n, p, k, value) < 0:
                    bad.append(k)
                degrees += 1
                multi += int(k >= 2 * p)
            if not bad:
                winners.append(p)
                passing += 1
            if (n, p) in ((24, 4), (32, 5)):
                want = [5] if n == 24 else [5, 6, 7]
                ck(bad == want, "failure degrees")
                ck(min(data[k] for k in range(t, t + p)) >= 0 and max(bad) < t, "clean residue bases")
            if (n, p) == (24, 4):
                orders = [j for j in range(data[4] + 1, data[5] + 1) if discriminant(n, p, 5, j) < 0]
                ck(data[5] == 24 and orders == [23, 24], "failure orders")
        want = 2 + sum(n >= k for k in (9, 17, 24, 32, 40))
        ck(winners == list(range(want, n)), "finite thresholds")
        minima.append(winners[0])
    return pairs, degrees, multi, passing, minima


def drift():
    ans = []
    for n, p, want in ((100, 12, 1), (250, 31, 4), (500, 62, 9), (1000, 124, 20)):
        a, b, ties = 0, 1, []
        for r in range(p):
            k = p + r
            t = math.comb(n - 1 + r, r) ** 2
            ck(t == count(n, p, k) ** 2, "first-block multiplicity")
            v = eig(n, k) ** n
            cmpval = t * b - a * v
            if cmpval > 0:
                a, b, ties = t, v, [r]
            elif cmpval == 0:
                ties.append(r)
        ck(ties == [want], "unique first-block drift")
        ck((p * math.factorial(n)) ** 2 * a > b, "strict drift failure")
        ans.append(ties[0])
    return ans


def edge(u, c):
    ck(c[0] > num(1, 9)[1] and u[1] < num(22, 1000)[0], "simple constants")
    ck(ell(num(11, 1000))[1] < 5 * D, "alternative witness derivative")
    ck(inv(add(ONE, add(c, u)))[0] > num(4, 5)[1], "alternative witness slope")
    necessary, compact, automatic = 0, 0, 0
    for n in list(range(3, 101)) + [200, 499, 1000]:
        ln = logi(num(4 * n))
        threshold = add(add(mul(c, num(n)), mul(num(20), ln)), ONE)
        ck(ln[1] <= mul(num(2), root(num(n)))[0], "floor allowance")
        ck(mul(num(4), ln)[0] > add(num(2), logi(num(4 * n * n)))[1], "strict sufficiency")
        ck(num(n, 2 * (n - 1))[1] < D, "Weyl log bound")
        # s=0 endpoint tested by logs of the exact factorial, not by logging zero.
        sn = sub(logi(num(math.factorial(n - 1))), mul(num(n - 1), logi(num(n))))
        ck(sn[0] >= -n * D and sn[1] <= add(num(1 - n), logi(num(n)))[0], "zero rectangles")
        p0 = ceildiv(threshold[1], D)
        ck(p0 == ceildiv(threshold[0], D), "unambiguous integral threshold")
        if p0 >= n - 1:
            automatic += 1
        if n <= 30:
            ck(p0 >= n - 1, "small dimensions delegated to D")
        if p0 < n - 1:
            for p in range(p0, n - 1):
                t = cutoff(n, p)
                ck(t <= 3 * n and t + p < 4 * n, "compact upper endpoint")
                ck(5 * (2 * D + logi(num(4 * n * n))[1]) < p * D - n * c[1], "strict log slack")
                compact += 1
        r = ceildiv(n * u[1], D)
        ck(r == ceildiv(n * u[0], D), "unambiguous witness rounding")
        for p in range(2, (n * c[0] - D) // D + 1):
            ck(p * D + r * D <= n * (c[0] + u[0]) and n + r < p * n, "necessity strictness")
            ck(discriminant(n, p, p + r, count(n, p, p + r)) < 0, "necessity witness")
            necessary += 1
    return necessary, compact, automatic


def tailgrid():
    samples = 0
    for n in range(3, 31):
        for p in sorted({2, 3, n - 1}):
            for delta in (0, 1, p, 2 * p):
                r = cutoff(n, p) + delta
                h, hp = eig(n, r), 2 * r + n - 1
                bracket2 = (n - 4) * hp ** 2 + 12 * h
                ck(hp ** 2 - 4 * h == (n - 1) ** 2 and bracket2 > 0, "third derivative")
                if n == 3:
                    ck(bracket2 == 8 * h - 4, "exceptional dimension three")
                if n == 4:
                    ck(bracket2 == 12 * h, "dimension four")
                v = (2 * r + p) * (2 * r + p + 2 * n - 2)
                gap = 4 * (p - 1) * r + p * (p + 2 * n - 2) - n * n
                ck(v - (2 * r + n) ** 2 == gap > 0, "midpoint shift")
                dw = sub(root(num(eig(n, r + p) ** n)), root(num(h ** n)))
                mid = by(mul(num(n * p * (hp + p)), root(num(v ** (n - 2)))), 2 ** (n - 1))
                gain = by(mul(num(n * p), root(num(v ** (n - 1)))), 2 ** (n - 1))
                target = math.factorial(n) * p * (count(n, p, r + p) - count(n, p, r))
                ck(target == n * p * math.prod(range(r + 1, r + n)), "exact tail increment")
                ck(dw[0] >= mid[1] and mid[0] >= gain[1] and gain[0] > target * D, "midpoint chain")
                samples += 1
    for n in (3, 4, 7, 29):
        for s in (num(1, 1000), num(1, 2), num(4), num(10)):
            sn = ZERO
            for i in range(1, n):
                sn = add(sn, logi(add(s, num(i, n))))
            ni = mul(num(n), integ(s))
            ck(sub(ni, logi(add(ONE, s)))[1] < sn[0], "positive lower rectangles")
            ck(sn[1] < add(add(ni, ONE), logi(num(n)))[0], "positive upper rectangles")
    return samples


def micro():
    ck(num(-1, 3) == ((-D) // 3, -(D // 3)), "negative bounds")
    ck(add((2, 5), (7, 13)) == (9, 18), "addition")
    ck(sub((2, 5), (7, 13)) == (-11, -2), "subtraction")
    ck(mul((-D, 2 * D), (-3 * D, D)) == (-6 * D, 3 * D), "all product corners")
    ck(by((3, 7), 2) == (1, 4), "scalar division")
    ck(inv((2 * D, 4 * D)) == (D // 4, D // 2), "interval reciprocal")
    ck(root((3 * D, 4 * D + 1)) == (math.isqrt(3 * D * D), 2 * D + 1), "sqrt endpoints")
    ck(inside(LOG2, (num(69314, 10 ** 5)[0], num(69315, 10 ** 5)[1])), "log2")
    ck(inside(logi(num(1, 8)), (-2080 * D // 1000, -2079 * D // 1000)), "binary range reduction")
    ck(inside(logi(num(17)), (2833 * D // 1000, 2834 * D // 1000)), "positive range reduction")
    ck(inside(expi(ONE), (2718 * D // 1000, 2719 * D // 1000)), "positive exponential")
    ck(inside(expi(num(-1)), (367 * D // 1000, 368 * D // 1000)), "reciprocal exponential")
    ck(integ(ZERO)[0] <= -D <= integ(ZERO)[1], "improper integral")
    ck(inside(integ(ONE), (386 * D // 1000, 387 * D // 1000)), "integral at one")
    ck(cutoff(24, 4) == 48 and cutoff(3, 2) == 3, "two exact ceilings")
    ck(count(3, 2, 0) == 0 and count(3, 2, 6) == 22, "multiblock control")
    ck(eig(24, 5) == 140, "quadratic eigenvalue")
    ck(discriminant(3, 2, 2, 1) == 368, "squared comparison")


def checks():
    micro()
    u, c, il, al = contact()
    print("contact signs: 4 positive leaves, 22 negative leaves")
    for name, item in zip(("u", "c", "1/L", "A/L"), (u, c, il, al)):
        print(name, *disp(item, 23))
    pairs, deg, multi, passing, minima = finite()
    ck((pairs, deg, multi, passing) == (741, 21927, 15070, 658), "grid counts")
    print("exact grid: pairs=%d degrees=%d multiblock=%d passing_pairs=%d" % (pairs, deg, multi, passing))
    print("p_min(n=3..40):", *minima)
    print("failures: (24,4): K=5 k=23,24; (32,5): K=5,6,7")
    print("unique first-block maximizers:", *drift())
    print("tail midpoint chains:", tailgrid(), "; positive rectangle samples: 16")
    print("Theorem 1 edge grid: necessary,compact,automatic =", *edge(u, c))


# Mutation records (original expression, replacement). Each is applied only to executable lines above.
MUT = [
    ("-((-a) // b)", "a // b"),
    ("a * D // b, ceildiv", "abs(a) * D // b, ceildiv"),
    ("a[0] + b[0]", "a[0] - b[0]"),
    ("a[1] + b[1]", "a[1] + b[0]"),
    ("a[0] - b[1]", "a[0] - b[0]"),
    ("a[1] - b[0]", "a[1] - b[1]"),
    ("min(vals) // D", "max(vals) // D"),
    ("ceildiv(max(vals), D)", "ceildiv(min(vals), D)"),
    ("a[0] // k, ceildiv", "ceildiv(a[0], k), ceildiv"),
    ("ceildiv(a[1], k)", "a[1] // k"),
    ("D * D // a[1]", "D * D // a[0]"),
    ("ceildiv(D * D, a[0])", "ceildiv(D * D, a[1])"),
    ("math.isqrt(D * a[0])", "math.isqrt(D * a[1])"),
    ("int(up * up < D * a[1])", "int(up * up > D * a[1])"),
    ("sub(a, ONE), add(a, ONE)", "sub(a, ONE), add(a, num(2))"),
    ("vv = mul(v, v)", "vv = mul(v, HALF)"),
    ("num(1, 2 * k + 1)", "num(1, 2 * k + 2)"),
    ("mul(num(2), mul(v, s))", "mul(num(3), mul(v, s))"),
    ("        k -= 1", "        k -= 2"),
    ("1 << max(k, 0)", "2 << max(k, 0)"),
    ("t = by(a, 8)", "t = by(a, 4)"),
    ("by(mul(t, w), k)", "by(mul(t, w), k + 1)"),
    ("for j in range(3):", "for j in range(2):"),
    ("else inv(exppos((-x, -x)))", "else exppos((-x, -x))"),
    ("mul(s, logi(s))", "mul(s, logi(a))"),
    ("sub(sub(mul(a, logi(a)), t), ONE)", "add(sub(mul(a, logi(a)), t), ONE)"),
    ("num(2), integ(s)", "num(1), integ(s)"),
    ("logi(add(ONE, inv(s)))", "logi(add(num(2), inv(s)))"),
    ("sub(sub(mul(w, w), z), QTR)", "add(sub(mul(w, w), z), QTR)"),
    ("zed(a), ell(b)", "zed(b), ell(b)"),
    ("zed(b), ell(a)", "zed(b), ell(b)"),
    ("sub(root(add(QTR, z)), HALF)", "sub(root(add(QTR, z)), QTR)"),
    ("by(inv(add(ONE, add(c, u))), 2)", "by(inv(add(ONE, add(c, u))), 3)"),
    ("4 * (p - 1)))", "4 * p))"),
    ("range(k - p, -1, -p)", "range(k - p, 0, -p)"),
    ("math.comb(j + n - 1, n - 1)", "math.comb(j + n - 1, n - 2)"),
    ("return k * (k + n - 1)", "return k * (k + n)"),
    ("eig(n, k) ** n -", "eig(n, k) ** (n - 1) -"),
    ("math.factorial(n) * p * order", "math.factorial(n - 1) * p * order"),
    ("k - p + n - 1, n - 1", "k - p + n, n - 1"),
    ("int(k >= 2 * p)", "int(k >= p)"),
    ("n - 1 + r, r", "n + r, r"),
    ("t * b - a * v", "t * v - a * b"),
    ("p + r, count(n, p, p + r)", "p + r, count(n, p, p)"),
    ("(n - 4) * hp ** 2", "(n - 3) * hp ** 2"),
    ("p + 2 * n - 2) - n * n", "p + 2 * n - 1) - n * n"),
    ("num(n * p * (hp + p))", "num(2 * n * p * (hp + p))"),
    ("num(v ** (n - 1))", "num(v ** n)"),
]


def sourcecheck(src):
    ck(src.isascii() and "\r" not in src and src.endswith("\n"), "ASCII LF")
    ck(not src.startswith("#!") and max(map(len, src.splitlines())) <= 115, "layout")
    for node in ast.walk(ast.parse(src)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "AST division or assertion")
        ck(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float literal")
        ck(not isinstance(node, ast.Attribute) or node.attr != "write_text", "text writer")


def mutation(src):
    body, sep, tail = src.partition("# Mutation records")
    ck(bool(sep), "mutation boundary")
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(MUT, 1):
            ck(body.count(old) == 1, "nonunique mutation: " + old)
            alt = body.replace(old, new) + sep + tail
            fl = Path(td).joinpath("mut_%02d.py" % i)
            fl.write_bytes(alt.encode("ascii"))
            signatures = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(fl), "--worker"]
                run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
                last = run.stderr.splitlines()[-1:]
                ck(run.returncode == 1 and last and last[0].startswith(b"ValueError: CHECK:"),
                   "surviving or invalid mutant %d" % i)
                signatures.append(last[0])
            ck(signatures[0] == signatures[1], "mutation rejected differently between modes")
    print("physical source mutations: %d/%d rejected in EACH mode" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    source = Path(__file__).read_bytes().decode("ascii")
    sourcecheck(source)
    checks()
    if "--worker" not in sys.argv:
        mutation(source)
        print("PASS")
