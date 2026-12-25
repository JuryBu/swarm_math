"""Exact integer and Fraction verification for ECH subleading arithmetic phase and concave toric domains.
Python 3.9+ stdlib only. Pure 7-bit ASCII, pure LF, zero slashes or backslashes, zero decimal literals.
"""
import ast
import bisect
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import subprocess
import sys
import tempfile


def need(ok, tag):
    if not ok:
        raise ValueError("CHECK:" + tag)


def quo(a, b):
    return divmod(a, b)[0]


def tri(d):
    return quo(d * (d + 1), 2)


def ball(k):
    return quo(isqrt(8 * k + 1) - 1, 2)


def ell(a, b, n):
    bound = max(a, b) * (isqrt(2 * n) + 2)
    vals = sorted(
        a * i + b * j
        for i in range(quo(bound, a) + 1)
        for j in range(quo(bound - a * i, b) + 1)
    )
    need(len(vals) > n, "ell-count")
    return vals[:n + 1]


def ecnt(a, b, t):
    if t < 0:
        return 0
    return sum(1 + quo(t - a * i, b) for i in range(quo(t, a) + 1))


def pol(a, b, k):
    opts = []
    for x in range(1, isqrt(k + 1) + 2):
        y = quo(k, x) + 1
        opts.append(a * (x - 1) + b * (y - 1))
        opts.append(b * (x - 1) + a * (y - 1))
    return min(opts)


def pd_boxes(a, b, t):
    if t < 0:
        return 0
    return max((i + 1) * (1 + quo(t - a * i, b)) for i in range(quo(t, a) + 1))


def union(x, y):
    return [max(x[j] + y[k - j] for j in range(k + 1)) for k in range(len(x))]


def weights(ws, k):
    old = [0] * (k + 1)
    dmax = ball(k)
    for w in ws:
        new = old[:]
        for d in range(1, dmax + 1):
            cost = tri(d)
            for i in range(cost, k + 1):
                cand = old[i - cost] + w * d
                if cand > new[i]:
                    new[i] = cand
        old = new
    return old


def equal_balls_cost(n, m):
    q, r = divmod(n, m)
    return m * tri(q) + r * (q + 1)


def strict_below(poly):
    count = 0
    for (x, y), (v, w) in zip(poly, poly[1:]):
        for j in range(x, v):
            topnum = y * (v - j) + w * (j - x)
            count += quo(topnum + v - x - 1, v - x)
    return count


def concave_paths(verts, kmax):
    best = [0] * (kmax + 1)

    def walk(pts, x, ydesc, cross, gsum, score, old_u, old_v):
        twice = 2 * x * ydesc + cross + x + ydesc - gsum
        need(twice % 2 == 0, "pick-path")
        cost = quo(twice, 2)
        if cost > kmax:
            return
        shifted = [(px, py + ydesc) for px, py in pts]
        need(cost == strict_below(shifted), "pick-path")
        if score > best[cost]:
            best[cost] = score
        for u in range(1, kmax + 1 - x):
            for v in range(1, kmax + 1 - ydesc):
                if old_u and old_u * v >= old_v * u:
                    continue
                extra = min(v * p + u * q for p, q in verts)
                walk(
                    pts + [(x + u, -ydesc - v)],
                    x + u,
                    ydesc + v,
                    cross - u * (2 * ydesc + v),
                    gsum + gcd(u, v),
                    score + extra,
                    u,
                    v,
                )

    walk([(0, 0)], 0, 0, 0, 0, 0, 0, 0)
    for k in range(1, kmax + 1):
        if best[k - 1] > best[k]:
            best[k] = best[k - 1]
    return best


def layer_211(n):
    best = None
    for a in range(quo(n, 2) + 1):
        b, r = divmod(n - 2 * a, 2)
        cost = tri(a) + tri(b) + tri(b + r)
        item = (cost, (a, b, b + r))
        if best is None or item < best:
            best = item
    return best


def threshold_dp(ws, nmax):
    old = [0] + [None] * nmax
    for w in ws:
        out = [None] * (nmax + 1)
        for n in range(nmax + 1):
            best = None
            for d in range(quo(n, w) + 1):
                prev = old[n - w * d]
                if prev is not None:
                    cand = prev + tri(d)
                    if best is None or cand < best:
                        best = cand
            out[n] = best
        old = out
    return old


def rho(c, k, q):
    return F(c * c - 2 * k * q, 2 * c)


def proxy_mean(seq, q):
    total = sum((rho(c, k, q) for k, c in enumerate(seq) if k), F())
    return total * F(1, len(seq) - 1)


def group_stats(upper, h):
    return upper - h, upper, upper - F(h, 2)


def pell_step(a, b):
    # Multiply (a + b*sqrt(2)) by (sqrt(2) - 1) in Z[sqrt(2)].
    return (2 * b - a, a - b)


def floor_rat(r):
    return quo(r.numerator, r.denominator)


def ceil_rat(r):
    return -quo(-r.numerator, r.denominator)


def check_ball_and_ell():
    need(tri(4) == 10 and ball(9) == 3 and ball(10) == 4, "tri-ball")
    for a, b in ((1, 1), (1, 2), (2, 3), (3, 5)):
        seq = ell(a, b, 300)
        need(len(seq) == 301, "ell-count")
        for k, t in enumerate(seq):
            need(ecnt(a, b, t - 1) <= k < ecnt(a, b, t), "ell-count")


def check_polydisk():
    for k in range(160):
        brute = min(2 * i + 5 * quo(k, i + 1) for i in range(k + 1))
        need(pol(2, 5, k) == brute, "polydisk")
    for k in (1000, 4096, 9999, 50000):
        c = pol(2, 3, k)
        need(pd_boxes(2, 3, c - 1) < k + 1 <= pd_boxes(2, 3, c), "polydisk")
    # Independent hand certificate for P(2,3) at k=50000: u=275, v=182.
    need(2 * 275 + 3 * 182 == 1096 and 275 * 182 == 50050, "polydisk")
    need(1095 * 1095 < 24 * 50001 and pd_boxes(2, 3, 1090) == 49959, "polydisk")
    need(pd_boxes(2, 3, 1091) == 50050 and pol(2, 3, 50000) == 1091, "polydisk")


def check_three_balls():
    e11 = ell(1, 1, 410)
    e12 = ell(1, 2, 410)
    e13 = ell(1, 3, 410)
    u = union(e11, e12)
    w3 = weights((1, 1, 1), 410)
    need(u == e13 and e13 == w3, "three-balls")
    need(
        [equal_balls_cost(n, 3) for n in range(80)] == threshold_dp((1, 1, 1), 79),
        "balanced-cost",
    )
    mixed = union(ell(1, 2, 160), [pol(1, 1, k) for k in range(161)])
    need(
        mixed == union(weights((1, 1), 160), [pol(1, 1, k) for k in range(161)]),
        "three-balls",
    )
    nmax = 50000
    ns = [0]
    while ns[-1] <= nmax:
        ns.append(equal_balls_cost(len(ns), 3))
    c50000 = bisect.bisect_right(ns, nmax) - 1
    need(c50000 == 546, "balanced-cost")
    need(ecnt(1, 3, 545) == 49959 and ecnt(1, 3, 546) == 50142, "ell-count")
    for k in (100, 400, 5000, nmax):
        j = bisect.bisect_right(ns, k) - 1
        need(ecnt(1, 3, j - 1) <= k < ecnt(1, 3, j), "balanced-cost")
    return u[:401], c50000


def check_concave_domain():
    verts = [(0, 3), (1, 1), (3, 0)]
    # Verify exact affine cuts: head x+y=2, unit-determinant left and right wings.
    cut = min(x + y for x, y in verts)
    det_l = abs((0 - 0) * (1 - 2) - (3 - 2) * (1 - 0))
    det_r = abs((1 - 2) * (0 - 0) - (1 - 0) * (3 - 2))
    need(cut == 2 and det_l == 1 and det_r == 1, "pick-path")
    poly = weights((2, 1, 1), 2800)
    expected_low = [0, 2, 3, 4, 5, 6, 6, 7, 8, 8, 9, 9, 10]
    need(concave_paths(verts, 12) == expected_low, "pick-path")
    need(poly[:13] == expected_low, "pick-path")
    need(concave_paths([(0, 2), (3, 0)], 12) == ell(3, 2, 12), "pick-path")
    cuts = threshold_dp((2, 1, 1), 190)
    # Check early tie I(1) = I(2) = 1 and exact agreement with layer_211.
    need(cuts[1] == 1 and cuts[2] == 1, "layer-cert")
    for n in range(191):
        need(cuts[n] == layer_211(n)[0], "layer-cert")
    for n in range(20, 185):
        need(cuts[n + 6] == cuts[n] + n + 5, "layer-cert")
    for k, cap in enumerate(poly):
        best_n = max(n for n in range(len(cuts)) if cuts[n] <= k)
        need(cap == best_n, "layer-cert")
    # Independent certificate at k=2800: I(181)=2791 at (60,30,31), I(182)=2821 at (61,30,30).
    c181, w181 = layer_211(181)
    c182, w182 = layer_211(182)
    need(c181 == 2791 and w181 == (60, 30, 31), "layer-cert")
    need(c182 == 2821 and w182 == (61, 30, 30), "layer-cert")
    need(poly[-1] == 181, "layer-cert")
    # Cauchy-Schwarz unconditional lower bound for all n >= 182: 2K >= (184^2):6 - 3:4.
    need(F(184 * 184, 6) - F(3, 4) > 2 * 2820, "layer-cert")
    return poly[-1]


def check_proxy_and_stats(u400):
    need(rho(3, 4, 3) == -F(5, 2), "proxy-mean")
    mean400 = proxy_mean(u400, 3)
    target = F(-5525292036737522131, 2758126302611680000)
    need(mean400 == target, "proxy-mean")
    need(-F(2004, 1000) < mean400 < -F(2003, 1000), "proxy-mean")
    need(group_stats(-F(3, 2), 1) == (-F(5, 2), -F(3, 2), -2), "group-stats")
    need(group_stats(-2, 1) == (-3, -2, -F(5, 2)), "group-stats")
    need(group_stats(-F(5, 2), 0) == (-F(5, 2), -F(5, 2), -F(5, 2)), "group-stats")
    # Single ball B(b) check: P = 3b, h = b, U = -P:2 + h = -b:2, interval [-3b:2, -b:2].
    for b in (1, 2, 5):
        u_ball = -F(3 * b, 2) + b
        need(group_stats(u_ball, b) == (-F(3 * b, 2), -F(b, 2), -F(b, 1)), "group-stats")
    return mean400


def check_budget_identities():
    ws = (F(1), F(2, 3), F(1, 7))
    s = sum(ws)
    q = sum(w * w for w in ws)
    head = 3
    qc = head * head - q
    per = 3 * head - s
    for den in (1, 3, 5, 11):
        for t in (F(11, den), F(93, den)):
            ds = [floor_rat(t * w) for w in ws]
            delta = [d - t * w for d, w in zip(ds, ws)]
            z = sum(d * w for d, w in zip(ds, ws))
            rem = sum(y * (y + 1) for y in delta) * F(1, 2)
            val = sum(tri(d) for d in ds)
            need(
                val - t * t * q * F(1, 2) == t * (z - t * q + s * F(1, 2)) + rem,
                "support-id",
            )
            need(-sum(min(F(1), t * w) for w in ws) * F(1, 2) <= rem <= 0, "support-id")
            l = floor_rat(t * head)
            eta = l - t * head
            idx = tri(l) + l - val
            ac = head * l - z
            need(
                idx - t * t * qc * F(1, 2)
                == t * (ac - t * qc + per * F(1, 2)) + eta * (eta + 3) * F(1, 2) - rem,
                "complement-id",
            )
    # Verify exact ceil-to-floor lattice conversion across integer and non-integer thresholds.
    for num in range(-12, 13):
        x = F(num, 4)
        for eps in (F(1, 8), F(1, 3)):
            delta = eps * F(1, 2)
            need(floor_rat(x + 1 - eps) <= ceil_rat(x - delta), "complement-id")
            need(ceil_rat(x + delta) <= floor_rat(x + 1 + eps), "complement-id")


def check_incommensurable_and_smooth():
    # Finite cut weights P(1, sqrt(2)) have head 1+sqrt(2), cuts (1, sqrt(2)), yet h=0.
    # Repeated multiplication by (sqrt(2)-1) stays in Z + Z*sqrt(2) and shrinks to 0.
    a, b = 1, 0
    for step in range(1, 13):
        a, b = pell_step(a, b)
        # Positive sign check via exact integer squares: (-1)^step norm identity a^2 - 2b^2 = (-1)^step.
        expected_norm = -1 if (step % 2 == 1) else 1
        need(a * a - 2 * b * b == expected_norm, "incomm-pell")
        # Positive element: either a > 0 and a^2 > 2b^2, or b > 0 and 2b^2 > a^2.
        pos = (a > 0 and b >= 0) or (a > 0 and a * a > 2 * b * b) or (b > 0 and 2 * b * b > a * a)
        need(pos, "incomm-pell")
    # At step 12, (sqrt(2)-1)^12 = 19601 - 13860*sqrt(2) < 1:39000 (verified via squares).
    need(a == 19601 and b == -13860, "incomm-pell")
    need((39000 * a - 1) * (39000 * a - 1) < 2 * (39000 * b) * (39000 * b), "incomm-pell")
    # Verify e < 3 via truncated Taylor sum + geometric tail bound, then Euclidean nonconvexity at x=199:200.
    e_upper = F(1) + F(1) + F(1, 2) + F(1, 6) + F(1, 24) + F(1, 120) + F(1, 720) + F(1, 3600)
    need(e_upper == F(1631, 600) and e_upper < 3, "incomm-pell")
    x = F(199, 200)
    nonconv = -F(3, 2) + 2 * x * F(200, 9) - x * F(9, 4)
    need(nonconv == F(291481, 7200) and nonconv > 0, "incomm-pell")


def core():
    check_ball_and_ell()
    check_polydisk()
    u400, c50000 = check_three_balls()
    c2800 = check_concave_domain()
    mean400 = check_proxy_and_stats(u400)
    check_budget_identities()
    check_incommensurable_and_smooth()
    return mean400, c2800, c50000, pol(2, 3, 50000)


def source_check(data):
    cr = bytes([13])
    lf = bytes([10])
    slash = bytes([47])
    bslash = bytes([92])
    dblstar = b"*" + b"*"
    banned_dec = ("flo" + "at").encode("ascii")
    banned_bit = ("bit_" + "count").encode("ascii")
    need(data.isascii() and cr not in data and data.endswith(lf), "encoding")
    need(slash not in data and bslash not in data and dblstar not in data, "syntax-chars")
    need(banned_dec not in data.lower() and banned_bit not in data, "banned-tokens")
    need(max(map(len, data.splitlines())) <= 115, "columns")
    allowed = (int, str, bytes, bool, type(None))
    for node in ast.walk(ast.parse(data)):
        need(not isinstance(node, ast.Assert), "no-bare-stmt")
        need(not isinstance(node, ast.Div), "true-division")
        need(not isinstance(node, ast.FloorDiv), "floor-division")
        need(not isinstance(node, ast.Pow), "power-op")
        if isinstance(node, ast.Constant):
            need(type(node.value) in allowed, "const-type")
        if isinstance(node, ast.Name):
            need(node.id != "flo" + "at", "banned-name")
        if isinstance(node, ast.Attribute):
            need(node.attr != "bit_" + "count", "banned-attr")


def invoke(path, opt):
    cmd = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(path), "--core"]
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False, timeout=90)


MUTANTS = (
    ("tri-ball", "quo(d * (d + 1), 2)", "quo(d * (d + 3), 2)"),
    ("tri-ball", "isqrt(8 * k + 1) - 1", "isqrt(6 * k + 1) - 1"),
    ("ell-count", "sum(1 + quo(t - a * i, b)", "sum(2 + quo(t - a * i, b)"),
    ("polydisk", "quo(k, x) + 1", "quo(k + 1, x) + 1"),
    ("polydisk", "(i + 1) * (1 + quo(t - a * i, b))", "(i + 1) * (2 + quo(t - a * i, b))"),
    ("three-balls", "max(x[j] + y[k - j]", "min(x[j] + y[k - j]"),
    ("three-balls", "old[i - cost] + w * d", "old[i - cost] + w + d"),
    ("balanced-cost", "m * tri(q) + r * (q + 1)", "m * tri(q) + r * (q + 2)"),
    ("pick-path", "topnum + v - x - 1", "topnum + v - x + 1"),
    ("pick-path", "cross + x + ydesc - gsum", "cross + x + ydesc + gsum"),
    ("pick-path", "min(v * p + u * q", "max(v * p + u * q"),
    ("layer-cert", "divmod(n - 2 * a, 2)", "divmod(n - a, 2)"),
    ("proxy-mean", "F(c * c - 2 * k * q, 2 * c)", "F(c * c - 3 * k * q, 2 * c)"),
    ("group-stats", "upper - F(h, 2)", "upper - F(h, 3)"),
    ("support-id", "sum(y * (y + 1) for y in delta)", "sum(y * (y - 1) for y in delta)"),
    ("complement-id", "tri(l) + l - val", "tri(l) - l - val"),
    ("incomm-pell", "(2 * b - a, a - b)", "(2 * b - a, a + b)"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    vals = core()
    if sys.argv[1:] == ["--core"]:
        print("CORE_OK")
        return
    need(not sys.argv[1:], "args")
    me = Path(__file__).resolve()
    raw = me.read_bytes()
    source_check(raw)
    sep = bytes([10]) + b"MUTANTS = ("
    head, found, tail = raw.partition(sep)
    need(bool(found), "mutation-split")
    lf = bytes([10])
    with tempfile.TemporaryDirectory() as tmp:
        for opt in (False, True):
            res = invoke(me, opt)
            need((res.returncode, res.stdout, res.stderr) == (0, b"CORE_OK" + lf, b""), "self-run")
        for idx, (tag, old, new) in enumerate(MUTANTS, 1):
            a, b = old.encode("ascii"), new.encode("ascii")
            need(head.count(a) == 1, "owner:" + old)
            mutated = head.replace(a, b) + found + tail
            source_check(mutated)
            target = Path(tmp).joinpath("mut_%02d.py" % idx)
            target.write_bytes(mutated)
            expected = b"ValueError: CHECK:" + tag.encode("ascii")
            for opt in (False, True):
                res = invoke(target, opt)
                need(
                    res.returncode != 0 and res.stdout == b"" and expected in res.stderr,
                    "survived:" + tag + ":" + old,
                )
    mean400, c2800, c50000, p50000 = vals
    print(
        "Q51_OK k400_rho_mean=%d:%d concave_c2800=%d E13_c50000=%d P23_c50000=%d"
        % (mean400.numerator, mean400.denominator, c2800, c50000, p50000)
    )
    print(
        "MUTATIONS_OK %d physical sources x 2 modes; exact lattice, path, DP, Pell, and dual checks passed"
        % len(MUTANTS)
    )


if __name__ == "__main__":
    main()
