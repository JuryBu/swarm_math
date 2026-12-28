"""Independent exact audit. Run a fresh copy with -B -S, then -B -S -O."""
import ast
import itertools
import math
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

S = 10 ** 24
ERR = F(1, 10 ** 9)
DELTA = F(1, 1024)
ROWS = [
    (3, 8191, 13, 241, 2, (100, 22, -74, -19), 43230636, 1846404799652, 38360, 45, 90, 377),
    (5, 8190, 12, 309, 25, (-456, 500, -137, -198, -112, 423), 301941856, 15679308173280, 693840, 126, 252, 1585),
    (7, 16380, 12, 155, 25, (-481, 500, -54, 366, 45, 206, 53, 97),
     173785412, 61915098330160, 735440, 620, 1240, 3301),
]


class Failure(Exception):
    pass


def need(test, name):
    if not test:
        raise Failure(name)


def atan_box(q):
    ts = [F((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(29)]
    low = sum(ts[:28])
    return low, low + ts[28]


def pi_box():
    x, X = atan_box(5)
    y, Y = atan_box(239)
    return 16 * x - 4 * Y, 16 * X - 4 * y


def angles(t, width, parity):
    def pos(i):
        power = 2 * i + parity
        return t ** power * F(1, math.factorial(power))
    hi = sum((-1) ** i * pos(i) for i in range(9))
    return hi - pos(9) - width, hi + width


def step(N, scale):
    low, high = pi_box()
    t = low * F(1, N)
    width = (high - low) * F(1, N)
    need(0 < t < 1 and 0 < width and (2 * high) ** 2 < 40, "angle-bound")
    pair = []
    for p in (0, 1):
        lo, hi = angles(t, width, p)
        a = math.floor(scale * lo)
        need(a <= scale * lo <= scale * hi <= a + 2, "step-bracket")
        pair.append(a)
    return tuple(pair)


def rotate(x, y, c, d, scale):
    return (c * x - d * y) // scale, (d * x + c * y) // scale


def ring(w, m):
    return min(w % m, -w % m)


def orbit(s, L, N):
    den = 2 ** L - 1
    need(N % den == 0, "orbit-grid")
    cyc = [s * pow(2, i, den) % den * (N // den) for i in range(L)]
    need(len(set(cyc)) == L and (2 * cyc[-1] - cyc[0]) % N == 0, "orbit-period")
    return cyc


def runs(red, m):
    rs = set(red)
    bs = {(x + m // 2) % m for x in rs}
    need(rs.isdisjoint(bs) and (m % 2) == 0, "antipodes")
    z = sorted(rs | bs)
    seq = [x in rs for x in z]
    count = sum(a and not b for a, b in zip(seq, seq[1:] + seq[:1]))
    return z, seq, count


def spacing(z, m):
    return min(b - a for a, b in zip(z, z[1:] + [m + z[0]]))


def gap_test(red, m, n):
    R = sorted(red)
    B = [(u + m // 2) % m for u in R]
    holes = set()
    for i, (x, y) in enumerate(zip(R, R[1:] + [m + R[0]])):
        if any(0 < (v - x) % m < y - x for v in B):
            holes.add(i)
    total = 0
    for j in range(1, n + 1):
        for sel in itertools.combinations(range(len(R)), j):
            need(not holes.issubset(sel), "small-flower")
            total += 1
    return total, len(holes)


def freq(i):
    return 2 * (i // 2) + 1


def err_bound(m, coeff):
    return 8 * m * sum(abs(a) for a in coeff)


def curvature(coeff):
    return 40 * sum(abs(a) * freq(i) ** 2 for i, a in enumerate(coeff))


def waves(N, coeff):
    c, d = step(N, S)
    m = 2 * N
    need(8 * m < S, "rotation-induction")
    x, y = S, 0
    XY = []
    for j in range(m):
        XY.append((x, y))
        x, y = rotate(x, y, c, d, S)
    need((x - S) ** 2 + y ** 2 <= (8 * m) ** 2, "rotation-return")
    return [sum(a * XY[(freq(i) * j) % m][i % 2] for i, a in enumerate(coeff)) for j in range(m)]


def reward(P, dist, k, m, base, scale):
    return P + k * scale * dist // m - base


def iteration(g, Q):
    N = len(g)
    mid = []
    for i, x in enumerate(g):
        mid.extend((x, (x + g[(i + 1) % N]) // 2))
    return [max(g[i], mid[i] + Q[i], mid[i + N] + Q[i + N]) for i in range(N)]


def doubled(g, j):
    n = len(g)
    return g[j // 2] + g[((j + 1) // 2) % n]


def dual(g, j, P, base, H):
    return 2 * (P - g[j % len(g)] - base + 2 * H + 1) + doubled(g, j)


def left_side(D, m, k, dist, scale):
    return m * D + 2 * k * scale * dist


def constants(m, k, L, M, e, delta):
    h = F(1, m)
    extra = M * h * h * F(1, 8)
    away = k * (delta - h) - e - extra
    c = (delta - (L - 1) * e) * F(1, L)
    a = k - (1 + 2 * L) * e * m
    near = a - M * h * F(1, 2)
    far = (a - M * h * F(1, 8)) * F(1, 2)
    return away, c, a, near, far


def lipfactor(N, L):
    return 1 + 3 * N * L


def cover_k(n):
    return 2 * ((n - 3) // 6) + 1


def midpoint_witness(red, m, z, p):
    # Boundary coordinates on the 2*m grid: zero for red->blue and one for blue->red.
    rs = set(red)
    edges = {}
    for x, y in zip(z, z[1:] + [z[0]]):
        if (x in rs) != (y in rs):
            end = (2 * x + ((y - x) % m)) % (2 * m)
            edges[end] = int(y in rs)
    need(len(edges) == 2 * p and all(edges[(u + m) % (2 * m)] != v for u, v in edges.items()), "endpoint-pairs")
    need(len({u % m for u in edges}) == p, "distinct-jumps")
    starts = sorted(edges)
    for x in z:
        prev = [u for u in starts if u < 2 * x]
        mark = prev[-1] if prev else starts[-1]
        need(2 * x not in edges and edges[mark] == (x in rs), "midpoint-flower")


def corrections(W, N, P, G, H, Bsum):
    # In units of 1/(L*S), center real orbit residuals using the approximate orbit mean.
    L = len(W)
    partial = 0
    m = 2 * N
    qsum = sum(ring(2 * w, m) for w in W)
    qpart = 0
    qcorr = [0] * N
    for i, w in enumerate(W, 1):
        residual = L * (P[2 * w] + G[w] - G[(2 * w) % N]) - Bsum
        need(residual + 2 * L * H <= L * S * ERR, "orbit-node-enclosure")
        partial += residual
        need(abs(partial) + 2 * i * L * H <= L * L * S * ERR, "partial-enclosure")
        # q(x)=d(x,0), q Lipschitz constant 1; qcorr in units of 1/(L*m).
        qcorr[w] = qpart
        qpart += L * ring(2 * w, m) - qsum
    need(partial == qpart == 0, "cycle-closure")
    for w in W:
        need(L * ring(2 * w, m) - qsum + qcorr[w] - qcorr[(2 * w) % N] == 0, "q-orbit")
    need(2 * max(map(abs, qcorr)) <= L * L * m, "q-sup")
    need(all(abs(a - b) <= L * L * m for a, b in zip(qcorr, qcorr[1:] + qcorr[:1])), "q-slopes")


def case(row):
    n, N, L, s, k, coeff, b, maxwant, M, sep, sepR, nsub = row
    m = 2 * N
    W = orbit(s, L, N)
    R = [2 * w for w in W]
    z, word, p = runs(R, m)
    need(p == n + 2 and p % 2 == 1, "runs")
    midpoint_witness(R, m, z, p)
    need(spacing(z, m) == sep and spacing(sorted(R), m) == sepR, "spacing")
    need(F(sep, m) > 2 * DELTA and F(sepR, m) > 3 * DELTA, "balls")
    need(gap_test(R, m, n) == (nsub, p), "exhaustive-gaps")
    P = waves(N, coeff)
    H = err_bound(m, coeff)
    Bsum = sum(P[j] for j in R)
    base = Bsum // L
    lo, hi = F(Bsum - L * H, S * L), F(Bsum + L * H, S * L)
    need(F(b, 10 ** 6) < lo <= hi < F(b + 1, 10 ** 6), "average")
    d = [min(ring(j - r, m) for r in R) for j in range(m)]
    Q = [reward(u, v, k, m, base, S) for u, v in zip(P, d)]
    G = [0] * N
    for tick in range(80):
        G = iteration(G, Q)
    # Independent certificate checker: no generator midpoints or generator penalties reused.
    # Compute the distance here by walking on a triple copy of the ordered red nodes.
    red = sorted(R)
    extended = [red[-1] - m] + red + [red[0] + m]
    ix = 0
    peak = None
    loc = []
    for j in range(m):
        if extended[ix + 1] <= j:
            ix += 1
        dist = min(j - extended[ix], extended[ix + 1] - j)
        need(dist == d[j], "distance-independent")
        v = left_side(dual(G, j, P[j], base, H), m, k, dist, S)
        if peak is None or v > peak:
            peak = v
            loc = [j]
        elif v == peak:
            loc.append(j)
    need(peak == maxwant and peak <= 2 * m * S * ERR, "mesh-peak")
    corrections(W, N, P, G, H, Bsum)
    need(curvature(coeff) == M, "curvature")
    away, c, a, near, far = constants(m, k, L, M, ERR, DELTA)
    need(k > F(M, 2 * m) and away > DELTA, "away")
    expected_c = F(1953101, 26000000000) if n == 3 else F(1953103, 24000000000)
    need(c == expected_c and c > F(1, 14000), "flower-gap")
    lam = min(near, far)
    lock = lam * F(1, lipfactor(N, L))
    need(a > F(M, 2 * m) and lam > 0 and lock > 0, "locking")
    print("n={} R={} p={} subsets={} b={} H={} b0={}".format(n, len(R), p, nsub, b, H, base))
    print("B enclosure=[{},{}] peak={} first={} ties={} M={}".format(lo, hi, peak, loc[0], len(loc), M))
    print("away={} c={} a={} near={} far={} lambda={} lock={}".format(away, c, a, near, far, lam, lock))


def covers():
    N = 8191
    W = orbit(241, 13, N)
    _, base, _ = runs([2 * w for w in W], 2 * N)
    for n in range(9, 100, 2):
        k = cover_k(n)
        need(k >= 3 and k % 2 and 3 * k <= n <= 3 * k + 4 < 5 * k, "cover-orders")
        size = N * k
        K = {w + j * N for w in W for j in range(k)}
        need(len(K) == 13 * k and {2 * u % size for u in K} == K, "fiber-permutation")
        need(all(sum(u % N == w for u in K) == k for w in W), "fiber-law")
        _, word, p = runs([2 * u for u in K], 2 * size)
        need(word == base * k and p == 5 * k, "cover-word")
    print("odd covers 9..99: 46 orders; all projected fibers uniform; exact repeated cyclic words")


def probes():
    # Tiny exact oracles exercise endpoints and adverse signs before the large witnesses.
    u, v = atan_box(5)
    need(v - u == F(1, 57 * 5 ** 57), "atan-tail")
    # An independent high-precision rational inner point in the Machin enclosure.
    pl, pu = pi_box()
    ref = F(314159265358979323846264338327950288419716939937510, 10 ** 50)
    need(pl < ref < pu and pu - pl < F(1, 10 ** 39), "machin")
    for p in [0, 1]:
        w = F(1, 200)
        t = F(1, 3)
        lo, hi = angles(t, w, p)
        total = piece = t ** p
        for j in range(1, 9):
            piece *= F(-1, 9 * (2 * j + p) * (2 * j - 1 + p))
            total += piece
        last = -piece * F(1, 9 * (18 + p) * (17 + p))
        need((lo, hi) == (total + last - w, total + w), "taylor")
    need(step(8191, 10 ** 6) == (999999, 383), "step-integer")
    need(rotate(11, -7, 5, 8, 9) == (12, 5) and rotate(5, 11, 5, 8, 9) == (-7, 10), "rotation")
    need([ring(w, 10) for w in [-1, 7, 15, 20]] == [1, 3, 5, 0], "ring")
    need(orbit(3, 4, 30) == [6, 12, 24, 18], "orbit-grid-values")
    pts = [4, 8, 16, 12]
    need(runs(pts, 20)[2] == 3, "color-count")
    need(spacing([1, 7, 12, 19], 20) == 2, "wrap-gap")
    need(gap_test(pts, 20, 2) == (10, 3), "gap-oracle")
    need([freq(i) for i in range(6)] == [1, 1, 3, 3, 5, 5], "frequency")
    need(err_bound(6, (-2, 3)) == 240, "absolute-error")
    need(curvature([-2, 1, -3, 5]) == 3000, "curvature-oracle")
    need(reward(-1, 5, 2, 3, 7, 2) == -2, "reward-floor")
    g = [1, 6, -3]
    need(iteration(g, [100] * 3 + [-100] * 3) == [101, 103, 106], "first-branch")
    need(iteration(g, [-100] * 3 + [100] * 3) == [101, 97, 99], "second-branch")
    need(iteration(g, [-20] * 6) == g, "stay")
    need([doubled(g, j) for j in range(6)] == [2, 7, 12, 3, -6, -2], "exact-midpoint")
    need(dual(g, 4, 3, 7, 2) == -16, "dual-sign")
    need(left_side(-3, 10, 4, 5, 7) == 250, "dual-penalty")
    fixed = (F(3979, 2000), F(83, 1000), F(993, 100), F(913, 100), F(973, 200))
    need(constants(20, 10, 3, 32, F(1, 2000), F(1, 4)) == fixed, "off-grid")
    need(lipfactor(7, 11) == 232, "locking-factor")
    need([cover_k(n) for n in (9, 11, 13, 15)] == [3, 3, 3, 5], "odd-choice")


# Owner function, unique source substring, replacement, required semantic failure.
# Mutate executable definitions only, not expected answers, harness or print statements.
CHANGES = [
    ("atan_box", "ts[28]", "ts[27]", "atan-tail"),
    ("pi_box", "16 * x - 4 * Y", "16 * x + 4 * Y", "machin"),
    ("angles", "2 * i + parity", "2 * i", "taylor"),
    ("angles", "range(9)", "range(8)", "taylor"),
    ("angles", "pos(9) - width", "pos(9) + width", "taylor"),
    ("angles", "hi + width", "hi - width", "taylor"),
    ("step", "F(1, N)", "F(2, N)", "step-integer", "t = "),
    ("rotate", "c * x - d * y", "c * x + d * y", "rotation"),
    ("rotate", "d * x + c * y", "d * x - c * y", "rotation"),
    ("ring", "-w % m", "w % m", "ring"),
    ("orbit", "2 ** L - 1", "2 ** L + 1", "orbit-grid"),
    ("runs", "a and not b", "a != b", "color-count"),
    ("spacing", "m + z[0]", "2 * m + z[0]", "wrap-gap"),
    ("gap_test", "range(1, n + 1)", "range(1, n)", "gap-oracle"),
    ("freq", "2 * (i // 2)", "2 * i", "frequency"),
    ("err_bound", "8 * m", "7 * m", "absolute-error"),
    ("curvature", "freq(i) ** 2", "freq(i)", "curvature-oracle"),
    ("reward", "// m - base", "// m + base", "reward-floor"),
    ("iteration", "// 2", "+ 1 >> 1", "first-branch"),
    ("iteration", "mid[i + N] + Q[i + N]", "mid[i] + Q[i + N]", "second-branch"),
    ("iteration", "max(g[i],", "max(-999,", "stay"),
    ("doubled", "(j + 1) // 2", "j // 2", "exact-midpoint"),
    ("dual", "P - g[", "P + g[", "dual-sign"),
    ("dual", "2 * H + 1", "H + 1", "dual-sign"),
    ("dual", "2 * H + 1", "2 * H", "dual-sign"),
    ("left_side", "2 * k * scale", "k * scale", "dual-penalty"),
    ("constants", "h * h * F(1, 8)", "h * h * F(1, 4)", "off-grid"),
    ("constants", "delta - h", "delta + h", "off-grid"),
    ("constants", "(L - 1) * e", "L * e", "off-grid"),
    ("constants", "1 + 2 * L", "1 + L", "off-grid"),
    ("constants", "F(1, 2)", "F(1, 4)", "off-grid", "near ="),
    ("constants", "M * h * F(1, 8)", "M * h * F(1, 4)", "off-grid", "far ="),
    ("constants", "* F(1, 2)", "* F(1, 3)", "off-grid", "far ="),
    ("lipfactor", "3 * N", "2 * N", "locking-factor"),
    ("cover_k", "n - 3", "n - 1", "odd-choice"),
]


def physical():
    raw = Path(__file__).read_bytes()
    need(raw.endswith(b"\n") and b"\r" not in raw and raw.isascii(), "format")
    src = raw.decode("ascii")
    lines = src.splitlines(True)
    need(max(len(x.rstrip("\n")) for x in lines) <= 115, "line-width")
    funcs = {node.name: node for node in ast.parse(src).body if isinstance(node, ast.FunctionDef)}
    flags = ["-B", "-S"]
    level = sys.flags.optimize
    need(sys.dont_write_bytecode and sys.flags.no_site and level in (0, 1), "run-flags")
    if level:
        flags.append("-O")
    with tempfile.TemporaryDirectory() as tmp:
        dst = Path(tmp).joinpath("mutated.py")
        for owner, before, after, reason, *qualifier in CHANGES:
            fn = funcs[owner]
            hits = [j for j in range(fn.lineno - 1, fn.end_lineno)
                    if before in lines[j] and all(q in lines[j] for q in qualifier)]
            need(len(hits) == 1 and lines[hits[0]].count(before) == 1, "mutation-site:" + before)
            j = hits[0]
            clone = list(lines)
            clone[j] = lines[j].replace(before, after)
            alt = "".join(clone)
            compile(alt, str(dst), "exec")
            dst.write_bytes(alt.encode("ascii"))
            child = subprocess.run([sys.executable, *flags, str(dst), "probe", str(level)], capture_output=True)
            expected = ("FAIL " + reason + "\n").encode("ascii")
            need(child.stderr == b"" and child.stdout == expected and child.returncode == 3,
                 "mutant:{}:{}:{}".format(owner, before, child.stdout.decode(errors="replace").strip()))
    print("physical source mutations: {}/{} rejected by named semantic checks".format(len(CHANGES), len(CHANGES)))


def main():
    if len(sys.argv) > 1:
        need(sys.argv[1:] == ["probe", str(sys.flags.optimize)] and sys.flags.no_site and sys.dont_write_bytecode,
             "child-flags")
        probes()
        return
    probes()
    for row in ROWS:
        case(row)
    covers()
    physical()
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("FAIL " + str(exc))
        sys.exit(3)
