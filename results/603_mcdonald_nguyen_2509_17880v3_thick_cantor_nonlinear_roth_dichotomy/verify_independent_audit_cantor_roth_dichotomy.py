"""Independent finite falsification tests, not a formal proof of the Cantor-set theorems."""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")
if sys.version_info < (3, 9):
    raise SystemExit("Python 3.9 or later required")


class Failed(Exception):
    pass


def check(value, label):
    if not value:
        raise Failed(label)


def width(g):
    return g[1] - g[0]  # mut:01


def separation(h, gaps):
    ends = [Q(min(a - h[0], h[1] - b), width((a, b))) for a, b in gaps]  # mut:02
    pairs = [Q(k[0] - g[1], min(width(g), width(k))) for g, k in itertools.combinations(gaps, 2)]  # mut:03
    return min(ends + pairs)


def removal(h, order):
    lo, hi = h
    past = []
    score = []
    for a, b in order:
        left = max([lo] + [y for x, y in past if y <= a])
        right = min([hi] + [x for x, y in past if x >= b])
        score.append(Q(min(a - left, right - b), b - a))  # mut:04
        past.append((a, b))
    return min(score)


def barriers(h, gs, cross_ties):
    ans = []
    for a, b in gs:
        d = b - a
        walls = [w for w in gs if width(w) > d or (not cross_ties and width(w) == d)]  # mut:05
        l = max([h[0]] + [y for x, y in walls if y <= a])
        r = min([h[1]] + [x for x, y in walls if x >= b])
        ans.append(Q(min(a - l, r - b), d))  # mut:06
    return min(ans)


def finite_models():
    count = 0
    for lens in itertools.product((1, 2), repeat=7):
        knots = [0]
        for z in lens:
            knots.append(knots[-1] + z)
        gs = list(zip(knots[1:-1:2], knots[2:-1:2]))
        h = (0, knots[-1])
        exact = separation(h, gs)
        anyorder = max(removal(h, p) for p in itertools.permutations(gs))
        check(exact == anyorder == barriers(h, gs, False), "presentation versus barrier")
        greedy = sorted(gs, key=width, reverse=True)
        check(removal(h, greedy) == exact <= barriers(h, gs, True), "sorting and ties")
        count += 1
    h = (0, 61)
    gs = [(20, 30), (31, 41)]
    check(barriers(h, gs, False) == Q(1, 10) and barriers(h, gs, True) == 2, "A top gaps")
    check(barriers((25, 36), [(29, 32)], True) == Q(4, 3), "B top gap")
    # Unequal original gaps 2,3 become 6,3; the separation inequality survives.
    h = (0, 13)
    gs = [(2, 4), (7, 10)]
    def warp(x):
        return x + 2 * min(2, max(0, x - 2))  # mut:07
    imgs = [(warp(a), warp(b)) for a, b in gs]
    check(list(map(width, imgs)) == [6, 3], "order reversal")
    check(separation((0, warp(13)), imgs) >= Q(1, 3) * separation(h, gs), "secant bound")
    # Endpoint clearance excludes strict bounded containment for all grid boxes tested.
    for e, c, d, z in itertools.combinations(range(9), 4):
        thick = separation((e, z), [(c, d)])
        for g in range(e + 1, z):
            for R in range(1, 9):
                if R * thick > g - e:
                    check(not (c < g and g + R < d), "contained despite clearance")
    for t in [Q(3, 4), Q(7, 8), Q(15, 16)]:
        # Right endpoint of a short gap = 0; next forbidden gap is (1,2).
        v = 1 + t
        check(1 < v < (v + 2) * Q(1, 2) < 2, "partial entry never maximal")
    return count


def side_bounds(T, l, upper):
    theta = Q(T * l, upper)  # mut:08
    side = l * T > 1  # mut:09
    low_inv = Q(1, upper)  # mut:10
    high_inv = Q(1, l)  # mut:11
    return theta, side, low_inv, high_inv


def two_slopes(x):
    if x <= 0:
        return 2 * x  # mut:12
    return 3 * x  # mut:13


def triple(v, a):
    t = v + a  # mut:14
    return v - t, v, v + two_slopes(t)  # mut:15


def positive():
    check(side_bounds(2, 2, 3) == (Q(4, 3), True, Q(1, 3), Q(1, 2)), "distortion")
    check(not side_bounds(2, Q(1, 2), Q(3, 2))[1], "equality switches to inverse")
    for T, l, upper in itertools.product((Q(6, 5), 2, 3), (Q(1, 4), Q(1, 2), 1, 2), (Q(1, 2), 1, 2, 3, 4)):
        if 0 < l <= upper < l * T ** 2:
            theta, direct, lo, hi = side_bounds(T, l, upper)
            check(theta * T > 1 and (direct or lo * T > 1), "clearance or its reflected version")
            check(Q(hi, lo) == Q(upper, l), "inverse distortion")
    for i, j in itertools.product(range(1, 6), repeat=2):
        x, w = -Q(i, 5), Q(j, 5)
        check(Q(two_slopes(w) - two_slopes(x), w - x) == Q(2 * (-x) + 3 * w, w - x), "mixed secant")
    check(triple(-1, 2) == (-2, -1, 2), "nonzero moving center")
    y, s, t = 3, 8, 2
    reflected = (-y - t, -y, -y + s)  # mut:16
    check(reflected == (-5, -3, 5), "inverse and reflection")
    # For h(s)=sqrt(s), concavity holds even with left endpoint zero (perfect squares).
    for a, b, c in itertools.combinations(range(11), 3):
        check((b - a) * (c * c - b * b) >= (c - b) * (b * b - a * a), "left concavity")


def root_box(v, n, prec=10 ** 8):
    # Enclose v**(1/n), without noninteger powers.
    target = v.numerator * prec ** n
    low, high = 0, 1
    while high ** n * v.denominator <= target:
        high *= 2
    while high - low > 1:
        mid = (high + low) // 2
        if mid ** n * v.denominator <= target:
            low = mid
        else:
            high = mid
    return Q(low, prec), Q(high, prec)


def H_box(x, T, n):
    a, b, c = [root_box(Q(v), n) for v in (x, x + 1, x + 1 + T)]  # mut:17
    lo = Q(c[0] - b[1], b[1] - a[0])  # mut:18
    hi = Q(c[1] - b[0], b[0] - a[1])  # mut:19
    return lo, hi


def power():
    T = Q(6, 5)
    check(Q(7, 5) ** 2 < T + 1 < Q(3, 2) ** 2, "radical b")
    check(1 < T and 2 * T + 1 < Q(19, 10) ** 2, "radicals a,c")
    cert = T ** 2 * Q(Q(7, 5) + 1, Q(19, 10) + Q(3, 2))  # mut:20
    check(cert == Q(432, 425) > 1, "coarse strict lower bound")
    for n in (2, 3, 5, 8):
        previous = None
        for x in (T, T + 1, T + 3, T + 10):
            lo, hi = H_box(x, T, n)
            check(0 < lo < hi < T, "right side root enclosure")
            if previous is not None:
                check(previous < lo, "strict ratio increase")
            elif n == 2:
                check(T * lo > cert, "certified clearance")
            previous = hi


def sparse():
    m = 1024  # mut:21
    e = Q(1, 2 ** 42)  # mut:22
    D = m + 4 + (m - 1) * e  # mut:23
    r = Q(2, D)  # mut:24
    u = Q(e, D)  # mut:25
    gap = Q(1, D)  # mut:26
    cylinders = [r] + [u] * (m - 1) + [r]
    left = 0
    seen = []
    for z in cylinders:
        left += z
        if len(seen) < m:
            seen.append((left, left + gap))
            left += gap
    check(left == 1 and len(seen) == 1024, "tiling")
    check(all(width(g) == gap for g in seen), "equal primary gaps")
    check(Q(seen[1][0] - seen[0][1], gap) == Q(1, 2 ** 42), "nearby equal barriers")
    check(Q(min(seen[0][0], 1 - seen[-1][1]), gap) == 2, "outer edge")
    check(2 * r + (m - 1) * u + m * gap == 1, "mass length")
    check(0 < u < Q(1, 8192) ** 4 and u < r < Q(1, 4) ** 4, "pressure envelopes")
    weight = 2 * Q(1, 4) + (m - 1) * Q(1, 8192)  # mut:27
    check(weight == Q(5119, 8192) < 1, "majorant sum")
    for delta in (Q(1, 2), r, u, r ** 2, r * u, u ** 2):
        # Aggregate identical subtrees, using rational upper capacities for |J|^(1/4).
        todo = [(Q(1), 1, Q(1))]
        num, cap = 0, 0
        while todo:
            size, mult, major = todo.pop()
            if size <= delta:
                check(size > u * delta and size <= major ** 4, "stop and capacity")
                num += mult
                cap += mult * major
            else:
                todo.append((size * r, 2 * mult, Q(major, 4)))  # mut:28
                todo.append((size * u, (m - 1) * mult, Q(major, 8192)))  # mut:29
        check(0 < cap <= 1 and num ** 4 * u * delta <= 1, "finite frontier")
        if delta == Q(1, 2):
            check(num == 1025 and cap == weight, "first frontier")
    return m


def ratio(a, b, c, p):
    return Q(c - b, (b - a) ** p)  # mut:30


def osc(j, delta):
    return (2 * j + 2 * j ** 2) * delta  # mut:31


def images():
    check(osc(3, Q(1, 8)) == 3, "slice constant")
    check(1 - 3 * Q(1, 4) == Q(1, 4), "net cover exponent")
    pts = list(itertools.combinations([Q(i, 6) for i in range(7)], 3))
    for a, b, c in pts:
        for p in (1, 2, 3):
            lam = Q(3, 2)
            target = lam ** (1 - p) * ratio(a, b, c, p)  # mut:32
            check(ratio(lam * a, lam * b, lam * c, p) == target, "power rescaling")
        for A, B, C in pts:
            j = 6
            d = max(abs(a - A), abs(b - B), abs(c - C))
            check(abs(ratio(a, b, c, 1) - ratio(A, B, C, 1)) <= osc(j, d), "slice oscillation")
    check(ratio(0, 2, 10, 2) == 2, "scaled power forbidden value")


def run():
    models = finite_models()
    positive()
    power()
    count = sparse()
    images()
    print("PASS | %d finite gap models | %d-gap construction | exact bounds and slices" % (models, count))


# Each pair changes one marked computation (not its oracle), in a physical .py file.
EDITS = [
    ("g[1] - g[0]", "g[1] + g[0]"),
    ("min(a - h[0], h[1] - b)", "max(a - h[0], h[1] - b)"),
    ("min(width(g), width(k))", "max(width(g), width(k))"),
    ("min(a - left, right - b)", "max(a - left, right - b)"),
    ("not cross_ties", "cross_ties"),
    ("min(a - l, r - b)", "max(a - l, r - b)"),
    ("2 * min", "3 * min"),
    ("T * l", "l"),
    ("T > 1", "T >= 1"),
    ("Q(1, upper)", "Q(upper, 1)"),
    ("Q(1, l)", "Q(l, 1)"),
    ("2 * x", "3 * x"),
    ("3 * x", "2 * x"),
    ("v + a", "a - v"),
    ("v + two_slopes(t)", "v - two_slopes(t)"),
    ("-y + s", "-y - s"),
    ("x + 1 + T", "x + 1 + 2 * T"),
    ("c[0] - b[1]", "c[1] - b[0] + 1"),
    ("c[1] - b[0]", "c[0] - b[1] - 1"),
    ("T ** 2", "T ** 3"),
    ("1024", "1023"),
    ("2 ** 42", "2 ** 41"),
    ("m + 4", "m + 3"),
    ("Q(2, D)", "Q(3, D)"),
    ("Q(e, D)", "Q(2 * e, D)"),
    ("Q(1, D)", "Q(2, D)"),
    ("(m - 1)", "(m + 1)"),
    ("2 * mult", "3 * mult"),
    ("(m - 1) * mult", "(m - 2) * mult"),
    ("c - b", "c - a"),
    ("2 * j ** 2", "j ** 2"),
    ("1 - p", "p - 1"),
]


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as tmp:
        for n, (old, new) in enumerate(EDITS, 1):
            marker = "# mut:%02d" % n
            ids = [i for i, row in enumerate(lines) if row.rstrip().endswith(marker)]
            check(len(ids) == 1, "marker missing or duplicated")
            i = ids[0]
            altered = lines[:]
            check(altered[i].count(old) == 1, "nonunique source change")
            altered[i] = altered[i].replace(old, new)
            code = "".join(altered)
            ast.parse(code)
            f = Path(tmp, "mutant_%02d.py" % n)
            f.write_bytes(code.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            child = subprocess.run([sys.executable] + flags + [str(f)], capture_output=True, timeout=40)
            check(child.returncode == 23 and child.stdout.startswith(b"REJECT | ") and not child.stderr,
                  "survivor or infrastructure failure %02d" % n)
            print("KILL %02d | %s" % (n, child.stdout.decode("ascii").strip()[9:]))
    print("PASS | %d physical one-line computational mutants rejected" % len(EDITS))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            run()
        else:
            raise SystemExit("usage: audit_verify_v2.py [--mutate]")
    except Failed as exc:
        print("REJECT | " + str(exc))
        raise SystemExit(23)
