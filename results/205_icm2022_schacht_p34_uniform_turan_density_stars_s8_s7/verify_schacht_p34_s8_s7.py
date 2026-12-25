from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from itertools import product
from operator import truediv as div
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run, PIPE
import sys

Z, O, HALF, QUARTER = Q(0), Q(1), Q(1, 2), Q(1, 4)
SCALE = 1 << 30
ROOT = ((Z, O),) * 4


def need(value, label):
    if not value:
        raise ValueError(label)


@lru_cache(None)
def constants(n):
    r = Q(n - 1, n)
    h = r - HALF
    L = Q(n * n - 3 * n + 3, n * n)
    A = Q(n - 2, 2 * n * n * n)
    B = 4 * A
    G = Q(3 * (2 * n - 3), n * n)
    return r, h, L, A, B, G


@lru_cache(None)
def f(a, b):
    return a * b - (a + b) * HALF


@lru_cache(None)
def g(m):
    if m >= QUARTER:
        return -QUARTER
    scaled = divmod(m.numerator * SCALE * SCALE, m.denominator)[0]
    return m - Q(isqrt(scaled), SCALE)


def corner(lo, hi, a, b):
    return max(f(lo, a), f(lo, b), f(hi, a), f(hi, b))


def side(hi, lo2, hi2, m):
    low = div(m, hi2) if hi2 else Z
    value = corner(low, hi, lo2, hi2)
    if hi2 <= HALF:
        return min(value, g(m))
    return value


def bend(h, i, j, p):
    return 4 * h * h >= (1 - i) * (2 - j - p) + 2 * h * (1 - i)


def lower(A, B, G, i, j, p, q):
    return div(A, 1 - i) + div(A, 1 - j) + div(B, 2 - j - p) + div(B, 2 - i - q) - G


def label(n, box):
    (i, I), (j, J), (p, P), (q, T) = box
    r, h, L, A, B, G = constants(n)
    U, V, W = min(r, I * P), I * J, min(r, J * T)
    D = U + V + W - 3 * L
    if D < 0:
        return "E"
    m, b, d = max(Z, U - D), max(Z, V - D), max(Z, W - D)
    gb = g(b)
    if min(i, j, p, q) >= HALF and f(i, j) >= gb and bend(h, i, j, p) and bend(h, j, i, q):
        return "T"
    mid = max(gb, corner(i, I, j, J))
    full = side(I, p, P, m) + mid + side(J, q, T, d)
    if full <= lower(A, B, G, i, j, p, q):
        return "N"
    return ""


def halves(box, d):
    axis = d % 4
    lo, hi = box[axis]
    mid = (lo + hi) * HALF
    left = box[:axis] + ((lo, mid),) + box[axis + 1:]
    right = box[:axis] + ((mid, hi),) + box[axis + 1:]
    return left, right


def tree(n, box=ROOT, depth=0):
    tag = label(n, box)
    if tag:
        return tag
    need(depth < 60, ("unclosed", n, box))
    left, right = halves(box, depth)
    return ["S", tree(n, left, depth + 1), tree(n, right, depth + 1)]


def stats(t, d=0):
    if isinstance(t, str):
        return (1, d)
    a, b = (stats(s, d + 1) for s in t[1:])
    return (a[0] + b[0], max(a[1], b[1]))



def audit_leaf(n, box, tag):
    (i, I), (j, J), (p, P), (q, T) = box
    r = 1 - Q(1, n)
    ell = 1 - 3 * r * (1 - r)
    caps = (min(I * P, r), I * J, min(J * T, r))
    if tag == "E":
        return sum(caps) < 3 * ell
    floor = tuple(max(0, 3 * ell - sum(caps[t] for t in range(3) if t != k)) for k in range(3))
    h = Q(n - 2, 2 * n)

    def flat(x, y):
        return (x - HALF) * (y - HALF) - QUARTER

    def lift(m):
        if 4 * m >= 1:
            return Q(-1, 4)
        # Eagerly coerce zero before reading its denominator.
        m = Q(m)
        den = m.denominator * SCALE
        root = isqrt(m.numerator * m.denominator * SCALE * SCALE)
        return m - Q(root, den)

    if tag == "T":
        small = min(i, j, p, q) < Q(1, 2)
        lhs = 4 * h * h
        c1 = (1 - i) * (2 * h + 2 - j - p)
        c2 = (1 - j) * (2 * h + 2 - i - q)
        return not small and flat(i, j) >= lift(floor[1]) and lhs >= max(c1, c2)
    if tag != "N":
        return False
    tops = []
    for top, base, end, minimum in ((I, p, P, floor[0]), (J, q, T, floor[2])):
        if end == 0 and minimum > 0:
            return True
        low = Q(minimum, end) if end else 0
        if low > top:
            return True
        bound = max(flat(*pair) for pair in product((low, top), (base, end)))
        if end + end <= 1:
            bound = min(bound, lift(minimum))
        tops.append(bound)
    tops.append(max([lift(floor[1])] + [flat(x, y) for x in (i, I) for y in (j, J)]))
    den = (1 - i, 1 - j, 2 - y0(box), 2 - i - q)
    if min(den) <= 0:
        return False
    rec = sum(Q(k, z) for k, z in zip((1, 1, 4, 4), den))
    # Multiply by a positive common factor instead of evaluating R.
    return 2 * n * n * n * (sum(tops) + Q(6 * n - 9, n * n)) <= (n - 2) * rec


def y0(box):
    return box[1][0] + box[2][0]


def replay(n, cert):
    stack = [(cert, tuple((0, 1, 1) for _ in range(4)), 0)]
    counts = dict.fromkeys("ENT", 0)
    volume = Q(0)
    inner = 0
    maxdepth = 0
    while stack:
        node, raw, depth = stack.pop()
        if isinstance(node, list):
            need(len(node) == 3 and node[0] == "S", "bad fork")
            a = depth % 4
            u, v, b = raw[a]
            for child, ends in zip(node[1:], ((2 * u, u + v), (u + v, 2 * v))):
                nxt = list(raw)
                nxt[a] = (ends[0], ends[1], b + b)
                stack.append((child, tuple(nxt), depth + 1))
            inner += 1
        else:
            box = tuple((Q(a, c), Q(b, c)) for a, b, c in raw)
            need(audit_leaf(n, box, node), ("bad leaf", n, box, node))
            counts[node] += 1
            vol = Q(1)
            for lo, hi in box:
                need(0 <= lo < hi <= 1, "bad endpoints")
                vol *= hi - lo
            volume += vol
            maxdepth = max(maxdepth, depth)
    need(volume == 1 and sum(counts.values()) == inner + 1, "bad partition")
    return tuple(counts[k] for k in "ENT"), inner, maxdepth


def old():
    x, y, s, t = Q(6, 7), Q(1, 5), Q(1), Q(1, 4)
    sigma = Q(2, 49)
    need(min(x * s, x * y, y * t) >= sigma, "old domain")
    edge = sigma - f(x, y)
    need(edge > 0 and edge * edge > sigma, "old middle branch")
    r, h, L, A, B, G = constants(7)
    gap0 = lower(A, B, G, x, y, s, t) - f(x, s) - f(div(sigma, t), t) - sigma
    need(gap0 == Q(-1193, 3430) and gap0 * gap0 > sigma, "old gap")
    need(min(r, x * s) + x * y + min(r, y * t) < 3 * L, "old point not local")


def identity(n):
    r, h, L, A, B, G = constants(n)
    need(1 + n * (2 * A + B) - G == L, "constant")
    for x, y, s, t in product((Q(0), Q(1, 3), r), (Q(2, 5), r), (r, Q(1)), (Q(1), r)):
        u, v, H, J = x - r, y - r, y + s - 2 * r, x + t - 2 * r
        d = (1 - x, 1 - y, 2 - y - s, 2 - x - t)
        rhs = h * sum(Q(a * a, b) for a, b in zip((u, v, H, J), d)) - u * H - v * J + u * v
        lhs = lower(A, B, G, x, y, s, t) - f(x, s) - f(x, y) - f(y, t)
        need(lhs == rhs, "quadratic")


def sample_checks():
    for n in (6, 7):
        identity(n)
        r, h, L, A, B, G = constants(n)
        for i, j, p in product((Q(0), Q(1, 5), Q(1, 2), r), repeat=3):
            want = 4 * h * h - (1 - i) * (2 - j - p) >= 2 * h * (1 - i)
            need(bend(h, i, j, p) == want, "square")
    need(f(Q(2, 3), Q(3, 5)) == Q(-7, 30), "kernel value")
    for m in (Q(0), Q(3, 100), Q(1, 8), Q(1, 4), Q(1, 2)):
        bound = g(m)
        if m >= QUARTER:
            need(bound == Q(-1, 4), "saturated")
        else:
            q = (m - bound) * SCALE
            need(q >= 0 and q.denominator == 1, "floor lattice")
            need(q * q <= m * SCALE * SCALE < (q + 1) * (q + 1), "floor root")
    cells = ((Q(1, 10), Q(3, 5)), (Q(1, 8), Q(1, 2)), (Q(2, 3), Q(3, 4)))
    for (lo, hi), (a, b) in product(cells, repeat=2):
        data = [(x - HALF) * (y - HALF) - QUARTER for x in (lo, hi) for y in (a, b)]
        need(corner(lo, hi, a, b) == max(data), "corners")
        minimum = lo * b
        alt = min(max(data), g(minimum)) if b <= HALF else max(data)
        need(side(hi, a, b, minimum) == alt, "side domain")
    need(side(Q(1), Q(0), Q(0), Q(0)) == 0, "zero endpoint")
    for dep in range(8):
        left, right = halves(ROOT, dep)
        expected = tuple((0, HALF) if a == dep % 4 else (0, 1) for a in range(4))
        expected2 = tuple((HALF, 1) if a == dep % 4 else (0, 1) for a in range(4))
        need(left == expected and right == expected2, "child partition")
    old()


def tree_probe():
    # A small independent catalogue of certified boxes, including all leaf types.
    fixtures = (
        (6, 0, 0, ""), (6, 2, 0, "E"), (6, 7, 94, "N"), (6, 7, 102, "N"), (6, 6, 63, "T"),
        (7, 1, 0, "E"), (7, 9, 439, "N"), (7, 10, 831, "N"), (7, 9, 493, "T"), (7, 1, 1, ""),
    )
    for n, depth, index, want in fixtures:
        raw = [[Q(0), Q(1)] for a in range(4)]
        for d in range(depth):
            a = d % 4
            mid = sum(raw[a]) * Q(1, 2)
            bit = (index >> (depth - 1 - d)) & 1
            raw[a][1 - bit] = mid
        box = tuple(tuple(ends) for ends in raw)
        need(label(n, box) == want, "fixture label")
        if want:
            need(audit_leaf(n, box, want), "independent replay fixture")


def clock_check():
    from itertools import permutations
    w = (Q(1, 7), Q(2, 7), Q(4, 7))
    ids = tuple(range(3))
    pairs = tuple((a, b) for a in ids for b in ids if a != b)
    for mask in range(64):
        arcs = {p for k, p in enumerate(pairs) if (mask >> k) & 1}
        dirs = []
        masses = []
        for a in ids:
            outs = {b for b in ids if (a, b) in arcs}
            ins = {b for b in ids if (b, a) in arcs}
            outw, inw = (sum(w[b] for b in side) for side in (outs, ins))
            dirs.append((outw >= inw, outs if outw >= inw else ins))
            masses.append(max(outw, inw))
        total = 0
        law = [Q(0)] * len(ids)
        for order in permutations(ids):
            prob = Q(1)
            left = Q(1)
            ring = []
            trans = []
            for a in order:
                prob *= Q(w[a], left)
                left -= w[a]
            for a in order:
                forward, side = dirs[a]
                if all(b in side for b in ring):
                    trans = [a] + trans if forward else trans + [a]
                    law[a] += prob
                ring.append(a)
            need(all((a, b) in arcs for i, a in enumerate(trans) for b in trans[i + 1:]), "order")
            total += prob
        need(total == 1 and law == [Q(w[a], 1 - masses[a]) for a in ids], "clock law")


def probe():
    sample_checks()
    tree_probe()
    clock_check()


# Edit catalogue begins.
EDITS = (
    ("r = Q(n - 1, n)", "r = Q(n - 2, n)"),
    ("h = r - HALF", "h = r + HALF"),
    ("3 * n + 3", "3 * n + 2"),
    ("A = Q(n - 2,", "A = Q(n - 1,"),
    ("B = 4 * A", "B = 3 * A"),
    ("3 * (2 * n - 3)", "3 * (2 * n - 2)"),
    ("return a * b -", "return a + b -"),
    ("return -QUARTER", "return QUARTER"),
    ("return m - Q(isqrt(scaled),", "return m - Q(isqrt(scaled) + 1,"),
    ("f(hi, b))", "f(lo, a))"),
    ("low = div(m, hi2)", "low = div(m, hi)"),
    ("2 - j - p) + 2 * h", "2 + j - p) + 2 * h"),
    ("div(B, 2 - j - p)", "div(B, 2 + j - p)"),
    ("div(B, 2 - i - q)", "div(B, 2 - i + q)"),
    ("if D < 0:", "if D > 0:"),
    ('return "T"', 'return "E"'),
    ("if full <= lower", "if full >= lower"),
    ("axis = d % 4", "axis = (d + 1) % 4"),
    ("(mid, hi),)", "(lo, mid),)"),
    ("return sum(caps) < 3 * ell", "return sum(caps) > 3 * ell"),
    ("and lhs >= max(c1, c2)", "and lhs < max(c1, c2)"),
    ("(n - 2) * rec", "(2 - n) * rec"),
    ("[a] + trans if forward", "trans + [a] if forward"),
    ("Q(w[a], 1 - masses[a])", "Q(w[a], 1 + masses[a])"),
    ("law[a] += prob", "law[a] += 1"),
    ("ring.append(a)", "ring.insert(0, ids[0])"),
    ("dirs.append((outw >= inw,", "dirs.append((outw < inw,"),
)


def mutations():
    path = Path(__file__)
    raw = path.read_bytes()
    need(raw.isascii() and bytes([13]) not in raw and raw.endswith(bytes([10])), "source bytes")
    need(max(map(len, raw.splitlines())) <= 115, "line width")
    for c in (47, 92):
        need(bytes([c]) not in raw, "source mark")
    need(bytes([42, 42]) not in raw, "power mark")
    head, tail = raw.decode("ascii").split("# Edit catalogue begins.", 1)
    with TemporaryDirectory() as d:
        p = Path(d).joinpath("trial.py")
        for number, (a, b) in enumerate(EDITS):
            need(head.count(a) == 1 and a != b, ("ambiguous edit", number))
            mod = head.replace(a, b) + "# Edit catalogue begins." + tail
            p.write_bytes(mod.encode("ascii"))
            result = run([sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
                         + [str(p), "probe"], stdout=PIPE, stderr=PIPE, check=False)
            need(result.returncode != 0 and b"ValueError:" in result.stderr, ("survived", number + 1))
    return len(EDITS)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    probe()
    if sys.argv[1:] == ["probe"]:
        return
    need(not sys.argv[1:], "unsupported option")
    for n, active in ((7, (199, 1090, 36)), (6, (984, 12625, 468))):
        cert = tree(n)
        counts, inner, deep = replay(n, cert)
        num, checkdeep = stats(cert)
        need(counts == active and sum(counts) == num and checkdeep == deep, "reproducibility")
        print("k", n + 1, "L", constants(n)[2], "E N T", *counts, "leaves", num, "forks", inner,
              "maxdepth", deep, "volume 1 unresolved 0")
    print("old envelope negative; constants and clock probes passed")
    print("physical edits rejected", mutations())
    print("SCHACHT_P34_S8_S7_VERIFIED")


if __name__ == "__main__":
    main()
