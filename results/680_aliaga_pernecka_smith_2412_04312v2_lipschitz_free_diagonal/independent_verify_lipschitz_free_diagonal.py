"""Exact finite mechanism tests. They do not discretely prove an infinite-dimensional theorem."""
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def gate(label, condition):
    if not condition:
        raise Bad(label)


def dist(a, b):
    return abs(a[0] - b[0]) + abs(a[1] - b[1])


def blend(a, b, u):
    return tuple((1 - u) * x + u * y for x, y in zip(a, b))


def path_check():
    knots = (0, 2, 5, 9)
    points = ((0, 0), (2, 4), (8, 7), (12, 3))
    incr = [dist(a, b) for a, b in zip(points, points[1:])]
    gate("segment lengths", incr == [6, 9, 8])
    arc = [0]
    for dx in incr:
        arc.append(arc[-1] + dx)
    gate("variation additivity", arc == [0, 6, 15, 23])
    traj = []
    for j, ar in enumerate(incr):
        dt = knots[j + 1] - knots[j]
        v = F(ar, dt)
        gate("metric speeds", v == (3, 3, 2)[j])
        for i in range(4):
            u = F(i, 4)
            x = blend(points[j], points[j + 1], u)
            target = tuple(F(a * (4 - i) + b * i, 4) for a, b in zip(points[j], points[j + 1]))
            gate("affine gap", x == target)
            t = arc[j] + u * ar
            traj.append((t, x))
    traj.append((23, points[-1]))
    for (s, a), (t, b) in itertools.combinations(traj, 2):
        gate("global chord bound", dist(a, b) <= t - s)
    for (s, a), (t, b) in zip(traj, traj[1:]):
        gate("unit reparametrization", dist(a, b) == t - s)
    gate("bent strict chord", dist(points[0], points[-1]) == 15 < arc[-1])
    return len(traj)


def hit(i, phase, period, width):
    return (i - phase) % period < width


def primitive(i, h, w):
    turns, tail = divmod(i, h)
    return turns * w + min(tail, w)


def removed(a, b, k, h, w):
    return primitive(b - k, h, w) - primitive(a - k, h, w)


def gridcurve(t):
    vertical = 32 - abs(t % 64 - 32)
    return (F(127 * t, 128), F(vertical, 128))


def thin_check():
    size = 1408
    base = [not (190 <= i < 337 or i % 99 in (8, 9, 77)) for i in range(size)]
    size_h = sum(base)
    levels = [(64, 8, 512, 2048), (16, 1, 128, 512)]
    survive = base[:]
    choices = []
    for h, w, lo, hi in levels:
        p = F(w, h)
        counts = [sum(1 for i in range(size) if base[i] and hit(i, k, h, w)) for k in range(h)]
        gate("phase mean", sum(counts) == w * size_h)
        k = min(range(h), key=counts.__getitem__)
        gate("small overlap", counts[k] <= p * size_h)
        choices.append(k)
        for i in range(size):
            survive[i] = survive[i] and not hit(i, k, h, w)
        for s in (0, 3, h - 1, h, h + 1, 135):
            for r in (1, h - 1, h, h + 3, lo, lo + 1, hi - 1, hi):
                b = s + r
                loss = removed(s, b, k, h, w)
                actual = sum(1 for i in range(s, b) if (i - k) % h in range(w))
                gate("period count", loss == actual)
                gate("boundary budget", loss >= p * (r - 2 * h))
                if lo < r <= hi:
                    gate("scale tradeoff", loss >= 3 * p * r * F(1, 4))
    mass = sum(survive)
    gate("retained mass", mass >= F(3, 4) * size_h)
    pre = [0]
    for keep in survive:
        pre.append(pre[-1] + int(keep))
    gate("prefix integral", pre[-1] == mass)
    # Endpoints of the closed surviving cells. Open-hole boundaries have zero length.
    nodes = {i for i in range(size) if survive[i]} | {i + 1 for i in range(size) if survive[i]}
    grid = sorted(i for i in nodes if i % 37 in (0, 2) or i in (189, 338, size))
    pairs = across = noniso = 0
    for a, b in itertools.combinations(grid, 2):
        r = b - a
        if r <= 128:
            continue
        j = 0 if r > 512 else 1
        h, w, lo, hi = levels[j]
        p = F(w, h)
        gate("band covers pair", lo < r <= hi)
        lower = (1 - p * F(1, 4)) * r
        upper = (1 - 3 * p * F(1, 4)) * r
        chord = dist(gridcurve(a), gridcurve(b))
        retained = pre[b] - pre[a]
        gate("band placement", upper == r - F(3 * w * r, 4 * h) and lower == r - F(w * r, 4 * h))
        gate("all endpoint chords", retained <= upper < lower <= chord <= r)
        pairs += 1
        across += int(a < 190 and b > 337)
        noniso += int(chord < r)
    gate("including disconnected endpoints", across > 0 and pairs >= noniso > 0)
    gate("unit grid speed", all(dist(gridcurve(t), gridcurve(t + 1)) == 1 for t in range(130)))
    return mass, pairs, across, noniso, choices


def lower_env(x, data):
    return max(g - abs(x - a) for a, g in data)


def upper_env(x, data):
    return min(g + abs(x - a) for a, g in data)


def clamp(q, a, b):
    return max(a, min(q, b))


def extension_check():
    # The finite domains have strict data. Some bounds alone are saturated.
    data = [(0, F(0)), (4, F(3)), (9, F(1)), (16, F(5))]
    xs = list(range(-2, 20))
    ends = [(lower_env(x, data), upper_env(x, data)) for x in xs]
    for x, (l, u) in zip(xs, ends):
        gate("ordered envelopes", l <= u)
        for a, g in data:
            if x == a:
                gate("endpoint fixation", l == u == g)
        gate("envelope width formula", u - l == min(ga - gb + abs(x-a) + abs(x-b)
                                                     for a, ga in data for b, gb in data))
    probes = [F(q, 2) for q in range(-12, 25)]
    weights = [F(1, 2 ** i) for i in range(1, len(probes) + 1)]
    weights[-1] += F(1, 2 ** len(probes))
    gate("probability mass", sum(weights) == 1 and min(weights) > 0)
    gs = []
    shapes = set()
    for q in probes:
        col = [clamp(q, l, u) for l, u in ends]
        gate("projection", all(a <= y <= b and (y-q)*(a-y) >= 0 and (y-q)*(b-y) >= 0
                               for y, (a, b) in zip(col, ends)))
        gs.append(col)
    ext = [sum(w * col[i] for col, w in zip(gs, weights)) for i in range(len(xs))]
    for i, j in itertools.combinations(range(len(xs)), 2):
        x, y = xs[i], xs[j]
        a, b = ends[i]
        c, d = ends[j]
        gap = max(a - d, c - b, 0)
        delta = abs(x - y)
        gaps = [abs(col[i] - col[j]) for col in gs]
        gate("nearest interval gap", min(gaps) == gap < delta)
        shapes.add("apart" if gap else "touch" if max(a, c) == min(b, d) else "overlap")
        gate("one-Lipschitz clamps", max(gaps) <= delta)
        gate("strict average", abs(ext[i] - ext[j]) < delta)
        gate("positive average margin", sum(w * (delta - v) for w, v in zip(weights, gaps)) > 0)
    gate("all interval geometries", shapes == {"apart", "touch", "overlap"})
    for i, x in enumerate(xs):
        if x in dict(data):
            gate("average interpolates", ext[i] == dict(data)[x])
    return len(xs), len(probes)


def step_check():
    times = (0, 2, 5, 6, 10)
    path = ((0, 0), (2, 0), (2, 3), (1, 3), (1, -1))
    intervals = list(zip(times, times[1:]))
    inc = [tuple(b - a for a, b in zip(p, q)) for p, q in zip(path, path[1:])]
    slopes = [F(v[0], b-a) for v, (a, b) in zip(inc, intervals)]
    gate("dual primitive derivative", slopes == [1, 0, -1, 0])
    tests = 0
    for v in itertools.product((-2, 0, 1, 3), repeat=4):
        tv = tuple(sum(weight * delta[k] for weight, delta in zip(v, inc)) for k in (0, 1))
        l1 = sum(abs(w) * (b-a) for w, (a, b) in zip(v, intervals))
        gate("step contraction", dist((0, 0), tv) <= l1)
        for sign in ((1, 0), (0, 1), (1, -1)):
            dual = sum(c * z for c, z in zip(tv, sign))
            rhs = sum(w * sum(c * (b-a) for c, a, b in zip(sign, p, q))
                      for w, p, q in zip(v, path, path[1:]))
            gate("step duality", dual == rhs)
        if v == (1, 0, 0, 0):
            gate("calibration saturation", tv == (2, 0) and l1 == 2 and tv[0] == l1)
        tests += 1
    return tests


CHANGES = (
    ("segment lengths", "return abs(a[0] - b[0]) + abs(a[1] - b[1])",
     "return max(abs(a[0] - b[0]), abs(a[1] - b[1]))"),
    ("variation additivity", "arc.append(arc[-1] + dx)", "arc.append(max(arc[-1], dx))"),
    ("metric speeds", "v = F(ar, dt)", "v = F(dt, ar)"),
    ("affine gap", "return tuple((1 - u) * x + u * y for x, y in zip(a, b))",
     "return tuple(u * x + (1 - u) * y for x, y in zip(a, b))"),
    ("global chord bound", "t = arc[j] + u * ar", "t = arc[j] + u * (ar - 1)"),
    ("phase mean", "return (i - phase) % period < width", "return (i - phase) % period <= width"),
    ("small overlap", "k = min(range(h), key=counts.__getitem__)", "k = max(range(h), key=counts.__getitem__)"),
    ("period count", "return turns * w + min(tail, w)", "return turns * w + max(tail, w)"),
    ("period count", "return primitive(b - k, h, w) - primitive(a - k, h, w)",
     "return primitive(b + k, h, w) - primitive(a + k, h, w)"),
    ("period count", "return primitive(b - k, h, w) - primitive(a - k, h, w)",
     "return primitive(b - k + 1, h, w) - primitive(a - k, h, w)"),
    ("retained mass", "survive[i] = survive[i] and not hit(i, k, h, w)",
     "survive[i] = survive[i] and hit(i, k, h, w)"),
    ("prefix integral", "pre.append(pre[-1] + int(keep))", "pre.append(pre[-1] + int(not keep))"),
    ("band covers pair", "j = 0 if r > 512 else 1", "j = 1 if r > 512 else 0"),
    ("band placement", "lower = (1 - p * F(1, 4)) * r", "lower = (1 - p * F(1, 2)) * r"),
    ("band placement", "upper = (1 - 3 * p * F(1, 4)) * r", "upper = (1 - 2 * p * F(1, 4)) * r"),
    ("all endpoint chords", "return (F(127 * t, 128), F(vertical, 128))",
     "return (F(95 * t, 128), F(vertical, 128))"),
    ("all endpoint chords", "retained = pre[b] - pre[a]", "retained = b - a"),
    ("envelope width formula", "return max(g - abs(x - a) for a, g in data)",
     "return min(g - abs(x - a) for a, g in data)"),
    ("envelope width formula", "return min(g + abs(x - a) for a, g in data)",
     "return max(g + abs(x - a) for a, g in data)"),
    ("projection", "return max(a, min(q, b))", "return min(b, max(q, b))"),
    ("probability mass", "weights[-1] += F(1, 2 ** len(probes))", "weights[-1] += F(1, 2 ** (len(probes)+1))"),
    ("nearest interval gap", "gap = max(a - d, c - b, 0)", "gap = max(a - c, d - b, 0)"),
    ("dual primitive derivative", "slopes = [F(v[0], b-a) for v, (a, b) in zip(inc, intervals)]",
     "slopes = [F(v[1], b-a) for v, (a, b) in zip(inc, intervals)]"),
    ("step duality", "dual = sum(c * z for c, z in zip(tv, sign))",
     "dual = -sum(c * z for c, z in zip(tv, sign))"),
    ("step contraction", "l1 = sum(abs(w) * (b-a) for w, (a, b) in zip(v, intervals))",
     "l1 = abs(sum(w * (b-a) for w, (a, b) in zip(v, intervals)))"),
    ("strict average", "ext = [sum(w * col[i] for col, w in zip(gs, weights)) for i in range(len(xs))]",
     "ext = gs[0]"),
)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory(prefix="curve-test-") as home:
        for num, (expected, old, new) in enumerate(CHANGES, 1):
            ix = [i for i, line in enumerate(src) if line.strip() == old]
            gate("unique physical target", len(ix) == 1)
            lines = src[:]
            i = ix[0]
            lines[i] = lines[i].replace(old, new)
            test = Path(home, "case.py")
            test.write_bytes("".join(lines).encode("ascii"))
            opts = ["-O"] if sys.flags.optimize else []
            p = subprocess.run([sys.executable, "-B", "-S"] + opts + [str(test)], capture_output=True)
            observed = p.stdout.decode("ascii").strip()
            if p.returncode != 11 or observed != "MATH_FAIL " + expected or p.stderr:
                raise Bad("mutation " + str(num) + ": expected " + expected + ", observed " + observed)
            print("KILLED %02d %s" % (num, expected))
    print("MUTATION PASS", len(CHANGES))


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif not sys.argv[1:]:
        results = path_check(), thin_check(), extension_check(), step_check()
        print("PATH samples=%d" % results[0])
        print("THIN mass=%d pairs=%d crossing=%d bent=%d phases=%s" % results[1])
        print("EXT points=%d probes=%d" % results[2])
        print("STEP inputs=%d" % results[3])
        print("FINITE MODEL PASS")
    else:
        raise SystemExit("usage: python script.py [--mutate]")


if __name__ == "__main__":
    try:
        main()
    except Bad as e:
        print("MATH_FAIL", e)
        raise SystemExit(11)
