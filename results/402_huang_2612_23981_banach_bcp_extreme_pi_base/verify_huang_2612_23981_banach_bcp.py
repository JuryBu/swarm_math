"""Exact finite restrictions of the weighted sequence example and its separation estimates."""

import ast
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys
import tempfile


# BEGIN MODEL
def weights(kinds):
    return tuple(2 if k == "tail" else 1 for k in kinds)


def primal(w, x):
    return max(a * abs(b) for a, b in zip(w, x))


def dual(w, f):
    return sum(Q(abs(b), a) for a, b in zip(w, f))


def corners(w):
    return set(product(*(tuple(Q(s, a) for s in (-1, 1)) for a in w)))


def vertices(w):
    return {tuple(s * a if j == i else 0 for j in range(len(w)))
            for i, a in enumerate(w) for s in (-1, 1)}


def extreme(w, f):
    return dual(w, f) == 1 and sum(b != 0 for b in f) == 1


def pairing(f, x):
    return sum(a * b for a, b in zip(f, x))


def hb(w, f):
    return tuple(Q(1 if t >= 0 else -1, a) for t, a in zip(f, w))


def refine(w, x, i):
    if w[i] == 1:
        return w, x, i
    return w + (1,), x + (x[i],), len(w)


def phases():
    return ((1, 0), (0, 1), (-1, 0), (0, -1))


def align(a, b, phase):
    return a * phase[0] + b * phase[1]


def square(a, b):
    return a * a + b * b


def displaced(a, b, k, e):
    return square(a - k * e[0], b - k * e[1])


def ball_distance(w, z, i, k, phase):
    values = [displaced(a, b, k, phase) if j == i else square(a, b)
              for j, (a, b) in enumerate(z)]
    return max(a * a * v for a, v in zip(w, values))


def uniform_data():
    return 8, Q(63, 8), Q(2, 9)


def disk_bound(k, lower):
    return k * k - 2 * k * lower + 1


def gap(k, rad):
    return k - rad


def branch(depth, word):
    return {(1 << j) + (word >> (depth - j)) for j in range(1, depth + 1)}


def cutoff(t):
    return t > Q(3, 2)


def lifted_pair(w, a, b):
    return primal(w, tuple(x + y for x, y in zip(a, b)))


def face_value(w, i, sign, h):
    return sign * w[i] * h[i]


def slice_bounds(m, d, near):
    return m - near, m * (1 - d) + 1


def reverse_bound(cnorm, dist, eps):
    return cnorm - eps - dist


def cost(k, alpha, beta):
    return 2 * k * (beta - alpha) - (1 - alpha * alpha)


def norming_pin(w, i, sign):
    return tuple(Q(sign, a) if j == i else 0 for j, a in enumerate(w))


def primal_split_valid(x_tail_coord, delta):
    return abs(x_tail_coord) < Q(3, 4) and abs(x_tail_coord + delta) <= 1 and abs(x_tail_coord - delta) <= 1


def additive_norm(lam, sup_val, limsup_val):
    return lam * sup_val + (1 - lam) * limsup_val


def additive_two_slice_margin(lam, thresh):
    return 2 * thresh - (1 + lam)


# END MODEL
def cases():
    w = (1, 2, 2)
    v = (Q(-1, 3), Q(-2, 5), Q(1, 3))
    n_e1, n_one = primal((1, 2), (1, 0)), primal((1, 2), (1, 1))
    m_e1, m_one = additive_norm(Q(3, 4), 1, 0), additive_norm(Q(3, 4), 1, 1)
    return {
        "tail-scale": weights(("tail", "single")) == (2, 1),
        "singleton-scale": weights(("single", "tail")) == (1, 2),
        "negative-sup": primal(w, v) == Q(4, 5),
        "maximum-not-sum": primal((1, 2), (1, Q(1, 2))) == 1,
        "polar-negative": dual(w, (-3, -2, 0)) == 4,
        "polar-reciprocal": dual(w, (1, 4, 2)) == 4,
        "cartesian-corners": len(corners(w)) == 8 and (1, Q(1, 2), Q(-1, 2)) in corners(w),
        "vertex-amplitude": (0, -2, 0) in vertices(w),
        "vertex-sparsity": len(vertices(w)) == 6 and all(sum(t != 0 for t in f) == 1 for f in vertices(w)),
        "extreme-boundary": not extreme(w, (0, 1, 0)),
        "no-mixed-extremes": not extreme(w, (Q(1, 2), 1, 0)),
        "pair-sign": pairing((-1, 2), (3, -4)) == -11,
        "hb-align": pairing((-1, 4, -6), hb(w, (-1, 4, -6))) == 6,
        "hb-reciprocal": primal(w, hb(w, (3, -2, 0))) == 1,
        "preserve-tail": refine((1, 2), (0, 7), 1) == ((1, 2, 1), (0, 7, 7), 2),
        "singleton-stationary": refine((1, 2), (0, 7), 0) == ((1, 2), (0, 7), 0),
        "phase-completeness": {align(-3, -4, e) for e in phases()} == {-4, -3, 3, 4},
        "conjugate-real": align(3, -4, (0, -1)) == 4,
        "disk-identity": square(3, -4) == 25,
        "center-subtract": displaced(1, 3, 8, (0, 1)) == 26,
        "unmodified-tail": ball_distance((1, 2), ((1, 0), (3, 4)), 0, 1, (1, 0)) == 100,
        "uniform-radius": uniform_data()[1] == Q(63, 8) and gap(*uniform_data()[:2]) == Q(1, 8),
        "rotation-bound": disk_bound(8, Q(2, 9)) == Q(553, 9),
        "ball-gap": gap(9, 7) == 2,
        "prefix-code": branch(3, 5) == {3, 6, 13},
        "shared-prefix": branch(3, 4) & branch(3, 5) == {3, 6},
        "strict-slice": not cutoff(Q(3, 2)) and cutoff(Q(7, 4)),
        "overlap-norm": lifted_pair(w, (1, 1, 0), (1, 0, 1)) == 2,
        "combined-evaluation": lifted_pair(w, (1, 1, 0), (1, 1, 0)) == 4,
        "tail-mass": face_value(w, 1, -1, (0, Q(1, 2), 0)) == -1,
        "near-face": slice_bounds(8, Q(1, 4), Q(3, 4))[0] == Q(29, 4),
        "face-complement": slice_bounds(8, Q(1, 4), Q(3, 4))[1] == 7,
        "reverse-margin": reverse_bound(8, 7, Q(1, 4)) == Q(3, 4),
        "off-endpoint": cost(8, Q(1, 4), Q(3, 8)) == Q(17, 16),
        "exposing-sign": norming_pin(w, 2, -1) == (0, 0, Q(-1, 2)),
        "primal-no-extreme": (
            primal_split_valid(Q(1, 2), Q(1, 4))
            and not primal_split_valid(Q(3, 4), Q(1, 4))
        ),
        "additive-non-proportional": (
            m_e1 == Q(3, 4) and m_one == 1 and n_e1 * m_one != m_e1 * n_one
        ),
        "additive-two-slice": additive_two_slice_margin(Q(3, 4), Q(15, 16)) == Q(1, 8),
    }


# The old and new fragments apply only in production math code, never in the oracle.
MUTATIONS = (
    ("tail-scale", '2 if k == "tail"', '1 if k == "tail"'),
    ("singleton-scale", 'else 1 for k', 'else 2 for k'),
    ("negative-sup", 'a * abs(b)', 'a * b'),
    ("maximum-not-sum", 'max(a * abs(b)', 'sum(a * abs(b)'),
    ("polar-negative", 'Q(abs(b), a)', 'Q(b, a)'),
    ("polar-reciprocal", 'Q(abs(b), a)', 'Q(abs(b) * a)'),
    ("cartesian-corners", 'Q(s, a)', 'Q(s * a)'),
    ("vertex-amplitude", 's * a if j', 's if j'),
    ("vertex-sparsity", 'if j == i else 0 for j in range', 'if j == i else 1 for j in range'),
    ("extreme-boundary", 'dual(w, f) == 1', 'dual(w, f) <= 1'),
    ("no-mixed-extremes", 'for b in f) == 1', 'for b in f) >= 1'),
    ("pair-sign", 'sum(a * b for a, b in zip(f, x))', 'sum(abs(a * b) for a, b in zip(f, x))'),
    ("hb-align", 'if t >= 0 else -1', 'if t >= 0 else 1'),
    ("hb-reciprocal", 'else -1, a) for t', 'else -1, 1) for t'),
    ("preserve-tail", 'return w + (1,), x + (x[i],)', 'return w + (2,), x + (x[i],)'),
    ("singleton-stationary", 'if w[i] == 1:', 'if w[i] == 2:'),
    ("phase-completeness", '(-1, 0), (0, -1)', '(-1, 0), (0, 1)'),
    ("conjugate-real", ' + b * phase[1]', ' - b * phase[1]'),
    ("disk-identity", 'a * a + b * b', 'a * a - b * b'),
    ("center-subtract", 'b - k * e[1]', 'b + k * e[1]'),
    ("unmodified-tail", 'max(a * a * v for a, v', 'max(a * v for a, v'),
    ("uniform-radius", 'Q(63, 8)', 'Q(65, 8)'),
    ("rotation-bound", 'k * k - 2 * k * lower', 'k * k - k * lower'),
    ("ball-gap", 'return k - rad', 'return rad - k'),
    ("prefix-code", '(1 << j) + (word', '(1 << j) - (word'),
    ("shared-prefix", 'word >> (depth - j)', 'word % (1 << j)'),
    ("strict-slice", 'return t > Q(3, 2)', 'return t >= Q(3, 2)'),
    ("overlap-norm", 'x + y for x, y', '2 * (x + y) for x, y'),
    ("combined-evaluation", 'x + y for x, y', 'max(x, y) for x, y'),
    ("tail-mass", 'sign * w[i] * h[i]', 'sign * h[i]'),
    ("near-face", 'return m - near,', 'return m + near,'),
    ("face-complement", 'm * (1 - d) + 1', 'm * (1 - d) - 1'),
    ("reverse-margin", 'cnorm - eps - dist', 'cnorm + eps - dist'),
    ("off-endpoint", '(1 - alpha * alpha)', '(1 + alpha * alpha)'),
    ("exposing-sign", 'Q(sign, a) if j', 'Q(1, a) if j'),
    ("primal-no-extreme", 'abs(x_tail_coord) < Q(3, 4)', 'abs(x_tail_coord) <= Q(3, 4)'),
    ("additive-non-proportional", 'lam * sup_val + (1 - lam) * limsup_val', 'lam * sup_val + lam * limsup_val'),
    ("additive-two-slice", '2 * thresh - (1 + lam)', '2 * thresh - (2 + lam)'),
)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def structure():
    grids = covers = faces = hbs = cuts = 0
    for d in (1, 2, 3, 4):
        for w in product((1, 2), repeat=d):
            cube = corners(w)
            polar = vertices(w)
            for f in product((-2, -1, 0, 1, 2), repeat=d):
                require(dual(w, f) == max(pairing(f, x) for x in cube), "primal-dual polarity")
                require(pairing(f, hb(w, f)) == dual(w, f), "separating vertex")
                require(extreme(w, f) == (f in polar), "vertex test")
                grids += 1
                hbs += dual(w, f) > 1
            for i, t in product(range(d), (-1, 1)):
                pin = norming_pin(w, i, t)
                exposed = {f for f in polar if pairing(f, pin) == 1}
                require(len(exposed) == 1 and next(iter(exposed))[i] == t * w[i], "unique maximizer")
                faces += 1
    for a, b in product(range(-12, 13), repeat=2):
        x, y = Q(a, 12), Q(b, 12)
        s = square(x, y)
        if not Q(1, 9) < s <= 1:
            continue
        t = max(align(x, y, e) for e in phases())
        require(2 * t * t >= s and t > Q(2, 9), "phase net")
        e = max(phases(), key=lambda v: align(x, y, v))
        require(displaced(x, y, 8, e) == 64 - 16 * t + s < Q(3969, 64), "complex cover")
        covers += 1
    # Every projected vector is constant on finitely many tail cells and singleton cells.
    for x in product((-1, Q(-1, 2), 0, Q(1, 2), 1), repeat=3):
        w = (1, 2, 2)
        if primal(w, x) != 1:
            continue
        i = max(range(3), key=lambda j: abs(x[j]))
        ww, xx, j = refine(w, x, i)
        require(primal(ww, xx) == 1, "split isometry")
        phase = (1 if xx[j] > 0 else -1, 0)
        require(ball_distance(ww, tuple((u, 0) for u in xx), j, 8, phase) < Q(3969, 64), "split cover")
        covers += 1
    for u, v in combinations(range(128), 2):
        a, b = branch(7, u), branch(7, v)
        n = 7 - (u ^ v).bit_length()
        require(len(a & b) == n, "exact common prefix length")
        cuts += 1
    # Common finite block plus two disjoint infinite blocks; dual vertices give an independent bound.
    w = (1, 2, 2)
    a, b = (1, 1, 0), (1, 0, 1)
    require(max(pairing(f, (2, 1, 1)) for f in vertices(w)) == lifted_pair(w, a, b) == 2, "joint bound")
    for f in vertices(w):
        require(not (cutoff(pairing(f, a)) and cutoff(pairing(f, b))), "incompatible slices")
    # Primal non-extremality witness and additive-norm direct comparison.
    for num in range(-8, 9):
        coord = Q(num, 12)
        require(primal_split_valid(coord, Q(1, 4)), "primal midpoint split in B_(X,N)")
    require(additive_norm(Q(3, 4), 2, 1) == Q(7, 4), "additive overlap norm")
    require(additive_two_slice_margin(Q(3, 4), Q(15, 16)) > 0, "additive disjoint slices")
    print("polarity-grid=%d exterior-HB=%d exposed-faces=%d" % (grids, hbs, faces))
    print("sphere-or-phase-cases=%d prefix-pairs=%d two-slice-bound=2" % (covers, cuts))


def geometric_checks():
    # Complex dual: scalar weights, rational directions on the unit circle,
    # exposed one-coordinate atoms and exact convex decompositions of mixed vectors.
    ph = set(phases())
    for k in range(-5, 6):
        ph.add((Q(1 - k * k, 1 + k * k), Q(2 * k, 1 + k * k)))
    ph = sorted(ph)
    checked = 0
    for u, v in product(ph, repeat=2):
        require(square(*u) == square(*v) == 1, "rational circle")
        for t in (Q(1, 4), Q(1, 2), Q(3, 4)):
            # Polar weights are 1 and 1/2. Real part of the bilinear pairing
            # is maximized at the conjugate of each active phase, divided by its weight.
            f = ((t * u[0], t * u[1]), (2 * (1 - t) * v[0], 2 * (1 - t) * v[1]))
            x = ((u[0], -u[1]), (Q(v[0], 2), Q(-v[1], 2)))
            re = sum(a * c - b * d for (a, b), (c, d) in zip(f, x))
            require(re == 1 and max(square(*x[0]), 4 * square(*x[1])) == 1, "norming two phases")
            require(square(*f[0]) == t * t and square(*f[1]) == 4 * (1 - t) ** 2, "mixed polar split")
            for z in ph:
                require((align(*v, z) == 1) == (z == v), "unique exposed phase")
            checked += 1
    # Test a genuine support face and its complement for the slice-to-ball bound.
    w = (1, 2)
    u, x = (1, Q(1, 4)), (Q(3, 4), Q(-1, 2))
    m, d, q, alpha = 8, Q(1, 4), Q(2, 3), Q(1, 2)
    near, far = slice_bounds(m, d, q)
    for f in vertices(w):
        a, b = pairing(f, u), pairing(f, x)
        if a > 1 - d:
            require(b > q and m * a - b <= near, "near-face geometry")
        else:
            require(m * a - b <= far, "far-face geometry")
    vec = tuple(m * a - b for a, b in zip(u, x))
    require(primal(w, vec) <= max(near, far) < m - alpha, "strict ball membership")
    # Half-off barrier: reserve a tail cell outside every selected tail functional.
    w = (1, 1, 2, 2)
    h = (Q(1, 2), 0, 0, Q(1, 2))
    require(primal(w, h) == 1, "barrier normalization")
    barrier = 0
    for f in vertices(w):
        if f[-1]:
            continue
        require(pairing(f, h) <= Q(1, 2), "unseen tail")
        for c in product(range(-2, 3), repeat=4):
            if pairing(f, c) != primal(w, c) or not any(c):
                continue
            dist = primal(w, tuple(a - b for a, b in zip(c, h)))
            require(dist >= primal(w, c) - Q(1, 2), "endpoint open-ball obstruction")
            barrier += 1
    print("rational-phase-mixtures=%d half-off-support-witnesses=%d" % (checked, barrier))


def run():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    results = cases()
    if len(sys.argv) == 3 and sys.argv[1] == "--case":
        name = sys.argv[2]
        if not results[name]:
            print("REJECT " + name)
            sys.exit(23)
        print("SURVIVED " + name)
        return
    require(all(results.values()), "baseline witnesses: " + repr([k for k, v in results.items() if not v]))
    src = Path(__file__).read_bytes()
    s = src.decode("ascii")
    require(b"\r" not in src and not s.startswith("#!") and s.endswith("\n"), "text format")
    require(all(len(line) <= 115 for line in s.splitlines()), "width")
    tree = ast.parse(s)
    require(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "syntax")
    structure()
    geometric_checks()
    lo = s.index("# BEGIN MODEL\n")
    hi = s.index("# END MODEL\n")
    orig = s[lo:hi]
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (name, old, new) in enumerate(MUTATIONS, 1):
            require(orig.count(old) == 1, "nonunique source: " + name)
            p = Path(tmp, "mutant_%02d.py" % idx)
            p.write_bytes((s[:lo] + orig.replace(old, new) + s[hi:]).encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(p), "--case", name], capture_output=True)
            require(proc.returncode == 23 and proc.stdout == ("REJECT " + name + "\n").encode("ascii")
                    and proc.stderr == b"", "uncertified mutation: " + name)
    print("physical-source-mutants=%d killed=%d" % (len(MUTATIONS), len(MUTATIONS)))
    print("PASS finite certificates only; infinite claims use the manuscript proofs.")


if __name__ == "__main__":
    run()
