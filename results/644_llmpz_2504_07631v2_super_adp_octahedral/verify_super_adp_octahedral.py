"""Exact finite tests for weak-star slice centering; no infinite-dimensional inference by sampling."""
import ast
import itertools
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path


def need(ok, name):
    if not ok:
        raise ValueError(name)


def rec_t(r):
    return (1 - r) * Q(1, 2)


def rec_scale(t):
    return 1 + t


def new_value(b, a, t):
    return (b - t * a) * Q(1, rec_scale(t))


def next_r(r):
    return (1 + r) * Q(1, 3 - r)


def exact_r(n):
    return Q(n, n + 2)


def single_bound(d):
    return d * Q(1, 4 - d)


def single_gap(d):
    return (2 - d) ** 2 * Q(1, 4 - d)


def midpoint(u, v):
    return (u + v) * Q(1, 2)


def radius(u, v):
    return abs(u - v) * Q(1, 2)


def sqdist(z, w):
    return (z[0] - w[0]) ** 2 + (z[1] - w[1]) ** 2


def cm(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def cs(t):
    den = 1 + t * t
    return ((1 - t * t) * Q(1, den), 2 * t * Q(1, den))


def zero_anchor(r):
    return (-r, Q(0))


def unit_anchor(r):
    return (r, Q(0))


def alternative_obstruction(head, tail):
    return max(1 + abs(head), abs(tail))


def sup_step(t):
    return max(abs(1 - abs(t)), Q(1))


def l1(x):
    return sum(abs(t) for t in x)


def block_sq(a, b):
    return l1(a) ** 2 + l1(b) ** 2


def coordinate_sq(a, b):
    return ((1 + a) ** 2 + b * b, a * a + (1 + b) ** 2)


def perturb_ideal(r, err, delta):
    return r - err - delta


def new_err(err, delta):
    return err + 4 * delta


def palette(n):
    return set(itertools.product((-1, 1), repeat=n))


def phase_net(m):
    roots = ((1, 0), (0, 1), (-1, 0), (0, -1))
    return tuple(cm(root, cs(Q(j, m))) for root in roots for j in range(m))


def dot2(z, w):
    return z[0] * w[0] + z[1] * w[1]


def peak(r, cosines):
    return [max(r, v) for v in cosines]


def mean(x):
    return sum(x) * Q(1, len(x))


def target(r, b, m):
    return r + (b - r) * Q(1, m)


def losses(gamma, scores):
    return [gamma - t for t in scores]


def deficit(values):
    return [max(0, t) for t in values]


def energy(values):
    return sum(t * t for t in deficit(values))


def advance(x, b):
    return [u + v for u, v in zip(x, b)]


def weighted(a, b):
    return sum(u * v for u, v in zip(a, b))


def select_row(rows, weights):
    return max(rows, key=lambda row: weighted(row, weights))


def matrix(net, phases, r):
    return [tuple(max(r, cm(a, z)[0]) for z in phases) for a in net]


def lower_face(old, beta):
    return [j for j, a in enumerate(old) if a >= beta]


def transfer_cases():
    n = 0
    need(dot2((3, 4), (5, -2)) == 7 and dot2((0, 1), (0, 1)) == 1, "signed real projection")
    for m in (1, 2, 4, 8):
        net = phase_net(m)
        need(len(net) == len(set(net)) == 4 * m and net[0] == (1, 0), "rational rotation palette")
        need(all(sqdist(z, (0, 0)) == 1 for z in net), "rotations preserve norm")
        if m > 1:
            need(net[1] == cs(Q(1, m)), "first arc point")
        for j in range(2 * m + 1):
            u = cs(Q(j, 2 * m))
            for k in range(m + 1):
                v = cs(Q(k, m))
                lhs = sqdist(u, v) * (1 + Q(j, 2 * m) ** 2) * (1 + Q(k, m) ** 2)
                need(lhs == 4 * (Q(j, 2 * m) - Q(k, m)) ** 2, "stereographic mesh Lipschitz")
                n += 1
            for rot in ((1, 0), (0, 1), (-1, 0), (0, -1)):
                theta = cm(u, rot)
                a = max(dot2(theta, v) for v in net)
                need(a >= 1 - Q(1, 2 * m * m), "covering arc")
                n += 1
    for r, m in ((Q(0), 2), (Q(1, 2), 3), (Q(4, 5), 4), (Q(19, 20), 7)):
        net = phase_net(m)
        b = 1 - Q(1, 2 * m * m)
        gamma = target(r, b, len(net))
        need(r < gamma and len(net) * (gamma - r) == b - r, "strict phase gain")
        zs = [cm(cs(Q(q, 11)), cs(Q(q - 4, 7))) for q in (1, 3, 6, 9)]
        rows = matrix(net, zs, r)
        first = peak(r, [cm(zs[0], a)[0] for a in net])
        need(first == [row[0] for row in rows] and min(first) == r, "freeze the old baseline")
        for j in range(len(zs)):
            need(mean([row[j] for row in rows]) >= gamma, "per-column average")
        for w in itertools.product((0, 1, 2), repeat=len(zs)):
            best = select_row(rows, w)
            need(weighted(best, w) >= gamma * sum(w), "one common weighted rotation")
            n += 1
        residual = [Q(0)] * len(zs)
        for k in range(1, 21):
            w = deficit(residual)
            rot = k % len(rows)
            shifted = rows[rot:] + rows[:rot]
            a = select_row(shifted, w)
            err = losses(gamma, a)
            y = advance(residual, err)
            need(all(y[j] == residual[j] + gamma - a[j] for j in range(len(w))), "signed deficits")
            need(weighted(w, err) <= 0, "oracle cancels linear term")
            bound = energy(residual) + 2 * weighted(w, err) + weighted(err, err)
            need(energy(y) <= bound and energy(y) <= 4 * len(w) * k, "potential")
            residual = y
            n += 1
    need(deficit((-3, 2, 0)) == [0, 2, 0], "positive orthant")
    need(energy((-2, 1, 3)) == 10 and weighted((1, -2), (3, 4)) == -5, "potential norm")
    need(mean((1, 2, 5)) == Q(8, 3), "mean normalization")
    need(peak(Q(1, 3), (-1, 0, 1)) == [Q(1, 3), Q(1, 3), 1], "excess over baseline")
    for d, b in itertools.product(range(-6, 7), range(-2, 3)):
        need(energy((d + b,)) <= energy((d,)) + 2 * max(0, d) * b + b * b, "scalar deficit step")
        n += 1
    scores = [[Q(1), Q(3, 4), Q(1, 2), -1], [0, Q(1), Q(1, 2), -1]]
    nested = set(lower_face(scores[0], Q(3, 4))) & set(lower_face(scores[1], Q(3, 4)))
    need(nested == {1}, "persistent witnesses under refinement")
    need(peak(0, (-1, 1)) == [0, 1], "real rotations")
    return n


def cases():
    n = 0
    for k in range(101):
        r = exact_r(k)
        t = rec_t(r)
        need(r == Q(k, 2 + k), "closed form")
        need(t == Q(1, k + 2), "centering coefficient")
        need(rec_scale(t) == Q(k + 3, k + 2), "norm budget")
        need(r < next_r(r) == exact_r(k + 1), "strict advancement")
        need(1 - r == Q(2, k + 2), "tail error")
        for sign in (-1, 1):
            vals = [-r, r, Q(sign)]
            transformed = sorted(new_value(z, Q(sign), t) for z in vals)
            need(transformed[0] == -exact_r(k + 1), "lower endpoint")
            need(transformed[-1] == exact_r(k + 1), "upper endpoint")
            n += 1
        delta = Q(1, 100000)
        err = 4 * k * delta
        need(perturb_ideal(r, err, delta) == r - (4 * k + 1) * delta, "weak leakage")
        need(new_err(err, delta) == (4 * k + 4) * delta, "error ledger")
        for s, ea, eb in itertools.product((-1, 1), repeat=3):
            a = s * (1 - delta * (1 + ea) * Q(1, 2))
            old = -s * perturb_ideal(r, err, delta)
            b = s * (1 - delta * (1 + eb) * Q(1, 2))
            need(-s * new_value(old, a, t) >= next_r(r) - new_err(err, delta), "old end")
            need(s * new_value(b, a, t) >= next_r(r) - new_err(err, delta), "new end")
            n += 1
    for rows in range(1, 7):
        pats = palette(rows)
        need(len(pats) == 2 ** rows and all(len(p) == rows for p in pats), "pattern count")
        for profile in pats:
            need(tuple(-s for s in profile) in pats, "antipodal pattern")
            for c in (Q(0), Q(1, 5), Q(2, 3), Q(11, 12)):
                t = rec_t(c)
                for s in profile:
                    end = new_value(Q(s), Q(s), t)
                    opp = new_value(-s * c, Q(s), t)
                    need(end == -opp == s * next_r(c), "mixed sign simultaneous update")
                    n += 1
    for i, j in itertools.product(range(-12, 13), repeat=2):
        u, v = Q(i, 12), Q(j, 12)
        m = midpoint(u, v)
        d = abs(u - v)
        h = radius(u, v)
        need(u + v == 2 * m and d == 2 * h, "midpoint radius")
        need(abs(m) + h <= 1, "real lens")
        need(h * Q(1, 1 + abs(m)) >= single_bound(d), "recentering")
        need(single_bound(d) - (d - 1) == single_gap(d), "strict gap")
        need((single_gap(d) > 0) == (d < 2), "terminal fixed point")
        n += 1
    zero = (Q(0), Q(0))
    one = (Q(1), Q(0))
    axis = (Q(0), Q(1))
    need(cm(axis, axis) == (Q(-1), Q(0)), "imaginary square")
    need(cm((Q(2), Q(3)), (Q(5), Q(7))) == (-11, 29), "scalar multiplication")
    for k in range(-20, 21):
        w = cs(Q(k, 7))
        need(sqdist(w, zero) == 1 and cs(Q(1)) == axis, "unit phase")
        for j in range(1, 10):
            r = Q(j, 10)
            p, q = zero_anchor(r), unit_anchor(r)
            need(p == (-r, 0) and q == (r, 0), "centered disk endpoints")
            a, b = sqdist(w, p), sqdist(w, q)
            need(a + b == 2 + 2 * r * r, "parallelogram")
            need(max(a, b) >= 1 + r * r, "farthest endpoint")
            n += 1
    r = Q(1, 3)
    need(sqdist(axis, zero_anchor(r)) == sqdist(axis, unit_anchor(r)) == Q(10, 9), "turning phase")
    need(sqdist(one, zero_anchor(r)) == Q(16, 9), "parallel phase")
    for k in range(31):
        t = Q(k, 30)
        neg, pos = -t * Q(1, 1 + t), (1 - t) * Q(1, 1 + t)
        bonus = -neg * pos
        need(Q(1, 8) - bonus == (1 - 3 * t) ** 2 * Q(1, 8 * (1 + t) ** 2), "optimal shift")
        for j in range(-7, 8):
            w = cs(Q(j, 7))
            left = sqdist(w, (neg, Q(0)))
            right = sqdist(w, (pos, Q(0)))
            need((1 - t) * left + t * right == 1 + bonus, "complex barycentric bound")
            if t == Q(1, 3):
                need(max(left, right) >= Q(9, 8), "optimized roughness")
            n += 1
    for k in range(-8, 9):
        t = Q(k, 8)
        need(sup_step(t) == 1, "coordinate cancellation")
        need(alternative_obstruction(t, Q(1)) == 1 + abs(t), "coordinate cap")
        if abs(t) <= Q(1, 4):
            need(alternative_obstruction(t, Q(1)) <= Q(5, 4), "weak cylinder")
        n += 1
    for k in range(1, 13):
        a, b = cs(Q(k, 15))
        need(a >= 0 and b >= 0 and a * a + b * b == 1, "component norms")
        c, d = coordinate_sq(a, b)
        need(c == 2 + 2 * a and d == 2 + 2 * b, "two centers")
        need((min(c, d) - 2) ** 2 <= 2, "no common octahedral direction")
        for j in range(1, 8):
            t = Q(1, j)
            for s in (-1, 1):
                u = (a * Q(2, 3), -a * Q(1, 3), s * t * a)
                v = (-b, Q(0), s * t * b)
                need(block_sq(u, v) == (1 + t) ** 2, "disjoint tail gives exact roughness")
                n += 1
    return n + transfer_cases()


def mutations():
    return [
        ("t", "return (1 - r) *", "return (1 + r) *"),
        ("t-den", "r) * Q(1, 2)", "r) * Q(1, 3)"),
        ("budget", "return 1 + t", "return 2 + t"),
        ("translation", "return (b - t * a)", "return (b + t * a)"),
        ("normalization", "Q(1, rec_scale(t))", "Q(2, rec_scale(t))"),
        ("numerator", "return (1 + r) *", "return (2 + r) *"),
        ("recurrence", "Q(1, 3 - r)", "Q(1, 3 + r)"),
        ("iterate", "return Q(n, n + 2)", "return Q(n, n + 3)"),
        ("diameter", "return d * Q(1, 4 - d)", "return d * Q(1, 5 - d)"),
        ("gap", "return (2 - d) ** 2", "return (2 - d) ** 3"),
        ("mid-sign", "return (u + v) *", "return (u - v) *"),
        ("radius", "return abs(u - v) *", "return abs(u + v) *"),
        ("planar-x", "return (z[0] - w[0]) ** 2", "return (z[0] + w[0]) ** 2"),
        ("planar-y", "+ (z[1] - w[1]) ** 2", "- (z[1] - w[1]) ** 2"),
        ("imag-square", "w[0] - z[1] * w[1]", "w[0] + z[1] * w[1]"),
        ("cross-term", "w[1] + z[1] * w[0]", "w[1] - z[1] * w[0]"),
        ("circle-den", "den = 1 + t * t", "den = 2 + t * t"),
        ("circle-x", "return ((1 - t * t)", "return ((1 + t * t)"),
        ("circle-y", "2 * t * Q(1, den)", "3 * t * Q(1, den)"),
        ("left-anchor", "return (-r, Q(0))", "return (r, Q(0))"),
        ("right-anchor", "return (r, Q(0))", "return (r, Q(1))"),
        ("cap", "return max(1 + abs(head)", "return max(1 - abs(head)"),
        ("tail", "return max(abs(1 - abs(t)), Q(1))", "return abs(1 - abs(t))"),
        ("taxicab", "return sum(abs(t) for t in x)", "return abs(sum(x))"),
        ("block", "+ l1(b) ** 2", "+ l1(b) ** 3"),
        ("first-center", "return ((1 + a) ** 2", "return ((1 - a) ** 2"),
        ("second-center", "a * a + (1 + b) ** 2", "a * a + (1 - b) ** 2"),
        ("weak-error", "return r - err - delta", "return r + err - delta"),
        ("cumulative-error", "return err + 4 * delta", "return err + 3 * delta"),
        ("four-roots", "roots = ((1, 0),", "roots = ((0, 1),"),
        ("mesh", "cm(root, cs(Q(j, m)))", "cm(root, cs(Q(j, m + 1)))"),
        ("directions", "for j in range(m))", "for j in range(m + 1))"),
        ("inner", "return z[0] * w[0] + z[1] * w[1]", "return z[0] * w[0] - z[1] * w[1]"),
        ("support", "return [max(r, v) for v", "return [min(r, v) for v"),
        ("Haar-count", "Q(1, len(x))", "Q(1, 1 + len(x))"),
        ("phase-gain", "return r + (b - r) *", "return r + (b + r) *"),
        ("no-gain", "return r + (b - r) *", "return r - (b - r) *"),
        ("loss", "return [gamma - t for t", "return [t - gamma for t"),
        ("deficit", "return [max(0, t) for t", "return [abs(t) for t"),
        ("energy", "return sum(t * t for t in deficit", "return sum(t for t in deficit"),
        ("update", "return [u + v for u, v", "return [u - v for u, v"),
        ("oracle-weight", "return sum(u * v for u, v", "return sum(u + v for u, v"),
        ("wrong-oracle", "return max(rows, key=", "return min(rows, key="),
        ("lost-baseline", "tuple(max(r, cm(a, z)[0])", "tuple(min(r, cm(a, z)[0])"),
        ("mis-rotation", "tuple(max(r, cm(a, z)[0])", "tuple(max(r, cm(a, z)[1])"),
        ("refinement", "enumerate(old) if a >= beta", "enumerate(old) if a <= beta"),
        ("patterns", "product((-1, 1), repeat=n)", "product((0, 1), repeat=n)"),
    ]


def clean(src):
    need(src.isascii() and chr(13) not in src and src.endswith(chr(10)), "ASCII LF")
    need(max(map(len, src.splitlines())) <= 115 and not src.startswith("#!"), "layout")
    tree = ast.parse(src)
    for n in ast.walk(tree):
        need(not isinstance(n, (ast.Div, ast.Assert)), "syntax restriction")
        if isinstance(n, ast.Name):
            need(n.id != "flo" + "at", "forbidden name")
        if isinstance(n, ast.Constant):
            need(type(n.value).__name__ != "flo" + "at", "literal")
        if isinstance(n, ast.Attribute):
            need(n.attr not in ("write" + "_text", "bit" + "_count"), "forbidden operation")


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    clean(src)
    body, sep, rest = src.partition("def mutations():")
    need(bool(sep), "source boundary")
    for tag, old, new in mutations():
        need(body.count(old) == 1 and old != new, tag)
        mod = body.replace(old, new, 1) + sep + rest
        clean(mod)
        for flags in ([], ["-O"]):
            cmd = [sys.executable, "-B", "-S"] + flags + ["-", "--witness"]
            res = subprocess.run(cmd, input=mod, text=True, encoding="ascii", capture_output=True, check=False)
            need(res.returncode != 0 and "ValueError:" in res.stderr, "surviving or invalid mutant: " + tag)
    return len(mutations())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    n = cases()
    if sys.argv[1:] == ["--mutate"]:
        print("finite checks:", n, "| single-line mutants rejected in normal and optimized modes:", mutate())
    elif sys.argv[1:] in ([], ["--witness"]):
        print("finite checks:", n, "| dual-field phase averaging and slice refinement verified")
    else:
        raise ValueError("unsupported argument")


if __name__ == "__main__":
    main()
