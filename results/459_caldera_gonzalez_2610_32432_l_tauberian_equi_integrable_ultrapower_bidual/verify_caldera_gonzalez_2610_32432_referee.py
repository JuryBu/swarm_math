"""Exact finite shadows of order intervals, lattice slices and graph duality."""
import ast
import itertools as it
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def need(condition, name):
    if not condition:
        raise Bad(name)


def positive(a):
    return max(a, 0)  # K01


def cap(x, u):
    return min(u, max(-u, x))  # K02


def h1(x, u):
    return sum(positive(abs(a) - b) for a, b in zip(x, u))  # K03


def hinf(x, u):
    return max(positive(abs(a) - b) for a, b in zip(x, u))  # K04


def cut(z, others):
    return positive(z - max(others))  # K05


def removed(z, others):
    return min(z, max(others))  # K06


def envelope(z, others):
    return sum(min(z, b) for b in others)  # K07


def budget(n, k):
    return Q(k, 1 << (n - 1))  # K08


def weight(j):
    return Q(1, 1 << j)  # K09


def dot(row, x):
    return row[0] * x[0] + row[1] * x[1]  # K10


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]  # K11


def row_scale(row, t):
    return (Q(row[0], t), Q(row[1], t))  # K12


def scale(k, x):
    return tuple(k * a for a in x)  # K13


def diff(x, y):
    return tuple(a - b for a, b in zip(x, y))  # K14


def fac(R):
    return 2 * R  # K15


def translate(u, centers, R):
    return tuple(2 * R * a + sum(abs(c[i]) for c in centers) for i, a in enumerate(u))  # K16


def amp(t):
    return min(t, 1)  # K17


def norminf(x):
    return max(map(abs, x))


def small():
    # Hand-computable adversarial values: primary oracles do not share the kernels.
    need(positive(-4) == 0 and positive(3) == 3, "positive")
    need([cap(a, 2) for a in (-5, -1, 0, 1, 5)] == [-2, -1, 0, 1, 2], "clamp")
    need(h1((-4, 3), (1, 2)) == 4 and hinf((-4, 3), (1, 2)) == 3, "distance")
    need(cut(6, [2, 4]) == 2 and cut(3, [4, 7]) == 0, "winner")
    need(removed(3, [1, 6]) == 3 and removed(7, [1, 6]) == 6, "overlap")
    need(envelope(3, [1, 6]) == 4, "meet sum")
    need(budget(4, 3) == Q(3, 8) and weight(4) == Q(1, 16), "tail")
    need(dot((2, -3), (-4, 5)) == -23 and det((2, -3), (-4, 5)) == -2, "signed matrix")
    need(row_scale((2, -3), Q(2, 7)) == (7, Q(-21, 2)), "graph")
    need(scale(-3, (1, -4)) == (-3, 12) and diff((1, 4), (-2, -3)) == (3, 7), "rescale")
    need(fac(Q(3, 5)) == Q(6, 5), "factor")
    need(translate((2, 1), [(-1, 2), (3, -5)], 2) == (12, 11), "translate")
    need(amp(3) == 1 and amp(Q(2, 3)) == Q(2, 3), "identity")


def intervals():
    n = 0
    for x in it.product(range(-3, 4), repeat=2):
        for u in it.product(range(4), repeat=2):
            ys = list(it.product(*(range(-b, b + 1) for b in u)))
            cl = tuple(cap(a, b) for a, b in zip(x, u))
            for f, g in ((h1, lambda y: sum(map(abs, y))), (hinf, norminf)):
                exact = min(g(diff(y, x)) for y in ys)
                need(f(x, u) == exact == g(diff(cl, x)), "box distance")
                n += 1
    return n


def overlaps():
    n = 0
    for zs in it.product(range(5), repeat=4):
        ws = []
        for j, z in enumerate(zs):
            ns = [b for i, b in enumerate(zs) if i != j]
            w = cut(z, ns)
            need(0 <= w <= z and z - w == removed(z, ns) <= envelope(z, ns), "finite disjointification")
            ws.append(w)
        need(sum(w > 0 for w in ws) <= 1, "pointwise disjoint")
        n += 1
    # A common witness coordinate with three almost disjoint atoms of mass one.
    for i in range(3, 19):
        q = Q(1, i)
        rows = [[1 if j == k else q for k in range(3)] for j in range(3)]
        ww = [[cut(row[k], [v[k] for l, v in enumerate(rows) if l != j]) for k in range(3)]
              for j, row in enumerate(rows)]
        need(all(sum(w) == 1 - q for w in ww), "common coordinate")
        need(all(sum(min(a, b) for a, b in zip(z, y)) == 0 for z, y in it.combinations(ww, 2)), "supports")
        n += 1
    return n


def dyadic():
    ncase = 0
    for mode in range(6):
        for n in range(1, 11):
            m = n + 3
            # Unit l1 vectors, then a constant infinite tail so s is exact, not truncated.
            rows = [((0, 0) if mode == 0 and j < n else
                    ((-1, 0), (0, -1), (Q(1, 3), Q(-2, 3)), (Q(1, 2), Q(1, 2)))[(mode * j + j) % 4])
                    for j in range(1, m + 1)]
            if mode == 0:
                rows[n - 1:] = [(1, 0)] * (m + 1 - n)
            prev = tuple(sum(weight(j) * abs(rows[j - 1][d]) for j in range(1, n)) for d in range(2))
            s = tuple(sum(weight(j) * abs(rows[j - 1][d]) for j in range(1, m + 1))
                      + weight(m) * abs(rows[-1][d]) for d in range(2))
            x = rows[n - 1]
            for k in range(1, n + 1):
                p = h1(x, scale(n, prev))
                q = h1(x, scale(k, prev))
                r = h1(x, scale(k, s))
                b = budget(n, k)
                need(p <= q <= r + k * sum(abs(y) for y in diff(s, prev)) <= r + b, "dyadic chain")
                if mode == 0 and b <= 1:
                    need(p == r + b, "sharp geometric tail")
                ncase += 1
    return ncase


def vertices(gens):
    # Vertices of {|g.x|<=1}. Solve two active constraints, retain feasible solutions.
    out = set()
    for a, b in it.combinations(gens, 2):
        d = det(a, b)
        if not d:
            continue
        for p, q in it.product((-1, 1), repeat=2):
            x = (Q(p * b[1] - q * a[1], d), Q(a[0] * q - b[0] * p, d))
            if all(abs(dot(r, x)) <= 1 for r in gens):
                out.add(x)
    need(len(out) >= 4, "full-dimensional polygon")
    return out


def dual_min(gens, f):
    # Dual extension norm: minimum l1 coefficient mass with sum lambda_i*g_i=f.
    # With two equality constraints a basic optimum uses at most two signed atoms.
    vals = []
    for a, b in it.combinations(gens, 2):
        d = det(a, b)
        if d:
            vals.append(abs(Q(det(f, b), d)) + abs(Q(det(a, f), d)))
    return min(vals)


def graphs():
    mats = [((0, 0), (0, 0)), ((1, 2), (-2, -4)), ((1, 0), (0, Q(1, 10**9))),
            ((2, 1), (1, Q(500000001, 10**9))), ((0, 3), (-2, 1))]
    count = 0
    for mat in mats:
        for t in (Q(1, 7), Q(3, 2), Q(2, 10**9)):
            gens = [(1, 0), (0, 1)] + [row_scale(a, t) for a in mat]
            vs = vertices(gens)
            pol = vertices(vs)
            for f in it.product(range(-2, 3), repeat=2):
                need(max(dot(f, v) for v in vs) == dual_min(gens, f), "dual LP")
                count += 1
            for v in list(vs) + list(it.product((-2, -1, 0, 1, 2), repeat=2)):
                px = max(norminf(v), Q(max(abs(a * v[0] + b * v[1]) for a, b in mat), t))
                recovered = max(dot(f, v) for f in pol)
                need(px == recovered, "bidual polar")
                need((recovered <= 1) == (norminf(v) <= 1 and all(abs(dot(g, v)) <= t for g in mat)), "slice")
                count += 1
    return count


def nets():
    count = 0
    for R in (Q(1, 2), Q(3, 2), Q(2)):
        for t in (Q(1, 4), Q(1, 2), Q(3, 4)):
            eta = t
            # T(x1,x2)=x1, l-infinity lattice; bound kernel coordinate by one.
            u = (0, 1)
            pts = [scale(Q(R, 4), x) for x in it.product(range(-4, 5), repeat=2)]
            centers = []
            for x in pts:
                if all(abs(x[0] - c[0]) > 2 * R * t for c in centers):
                    centers.append(x)
            rad = fac(R)
            v = translate(u, centers, R)
            for x in pts:
                c = min(centers, key=lambda a: abs(x[0] - a[0]))
                z = scale(Q(1, rad), diff(x, c))
                need(abs(z[0]) <= t and norminf(z) <= 1 and hinf(z, u) <= eta, "net slice")
                k = tuple(cap(a, b) for a, b in zip(z, u))
                y = tuple(a + rad * b for a, b in zip(c, k))
                need(all(abs(a) <= b for a, b in zip(y, v)), "translated interval")
                need(norminf(diff(x, y)) <= 2 * R * eta and hinf(x, v) <= 2 * R * eta, "translated error")
                count += 1
            need(norminf(diff((0, R), (0, -R))) == rad, "diameter sharp")
            if t <= Q(1, 2):
                c = (0, 0)
                x = (2 * R * t, 0)
                need(norminf(x) <= R and hinf(x, translate(u, [c], R)) == rad * eta, "net error sharp")
    return count


def hilbert():
    count = 0
    for t in (Q(1, 64), Q(1, 5), Q(1), Q(7)):
        a = amp(t)
        for n in (3, 11, 41):
            u = [Q(1, (i + 1)**2) for i in range(n)] + [0]
            x = [0] * n + [a]
            need(sum(i * i for i in x) <= min(t * t, 1), "Hilbert slice membership")
            need(sum(max(abs(i) - j, 0)**2 for i, j in zip(x, u)) == a * a, "new-coordinate gap")
            # For general ell2 u, at most 4||u||^2/a^2 coordinates can be >= a/2.
            large = sum(j >= Q(a, 2) for j in u)
            need(large * a * a <= 4 * sum(j * j for j in u), "large-coordinate count")
            count += 1
    return count


def mutant_tests(src):
    # Only executable kernel lines are replaced. The independent hand/stress oracles are unchanged.
    changes = [
        (1, "max", "min"), (1, "a, 0", "a, 1"),
        (2, "min(u,", "max(u,"), (2, "-u", "u"),
        (3, "abs(a)", "a"), (3, "- b", "+ b"),
        (4, "max(", "sum("), (4, "- b", "+ b"),
        (5, "max", "min"), (5, "z -", "z +"),
        (6, "min(z", "max(z"), (6, "max(others)", "min(others)"),
        (7, "sum(", "max("), (7, "min(", "max("),
        (8, "n - 1", "n"), (8, "Q(k,", "Q(1,"),
        (9, "<< j", "<< (j - 1)"), (9, "Q(1,", "Q(3,"),
        (10, " + ", " - "), (10, "row[1]", "row[0]"),
        (11, " - ", " + "), (11, "b[1]", "b[0]"),
        (12, "row[0], t", "row[0], 1"), (12, "row[1], t", "row[0], t"),
        (13, "k * a", "k + a"), (14, "a - b", "b - a"),
        (15, "2 * R", "R"), (16, "2 * R", "R"), (16, "abs(c[i])", "c[i]"),
        (17, "min", "max"), (17, "t, 1", "t, 0"),
    ]
    lines = src.splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as tmp:
        for j, (idx, old, new) in enumerate(changes, 1):
            mark = "  # K%02d" % idx
            where = [i for i, l in enumerate(lines) if l.rstrip().endswith(mark)]
            need(len(where) == 1, "mutation location")
            i = where[0]
            need(lines[i].count(old) == 1, "mutation ambiguity")
            changed = list(lines)
            changed[i] = changed[i].replace(old, new)
            path = Path(tmp).joinpath("physical_%02d.py" % j)
            path.write_bytes("".join(changed).encode("ascii"))
            for opts in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opts + [str(path)]
                p = subprocess.run(cmd, capture_output=True, timeout=60)
                need(p.returncode == 1 and p.stderr == b"" and p.stdout.startswith(b"FAIL "),
                     "mutation escaped %02d" % j)
    print("physical=%d normal=%d optimized=%d stderr=0" % ((len(changes),) * 3))


def main():
    data = Path(__file__).read_bytes()
    src = data.decode("ascii")
    need(b"\r" not in data and data.endswith(b"\n") and not data.startswith(b"#!"), "format")
    need(max(map(len, src.splitlines())) <= 115, "width")
    for n in ast.walk(ast.parse(src)):
        need(not isinstance(n, (ast.Div, ast.Assert)), "forbidden syntax")
        need(not (isinstance(n, ast.Constant) and isinstance(n.value, float)), "float")
    need(sys.argv[1:] in ([], ["--mutations"]), "arguments")
    small()
    for f in (intervals, overlaps, dyadic, graphs, nets, hilbert):
        print("%s=%d" % (f.__name__, f()))
    print("PASS exact finite analogues")
    if sys.argv[1:]:
        mutant_tests(src)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print("FAIL %s" % e)
        sys.exit(1)
