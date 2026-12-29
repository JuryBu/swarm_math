"""Finite exact witnesses, not a finite model of a non-reflexive dual tower."""
import ast
import sys
from fractions import Fraction as F
from itertools import product


def check(test, label):
    if not test:
        raise ValueError(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def tr(a):
    return tuple(zip(*a))


def mm(a, b):
    return tuple(tuple(dot(row, col) for col in tr(b)) for row in a)


def mv(a, v):
    return tuple(dot(row, v) for row in a)


def plus(a, b):
    return tuple(tuple(x + y for x, y in zip(ra, rb)) for ra, rb in zip(a, b))


def times(t, a):
    return tuple(tuple(t * x for x in row) for row in a)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def powmat(a, n):
    out = eye(len(a))
    for _ in range(n):
        out = mm(a, out)
    return out


def shear():
    # Every record is an eventually constant infinite diagonal: first n entries and a tail.
    for n in range(2, 11):
        ident = (1,) * (n + 1)
        p = (1,) + (0,) * n

        def u(x):
            return (x[0] - x[-1],) + x[1:]  # @shear

        def norm(x):
            return max(map(abs, u(x)))

        minus = tuple(-a for a in p)
        check(norm(ident) == norm(minus) == 1, "two unit vectors")
        for k in range(n + 1):
            cut = (1,) * k + (0,) * (n + 1 - k)
            xx = tuple(x + y - z for x, y, z in zip(ident, minus, cut))  # @cut
            check(norm(xx) == 1 + int(k > 0), "truncation defect versus zero cut")
            check(u(cut) == cut, "compact tail")
        for head in range(-4, 5):
            w = (1 + head,) + (0,) * (n - 1) + (1,)
            check(u(w)[0] == head and u(w)[-1] == 1, "shear quotient")


def rotation(c, s):
    return ((c, -s), (s, c))


def block():
    # A split map of unequal ranks is a surrogate for the noncanonical j and nonzero q.
    inc = ((1, 0), (0, 1), (0, 0))
    r = ((1, 0, 2), (0, 1, -1))
    j = tr(r)
    pi = tr(inc)
    check(mm(pi, j) == eye(2), "split left inverse")
    for b in (((2, 3), (-5, 1)), ((0, -2), (2, 1))):
        third = mm(inc, mm(tr(b), r))  # @third
        fourth = tr(third)
        for w in product(range(-1, 2), repeat=3):
            expected = mv(j, mv(b, mv(pi, w)))  # @fourth
            check(mv(fourth, w) == expected, "fourth factor")
            for f in ((1, 1, -2), (0, -1, 3)):
                check(dot(expected, f) == dot(w, mv(third, f)), "dual pairing")
    one = eye(2)
    p = ((1, 0), (0, 0))
    k = rotation(0, 1)
    for c, s in ((F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13))):
        v = rotation(c, s)
        va = rotation(F(7, 25), F(-24, 25))
        rr = mm(v, mm(p, tr(v)))  # @conjugate
        h = plus(plus(rr, times(-1, one)), times(-1, k))  # @drift
        for decay in (F(1, 5), F(3, 4), F(1)):
            # decay represents exp(-(t-a)); no transcendental evaluation is needed.
            e = plus(p, times(decay, plus(one, times(-1, p))))
            sol = mm(v, mm(e, tr(va)))  # @order
            dv = mm(times(-1, k), v)
            de = ((0, 0), (0, -decay))
            der = mm(plus(mm(dv, e), mm(v, de)), tr(va))
            check(der == mm(h, sol), "moving-frame derivative")
            lifted = plus(eye(3), mm(j, mm(plus(sol, times(-1, one)), pi)))  # @lift
            for z in ((1, 0), (0, -2)):
                y = mv(j, z)
                w = (y[0], y[1], y[2] + 3)
                ref = mv(j, mv(sol, z))
                check(mv(lifted, w) == (ref[0], ref[1], ref[2] + 3), "unchanged complement")


def travel():
    edges = (((-1, -1), (2, 0)), ((1, -1), (0, 2)), ((1, 1), (-2, 0)), ((-1, 1), (0, -2)))
    axes = ((1, 0), (-1, 0), (0, 1), (0, -1))
    ties = nonzero = edges_seen = 0
    for a, b in ((F(1), F(1)), (F(3, 4), F(2, 3)), (F(1, 2), F(1)), (F(5, 7), F(1))):
        faces = axes + tuple((i * a, j * b) for i, j in product((-1, 1), repeat=2))

        def norm(x):
            return max(dot(x, g) for g in faces)

        for start, d in edges:
            for m in (1, 2, 3, 5, 8, 11):
                for choice in (0, -1):
                    previous = None
                    total = F(0)
                    for i in range(m + 1):
                        w = tuple(x + F(i, m) * v for x, v in zip(start, d))
                        ff = norm(w)
                        gs = [g for g in faces if dot(g, w) == ff]
                        ties += int(len(gs) > 1)
                        g = gs[choice]
                        unit = tuple(F(x, ff) for x in w)
                        slope = dot(g, d)  # @slope
                        check(ff >= 1 and norm(unit) == 1 and abs(slope) <= 2, "square edge")
                        if previous is not None:
                            prev_unit, f0, a0 = previous
                            loss = 1 - dot(g, prev_unit)  # @loss
                            bound = F(slope - a0, m)  # @bound
                            check(loss == F(f0 - ff + F(slope, m), f0), "normalization")
                            check(0 <= loss <= bound, "local subgradient")
                            projection = tuple(dot(g, prev_unit) * x for x in unit)
                            check(norm(tuple(x - y for x, y in zip(projection, unit))) == loss, "projection")
                            nonzero += int(loss > 0)
                            total += loss
                        previous = unit, ff, slope
                    check(total <= F(4, m), "telescoped edge")
                    edges_seen += 1
    check(min(ties, nonzero) > 0, "kinks really hit")
    return edges_seen


def lproj():
    # Enumerate ALL ternary candidate 2x2 matrices; the column test is necessary and
    # sufficient for l1 norm splitting. It forces a diagonal with entries in [0,1].
    valid = []
    for a, b, c, d in product((-1, 0, 1), repeat=4):
        p = ((a, b), (c, d))
        if mm(p, p) != p:
            continue
        pc = plus(eye(2), times(-1, p))
        sizes = [sum(map(abs, x)) + sum(map(abs, y)) for x, y in zip(tr(p), tr(pc))]
        if sizes == [1, 1]:
            valid.append(p)
    check(len(valid) == 4, "all coordinate masks")
    for p, q in product(valid, repeat=2):
        check(mm(p, q) == mm(q, p), "commuting masks")
        diff = plus(p, times(-1, q))  # @difference
        sep = max(sum(map(abs, col)) for col in tr(diff))
        check(sep == int(p != q), "exact l1 separation")
        if p != q:
            witness = max(((1, 0), (0, 1)), key=lambda x: sum(map(abs, mv(diff, x))))
            v = mv(diff, witness)
            check(v == witness or v == tuple(-x for x in witness), "eigenspace witness")


def square(z):
    return dot(z, z)


def cmul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def euler():
    # Real phases +/-1 and rational complex unit phases as real 2x2 blocks.
    phases = ((1, 0), (-1, 0), (0, 1), (F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13)))
    examples = 0
    for phase, m, t in product(phases, (1, 2, 4, 9), (1, 2, 5)):
        c, s = phase
        u = F(t, m)
        k = F(1, 1 + u)  # @resolvent
        d = k ** m
        a = m * u * k ** (m + 1)  # @nilpotent
        op = ((k, 0, u*k*k*c, -u*k*k*s), (0, k, u*k*k*s, u*k*k*c), (0, 0, k, 0), (0, 0, 0, k))
        h = 1 + u
        naive = ((h, 0, -u*c, u*s), (0, h, -u*s, -u*c), (0, 0, h, 0), (0, 0, 0, h))
        check(mm(naive, op) == eye(4), "one-step inverse")
        actual = powmat(op, m)
        ref = ((d, 0, a*c, -a*s), (0, d, a*s, a*c), (0, 0, d, 0), (0, 0, 0, d))
        check(actual == ref, "Euler power")
        verts = ((1, 0), (1, F(1, 2)), (0, 1))
        upper = max(max(d*x+a*y, F(d*x+a*y, 2)+d*y) for x, y in verts)
        pred = max(d + F(a, 2), a)  # @polygon
        check(upper == pred and pred <= F(1, 1 + F(u, 2)) ** m, "inverse norm estimate")
        # For each vertex take first input phase theta and second phase one: both
        # terms in output one align. Squared complex moduli remain rational.
        for x, y in verts:
            first = mv(actual, (c*x, s*x, y, 0))[:2]
            check(square(first) == (d*x+a*y)**2, "phase attainment")
        # State at (0,1) with row (conj(theta)/2,1): detects theta*E with value +1/2.
        coeff = (F(c, 2), F(-s, 2))
        check(cmul(coeff, phase) == (F(1, 2), 0), "complex state")
        examples += 1
    return examples


def xzero():
    # Multiple finite heads of tail-dense u_n; the quotient plane is kept SYMBOLIC,
    # not replaced by a finite l-infinity space. l2 dual states on the quotient
    # must be collinear (equality in Cauchy-Schwarz).
    dirs = ((1, 0), (0, 1), (-1, 0), (F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13)))
    generator = ((0, -1), (1, 0))
    for aa, hh in product(dirs, repeat=2):
        g = mv(generator, hh)
        check(dot(hh, g) == 0, "skew operator")
        for mass in (F(0), F(1, 3), F(1)):
            # finite coordinates have extremal signs; norm attainment forces both summands to norm.
            evaluation = 1 - mass + mass * dot(aa, hh)
            tangent = mass * dot(aa, g)  # @tangent
            if evaluation == 1:
                check(tangent == 0, "state annihilation")
    aa = (1, 0)
    ga = mv(tr(generator), aa)  # @graph
    check(ga == (0, -1) and dot(ga, (0, 1)) != 0, "nonzero separating bilinear form")
    # A zero sequence has zero quotient coordinate; nonzero ga is not its graph value.
    for m in (1, 2, 5, 8):
        b = tuple(i * (-1)**i for i in range(m))
        signs = tuple(1 if x >= 0 else -1 for x in b)
        h = (3, 4)
        ah = (F(3, 5), F(4, 5))
        check(dot(b, signs) + dot(ah, h) == sum(map(abs, b)) + 5, "dual l1 lower bound")


def suite():
    shear()
    block()
    edges = travel()
    lproj()
    powers = euler()
    xzero()
    return "PASS shear; dual blocks; ODE; %d edge schedules; l1 masks; %d Euler powers; X0" % (edges, powers)


# Each replacement changes one mathematical expression, not the tests.
changes = (
    ("shear", "return (x[0] + x[-1],) + x[1:]"),
    ("cut", "xx = tuple(x + y + z for x, y, z in zip(ident, minus, cut))"),
    ("third", "third = mm(inc, mm(b, r))"),
    ("fourth", "expected = mv(j, mv(tr(b), mv(pi, w)))"),
    ("conjugate", "rr = mm(tr(v), mm(p, v))"),
    ("drift", "h = plus(plus(rr, times(-1, one)), k)"),
    ("order", "sol = mm(e, mm(v, tr(va)))"),
    ("lift", "lifted = mm(j, mm(sol, pi))"),
    ("slope", "slope = -dot(g, d)"),
    ("loss", "loss = 1 + dot(g, prev_unit)"),
    ("bound", "bound = F(a0 - slope, m)"),
    ("difference", "diff = plus(p, q)"),
    ("resolvent", "k = F(1, 1 + 2*u)"),
    ("nilpotent", "a = m * u * k ** m"),
    ("polygon", "pred = max(d + a, a)"),
    ("tangent", "tangent = mass * dot(aa, hh)"),
    ("graph", "ga = mv(generator, aa)"),
)


def mutants(source):
    lines = source.splitlines(True)
    killed = []
    for marker, replacement in changes:
        matches = [i for i, line in enumerate(lines) if line.rstrip().endswith("# @" + marker)]
        check(len(matches) == 1, "source marker: " + marker)
        i = matches[0]
        alt = lines[:]
        alt[i] = " " * (len(lines[i]) - len(lines[i].lstrip())) + replacement + "\n"
        ns = {"__name__": "mutant"}
        exec(compile("".join(alt), "<" + marker + ">", "exec"), ns)
        try:
            ns["suite"]()
        except ValueError as exc:
            killed.append(marker + ":" + str(exc))
        else:
            raise ValueError("survived: " + marker)
    print("MUTANTS %d/%d" % (len(killed), len(changes)))
    print("; ".join(killed))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    with open(__file__, "rb") as f:
        raw = f.read()
    src = raw.decode("ascii")
    check("\r" not in src and src.endswith("\n") and max(map(len, src.splitlines())) <= 115, "source form")
    forbidden = {"Div", "Assert"}
    for node in ast.walk(ast.parse(src)):
        check(type(node).__name__ not in forbidden, "arithmetic or test syntax")
        if isinstance(node, ast.Constant):
            check(isinstance(node.value, (int, str, bytes, type(None))), "inexact literal")
    check(sys.argv[1:] in ([], ["--mutate"]), "usage")
    print(suite())
    if sys.argv[1:]:
        mutants(src)


if __name__ == "__main__":
    main()
