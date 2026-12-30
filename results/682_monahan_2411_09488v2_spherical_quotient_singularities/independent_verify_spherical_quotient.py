import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


class WrongMath(Exception):
    pass


def ck(label, actual, expected):
    if actual != expected:
        raise WrongMath((label, actual, expected))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def det(rows):
    if not rows:
        return 1
    if len(rows) == 1:
        return rows[0][0]
    ans = 0
    for j, a in enumerate(rows[0]):
        if a:
            minor = [r[:j] + r[j + 1:] for r in rows[1:]]
            ans += (-1) ** j * a * det(minor)
    return ans


def smith(rows, n):
    prev = 1
    out = []
    for s in range(1, min(n, len(rows)) + 1):
        g = 0
        for rr in itertools.combinations(rows, s):
            for cols in itertools.combinations(range(n), s):
                g = math.gcd(g, det([[r[j] for j in cols] for r in rr]))
        if not g:
            break
        out.append(g // prev)
        prev = g
    return tuple(out)


def check_smith():
    # Determinantal divisors vs actual annihilator-character counts modulo k.
    matrices = [([], 3), ([[0, 0]], 2), ([[2, 2, 2], [0, 6, 6]], 3),
                ([[2, 4], [6, 8], [4, 12]], 2), ([[2, 2, 0], [0, 4, 4], [0, 0, 12]], 3)]
    for rows, n in matrices:
        inv = smith(rows, n)
        for k in range(2, 10):
            pts = itertools.product(range(k), repeat=n)
            count = sum(all(dot(row, p) % k == 0 for row in rows) for p in pts)
            predicted = k ** (n - len(inv)) * math.prod(math.gcd(k, f) for f in inv)
            ck("characters", predicted, count)
    ck("empty", smith([], 0), ())
    ck("rank-two", smith([[2, 2, 2], [0, 6, 6]], 3), (2, 6))


def proj(pt, twist, d):
    return (pt[0] - twist * pt[2]) % d


def complements():
    for d in range(2, 12):
        for twist in range(-4, 5):
            rows = [[d, -2, 0], [0, 1, 0], [twist, 0, 1]]
            ck("index", math.prod(smith(rows, 3)), d)
            ck("split", proj(rows[-1], twist, d), 0)
            ck("old-meridians", [proj(r, twist, d) for r in rows[:2]], [0, 0])
            ck("on-torsion", [proj((x, -2, 0), twist, d) for x in range(d)], list(range(d)))
            for j in range(-2, 3):
                for x in range(-d, d):
                    belongs = any(twist * j + i * d == x for i in range(-8, 9))
                    ck("kernel membership", proj((x, 0, j), twist, d) == 0, belongs)
    ck("distinct-covers", [proj((0, 0, 1), t, 5) for t in (0, 1)], [0, 4])


def jac_vertex(n, m):
    linrank = int(m == 1)
    return n + 1 - linrank


def weight_basis(a, b, d):
    return (a + 2 * b) % d == 0


def scalar_orders(d):
    return ((d, -2), (0, 1))


def bounded_tuples(total, n):
    if n == 1:
        yield (total,)
    else:
        for j in range(total + 1):
            for tail in bounded_tuples(total - j, n - 1):
                yield (j,) + tail


def valuation(m, a, b):
    return 2 * a <= m * b


def order_on_arc(m, a, b):
    return min(a, m * b - a)


def primitive(m):
    g = math.gcd(2, m)
    return (2 // g, -m // g)


def radical_rank(n):
    # On x=0, restricted quadratic part in w has n-2 independent squares.
    return n - 2


def scalar():
    for d in range(1, 9):
        rows = scalar_orders(d)
        ck("scalar-Smith", smith(rows, 2), (1, d))
        for a, b in itertools.product(range(-7, 8), repeat=2):
            # Membership by finite enumeration of x^d and q/x^2 coordinates.
            desc = any((d * k - 2 * b, b) == (a, b) for k in range(-24, 25))
            ck("characters", weight_basis(a, b, d), desc)
            if desc:
                k = (a + 2 * b) // d
                ck("actual orders", (dot(rows[0], (k, b)), dot(rows[1], (k, b))), (a, b))
    for n, d, j in itertools.product(range(3, 6), range(1, 4), range(4)):
        total = d * j
        ck("Hilbert", sum(1 for u in bounded_tuples(total, n)), math.comb(total + n - 1, n - 1))


def finite_orbits(labels, swap):
    unused = set(labels)
    out = []
    while unused:
        v = min(unused)
        orb = {v, swap(v)}
        unused.difference_update(orb)
        out.append(tuple(sorted(orb)))
    return sorted(out)


def type_at(alpha, roots, sp):
    if alpha in sp:
        return "p"
    if alpha in roots:
        return "a"
    if tuple(2 * x for x in alpha) in roots:
        return "double"
    return "b"


def shared(a, b, roots, orth):
    s = tuple(x + y for x, y in zip(a, b))
    half = tuple(Q(x, 2) for x in s)
    return orth and (s in roots or half in roots)


def labels_for_a(old, added, coroot):
    result = dict(old)
    for alpha in added:
        for sign in ("+", "-"):
            result[(alpha, sign)] = tuple(Q(t, 2) for t in coroot[alpha])
    return result


def color_tests():
    a, b = (1, 0), (0, 1)
    ck("no colour", type_at(a, set(), {a}), "p")
    ck("doubled", type_at(a, {(2, 0)}, set()), "double")
    ck("simple", type_at(a, {a}, set()), "a")
    ck("ordinary", type_at(a, {(1, 1)}, set()), "b")
    for r in [(1, 1), (Q(1, 2), Q(1, 2))]:
        ck("orthogonal pair", shared(a, b, {r}, True), True)
        ck("orthogonal guard", shared(a, b, {r}, False), False)
        for x in (a, b):
            ck("no b->a on joint ray", type_at(x, {r}, set()), "b")
    ck("no joint ray", shared(a, b, {a}, True), False)
    # Rational ray at a survives; only allowed primitives on a simple support are a and 2a.
    cands = [(x, 0) for x in (1, 2)]
    for low, high in [(1, 1), (2, 2), (2, 1)]:
        lo = min(r for r in cands if r[0] % low == 0)
        hi = min(r for r in cands if r[0] % high == 0)
        changes = type_at(a, {lo}, set()) != type_at(a, {hi}, set())
        ck("only halving", changes, (low, high) == (2, 1))
    old = {"inherited": (2, -1)}
    plus = labels_for_a(old, (a,), {a: (2, 0)})
    ck("distinct new labels", len(plus), 3)
    ck("inherited", plus["inherited"], (2, -1))
    ck("half-coroot", [plus[(a, s)] for s in ("+", "-")], [(1, 0), (1, 0)])
    ck("node involution", finite_orbits((-1, 1), lambda x: -x), [(-1, 1)])
    ck("node pullback x=0", [w for w in range(-4, 5) if w*w == 9], [-3, 3])
    upstairs = [(1, 0), (1, 0), (0, 1)]
    downstairs = [(2, 0), (0, 1)]
    ck("node H1 upstairs", smith(upstairs, 2), (1, 1))
    ck("node H1 downstairs", smith(downstairs, 2), (1, 2))
    ck("node free class rank", len(upstairs) - len(smith(upstairs, 2)), 1)
    ck("node class downstairs", len(downstairs) - len(smith(downstairs, 2)), 0)
    ck("node upstairs", basis_test(upstairs, 2), False)
    ck("node downstairs", basis_test(downstairs, 2), False)


def vertex(hyper, rhs):
    den = det(hyper)
    if not den:
        return None
    ans = []
    for j in range(len(hyper)):
        alt = [list(r) for r in hyper]
        for i, v in enumerate(rhs):
            alt[i][j] = v
        ans.append(Q(det(alt), den))
    return tuple(ans)


def feasible(x, rows):
    return all(dot(x, r) >= b for r, b in rows)


def lp(rows, coeff, roots):
    # t >= 0; A*t >= -c. Check improving recession rays before enumerating vertices.
    dim = len(roots)
    base = sum(c - 1 for c in coeff)
    if dim == 0:
        return Q(base)
    mat = [tuple(dot(v, root) for root in roots) for v in rows]
    obj = tuple(map(sum, zip(*mat)))
    cons = [(r, -c) for r, c in zip(mat, coeff)]
    cons += [(tuple(int(i == j) for i in range(dim)), 0) for j in range(dim)]
    best = None
    rec = [(r, 0) for r, b in cons]
    for block in itertools.combinations(cons, dim - 1):
        for j in range(dim):
            unit = tuple(int(i == j) for i in range(dim))
            ray = vertex([r for r, b in block] + [unit], [0] * len(block) + [1])
            if ray is not None and feasible(ray, rec) and dot(obj, ray) > 0:
                return None
    for block in itertools.combinations(cons, dim):
        v = vertex([r for r, b in block], [b for r, b in block])
        if v is not None and feasible(v, cons):
            score = base + dot(obj, v)
            best = score if best is None else max(best, score)
    return best


def basis_test(rows, n):
    return smith(rows, n) == (1,) * len(rows)


def quad_roots(n):
    # Positive roots of B_l or D_l; remove the simple root at the isotropic-line parabolic.
    rank = n // 2
    roots = []
    for i in range(rank):
        for j in range(i + 1, rank):
            for s in (-1, 1):
                roots.append(tuple(int(k == i) + s * int(k == j) for k in range(rank)))
        if n % 2:
            roots.append(tuple(int(k == i) for k in range(rank)))
    return [r for r in roots if r[0] != 0]


def closed_mark(m):
    # Standard orthogonal diagram (B_l,D_l), marked closed root 2e_1 = wt(x^2/z^m).
    return (2, -m)


def classical(mark, invariant, extra=()):
    return dot(mark, invariant) == -1 and all(dot(v, mark) == 0 for v in extra)


def compare_tests():
    axes = [(1, 0), (0, 1)]
    for n in range(5, 14):
        pr = quad_roots(n)
        kappa = list(map(sum, zip(*pr)))
        coeff = kappa[0] - kappa[1]
        ck("quadric Fano index", coeff, n - 2)
        ck("quadric dimension", len(pr), n - 2)
        for m in range(1, 18):
            p = primitive(m)
            ck("primitive", math.gcd(*p), 1)
            ck("normal incidence", dot(p, (m, 2)), 0)
            ck("integral", basis_test(axes, 2), True)
            ck("Jacobian", jac_vertex(n, m) == n, m == 1)
            ck("restricted rank", radical_rank(n), len(pr))
            L = lp(axes, [coeff, 1], [p])
            expected = n - 3 + max(Q(0), Q(2 - m, m))
            ck("numeric optimum", L, expected)
            ck("normalization invariance", L, lp(axes, [coeff, 1], [closed_mark(m)]))
            ck("classical vs numerical", classical(closed_mark(m), axes[1]), L == len(pr))
            ck("Jacobian vs LP", L == len(pr), jac_vertex(n, m) == n)
            for a, b in itertools.product(range(-4, 5), repeat=2):
                ck("invariant chamber", valuation(m, a, b), dot(p, (a, b)) <= 0)
                ck("generic arc", order_on_arc(m, a, b) == a, valuation(m, a, b))
    ck("marked/multiple", classical((2, -1), (0, 1), ((1, 2),)), True)
    ck("marked/bad extra", classical((2, -1), (0, 1), ((1, 1),)), False)
    ck("toric skeleton blind", lp([(1, 0), (1, 2)], [1, 1], []), 0)
    ck("toric downstairs", basis_test([(1, 0), (1, 2)], 2), False)
    ck("toric cover", basis_test(axes, 2), True)
    # Genuine two-dimensional polyhedron with fractional maximizer.
    ck("LP fractional", lp([(3, 3), (-2, 0), (0, -2)], [1, 1, 1], axes), Q(1))
    ck("LP unbounded", lp([(1, 0)], [1], axes), None)



def assign_marks(marks, rays):
    # Exhaustion over injections of marked roots into different uncolored rays.
    for assignment in itertools.permutations(range(len(rays)), len(marks)):
        if all(dot(w, r) == -int(j == assignment[i])
               for i, w in enumerate(marks) for j, r in enumerate(rays)):
            return True
    return False


def products():
    # Product of independent orthogonal charts: the LP is a sum of the two LPs.
    rows = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    for m, q in itertools.product(range(1, 5), repeat=2):
        marks = [(2, -m, 0, 0), (0, 0, 2, -q)]
        s = lp(rows, [3, 1, 4, 1], marks)
        ck("product LP vs diagram", assign_marks(marks, [rows[1], rows[3]]), s == 7)
        ck("product LP vs Jacobians", s == 7, m == q == 1)
    ck("one shared ray cannot mark both", assign_marks([(1, 0), (0, 1)], [(-1, -1)]), False)
    ck("unmarked rays", assign_marks([(1, 0)], [(-1, 0), (0, -1)]), True)
    sq = [(1, 0, 1), (0, 1, 1), (-1, 0, 1), (0, -1, 1)]
    ck("toric non-simplicial", len(smith(sq, 3)) < len(sq), True)
    # Group-type rank-one space SL2 under SL2 x SL2: on the open cell the
    # two coroots evaluate equally on omega_left + omega_right.
    for power in (1, 2):
        char = (power, power)
        ck("joint color order", dot(char, (1, 0)), dot(char, (0, 1)))
        root = (Q(power, 2), Q(power, 2))
        ck("joint pair survives central isogeny", shared((1, 0), (0, 1), {root}, True), True)

def topology():
    # Radial identity in a diagonal representation, with both signs, checked over Q.
    for w in ((1, 3), (-2, 3), (-2, -4)):
        for x, y in itertools.product(range(-3, 4), repeat=2):
            b = w[0]*x*x + w[1]*y*y
            if b:
                Y = (Q(w[0]*x, 2*b), Q(w[1]*y, 2*b))
                ck("radial derivative", 2 * dot((x, y), Y), 1)
    # Monodromy image acts on deck group by translations, not conjugation.
    for d in range(1, 14):
        for s in range(d):
            comps = math.gcd(s, d)
            orbit = {(i*s) % d for i in range(d)}
            ck("component count", d // len(orbit), comps)
            ck("transitive", orbit == set(range(d)), comps == 1)


def all_checks():
    ck("det sign", det([[0, 1], [3, 2]]), -3)
    check_smith()
    complements()
    scalar()
    color_tests()
    compare_tests()
    topology()
    products()

MUTATIONS = [
    ("return sum(a * b for a, b in zip(x, y))", "return sum(a + b for a, b in zip(x, y))"),
    ("return rows[0][0]", "return -rows[0][0]"),
    ("ans += (-1) ** j * a * det(minor)", "ans += a * det(minor)"),
    ("out.append(g // prev)", "out.append(g)"),
    ("prev = g", "prev = 1"),
    ("return (pt[0] - twist * pt[2]) % d", "return (pt[0] + twist * pt[2]) % d"),
    ("linrank = int(m == 1)", "linrank = int(m == 2)"),
    ("return (a + 2 * b) % d == 0", "return (a + b) % d == 0"),
    ("return ((d, -2), (0, 1))", "return ((d, -1), (0, 1))"),
    ("for j in range(total + 1):", "for j in range(total):"),
    ("return 2 * a <= m * b", "return 2 * a < m * b"),
    ("return min(a, m * b - a)", "return max(a, m * b - a)"),
    ("g = math.gcd(2, m)", "g = 1"),
    ("return n - 2", "return n - 1"),
    ('return "p"', 'return "b"'),
    ('return "double"', 'return "b"'),
    ('return "a"', 'return "double"'),
    ("return orth and (s in roots or half in roots)", "return orth and s in roots"),
    ("orb = {v, swap(v)}", "orb = {v}"),
    ('for sign in ("+", "-"):', 'for sign in ("+",):'),
    ("result[(alpha, sign)] = tuple(Q(t, 2) for t in coroot[alpha])",
     "result[(alpha, sign)] = tuple(coroot[alpha])"),
    ("ans.append(Q(det(alt), den))", "ans.append(Q(det(alt), abs(den)))"),
    ("return all(dot(x, r) >= b for r, b in rows)", "return all(dot(x, r) > b for r, b in rows)"),
    ("base = sum(c - 1 for c in coeff)", "base = sum(coeff)"),
    ("return smith(rows, n) == (1,) * len(rows)", "return all(i == 1 for i in smith(rows, n))"),
    ("if n % 2:", "if not n % 2:"),
    ("return [r for r in roots if r[0] != 0]", "return [r for r in roots if r[-1] != 0]"),
    ("return (2, -m)", "return (2, m)"),
    ("return dot(mark, invariant) == -1 and all(dot(v, mark) == 0 for v in extra)",
     "return dot(mark, invariant) == -1"),
    ("Y = (Q(w[0]*x, 2*b), Q(w[1]*y, 2*b))", "Y = (Q(w[0]*x, b), Q(w[1]*y, b))"),
    ("orbit = {(i*s) % d for i in range(d)}", "orbit = {(i+s) % d for i in range(d)}"),
]


def source_rules(data):
    data.decode("ascii")
    ck("LF", b"\r" not in data and data.endswith(b"\n"), True)
    ck("no shebang", data.startswith(b"#!"), False)
    ck("width", max(map(len, data.splitlines())) <= 115, True)
    tree = ast.parse(data)
    for node in ast.walk(tree):
        ck("AST", isinstance(node, (ast.Div, ast.Assert)), False)
        if isinstance(node, ast.Constant):
            ck("float", isinstance(node.value, float), False)
    ck("forbidden method", b".bit" + b"_count" in data, False)
    ck("forbidden writer", b"Path." + b"write_text" in data, False)


def mutate(data):
    lines = data.decode("ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory(prefix="spherical-check-") as dirname:
        path = pathlib.Path(dirname, "trial.py")
        for old, new in MUTATIONS:
            ids = [i for i, line in enumerate(lines) if line.strip() == old]
            ck("unique mutation target", len(ids), 1)
            other = list(lines)
            i = ids[0]
            other[i] = lines[i].replace(old, new)
            ck("different source", other != lines, True)
            path.write_bytes("".join(other).encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            p = subprocess.run(args + [str(path), "--trial"], capture_output=True, timeout=25)
            ck("math failure", (p.returncode, p.stdout, p.stderr.startswith(b"WrongMath:")), (7, b"", True))
            ck("no success in mutant", b"PASS" in p.stderr, False)
    ck("physical mutation count", len(MUTATIONS) >= 22, True)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    data = pathlib.Path(__file__).read_bytes()
    if sys.argv[1:] != ["--trial"]:
        source_rules(data)
    try:
        all_checks()
    except WrongMath as exc:
        print("WrongMath:", exc, file=sys.stderr)
        return 7
    if sys.argv[1:] == ["--mutate"]:
        mutate(data)
    elif sys.argv[1:] not in ([], ["--trial"]):
        return 2
    print("PASS: lattices, colors, monodromy, radial identity, quadric families, exact LP")
    return 0


if __name__ == "__main__":
    sys.exit(main())
