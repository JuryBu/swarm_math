import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import ast
import inspect
from fractions import Fraction as F
from itertools import permutations
from math import factorial
from pathlib import Path


class CheckError(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise CheckError(tag)


def detcoeff(matrix):
    n = len(matrix)
    out = [0] * (n + 1)
    for p in permutations(range(n)):
        moved = [i for i in range(n) if p[i] != i]
        if any(matrix[i][p[i]] == 0 for i in moved):
            continue
        inversions = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        term = -1 if inversions % 2 else 1
        for i in moved:
            term *= matrix[i][p[i]]
        out[len(moved)] += term
    return tuple(out)


def labelled(n, edges, order):
    a = [[0] * n for _ in range(n)]
    for i, j in edges:
        x = 1 if order[i] < order[j] else -1
        a[i][j], a[j][i] = x, -x
    return a


def orbit_average(n, edges):
    hist = {}
    for p in permutations(range(n)):
        key = detcoeff(labelled(n, edges, p))
        hist[key] = hist.get(key, 0) + 1
    total = factorial(n)
    return hist, tuple(F(sum(row[k] * cnt for row, cnt in hist.items()), total)
                       for k in range(n + 1))


def deriv(p):
    out = [0] * (len(p) + 1)
    for k in range(1, len(p)):
        out[k - 1] += k * p[k]
        out[k + 1] -= k * p[k]
    return out


def cubic_bounds(x, h):
    # 1 < sqrt(34/15) < 2. At h=0 these bounds coincide.
    center = x**3 - 6*x**2 + 9*x - F(34, 15) + 3*h*h*x*(x-2)
    low_delta = 2*h**3 + h**6
    high_delta = 4*h**3 + h**6
    return center - high_delta, center - low_delta


def automorphisms(n, edges):
    es = {tuple(sorted(e)) for e in edges}
    return tuple(p for p in permutations(range(n))
                 if {tuple(sorted((p[i], p[j]))) for i, j in es} == es)


def cycle_det(signs):
    product = 1
    for v in signs:
        product *= v
    return 2 - 2 * product


def cyclic_desc(order):
    return sum(order[i] > order[(i + 1) % len(order)] for i in range(len(order)))


def matching_coeffs(roots, free):
    out = [1]
    for r in roots:
        nxt = [0] * (len(out) + 2)
        for j, value in enumerate(out):
            nxt[j] += value
            nxt[j + 2] += value * r * r
        out = nxt
    return tuple(out + [0] * free)


E = ((0, 1), (0, 2), (0, 3), (1, 2))
I = (0, 1, 2, 3)
C4 = ((0, 1), (1, 2), (2, 3), (3, 0))
C6 = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0))


def test(name, fn):
    if name == "detcoeff":
        a = [[0, 0, 0, 2], [0]*4, [0]*4, [-2, 0, 0, 0]]
        check(fn(a) == (1, 0, 4, 0, 0), "paw raw determinant")
        check(fn([[0, -3], [3, 0]]) == (1, 0, 9), "signed block")
    elif name == "labelled":
        check(fn(3, ((0, 2),), (2, 1, 0)) ==
              [[0, 0, -1], [0, 0, 0], [1, 0, 0]], "orientation")
        check(fn(2, ((0, 1),), (0, 1)) == [[0, 1], [-1, 0]], "skew")
    elif name == "orbit_average":
        h, avg = fn(4, C4)
        check(h == {(1, 0, 4, 0, 4): 8, (1, 0, 4, 0, 0): 16}, "C4 histogram")
        check(avg == (1, 0, 4, 0, F(4, 3)), "C4 coefficient")
    elif name == "deriv":
        check(fn([2, 3, -4]) == [3, -8, -3, 8], "ordinary derivative")
    elif name == "cubic_bounds":
        check(fn(1, F(0)) == (F(26, 15), F(26, 15)), "unperturbed")
        h = F(1, 20)
        check(fn(3, h) == (F(-430976003, 192000000),
                            F(-430928003, 192000000)), "perturbed interval")
    elif name == "automorphisms":
        check(fn(4, E) == (I, (0, 2, 1, 3)), "both paw automorphisms")
        check(len(fn(4, C4)) == 8, "dihedral C4")
    elif name == "cycle_det":
        check(fn((1, 1, 1, 1)) == 0, "positive cycle")
        check(fn((1, 1, 1, -1, 1, 1)) == 4, "negative cycle")
    elif name == "cyclic_desc":
        check(fn((0, 1, 2, 3)) == 1, "identity plus closing edge")
        check(fn((0, 2, 1, 3, 4, 5)) == 2, "swap witness")
    elif name == "matching_coeffs":
        check(fn((2, 3), 1) == (1, 0, 13, 0, 36, 0), "two blocks and isolated")
        check(fn((), 2) == (1, 0, 0), "empty matching")
    else:
        raise CheckError("missing test")


MUT = {
    "cycle_det": (("2 - 2 * product", "2 + 2 * product"), ("product *= v", "product *= abs(v)")),
    "cyclic_desc": (("order[i] > order", "order[i] < order"), ("(i + 1) %", "(i + 2) %")),
    "matching_coeffs": (("value * r * r", "value * r"), ("nxt[j + 2]", "nxt[j + 1]")),
    "detcoeff": (("term = -1 if", "term = 1 if"),
                 ("term *= matrix[i][p[i]]", "term *= abs(matrix[i][p[i]])")),
    "labelled": (("order[i] < order[j]", "order[i] > order[j]"),
                 ("= x, -x", "= x, x")),
    "orbit_average": (("hist.get(key, 0) + 1", "hist.get(key, 0) + 2"),
                      ("total = factorial(n)", "total = factorial(n - 1)")),
    "deriv": (("out[k - 1] += k", "out[k - 1] -= k"),
              ("out[k + 1] -= k", "out[k + 1] += k")),
    "cubic_bounds": (("low_delta = 2*", "low_delta = 3*"),
                     ("high_delta = 4*", "high_delta = 5*")),
    "automorphisms": (("} == es)", "} != es)"),
                      ("permutations(range(n))", "[tuple(range(n))]")),
}


def verify():
    path = Path(__file__)
    raw = path.read_bytes()
    check(b"\r" not in raw and raw.decode("utf-8").endswith("\n"), "text")
    for node in ast.walk(ast.parse(raw)):
        check(not isinstance(node, (ast.Div, ast.Assert)), "AST restrictions")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            check(not (isinstance(node.right, ast.UnaryOp) and
                       isinstance(node.right.op, ast.USub)), "negative exponent")
    for name, specs in MUT.items():
        fn = globals()[name]
        test(name, fn)
        src = inspect.getsource(fn)
        for a, b in specs:
            check(src.count(a) == 1, "non-unique mutant: " + a)
            ns = dict(globals())
            exec(compile(src.replace(a, b), name, "exec"), ns)
            try:
                test(name, ns[name])
            except CheckError:
                continue
            raise CheckError("surviving mutation " + a)
    au = automorphisms(4, E)
    x = ((0, 0, 0, 2), (0, 0, 0, 0), (0, 0, 0, 0), (-2, 0, 0, 0))
    check(all(x[p[i]][p[j]] == x[i][j] for p in au for i in range(4)
              for j in range(4)), "full equivariance")
    hist, avg = orbit_average(4, E)
    check(hist == {(1, 0, 4, 0, 1): 24} and avg[2] == detcoeff(x)[2], "paw target")
    hist, avg = orbit_average(6, C6)
    check(hist == {(1, 0, 6, 0, 9, 0, 0): 312,
                   (1, 0, 6, 0, 9, 0, 4): 408} and avg[-1] == F(34, 15), "C6")
    p = [0, 1]
    for n in range(1, 102):
        p = deriv(p)
        if n % 2:
            check(p[0] % 3 == 1, "mod-3 unit")
            if n >= 3:
                check(F(2*p[0], factorial(n)).denominator % 3 == 0, "factorial ratio")
    for h in (F(0), F(1, 20)):
        for u, sign in zip((0, 1, 3, 4), (-1, 1, -1, 1)):
            lo, hi = cubic_bounds(u, h)
            check(lo <= hi and (lo > 0 if sign == 1 else hi < 0), "C6 sign")
    for n in (4, 6, 8):
        es = tuple((i, (i + 1) % n) for i in range(n))
        orders = (tuple(range(n)), (0, 2, 1) + tuple(range(3, n)))
        for lab in orders:
            matrix = labelled(n, es, lab)
            signs = tuple(matrix[i][j] for i, j in es)
            expected = cycle_det(signs)
            check(expected == detcoeff(matrix)[-1], "literal signed determinant")
            check(expected == (4 if cyclic_desc(lab) % 2 else 0), "literal descents")
    for roots, free in (((2, 3), 1), ((1, 2, 4), 0), ((), 2)):
        n = 2 * len(roots) + free
        mat = [[0] * n for _ in range(n)]
        for i, r in enumerate(roots):
            mat[2*i][2*i+1], mat[2*i+1][2*i] = r, -r
        check(detcoeff(mat) == matching_coeffs(roots, free), "raw matching realization")
    print("PAW: 2/24 automorphisms; edge (1,2) flipped, X[1,2]=0; target=actual=4")
    print("C4[0,4]=[16,8]; C6[0,4]=[312,408]; both cubic endpoint signs -+-+")
    print("odd derivatives n=1..101 checked; 9 kernels, 18/18 CheckError mutations")
    print("MIRA_CYCLE_KERNELS_VERIFIED")


if __name__ == "__main__":
    verify()
