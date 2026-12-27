"""Exact audit of the finite identities; it is not a formalization of adjunction."""
import ast
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def check(test, code):
    if not test:
        raise Failed(code)


def window(d):
    hcap = 1 if d < 4 else 2 + int(d == 6)
    kcap = 0 if d == 0 else 1 + int(d >= 5)
    return [(h, k, 7 - d + k, 6 - d + h) for h in range(1, hcap + 1) for k in range(kcap + 1)]


def section_bound(degree):
    if degree < 0:
        return 0
    if degree < 4:
        return 1
    return max(1, divmod(degree, 2)[0])


def genus_plane(degree):
    return divmod((degree - 1) * (degree - 2), 2)[0]


def genus_product(a, b, base):
    return a * base + (a - 1) * (b - 1)


def petri(d, e):
    n = 9 - d
    kernel_degree = 13 - d - e
    return 2 * n - section_bound(kernel_degree)


def discrepancy(d, k, b, t):
    n = 7 - d + k
    return (n - k) * t - b


def numerics():
    counts = []
    for d in range(7):
        rows = window(d)
        hs = {h for h in range(1, 8) if h == 1 or 2 * (h - 1) + 2 <= d}
        ks = {k for k in range(7) if k == 0 or k == 1 and d > 0 or k >= 2 and 2 * k <= d - 1}
        expected = set(itertools.product(hs, ks))
        check({(h, k) for h, k, n, m in rows} == expected, "windows")
        counts.append(len(rows))
        for h, k, n, m in rows:
            check((n - k, h - m) == (13 - d - 6, d - 6), "riemann-roch")
            check(7 - m + h - 1 + n == 7 + k, "ambient")
            if k == 1:
                check(h + n - 1 == m + 1, "hopf")
            if d:
                for b in range(7 - d):
                    check(discrepancy(d, k, b, 1) == 7 - d - b >= 1, "margin")
                    check(discrepancy(d, k, b, 2) - discrepancy(d, k, b, 1) == 7 - d, "slope")
            if k == 2:
                for e in range(4, d):
                    rank = petri(d, e)
                    check(rank == (6 if d == 5 else 5), "pencil-trick")
                    check(n > m and rank - m >= 3 or (d, h, n, m) == (6, 3, 3, 3), "short")
    check(counts == [1, 2, 2, 2, 4, 6, 9], "counts")
    check([section_bound(i) for i in range(-1, 7)] == [0, 1, 1, 1, 1, 2, 2, 3], "clifford")
    check([genus_plane(i) for i in (2, 3, 5, 6)] == [0, 1, 6, 10], "plane")
    check(genus_plane(6) - 7 == 3 and [6 - e for e in range(2, 7) if 6 - e >= 4] == [4], "projection")
    check([genus_product(2, j, 1) for j in range(2, 6)] == [3, 4, 5, 6], "elliptic")
    check([genus_product(v, v, 0) for v in (2, 4)] == [1, 9], "pencils")
    check([(i, divmod(6, i)[0]) for i in (1, 2, 3)] == [(1, 6), (2, 3), (3, 2)], "net-degrees")
    return sum(counts)


# A monomial is a sorted tuple of variable names; zero coefficients never survive.
def norm(d):
    return {a: b for a, b in d.items() if b}


def const(v):
    return {(): v} if v else {}


def var(v):
    return {(v,): 1}


def add(*values):
    out = {}
    for value in values:
        for m, t in value.items():
            out[m] = out.get(m, 0) + t
    return norm(out)


def neg(v):
    return {m: -t for m, t in v.items()}


def mul(a, b):
    out = {}
    for m, t in a.items():
        for n, u in b.items():
            j = tuple(sorted(m + n))
            out[j] = out.get(j, 0) + t * u
    return norm(out)


def prod(*values):
    out = const(1)
    for v in values:
        out = mul(out, v)
    return out


def delta(a, b, c, d):
    return add(mul(a, d), neg(mul(b, c)))


def minors(matrix):
    return [delta(*r, *s) for r, s in itertools.combinations(matrix, 2)]


def det3(m):
    return add(*(prod(const(1 if j % 2 == 0 else -1), m[0][j], cof(m, 0, j)) for j in range(3)))


def cof(m, i, j):
    left = [[v for l, v in enumerate(row) if l != j] for k, row in enumerate(m) if k != i]
    return delta(*left[0], *left[1])


def adj(m):
    return [[prod(const((-1) ** (i + j)), cof(m, j, i)) for j in range(3)] for i in range(3)]


def mm(a, b):
    return [[add(*(mul(x, y) for x, y in zip(row, col))) for col in zip(*b)] for row in a]


def zcoef(p, degree):
    return norm({tuple(x for x in m if x != "z"): n for m, n in p.items() if m.count("z") == degree})


def frame():
    # Universal graph of multiplication by s+zy; top block specializes to the identity.
    z = var("z")
    g = [[add(const(int(i == j)), mul(z, var("b%d%d" % (i, j)))) for j in range(3)] for i in range(3)]
    c = [[var("c%d%d" % (i, j)) for j in range(3)] for i in range(4)]
    low = [[mul(z, v) for v in row] for row in c]
    gram = det3(g)
    head = mm(low, adj(g))
    annihilator = [[neg(v) for v in row] + [gram if i == j else {} for j in range(4)]
                   for i, row in enumerate(head)]
    check(mm(annihilator, g + low) == [[{}] * 3 for i in range(4)], "frame-annihilates")
    check(zcoef(gram, 0) == const(1), "frame-unit")
    for i, row in enumerate(annihilator):
        for j in range(3):
            check(zcoef(row[j], 1) == neg(c[i][j]), "normal-derivative")
    for i in (2, 3):
        check(all(not zcoef(p, 0) for p in annihilator[i][:5]), "normal-on-W")
    return len(gram)


def evalp(poly, values):
    return sum(t * intprod(values[v] for v in m) for m, t in poly.items())


def intprod(values):
    n = 1
    for v in values:
        n *= v
    return n


def qrank_at(mat, values):
    if any(evalp(p, values) for p in minors(mat)):
        return 2
    return int(any(evalp(p, values) for row in mat for p in row))


def exact_rank(matrix):
    a = [list(row) for row in matrix]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        for i in range(r + 1, len(a)):
            p, b = a[r][j], a[i][j]
            a[i] = [p * x - b * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def quadratic_rank(p, names):
    matrix = [[p.get(tuple(sorted((x, y))), 0) * (1 + int(x == y)) for x in names] for y in names]
    return exact_rank(matrix)


def minors_audit():
    a, b, c, w, z = [var(v) for v in "abcwz"]
    upper = [[var("e%d%d" % (i, j)) for j in range(2)] for i in range(3)]
    full = upper[:2] + [[mul(z, entry) for entry in upper[2]]]
    dm, dn = minors(upper), minors(full)
    check(dn == [dm[0], mul(z, dm[1]), mul(z, dm[2])], "single-factor")
    coeff = [var("t%d" % j) for j in range(3)]
    goal = mul(z, add(*(mul(x, y) for x, y in zip(coeff, dm))))
    actual = add(prod(z, coeff[0], dn[0]), mul(coeff[1], dn[1]), mul(coeff[2], dn[2]))
    check(goal == actual and len(goal) == 6, "ideal-membership")
    frozen = [[a, b], [{}, a]]
    moving = frozen + [[mul(z, c), {}]]
    olds = minors(frozen)
    new = minors(moving)
    check(olds == [mul(a, a)] and quadratic_rank(olds[0], "abc") == 1, "frozen-square")
    check(new == [mul(a, a), neg(prod(z, b, c)), neg(prod(z, a, c))], "moving-square")
    check(quadratic_rank(zcoef(new[1], 1), "abc") == 2, "repair-rank")
    for v, rk in (((0, 0, 1), 0), ((0, 1, 0), 1), ((1, 0, 0), 2)):
        check(qrank_at(moving, dict(zip("abcz", v + (0,)))) == rk, "direction-ranks")
    common = minors([[a, {}], [b, {}], [{}, c]])
    check(common == [{}, mul(a, c), mul(b, c)], "linear-gcd")
    pol = add(common[1], common[2])
    check(quadratic_rank(pol, "abc") == 2, "common-rank")
    check(quadratic_rank(add(mul(a, a), mul(b, b)), "abc") == 2, "two-squares")
    # Complete net A=K-A: Sym^2 of the net modulo a moving s times the net.
    l = add(b, neg(mul(w, a)))
    r = add(c, neg(mul(z, a)))
    vq, yq = [l, r, {}], [{}, l, r]
    original = [add(neg(mul(w, v)), neg(mul(z, y))) for v, y in zip(vq, yq)]
    after = [add(t, mul(w, v)) for t, v in zip(original, vq)]
    check(after == [neg(mul(z, y)) for y in yq], "moving-row")
    mat = [list(row) for row in zip(after, vq)]
    check(minors(mat) == [prod(z, l, l), prod(z, l, r), prod(z, r, r)], "net-minors")
    check(evalp(minors(mat)[2], dict(a=1, b=0, c=0, w=0, z=2)) == 8, "lost-column")
    # GCDs of the divided monomial system at w=z=0: componentwise exponent minima.
    mon = [tuple(x for x in m if x != "z") for f in minors(mat) for m in f
           if m.count("z") == 1 and m.count("w") == 0]
    check(set(mon) == {("b", "b"), ("b", "c"), ("c", "c")}, "residual-monomials")
    check(all(min(m.count(x) for m in mon) == 0 for x in "abc"), "residual-gcd")
    return len(dn), len(new), len(common)


def audit_source(src):
    check(src.isascii() and "\r" not in src and src.endswith("\n"), "source-encoding")
    check(max(map(len, src.splitlines())) <= 115 and not src.startswith("#!"), "source-format")
    tree = ast.parse(src)
    forbidden = (ast.Div, ast.Assert)
    check(not any(isinstance(item, forbidden) for item in ast.walk(tree)), "source-ast")
    check(not any(isinstance(item, ast.Constant) and isinstance(item.value, float)
                  for item in ast.walk(tree)), "source-float")


MUTANTS = (
    ("d < 4 else", "d < 3 else", "windows"),
    ("int(d == 6)", "int(d == 5)", "windows"),
    ("d == 0 else 1 +", "d == 1 else 1 +", "windows"),
    ("int(d >= 5)", "int(d >= 6)", "windows"),
    ("7 - d + k, 6", "8 - d + k, 6", "riemann-roch"),
    ("6 - d + h)", "5 - d + h)", "riemann-roch"),
    ("degree < 4:", "degree < 5:", "pencil-trick"),
    ("divmod(degree, 2)[0]", "divmod(degree + 2, 2)[0]", "pencil-trick"),
    ("(degree - 2), 2)", "(degree - 3), 2)", "plane"),
    ("a * base +", "b * base +", "elliptic"),
    ("(a - 1) * (b - 1)", "(a - 1) * b", "elliptic"),
    ("n = 9 - d", "n = 8 - d", "pencil-trick"),
    ("13 - d - e", "11 - d - e", "pencil-trick"),
    ("2 * n - section_bound", "2 * n + section_bound", "pencil-trick"),
    ("(n - k) * t - b", "(n - k) * t + b", "margin"),
    ("(n - k) * t - b", "(n - k) - b", "slope"),
    ("neg(mul(b, c))", "mul(b, c)", "frame-annihilates"),
    ("cof(m, j, i)", "cof(m, i, j)", "frame-annihilates"),
    ("j % 2 == 0", "j % 2 != 0", "frame-annihilates"),
    ("[neg(v) for v in row]", "[v for v in row]", "frame-annihilates"),
    ("g + low)", "g + list(reversed(low)))", "frame-annihilates"),
    ("upper[:2] +", "upper[1:] +", "single-factor"),
    ("mul(z, entry)", "prod(z, z, entry)", "single-factor"),
    ("prod(z, coeff[0], dn[0])", "prod(coeff[0], dn[0])", "ideal-membership"),
    ("frozen + [[mul(z, c), {}]]", "frozen + [[{}, mul(z, c)]]", "moving-square"),
    ("1 + int(x == y)", "1 - int(x == y)", "frozen-square"),
    ("t, mul(w, v))", "t, neg(mul(w, v)))", "moving-row"),
    ("neg(mul(z, a))", "neg(mul(z, b))", "lost-column"),
    ("vq, yq = [l, r, {}]", "vq, yq = [r, l, {}]", "net-minors"),
)


def mutation_run(src):
    head, sep, tail = src.partition("\nMUTANTS = ")
    check(bool(sep), "source-split")
    with tempfile.TemporaryDirectory(prefix="tetragonal-audit-") as dr:
        for i, (old, new, expected) in enumerate(MUTANTS):
            check(head.count(old) == 1, "nonunique-anchor-%02d" % i)
            file = Path(dr).joinpath("changed_%02d.py" % i)
            changed = head.replace(old, new) + sep + tail
            file.write_bytes(changed.encode("ascii"))
            check(file.read_bytes() != src.encode("ascii"), "not-physical")
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [str(file)], capture_output=True, check=False)
            check(p.returncode == 1 and p.stderr.decode("ascii") == "FAIL " + expected + "\n",
                  "mutant-%02d-%s" % (i, p.stderr.decode("ascii").strip()))
    return len(MUTANTS)


def main(args):
    check(args in ([], ["--mutate"]), "arguments")
    src = Path(__file__).read_bytes().decode("ascii")
    audit_source(src)
    number = numerics()
    terms = frame()
    minors_audit()
    print("PASS windows=%d fixed=7-d moving=7-d-b universal-graph-det-terms=%d" % (number, terms))
    print("PASS square and common-factor controls; full rows; symbolic single-transverse-factor identity")
    if args:
        print("PASS physical mutants=%d; each rejected by its numerical or algebraic oracle" % mutation_run(src))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Failed as exc:
        sys.stderr.write("FAIL %s\n" % exc)
        sys.exit(1)
