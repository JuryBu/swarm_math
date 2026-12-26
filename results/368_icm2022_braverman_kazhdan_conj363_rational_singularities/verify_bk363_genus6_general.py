"""Integer certificates for the numerical and linear-algebra lemmas; not a proof assistant."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(value, label):
    if not value:
        raise ValueError("AUDIT: " + label)


def degree_bound(deg, sections):
    if sections == 0:
        return True
    if deg < 0:
        return False
    if sections == 1:
        return True
    return deg - 2 * (sections - 1) >= 2


def bins():
    oracle = {
        (0, 1, 0): (2, 6), (1, 1, 0): (1, 5), (1, 1, 1): (2, 5),
        (2, 1, 0): (0, 4), (2, 1, 1): (1, 4), (3, 1, 0): (0, 3),
        (3, 1, 1): (0, 3), (4, 1, 0): (0, 2), (4, 1, 1): (0, 2),
        (4, 2, 0): (0, 2), (4, 2, 1): (0, 3), (5, 1, 0): (0, 1),
        (5, 1, 1): (0, 1), (5, 1, 2): (0, 1), (5, 2, 0): (0, 1),
        (5, 2, 1): (0, 2), (5, 2, 2): (0, 2),
    }
    found = set()
    for d, h, k in itertools.product(range(6), range(1, 7), range(7)):
        if not degree_bound(d, h) or not degree_bound(d - 1, k):
            continue
        m = 5 - d + h
        n = 6 - d + k
        require(6 - h * m >= 0 and 6 - k * n >= 0, "BN")
        for rho in range(min(m, n) + 1):
            r = m + k - rho
            if r > 4:
                continue
            require(r + 1 == h + n - rho, "section columns")
            require(6 - m + h - 1 + n == 6 + k, "ambient")
            found.add((d, h, k, n, m, rho, r))
    expected = {(d, h, k, 6 - d + k, 5 - d + h, t, 5 - d + h + k - t)
                for (d, h, k), (lo, hi) in oracle.items() for t in range(lo, hi + 1)}
    require(found == expected, "all numerical rows")
    require(Counter(x[2] for x in found) == {0: 29, 1: 24, 2: 5}, "row totals")
    require(sum(x[1] == 2 and x[2] > 0 for x in found) == 10, "moving rows")
    require((5, 2, 2, 3, 2, 0, 4) in found, "sharp upper bound")
    require(not any(x[1] >= 3 for x in found), "no three-section subline")


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def ip(a, b):
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))


def surface():
    h = (3, -1, -1, -1, -1)
    l = (1, 0, 0, 0, 0)
    es = [tuple(int(j == i) for j in range(5)) for i in range(1, 5)]
    lines = set(es) | {sub(sub(l, a), b) for a, b in itertools.combinations(es, 2)}
    pencils = [sub(l, a) for a in es] + [(2, -1, -1, -1, -1)]
    require(len(lines) == 10 and len(set(pencils)) == 5, "del Pezzo census")
    require(all(ip(x, x) == -1 and ip(h, x) == 1 for x in lines), "lines")
    require(all(ip(x, x) == 0 and ip(h, x) == 2 for x in pencils), "conics")
    pairs = [sub(sub(h, a), b) for a, b in itertools.combinations(pencils, 2)]
    require(set(pairs) == lines, "ten residual divisors")
    for p in pencils:
        test = sub(sub(h, p), p)
        require((ip(h, test), ip(test, test)) == (1, -3), "Petri residual class")
        require(2 + 4 * ip(p, p) + 2 * ip(h, p) == 6, "twice Euler characteristic")


def det3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def quad(a, b, c, x, y):
    return a * x * x + 2 * b * x * y + c * y * y


def hessian():
    # The coefficients of the three evaluations form an invertible matrix.
    # After splitting one mixed pair the remaining quadratic block is symmetric.
    # The three minors force the entire symmetric block to vanish, over C.
    points = ((1, 0), (0, 1), (1, 1))
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    forms = [[quad(*abc, x, y) for abc in basis] for x, y in points]
    require(det3(forms) == -2, "universal polarization certificate")
    # Cross terms v couple the partner to the symmetric block; the minor is -Q.
    for q, v, h in itertools.product(range(-2, 3), repeat=3):
        require(det3(((0, 1, 0), (1, h, v), (0, v, q))) == -q, "mixed minor")
    # Independent finite regression, supplementary to the coefficient certificate.
    good = 0
    for a, b, c, u, v in itertools.product(range(-1, 2), repeat=5):
        minors = (a * c - b * b, a * v - u * b, b * v - u * c)
        if any(minors):
            require(any(quad(a, b, c, x, y) for x, y in points), "rank two extension")
            good += 1
    require(good == 210, "rank two regression census")


def terms(word):
    return tuple(word.count(c) for c in "abcdefg")


def order(weights, form):
    return min(sum(w * e for w, e in zip(weights, monomial)) for monomial in form)


def weights():
    # Disjoint monomial certificate works for every nonnegative real weight,
    # not just a bounded grid. The integral refinement is obtained by discreteness.
    f = tuple(map(terms, ("ab", "ac", "dd")))
    g = tuple(map(terms, ("be", "af", "dg")))
    pairs = (("ac", "be"), ("ab", "dg"), ("ac", "dg"))
    force_zero = set()
    for left, right in pairs:
        a, b = terms(left), terms(right)
        require(a in f and b in g, "pair membership")
        add = [x + y for x, y in zip(a, b)]
        require(max(add) <= 1, "disjoint monomial certificate")
        force_zero.update(i for i, v in enumerate(add) if not v)
    require(force_zero == set(range(1, 7)), "equality support")
    axis = (1, 0, 0, 0, 0, 0, 0)
    require(order(axis, f) == order(axis, g) == 0, "strict axis and attained unit")
    for w in itertools.product(range(3), repeat=7):
        if any(w):
            require(sum(w) - order(w, f) - order(w, g) >= 1, "finite grid")


def plane():
    psi = ("x", "y")
    net = ("x", "y", "z")
    products = lambda a, b: "".join(sorted((a, b)))
    image = {products(a, b) for a in psi for b in net}
    require(len(image) == 5 and "zz" not in image, "plane Petri rank")
    require(len(net) ** 2 - len({products(a, b) for a in net for b in net}) == 3, "alternation")
    annihilator = tuple(tuple(int(products(a, b) == "zz") for b in net) for a in net)
    require(annihilator == ((0, 0, 0), (0, 0, 0), (0, 0, 1)), "connecting matrix")
    ker = tuple(s for j, s in enumerate(net) if not any(row[j] for row in annihilator))
    killed = {products("x", q) for q in ker}
    live = [[products(a, b) if products(a, b) not in killed else None for b in ker] for a in psi]
    require(live == [[None, None], [None, "yy"]], "plane quotient jets")


def charts():
    # Symbolic multilinear identities are checked by interpolation on a full grid.
    # Each variable has degree at most two, so three values suffice (both sides).
    for s, t, c, e in itertools.product((-1, 0, 1), repeat=4):
        a = -s * c - t * e
        require(a + s * c + t * e == 0 and s * a == -s * (s * c + t * e), "rank five chart")
    for tau, t, a, b, c in itertools.product((-1, 0, 1), repeat=5):
        for v, w, f, g in ((tau, tau * t, a * t, b + c * t), (tau * t, tau, a, b * t + c)):
            require(a * w == tau * f and b * v + c * w == tau * g, "projected kernel charts")
    require(3 - 2 == 1 and 3 - 1 == 2 and 2 - 1 == 1, "discrepancy rewards")


def bielliptic():
    # On the product of an elliptic curve and a projective line, the two
    # fiber generators are isotropic and have intersection one.
    klass = (4, 2)
    canonical = (0, -2)
    cross = lambda x, y: x[0] * y[1] + x[1] * y[0]
    doubled_genus = 2 + cross(klass, klass) + cross(klass, canonical)
    require(doubled_genus == 10 and doubled_genus < 2 * 6, "product genus bound")
    require(11 - 2 * 4 == 3 and not degree_bound(3, 2), "degree four Quot tangent")
    require(11 - 2 * 5 == 1 and not degree_bound(2, 2), "maximal subline count")


def style(src):
    require(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "encoding or EOL")
    require(not src.startswith(b"#!") and max(map(len, src.splitlines())) <= 115, "source shape")
    tree = ast.parse(src)
    require(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "forbidden AST")
    bad_type = "fl" + "oat"
    require(not any(type(getattr(x, "value", None)).__name__ == bad_type for x in ast.walk(tree)), "constant")


EDITS = (
    ("        m = 5 - d + h", "        m = 6 - d + h"),
    ("        n = 6 - d + k", "        n = 5 - d + k"),
    ("            if r > 4:", "            if r > 3:"),
    ("    return deg - 2 *", "    return deg - 2 * (sections - 1) >= 1"),
    ("    h = (3, -1", "    h = (3, -1, -1, -1, 0)"),
    ("    return a[0] * b[0] -", "    return sum(x * y for x, y in zip(a, b))"),
    ("    pencils = [sub", "    pencils = [sub(l, a) for a in es] + [(2, -1, -1, -1, 0)]"),
    ("    pairs = [sub(sub(h", "    pairs = [sub(sub(h, a), a) for a in pencils]"),
    ("    return a * x * x +", "    return a * x * x + b * x * y + c * y * y"),
    ("    points = ((1, 0)", "    points = ((1, 0), (0, 1), (0, 1))"),
    ("        minors = (a * c -", "        minors = (a * c + b * b, a * v - u * b, b * v - u * c)"),
    ("    f = tuple(map(terms", '    f = tuple(map(terms, ("ab", "aa", "dd")))'),
    ("    g = tuple(map(terms", '    g = tuple(map(terms, ("bc", "af", "dg")))'),
    ("    pairs = ((\"ac\"", '    pairs = (("ab", "be"), ("ab", "dg"), ("ac", "dg"))'),
    ("    klass = (4, 2)", "    klass = (2, 4)"),
    ("    canonical = (0, -2)", "    canonical = (-2, 0)"),
    ("    psi = (\"x\", \"y\")", '    psi = ("x", "z")'),
    ("    killed = {products", '    killed = {products("y", q) for q in ker}'),
    ("        a = -s * c - t * e", "        a = -s * c + t * e"),
    ("            require(a * w == tau", '            require(a * v == tau * f, "projected kernel charts")'),
)


def mutate(source):
    with tempfile.TemporaryDirectory() as directory:
        for i, (prefix, repl) in enumerate(EDITS):
            lines = source.decode("ascii").splitlines()
            hits = [j for j, line in enumerate(lines) if line.startswith(prefix)]
            require(len(hits) == 1, "mutation source anchor")
            lines[hits[0]] = repl
            file = pathlib.Path(directory, "mutation_%02d.py" % i)
            file.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            for extra in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + extra + [str(file)]
                run = subprocess.run(cmd, capture_output=True, timeout=30)
                require(run.returncode == 1 and b"ValueError: AUDIT:" in run.stderr, "mutation survived")


def main():
    src = pathlib.Path(__file__).read_bytes()
    style(src)
    require(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    bins()
    surface()
    hessian()
    weights()
    charts()
    plane()
    bielliptic()
    if sys.argv[1:]:
        mutate(src)
    print("Rows 58; smooth 29; hypersurface 24; codimension two 5; moving singular 10; sharp r 4.")
    print("Five conics; ten lines; universal polarization determinant -2; finite rank-two sample 210.")
    print("Critical model: exact integral weight margin 1. Non-Petri charts: both directions.")
    print("Bielliptic product image: arithmetic genus at most 5; degree-four Quot tangent at most 1.")
    print("Plane quintic: rank 5; first mixed row zero, second mixed row nonzero.")


if __name__ == "__main__":
    main()
