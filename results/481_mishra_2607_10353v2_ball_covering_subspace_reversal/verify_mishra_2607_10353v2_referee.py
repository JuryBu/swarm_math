"""Independent exact certificate. Run python3.9 -B -S [ -O ] FILE [--mutations]."""
import ast
import itertools as it
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Reject(Exception):
    pass


def need(ok, what):
    if not ok:
        raise Reject(what)


class P:
    """Sparse integer polynomials in p=k-1, q=n-k-1, p,q >= 0."""
    def __init__(self, value):
        d = value.d if isinstance(value, P) else value if isinstance(value, dict) else {(0, 0): value}
        self.d = {u: c for u, c in d.items() if c}

    def __add__(self, y):
        d = dict(self.d)
        for u, c in P(y).d.items():
            d[u] = d.get(u, 0) + c
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({u: -c for u, c in self.d.items()})

    def __sub__(self, y):
        return self + (-P(y))

    def __rsub__(self, y):
        return P(y) + (-self)

    def __mul__(self, y):
        d = {}
        for (i, j), a in self.d.items():
            for (h, l), b in P(y).d.items():
                u = (i + h, j + l)
                d[u] = d.get(u, 0) + a * b
        return P(d)

    __rmul__ = __mul__


def nonneg(v, name, strict=False):
    d = P(v).d
    need(all(c >= 0 for c in d.values()) and (not strict or d.get((0, 0), 0) > 0), name)


def zero(v, name):
    need(not P(v).d, name)


def data(n, k):
    d = n + k
    a_num = 2
    a_den = d
    z_num = d
    z_den = 2 * n
    H = 4 * n
    w0 = d
    wi = 2
    W = 3 * n + k
    erosion = 1
    gain = 2
    return a_num, a_den, z_num, z_den, H, w0, wi, W, erosion, gain


def symbolic():
    p, q = P({(1, 0): 1}), P({(0, 1): 1})
    k, n = p + 1, p + q + 2
    A, D, Z, T, H, b, e, W, loss, gain = data(n, k)
    for x in (A, D, Z, T, H, b, e, W, loss, gain):
        nonneg(x, "positive parameters", True)
    zero(A * (n + k) - 2 * D, "specified tilt")
    zero(H - 4 * n, "specified height")
    zero(loss - 1, "specified radius numerator")
    zero(gain - 2, "specified selection margin")
    zero(W - (n + k + 2 * n), "specified denominator")
    zero(b + n * e - W, "weight total")
    zero(b * A - D * e, "weighted relation")
    zero(n * A * Z - D * T, "oblique exposure equality")
    for x in (D - A, D - A * k, T - Z, W - gain, H * W - loss, gain - loss, W - loss):
        nonneg(x, "strict row/projection/radius margin", True)
    for w in (b, e):
        nonneg(W - w, "remaining weight", True)
        nonneg(W * w - gain * (W - w), "selection on minus facet", True)
    nonneg(H * (D - A) - 2 * D, "coordinate-center competitor slack")
    nonneg(H * (T - Z) - 2 * T, "oblique-center competitor slack")
    gap = 2 * k - n - 1
    zero((2 * (n - 1) - (n + 1)) - (n - 3), "hyperplane optimum")
    zero((n - 3) - gap - 2 * q, "dimension monotonicity")
    nonneg((2 * n - 1) - 2 * k, "one tilt works for all proper slices", True)


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def mul(t, x):
    return tuple(t * j for j in x)


def sub(x, y):
    return tuple(i - j for i, j in zip(x, y))


def eye(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def gauss(matrix, n):
    """RREF, pivoting only ambient columns; extra columns carried through."""
    M = [list(map(F, row)) for row in matrix]
    h = 0
    for j in range(n):
        ix = next((i for i in range(h, len(M)) if M[i][j]), None)
        if ix is None:
            continue
        M[h], M[ix] = M[ix], M[h]
        coef = M[h][j]
        M[h] = [t * F(1, coef) for t in M[h]]
        for i in range(len(M)):
            if i != h and M[i][j]:
                z = M[i][j]
                M[i] = [v - z * t for v, t in zip(M[i], M[h])]
        h += 1
    return M, h


def all_vertices(G, n):
    verts = set()
    for rows in it.combinations(G, n):
        M, rank = gauss([tuple(row) + (1,) for row in rows], n)
        if rank == n:
            x = tuple(row[-1] for row in M)
            if all(dot(g, x) <= 1 for g in G):
                verts.add(x)
    return verts


def edge_vertices(n, B):
    """Independent description: retained corners and plane/cube-edge crossings."""
    corners = it.product((-1, 1), repeat=n)
    vv = {x for x in corners if abs(sum(x)) <= B}
    for j in range(n):
        for y in it.product((-1, 1), repeat=n - 1):
            for s in (-1, 1):
                h = s * B - sum(y)
                if -1 <= h <= 1:
                    vv.add(y[:j] + (h,) + y[j:])
    return vv


def model(n, k):
    A, D, Z, T, H, b, e, W, loss, gain = data(n, k)
    a = F(A, D)
    E = eye(n)
    plus = [(-a,) * n] + E
    rows = plus + [mul(-1, g) for g in plus]
    units = [(-F(Z, T),) * n] + E
    centers = [mul(H, z) for z in units]
    radius = H - F(loss, W)
    weights = [b] + [e] * n
    return plus, rows, units, centers, radius, weights


def cube(k):
    probes = eye(k) + [mul(-1, y) for y in eye(k)]
    halves = [(i, t) for i in range(k) for t in (-1, 1)]
    need(len(probes) == len(set(probes)) == 2 * k, "signed cube witnesses")
    # Every admissible B(c,r) is contained in one of these strict halfspaces:
    # choose a norming signed coordinate of c. Thus the hit matrix is exhaustive.
    hits = [[t * y[i] > 0 for y in probes] for i, t in halves]
    need(all(sum(row) == 1 for row in hits), "arbitrary cube ball hits at most one probe")
    need(all(sum(col) == 1 for col in zip(*hits)), "all witness columns")
    cube_centers = [mul(2, y) for y in probes]
    rad = F(3, 2)
    corners = list(it.product((-1, 1), repeat=k))
    for y, c in zip(probes, cube_centers):
        need(rad < max(map(abs, c)), "cube origin clearance")
        facet = [x for x in corners if dot(y, x) == 1]
        need(len(facet) == 2 ** (k - 1), "cube face completeness")
        need(max(max(map(abs, sub(c, x))) for x in facet) < rad, "convex cube facet cover")


def case(n, k):
    plus, G, zs, cs, r, w = model(n, k)
    m = n + 1
    need(len(set(G)) == len(G) == 2 * m and len(cs) == len(zs) == len(w) == m, "row census")
    need(all(sum(wi * fi[j] for wi, fi in zip(w, plus)) == 0 for j in range(n)), "circuit in coordinates")
    need(gauss(plus, n)[1] == n, "circuit spans")
    V = all_vertices(G, n)
    need(V == edge_vertices(n, F(n + k, 2)), "two independent vertex lists")
    if (n, k) == (4, 3):
        need(len(V) == 22 and len(G) == 10, "sharp example face vector")
        need(cs[0] == (-14,) * 4 and cs[1:] == [mul(16, y) for y in eye(4)], "sharp example centers")
        need(r == F(239, 15), "sharp example radius")
    for z, c, g in zip(zs, cs, plus):
        vals = [dot(h, z) for h in G]
        need(dot(g, z) == max(vals) == 1 and vals.count(1) == 1, "unique exposed row")
        need(0 < r < max(dot(h, c) for h in G), "strict origin clearance")
    for ix, g in enumerate(G):
        face = [v for v in V if dot(g, v) == 1]
        need(face and gauss([sub(v, face[0]) for v in face[1:]], n)[1] == n - 1, "true facet")
        # On a plus facet i itself is available. On a minus facet j at least one i != j
        # attains the weighted-average lower bound below. We check every candidate, not
        # just the best ball at each vertex. Inactive affine row maxima use the ENTIRE
        # facet's vertices. Active-row bound uses the appropriate candidate's halfspace.
        j = ix % m
        if ix < m:
            bound, candidates = 1, [j]
        else:
            bound = F(w[j], sum(w) - w[j])
            candidates = [i for i in range(m) if i != j]
        for i in candidates:
            need(dot(plus[i], cs[i]) - bound < r, "full facet active bound")
            for h in G:
                if h != plus[i]:
                    need(max(dot(h, sub(cs[i], u)) for u in face) < r, "full facet inactive bound")
    for v in V:
        need(min(max(dot(h, sub(c, v)) for h in G) for c in cs) < r, "direct strict vertex cover")
        y = v[:k] + (0,) * (n - k)
        need(max(dot(h, y) for h in G) <= 1, "projection contraction")
    corners = it.product((-1, 1), repeat=k)
    need(all(max(dot(h, y + (0,) * (n - k)) for h in G) == 1 for y in corners), "isometric cube")
    # Separating <= n centers by a nonpositive ray: rank deficient => nonzero kernel,
    # otherwise solve the square system. Exhaust all facet-row support choices here;
    # general arbitrary norming forms use the identical rank dichotomy in the report.
    for supports in it.combinations(G, n):
        M, rank = gauss([h + (-1,) for h in supports], n)
        if rank == n:
            witness = tuple(row[-1] for row in M)
            need(all(dot(g, witness) < 0 for g in supports), "missed direction")
        else:
            piv = [next(j for j in range(n) if row[j]) for row in M[:rank]]
            free = next(j for j in range(n) if j not in piv)
            ray = [0] * n
            ray[free] = 1
            for t, col in enumerate(piv):
                ray[col] = -M[t][free]
            need(all(dot(g, ray) == 0 for g in supports), "missed kernel direction")
    return len(G), len(V)


def work():
    symbolic()
    for k in range(1, 5):
        cube(k)
    print("All ranks: exact polynomial sign certificates; signed cube obstruction and facet covers.")
    for n in (2, 3, 4, 5):
        for k in range(1, n):
            nf, nv = case(n, k)
            print("n=%d k=%d facets=%d vertices=%d FULL-FACE PASS" % (n, k, nf, nv))


# MUTATION TABLE
def mistakes():
    return [
        ("d = n + k", "d = n - k"),
        ("a_num = 2", "a_num = 1"),
        ("a_den = d", "a_den = n"),
        ("z_num = d", "z_num = d - 1"),
        ("z_den = 2 * n", "z_den = n + k"),
        ("H = 4 * n", "H = 3 * n"),
        ("w0 = d", "w0 = k"),
        ("wi = 2", "wi = 3"),
        ("W = 3 * n + k", "W = 2 * n + k"),
        ("erosion = 1", "erosion = 0"),
        ("gain = 2", "gain = 3"),
        ("d = n + k", "d = 2 * n"),
        ("H = 4 * n", "H = n"),
        ("a_den = d", "a_den = 2 * k"),
        ("z_den = 2 * n", "z_den = 2 * k"),
        ("w0 = d", "w0 = -d"),
        ("wi = 2", "wi = 0"),
        ("erosion = 1", "erosion = 2"),
        ("gain = 2", "gain = 0"),
        ("plus = [(-a,) * n] + E", "plus = [(a,) * n] + E"),
        ("mul(-1, g) for g in plus", "mul(1, g) for g in plus"),
        ("[(-F(Z, T),) * n] + E", "[(F(Z, T),) * n] + E"),
        ("[(-F(Z, T),) * n] + E", "[(-1,) * n] + E"),
        ("[mul(H, z) for z in units]", "[mul(-H, z) for z in units]"),
        ("H - F(loss, W)", "H + F(loss, W)"),
        ("H - F(loss, W)", "H - 1"),
        ("[b] + [e] * n", "[e] + [b] * n"),
        ("mul(-1, y) for y in eye(k)", "mul(1, y) for y in eye(k)"),
        ("t * y[i] > 0", "t * y[i] >= 0"),
        ("for t in (-1, 1)]", "for t in (1, 1)]"),
        ("[mul(2, y) for y in probes]", "[mul(1, y) for y in probes]"),
        ("rad = F(3, 2)", "rad = F(2, 2)"),
        ("rad = F(3, 2)", "rad = F(4, 2)"),
        ("if dot(y, x) == 1]", "if dot(y, x) == -1]"),
        ("if abs(sum(x)) <= B", "if abs(sum(x)) > B"),
        ("h = s * B - sum(y)", "h = s * B + sum(y)"),
        ("if -1 <= h <= 1:", "if h == 1:"),
        ("if all(dot(g, x) <= 1 for g in G):", "if all(dot(g, x) < 1 for g in G):"),
        ("M[i] = [v - z * t", "M[i] = [v + z * t"),
        ("bound, candidates = 1, [j]", "bound, candidates = 0, [j]"),
        ("F(w[j], sum(w) - w[j])", "F(-w[j], sum(w) - w[j])"),
        ("int(i == j) for j in range(n)", "int(i != j) for j in range(n)"),
    ]


def mutations():
    src = Path(__file__).read_text(encoding="ascii")
    head, tail = src.split("# MUTATION TABLE\n", 1)
    variants = mistakes()
    need(len(set(variants)) == len(variants) >= 35, "distinct mutation list")
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder).joinpath("changed.py")
        for t, (old, new) in enumerate(variants, 1):
            need(head.count(old) == 1, "mutation anchor " + str(t))
            path.write_bytes((head.replace(old, new) + "# MUTATION TABLE\n" + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            r = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True)
            last = r.stdout.splitlines()[-1:] or [b""]
            need(r.returncode == 1 and last[0].startswith(b"MATH REJECT: ") and not r.stderr, "mutant " + str(t))
            need(b"source" not in last[0], "non-mathematical mutation rejection")
            print("M%02d %s" % (t, r.stdout.decode("ascii").split("MATH REJECT:")[-1].strip()))
    print("%d/%d physical mutations rejected; fresh children; stderr 0 bytes." % (len(variants), len(variants)))


def source_check():
    b = Path(__file__).read_bytes()
    need(b.isascii() and b"\r" not in b and not b.startswith(b"#!") and b.endswith(b"\n"), "source bytes")
    need(max(map(len, b.splitlines())) <= 115, "source width")
    for t in ast.walk(ast.parse(b)):
        need(not isinstance(t, (ast.Div, ast.Assert)), "source arithmetic restrictions")
        need(not (isinstance(t, ast.Constant) and isinstance(t.value, float)), "floating literal")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        source_check()
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif not sys.argv[1:]:
            work()
        else:
            raise Reject("bad arguments")
    except Reject as exc:
        print("MATH REJECT:", exc)
        sys.exit(1)
