"""Exact checks of the finite calculations in the plane-quintic incidence proof."""
import ast
import builtins
import hashlib
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Rejected(label)


class P:
    """Sparse polynomial over Z; keys are sorted words in the indeterminates."""
    def __init__(self, terms=0):
        if isinstance(terms, int):
            terms = {"": terms}
        if isinstance(terms, str):
            terms = {terms: 1}
        if isinstance(terms, P):
            terms = terms.coeff
        self.coeff = {m: c for m, c in terms.items() if c}

    def __eq__(self, other):
        return self.coeff == P(other).coeff

    def __neg__(self):
        return P({m: -c for m, c in self.coeff.items()})

    def __add__(self, other):
        result = dict(self.coeff)
        for m, c in P(other).coeff.items():
            result[m] = result.get(m, 0) + c
        return P(result)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-P(other))

    def __mul__(self, other):
        result = {}
        for i, a in self.coeff.items():
            for j, b in P(other).coeff.items():
                m = "".join(sorted(i + j))
                result[m] = result.get(m, 0) + a * b
        return P(result)

    __rmul__ = __mul__

    def sub(self, **assign):
        total = P()
        for m, c in self.coeff.items():
            term = P(c)
            for x in m:
                term = term * assign.get(x, P(x))
            total = total + term
        return total


# Oracle: ranges transcribed separately from the dimension formulas.
RANGES = (
    (0, 1, ((2, 6),)),
    (1, 1, ((1, 5), (2, 5))),
    (2, 1, ((0, 4), (1, 4))),
    (3, 1, ((0, 3), (0, 3))),
    (4, 1, ((0, 2), (0, 2))),
    (4, 2, ((0, 2), (0, 3))),
    (5, 1, ((0, 1), (0, 1), (0, 1))),
    (5, 2, ((0, 1), (0, 2), (0, 2))),
    (5, 3, ((0, 1), (0, 2), (1, 3))),
)


def windows():
    rows = set()
    for d in range(6):  # M01
        max_h = 1 + int(d >= 4) + int(d == 5)  # M02
        max_k = int(d >= 1) + int(d == 5)  # M03
        for h, k in itertools.product(range(1, max_h + 1), range(max_k + 1)):
            n = 6 - d + k  # M04
            m = 5 - d + h  # M05
            lower = max(0, m + k - 4)  # M06
            upper = min(n, m)  # M07
            for rho in range(lower, upper + 1):
                r = m + k - rho  # M08
                rows.add((d, h, k, n, m, rho, r))
    wanted = set()
    for d, h, ranges in RANGES:
        for k, (lo, hi) in enumerate(ranges):
            for rho in range(lo, hi + 1):
                # Reckon via chi(A), chi(G), and the fiber exact sequence.
                n = 11 - d + 1 - 6 + k
                m = h - (d + 1 - 6)
                r = h + n - rho - 1
                wanted.add((d, h, k, n, m, rho, r))
    check(rows == wanted, "arithmetic-window")
    check([sum(row[2] == k for row in rows) for k in range(3)] == [31, 27, 8], "counts")
    check((5, 3, 2, 3, 3, 1, 4) in rows, "net-window")
    for d, h, k, n, m, rho, r in rows:
        amb = 6 + h - 1 + n - m  # M09
        codim_loss = n - k  # M10
        check(amb == 6 + k and codim_loss == 6 - d, "ambient")
        if k == 1:
            check(n - m == 2 - h, "one-row")
            if h == 3:
                check((d, n, m) == (5, 2, 3), "net-subspace")
        if k == 2 and h < 3:
            check(n > m and 5 - m >= 3, "fixed-minors")
    return rows


def minors(cols):
    left, right = cols
    return [left[i] * right[j] - left[j] * right[i] for i, j in ((0, 1), (0, 2), (1, 2))]


def quadratic_product(x0, x1, y0, y1):
    return [x0 * y0, x0 * y1 + x1 * y0, x1 * y1]  # M11


def through_chart():
    a, b, c, d, e, v, t, y, w = map(P, "abcdevtyw")
    alpha = d - c * v  # M12
    beta = e - c * t  # M13
    sx = -v * y - t * w  # M14
    raw = c * sx + d * y + e * w
    check(raw == alpha * y + beta * w, "through-restriction")
    inv = {"d": a + c * v, "e": b + c * t}
    check(alpha.sub(**inv) == a and beta.sub(**inv) == b, "through-coordinates")
    left = quadratic_product(-v, -t, a, b)  # M15
    right = quadratic_product(P(1), P(0), a, b)  # M16
    left_as_form = left[0] * y * y + left[1] * y * w + left[2] * w * w
    right_as_form = right[0] * y * y + right[1] * y * w + right[2] * w * w
    check(left_as_form == sx * (a * y + b * w), "through-columns")
    check(right_as_form == y * (a * y + b * w), "through-columns")
    wedges = minors((left, right))
    expected = [t * a * a, t * a * b, t * b * b]  # M17
    check(wedges == expected, "through-wedge")
    check(all(x.sub(t=0) == 0 for x in wedges), "frozen-loss")
    check(all(x.sub(a=0, b=0) == 0 for x in wedges), "parallel-loss")
    check(wedges[1].coeff == {"abt": 1}, "crossing")
    check(len({tuple(x.coeff) for x in wedges}) == 3, "moving-span")
    # Substitute any of c,d,e = 1; check both construction routes before frame release.
    for coord in ("c", "d", "e"):
        chart = {coord: 1}
        actual = minors((quadratic_product(-v, -t, alpha, beta),
                         quadratic_product(P(1), P(0), alpha, beta)))
        rhs = [t * alpha * alpha, t * alpha * beta, t * beta * beta]
        check([x.sub(**chart) for x in actual] == [x.sub(**chart) for x in rhs], "affine-charts")


def away_chart():
    a, b, c, d, e, v, t, x, y = map(P, "abcdevtxy")
    aw = -v * x - t * y  # M18
    q = c * x + d * y + e * aw
    alpha = c - e * v  # M19
    beta = d - e * t  # M20
    check(q == alpha * x + beta * y, "away-restriction")
    inv = {"c": a + e * v, "d": b + e * t}
    check(alpha.sub(**inv) == a and beta.sub(**inv) == b, "away-coordinates")
    left = quadratic_product(P(1), P(0), a, b)
    right = quadratic_product(P(0), P(1), a, b)  # M21
    sq = minors((left, right))
    check(sq == [a * a, a * b, b * b], "away-wedge")
    check(sq[1].coeff == {"ab": 1}, "away-crossing")


def residuals():
    x, y, w, v = map(P, "xywv")
    # The coefficient selector w^2 on Sym^2(T) induces the actual connecting matrix.
    basis = [x, y, w]
    products = {i + j for i in ("x", "y") for j in ("x", "y", "w")}
    image = {tuple(sorted(m)) for m in products}
    check(len(image) == 5, "petri")
    matrix = [[(i * j).coeff.get("ww", 0) for j in basis] for i in basis]  # M22
    check(matrix == [[0, 0, 0], [0, 0, 0], [0, 0, 1]], "connecting")
    # For h=3,k=1 on the one-parameter slice, quotient by s_v = x+vy.
    s_old = -v * y  # M23
    for j in [w, y, y + w]:
        check(s_old * j == -(v * y * j), "moving-first-row")
    # Relative blowup, EM lower bound, and specialization loss; integers are
    # NOT a test of Fujino inversion, the Gaussian estimate or the general fiber argument.
    for d in range(1, 6):
        bmax = 5 - d  # M24
        for k in (0, 1, 2):
            n = 6 - d + k
            relk = n - 1  # M25
            for order in (1, 2, 3, 9):
                leftover = (relk + 1 - k) * order  # M26
                check(leftover == (6 - d) * order, "blowup")
            worst = 6 - d - bmax  # M27
            check(worst == 1, "center-loss")
    # If three distinct points impose one condition on a degree-eleven L:
    h_residual = 5 - (8 + 1 - 6)  # M28
    check(h_residual == 2, "special-fiber")


# Each patch changes an executable mathematical expression, not the oracle or the printer.
EDITS = (
    ("range(6)", "range(5)", "arithmetic-window"),
    ("d >= 4", "d >= 3", "arithmetic-window"),
    ("d == 5", "d >= 4", "arithmetic-window"),
    ("6 - d", "5 - d", "arithmetic-window"),
    ("5 - d", "6 - d", "arithmetic-window"),
    ("k - 4", "k - 5", "arithmetic-window"),
    ("min(n, m)", "max(n, m)", "arithmetic-window"),
    ("k - rho", "k + rho", "arithmetic-window"),
    ("h - 1", "h + 1", "ambient"),
    ("n - k", "n + k", "ambient"),
    ("x1 * y0", "x1 * y1", "through-columns"),
    ("d - c", "d + c", "through-restriction"),
    ("e - c", "e + c", "through-restriction"),
    ("- t * w", "+ t * w", "through-restriction"),
    ("-v, -t", "-v, t", "through-columns"),
    ("P(1), P(0)", "P(0), P(1)", "through-columns"),
    ("t * a * b", "t * a * a", "through-wedge"),
    ("- t * y", "+ t * y", "away-restriction"),
    ("c - e", "c + e", "away-restriction"),
    ("d - e", "d + e", "away-restriction"),
    ("P(0), P(1)", "P(1), P(0)", "away-wedge"),
    ('get("ww", 0)', 'get("xy", 0)', "connecting"),
    ("-v * y", "v * y", "moving-first-row"),
    ("5 - d", "6 - d", "center-loss"),
    ("n - 1", "n + 1", "blowup"),
    ("1 - k", "1 + k", "blowup"),
    ("d - bmax", "d + bmax", "center-loss"),
    ("8 + 1", "9 + 1", "special-fiber"),
)


def source_checks(path):
    raw = path.read_bytes()
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "text")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "text-width")
    check(("fl" + "oat").encode() not in raw, "number-spelling")
    for node in ast.walk(ast.parse(raw)):
        check(not isinstance(node, (ast.Div, ast.Assert)), "source-node")
        bad_type = getattr(builtins, "fl" + "oat")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, bad_type)), "number-node")


def mutate(path, dest):
    dest.mkdir(parents=True, exist_ok=True)
    seen = set()
    lines = path.read_text(encoding="ascii").splitlines(True)
    for i, (old, new, reason) in enumerate(EDITS, 1):
        mark = "  # M%02d\n" % i
        ids = [j for j, line in enumerate(lines) if line.endswith(mark)]
        check(len(ids) == 1, "mutation-anchor")
        j = ids[0]
        check(lines[j].count(old) == 1, "mutation-expression")
        copy = lines[:]
        copy[j] = lines[j].replace(old, new)
        data = "".join(copy).encode("ascii")
        digest = hashlib.sha256(data).digest()
        check(digest not in seen, "duplicate-mutant")
        seen.add(digest)
        out = dest.joinpath("math_%02d.py" % i)
        out.write_bytes(data)
        wanted = b"REJECT " + reason.encode("ascii") + b"\n"
        for mode in ([], ["-O"]):
            run = subprocess.run([sys.executable, "-B", "-S"] + mode + [str(out)], capture_output=True)
            check((run.returncode, run.stdout, run.stderr) == (3, b"", wanted), "mutant-%02d" % i)
    print("PASS 28 distinct physical mathematical mutants; 56 targeted rejections (-B -S and -B -S -O).")


def main():
    path = Path(__file__).resolve()
    source_checks(path)
    windows()
    through_chart()
    away_chart()
    residuals()
    print("PASS 66 windows (31,27,8); two moving charts; SNC selected minors; center arithmetic.")
    if len(sys.argv) > 1:
        check(sys.argv[1] == "--mutate" and len(sys.argv) <= 3, "arguments")
        dest = Path(sys.argv[2]) if len(sys.argv) == 3 else Path(tempfile.mkdtemp(prefix="plane_quintic_"))
        mutate(path, dest)


if __name__ == "__main__":
    try:
        main()
    except Rejected as exc:
        print("REJECT " + str(exc), file=sys.stderr)
        sys.exit(3)
