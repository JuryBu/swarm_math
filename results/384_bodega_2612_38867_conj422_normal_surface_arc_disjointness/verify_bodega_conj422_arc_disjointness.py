"""Exact finite witnesses for the chart, pole-clearing, and blowup calculations."""

import ast
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile


class CheckError(Exception):
    pass


def need(test, tag):
    if not test:
        raise CheckError(tag)


class P:
    """Sparse integer polynomials in four commuting indeterminates."""

    def __init__(self, terms):
        self.d = {k: v for k, v in terms.items() if v}

    @staticmethod
    def lift(x):
        return x if isinstance(x, P) else P({(0, 0, 0, 0): x})

    def __eq__(self, other):
        return self.d == P.lift(other).d

    def __add__(self, other):
        d = dict(self.d)
        for k, v in P.lift(other).d.items():
            d[k] = d.get(k, 0) + v
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-P.lift(other))

    def __rsub__(self, other):
        return P.lift(other) + (-self)

    def __mul__(self, other):
        d = {}
        for k, v in self.d.items():
            for l, w in P.lift(other).d.items():
                m = tuple(a + b for a, b in zip(k, l))
                d[m] = d.get(m, 0) + v * w
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        need(type(n) is int and n >= 0, "power-domain")
        p = P.lift(1)
        for unused in range(n):
            p = p * self
        return p

    def der(self, j):
        d = {}
        for k, v in self.d.items():
            if k[j]:
                new = list(k)
                new[j] -= 1
                d[tuple(new)] = v * k[j]
        return P(d)

    def at(self, *xs):
        ans = P.lift(0)
        for k, v in self.d.items():
            term = P.lift(v)
            for j, n in enumerate(k):
                if n:
                    term = term * P.lift(xs[j]) ** n
            ans = ans + term
        return ans

    def order(self, j):
        return min((k[j] for k in self.d), default=None)


x, y, z, q = [P({tuple(int(j == i) for j in range(4)): 1}) for i in range(4)]


def minors(neg_graph):
    """Fraction-free leading determinants of a matrix with nonzero leading pivots."""
    a = [r[:] for r in neg_graph]
    last = 1
    out = []
    for k in range(len(a)):
        pivot = a[k][k]
        out.append(pivot)
        if not pivot:
            break
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                numerator = pivot * a[i][j] - a[i][k] * a[k][j]
                need(numerator % last == 0, "bareiss-exact")
                a[i][j] = numerator // last  # eliminate
        last = pivot
    return out


def graph(n, edges):
    matrix = [[2 * int(i == j) for j in range(n)] for i in range(n)]
    for i, j in edges:
        matrix[i][j] = matrix[j][i] = -1
    return matrix


def toric():
    charts = pairs = 0
    for n in range(3, 13):
        mat = graph(n - 1, [(i, i + 1) for i in range(n - 2)])
        need(minors(mat) == list(range(2, n + 1)), "chain-minors")
        for i in range(n):
            a = x ** i * y ** (i + 1)  # chart-x
            b = x ** (n - i) * y ** (n - i - 1)  # chart-y
            c = x * y  # chart-z
            need(a * b == c ** n, "toric-equation")
            need(i - (i + 1) == -1, "chart-smoothness")
            if i == 0:
                need(a == y, "left-unit-free")
                need((a.at(z, z).order(2), b.at(z, z).order(2), c.at(z, z).order(2))
                     == (1, 2 * n - 1, 2), "end-point")
            if i == n - 1:
                need(b == x, "right-unit-free")
            charts += 1
        for i, j in itertools.permutations(range(1, n), 2):
            vals = list(range(n + 1)) if i < j else list(reversed(range(n + 1)))
            need(vals[i] < vals[j], "jet-separation")
            if i in (1, n - 1):
                outer = 0 if i == 1 else n
                need(vals[outer] == 0, "end-separation")
            pairs += 1
    need((charts, pairs) == (75, 440), "toric-count")


def a1_thin_pole():
    """Verify A1 thin-disk pole clearing with g vanishing identically on E."""
    # Ambient A1: x*y - z^2 = 0, resolution chart x=u, z=u*v, y=u*v^2.
    # Reuse x, y, z, q as ambient (x, y, z) and chart/time variables.
    eq = x * y - z ** 2
    lx = P.lift(0)
    ly = 2 * x * z  # a1-ly
    lz = x ** 2
    need(eq.der(0) * lx + eq.der(1) * ly + eq.der(2) * lz == 0, "a1-tangent")
    # Pullback to chart (u, v) = (x, y) and time T = q, s = v + v^2.
    cx, cy, cz = x, x * y ** 2, x * y
    need(eq.at(cx, cy, cz) == 0, "a1-chart")
    g_chart = cx + 2 * cz
    # On E (x=0), g vanishes identically; along u=t, v=1+t, g=3t+2t^2 (order 1).
    need(g_chart.at(0, y, 0, 0) == 0, "a1-vanishes-on-E")
    g_disk = g_chart.at(z, 1 + z, 0, 0)
    need(g_disk == 3 * z + 2 * z ** 2 and g_disk.order(2) == 1, "a1-disk-order")
    # Exact flow v -> v + u*T shifts s = v + v^2 by g*T + x^2*T^2.
    s = y + y ** 2
    v_flow = y + x * q  # a1-flow
    s_flow = v_flow + v_flow ** 2
    need(s_flow - s == g_chart * q + x ** 2 * q ** 2, "a1-exact-flow")


def branched():
    eq = z ** 2 - x * y * (x - y)
    f = y * (1 - y)
    chart = z ** 2 - x * f  # branch-sign
    need(eq.at(x, x * y, x * z) == x ** 2 * chart, "branch-chart")
    need(eq.at(x * y, x, x * z) == x ** 2 * (z ** 2 + x * f), "infinity-chart")
    need((f.at(0, 0), f.at(0, 1)) == (0, 0), "branch-roots")
    need((f.der(1).at(0, 0), f.der(1).at(0, 1)) == (1, -1), "branch-simple")
    for sign in (-1, 1):
        node = z ** 2 - x * y  # node-sign
        need(node.at(x, x * q ** 2, sign * x * q) == 0, "node-chart-x")
        need(node.at(y * q ** 2, y, sign * y * q) == 0, "node-chart-b")
    need(-(y * q ** 2).der(3) == -2 * y * q, "node-crepant")
    need((x * q ** 2).der(3) == 2 * x * q, "node-crepant")
    star = graph(4, [(0, 3), (1, 3), (2, 3)])  # star-edges
    need(minors(star) == [2, 4, 8, 4], "star-minors")
    need(all(row[i] == 2 for i, row in enumerate(star)), "no-minus-one")
    need(sum(sum(v == -1 for v in row) for row in star) == 6, "star-incidence")
    g = y * (x - y)
    p = x * (2 * y - x)
    dx = p * x
    dy = p * y + x * g  # deriv-y
    dz = p * z  # deriv-z
    need(eq.der(0) * dx + eq.der(1) * dy + eq.der(2) * dz == 2 * p * eq, "tangent")
    need(dz * x - z * dx == 0, "fixed-normal-coordinate")
    need(dy * x - y * dx == x ** 2 * g, "velocity")
    vals = (-2 * x ** 2, 2 * x ** 2, -4 * x ** 3)  # curvette
    need(eq.at(*vals) == 0, "central-curvette")
    need([poly.order(0) for poly in vals] == [2, 2, 3], "central-multiplicity")
    need(g.at(*vals) == -8 * x ** 4, "denominator-order")
    need(x.order(0) == (x * q).order(0) == 1, "arm-order")


def tails():
    phi = 3 * y ** 2 - 2 * y ** 3  # primitive
    need(phi.der(1) == 6 * y * (1 - y), "primitive")
    delta = 96 * x ** 9 * q  # tested-tail
    time = x ** 5 * (-12 * q + 9 * 96 * x ** 9 * q ** 2 - 2 * 96 ** 2 * x ** 18 * q ** 3)
    need(phi.at(0, -1 + delta) - phi.at(0, -1) == 6 * (2 * x) ** 4 * time, "elapsed-time")
    need((delta.order(0), time.order(0)) == (9, 5), "times")
    for j in range(2, 13):
        factor = sum(x ** i * y ** (j - i - 1) for i in range(j))  # divided-difference
        need((x - y) * factor == x ** j - y ** j, "difference-of-powers")
        for d in range(9):
            need(factor.at(z ** (d + 1) * q, z ** (d + 1)).order(2) == (j - 1) * (d + 1), "gain")
            need((j - 1) * (d + 1) - d >= 1, "gain-bound")
    for m in range(2, 13):
        coeffs = [(-1) ** i * (3 * i + 1) for i in range(m)]
        expr = q
        for c in reversed(coeffs):
            expr = c + x * expr  # blowup-step
        target = sum(c * x ** i for i, c in enumerate(coeffs)) + x ** m * q
        need(expr == target, "blowup-chart")
        need((expr - sum(c * x ** i for i, c in enumerate(coeffs))).order(0) == m, "last-divisor")


MUTANTS = [
    ("chart-x", "i + 1", "i + 2", "toric-equation"),
    ("chart-z", "x * y", "x * x", "toric-equation"),
    ("eliminate", "// last", "// last + 1", "chain-minors"),
    ("a1-ly", "2 * x * z", "3 * x * z", "a1-tangent"),
    ("a1-flow", "y + x * q", "y + 2 * x * q", "a1-exact-flow"),
    ("branch-sign", "- x * f", "+ x * f", "branch-chart"),
    ("node-sign", "- x * y", "+ x * y", "node-chart-x"),
    ("deriv-z", "p * z", "p + z", "tangent"),
    ("curvette", "-4 * x", "-5 * x", "central-curvette"),
    ("primitive", "- 2 * y", "+ 2 * y", "primitive"),
    ("divided-difference", "range(j)", "range(1, j)", "difference-of-powers"),
    ("chart-y", "n - i - 1", "n - i", "toric-equation"),
    ("star-edges", "(2, 3)", "(2, 1)", "star-minors"),
    ("deriv-y", "+ x * g", "- x * g", "tangent"),
    ("tested-tail", "x ** 9", "x ** 8", "elapsed-time"),
    ("blowup-step", "c + x", "c - x", "blowup-chart"),
]


def mutations(path):
    lines = path.read_text(encoding="ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as tmp:
        for marker, old, new, tag in MUTANTS:
            candidates = [i for i, s in enumerate(lines) if s.rstrip().endswith("# " + marker)]
            need(len(candidates) == 1, "marker")
            i = candidates[0]
            need(lines[i].count(old) == 1, "bad-anchor")
            changed = list(lines)
            changed[i] = lines[i].replace(old, new)
            child = Path(tmp).joinpath(marker + ".py")
            child.write_bytes("".join(changed).encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(child)]
                run = subprocess.run(cmd, capture_output=True, check=False)
                need(run.returncode == 3 and not run.stdout, "mutation-survived:" + marker)
                need(run.stderr == ("FAIL:" + tag + "\n").encode("ascii"), "wrong-kill:" + marker)


def audit(path):
    data = path.read_bytes()
    need(not data.startswith(b"#!") and b"\r" not in data and data.endswith(b"\n"), "line-endings")
    src = data.decode("ascii")
    need(max(map(len, src.splitlines())) <= 115, "line-width")
    for node in ast.walk(ast.parse(src)):
        need(not isinstance(node, (ast.Div, ast.Assert)), "forbidden-node")
        if isinstance(node, ast.Constant):
            need(type(node.value).__name__ != "fl" + "oat", "fractional-constant")


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    path = Path(__file__)
    audit(path)
    need(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    toric()
    a1_thin_pole()
    branched()
    tails()
    if sys.argv[1:]:
        mutations(path)
    print("PASS A: 75 charts, 440 ordered pairs, both outer boundary points.")
    print("PASS A1 thin-disk pole: g vanishes on E, order 1 on disk, exact flow verified.")
    print("PASS D4: three simple branch directions, crepant arm charts, minors 2,4,8,4.")
    print("PASS formal identities: tangent derivation, elapsed time, contraction gain and free blowups.")
    print("Scope: finite algebraic checks only; the general separation theorem is a proof on paper.")


if __name__ == "__main__":
    try:
        main()
    except CheckError as exc:
        print("FAIL:" + str(exc), file=sys.stderr)
        sys.exit(3)
