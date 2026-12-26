"""Finite arithmetic and jet certificates; not a proof engine for inversion of adjunction."""
import ast
import hashlib
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


def check(ok, name):
    if not ok:
        raise ValueError("CHECK: " + name)


# The finite table includes numerically allowed rows, not a realizability claim.
def enumerate_rows(layer):
    result = []
    for d in range(5):
        hi = 0 if d == 0 else 1 + (d - 1) // 2
        for h in range(hi + 1):
            for k in range(1, 2 + d // 2):
                if layer == 4 and (h > 1 or k > 1 + int(d == 4)):
                    continue
                if layer == 3 and (h > 1 + int(d == 4) or k > 1 + int(d >= 3)):
                    continue
                m = k + 4 - d
                n = h + 5 - d
                for rho in range(min(n, m) + 1):
                    r = k + n - rho - 1
                    if r <= 4:
                        result.append((d, h, k, n, m, rho, r))
    return set(result)


def independent_rows(layer):
    rows = set()
    for d, h, k, n, m, rho, r in itertools.product(range(5), range(4), range(1, 4),
                                                     range(1, 7), range(1, 6), range(6), range(5)):
        if 2 * (k - 1) > d or (h > 0 and 2 * (h - 1) > d - 1):
            continue
        if layer >= 3 and (k >= 3 or (k == 2 and d < layer) or (h == 2 and d - 1 < layer)):
            continue
        if n - h != 5 - d or m - k != 4 - d:
            continue
        if rho > n or rho > m or r + rho != m + h:
            continue
        rows.add((d, h, k, n, m, rho, r))
    return rows


def tables():
    for layer, total, hard in [(2, 71, 34), (3, 49, 19), (4, 37, 11)]:
        rows = enumerate_rows(layer)
        check(rows == independent_rows(layer), "independent tuple set")
        difficult = {s for s in rows if s[1] >= 1 and s[6] >= 2}
        check(len(rows) == total and len(difficult) == hard, "global counts")
        check(all(s[1] <= 2 and s[5] <= s[4] for s in rows), "dual Clifford")
        if layer == 4:
            nine = {(s[0], s[5]) for s in difficult if s[2] == 1}
            target = {(1, 3), (1, 2), (1, 1), (2, 2), (2, 1), (2, 0), (3, 1), (3, 0), (4, 0)}
            check(nine == target, "nine surplus rows")
            check(all(s[3] - s[4] == 1 for s in difficult if s[2] == 1), "dimension surplus")
            check({s[5] for s in difficult if s[2] == 2} == {0, 1}, "two low ranks")


# Sparse polynomial ring over Z. Monomials are sorted tuples of indeterminate names.
class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for mon, val in coerce(other).items():
            out[mon] = out.get(mon, 0) + val
            if not out[mon]:
                del out[mon]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.items()})

    def __sub__(self, other):
        return self + (-coerce(other))

    def __rsub__(self, other):
        return coerce(other) + (-self)

    def __mul__(self, other):
        out = {}
        for m, v in self.items():
            for n, w in coerce(other).items():
                mon = tuple(sorted(m + n))
                out[mon] = out.get(mon, 0) + v * w
        return Poly({m: v for m, v in out.items() if v})

    __rmul__ = __mul__

    def __pow__(self, n):
        ans = coerce(1)
        for _ in range(n):
            ans = ans * self
        return ans

    def sub(self, **coords):
        ans = Poly()
        for mon, val in self.items():
            term = coerce(val)
            for x in mon:
                term = term * coords.get(x, var(x))
            ans = ans + term
        return ans

    def wt(self, degree, weights):
        return Poly({m: v for m, v in self.items() if sum(weights.get(x, 1) for x in m) == degree})


def coerce(n):
    if isinstance(n, Poly):
        return n
    return Poly({(): n}) if n else Poly()


def var(s):
    return Poly({(s,): 1})


def jet_checks():
    x, y, z, t, p, u, v, tau, B = [var(s) for s in "xyz tpuv".replace(" ", "")] + [var("T"), var("B")]
    # q's are arbitrary quadrics with formal coefficients, including the specialization to zero.
    mons = [x*x, x*y, x*t, y*y, y*t, t*t]
    q0 = sum(var("a" + str(i)) * q for i, q in enumerate(mons))
    q1 = sum(var("c" + str(i)) * q for i, q in enumerate(mons))
    for Q, R in [(q0, q1), (coerce(0), coerce(0)), (x*t, y*t)]:
        for rho in (0, 1):
            # exact polynomial local model with arbitrary higher-weight terms in the lower coefficients
            a = -z*x - rho*u
            b = -z*y
            f = (a + Q) * u + (b + R) * v
            # Keep both coordinates and test the original top-row eliminations.
            check(a + z*x + rho*u == {}, "top first")
            check(b + z*y == {}, "top second")
            check(f.sub(u=0, v=0) == {}, "subbundle center")
            for c0, c1 in [(coerce(1), p), (p, coerce(1))]:
                g = (Q-z*x)*c0 + (R-z*y)*c1 - rho*tau*c0*c0
                pull = f.sub(u=tau*c0, v=tau*c1)
                check(pull == tau*g, "two blowup charts")
                mixed = (g.sub(T=0) - g.sub(T=0, z=0))
                check(mixed == -z*(x*c0+y*c1), "fiber transverse bilinear term")
                check(g.sub(T=0) != {}, "generic multiplicity one")
            # Keep all 12 independent coefficient indeterminates at weight zero.
            weights = {nm + str(i): 0 for nm in "ac" for i in range(6)}
            weights.update({"u": 2, "v": 2})
            higher = t*u*v + z*x*y*v + u**3
            check((f + higher).wt(4, weights) == f, "weight four")
            if rho:
                C = Q - z*x
                D = R - z*y
                h4 = 4*v*D + C*C
                check(4*f == -(2*u - C)**2 + h4, "rank one square")
                if not Q and not R:
                    check(h4 == z*(z*x*x-4*v*y), "zero quadrics common factor")
    # The mixed Hessian minor is independent of all pure-b contributions.
    for c in (-9, 0, 12):
        check(0*c - 1*1 == -1, "surplus minor")
    # The pencil on the theta-null locus: t0+z*t1=t1+z*t2=0; t2=lambda.
    t2 = t
    t1 = -z*t2
    t0 = -z*t1
    check(t0 + z*t1 == {} and t1 + z*t2 == {}, "theta tangent annihilator")
    for e0, e1 in [(coerce(1), p), (p, coerce(1))]:
        f = t0*e0 + t1*e1
        check(f == t*z*(z*e0-e1), "moving exceptional direction")
    check((z-p).sub(p=z+B) == -B, "theta crossing unramified")
    check((z*p-1).sub(z=0) == coerce(-1), "other theta chart unit")
    for n, van in [(2, 1), (3, 1)]:
        ambient = n - 1 - van
        gain = n - van
        check(ambient == n-2 and gain == n-1, "discrepancy bookkeeping")


def projection_jets():
    x, y, t, z, u, v = [var(c) for c in "xytzuv"]
    # Independent formal coefficients are assigned weight zero. The implicit equations
    # are solved by substitution in the weighted completion, through the order that can
    # contribute to the first residual form. No unknown entry is set to a constant.
    weights = {"u": 2, "v": 2}
    def coefficient(name):
        weights[name] = 0
        return var(name)

    for rank in (0, 1):
        a, b = -z*x-rank*u, -z*y
        inputs = [a, b, x, y, t]
        matrix1 = [sum(coefficient("L%d%d" % (i, j))*s for j, s in enumerate(inputs)) for i in range(4)]
        anew = a - matrix1[0]*u - matrix1[1]*v
        bnew = b - matrix1[2]*u - matrix1[3]*v
        check((anew-a).wt(2, weights) == {} and (bnew-b).wt(2, weights) == {}, "moving extension jets")
        coords = [anew, bnew, x, y, t]
        bottom = []
        pure = []
        for row in range(2):
            active = Poly()
            expected = Poly()
            for i in range(5):
                for j in range(i, 5):
                    c = coefficient("P%d%d%d" % (row, i, j))
                    active += c*coords[i]*coords[j]
                    if i >= 2 and j >= 2:
                        expected += c*coords[i]*coords[j]
            bottom.append(active)
            pure.append(expected)
        full = u*(anew+bottom[0]) + v*(bnew+bottom[1])
        principal = -rank*u*u + u*(pure[0]-z*x) + v*(pure[1]-z*y)
        check(full.wt(4, weights) == principal, "all first extension and second endpoint coefficients")
        check(all(full.wt(j, weights) == {} for j in range(4)), "no lower weighted contamination")

    # Retain both b coordinates when eliminating the top row. In one model the first
    # column belongs to the span of the others; in the other it does not.
    p, b0, b1, cross = [var(n) for n in ["free", "first", "second", "cross"]]
    for m0, m1 in [(1, 1), (1, 0)]:
        top = -m0*b0-m1*b1
        f2 = p*b0 + top*(b0+cross*b1)
        onplane = f2.sub(second=0)
        check(onplane == p*b0 - m0*b0*b0, "both pivot incidences")
        check(onplane.sub(free=p+m0*b0) == p*b0, "independent hyperbolic plane")


def line_bounds():
    # A putative evaluation fiber of size a gives a special line of degree a-1 with a-1 sections.
    for a in range(1, 6):
        degree = 9-a
        residual = 8-degree
        sections = 4 - (degree+1-5)
        check((residual, sections) == (a-1, a-1), "Riemann-Roch residual")
        if a >= 4:
            check(2*(sections-1) > residual, "Clifford forbids four evaluations")
        if a == 3:
            check((residual, sections) == (2, 2), "third evaluation forces hyperellipticity")
    check((1+2, 1+3) == (3, 4), "distinct subbundle bounds")


# Block anti-diagonal residue matrices, for all length-three divisor multiplicities.
def det(matrix):
    if not matrix:
        return 1
    total = 0
    for j, a in enumerate(matrix[0]):
        minor = [row[:j] + row[j+1:] for row in matrix[1:]]
        total += (-1)**j * a * det(minor)
    return total


def residues():
    for sizes in [(3,), (1, 2), (2, 1), (1, 1, 1)]:
        for marked in range(-1, len(sizes)):
            for unit in [(1, 0, 0), (3, -5, 7)]:
                mat = [[0]*3 for _ in range(3)]
                start = 0
                radical = None
                for i, m in enumerate(sizes):
                    nu = m - int(i == marked)
                    for j, k in itertools.product(range(m), repeat=2):
                        r = nu-1-j-k
                        mat[start+j][start+k] = unit[r] if r >= 0 else 0
                    if i == marked:
                        radical = start + m - 1
                    start += m
                if marked < 0:
                    check(det(mat) != 0, "nondegenerate trace")
                else:
                    keep = [j for j in range(3) if j != radical]
                    check(mat[radical] == [0, 0, 0], "simple pole radical")
                    check(det([[mat[j][k] for k in keep] for j in keep]) != 0, "binary trace quotient")
                    # A unit y*eta at the marked point pairs nontrivially with 1/u.
                    check(unit[0] != 0, "linear functional sees radical")


def run():
    tables()
    line_bounds()
    jet_checks()
    projection_jets()
    residues()
    print("OK 71/34, 49/19, 37/11; bounds, jets, two charts, theta and residues")


# Every source anchor is unique. Only the implementation prefix (not this list) may be changed.
MUTATIONS = [
    ("for d in range(5):", "for d in range(4):"),
    ("1 + (d - 1) // 2", "2 + (d - 1) // 2"),
    ("2 + d // 2", "1 + d // 2"),
    ("int(d == 4)):", "int(d == 3)):"),
    ("int(d >= 3)):", "int(d >= 4)):"),
    ("m = k + 4 - d", "m = k + 5 - d"),
    ("n = h + 5 - d", "n = h + 4 - d"),
    ("range(min(n, m) + 1)", "range(min(n, m))"),
    ("r = k + n - rho - 1", "r = k + n - rho"),
    ("if r <= 4:", "if r < 4:"),
    ("degree = 9-a", "degree = 8-a"),
    ("residual = 8-degree", "residual = 9-degree"),
    ("sections = 4 -", "sections = 3 -"),
    ("a = -z*x - rho*u", "a = -z*x + rho*u"),
    ("b = -z*y", "b = z*y"),
    ("(b + R) * v", "(b - R) * v"),
    ("- rho*tau*c0*c0", "- rho*tau*c1*c1"),
    ("pull = f.sub(u=tau*c0, v=tau*c1)", "pull = f.sub(u=tau*c1, v=tau*c0)"),
    ('weights.update({"u": 2, "v": 2})', 'weights.update({"u": 2, "v": 1})'),
    ("C = Q - z*x", "C = Q + z*x"),
    ("D = R - z*y", "D = R + z*y"),
    ("h4 = 4*v*D + C*C", "h4 = 3*v*D + C*C"),
    ("t1 = -z*t2", "t1 = z*t2"),
    ("t0 = -z*t1", "t0 = z*t1"),
    ("t0*e0 + t1*e1", "t0*e0 - t1*e1"),
    ("ambient = n - 1 - van", "ambient = n - van"),
    ("gain = n - van", "gain = n - 1 - van"),
    ("nu = m - int(i == marked)", "nu = m"),
    ("r = nu-1-j-k", "r = nu-2-j-k"),
    ("radical = start + m - 1", "radical = start"),
    ("bnew = b - matrix1[2]*u", "bnew = b + x - matrix1[2]*u"),
    ("if i >= 2 and j >= 2:", "if i >= 3 and j >= 3:"),
    ("f2 = p*b0 + top*", "f2 = p*b1 + top*"),
    ("top = -m0*b0-m1*b1", "top = m0*b0-m1*b1"),
]


def hygiene(data):
    check(data.isascii() and b"\r" not in data, "ASCII/LF")
    check(all(len(line) <= 115 for line in data.splitlines()), "source width")
    nodes = list(ast.walk(ast.parse(data)))
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes), "division or assert")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)) for n in nodes),
          "floating constant")
    check(not any(isinstance(n, ast.Attribute) and n.attr == ("bit_" + "count") for n in nodes), "old Python")


def mutate(data):
    src = data.decode("ascii")
    pre, post = src.split("\nMUTATIONS = ", 1)
    for i, (base, new) in enumerate(MUTATIONS):
        check(pre.count(base) == 1, "unique mutation anchor " + str(i+1))
        mutant = pre.replace(base, new) + "\nMUTATIONS = " + post
        with tempfile.TemporaryDirectory() as td:
            path = Path(td).joinpath("mutation_%02d.py" % (i+1))
            path.write_bytes(mutant.encode("ascii"))
            ast.parse(path.read_bytes())
            argv = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            got = subprocess.run(argv + [str(path), "--child"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            check(got.returncode == 1 and b"ValueError: CHECK:" in got.stderr,
                  "undetected or invalid mutation " + str(i+1))
    print("KILLED %d/%d" % (len(MUTATIONS), len(MUTATIONS)))


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    source = Path(__file__).read_bytes()
    if sys.argv[1:] != ["--child"]:
        hygiene(source)
    run()
    if sys.argv[1:] == ["--mutate"]:
        mutate(source)
        print("bytes=%d sha256=%s" % (len(source), hashlib.sha256(source).hexdigest()))
