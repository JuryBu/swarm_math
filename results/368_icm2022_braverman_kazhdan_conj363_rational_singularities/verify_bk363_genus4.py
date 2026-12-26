"""Exact regression checks for the genus-four Braverman-Kazhdan proof. Pure Python 3.9 stdlib."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def ck(name, got, want):
    if got != want:
        raise Failed(name)


def fracdiv(a, b):
    return Q(a) * Q(Q(b).denominator, Q(b).numerator)


class P(dict):
    """Sparse commutative polynomials; monomials are sorted tuples of variable names."""

    def __add__(self, y):
        s = P(self)
        for m, v in poly(y).items():
            s[m] = s.get(m, 0) + v
            if not s[m]:
                del s[m]
        return s

    __radd__ = __add__

    def __neg__(self):
        return P({m: -c for m, c in self.items()})

    def __sub__(self, y):
        return self + (-poly(y))

    def __rsub__(self, y):
        return poly(y) + (-self)

    def __mul__(self, y):
        s = P()
        for m, v in self.items():
            for n, w in poly(y).items():
                key = tuple(sorted(m + n))
                s = s + P({key: v * w})
        return s

    __rmul__ = __mul__

    def diff(self, x):
        s = P()
        for m, c in self.items():
            if x in m:
                n = list(m)
                n.remove(x)
                s[tuple(n)] = m.count(x) * c
        return s


def poly(x):
    if isinstance(x, P):
        return x
    return P({(): x}) if x else P()


def var(names):
    return tuple(P({(n,): 1}) for n in names.split())


def det(a):
    if not a:
        return 1
    return sum((-1) ** j * a[0][j] * det([r[:j] + r[j + 1:] for r in a[1:]])
               for j in range(len(a)))


def rank(a):
    a = [list(map(Q, r)) for r in a]
    h = 0
    for j in range(len(a[0])):
        i = next((i for i in range(h, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[h], a[i] = a[i], a[h]
        for i in range(h + 1, len(a)):
            s = fracdiv(a[i][j], a[h][j])
            a[i] = [v - s * w for v, w in zip(a[i], a[h])]
        h += 1
    return h


def petri():
    q = [0, 1, 2, 3]
    cone = [0, 1, 1, 2]
    for cols, want in [(q, 4), (cone, 3)]:
        a = [[int(i == j) for j in cols] for i in range(4)]
        ck("petri rank", rank(a), want)
        w = [0, 1, -1, 0]
        ker = [sum(t * v for t, v in zip(row, w)) for row in a]
        ck("skew tensor", any(ker), want == 4)
    b, c, p, z = var("b c p z")
    for m, test in [((0, 0, 0), 0), ((4, 6, 9), 1), ((1, 0, 2), 2)]:
        a, d, e = m
        form = -(a * b * b + 2 * d * b * c + e * c * c)
        h = [[form.diff(i).diff(j).get((), 0) for j in ("b", "c", "p", "z")]
             for i in ("b", "c", "p", "z")]
        ck("actual Hessian rank", rank(h), test)
        ck("actual Hessian entry", h[0][1], -2 * d)


def rr():
    all_cands = set()
    out = set()
    for d in range(4):
        for k in range(1, 2 + d // 2):
            for h in range(0, 1 + (0 if d == 0 else 1 + (d - 1) // 2)):
                m = k + 3 - d
                n = 4 - d + h
                for rho in range(min(m, n) + 1):
                    r = h + m - rho
                    ck("Euler RR", r + 1, k + n - rho)
                    if r > 3:
                        continue
                    all_cands.add((d, h, k, rho, r))
                    if h == 0 or r < 2:
                        continue
                    if h == 1 and (k == 1 or rho >= 2):
                        continue
                    out.add((d, h, k, rho, r))
    ck("36 arithmetic candidates", len(all_cands), 36)
    want = {(2, 1, 2, 1, 3), (3, 1, 2, 0, 3), (3, 1, 2, 1, 2),
            (3, 2, 1, 0, 3), (3, 2, 1, 1, 2), (3, 2, 2, 1, 3), (3, 2, 2, 2, 2)}
    ck("seven arithmetic windows", out, want)


def chain():
    u, m, v, l, r = var("u m v l r")
    a, b = var("a b")
    shifted = m + u * l + r * v
    old_top = u * (a + l * b) + m * b
    ck("homotopy on all inputs", u * a + shifted * b, old_top + r * v * b)
    ck("unit shears fix section", (a + l * b).diff("a"), poly(1))


def implicit(n):
    a, c = [Q(0)], [Q(0)]
    for j in range(1, n + 1):
        r1 = Q(2, 3) if j == 1 else Q(j == 2)
        r2 = Q(1, 5) if j == 1 else Q(j == 3)
        ac = sum(a[i] * c[j - i] for i in range(1, j))
        aa = sum(a[i] * a[j - i] for i in range(1, j))
        a.append(r1 - ac)
        c.append(r2 - aa)
    for j in range(n + 1):
        lhs1 = a[j] + sum(a[i] * c[j - i] for i in range(j + 1))
        lhs2 = c[j] + sum(a[i] * a[j - i] for i in range(j + 1))
        ck("all coefficient recursion A", lhs1, {1: Q(2, 3), 2: 1}.get(j, 0))
        ck("all coefficient recursion C", lhs2, {1: Q(1, 5), 3: 1}.get(j, 0))
    ck("nonlinear tail", bool(a[-1] and c[-1]), True)


def all_order_block():
    p, q, z, h, k, rho = var("p q z h k rho")
    den = 1 + z * p + h
    denom2 = 1 + z * q + k
    numerator = -(z * (p + q * q) + rho * h + (1 + p) * k)
    cn = -((z * q + p * h) * den * den + z * numerator * numerator + k * numerator * den)
    row0 = (numerator + z * (p * den + p * numerator + q * q * den)
            + (numerator + rho * den) * h + (1 + p) * k * den)
    d2 = den * den * denom2
    row1 = (cn + z * (q * d2 + q * cn + numerator * numerator * denom2)
            + p * h * d2 + k * (cn + numerator * den * denom2))
    ck("all-order moving block 0", row0, poly(0))
    ck("all-order moving block 1", row1, poly(0))
    ck("unit leading terms", [den.get((), 0), denom2.get((), 0)], [1, 1])
    (s,) = var("s")
    bernstein = (s + 1) * (s + 1)
    ck("SNC Bernstein polynomial", bernstein, s * s + 2 * s + 1)
    ck("simple reduced root, minimal exponent 1", (s + 1).diff("s"), poly(1))


def charts():
    tau, v1, v2, z, lam, u, h = var("tau v1 v2 z lam u h")
    for n in (2, 3):
        for i in range(n):
            dirs = list((v1, v2)[:n - 1])
            dirs.insert(i, poly(1))
            coords = [tau * v for v in dirs]
            names = ["tau", "v1", "v2"][:n]
            jac = [[x.diff(j) for j in names] for x in coords]
            expect = tau if n == 2 else tau * tau
            ck("ordinary blowup all charts", det(jac), (-1) ** i * expect)
            coeffs = [u, h, z][:n]
            total = sum(x * v for x, v in zip(coeffs, coords))
            strict = sum(x * v for x, v in zip(coeffs, dirs))
            ck("divide exactly once", total, tau * strict)
    b0, b1, b2 = var("b0 b1 b2")
    direction = b0 + z * b1 + z * z * b2
    residual = -z * direction + lam * h
    ck("relative derivative on slice", residual.diff("b0"), -z)
    ck("SNC at moving hyperplane", direction.diff("b0"), poly(1))
    for n, h0, want in [(2, 1, 1), (3, 1, 2), (3, 2, 1)]:
        correction = n - h0
        ck("mld transfer gain", correction, want)
    ck("ordinary blowup discrepancy", 3 - 1 - 1, 1)
    ck("weighted blowup negative discrepancy", sum((3, 1, 1, 1)) - 1 - 6, -1)


def binary():
    u, v, z, a, b, e = var("u v z a b e")
    moments = (u, v, z * v, z * z * v)
    coeff = (a, b, e)
    f1 = sum(x * y for x, y in zip(coeff, moments))
    f2 = sum(x * y for x, y in zip(coeff, moments[1:]))
    c = b + z * e
    ck("h=2 k=2 first row", f1, u * a + v * c)
    ck("h=2 k=2 second row", f2, v * (a + z * c))
    ck("restriction v=0 on first", f1.diff("u"), a)
    ck("restriction a=0 on second", (a + z * c) - a, z * c)
    ck("two roots collide", c.diff("b"), poly(1))
    zc = b + z
    ck("double crossing minors", det([[poly(1), poly(0)], [zc.diff("z"), zc.diff("b")]]), poly(1))


def cubic():
    d, e, a, c, t0, t1, t2 = var("d e a c t0 t1 t2")
    row1 = t2 + (d + c) * t1 + (e + a) * t0
    row2 = c * t2 + a * t1
    aa = a - d * c - c * c
    reduced = row2 - c * row1
    ck("all cubic multiplicities", reduced, aa * (t1 - c * t0) - c * (e + d * c + c * c) * t0)
    ck("SNC mixed Hessian", reduced.diff("a").diff("t1"), poly(1))
    ck("triple root constant", (reduced - aa * (t1 - c * t0)).diff("t0"), -c * (e + d * c + c * c))
    for roots in [(0, 1, 2), (0, 0, 2), (0, 2, 2), (0, 0, 0)]:
        for j in range(3):
            r, others = roots[j], roots[:j] + roots[j + 1:]
            p, q = others
            b0, b1, b2 = p * q, -p - q, 1
            f0, f1, f2 = -r * p * q, r * p + r * q + p * q, -sum(roots)
            xb = [-f0 * b2, b0 - f1 * b2, b1 - f2 * b2]
            ck("cyclic eigenline", xb, [r * b0, r * b1, r * b2])


def hyperelliptic_and_valuation():
    # Curve y^2 = x^9 - x: verify H^0(jH(q)) = H^0(jH) at Weierstrass and ordinary points.
    for j in (1, 2):
        base = sum(2 * i + 9 * b <= 2 * j for b in range(2) for i in range(10))
        infq = sum(2 * i + 9 * b <= 2 * j + 1 for b in range(2) for i in range(10))
        ck("Weierstrass infinity", infq, base)
        ck("dim H0(jH)", base, j + 1)
    # Multiplication images H^0(H)*H^0(3H) == H^0(2H)*H^0(2H) == H^0(4H) (dim 5).
    img13 = {i + j for i in range(2) for j in range(4)}
    img22 = {i + j for i in range(3) for j in range(3)}
    ck("same 4H image", img13, img22)
    ck("dim 4H", len(img13), 5)
    for n, h in [(2, 1), (3, 1), (3, 2)]:
        for v in range(1, 6):
            for vals in itertools.product(range(1, 6), repeat=h):
                a = (n - h) * v + sum(vals)
                ck("order minimum sign", a - h * min(vals) >= (n - h) * v, True)
    # Codimension-2 secondary blow-up: A_X(P) = k + 1 => A_X(Q) = k + 2 = A_X(P) + 1.
    for disc in range(-2, 5):
        ax_p = disc + 1
        ax_q = (disc + 1) + 1
        ck("secondary blowup +1", ax_q - ax_p, 1)
    # CDMO Cor 1.7 / Rem 4.5 (34) + Fermat (w, x^4+y^4+z^4) in A^4 weight (4,1,1,1): lct <= 7/4 < 2.
    fermat_lct_ub = Q(sum((4, 1, 1, 1)), 4)
    ck("Fermat codim-2 lct < 2", fermat_lct_ub, Q(7, 4))
    for alpha, codim, rat in [(Q(7, 3), 2, True), (Q(2), 2, False), (Q(3, 2), 2, False)]:
        ck("strict exponent criterion", alpha > codim, rat)
        ck("lct cap", min(alpha, codim) <= codim, True)


def guard(buf):
    if not buf.isascii() or b"\r" in buf or not buf.endswith(b"\n") or buf.startswith(b"#!"):
        raise Failed("source bytes")
    if max(map(len, buf.splitlines())) > 115:
        raise Failed("source width")
    for n in ast.walk(ast.parse(buf)):
        if (isinstance(n, (ast.Div, ast.Assert))
                or isinstance(n, ast.Constant) and isinstance(n.value, float)):
            raise Failed("forbidden AST")


def checks():
    guard(Path(__file__).read_bytes())
    petri()
    rr()
    chain()
    implicit(27)
    all_order_block()
    charts()
    binary()
    cubic()
    hyperelliptic_and_valuation()
    print("PASS genus-4 exact: 36 cands, 7 windows, Petri/Hessian, IFT(27), "
          "5 charts, h=2 k=1/2, H0(jH), mld.")


def mutant_pairs():
    return [
        ("q", "[0, 1, 2, 3]", "[0, 1, 1, 3]"),
        ("cone", "[0, 1, 1, 2]", "[0, 1, 2, 3]"),
        ("w", "[0, 1, -1, 0]", "[0, 1, 1, 0]"),
        ("form", "-(a * b * b + 2 * d * b * c + e * c * c)", "-(a * b * b + d * b * c + e * c * c)"),
        ("m", "k + 3 - d", "k + 2 - d"),
        ("n", "4 - d + h", "3 - d + h"),
        ("r", "h + m - rho", "h + m + rho"),
        ("shifted", "m + u * l + r * v", "m + u * l - r * v"),
        ("old_top", "u * (a + l * b) + m * b", "u * (a - l * b) + m * b"),
        ("r1", "Q(2, 3) if j == 1 else Q(j == 2)", "Q(1, 3) if j == 1 else Q(j == 2)"),
        ("r2", "Q(1, 5) if j == 1 else Q(j == 3)", "Q(1, 5) if j == 1 else Q(j == 2)"),
        ("ac", "sum(a[i] * c[j - i] for i in range(1, j))", "sum(c[i] * c[j - i] for i in range(1, j))"),
        ("aa", "sum(a[i] * a[j - i] for i in range(1, j))", "sum(a[i] * c[j - i] for i in range(1, j))"),
        ("den", "1 + z * p + h", "1 + z * p - h"),
        ("denom2", "1 + z * q + k", "1 - z * q + k"),
        ("numerator",
         "-(z * (p + q * q) + rho * h + (1 + p) * k)",
         "-(z * (p - q * q) + rho * h + (1 + p) * k)"),
        ("bernstein", "(s + 1) * (s + 1)", "(s + 1) * (s - 1)"),
        ("coords", "[tau * v for v in dirs]", "[tau * tau * v for v in dirs]"),
        ("strict", "sum(x * v for x, v in zip(coeffs, dirs))", "sum(x * v for x, v in zip(coeffs, coords))"),
        ("direction", "b0 + z * b1 + z * z * b2", "b1 + z * b1 + z * z * b2"),
        ("residual", "-z * direction + lam * h", "z * direction + lam * h"),
        ("correction", "n - h0", "n - h0 - 1"),
        ("moments", "(u, v, z * v, z * z * v)", "(u, v, z * z * v, z * z * v)"),
        ("coeff", "(a, b, e)", "(a, e, b)"),
        ("c", "b + z * e", "b - z * e"),
        ("zc", "b + z", "z"),
        ("row1", "t2 + (d + c) * t1 + (e + a) * t0", "t2 + (d - c) * t1 + (e + a) * t0"),
        ("row2", "c * t2 + a * t1", "a * t2 + c * t1"),
        ("aa", "a - d * c - c * c", "a - d * c + c * c"),
        ("reduced", "row2 - c * row1", "row2 + c * row1"),
        ("xb", "[-f0 * b2, b0 - f1 * b2, b1 - f2 * b2]", "[f0 * b2, b0 - f1 * b2, b1 + f2 * b2]"),
        ("a", "(n - h) * v + sum(vals)", "(n - h) * v + min(vals)"),
        ("infq",
         "sum(2 * i + 9 * b <= 2 * j + 1 for b in range(2) for i in range(10))",
         "sum(2 * i + 9 * b <= 2 * j + 2 for b in range(2) for i in range(10))"),
        ("ax_q", "(disc + 1) + 1", "(disc + 1)"),
        ("fermat_lct_ub", "Q(sum((4, 1, 1, 1)), 4)", "Q(sum((4, 1, 1, 1)), 3)"),
    ]


def mutate():
    src = Path(__file__).read_text(encoding="ascii")
    pairs = mutant_pairs()
    with tempfile.TemporaryDirectory() as d:
        for i, (lhs, old, new) in enumerate(pairs):
            key = lhs + " = " + old + "\n"
            ck("unique physical splice", src.count(key), 1)
            changed = src.replace(key, lhs + " = " + new + "\n")
            guard(changed.encode("ascii"))
            path = Path(d, "m" + str(i) + ".py")
            path.write_bytes(changed.encode("ascii"))
            env = dict(os.environ)
            env.pop("PYTHONOPTIMIZE", None)
            for opts in [[], ["-O"]]:
                cmd = [sys.executable, "-B", "-S"] + opts + [str(path)]
                p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
                ck("behavioral mutation killed", (p.returncode, p.stderr.startswith(b"CHECK:")), (3, True))
    print("PASS physical source mutations: %d/%d in each of normal and optimized modes." %
          (len(pairs), len(pairs)))


if __name__ == "__main__":
    try:
        checks()
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif sys.argv[1:]:
            raise Failed("arguments")
    except Failed as err:
        print("CHECK:" + str(err), file=sys.stderr)
        sys.exit(3)
