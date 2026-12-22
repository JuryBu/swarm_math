"""Finite exact checks for frhc_pge5; no third-party dependencies."""
import ast
from hashlib import sha256
from itertools import permutations
from math import comb
from pathlib import Path
import sys


ZERO = (0, 0, 0)
EX = (1, 0, 0)
EY = (0, 1, 0)
EZ = (0, 0, 1)


class VerificationError(Exception):
    """A concrete computed identity or classification failed."""


def require(condition, name):
    if not condition:
        raise VerificationError(name)


class Ring:
    """Sparse coefficient dictionaries in three formal indeterminates."""

    def __init__(self, prime):
        self.p = prime

    def constant(self, a):
        return {ZERO: a % self.p} if a % self.p else {}

    def monomial(self, coeff, exponent):
        return {exponent: coeff % self.p} if coeff % self.p else {}

    def scale(self, f, factor):
        out = {}
        for e, c in f.items():
            v = c * factor % self.p
            if v:
                out[e] = v
        return out

    def add(self, f, g):
        out = dict(f)
        for e, c in g.items():
            v = (out.get(e, 0) + c) % self.p
            if v:
                out[e] = v
            else:
                out.pop(e, None)
        return out

    def sub(self, f, g):
        return self.add(f, self.scale(g, -1))

    def mul(self, f, g):
        out = {}
        for (i, j, k), a in f.items():
            for (l, m, n), b in g.items():
                e = (i + l, j + m, k + n)
                v = (out.get(e, 0) + a * b) % self.p
                if v:
                    out[e] = v
                else:
                    out.pop(e, None)
        return out

    def power(self, f, n):
        require(n >= 0, "negative exponent")
        if n >= self.p:
            q, r = divmod(n, self.p)
            fq = {(self.p * i, self.p * j, self.p * k): c for (i, j, k), c in self.power(f, q).items()}
            return self.mul(fq, self.power(f, r))
        out = self.constant(1)
        while n:
            if n % 2:
                out = self.mul(out, f)
            n //= 2
            if n:
                f = self.mul(f, f)
        return out

    def derivative(self, f, axis):
        out = {}
        for e, c in f.items():
            v = c * e[axis] % self.p
            if v:
                target = list(e)
                target[axis] -= 1
                out[tuple(target)] = v
        return out

    def substitute(self, f, xyz):
        out = {}
        powers = [{0: self.constant(1)} for _ in range(3)]
        for e, c in f.items():
            term = self.constant(c)
            for axis in range(3):
                k = e[axis]
                if k not in powers[axis]:
                    powers[axis][k] = self.power(xyz[axis], k)
                term = self.mul(term, powers[axis][k])
            out = self.add(out, term)
        return out


def variables(R):
    return tuple(R.monomial(1, e) for e in (EX, EY, EZ))


def form_delta(R, r, h, x, y):
    return R.add(R.mul(h, x), R.power(y, r))


def evaluate_binomial(R, r, h, c, xyz):
    x, y, z = xyz
    delta = form_delta(R, r, h, x, y)
    u = R.mul(c, delta)
    hu = R.mul(h, u)
    x1 = x
    for t in range(1, r + 1):
        coeff = comb(r, t) % R.p
        if coeff:
            term = R.mul(R.power(y, r - t), R.power(h, t - 1))
            term = R.mul(term, R.power(u, t))
            x1 = R.sub(x1, R.scale(term, coeff))
    return x1, R.add(y, hu), z


def eval_difference_quotient(R, r, h, c, xyz):
    # Independent evaluation, using (B^r-A^r)/(B-A)=sum(A^i B^(r-1-i)).
    x, y, z = xyz
    u = R.mul(c, R.add(R.mul(h, x), R.power(y, r)))
    y1 = R.add(y, R.mul(h, u))
    grad = {}
    for i in range(r):
        grad = R.add(grad, R.mul(R.power(y, i), R.power(y1, r - 1 - i)))
    return R.sub(x, R.mul(u, grad)), y1, z


def jacobian(R, xyz):
    # Since the third coordinate is exactly z, expand along its row.
    require(xyz[2] == R.monomial(1, EZ), "third coordinate")
    a, b, _ = xyz
    p = R.mul(R.derivative(a, 0), R.derivative(b, 1))
    q = R.mul(R.derivative(a, 1), R.derivative(b, 0))
    return R.sub(p, q)


def weight(e, m):
    i, j, k = e
    return (m * i + j + k, i, j)


def initial(poly, m):
    e = max(poly, key=lambda exponent: weight(exponent, m))
    return e, poly[e]


def expected(r, n, d, a, b, m, prime):
    if m + n >= r:
        delta = ((1, 0, n), a)
        u0 = (1, 0, n + d)
        ucoeff = a * b
    else:
        delta = ((0, r, 0), 1)
        u0 = (0, r, d)
        ucoeff = b
    ui, uj, uk = u0
    ea = (r * ui, r * uj, r * uk + (r - 1) * n)
    eb = (ui, uj, uk + n)
    ca = -pow(a, r - 1, prime) * pow(ucoeff, r, prime) % prime
    cb = a * ucoeff % prime
    return delta, ((ea, ca), (eb, cb), (EZ, 1))


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def in_semigroup(u, v, w):
    denom = det(v, w)
    require(denom != 0, "dependent generators")
    i, ri = divmod(det(u, w), denom)
    j, rj = divmod(det(v, u), denom)
    return ri == 0 and rj == 0 and i >= 0 and j >= 0


def check_planes(heads, r, n, x_head):
    axis = 0 if x_head else 1
    other = 1 - axis
    require(all(e[other] == 0 for e, _ in heads), "leading plane")
    A, B, C = tuple((e[axis], e[2]) for e, _ in heads)
    factor = 1 if x_head else r
    require((det(A, B), det(A, C), det(B, C)) == (n * factor, r * factor, factor), "integer determinants")
    require(A == (r * B[0], r * B[1] - n * C[1]), "A=rB-nC")
    for U, V, W in permutations((A, B, C)):
        require(not in_semigroup(U, V, W), "elementary semigroup")
        require(det(U, V) != 0 and det(W, V) != 0 and det((2 * W[0], 2 * W[1]), V) != 0, "standard SU")


def parameter(R, n, profile, top):
    out = R.monomial(top, (0, 0, n))
    if profile and n:
        out = R.add(out, R.constant(1 + profile))
        if n > 1:
            out = R.add(out, R.monomial(2, (0, 0, n - 1)))
    return out


def check_case(prime, r, n, d, profile):
    R = Ring(prime)
    xyz = variables(R)
    x, y, z = xyz
    a = 1 if profile == 0 else prime - 2
    b = 1 if profile == 0 else prime - 1
    h = parameter(R, n, profile, a)
    c = parameter(R, d, profile, b)
    minus_c = R.scale(c, -1)
    original = form_delta(R, r, h, x, y)
    f = evaluate_binomial(R, r, h, c, xyz)
    inv = evaluate_binomial(R, r, h, minus_c, xyz)
    require(f == eval_difference_quotient(R, r, h, c, xyz), "independent binomial evaluation")
    require(inv == eval_difference_quotient(R, r, h, minus_c, xyz), "independent inverse evaluation")
    require(form_delta(R, r, h, f[0], f[1]) == original, "forward invariant")
    require(form_delta(R, r, h, inv[0], inv[1]) == original, "inverse invariant")
    require(evaluate_binomial(R, r, h, c, inv) == xyz, "F after inverse")
    require(evaluate_binomial(R, r, h, minus_c, f) == xyz, "inverse after F")
    if r <= 3 and n <= 2 and d <= 1:
        require(tuple(R.substitute(g, inv) for g in f) == xyz, "expanded forward composition")
        require(tuple(R.substitute(g, f) for g in inv) == xyz, "expanded inverse composition")
    require(jacobian(R, f) == R.constant(1), "forward determinant")
    require(jacobian(R, inv) == R.constant(1), "inverse determinant")
    for m in (1, r):
        target_delta, target_f = expected(r, n, d, a, b, m, prime)
        require(initial(original, m) == target_delta, "initial delta")
        actual = tuple(initial(poly, m) for poly in f)
        require(actual == target_f, "initial coordinate coefficient or exponent")
        X = m + n >= r
        check_planes(actual, r, n, X)
        degrees = tuple(weight(e, m) for e, _ in actual)
        combined = tuple(sum(t[i] for t in degrees) for i in range(3))
        require(combined > (m + 2, 1, 1), "criterion degree threshold")
    return len(f[0]) + len(f[1]) + len(f[2])


def check_ring_basics():
    for p in (5, 7, 11):
        R = Ring(p)
        x, y, z = variables(R)
        f = R.add(R.add(x, y), z)
        for n in (p - 1, p, p + 1, 2 * p):
            v = {(i, j, n - i - j): (comb(n, i) * comb(n - i, j)) % p
                 for i in range(n + 1) for j in range(n - i + 1)}
            v = {e: c for e, c in v.items() if c}
            require(R.power(f, n) == v, "multinomial/power cross-check")
        require(R.derivative(R.mul(x, y), 0) == y, "mixed derivative x")
        require(R.derivative(R.mul(x, y), 1) == x, "mixed derivative y")
        require(R.derivative(R.mul(x, y), 2) == {}, "absent derivative z")
        require(R.derivative(R.power(x, p), 0) == {}, "Frobenius derivative")


def clean_source():
    source = Path(__file__).read_bytes()
    require(not source.startswith(b"\xef\xbb\xbf") and b"\r" not in source and source.endswith(b"\n"), "UTF-8/LF only")
    longest = max(map(len, source.splitlines()))
    require(longest <= 240, "maximum source line")
    code = source.decode("utf-8")
    tree = ast.parse(code, feature_version=(3, 9))
    disallowed = {"Match", "Assert"}
    for node in ast.walk(tree):
        require(type(node).__name__ not in disallowed, "forbidden AST node")
        if isinstance(node, ast.Attribute):
            require(node.attr not in {"bit_count", "pairwise"}, "forbidden API")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, (float, complex)), "non-integer literal")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            require(not isinstance(node.right, ast.UnaryOp) or not isinstance(node.right.op, ast.USub), "negative power")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "pow":
            rhs = node.args[1]
            require(not isinstance(rhs, ast.UnaryOp) or not isinstance(rhs.op, ast.USub), "negative pow call")
        if isinstance(node, ast.keyword):
            require(node.arg != "strict", "zip strict not permitted")
    return source, code, longest


def negative_controls(code):
    # Prefixes are assembled, not duplicated as executable math lines.
    checks = (
        ("h*x", "    return R.add(R.mul(h, x), R.power(y, r))", "    return R.add(x, R.power(y, r))"),
        ("y^r", "    return R.add(R.mul(h, x), R.power(y, r))", "    return R.add(R.mul(h, x), R.power(y, r + 1))"),
        ("parameter c", "    u = R.mul(c, delta)", "    u = delta"),
        ("hu", "    hu = R.mul(h, u)", "    hu = u"),
        ("first sign", "            x1 = R.sub(x1, R.scale(term, coeff))", "            x1 = R.add(x1, R.scale(term, coeff))"),
        ("second sign", "    return x1, R.add(y, hu), z", "    return x1, R.sub(y, hu), z"),
        ("third coordinate", "    return x1, R.add(y, hu), z", "    return x1, R.add(y, hu), R.add(z, x)"),
        ("highest t", "    for t in range(1, r + 1):", "    for t in range(1, r):"),
        ("lowest t", "    for t in range(1, r + 1):", "    for t in range(2, r + 1):"),
        ("binomial multiplicity", "        coeff = comb(r, t) % R.p", "        coeff = (comb(r, t) + 1) % R.p"),
        ("h exponent", "            term = R.mul(R.power(y, r - t), R.power(h, t - 1))", "            term = R.mul(R.power(y, r - t), R.power(h, t))"),
        ("y exponent", "            term = R.mul(R.power(y, r - t), R.power(h, t - 1))", "            term = R.mul(R.power(y, r - t + 1), R.power(h, t - 1))"),
        ("u exponent", "            term = R.mul(term, R.power(u, t))", "            term = R.mul(term, R.power(u, t + 1))"),
        ("inverse sign", "    minus_c = R.scale(c, -1)", "    minus_c = c"),
        ("formal differentiation", "            v = c * e[axis] % self.p", "            v = c % self.p if e[axis] else 0"),
        ("Jacobian sign", "    return R.sub(p, q)", "    return R.add(p, q)"),
        ("boundary tie", "    if m + n >= r:", "    if m + n > r:"),
        ("dominant plane formula", "    ea = (r * ui, r * uj, r * uk + (r - 1) * n)", "    ea = (r * ui, r * uj, r * uk + r * n)"),
        ("leading coefficient", "    cb = a * ucoeff % prime", "    cb = ucoeff % prime"),
        ("cone vs semigroup", "    return ri == 0 and rj == 0 and i >= 0 and j >= 0", "    return i >= 0 and j >= 0"),
        ("lattice determinant reduction", "    return u[0] * v[1] - u[1] * v[0]", "    return (u[0] * v[1] - u[1] * v[0]) % 5"),
        ("weighted order", "    return (m * i + j + k, i, j)", "    return (m * i + j + k, j, i)"),
        ("Freshman's dream", "            fq = {(self.p * i, self.p * j, self.p * k): c for (i, j, k), c in self.power(f, q).items()}",
         "            fq = {(self.p * i, self.p * j, k): c for (i, j, k), c in self.power(f, q).items()}"),
    )
    probes = ((5, 3, 1, 1, 1), (7, 2, 1, 1, 1), (5, 5, 5, 5, 0), (11, 4, 3, 1, 1))
    trapped = []
    for label, old, new in checks:
        old_line, new_line = old + "\n", new + "\n"
        require(code.count(old_line) == 1, "mutation target is not unique: " + label)
        altered = code.replace(old_line, new_line, 1)
        scope = {"__name__": "_frhc_mutant_", "__file__": __file__}
        exec(compile(altered, "<mutant: " + label + ">", "exec"), scope)
        try:
            scope["check_ring_basics"]()
            for case in probes:
                scope["check_case"](*case)
        except scope["VerificationError"] as failure:
            trapped.append(label + " -> " + str(failure))
        else:
            raise VerificationError("semantic mutant survived: " + label)
    return trapped


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source, code, longest = clean_source()
    check_ring_basics()
    cases = []
    for p in (5, 7, 11):
        for n in range(1, 6):
            for r in (2, 3, p, p + 1):
                cases.append((p, r, n, (0, 1, 2)[(r + n) % 3], (r + n) % 2))
        cases.extend(((p, p, p, p, 0), (p, 2 * p, 1, p, 1), (p, 3 * p, 1, 0, 0)))
    peak = max(check_case(*case) for case in cases)
    trapped = negative_controls(code)
    print("frhc_pge5 exact sparse-polynomial verification PASS")
    print("primes=5,7,11 cases={} weight_cases={} ordered_triples={} largest_support={}".format(len(cases), 2 * len(cases), 12 * len(cases), peak))
    print("checked: mutual inverses, invariant, Jacobian, leading coefficients/exponents, lattice and standard SU")
    print("negative_controls={}/{}".format(len(trapped), len(trapped)))
    for item in trapped:
        print("  " + item)
    print("source=Python3.9 grammar UTF-8 LF max_line={} sha256={}".format(longest, sha256(source).hexdigest()))


if __name__ == "__main__":
    main()
