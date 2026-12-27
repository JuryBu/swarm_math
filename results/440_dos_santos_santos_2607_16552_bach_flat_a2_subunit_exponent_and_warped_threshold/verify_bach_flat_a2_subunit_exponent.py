"""Exact polynomial certificates and physical mutation tests. Python 3.9+."""
import ast
from fractions import Fraction as q
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
ZERO = (0,) * 6
checks = []


class Poly(dict):
    def __init__(self, terms=0):
        if not isinstance(terms, dict):
            terms = {ZERO: terms}
        super().__init__((k, q(v)) for k, v in terms.items() if v)

    def __add__(self, rhs):
        terms = dict(self)
        for k, v in Poly(rhs).items():
            terms[k] = terms.get(k, 0) + v
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, rhs):
        return self + (-Poly(rhs))

    def __rsub__(self, lhs):
        return Poly(lhs) + (-self)

    def __mul__(self, rhs):
        ans = {}
        for a, v in self.items():
            for b, w in Poly(rhs).items():
                k = tuple(i + j for i, j in zip(a, b))
                ans[k] = ans.get(k, 0) + v * w
        return Poly(ans)

    __rmul__ = __mul__

    def __pow__(self, power):
        result = Poly(1)
        for _ in range(power):
            result = result * self
        return result

    def deriv(self, axis):
        terms = {}
        for k, v in self.items():
            j = list(k)
            if j[axis]:
                j[axis] -= 1
                terms[tuple(j)] = v * k[axis]
        return Poly(terms)


def letter(axis):
    k = list(ZERO)
    k[axis] = 1
    return Poly({tuple(k): 1})


def check(flag, name):
    if not flag:
        raise ValueError("CERTIFICATE: " + name)
    checks.append(name)


def eq(left, right, name):
    check(Poly(left) == Poly(right), name)


def positive(expr, name, strict=True):
    expr = Poly(expr)
    check(all(c >= 0 for c in expr.values()) and (not strict or expr.get(ZERO, 0) > 0), name)


def algebra():
    # n=3+s, s nonnegative. Other letters are independent indeterminates.
    n0, x, y, b, g, t = [letter(j) for j in range(6)]
    n = n0 + 3
    scalar = (n - 1) * b ** 2 - n * g  # M01
    eq(scalar + n * g, n * b ** 2 - b ** 2, "constant sigma2 coupling")
    eq(scalar.deriv(3), 2 * (n - 1) * b, "differentiate n*u in s")
    eq(scalar.deriv(4), -n, "differentiate in twice-sigma2")
    drift = (n - 1) * b - n * t  # M02
    eq(drift + t * n, (n - 1) * b, "Newton trace-free eigenvalue")
    # Exact square certificate (n-1)*sum_rest(t_j^2)-t_i^2 = sum pair-differences^2.
    vals = [x, y, b, t]
    pairs = sum((v - w) ** 2 for i, v in enumerate(vals) for w in vals[i + 1:])
    eq(pairs, len(vals) * sum(v ** 2 for v in vals) - sum(vals) ** 2, "pair-variance")
    # Closed form holds for any number of terms by appending a new one of value t.
    count = n - 1
    appended = count * t ** 2 - 2 * t * x + y  # M03
    eq((count + 1) * (y + t ** 2) - (x + t) ** 2 - (count * y - x ** 2),
       appended, "pair-variance induction")
    # Q=1-xy, |x|<1, |y|<=1. PSD certificate: (1-x)+(x*(1-y)), for x>=0.
    newton = (1 - x) + x * (1 - y)  # M04
    eq(newton, 1 - x * y, "positive Newton direction")
    gradient = 1 - x ** 2  # M05
    eq(gradient, (1 - x) * (1 + x), "strict residual radial energy")
    transverse = n * (1 - y ** 2) + (x - y) ** 2  # M06
    eq(transverse, n - (n - 1) * y ** 2 - 2 * x * y + x ** 2, "wedge trace removal")
    identity = gradient + (1 - y ** 2) + (x - y) ** 2  # M07
    eq(identity, 2 * newton, "anisotropic deficit")
    eq(gradient + transverse - identity, (n - 1) * (1 - y ** 2), "wedge domination")
    # Sorted guarantees for the two shape branches; positive coefficient checks hold for every n.
    small = 49 * (n - 1) - 64 - 8 * n  # M08
    eq(small, 41 * n0 + 10, "small shape threshold polynomial")
    positive(small, "seven-eighths spectral gap")
    big = 1024 * n  # M09
    eq(big, 2 ** 10 * n, "coercivity constant")
    positive(big - 32 * n, "large-shape Cotton coefficient")
    positive(big - 32, "small-x branch")
    positive(big * (n - 1) - 512 * n * n, "small-shape high-x branch")
    eq(q(15, 16) - q(7, 8), q(1, 16), "separation")
    # Sharp projection: fourth moment g; denominator 2(n-1)(n-2).
    norm = (1 - g) * (n - 1) * (n - 2)  # M10
    removed = 2 * (n - 1) * g - 1  # M11
    projected = norm - removed
    eq(projected, (n - 2) ** 2 - (n - 1) * (n * g - 1), "Weyl residual")
    ai_num = 1 - 2 * (n - 1) * t ** 2  # M12
    eq(ai_num - 1, -2 * (n - 1) * t ** 2, "projected row sum zero")
    positive(n * (n - 1) - (n - 2) ** 2, "Weyl budget dominates shape")
    sqrt_slack = (1 - x * q(1, 2)) ** 2 - (1 - x)  # M13
    eq(sqrt_slack, x ** 2 * q(1, 4), "Weyl square root majorant")
    young = 32 * x ** 2 + q(1, 8) * y ** 2 - 4 * x * y  # M14
    eq(young, q(1, 8) * (16 * x - y) ** 2, "shape derivative discriminant")
    cotton = x ** 2 + y ** 2 - 2 * x * y  # M15
    eq(cotton, (x - y) ** 2, "Cotton cross-term discriminant")
    lam = q(1, 256)  # M16
    eq(2 ** 22 * n * lam, 16 * big, "announced endpoint")
    loss = 32 * lam + lam * q(1, 16)  # M17
    eq(loss, q(513, 4096), "angular absorption cost")
    positive(q(1, 2) - loss, "angular energy reserve")
    remainder = q(1, 2) - q(1, 8) - 2 * q(1, 16)  # M18
    eq(remainder, q(1, 4), "Cotton energy reserve")
    positive(q(1, 2) - lam * q(1, 8) - q(1, 4), "positive combined G")
    eq(lam * remainder - lam * q(1, 8), lam * q(1, 8), "positive combined gamma-C squared")
    # f=(u+epsilon)^(p-1)*(u+B)^(-1/2): multiply logarithmic derivative by 2(u+epsilon)(u+B).
    lognum = 2 * (b - 1) * (x + g) - (x + t)  # M19
    eq(lognum + x + t, 2 * (b - 1) * (x + g), "regularized denominator cancellation")
    model_x = 1 - t ** 2  # M20
    model_y = 1 - t  # M21
    raw_g = n * (1 - model_x ** 2) + 2 * (model_x - model_y) ** 2
    raw_q = 1 - model_x * model_y
    eq(raw_q, t + t ** 2 - t ** 3, "raw scalar barrier denominator")
    eq(raw_g, t ** 2 * ((2 - t ** 2) * n + 2 * (1 - t) ** 2), "raw scalar barrier numerator")
    # Cylinder: eigenvalues (-b,b,...,b). Both checks independent of n.
    s = (n - 2) * b  # M22
    sigma2_twice = (n - 1) * (n - 4) * b ** 2  # M23
    eq(sigma2_twice, s ** 2 - n * b ** 2, "cylinder sigma2")
    nu = 4 * (n - 1) * b ** 2  # M24
    eq(nu, n * n * b ** 2 - s ** 2, "cylinder traceless norm")
    eq(4 * (nu + n * sigma2_twice), (n - 2) ** 2 * nu, "cylinder exact equality")
    eq((n - 1) * n * b ** 2, (n * b) ** 2 - n * b ** 2, "positive sphere sigma2, zero E")
    # Warped case: b>1, t=b^2-1=m*r^(-n), b*r*db/dr=-nt/2.
    mass = b ** 2 - 1  # M25
    scaled_gap = n * mass  # M26
    bc4 = 4 * b ** 2 - scaled_gap  # M27
    eq(bc4 + (n - 4) * b ** 2, n, "warped positive constant sigma2")
    scaled_s = 2 * n * b ** 2 - scaled_gap  # M28
    eq(scaled_s, n * (b ** 2 + 1), "warped scalar curvature")
    eq(2 * scaled_s - (n - 2) * scaled_gap, n * bc4, "warped reaction equals radial curvature")
    logh = -2 * n * b ** 2 + n * mass  # M29
    eq(logh, -n * (b ** 2 + 1), "strict radial gap derivative")
    eq(mass.deriv(3) * (-n * mass), -2 * b * n * mass, "mass ODE")
    turns = 4 * y + (4 - n) * x  # M30
    eq(turns, 4 * (y + x) - n * x, "turning potential log derivative")
    eq(2 * q(1, 2) ** 4, q(1, 8), "strict interior interval witness")
    # d artanh(r')=r''/(1-r'^2). Coefficient n*m/4 with negative sign after substituting c=-r''/r.
    primitive = -n * x * y * q(1, 4)  # M31
    eq(4 * primitive + n * x * y, 0, "atanh primitive after clearing denominator")
    threshold = 2 * x - 1  # M32
    eq(threshold, 2 * (x - q(1, 2)), "sharp warped exponent")
    # Trig-free sign interval: V^2 at the two rational bracket ends exceeds one.
    for dim in (5, 6, 7, 12, 35, 101):
        mass_value = q(1, 2 ** dim)
        left = q(1, 2 ** (dim + 1))
        def potential(rad):
            return rad ** 4 + mass_value * rad ** (4 - dim)
        check(potential(left) > 1 and potential(q(1, 2)) == q(1, 8) and potential(q(1)) > 1,
              "rational turning brackets " + str(dim))
    # Exact projected norm from actual trace-free arrays, not just the contracted expression.
    for dim in range(3, 17):
        vals = list(range(dim - 1))
        vals.append(-sum(vals))
        norm2 = sum(i * i for i in vals)
        adj = [q(-2 * (dim - 1) * i * i + norm2, 2 * (dim - 1) * (dim - 2)) for i in vals]
        res = [[i * j - l - r if a != b else 0 for b, (j, r) in enumerate(zip(vals, adj))]
               for a, (i, l) in enumerate(zip(vals, adj))]
        check(all(sum(row) == 0 for row in res), "orthogonal projection rows " + str(dim))
        total = sum(j * j for row in res for j in row)
        moment = sum(j ** 4 for j in vals)
        rhs = q(dim - 2, dim - 1) * norm2 ** 2 - q(dim * moment - norm2 ** 2, dim - 2)
        check(total == rhs, "orthogonal projection target " + str(dim))



def tensor_arrays():
    # Full first-jet arrays in rational eigenframes. These are checks, not global examples.
    for n in (4, 5, 7, 10):
        a = q(n - 1, n)
        for trial in (0, 1, 2):
            e = [q(1, 2), q(1, 2), q(-1, 2), q(-1, 2)] + [q(0)] * (n - 4)
            axis = [q((i + 2) ** (trial + 1)) for i in range(n)]
            mean = q(sum(axis), n)
            axis = [t - mean for t in axis]
            ref = q(2 * sum(x * y for x, y in zip(e, axis)), sum(x * x for x in axis))
            e = [x - ref * y for x, y in zip(e, axis)]
            check(sum(e) == 0 and sum(t ** 2 for t in e) == 1, "centered unit eigenframe")
            k = q(trial + 1, trial + 3)
            v = [q(i + 1, 3) * (-1) ** i for i in range(n)]
            cubic = sum(t ** 3 for t in e)
            orth = [t ** 2 - q(1, n) - cubic * t for t in e]
            h = [[[v[i] * orth[j] if j == l else 0 for l in range(n)] for j in range(n)] for i in range(n)]
            for i in range(n):
                for j in range(n):
                    if j != i:
                        h[j][j][i] = q((k - e[i]) * v[i] - h[i][i][i], n - 1)
                        h[j][i][j] = h[j][j][i]
            tr = [i + q(k, n - 1) for i in e]
            ids = [(i, j, l) for i in range(n) for j in range(n) for l in range(n)]
            ds = {(i, j, l): h[i][j][l] + (v[i] * tr[j] if j == l else 0) for i, j, l in ids}
            ct = {(i, j, l): ds[i, j, l] - ds[j, i, l] for i, j, l in ids}
            check(all(sum(ct[i, j, j] for j in range(n)) == 0 for i in range(n)), "Cotton traces")
            g = sum(t ** 2 for t in ds.values()) - sum((q(k, a) * w) ** 2 for w in v)
            h2 = sum(h[i][j][l] ** 2 for i, j, l in ids)
            eq(g, h2 + (1 - q(k * k, a)) * sum(w ** 2 for w in v), "jet gradient identity")
            c2 = sum(t ** 2 for t in ct.values())
            gamma = sum((t ** 2 - q(1, n)) ** 2 for t in e)
            energy = sum((1 - q(k * t, a)) * w * w for t, w in zip(e, v))
            check(0 < energy <= 1024 * n * (g + gamma * c2), "jet Cotton-coercivity")
            ce = sum(ct[i, j, j] * e[j] * v[i] for i in range(n) for j in range(n))
            wedge = sum(ct[i, j, l] * ((v[i] * tr[j] if j == l else 0) -
                        (v[j] * tr[i] if i == l else 0)) for i, j, l in ids)
            eq(2 * ce, wedge, "weighted contraction cancellation")
            grad = [4 * sum(t ** 3 * h[i][j][j] for j, t in enumerate(e)) for i in range(n)]
            check(sum(t * t for t in grad) <= 16 * gamma * h2, "angular derivative budget")
            cross = sum(grad[i] * ct[i, j, j] * e[j] for i in range(n) for j in range(n))
            delta = q(1, 4194304 * n)
            lam = q(1, 256)
            combined = g - 2 * delta * energy + lam * (q(gamma * c2, 2) + cross - 2 * delta * gamma * ce)
            check(combined >= q(g, 4) + q(lam * gamma * c2, 8), "full tested quadratic form")


def source_gate(code):
    raw = code.encode("ascii")
    check(b"\r" not in raw and raw.endswith(b"\n"), "ASCII LF")
    check(max(map(len, raw.splitlines())) <= 115, "width")
    tree = ast.parse(code)
    forbidden = ("Div", "Assert")
    check(not any(type(node).__name__ in forbidden for node in ast.walk(tree)), "syntax restrictions")
    check(not any(isinstance(node, ast.Constant) and type(node.value).__name__ == "fl" + "oat"
                  for node in ast.walk(tree)), "exact literals")


def mutate(code):
    # The marker test below only matches comments at line ends, not this source string.
    victims = [(i, l.rindex("  # M")) for i, l in enumerate(code.splitlines())
               if len(l) >= 7 and l[-7:-2] == "  # M" and l[-2:].isdigit()]
    if len(victims) != 32:
        raise ValueError("bad physical mutation roster")
    with TemporaryDirectory() as wd:
        for k, (idx, cut) in enumerate(victims):
            lines = code.splitlines()
            orig = lines[idx][:cut]
            lhs, val = orig.split(" = ", 1)
            lines[idx] = lhs + " = (" + val + ") + 1"
            path = Path(wd).joinpath("changed_" + str(k + 1) + ".py")
            path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            proc = subprocess.run([sys.executable, "-B", "-S", str(path)], capture_output=True)
            if proc.returncode == 0 or b"ValueError: CERTIFICATE:" not in proc.stderr:
                raise ValueError("survivor or invalid failure: " + str(k + 1))
            print("M%02d killed: %s" % (k + 1, proc.stderr.split(b"CERTIFICATE:")[-1].strip().decode()))
    print("physical formula mutants: 32 killed, 0 survivors")


def main():
    code = Path(__file__).read_bytes().decode("ascii")
    source_gate(code)
    algebra()
    tensor_arrays()
    print("PASS: %d exact checks; polynomial dimension parameter n=3+s." % len(checks))
    print("Cotton multiplier: K=1024n, lambda=1/256, delta<=1/(4194304n).")
    print("Raw jet obstruction; Weyl projection; cylinder; periodic warped threshold 1/2.")
    if sys.argv[1:] == ["--mutate"]:
        mutate(code)
    elif sys.argv[1:]:
        raise ValueError("unknown option")


if __name__ == "__main__":
    main()
