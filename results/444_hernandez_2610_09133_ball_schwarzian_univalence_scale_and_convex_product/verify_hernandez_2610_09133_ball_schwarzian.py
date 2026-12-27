import ast
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class Failure(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Failure(name)


def inv(x):
    return F(1, x)


def trace(m):
    return sum(m[i][i] for i in range(len(m)))


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def jet(n, seed):
    N = n + 1
    rows = range(n)

    def h(k, i, j):
        u, v = sorted((i, j))
        return (7 * k + 11 * u + 3 * v + u * k + seed) % 9 - 4

    def tri(k, i, j, l):
        u, v, w = sorted((i, j, l))
        return (5 * k + 2 * u - 4 * v + w + seed * k) % 17 - 8

    def dg(l, k, i, j):
        return tri(k, i, j, l) - sum(h(k, l, m) * h(m, i, j) for m in rows)  # M01

    p = [sum(h(k, i, k) for k in rows) for i in rows]
    dp = [[sum(dg(l, k, i, k) for k in rows) for i in rows] for l in rows]

    def s(k, i, j):
        return h(k, i, j) - F((k == i) * p[j] + (k == j) * p[i], N)  # M02

    def ds(l, k, i, j):
        return dg(l, k, i, j) - F((k == i) * dp[l][j] + (k == j) * dp[l][i], N)  # M03

    for i in rows:
        check(sum(s(k, i, k) for k in rows) == 0, "trace-free")
        L = [[s(k, i, j) for j in rows] for k in rows]
        div = sum(ds(k, k, i, i) for k in rows)
        contraction = F(trace(mul(L, L)) - div, n - 1)  # M04
        root = -F(dp[i][i], N) + F(p[i] ** 2, N * N)  # M05
        root += F(sum(s(k, i, i) * p[k] for k in rows), N)  # M06
        check(root == contraction, "root-versus-curvature")
        # Independent second derivative of log det along e_i from A' and A''.
        mat = [[h(k, i, j) for j in rows] for k in rows]
        dlog = sum(tri(k, k, i, i) for k in rows) - trace(mul(mat, mat))
        check(dlog == dp[i][i], "logdet-jet")


def budget(n):
    e = F(1, 10)
    c = 2 * e * e + 8 * e  # M07
    y = F(7, 5)
    check(y * y - e * y == 1 + c, "order-root")  # M08
    check(1 - c - e * y == F(1, 25), "hessian-gap")  # M09
    check(F(n, n - 1) * (e * e + 4 * e) <= c, "trace-constant")  # M10
    radius = F(1, 2)
    cauchy2 = inv(radius ** 2 * (1 - radius ** 2) ** 3)  # M11
    check(cauchy2 == F(256, 27) and cauchy2 < 16, "cauchy")


def metric(s, r):
    T2 = (1 - r * r) * inv(s * s - r * r)  # M12
    R = s * T2  # M13
    outer_rad2 = inv((1 - r * r) ** 2)
    inner_rad2 = s * s * inv((s * s - r * r) ** 2)  # M14
    check(R * R * outer_rad2 == inner_rad2, "radial")
    check(T2 * inv(1 - r * r) == inv(s * s - r * r), "transverse")
    check(R * inv(T2) == s and R * R >= T2, "subball-weight")


def gram(z, w):
    tau = 1 - z * z - w * w
    m = [[tau + z * z, z * w], [z * w, tau + w * w]]
    gi = [[1 - z * z, -z * w], [-z * w, 1 - w * w]]  # M15
    check(mul(m, gi) == [[tau, 0], [0, tau]], "gram-inverse")
    dual = tau * (1 - z * z)  # M16
    output2 = w * w * (1 - z * z) * inv(tau ** 2)  # M17
    check(dual == tau * gi[0][0], "covector")
    check(output2 == w * w * m[1][1] * inv(tau * tau), "fiber")
    check(dual * dual * output2 == w * w * (1 - z * z) ** 3, "strip-pointwise")


def frozen(z, k):
    # k stands formally for i*t. Both sides are polynomial identities in k.
    d = 1 - z * z
    p = 2 * (z + k) * inv(d)  # M18
    q = z * inv(d)  # M19
    dq = (1 + z * z) * inv(d * d)
    dp = 2 * (1 + z * z + 2 * k * z) * inv(d * d)
    Q = p - 2 * q  # M20
    D = dq + q * q - p * q  # M21
    check(Q * d == 2 * k, "fiber-contrast")
    check(D * d * d == 1 - 2 * k * z, "frozen-fiber")
    check((dp - p * p * F(1, 2)) * d * d == 2 * (1 - k * k), "hille")
    for n in (2, 3, 5):
        u, v, w = F(3, 7), F(-2, 9), F(1, 6)
        jac = p + (n - 1) * q  # M22
        first = p * u * u - F(2, n + 1) * jac * u * u
        tail = D * w * u * u + 2 * q * u * v - F(2, n + 1) * jac * u * v
        check(first == F(n - 1, n + 1) * Q * u * u, "first-axis")
        check(tail == D * w * u * u - F(2, n + 1) * Q * u * v, "mixed-axis")


def bundle(r, x):
    # x is Re(z), with |z|=r. Three independent forms of the convexity slack.
    b, c = F(3, 5), F(8, 5)
    den = 1 - 2 * b * x + b * b * r * r  # M23
    nr = c * (x - b * r * r)  # M24
    mod2 = c * c * r * r
    slack = den - (1 - r * r) * mod2 + r * r * nr  # M25
    expanded = 1 + (b * b - c * c) * r ** 2 + (c * c - b * c) * r ** 4  # M26
    expanded += (c * r * r - 2 * b) * x  # M27
    check(den > 0 and expanded == slack and slack >= 0, "convex-disk")
    # |zp-A| <= 1+A, cleared, using (1-r^2) times the difference of squares.
    A = F(r * r, 2 * (1 - r * r))
    slack2 = (1 - r * r) * ((1 + 2 * A) * den - mod2 + 2 * A * nr)
    check(slack2 == slack, "phase-elimination")
    if x == r or x == -r:
        z = x
        lhs = (1 - b * z + c * z) * (1 - b * z - c * z * (1 - r * r))  # M28
        check(lhs == slack, "signed-endpoint")


def witness(n):
    r, b, c = F(1, 3), F(3, 5), F(8, 5)
    w = (1 - r ** 2) * c * inv(1 - b * r)  # M29
    check(w == F(16, 9), "radial-witness")
    factor = 1 - F(2, n + 1)  # M30
    check(factor * w == F(16 * (n - 1), 9 * (n + 1)), "lower-bound")
    check((w * factor > 1) == (n >= 4), "threshold")
    maxarg2 = F(11, 24)
    check(11 - 24 * maxarg2 == 0, "cubic-stationary")
    mx2 = maxarg2 * (11 - 8 * maxarg2) ** 2 * F(1, 25)  # M31
    check(mx2 == F(1331, 1350) and mx2 < 1, "cubic-maximum")
    upper = 2 + F(4 * n, n + 1)  # M32
    check(upper == 6 - F(4, n + 1) and w * factor < upper, "midpoint-upper")


def suite():
    for n in (2, 3, 4, 6):
        for seed in (1, 2, 7):
            jet(n, seed)
    for n in range(2, 65):
        budget(n)
        witness(n)
    for s in (F(1, 3), F(4, 5), F(9, 10)):
        for a in (F(0), F(1, 3), F(4, 5)):
            metric(s, a * s)
    for i in range(-6, 7):
        for j in range(-6, 7):
            gram(F(i, 10), F(j, 10))
        for k in (-2, -1, 0, 1, 3):
            frozen(F(i, 7), F(k, 5))
    for i in range(20):
        r = F(i, 20)
        for j in range(-10, 11):
            bundle(r, r * F(j, 10))


EDITS = (
    ("- sum", "+ sum"), (" - F", " + F"), (" - F", " + F"), (" - div", " + div"),
    ("+ F", "- F"), ("+=", "-="), ("8 * e", "7 * e"), (" - e", " + e"),
    (" - e", " + e"), ("4 * e", "5 * e"), ("** 3", "** 2"), ("1 - r", "1 + r"),
    ("s * T2", "s + T2"), ("s * s * inv", "s * inv"), ("-z * w", "z * w"),
    ("1 - z", "1 + z"), ("1 - z", "1 + z"), ("z + k", "z - k"), ("z * inv", "2 * z * inv"),
    ("2 * q", "3 * q"), ("- p * q", "+ p * q"), ("n - 1", "n + 1"),
    ("- 2 * b", "+ 2 * b"), ("x - b", "x + b"), ("+ r * r", "- r * r"),
    ("c * c - b * c", "c * c + b * c"), ("- 2 * b", "+ 2 * b"), ("+ c * z", "- c * z"),
    ("1 - r ** 2", "1 + r ** 2"), ("F(2,", "F(3,"), ("11 - 8", "11 + 8"), ("4 * n", "3 * n"),
)


def source_check(raw):
    check(raw.endswith(b"\n") and b"\r" not in raw and raw.isascii(), "ascii-lf")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "source-layout")
    tree = ast.parse(raw)
    check(not any(isinstance(t, (ast.Div, ast.Assert)) for t in ast.walk(tree)), "forbidden-node")
    check(not any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)),
          "floating-literal")


def mutate(raw):
    records = raw.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory(prefix="hernandez-mut-") as home:
        for i, (before, after) in enumerate(EDITS, 1):
            marker = "# M%02d" % i
            indices = [j for j, s in enumerate(records) if s.rstrip().endswith(marker)]
            check(len(indices) == 1, "missing-marker")
            j = indices[0]
            lines = records[:]
            check(before in lines[j], "missing-edit")
            lines[j] = lines[j].replace(before, after, 1)
            target = Path(home, "mutant_%02d.py" % i)
            target.write_bytes("".join(lines).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            got = subprocess.run([sys.executable] + flags + [str(target), "--child"], capture_output=True)
            check(got.returncode == 1 and got.stderr.startswith(b"FAIL ") and not got.stdout,
                  "survivor-or-uncontrolled-failure-%02d" % i)
    print("physical_mutants=%d survivors=0" % len(EDITS))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    argv = sys.argv[1:]
    check(argv in ([], ["--mutate"], ["--child"]), "arguments")
    raw = Path(__file__).read_bytes()
    source_check(raw)
    suite()
    if argv == ["--child"]:
        return
    print("jets=12 dimensions=63 metrics=9 gram=169 frozen=65 convex=420")
    print("closed_radius=[1/10,1]/sqrt(n+1) strip_strict=n>=4 exact_constants=open")
    if argv == ["--mutate"]:
        mutate(raw)


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("FAIL " + str(exc), file=sys.stderr)
        sys.exit(1)
