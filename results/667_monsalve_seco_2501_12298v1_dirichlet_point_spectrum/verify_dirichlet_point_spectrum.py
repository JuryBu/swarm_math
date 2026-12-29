"""Exact finite certificates for a weighted-shift spectral calculation."""
import ast
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Fail(label)


def rat(a, b):
    return F(a, b)


def weight(x, n):
    v = F(1)
    for j in range(1, n + 1):
        v *= rat(j + x, j)
    return v


def tsq(x, n):
    return 1 + rat(x, n + 1)


def cell(x, r, n, m):
    if m == n:
        return r * r + tsq(x, n)
    if m == n + 1:
        return -r * tsq(x, n)
    if m == n - 1:
        return -r
    return F(0)


def product(x, r, u):
    w = [F(0)] + list(u) + [F(0)]
    return [r * w[k + 1] - w[k] for k in range(len(u) + 1)]


def inner(x, u, v):
    return sum(weight(x, n) * a * b for n, (a, b) in enumerate(zip(u, v)))


def step(x, r, b, n, h, prev):
    mid = ((n + 1) * b + rat(x, r)) * h
    return rat(mid - (n + 1) * prev, n + 1 + x)


def ode(x, r, b, h, k):
    get = lambda j: h[j] if 0 <= j < len(h) else F(0)
    deriv = k * get(k) - b * (k - 1) * get(k - 1) + (k - 2) * get(k - 2)
    mult = x * get(k) - (b + rat(x, r)) * get(k - 1) + 2 * get(k - 2)
    return deriv + mult - (x * h[0] if k == 0 else 0)


def determinant(mat):
    if not mat:
        return F(1)
    out = F(0)
    for j, v in enumerate(mat[0]):
        if v:
            out += (-1) ** j * v * determinant([row[:j] + row[j + 1:] for row in mat[1:]])
    return out


def continuant(x, r, lam, size):
    prev, cur = F(0), F(1)
    for n in range(size):
        d = r * r + tsq(x, n) - lam
        link = r * r * tsq(x, n - 1) if n else 0
        prev, cur = cur, d * cur - link * prev
    return cur


def tent(n, k):
    return max(0, n - abs(k - 2 * n))


def volume(n):
    return rat(2 * n ** 3 + n, 3)


def kinetic(n):
    return 2 * n


def margin(x, r, n, lower):
    grad = rat(kinetic(n), volume(n))
    if not lower:
        return rat(x, 3 * n + 1) - r * grad
    pot = rat(x * (r - 1), (3 * n + 1) * (r + 1))
    return pot - r * r * grad


def edge(x, r, s, n):
    u = rat(1, n + 1)
    return x * (1 + rat(s, r)) * u - rat(x * x * u * u, 4 * r * r)


def invariant(t, k, y, p):
    return t * t * y * y - k * y * p + p * p


def transfer(t, k, y, p):
    return rat(k * y - p, t), t * y


def residues(x, r, c):
    mu = 1 + rat(x * (r - c), r * (c * c - 1))
    return mu, 2 - x - mu


def verify():
    for x in (F(1, 8), F(1), F(3, 2), F(12)):
        for r in (F(1, 16), F(1, 4), F(1), F(9, 8), F(10)):
            for n in range(6):
                ck(weight(x, n + 1) == tsq(x, n) * weight(x, n), "weight ratio")
                for m in range(6):
                    u = [int(j == m) for j in range(6)]
                    v = [int(j == n) for j in range(6)]
                    g = inner(x, product(x, r, u), product(x, r, v))
                    ck(g == cell(x, r, n, m) * weight(x, n), "Gram entry")
            for lam in (F(3, 7), F(2), (1 + r) ** 2, (1 - r) ** 2):
                b = rat(r * r + 1 - lam, r)
                h = [F(1)]
                for n in range(12):
                    prev = h[n - 1] if n else F(0)
                    h.append(step(x, r, b, n, h[n], prev))
                    row = cell(x, r, n, n + 1) * h[-1] + cell(x, r, n, n) * h[n] - r * prev
                    ck(row == lam * h[n], "eigen recurrence")
                for n in range(len(h)):
                    ck(ode(x, r, b, h, n) == 0, "ODE coefficient")
                for sz in range(1, 6):
                    mat = [[cell(x, r, i, j) - lam * (i == j) for j in range(sz)] for i in range(sz)]
                    ck(continuant(x, r, lam, sz) == determinant(mat), "minor")
            for c in (F(-3), F(5, 2), F(-7, 5)):
                b = c + rat(1, c)
                mu, nu = residues(x, r, c)
                for z in (F(1, 16), F(-2, 9), F(1, 5)):
                    pol = 1 - b * z + z * z
                    value = rat(x, z) + rat(mu, z - c) + rat(nu, z - rat(1, c))
                    ck(value * z * pol == x - (b + rat(x, r)) * z + 2 * z * z, "residues")
            for s in (-1, 1):
                last = None
                for n in (13, 77, 1001, 100003):
                    k = 2 * s - rat(x, r * (n + 1))
                    exact = tsq(x, n) - rat(k * k, 4)
                    ck(edge(x, r, s, n) == exact, "edge discriminant")
                    if last is not None and n > 10000 and 1 + rat(s, r) > 0:
                        ck(0 < exact < last, "edge sign")
                    last = exact
            for lower in ([False, True] if r > 1 else [False]):
                n = 2
                while (lower and tsq(x, n) > r * r) or margin(x, r, n, lower) <= 0:
                    n *= 2
                    ck(n < 2 ** 28, "tent scale")
                for m in (n, 4 * n, 16 * n):
                    t = rat(6, 2 * m * m + 1)
                    p = rat(x, 3 * m + 1)
                    bound = p - r * t if not lower else p * rat(r - 1, r + 1) - r * r * t
                    ck(margin(x, r, m, lower) == bound and bound > 0, "tent margins")
            for n in (2, 7, 29):
                v = [tent(n, k) for k in range(3 * n + 2)]
                ck(sum(a * a for a in v) == volume(n), "squared length")
                ck(sum((b - a) ** 2 for a, b in zip(v, v[1:])) == kinetic(n), "gradient")
    for t in (F(5, 4), F(7, 6), F(2)):
        for k in (F(-13, 9), F(2), F(-2), F(4, 5)):
            for y, p in ((F(1), F(3)), (F(3), F(-1)), (F(-2), F(0))):
                z, q = transfer(t, k, y, p)
                ck(invariant(t, k, y, p) == invariant(t, k, z, q), "energy transport")
                disc = t * t - rat(k * k, 4)
                ck(invariant(t, k, y, p) == (p - rat(k * y, 2)) ** 2 + disc * y * y, "energy square")
                ck(z * t == k * y - p and q == t * y, "transfer signs")
    # Compare two normalized threshold energies using a rational square root of the old discriminant.
    for scale in (F(1, 4), F(1, 9)):
        for shear in (F(1, 125), F(-1, 500)):
            k = F(7, 4)
            for y in (-3, -1, 0, 2):
                for p in (F(-2, 3), F(1, 5), F(3)):
                    base = y * y + rat((p - k * y * F(1, 2)) ** 2, scale * scale)
                    lhs = y * y + rat((p - (k + shear) * y * F(1, 2)) ** 2, scale * scale * F(7, 8))
                    loss = rat(abs(shear), 2 * scale)
                    ck(lhs >= (1 - loss) ** 2 * base, "threshold comparison")
    # Interior/exterior finite-section counts from exact leading minors, never used to certify embedded atoms.
    def negative_count(x, r, lam, size):
        chain = [continuant(x, r, lam, j) for j in range(size + 1)]
        ck(all(chain), "nonzero pivots")
        return sum(a * b < 0 for a, b in zip(chain, chain[1:]))

    ck(negative_count(F(1), F(1, 4), F(25, 16), 5) < 5, "confirmed upper exterior")
    ck(negative_count(F(1), F(1, 4), F(9, 16), 5) == 0, "no lower Ritz value")
    x, r = F(1), F(1, 4)
    ck(inner(x, product(x, r, [1]), product(x, r, [1])) == F(33, 16), "Rayleigh witness")
    ck((1 + r) ** 2 == F(25, 16) < F(33, 16), "strict gap")


CHANGES = (
    ("rat(j + x, j)", "rat(j + x + 1, j)"),
    ("1 + rat(x, n + 1)", "1 + rat(x, n + 2)"),
    ("r * r + tsq(x, n)", "r * r - tsq(x, n)"),
    ("return -r * tsq", "return r * tsq"),
    ("        return -r", "        return r"),
    (" - w[k] for k", " + w[k] for k"),
    ("(n + 1) * b + rat(x, r)", "(n + 1) * b - rat(x, r)"),
    ("mid - (n + 1) * prev", "mid + (n + 1) * prev"),
    ("prev, n + 1 + x)", "prev, n + 2 + x)"),
    ("- b * (k - 1)", "+ b * (k - 1)"),
    ("+ (k - 2) * get(k - 2)", "- (k - 2) * get(k - 2)"),
    (" + 2 * get(k - 2)", " - 2 * get(k - 2)"),
    ("(x * h[0] if k == 0 else 0)", "(0 if k == 0 else 0)"),
    ("d = r * r + tsq", "d = r * r - tsq"),
    ("r * r * tsq(x, n - 1) if n", "r * r * tsq(x, n) if n"),
    ("d * cur - link * prev", "d * cur + link * prev"),
    ("n - abs(k - 2 * n)", "n - abs(k - 2 * n) + 1"),
    ("2 * n ** 3 + n", "2 * n ** 3 - n"),
    ("return 2 * n", "return 2 * n + 1"),
    ("3 * n + 1) - r * grad", "3 * n + 2) - r * grad"),
    ("x * (r - 1), (3 * n", "x * (r + 1), (3 * n"),
    ("pot - r * r * grad", "pot - r * grad"),
    ("x * (1 + rat(s, r))", "x * (1 - rat(s, r))"),
    ("4 * r * r)", "8 * r * r)"),
    ("- k * y * p + p * p", "+ k * y * p + p * p"),
    ("rat(k * y - p, t), t * y", "rat(k * y + p, t), t * y"),
    ("x * (r - c), r *", "x * (r + c), r *"),
    ("return mu, 2 - x - mu", "return mu, 2 + x - mu"),
    ("sum(a * b < 0", "sum(a * b > 0"),
)


def mutate(path):
    src = path.read_bytes().decode("ascii")
    lines = src.splitlines(True)
    cutoff = lines.index("CHANGES = (\n")
    with tempfile.TemporaryDirectory() as tmp:
        for old, new in CHANGES:
            hits = [i for i, line in enumerate(lines[:cutoff]) if old in line]
            if old in ("        return -r", "r * r + tsq(x, n)", "4 * r * r)"):
                pref = {"        return -r": "return -r", "r * r + tsq(x, n)": "return r * r",
                        "4 * r * r)": "return x *"}
                hits = [i for i in hits if lines[i].strip().startswith(pref[old])]
                if old == "        return -r":
                    hits = [i for i in hits if lines[i].strip() == "return -r"]
            ck(len(hits) == 1, "mutation target: " + old)
            copy = list(lines)
            i = hits[0]
            copy[i] = copy[i].replace(old, new, 1)
            child = Path(tmp, "case.py")
            child.write_bytes("".join(copy).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run([sys.executable] + flags + [str(child)], capture_output=True)
            ck(run.returncode == 4 and run.stdout.startswith(b"REJECT ") and not run.stderr, "survivor: " + old)
            ck(b"REJECT source" not in run.stdout and b"REJECT literal" not in run.stdout, "nonmath kill")
    print("Physical mathematical mutations rejected:", len(CHANGES))


def main():
    path = Path(__file__)
    raw = path.read_bytes()
    ck(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source encoding")
    ck(max(map(len, raw.splitlines())) <= 115, "source width")
    tree = ast.parse(raw)
    ck(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "source operations")
    ck(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)), "literal")
    verify()
    print("PASS: weighted Gram/Jacobi, recurrence, ODE residues, minors, tents and threshold transfer.")
    if sys.argv[1:] == ["--mutate"]:
        mutate(path)
    else:
        ck(not sys.argv[1:], "arguments")


if __name__ == "__main__":
    try:
        main()
    except Fail as exc:
        print("REJECT", exc)
        sys.exit(4)
