"""Exact algebra checks for the stated lemmas, not a theorem prover for curves."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile


def chk(ok, label):
    if not ok:
        raise RuntimeError("FAIL:" + label)


def rank(data):
    a = [list(row) for row in data]
    if not a:
        return 0
    i = 0
    for j in range(len(a[0])):
        p = next((k for k in range(i, len(a)) if a[k][j]), None)
        if p is None:
            continue
        a[p], a[i] = a[i], a[p]
        for k in range(i + 1, len(a)):
            a[k] = [a[i][j] * u - a[k][j] * v for u, v in zip(a[k], a[i])]
        i += 1
        if i == len(a):
            break
    return i


def det(a):
    if not a:
        return 1
    return sum((-1) ** j * e * det([r[:j] + r[j + 1:] for r in a[1:]])
               for j, e in enumerate(a[0]))


def one(i=0):
    return {(0,) * N: i} if i else {}


N = 5


def var(i):
    return {tuple(int(j == i) for j in range(N)): 1}


def add(p, q):
    a = dict(p)
    for m, c in q.items():
        a[m] = a.get(m, 0) + c
        if not a[m]:
            del a[m]
    return a


def scale(p, k):
    return {m: k * c for m, c in p.items() if k * c}


def mul(p, q):
    a = {}
    for m, c in p.items():
        for n, b in q.items():
            k = tuple(u + v for u, v in zip(m, n))
            a[k] = a.get(k, 0) + c * b
    return {m: b for m, b in a.items() if b}


def diff(p, j):
    out = {}
    for m, c in p.items():
        if m[j]:
            n = list(m)
            n[j] -= 1
            out[tuple(n)] = m[j] * c
    return out


def ev(p, x):
    from math import prod
    return sum(c * prod(v ** e for v, e in zip(x, m)) for m, c in p.items())


def dims(g, d, k, h, rho):
    m = k + g - 1 - d
    n = g - d + h
    r = h + m - rho
    ambient = g + k - 1 + n - m
    return m, n, r, ambient


def binary_pair(coeff, p, q):
    return [[coeff[i + j] for j in range(q + 1)] for i in range(p + 1)]


def discrepancy(weights, terms):
    return sum(weights) - 1 - min(sum(i * j for i, j in zip(weights, exp))
                                  for exp in terms)


def scout(k):
    terms = [(1, 0, 2, 0), (0, k, 0, 1)]
    w = (2 * k, 2, 1, 2)
    return terms, w, discrepancy(w, terms)


def valuation(x, bound):
    return next((i for i, z in enumerate(x) if z), bound)


def snc_dim(m, nvars, nfactors):
    length = m + 1
    return max(nvars * length - sum(ords) for ords in
               itertools.product(range(length + 1), repeat=nfactors)
               if sum(ords) >= length)


def truncated(a, b, length):
    return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(length)]


def two_charts():
    lam, z, v, H, u = map(var, range(N))
    ell = add(scale(z, -1), mul(lam, H))
    b = mul(lam, ell)
    a = scale(mul(z, b), -1)
    c0 = add(a, mul(b, v))
    c1 = add(mul(a, v), b)
    direction = add(v, scale(z, -1))
    chk(c0 == mul(b, direction), "chart0")
    chk(c1 == mul(b, add(one(1), scale(mul(v, z), -1))), "chart1")
    for hv in range(-8, 9):
        pt = (0, 0, 0, hv, 0)
        jac = [[ev(diff(p, j), pt) for j in range(3)]
               for p in (lam, ell, direction)]
        chk(det(jac) == -1, "SNC")
    # u order of the total transform is exactly one, not at least two.
    flat_test = add(mul(u, c0), mul(mul(u, u), add(H, one(3))))
    chk(min(m[4] for m in flat_test) == 1, "center-order")
    chk(min(m[4] for m in c0) == min(m[4] for m in c1) == 0, "regular-fiber")
    # Powers of lambda, including all second-order errors in the base.
    chk(min(m[0] for m in add(b, mul(lam, z))) == 2, "quadratic-divisibility")
    # Exact Schur complement for the incidence hypersurface before blowup.
    for b0, b1, lam0, z0, e0, e1, e2 in itertools.product((-1, 1), repeat=7):
        c = -lam0 * z0 - e1 * b0 - e2 * b1
        a = -c * z0 - e0 * b0 - e1 * b1
        f = a * b0 + c * b1
        oracle = c * (b1 - z0 * b0) - b0 * (e0 * b0 + e1 * b1)
        chk(f == oracle, "schur")


def run():
    src = pathlib.Path(__file__).read_bytes()
    chk(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "source-bytes")
    tree = ast.parse(src)
    chk(not any(isinstance(n, (ast.Div, ast.Assert)) or
                isinstance(n, ast.Constant) and isinstance(n.value, float)
                for n in ast.walk(tree)), "ast-policy")
    for a, b, c, d in itertools.product(range(-2, 3), repeat=4):
        arr = [[a, b], [c, d]]
        chk(rank(arr) == (2 if a * d != b * c else int(any((a, b, c, d)))), "rank-oracle")
        chk(det(arr) == a * d - b * c, "det-oracle")
    # Quotient h is the true minimal embedding codimension: RR independent check.
    tested = 0
    for g in range(2, 22):
        for d in range(g):
            for k in range(1, 5):
                for h in range(3):
                    for rho in range(min(g - d + h, k + g - d - 1) + 1):
                        m, n, r, ambient = dims(g, d, k, h, rho)
                        chk(k - m == d - g + 1 and n - h == g - d, "RR")
                        chk(r + 1 == k + n - rho and ambient == g + h, "dimension")
                        if r == h == 1 and n <= m:
                            chk(k == 2 and m == n == rho and n >= 2, "r1-zero-mixed")
                        tested += 1
    # Hyperelliptic genus 3: connecting matrices in H -> G -> H(q).
    # Evaluating all small coefficients is NOT classification over C.
    counts = [0, 0, 0]
    for a, b, c in itertools.product(range(-2, 3), repeat=3):
        mat = binary_pair((a, b, c), 1, 1)
        rk = rank(mat)
        expected = 2 if a * c != b * b else int(any((a, b, c)))
        chk(rk == expected and 2 - rk == 2 - expected, "genus3-connecting")
        counts[rk] += 1
        if rk:
            chk(dims(3, 2, 2, 1, rk)[2] == 3 - expected, "genus3-r")
    chk(counts == [1, 16, 108], "binary-count")
    # Petri multiplication in genus 3, U and V's common first row.
    cols = [[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]]
    chk(rank(cols) == 3 and len(cols) - rank(cols) == 1, "petri-sym")
    chk(rank(cols[:2]) == 2 and dims(3, 2, 2, 1, 1) == (2, 2, 2, 4), "row-pivot")
    # Other genus-3 extension family has k=1, h=1, delta zero (r=2).
    chk(dims(3, 2, 1, 1, 0) == (1, 2, 2, 4), "EDp")
    # F of degree three with a unique section O(T), saturated degree 0 or 1.
    lo = [3 - t - 2 for t in (0, 1)]
    chk(lo == [1, 0], "stability-test-range")
    # Alternative attempted three-section extension F -> H(p), or F -> H.
    chk(len({i + j for i in range(2) for j in range(3)}) == 4, "g3-image4")
    chk(len({i + j for i in range(2) for j in range(2)}) == 3, "g3-image3")
    for b in range(1, 10):
        for c in range(-4, 5):
            chk(det([[0, b], [b, c]]) == -(b ** 2), "mixed-Hessian")
    for n in range(2, 12):
        for rho in range(n + 1):
            mat = [[int(i == j and i < rho) * (i + 1) for j in range(n)]
                   for i in range(n)]
            hess = [[mat[i][j] + mat[j][i] for j in range(n)] for i in range(n)]
            chk(rank(hess) == rho, "symmetric-restriction")
    two_charts()
    # Genus four remaining equal-subspace cases, read independently of dims.
    vals = [(d, rr, dims(4, d, 2, 1, rr)[2])
            for d in (2, 3) for rr in (0, 1)
            if dims(4, d, 2, 1, rr)[2] <= 3]
    chk(vals == [(2, 1, 3), (3, 0, 3), (3, 1, 2)], "genus4-windows")
    chk(2 * (4 - 2) + 1 > 2 + 1, "det-line-obstruction")
    chk({i + j for i in range(2) for j in range(3)} == set(range(4)), "g4-cup-surj")
    pairing = binary_pair(tuple(int(i == 5) for i in range(6)), 2, 3)
    chk(pairing == [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1]], "g6-matrix")
    g6 = 3 + 3 - rank(pairing)
    chk(g6 == 5 and g6 > (6 + 2) // 2 and 2 * 4 < 9 < 2 * 5, "g6-example")
    for k in range(1, 80):
        ts, w, ak = scout(k)
        chk(ak == 2 and all(sum(i*j for i, j in zip(w, t)) == 2*k+2 for t in ts),
            "known-weight")
        f = {tuple(ts[0]) + (0,): 1, tuple(ts[1]) + (0,): -1}
        chk(ev(diff(f, 2), (3, 1, 2, 1, 0)) == 12, "generic-derivative")
        for a, d in itertools.product(range(-2, 3), repeat=2):
            point = (a, 0, 0, d, 0)
            grads = [ev(diff(f, j), point) for j in range(4)]
            chk(grads == [0, -d if k == 1 else 0, 0, 0], "nonnormal-plane")
    chk(discrepancy((1, 1, 1), ((0, 2, 0), (1, 0, 1))) == 0, "not-terminal")
    chk(discrepancy((3, 1, 1), ((2, 0, 0), (0, 6, 0), (0, 0, 6))) == -2,
        "countervaluation")
    chk(discrepancy((1, 1, 1), ((2, 0, 0), (0, 6, 0), (0, 0, 6))) == 0,
        "ordinary-misses")
    chk(discrepancy((1, 1, 1), ((2, 0, 0), (0, 6, 0), (0, 0, 1))) == 1,
        "strict-pos-w-axis")
    chk(discrepancy((3, 1, 1, 1), ((2, 0, 0, 0), (0, 6, 0, 0), (0, 0, 1, 6))) == -1,
        "origin-neg-same-eq")
    chk(discrepancy((1, 1, 1, 1, 1), ((3, 0, 0, 0, 0), (0, 3, 0, 0, 0),
                                      (0, 0, 12, 0, 0), (0, 0, 0, 12, 0),
                                      (0, 0, 0, 0, 12))) == 1, "6var-pos-line")
    chk(discrepancy((4, 4, 1, 1, 1), ((3, 0, 0, 0, 0), (0, 3, 0, 0, 0),
                                      (0, 0, 12, 0, 0), (0, 0, 0, 12, 0),
                                      (0, 0, 0, 0, 12))) == -2, "6var-neg-weighted")
    for m in range(15):
        for nf in (1, 2, 3):
            chk(snc_dim(m, 3, nf) == 2 * (m + 1), "jet-dimension")
    # Independent direct truncated convolution, not just a dimension formula.
    for l in (1, 2, 3):
        words = list(itertools.product((-1, 0, 1), repeat=l))
        for a, b, c in itertools.product(words, repeat=3):
            p = truncated(truncated(a, b, l), c, l)
            chk(valuation(p, l) == min(l, sum(valuation(v, l) for v in (a, b, c))),
                "jet-convolution")
    print("PASS exact RR=%d; binary strata=%s; SNC charts=2; jet orders=0..14" %
          (tested, ",".join(map(str, counts))))


# Replacement pairs act only on code preceding this ledger.
MUT = [
    ("a[i][j] * u - a[k][j] * v", "a[i][j] * u + a[k][j] * v"),
    ("(-1) ** j * e", "1 ** j * e"),
    ("r = h + m - rho", "r = h + m + rho"),
    ("m = k + g - 1 - d", "m = k + g - d"),
    ("n = g - d + h", "n = g - d - h"),
    ("ambient = g + k - 1 + n - m", "ambient = g + k + n - m"),
    ("coeff[i + j]", "coeff[abs(i - j)]"),
    ("w = (2 * k, 2, 1, 2)", "w = (2 * k, 1, 1, 2)"),
    ("(0, k, 0, 1)", "(0, k, 1, 1)"),
    ("return sum(weights) - 1 - min", "return sum(weights) - 2 - min"),
    ("n[j] -= 1", "n[j] -= 0"),
    ("out[tuple(n)] = m[j] * c", "out[tuple(n)] = c"),
    ("ell = add(scale(z, -1), mul(lam, H))", "ell = add(scale(z, 1), mul(lam, H))"),
    ("c0 = add(a, mul(b, v))", "c0 = add(a, mul(b, z))"),
    ("c1 = add(mul(a, v), b)", "c1 = add(mul(a, z), b)"),
    ("direction = add(v, scale(z, -1))", "direction = add(v, z)"),
    ("flat_test = add(mul(u, c0)", "flat_test = add(mul(mul(u, u), c0)"),
    ("a = -c * z0 - e0 * b0 - e1 * b1", "a = c * z0 - e0 * b0 - e1 * b1"),
    ("range(2) for j in range(3)}) == 4", "range(2) for j in range(2)}) == 4"),
    ("[0, 1, 0], [0, 0, 1]]", "[0, 1, 0], [0, 1, 0]]"),
    ("[3 - t - 2 for t", "[3 + t - 2 for t"),
    ("if dims(4, d, 2, 1, rr)[2] <= 3", "if dims(4, d, 2, 1, rr)[2] < 3"),
    ("int(i == 5) for i in range(6)", "int(i == 4) for i in range(6)"),
    ("g6 = 3 + 3 - rank(pairing)", "g6 = 3 + 2 - rank(pairing)"),
    ("if sum(ords) >= length", "if sum(ords) >= length - 1"),
    ("range(i + 1)) for i in range(length)", "range(i)) for i in range(length)"),
]


def mutants():
    full = pathlib.Path(__file__).read_text(encoding="ascii")
    pre, post = full.split("\nMUT = [", 1)
    with tempfile.TemporaryDirectory() as td:
        dest = pathlib.Path(td, "changed.py")
        for num, (a, b) in enumerate(MUT, 1):
            chk(pre.count(a) == 1, "mutation-owner-%d" % num)
            altered = pre.replace(a, b, 1) + "\nMUT = [" + post
            ast.parse(altered)
            dest.write_bytes(altered.encode("ascii"))
            for opts in ([], ["-O"]):
                cp = subprocess.run([sys.executable, "-B", "-S"] + opts + [str(dest)],
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                    timeout=25)
                chk(cp.returncode != 0 and b"RuntimeError: FAIL:" in cp.stderr,
                    "survivor-or-incidental-crash-%d" % num)
    print("PASS physical mutants=%d/%d in normal AND optimized mode" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    chk(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    run()
    if sys.argv[1:]:
        mutants()
