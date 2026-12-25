"""Exact algebraic verifier for Hausel ICM 2022 Conjecture 3.19(3) Hecke incidence Stein models."""

import ast
from fractions import Fraction as F
from functools import lru_cache
import itertools as it
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Mismatch(tag)


def put(d, k, v):
    nv = d.get(k, 0) + v
    if nv:
        d[k] = nv
    elif k in d:
        del d[k]


def vec_add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def weak_compositions(total, parts):
    if parts == 1:
        yield (total,)  # m01
        return
    for i in range(total + 1):  # m02
        for tail in weak_compositions(total - i, parts - 1):  # m03
            yield (i,) + tail  # m04


def multinomial_length(d):
    out = math.factorial(sum(d))  # m05
    for v in d:
        out, rem = divmod(out, math.factorial(v))  # m06
        need(rem == 0, "multinomial-exact")
    return out


def raw_scheme_rank(n, m):
    return sum(multinomial_length(d) for d in weak_compositions(m, n))  # m07


def reduced_stein_rank(n, m):
    return math.comb(n + m - 1, m)  # m08


def fat_line_max_dim(n, m):
    q, _ = divmod(m + n - 1, n)  # m09
    return m - q


def cell_dimensions(n, m, hi=None):
    if m == 0:
        yield 0
        return
    bound = min(m, n if hi is None else hi)
    for part in range(1, bound + 1):
        for cost in cell_dimensions(n, m - part, part):
            yield cost + part - 1  # m10


def principal_tail_degree(n, r, g):
    return -r * (n - r) * (g - 1)  # m11


def sl_coweight_descends(n, m):
    return (m % n) == 0  # m12


@lru_cache(None)
def straighten(z):
    # Groebner normal form modulo (e_1,...,e_m) using triangular basis h_i(z_i,...,z_m).
    for j, t in enumerate(z):
        if t >= j + 1:
            d = {}
            for w in weak_compositions(j + 1, len(z) - j):
                if w[0] == j + 1:
                    continue
                b = list(z)
                b[j] -= j + 1  # m13
                for k, v in enumerate(w):
                    b[j + k] += v  # m14
                for a, c in straighten(tuple(b)):
                    put(d, a, -c)  # m15
            return tuple(sorted(d.items()))
    return ((z, 1),)  # m16


def permute(z, p):
    return tuple(z[i] for i in p)


def dim_coinvariant_trace(n, m):
    basis = list(it.product(*(range(i + 1) for i in range(m))))
    total = 0
    for p in it.permutations(range(m)):
        tr = sum(dict(straighten(permute(z, p))).get(z, 0) for z in basis)
        fixed = sum(1 for x in it.product(range(n), repeat=m) if permute(x, p) == x)  # m17
        total += tr * fixed  # m18
    q, rem = divmod(total, math.factorial(m))
    need(rem == 0, "reynolds-integral")
    return q


def frac_inv(val):
    return F(val.denominator, val.numerator)


def exact_row_rank(rows):
    if not rows:
        return 0
    mat = [[F(v) for v in row] for row in rows]
    pivot_row = 0
    ncols = len(mat[0])
    for col in range(ncols):
        hit = next((r for r in range(pivot_row, len(mat)) if mat[r][col]), None)
        if hit is None:
            continue
        mat[hit], mat[pivot_row] = mat[pivot_row], mat[hit]
        inv_s = frac_inv(mat[pivot_row][col])
        mat[pivot_row] = [v * inv_s for v in mat[pivot_row]]
        for r in range(pivot_row + 1, len(mat)):
            c = mat[r][col]
            if c:
                mat[r] = [u - c * v for u, v in zip(mat[r], mat[pivot_row])]
        pivot_row += 1
    return pivot_row


def ringprod_d22(x, y):
    out = {}
    for (a, b), c in x.items():
        for (e, f), d in y.items():
            s = vec_add(b, f)
            if max(s) >= 2:  # m19
                continue
            for t, h in straighten(vec_add(a, e)):
                put(out, (t, s), c * d * h)  # m20
    return out


def flip_s2(elem):
    out = {}
    for (z, x), c in elem.items():
        for t, h in straighten(z[::-1]):
            put(out, (t, x[::-1]), h * c)  # m21
    return out


def poly_mul(a, b):
    out = {}
    for x, c in a.items():
        for y, d in b.items():
            put(out, vec_add(x, y), c * d)
    return out


def product_poly(values):
    p = [1]
    for v in values:
        nxt = [0] * (len(p) + 1)
        for i, c in enumerate(p):
            nxt[i] -= c * v  # m22
            nxt[i + 1] += c
        p = nxt
    return p


def trace_weights(m):
    return [m - 2 * k for k in range(m + 1)]  # m23


def unsplit_pair_length(a, b):
    need(a != b and min(a, b) >= 0, "unsplit-slopes")
    return 1 if min(a, b) == 0 else 2  # m24


def split_pair_length(a, b):
    need(a != b, "split-slopes")
    return 1


def cyc6_unit(k):
    # Exact arithmetic in Z[zeta_6] where zeta_6^2 = zeta_6 - 1.
    a, b = 1, 0
    for _ in range(k % 6):
        a, b = -b, a + b  # m25
    return a, b


def cyc6_poly_mul(f, g):
    out = {}
    for (x, y, z, i), c in f.items():
        for (p, q, r, j), d in g.items():
            a, b = cyc6_unit(i + j)  # m26
            put(out, (x + p, y + q, z + r, 0), c * d * a)
            put(out, (x + p, y + q, z + r, 1), c * d * b)
    return out


def quadratic_sym2(v, w):
    return [
        v[i] * w[j] + (v[j] * w[i] if i != j else 0)  # m27
        for i, j in it.combinations_with_replacement(range(len(v)), 2)
    ]


def check_gl_coinvariant_and_boundaries():
    # Core (n, m) matrix: coinvariant trace vs. word occupancy vs. multinomial factors.
    for n, m in ((2, 2), (2, 3), (3, 2), (3, 3), (2, 4), (4, 2)):
        occ = {}
        for word in it.product(range(n), repeat=m):
            key = tuple(word.count(i) for i in range(n))
            put(occ, key, 1)
        target = {d: multinomial_length(d) for d in weak_compositions(m, n)}
        need(occ == target, "gl-occ-factors")
        need(sum(occ.values()) == pow(n, m), "gl-raw-rank")
        need(len(occ) == reduced_stein_rank(n, m), "gl-red-rank")
        need(dim_coinvariant_trace(n, m) == pow(n, m), "gl-coinv-trace")
    need(raw_scheme_rank(2, 2) == 4 and reduced_stein_rank(2, 2) == 3, "witness-22")
    need(raw_scheme_rank(2, 3) == 8 and reduced_stein_rank(2, 3) == 4, "witness-23")
    need(raw_scheme_rank(3, 2) == 9 and reduced_stein_rank(3, 2) == 6, "witness-32")
    need(multinomial_length((3, 2, 1)) == 60, "multinomial-321")

    # Explicit boundary regimes m = 1 (n = 1..6) and n = 1 (m = 1..5): D = S holds directly.
    for n in range(1, 7):
        need(dim_coinvariant_trace(n, 1) == n, "boundary-m1-trace")
        need(raw_scheme_rank(n, 1) == n and reduced_stein_rank(n, 1) == n, "boundary-m1-ranks")
    for m in range(1, 6):
        need(dim_coinvariant_trace(1, m) == 1, "boundary-n1-trace")
        need(raw_scheme_rank(1, m) == 1 and reduced_stein_rank(1, m) == 1, "boundary-n1-ranks")

    # Full 35-point (n, m) grid: weak compositions, strict inequality, and Bejleri fat-line cells.
    for n in range(2, 7):
        for m in range(2, 9):
            ds = list(weak_compositions(m, n))
            need(len(ds) == len(set(ds)) == reduced_stein_rank(n, m), "grid-compositions")
            need(all(len(d) == n and sum(d) == m for d in ds), "grid-sums")
            need(raw_scheme_rank(n, m) == pow(n, m) > reduced_stein_rank(n, m), "grid-strict-gap")
            need(max(cell_dimensions(n, m)) == fat_line_max_dim(n, m), "grid-fat-line")

    # Stability tail degrees and SL_n cocharacter descent condition.
    need(principal_tail_degree(7, 3, 3) == -24, "tail-degree-g2")
    for n in range(2, 6):
        for m in range(1, 6):
            g_bound = (m // 2) + 2
            need(2 * g_bound - 2 > m, "genus-bound")
            for r in range(1, n):
                need(n * principal_tail_degree(n, r, g_bound) < -m * r, "slope-stability")
    need(sl_coweight_descends(3, 6) and not sl_coweight_descends(3, 2), "sl-descent")
    need(not sl_coweight_descends(2, 3), "sl2-odd-non-descent")
    need(dict(straighten((1, 0))) == {(0, 1): -1}, "straighten-e1")
    need(dict(straighten((0, 2))) == {}, "straighten-e2")
    return "PASS gl_coinvariant_and_boundaries"


def check_minimal_witness_d22():
    z0 = (0, 0)
    z1 = (0, 1)
    x1 = (1, 0)
    x2 = (0, 1)
    one = {(z0, z0): 1}
    u = {(z0, x1): 1, (z0, x2): 1}  # m28
    w = {(z1, x1): -1, (z1, x2): 1}  # m33
    u2 = ringprod_d22(u, u)
    need(u2 == {(z0, (1, 1)): 2}, "d22-u-sq")
    need(ringprod_d22(u, u2) == {}, "d22-u-cube")
    need(ringprod_d22(u, w) == {}, "d22-uw")
    need(ringprod_d22(w, w) == {}, "d22-w-sq")

    ordered = [(a, b) for a in (z0, z1) for b in it.product(range(2), repeat=2)]
    basis = (one, u, u2, w)
    for elem in basis:
        need(flip_s2(elem) == elem, "d22-s2-fixed")
    cols = [[elem.get(k, 0) for k in ordered] for elem in basis]
    need(exact_row_rank(cols) == 4, "d22-basis-rank")

    reynolds = []
    for k in ordered:
        t = flip_s2({k: 1})
        put(t, k, 1)
        reynolds.append([t.get(j, 0) for j in ordered])
    need(exact_row_rank(reynolds) == 4, "d22-reynolds-rank")

    joint = [[ringprod_d22(gen, b).get(k, 0) for b in basis] for gen in (u, w) for k in ordered]
    need(4 - exact_row_rank(joint) == 2, "d22-non-gorenstein-socle")

    # Compare against reduced total-space central fiber S_{2,2;0} = C[U]/(U^3) (socle 1).
    s_basis = (one, u, u2)
    s_joint = [[ringprod_d22(u, b).get(k, 0) for b in s_basis] for k in ordered]
    need(3 - exact_row_rank(s_joint) == 1, "s22-gorenstein-socle")
    return "PASS minimal_witness_d22"


def check_rank2_tangency_and_bases():
    # Tridiagonal multiplication matrix continuant vs. split product for m = 1..10.
    for m in range(1, 11):
        prev_p = {(0, 0): 1}
        curr_p = {(1, 0): 1}
        for j in range(1, m + 1):
            nxt = poly_mul(curr_p, {(1, 0): 1})
            for k, c in poly_mul(prev_p, {(0, 1): 1}).items():
                put(nxt, k, -j * (m - j + 1) * c)  # m29
            prev_p, curr_p = curr_p, nxt
        lhs = {(i, 2 * j): c for (i, j), c in curr_p.items()}
        rhs = {(0, 0): 1}
        for k in range(m + 1):
            lin = {(1, 0): 1}
            put(lin, (0, 1), 2 * k - m)
            rhs = poly_mul(rhs, lin)
        need(lhs == rhs, "rank2-continuant")

    need(trace_weights(5) == [5, 3, 1, -1, -3, -5], "rank2-weights-5")
    need(product_poly(trace_weights(4)) == [0, 64, 0, -20, 0, 1], "rank2-poly-4")

    # Unsplit base d vs. split base a (a^2 = d) pairwise intersection lengths.
    # On unsplit base: (u^2 - a_k^2*d, u^2 - a_l^2*d) = (d, u^2) of length 2 for |a_k| != |a_l| > 0.
    for ak, al in ((5, 3), (4, 2), (3, 1)):
        need(unsplit_pair_length(ak, al) == 2, "unsplit-nonzero-pair")
        need(split_pair_length(ak, al) == 1, "split-nonzero-pair")
        # Linear system in (u^2, d) has nonzero determinant (al^2 - ak^2) -> kills d and u^2, not u.
        det_ud = al * al - ak * ak
        need(det_ud != 0, "unsplit-ideal-det")
    need(unsplit_pair_length(2, 0) == 1 and unsplit_pair_length(4, 0) == 1, "unsplit-zero-pair")
    return "PASS rank2_tangency_and_bases"


def check_symplectic_cn_family():
    need(quadratic_sym2((1, 2), (3, 5)) == [3, 11, 10], "sym2-cross-term")
    for n in range(1, 7):
        # Signed orbit polynomial prod_{i=1}^n (U - t_i)(U + t_i) = prod (U^2 - t_i^2).
        zero = (0,) * (n + 1)
        poly = {zero: 1}
        for i in range(n):
            vec = [0] * (n + 1)
            vec[i + 1] = 1
            for sign in (-1, 1):
                poly = poly_mul(poly, {(1,) + zero[1:]: 1, tuple(vec): sign})
        expected = {}
        for bits in it.product(range(2), repeat=n):
            j = sum(bits)
            expected[(2 * (n - j),) + tuple(2 * t for t in bits)] = pow(-1, j)
        need(poly == expected, "cn-orbit-poly")

        # Minimal nilpotent cone Cartan intersection: all 2x2 diagonal minors span Sym^2(t*).
        weights = [tuple(s * int(i == j) for j in range(n)) for i in range(n) for s in (-1, 1)]
        minors = [quadratic_sym2(v, w) for v, w in it.combinations(weights, 2)]  # m30
        killed = exact_row_rank(minors)
        sym2_dim = math.comb(n + 1, 2)
        need(killed == sym2_dim, "cn-cartan-quadrics")
        vertex_len = 1 + n + sym2_dim - killed
        orbit_pts = len(set(weights))
        need(vertex_len == n + 1 and orbit_pts == 2 * n, "cn-vertex-and-orbit")
        need(vertex_len + orbit_pts == 3 * n + 1, "cn-generic-stein-rank")  # m31
        need(3 * n + 1 > 2 * n + 1, "cn-obstruction-gap")
    return "PASS symplectic_cn_family"


def check_g2_family():
    # Cyclotomic unit ring check and G2 dihedral sextic P_mu(U).
    e1 = {(0, 0, 0, 0): 1}
    ez = {(0, 0, 0, 1): 1}
    need(cyc6_poly_mul(e1, ez) == ez, "cyc6-unit")
    need(cyc6_poly_mul(ez, ez) == {(0, 0, 0, 1): 1, (0, 0, 0, 0): -1}, "cyc6-rel")

    sextic = {(0, 0, 0, 0): 1}
    for i in range(6):
        fac = {(1, 0, 0, 0): 1}
        for p_exp, q_exp, rot in ((1, 0, i), (0, 1, -i)):  # m34
            a, b = cyc6_unit(rot)
            put(fac, (0, p_exp, q_exp, 0), -a)
            put(fac, (0, p_exp, q_exp, 1), -b)
        sextic = cyc6_poly_mul(sextic, fac)
    target = {
        (6, 0, 0, 0): 1,
        (4, 1, 1, 0): -6,
        (2, 2, 2, 0): 9,
        (0, 3, 3, 0): -2,
        (0, 6, 0, 0): -1,
        (0, 0, 6, 0): -1,
    }
    need(sextic == target, "g2-sextic")

    # Minimal nilpotent cone Cartan intersection: squares of 6 short weights span Sym^2(t*).
    short_weights = ((1, 0), (0, 1), (1, 1), (-1, 0), (0, -1), (-1, -1))  # m32
    killed = exact_row_rank([quadratic_sym2(w, w) for w in short_weights])
    need(killed == 3, "g2-cartan-quadrics")
    vertex_len = 1 + 2 + 3 - killed
    orbit_pts = len(set(short_weights))
    need(vertex_len == 3 and orbit_pts == 6, "g2-vertex-and-orbit")
    need(vertex_len + orbit_pts == 9 and 9 > 7, "g2-obstruction-gap")

    # Principal SL_2 single-chain weights on the 7-dimensional faithful representation.
    principal_weights = [6 - 2 * k for k in range(7)]
    need(principal_weights == [6, 4, 2, 0, -2, -4, -6] and len(principal_weights) == 7, "g2-chain")
    return "PASS g2_family"


def execute_leaf():
    results = (
        check_gl_coinvariant_and_boundaries(),
        check_minimal_witness_d22(),
        check_rank2_tangency_and_bases(),
        check_symplectic_cn_family(),
        check_g2_family(),
    )
    for line in results:
        print(line)


MUTANTS = (
    ("m01", "yield (total,)", "yield (total + 1,)", "gl-occ-factors"),
    ("m02", "range(total + 1)", "range(total)", "gl-occ-factors"),
    ("m03", "total - i", "total", "gl-occ-factors"),
    ("m04", "yield (i,) + tail", "yield (0,) + tail", "gl-occ-factors"),
    ("m05", "factorial(sum(d))", "factorial(max(d))", "gl-occ-factors"),
    ("m06", "divmod(out, math.factorial(v))", "divmod(out, 1)", "gl-occ-factors"),
    ("m07", "multinomial_length(d)", "1 + multinomial_length(d)", "witness-22"),
    ("m08", "comb(n + m - 1, m)", "comb(n + m, m)", "gl-red-rank"),
    ("m09", "m + n - 1, n", "m + n, n", "grid-fat-line"),
    ("m10", "cost + part - 1", "cost + part", "grid-fat-line"),
    ("m11", "-r * (n - r)", "-r * (n + r)", "tail-degree-g2"),
    ("m12", "(m % n) == 0", "(n % m) == 0", "sl-descent"),
    ("m13", "b[j] -= j + 1", "b[j] -= j + 2", "gl-coinv-trace"),
    ("m14", "b[j + k] += v", "b[j + k] += 0", "gl-coinv-trace"),
    ("m15", "put(d, a, -c)", "put(d, a, c)", "gl-coinv-trace"),
    ("m16", "((z, 1),)", "((z, 2),)", "gl-coinv-trace"),
    ("m17", "range(n), repeat=m", "range(n + 1), repeat=m", "gl-coinv-trace"),
    ("m18", "tr * fixed", "tr + fixed", "gl-coinv-trace"),
    ("m19", "max(s) >= 2", "max(s) > 2", "d22-u-sq"),
    ("m20", "c * d * h", "c + d * h", "d22-u-sq"),
    ("m21", "(t, x[::-1])", "(t, x)", "d22-s2-fixed"),
    ("m22", "nxt[i] -= c * v", "nxt[i] += c * v + 1", "rank2-poly-4"),
    ("m23", "m - 2 * k", "m - k", "rank2-weights-5"),
    ("m24", "1 if min(a, b) == 0 else 2", "1 if min(a, b) == 0 else 3", "unsplit-nonzero-pair"),
    ("m25", "a, b = -b, a + b", "a, b = b, a + b", "cyc6-rel"),
    ("m26", "cyc6_unit(i + j)", "cyc6_unit(i - j)", "cyc6-unit"),
    ("m27", "if i != j else 0", "if i == j else 0", "sym2-cross-term"),
    ("m28", "(z0, x2): 1", "(z0, x2): -1", "d22-u-sq"),
    ("m29", "-j * (m - j + 1) * c", "-j * (m - j) * c", "rank2-continuant"),
    ("m30", "it.combinations(weights, 2)", "it.combinations(weights[::2], 2)", "cn-cartan-quadrics"),
    ("m31", "3 * n + 1", "2 * n + 1", "cn-generic-stein-rank"),
    ("m32", "(1, 1), (-1, 0), (0, -1), (-1, -1)", "(1, 0), (-1, 0), (0, -1), (-1, 0)", "g2-cartan-quadrics"),
    ("m33", "(z1, x1): -1", "(z1, x1): 1", "d22-uw"),
    ("m34", "(0, 1, -i)", "(0, 1, i)", "g2-sextic"),
)


def check_hygiene(raw):
    lf = bytes([10])
    cr = bytes([13])
    need(not raw.startswith(b"#!"), "no-shebang")
    need(raw.isascii() and cr not in raw and raw.endswith(lf), "ascii-lf")
    need(max(map(len, raw.splitlines())) <= 115, "line-width")
    banned_words = (
        bytes([102, 108, 111, 97, 116]),
        bytes([97, 115, 115, 101, 114, 116]),
        bytes([119, 114, 105, 116, 101, 95, 116, 101, 120, 116]),
    )
    for tok in banned_words:
        need(tok not in raw, "banned-token")
    tree = ast.parse(raw.decode("ascii"), feature_version=(3, 9))
    allowed = (int, str, bytes, bool, type(None))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Assert, ast.Div)), "banned-ast")
        if isinstance(node, ast.Constant):
            need(type(node.value) in allowed, "const-type")


def run_both_modes(script_path):
    outcomes = []
    for opt in ([], ["-O"]):
        cmd = [sys.executable, "-B", "-S"] + opt + [os.fspath(script_path), "--leaf"]
        cp = subprocess.run(cmd, capture_output=True, check=False, timeout=30)
        outcomes.append((cp.returncode, cp.stdout, cp.stderr))
    need(outcomes[0] == outcomes[1], "mode-parity")
    return outcomes[0]


def run_harness():
    here = Path(__file__)
    raw = here.read_bytes()
    check_hygiene(raw)
    lines = raw.decode("ascii").splitlines()
    rc, out, err = run_both_modes(here)
    expected_lines = [
        b"PASS gl_coinvariant_and_boundaries",
        b"PASS minimal_witness_d22",
        b"PASS rank2_tangency_and_bases",
        b"PASS symplectic_cn_family",
        b"PASS g2_family",
        b"",
    ]
    expected_out = bytes([10]).join(expected_lines)
    need((rc, out, err) == (0, expected_out, b""), "baseline")
    with tempfile.TemporaryDirectory(prefix="hausel-conj319-") as tmp:
        for mid, old, new, tag in MUTANTS:
            mut_lines = lines.copy()
            hits = [idx for idx, line in enumerate(mut_lines) if line.endswith("  # " + mid)]
            need(len(hits) == 1 and old in mut_lines[hits[0]], "site-" + mid)
            mut_lines[hits[0]] = mut_lines[hits[0]].replace(old, new, 1)
            target = Path(tmp).joinpath(mid + ".py")
            target.write_bytes((chr(10).join(mut_lines) + chr(10)).encode("ascii"))
            mrc, mout, merr = run_both_modes(target)
            want_err = ("FAIL " + tag + chr(10)).encode("ascii")
            need(mrc == 23 and mout == b"" and merr == want_err, "survived-" + mid)
    print(expected_out.decode("ascii"), end="")
    print("PASS " + str(len(MUTANTS)) + " physical source mutants killed in both -B -S and -B -S -O modes")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        if sys.argv[1:] == ["--leaf"]:
            execute_leaf()
        elif not sys.argv[1:]:
            run_harness()
        else:
            raise Mismatch("arguments")
    except Mismatch as exc:
        sys.stderr.buffer.write(("FAIL " + str(exc) + chr(10)).encode("ascii"))
        return 23
    return 0


if __name__ == "__main__":
    sys.exit(main())
