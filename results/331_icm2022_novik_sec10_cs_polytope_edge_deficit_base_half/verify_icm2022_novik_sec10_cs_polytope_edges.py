"""Independent exact verifier for Novik ICM 2022 Sec 10 cs-polytope edge-deficit base closure."""
from collections import Counter
from fractions import Fraction
import itertools as it
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def frac_div(a, b):
    require(b != 0, "div_zero")
    return a * Fraction(b.denominator, b.numerator)


def int_pow(base, exp):
    r = 1
    for _ in range(exp):
        r *= base
    return r


def vec_dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def vec_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def vec_neg(v):
    return tuple(-x for x in v)


def vec_gcd(v):
    g = 0
    for x in v:
        g = math.gcd(g, abs(x))
    return g if g else 1


def vec_prim(v):
    g = vec_gcd(v)
    return tuple(divmod(x, g)[0] for x in v)


def origin_in_conv(cols):
    # Exact Phase-I simplex with Bland rule; returns (inside_bool, certificate)
    n = len(cols)
    h = len(cols[0])
    m = h + 1
    rows = []
    for i in range(m):
        row = []
        for j in range(n + m):
            if j < n:
                row.append(Fraction(cols[j][i] if i < h else 1, 1))
            else:
                row.append(Fraction(1 if j == n + i else 0, 1))
        row.append(Fraction(1 if i == h else 0, 1))
        rows.append(row)
    basis = list(range(n, n + m))
    steps = 0
    while True:
        art = [i for i, x in enumerate(basis) if x >= n]
        enter = None
        for j in range(n + m):
            rc = sum(rows[i][j] for i in art)
            if rc > (1 if j >= n else 0):
                enter = j
                break
        if enter is None:
            break
        leave = [i for i, row in enumerate(rows) if row[enter] > 0]
        require(bool(leave), "unbounded")
        k = min(leave, key=lambda i: (frac_div(rows[i][-1], rows[i][enter]), basis[i]))
        piv = rows[k][enter]
        rows[k] = [frac_div(x, piv) for x in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[enter] != 0:
                t = row[enter]
                rows[i] = [x - t * y for x, y in zip(row, rows[k])]
        basis[k] = enter
        steps += 1
        require(steps < 20000, "pivot_cap")
    obj = sum(rows[i][-1] for i in art)
    if obj != 0:
        y = tuple(-sum(rows[i][n + j] for i in art) for j in range(m))
        require(y[-1] == -obj and min(vec_dot(y[:-1], c) + y[-1] for c in cols) >= 0, "bad_sep")
        return False, y[:-1]
    wts = [Fraction(0, 1)] * n
    for i, j in enumerate(basis):
        if j < n:
            wts[j] = rows[i][-1]
    require(min(wts) >= 0 and sum(wts) == 1, "bad_wts")
    for k in range(h):
        require(sum(wts[j] * cols[j][k] for j in range(n)) == 0, "bad_zero")
    return True, wts


def is_edge_exact(verts, i, j):
    v = verts[i]
    h = vec_sub(v, verts[j])
    p = next(idx for idx, x in enumerate(h) if x != 0)
    hp = h[p]
    cols = []
    for k, w in enumerate(verts):
        if k == i or k == j:
            continue
        z = vec_sub(v, w)
        zp = z[p]
        img = tuple(hp * u - h[idx] * zp for idx, u in enumerate(z) if idx != p)
        cols.append(vec_prim(img))
    inside, cert = origin_in_conv(cols)
    if inside:
        return False, None
    y = list(cert)
    y.insert(p, Fraction(0, 1))
    wvec = [hp * x for x in y]
    wvec[p] = -vec_dot(h, y)
    den = 1
    for a in wvec:
        den = divmod(den * a.denominator, math.gcd(den, a.denominator))[0]
    wint = vec_prim([int(den * a) for a in wvec])
    scores = [vec_dot(wint, z) for z in verts]
    mx = max(scores)
    top = [k for k, sc in enumerate(scores) if sc == mx]
    require(top == sorted((i, j)), "bad_support")
    return True, wint


def mat_rank_q(mat):
    a = [[Fraction(x, 1) for x in row] for row in mat]
    k = 0
    ncols = len(a[0])
    nrows = len(a)
    for j in range(ncols):
        piv = None
        for r in range(k, nrows):
            if a[r][j] != 0:
                piv = r
                break
        if piv is None:
            continue
        a[k], a[piv] = a[piv], a[k]
        pv = a[k][j]
        for r in range(k + 1, nrows):
            if a[r][j] != 0:
                f = frac_div(a[r][j], pv)
                a[r] = [x - f * y for x, y in zip(a[r], a[k])]
        k += 1
    return k


def novik_base(r):
    if r in (2, 3):
        return [tuple(1 if i == j else 0 for j in range(r)) for i in range(r)]
    s = r - 1
    xs = [(1,) + z for z in it.product((-1, 1), repeat=s - 1)]
    d_scale = 8 * s * int_pow(256, 2 * len(xs))
    out = []
    for j, x in enumerate(xs, 1):
        h = int_pow(256, j)
        inset = divmod(d_scale, 8 * s * h * h)[0]
        ht = divmod(d_scale, h)[0]
        out.append(tuple(z * (d_scale - inset) for z in x) + (ht,))
    out.append((0,) * s + (r * d_scale,))
    return out


def check_bases():
    for r in (2, 3, 4, 5):
        u_pos = novik_base(r)
        verts = u_pos + [vec_neg(x) for x in u_pos]
        n = len(verts)
        require(n == int_pow(2, r - 1) + 2 and mat_rank_q(u_pos) == r, "base_dim")
        if r >= 4:
            for x, y, z in it.permutations(verts, 3):
                if x != vec_neg(z):
                    require(vec_dot(vec_sub(x, y), vec_sub(z, y)) > 0, "almost_acute")
        if r <= 4:
            ecnt = sum(1 for i, j in it.combinations(range(n), 2) if is_edge_exact(verts, i, j)[0])
            want = divmod(n * (n - 1), 2)[0] - (n >> 1)
            require(ecnt == want, "base_edges")
    return True


def poly_mul(p, q):
    out = [Fraction(0, 1)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def poly_eval(p, t):
    v = Fraction(0, 1)
    for a in reversed(p):
        v = v * t + a
    return v


def signed_poly(ids, sgns, us):
    sep = [Fraction(2 * i, 1) + Fraction(3, 2) for i, s1, s2 in zip(ids, sgns, sgns[1:]) if s1 == s2]
    roots = sorted(list(us) + sep)
    sgn0 = sgns[0] if (len(roots) % 2 == 0) else -sgns[0]
    der = [Fraction(sgn0, 1)]
    for rt in roots:
        der = poly_mul(der, [-rt, Fraction(1, 1)])
    prim = [Fraction(0, 1)] + [frac_div(a, Fraction(j, 1)) for j, a in enumerate(der, 1)]
    return prim, der


def check_signed_extrema_and_k3():
    cnt = 0
    for p in (1, 2, 3, 4):
        ids = [1 + 2 * i for i in range(p)]
        for sgns in it.product((-1, 1), repeat=p):
            for offs in it.product((Fraction(0, 1), Fraction(1, 2), Fraction(1, 1)), repeat=p):
                us = [Fraction(2 * i, 1) + t for i, t in zip(ids, offs)]
                pol, der = signed_poly(ids, sgns, us)
                want_deg = p + 1 + sum(1 for a, b in zip(sgns, sgns[1:]) if a == b)
                require(len(pol) - 1 == want_deg, "signed_deg")
                for i, s, u in zip(ids, sgns, us):
                    for a in range(5):
                        x = Fraction(2 * i, 1) + Fraction(a, 4)
                        if x == u:
                            require(poly_eval(der, x) == 0, "der_root")
                        else:
                            require(s * poly_eval(der, x) * (u - x) > 0, "der_sign")
                            require(s * (poly_eval(pol, u) - poly_eval(pol, x)) > 0, "val_strict")
                cnt += 1
    require(cnt == 1554, "signed_count")

    # k=3 octahedron lift: 552 cross-cluster and intra-cluster exposure checks
    t_pts = [tuple(Fraction(2 * i, 1) + Fraction(a, 6) for a in range(7)) for i in (1, 2, 3)]
    labels = [(j, h, a) for j in range(3) for h in (1, -1) for a in range(7)]

    def verify_face(sel, pol, eta, ell):
        base_sc = {(j, h, a): h * (eta[j] + poly_eval(pol, t_pts[j][a])) for j, h, a in labels}
        big = 2 * max(abs(v) for v in base_sc.values()) + 1
        sc = {lb: val + big * lb[1] * ell[lb[0]] for lb, val in base_sc.items()}
        mx = max(sc.values())
        require({lb for lb, val in sc.items() if val == mx} == set(sel), "k3_face")

    k3_cnt = 0
    for p in (1, 2, 3):
        for ids in it.combinations(range(3), p):
            for sgns in it.product((1, -1), repeat=p):
                for loc in it.product((0, 3, 6), repeat=p):
                    us = [t_pts[i][a] for i, a in zip(ids, loc)]
                    pol, _ = signed_poly([j + 1 for j in ids], sgns, us)
                    eta = [Fraction(0, 1)] * 3
                    ell = [0, 0, 0]
                    for j, h, u in zip(ids, sgns, us):
                        eta[j] = -poly_eval(pol, u)
                        ell[j] = h
                    verify_face(list(zip(ids, sgns, loc)), pol, eta, ell)
                    k3_cnt += 1
    for j in range(3):
        for h in (1, -1):
            for loc in it.combinations(range(7), 3):
                pol = [Fraction(-h, 1)]
                for a in loc:
                    fac = [-t_pts[j][a], Fraction(1, 1)]
                    pol = poly_mul(poly_mul(pol, fac), fac)
                pol[0] = Fraction(0, 1)
                ell = [0, 0, 0]
                ell[j] = h
                verify_face([(j, h, a) for a in loc], pol, [Fraction(0, 1)] * 3, ell)
                k3_cnt += 1
    require(k3_cnt == 552, "k3_count")
    return (cnt, k3_cnt)


def check_d6_exact_160_and_prop2b():
    # Construct lifted d=6, N=20 polytope with z = 4*t = 8*i + a (i in 1..2, a in 0..4)
    u_pos = novik_base(2)
    verts = []
    labs = []
    for i, v in enumerate(u_pos, 1):
        for s in (1, -1):
            for a in range(5):
                z = 8 * i + a
                pt = tuple(s * x for x in v + (z, z * z, z * z * z, z * z * z * z))
                verts.append(pt)
                labs.append((i, s, a))
    require(len(verts) == 20 and mat_rank_q(verts) == 6, "d6_dim")

    # Proposition 2B explicit polynomial H(z) = 3 z^4 - 184 z^3 + 4104 z^2 - 38880 z
    w_prop = (131352, 128256, -38880, 4104, -184, 3)
    sc_prop = [vec_dot(w_prop, pt) for pt in verts]
    mx = max(sc_prop)
    top_labs = [labs[idx] for idx, sc in enumerate(sc_prop) if sc == mx]
    require(mx == 1048 and top_labs == [(1, 1, 0), (1, -1, 2)], "prop2b_extra_edge")

    # Full-graph exact rational simplex LP over all 190 pairs of d=6, N=20
    tot = Counter()
    for i, j in it.combinations(range(20), 2):
        u, s, a = labs[i]
        v, t, b = labs[j]
        ok, _ = is_edge_exact(verts, i, j)
        if u != v:
            typ = "diff"
        elif s == t:
            typ = "same"
        elif a == b:
            typ = "anti"
        else:
            typ = "opp_other"
        tot[(typ, ok)] += 1
    require(tot[("diff", False)] == 0 and tot[("same", False)] == 0 and tot[("anti", True)] == 0, "d6_guar")
    edges = sum(val for (_, ok), val in tot.items() if ok)
    require(edges == 160 and tot[("opp_other", True)] == 20, "d6_exact_160")
    return edges


def check_thresholds_and_balanced():
    # Exact crossover thresholds: 18 (weak Novik 2018), 22 (strong BLN Thm 3.2(2)), 32 (ICM print)
    for thresh, mult, off in ((18, 1, 0), (22, 2, -2), (32, 9, 0)):
        for d in range(6, 82, 2):
            lhs = int_pow(2, d - 5) + 2
            rhs = mult * int_pow(3, (d >> 1) - 1) + off
            require((lhs > rhs) == (d >= thresh), "thresh_" + str(thresh))
    # Verify ICM print contradiction at d=6, even N=302: (80 over 81)*C(N,2) > (63 over 64)*N^2 over 2
    n_test = 302
    lhs_6 = Fraction(80, 81) * Fraction(n_test * (n_test - 1), 2)
    rhs_6 = Fraction(63, 64) * Fraction(n_test * n_test, 2)
    require(lhs_6 > rhs_6, "icm_print_contra")
    for m in range(2, 25):
        for n in range(m, 200):
            q, r = divmod(n, m)
            sq = (m - r) * q * q + r * (q + 1) * (q + 1)
            require(m * sq == n * n + r * (m - r) and 4 * r * (m - r) <= m * m, "balanced_rem")
    return (18, 22, 32)


def check_core():
    check_bases()
    s_res = check_signed_extrema_and_k3()
    e6 = check_d6_exact_160_and_prop2b()
    th = check_thresholds_and_balanced()
    return (s_res, e6, th)


MUTANTS = [
    ("sep = [Fraction(2 * i, 1) + Fraction(3, 2) for i, s1, s2 in zip(ids, sgns, sgns[1:]) if s1 == s2]",
     "sep = [Fraction(2 * i, 1) + Fraction(3, 2) for i, s1, s2 in zip(ids, sgns, sgns[1:]) if s1 != s2]"),
    ("sgn0 = sgns[0] if (len(roots) % 2 == 0) else -sgns[0]",
     "sgn0 = -sgns[0] if (len(roots) % 2 == 0) else sgns[0]"),
    ("inset = divmod(d_scale, 8 * s * h * h)[0]",
     "inset = 0"),
    ("w_prop = (131352, 128256, -38880, 4104, -184, 3)",
     "w_prop = (131352, 128256, -38880, 4104, -184, 2)"),
    ('require(edges == 160 and tot[("opp_other", True)] == 20, "d6_exact_160")',
     'require(edges == 140 and tot[("opp_other", True)] == 0, "d6_exact_160")'),
    ('require(m * sq == n * n + r * (m - r) and 4 * r * (m - r) <= m * m, "balanced_rem")',
     'require(m * sq == n * n - r * (m - r) and 4 * r * (m - r) <= m * m, "balanced_rem")'),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=120)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Novik ICM 2022 Sec 10 cs-polytope edge-deficit base=half OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
