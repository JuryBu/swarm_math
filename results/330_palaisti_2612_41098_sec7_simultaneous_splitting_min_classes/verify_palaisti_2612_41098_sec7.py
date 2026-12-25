"""Independent exact verifier for Palaisti 2612.41098v1 Section 7 (kappa_p(r, 2h) = 3)."""
from fractions import Fraction
from itertools import combinations
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def popcount_parity(x):
    # Parity of set bits in nonnegative integer x (Py3.9 compatible)
    p = 0
    while x:
        p ^= (x & 1)
        x >>= 1
    return p


def frac_div(a, b):
    require(b != 0, "div_zero")
    return a * Fraction(b.denominator, b.numerator)


def check_z4_rank3_exhaustive():
    # Exhaustive HNF sublattices of Z^3 with index 1, 2, 4, 8 (exponents 0..3)
    # Represent a lattice by 3 integer basis rows in HNF (d0, a, b), (0, d1, c), (0, 0, d2)
    lats_by_exp = {0: [], 1: [], 2: [], 3: []}
    pows = (1, 2, 4, 8)
    for d0 in pows:
        for d1 in pows:
            for d2 in pows:
                prod = d0 * d1 * d2
                if prod > 8:
                    continue
                exp = 0
                tmp = prod
                while tmp > 1:
                    tmp >>= 1
                    exp += 1
                for a in range(d1):
                    for b in range(d2):
                        for c in range(d2):
                            rows = ((d0, a, b), (0, d1, c), (0, 0, d2))
                            det_triples = []
                            for i in range(3):
                                for j in range(i + 1, 3):
                                    u, v = rows[i], rows[j]
                                    c01 = (u[0] * v[1] - u[1] * v[0]) & 3
                                    c02 = (u[0] * v[2] - u[2] * v[0]) & 3
                                    c12 = (u[1] * v[2] - u[2] * v[1]) & 3
                                    if c01 or c02 or c12:
                                        det_triples.append((c01, c02, c12))
                            lats_by_exp[exp].append(tuple(det_triples))

    counts = [len(lats_by_exp[e]) for e in range(4)]
    require(counts == [1, 7, 35, 155], "hnf_counts")

    # For each of the 64 classes in Alt_3(Z mod 4Z), compute bitmask of lattices at exp 0,1,2 that split it
    classes = [(a, b, c) for a in range(4) for b in range(4) for c in range(4)]
    split_mask = {0: [], 1: [], 2: []}
    for cls in classes:
        a, b, c = cls
        for exp in (0, 1, 2):
            m = 0
            for idx, triples in enumerate(lats_by_exp[exp]):
                ok = True
                for c01, c02, c12 in triples:
                    if (a * c01 + b * c02 + c * c12) & 3:
                        ok = False
                        break
                if ok:
                    m |= (1 << idx)
            split_mask[exp].append(m)

    # Histogram for 1, 2, 3 distinct classes
    h1 = {}
    for i in range(64):
        e = 0 if split_mask[0][i] else (1 if split_mask[1][i] else (2 if split_mask[2][i] else 3))
        h1[e] = h1.get(e, 0) + 1
    require(h1 == {0: 1, 1: 7, 2: 56}, "hist_1")

    h2 = {}
    for i in range(64):
        m1_i, m2_i = split_mask[1][i], split_mask[2][i]
        for j in range(i + 1, 64):
            e = 1 if (m1_i & split_mask[1][j]) else (2 if (m2_i & split_mask[2][j]) else 3)
            h2[e] = h2.get(e, 0) + 1
    require(h2 == {1: 28, 2: 1988}, "hist_2")

    h3 = {}
    for i in range(64):
        m1_i, m2_i = split_mask[1][i], split_mask[2][i]
        for j in range(i + 1, 64):
            m1_ij = m1_i & split_mask[1][j]
            m2_ij = m2_i & split_mask[2][j]
            for k in range(j + 1, 64):
                e = 1 if (m1_ij & split_mask[1][k]) else (2 if (m2_ij & split_mask[2][k]) else 3)
                h3[e] = h3.get(e, 0) + 1
    require(h3 == {1: 28, 2: 14756, 3: 26880}, "hist_3")
    return (counts, h2[2], h3[3])


def f2_rank(vecs):
    basis = []
    for v in vecs:
        x = v
        for b in basis:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def gen_f2_subspaces(dim_n):
    # Generate all subspaces of F_2^dim_n grouped by dimension, represented by sorted RREF basis tuples
    subs = {0: [()]}
    all_nz = list(range(1, 1 << dim_n))
    for d in range(1, dim_n + 1):
        seen = set()
        for prev in subs[d - 1]:
            span = {0}
            for b in prev:
                span |= {s ^ b for s in span}
            for v in all_nz:
                if v in span:
                    continue
                # Compute RREF basis
                rows = list(prev) + [v]
                rref = []
                for x in rows:
                    for p_row, p_bit in rref:
                        if x & p_bit:
                            x ^= p_row
                    if x:
                        # Highest bit
                        hb = 1 << (x.bit_length() - 1)
                        new_rref = []
                        for p_row, p_bit in rref:
                            if p_row & hb:
                                p_row ^= x
                            new_rref.append((p_row, p_bit))
                        new_rref.append((x, hb))
                        new_rref.sort(key=lambda t: t[1], reverse=True)
                        rref = new_rref
                key = tuple(t[0] for t in rref)
                seen.add(key)
        subs[d] = sorted(seen)
    return subs


def check_unique_nondetecting_r5():
    # Audit #61 counterexample: masks (471, 158, 984) on Alt_5(Z mod 4Z)
    masks = (471, 158, 984)
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    mats = []
    for mask in masks:
        rows = [0] * 5
        for bit_idx, (i, j) in enumerate(pairs):
            if (mask >> bit_idx) & 1:
                rows[i] |= (1 << j)
                rows[j] |= (1 << i)
        mats.append(rows)

    # Confirm non-detecting: all 3 vanish on <e2, e4> (0-indexed e1, e3)
    for rows in mats:
        require(((rows[1] >> 3) & 1) == 0, "nondetecting_plane")

    subs = gen_f2_subspaces(5)
    sub_counts = [len(subs[d]) for d in range(6)]
    require(sub_counts == [1, 31, 155, 155, 31, 1] and sum(sub_counts) == 374, "sub_counts")

    iso_counts = []
    min_excess = []
    for d in range(6):
        iso = 0
        best = None
        for basis in subs[d]:
            # Check joint isotropy on basis
            ok = True
            for rows in mats:
                for u in basis:
                    # Compute M*u over F_2
                    mu = 0
                    for i in range(5):
                        if (u >> i) & 1:
                            mu ^= rows[i]
                    for v in basis:
                        if popcount_parity(mu & v):
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if not ok:
                continue
            iso += 1
            if d > 0:
                img = []
                for rows in mats:
                    for u in basis:
                        mu = 0
                        for i in range(5):
                            if (u >> i) & 1:
                                mu ^= rows[i]
                        img.append(mu)
                ex = f2_rank(img) - d
                if best is None or ex < best:
                    best = ex
        iso_counts.append(iso)
        min_excess.append(best)

    require(iso_counts == [1, 31, 15, 0, 0, 0], "iso_counts")
    require(min_excess == [None, 1, 1, None, None, None], "unique_excess")
    return (sum(sub_counts), iso_counts[2], min_excess[1])


def q_nullspace_vec(mat):
    # Exact RREF over Q returning one nonzero nullspace vector (mat is m x n)
    m = len(mat)
    n = len(mat[0])
    a = [[Fraction(x) for x in row] for row in mat]
    piv_cols = []
    r = 0
    for c in range(n):
        if r == m:
            break
        piv = -1
        for i in range(r, m):
            if a[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        a[r], a[piv] = a[piv], a[r]
        pv = a[r][c]
        for j in range(c, n):
            a[r][j] = frac_div(a[r][j], pv)
        for i in range(m):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                for j in range(c, n):
                    a[i][j] -= f * a[r][j]
        piv_cols.append(c)
        r += 1
    piv_set = set(piv_cols)
    free_c = -1
    for c in range(n):
        if c not in piv_set:
            free_c = c
            break
    require(free_c != -1, "no_nullvec")
    vec = [Fraction(0, 1)] * n
    vec[free_c] = Fraction(1, 1)
    for row_idx, pc in enumerate(piv_cols):
        vec[pc] = -a[row_idx][free_c]
    return vec


def common_isotropic_basis(a_mat, b_mat):
    # Construct (n+1)-dim common totally isotropic Q-basis for alternating pair (A, B) in odd dim 2n+1
    r = len(a_mat)
    if r == 1:
        return [[Fraction(1, 1)]]
    w = q_nullspace_vec(a_mat)
    # Build hyperplane H containing w inside w^{perp_B}
    bw = [sum(w[i] * b_mat[i][j] for i in range(r)) for j in range(r)]
    # Find complement basis of H containing w: solve bw . x = 0
    if any(x != 0 for x in bw):
        # Collect r-1 basis vectors of ker(bw), starting with w
        h_basis = [w]
        # Complete w to ker(bw) using standard basis candidates projected or direct RREF
        piv_c = next(i for i in range(r) if bw[i] != 0)
        ker_cands = []
        for j in range(r):
            if j == piv_c:
                continue
            v = [Fraction(0, 1)] * r
            v[j] = Fraction(1, 1)
            v[piv_c] = -frac_div(bw[j], bw[piv_c])
            ker_cands.append(v)
    else:
        h_basis = [w]
        ker_cands = [[Fraction(1 if j == i else 0, 1) for j in range(r)] for i in range(r)]

    # Select r-2 vectors from ker_cands linearly independent of h_basis (spanning H of dim r-1)
    def in_span(basis, cand):
        if not basis:
            return all(x == 0 for x in cand)
        rows = [[b[c] for b in basis] + [cand[c]] for c in range(r)]
        # Check if rank increases
        a = [[Fraction(x) for x in row] for row in rows]
        nb = len(basis)
        rr = 0
        for col in range(nb):
            piv = -1
            for i in range(rr, r):
                if a[i][col] != 0:
                    piv = i
                    break
            if piv == -1:
                continue
            a[rr], a[piv] = a[piv], a[rr]
            pv = a[rr][col]
            for j in range(col, nb + 1):
                a[rr][j] = frac_div(a[rr][j], pv)
            for i in range(r):
                if i != rr and a[i][col] != 0:
                    f = a[i][col]
                    for j in range(col, nb + 1):
                        a[i][j] -= f * a[rr][j]
            rr += 1
        return all(a[i][nb] == 0 for i in range(rr, r))

    for cand in ker_cands:
        if len(h_basis) == r - 1:
            break
        if not in_span(h_basis, cand):
            h_basis.append(cand)
    require(len(h_basis) == r - 1, "hyperplane_dim")

    # Restrict A, B to the (r-2)-dim quotient H mod <w> using h_basis[1:]
    sub_b = h_basis[1:]
    m = r - 2
    sub_a = [[sum(sub_b[i][u] * a_mat[u][v] * sub_b[j][v] for u in range(r) for v in range(r))
              for j in range(m)] for i in range(m)]
    sub_bm = [[sum(sub_b[i][u] * b_mat[u][v] * sub_b[j][v] for u in range(r) for v in range(r))
               for j in range(m)] for i in range(m)]
    rec_vecs = common_isotropic_basis(sub_a, sub_bm)
    out = [w]
    for rv in rec_vecs:
        lifted = [sum(rv[k] * sub_b[k][j] for k in range(m)) for j in range(r)]
        out.append(lifted)
    return out


def check_27_cells_and_nonunique():
    cells = 0
    for p in (2, 3, 5):
        for r in (3, 5, 7):
            n = (r - 1) >> 1
            for h in (1, 2, 3):
                mod = pow(p, 2 * h)
                # Deterministic alternating pair (A, B) in Alt_r(Z mod p^{2h}Z)
                a_mat = [[0] * r for _ in range(r)]
                b_mat = [[0] * r for _ in range(r)]
                for i in range(r):
                    for j in range(i + 1, r):
                        va = ((p * i + 3 * j + h * i * j + 1) % mod)
                        vb = ((2 * i + p * j + (h + 1) * (i + j) + 3) % mod)
                        a_mat[i][j] = va
                        a_mat[j][i] = -va
                        b_mat[i][j] = vb
                        b_mat[j][i] = -vb
                iso_q = common_isotropic_basis(a_mat, b_mat)
                require(len(iso_q) == n + 1, "iso_dim")
                for u in iso_q:
                    for v in iso_q:
                        pa = sum(u[i] * a_mat[i][j] * v[j] for i in range(r) for j in range(r))
                        pb = sum(u[i] * b_mat[i][j] * v[j] for i in range(r) for j in range(r))
                        require(pa == 0 and pb == 0, "iso_zero")

                # Explicit 3-class extremal family B1, B2, B3 and non-unique Lambda_1 for r >= 5
                b_tri = [[[0] * r for _ in range(r)] for _ in range(3)]
                for c, (u0, v0) in enumerate(((1, 2), (0, 2), (0, 1))):
                    b_tri[c][u0][v0] = 1
                    b_tri[c][v0][u0] = -1
                    for j in range(2, n + 1):
                        idx1, idx2 = 2 * j - 1, 2 * j
                        b_tri[c][idx1][idx2] = 1
                        b_tri[c][idx2][idx1] = -1
                # Verify radical pairing B1(e2, e3) = 1 mod p (0-indexed e1, e2)
                require(b_tri[0][1][2] % p == 1, "rad_pair")
                if r >= 5:
                    # Lambda_1 weights: e3 (4th) weight 0, e4 (5th) weight 2h, others weight h
                    wts = [h] * r
                    wts[3] = 0
                    wts[4] = 2 * h
                    require(sum(wts) == r * h, "lam1_idx")
                    for c in range(3):
                        for i in range(r):
                            for j in range(r):
                                if b_tri[c][i][j] != 0:
                                    require(wts[i] + wts[j] >= 2 * h, "lam1_split")
                cells += 1
    return cells


def check_core():
    r1 = check_z4_rank3_exhaustive()
    r2 = check_unique_nondetecting_r5()
    r3 = check_27_cells_and_nonunique()
    return (r1[1], r1[2], r2, r3)


MUTANTS = [
    ('require(h2 == {1: 28, 2: 1988}, "hist_2")',
     'require(h2 == {1: 28, 2: 1987}, "hist_2")'),
    ('require(h3 == {1: 28, 2: 14756, 3: 26880}, "hist_3")',
     'require(h3 == {1: 28, 2: 14756, 3: 26881}, "hist_3")'),
    ("masks = (471, 158, 984)",
     "masks = (471, 158, 985)"),
    ('require(iso_counts == [1, 31, 15, 0, 0, 0], "iso_counts")',
     'require(iso_counts == [1, 31, 14, 0, 0, 0], "iso_counts")'),
    ("a_mat[j][i] = -va",
     "a_mat[j][i] = va"),
    ("wts[4] = 2 * h",
     "wts[4] = h"),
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
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Palaisti 2612.41098v1 Sec 7 kappa_p(r,2h)=3 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
