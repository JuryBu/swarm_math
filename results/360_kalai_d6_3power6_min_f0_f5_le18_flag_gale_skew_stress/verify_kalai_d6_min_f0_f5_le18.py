"""Exact integer/rational verifier for the 6D Kalai 3^d truncation (min(f_0, f_5) <= 18)."""

import ast
from collections import Counter
from fractions import Fraction as Q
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


def ix(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def popcount(mask):
    return bin(mask).count("1")


def maskof(indices):
    return sum(1 << i for i in indices)


def sign(val):
    return (val > 0) - (val < 0)


def closure(n, facets):
    universe = (1 << n) - 1
    faces = {universe}
    for f in sorted(facets):
        faces.update([a & f for a in faces])
    return faces


def bareiss_det(mat):
    if not mat:
        return 1
    a = [list(row) for row in mat]
    sgn = 1
    prev = 1
    m = len(a)
    for k in range(m - 1):
        piv = next((i for i in range(k, m) if a[i][k]), None)
        if piv is None:
            return 0
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            sgn = -sgn
        p = a[k][k]
        for i in range(k + 1, m):
            for j in range(k + 1, m):
                num = p * a[i][j] - a[i][k] * a[k][j]
                q, rem = divmod(num, prev)
                need(rem == 0, "bareiss-div")
                a[i][j] = q
        prev = p
    return sgn * a[-1][-1]


def int_rank(rows):
    basis = {}
    for row in rows:
        vec = list(row)
        for k, brow in sorted(basis.items()):
            if vec[k]:
                y, x = vec[k], brow[k]
                vec = [x * s - y * t for s, t in zip(vec, brow)]
                g = math.gcd(*vec)
                if g:
                    vec = [s // g for s in vec]
        k = next((i for i, val in enumerate(vec) if val), None)
        if k is not None:
            basis[k] = vec
    return len(basis)


def prod_int(vals):
    out = 1
    for v in vals:
        out *= v
    return out


def facet_bills(n, k, a, z, c, j, q):
    simplices = 6 + 4 * (n - 6) + 2 * k - 2 * (a + 2 * z + c) - 3 * j  # m01
    flags = 120 * simplices + 160 * a + 360 * z + 192 * c + 216 * j  # m02
    w = 8 + 6 * (n - 6) + 4 * k - Q(3 * a, 2) - q - Q(8 * z, 3) - c - 3 * j  # m03
    return simplices, flags, w, w - Q(flags, 120)  # m04


def check_rigidity():
    verts = [tuple(s * int(j == i) for j in range(4)) for i in range(4) for s in (-1, 1)]
    b4_edges = [(i, j) for i in range(8) for j in range(i) if i // 2 != j // 2]  # m05
    tetra = [
        {2 * i + int(s == 1) for i, s in enumerate(signs)}
        for signs in ((1, 1, 1, 1), (-1, -1, -1, -1), (1, 1, -1, -1), (-1, -1, 1, 1))
    ]
    h20_edges = [(i, j) for i, j in b4_edges if any({i, j} <= cell for cell in tetra)]  # m06

    def rig_rank(edges):
        rows = []
        for i, j in edges:
            row = [(verts[i][d] - verts[j][d]) * (int(h == i) - int(h == j))  # m07
                   for h in range(8) for d in range(4)]
            rows.append(row)
        return int_rank(rows)

    got = (len(b4_edges), rig_rank(b4_edges), len(h20_edges), rig_rank(h20_edges))
    need(got == (24, 22, 20, 19), "rigidity-b4-h20")
    return "PASS rigidity B4=(24,22) H20=(20,19)"


def check_ridges():
    specs = ((0, 0, 5), (2, 2, 2), (2, 3, 1), (2, 4, 0), (3, 3, 0))
    got = []
    for pos, neg, zero in specs:
        n = pos + neg + zero
        top = (1 << n) - 1
        facets = [top ^ (1 << i) for i in range(pos + neg, n)]
        facets += [top ^ maskof((i, j)) for i in range(pos) for j in range(pos, pos + neg)]
        faces = sorted(closure(n, facets), key=popcount)
        dim = {0: -1}
        flags = {0: 1}
        for f in faces[1:]:
            below = [s for s in dim if s != f and (s & f) == s]
            dim[f] = 1 + max(dim[s] for s in below)
            flags[f] = sum(flags[s] for s in below if dim[s] + 1 == dim[f])  # m08
        e = sum(d == 1 for d in dim.values())
        quads = sum(d == 2 and popcount(f) == 4 for f, d in dim.items())
        pyr = sum(dim[f] == 3 and flags[f] == 32 for f in facets)
        bip = sum(dim[f] == 3 and flags[f] == 36 for f in facets)
        g2 = e + quads - 4 * n + 10  # m09
        got.append((flags[top], g2, quads, pyr, bip))
    expected = [
        (120, 0, 0, 0, 0),
        (160, 0, 1, 2, 0),
        (180, 0, 0, 0, 1),
        (192, 0, 0, 0, 0),
        (216, 1, 0, 0, 0),
    ]
    need(got == expected, "ridge-types")
    # Unit-increment flag checks on (n=9, k=6): T=30-2(a+b+c)-3d.
    unit_flags = (
        facet_bills(9, 6, 1, 0, 0, 0, 0)[1],
        facet_bills(9, 6, 0, 0, 0, 0, 0)[1] - 240 + 180,
        facet_bills(9, 6, 0, 0, 1, 0, 0)[1],
        facet_bills(9, 6, 0, 0, 0, 1, 0)[1],
    )
    need(unit_flags == (3520, 3540, 3552, 3456), "ridge-unit-flags")
    return "PASS ridges flags=120,160,180,192,216"


def check_farkas():
    # Affine linear identity verified at 0 and the 4 standard basis vectors.
    pts = [(0, 0, 0, 0)] + [tuple(int(i == j) for j in range(4)) for i in range(4)]
    for e, m, u, v in pts:
        fvec = (16, e, 2 * e + m + u + v - 32, e + 3 * m + 3 * u + 2 * v - 16, 3 * m + 2 * u + v, m)
        g3 = m + u + v - 3 * e + 173  # m10
        rhs = 3677 + 92 * (e - 84) + 16 * (m - 16) + 24 * g3 + 2 * (3 * u - 2 * v)  # m11
        need(5 * (1 + sum(fvec)) == rhs, "farkas-identity")
    branches = []
    for j in range(4):
        lam = min(
            Q(8 + 6 * u + 4 * k, 1 + u + k)
            for u in range(3)
            for k in range(min(j, math.comb(u + 1, 2)) + 1)
        )
        e = 84 + 2 * j  # m12
        branches.append(4 * e - 31 + lam * (3 * e - 173))
    need(branches == [Q(2495, 3), 823, Q(4153, 5), Q(2539, 3)], "farkas-branches")
    need(min(branches) == 823 and Q(3677, 5) > 729, "farkas-min")
    # Unconditional n <= 7 subclass floor via g_3 >= 5 (A'Campo-Neuen).
    sub7 = 4 * 96 - 35 + Q(17, 4) * 94  # m13
    need(sub7 == Q(1497, 2) and sub7 > 729, "uncond-n-le-7")
    # Conditional 9-pair sparse-hyperplane floor via L(P) >= 2^6 * 6! = 46080.
    base = 4 * 96 - 35 + Q((1 << 6) * math.factorial(6), 120)  # m14
    final = base - Q(64, 30)
    need(base == 733 and final == Q(10963, 15) and final > 729, "global-bound")
    return "PASS farkas 3677/5,823,1497/2,10963/15"


def check_local():
    table = {}
    ratios = []
    j_cap = (0, 1, 2, 4, 5, 8, 12)  # m15
    n7_types = {(0, 0, 0, 0), (3, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)}
    for n in range(6, 10):
        hi = math.comb(n - 5, 2)
        for k, q in it.product(range(hi + 1), range(2)):
            for a in (range(3, n - 3) if q else (0,)):
                for z, c, j in it.product(range(4), range(7), range(j_cap[k] + 1)):
                    if q + z + c > hi - k:  # m16
                        continue
                    if n == 6 and (a or z or c or j):
                        continue
                    if n == 7 and (a, z, c, j) not in n7_types:
                        continue
                    if n == 8 and 4 * q + 3 * z + 2 * (c + j) > 8:  # m17
                        continue
                    if n == 9 and (10 * q + 6 * z + 3 * (c + j) > 36 or (q and z > 1)):  # m18
                        continue
                    t, _, w, score = facet_bills(n, k, a, z, c, j, q)
                    if t < 0:
                        continue
                    key = (n, q)
                    table[key] = min(score, table.get(key, score))
                    if n <= 7:
                        w_prime = w + q - Q(a, 3)  # m19
                        ratios.append(w_prime * Q(1, 1 + (n - 6) + k))
    expected = (2, Q(7, 3), Q(31, 15), Q(6, 5), None, Q(1, 2), 0, Q(-1, 30))
    got = tuple(table.get((n, q)) for q in (0, 1) for n in range(6, 10))
    need(got == expected, "local-table")
    need(min(ratios) == Q(17, 4), "local-ratio-17-4")
    need(facet_bills(8, 1, 8, 0, 0, 0, 2)[3] == Q(-2, 3), "local-join-quad")
    for t in range(1, 25):
        need(Q(2, 3) * min(36, 1 << t) <= 8 * t, "local-binary-rank")  # m20
    return "PASS local Zmin=-1/30 W'/mass=17/4 join=-2/3"


def balanced_signs():
    return [tuple(1 if i in pair else -1 for i in range(4)) for pair in it.combinations(range(4), 2)]


def double_line_rows(sa, sb, ts, us):
    return (
        [(s, 0, t * s) for s, t in zip(sa, ts)]
        + [(0, s, u * s) for s, u in zip(sb, us)]
        + [(0, 0, 1)]
    )


def gale_faces_3d(rows):
    n = len(rows)
    facets = set()
    for sz in (3, 4):
        for ids in it.combinations(range(n), sz):
            sub = [rows[i] for i in ids]
            if sz == 3 and bareiss_det(sub):  # m21
                continue
            for cols in it.combinations(range(3), sz - 1):
                cof = [
                    ((-1) ** i) * bareiss_det([[r[col] for col in cols]  # m22
                                               for idx, r in enumerate(sub) if idx != i])
                    for i in range(sz)
                ]
                if any(cof):
                    if all(x > 0 for x in cof) or all(x < 0 for x in cof):  # m23
                        facets.add(((1 << n) - 1) ^ maskof(ids))
                    break
    return facets, closure(n, facets)


def check_double_lines():
    expected_grid = (
        ("-", "9/2", "8/3", "8/3", "7/4", "-"),
        ("9/2", "10/4", "9/4", "9/4", "8/4", "-"),
        ("8/3", "9/4", "8/3", "8/3", "7/2", "-"),
        ("8/3", "9/4", "8/3", "8/3", "7/2", "-"),
        ("7/4", "8/4", "7/2", "7/2", "6/0", "-"),
        ("-", "-", "-", "-", "-", "-"),
    )
    expected_counts = {
        (6, 0): 1, (7, 2): 4, (7, 4): 2, (8, 3): 8,
        (8, 4): 2, (9, 2): 2, (9, 4): 4, (10, 4): 1,
    }
    spacings = (
        ((-113, -5, 0, 83), (2, 100, 101, 197)),
        ((-29, 1, 7, 14), (-50, -3, 12, 91)),
    )
    bal = balanced_signs()
    grid = []
    counts = Counter()
    rejected = 0
    min_z = None

    def chirotope(rr):
        return [sign(bareiss_det(tri)) for tri in it.combinations(rr, 3)]

    for sa, sb in it.product(bal, repeat=2):
        rows = double_line_rows(sa, sb, (0, 1, 2, 3), (0, 1, 2, 3))
        chi0 = chirotope(rows)
        for ts, us in spacings:
            need(chirotope(double_line_rows(sa, sb, ts, us)) == chi0, "double-nonequidistant")
        fs, faces = gale_faces_3d(rows)
        if not (all((1 << i) in faces for i in range(9)) and 15 in faces and 240 in faces):
            grid.append("-")
            rejected += 1
            continue

        def fdim(face):
            return popcount(face) - 4 + int_rank(rows[i] for i in range(9) if not (face & (1 << i)))

        e = sum(fdim(f) == 1 for f in faces)
        quads = [f for f in faces if fdim(f) == 2 and popcount(f) == 4]
        need(set(quads) == {15, 240}, "double-quads")
        na = sum(popcount(f) == 6 for f in fs)
        need(na == sum(any((f & h) == h for h in quads) for f in fs), "double-a-only")
        k = e + len(quads) - 30  # m24
        t, _, _, z = facet_bills(9, k, na, 0, 0, 0, 2)
        need(t == len(fs) - na, "double-simplex-residual")
        need(z == 6 + 2 * k - Q(5 * na, 6), "double-z-formula")
        min_z = z if min_z is None else min(min_z, z)
        grid.append("%d/%d" % (na, k))
        counts[(na, k)] += 1
    got_grid = tuple(tuple(grid[i:i + 6]) for i in range(0, 36, 6))
    need(got_grid == expected_grid, "double-6x6-grid")
    need(dict(counts) == expected_counts, "double-counts")
    need(sum(counts.values()) == 24 and rejected == 12 and min_z == 1, "double-census")
    return "PASS double_lines 24/36 accepted 12 rejected minZ=1"


def check_readout():
    c = (1, 1, -1, -1)
    blk = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, -1))
    reps = [p + (0, 0, 0) for p in blk] + [(0, 0, 0) + p for p in blk] + [(2, 4, 7, 8, 9, 3)]

    def point(idx):
        return tuple(sign(idx) * x for x in reps[abs(idx) - 1])

    seen = set()
    for a, b in it.product(balanced_signs(), repeat=2):
        s = tuple(x * y for x, y in zip(a, c))
        t = tuple(x * y for x, y in zip(b, c))
        wt = {}
        for i, j in it.product(range(4), repeat=2):
            u, v = (1 + i) * s[i], (5 + j) * t[j]
            wt[(u, v)] = a[i] * b[j]
            wt[(-u, -v)] = -a[i] * b[j]  # m25
        forces = {h: [0] * 6 for i in range(1, 10) for h in (i, -i)}
        for (u, v), w in wt.items():
            for d, (pu, pv) in enumerate(zip(point(u), point(v))):
                forces[u][d] += w * (pu - pv)
                forces[v][d] -= w * (pu - pv)  # m26
        need(not any(any(row) for row in forces.values()), "readout-equilibrium")

        def eval_coord(i, j, pm):
            return Q(wt.get((i + 1, j + 5), 0) + pm * wt.get((i + 1, -(j + 5)), 0),  # m27
                     c[i] * c[j])

        key = tuple(eval_coord(i, 0, -1) for i in range(4)) + tuple(eval_coord(0, j, 1) for j in range(4))
        need(key == s + t, "readout-key")
        seen.add(key)
    need(len(seen) == 36, "readout-36")
    return "PASS readout 36/36 balanced distinct"


def specimens_data():
    cube = [(1, a, b) for a, b in it.product((-1, 1), repeat=2)]
    h16 = [p + (0, 0, 0) for p in cube] + [(0, 0, 0) + p for p in cube]
    h18 = [tuple(int(i == j) for j in range(4)) + (sg, 0) for i in range(4) for sg in (-1, 1)]
    h18.append((0, 0, 0, 0, 0, 1))
    q18 = [tuple(5 * x for x in p) for p in h16] + [(1, 2, 4, 2, 4, 3)]  # m28
    mom = [tuple(i ** j for j in range(6)) for i in range(1, 10)]
    return (("H16", h16), ("H18", h18), ("Q18", q18), ("M16", mom[:8]), ("M18", mom))


def poly_facets_and_dims(reps):
    n = len(reps)
    fs = set()
    for ids in it.combinations(range(n), 6):
        bas = [reps[i] for i in ids]
        den = bareiss_det(bas)
        if not den:
            continue
        coords = {}
        for i in range(n):
            if i not in ids:
                coords[i] = [bareiss_det(bas[:j] + [reps[i]] + bas[j + 1:]) for j in range(6)]
        for sg in it.product((-1, 1), repeat=6):
            h = maskof(i + (n if s < 0 else 0) for i, s in zip(ids, sg))
            for i, co in coords.items():
                val = sum(w * s for w, s in zip(co, sg))
                if abs(val) > abs(den):  # m29
                    break
                if abs(val) == abs(den):
                    h |= 1 << (i + (n if val != den else 0))  # m30
            else:
                fs.add(h)
    faces = closure(2 * n, fs)
    top = (1 << (2 * n)) - 1
    need(all((1 << i) in faces for i in range(2 * n)), "poly-extreme")
    dims = {h: int_rank(reps[i % n] for i in ix(h)) - 1 for h in faces if h != top}
    dims[top] = 6
    return fs, dims


def check_q18_same_graph(reps, fs, layers):
    n = len(reps)
    c = (1, -1, -1, 1)
    edges = set(layers[1])
    pts = list(reps) + [tuple(-x for x in p) for p in reps]
    quads = [f for f in layers[2] if popcount(f) == 4]
    t = (len(edges) + len(quads) - 96) // 2
    images = set()

    def neg(h):
        return (h + n) % (2 * n)

    for f in fs:
        if popcount(f) != 8 or sum((g & f) == g for g in quads) != 2:
            continue
        chosen = {i % n: i for i in ix(f)}
        need(set(chosen) == set(range(8)), "q18-shared-supports")
        signs = tuple(1 if chosen[i] < n else -1 for i in range(8))
        wt = {}
        for i, j in it.product(range(4), range(4, 8)):
            u, w = chosen[i], chosen[j]
            e = maskof((u, w))
            opp = maskof((neg(u), neg(w)))
            need(e in edges and opp in edges, "q18-mixed-bars")
            wt[e] = c[i] * c[j - 4] * signs[i] * signs[j]
            wt[opp] = -wt[e]  # m31
        force = [[0] * 6 for _ in pts]
        for e, stress in wt.items():
            x, y = tuple(ix(e))
            for d in range(6):
                delta = stress * (pts[x][d] - pts[y][d])
                force[x][d] += delta
                force[y][d] -= delta  # m32
        need(not any(any(row) for row in force), "q18-force-zero")

        def eval_q18(i, j, mode):
            pos = maskof((i, j))
            opp = maskof((i, neg(j)))
            return Q(wt.get(pos, 0) + mode * wt.get(opp, 0), c[i] * c[j - 4])  # m33

        key = tuple(eval_q18(i, 4, -1) for i in range(4)) + tuple(eval_q18(0, j, 1) for j in range(4, 8))
        need(key == signs and key not in images, "q18-readout-inject")
        images.add(key)
    n9 = sum(popcount(f) == 9 for f in fs)
    need((len(images), t, n9, len(quads)) == (24, 15, 4, 12), "q18-census")


def check_samples(only=None):
    expected = {
        "H16": ((16, 88, 204, 240, 144, 36), 729, 46080),
        "H18": ((18, 88, 200, 240, 146, 36), 729, 46080),
        "Q18": ((18, 114, 308, 412, 268, 68), 1189, 78240),
        "M16": ((16, 106, 348, 580, 464, 142), 1657, 111360),
        "M18": ((18, 128, 436, 746, 614, 194), 2137, 147360),
    }
    for name, reps in specimens_data():
        if only and name != only:
            continue
        p = len(reps)
        if name.startswith("M"):
            dens = [prod_int(i - j for j in range(1, p + 1) if j != i) for i in range(1, p + 1)]
            for h in range(p - 6):
                for col in range(6):
                    val = sum(Q(w[col] * (i ** h), dens[i - 1]) for i, w in enumerate(reps, 1))
                    need(val == 0, "moment-gale-kernel")
        fs, dims = poly_facets_and_dims(reps)
        layers = [[f for f, d in dims.items() if d == j] for j in range(7)]
        fv = tuple(len(layers[j]) for j in range(6))
        s_val = 1 + sum(fv)
        flags = {0: 1}
        prev = [0]
        for layer in layers:
            for f in layer:
                flags[f] = sum(flags[sub] for sub in prev if (sub & f) == sub)
            prev = layer
        total_flags = flags[prev[0]]
        need((fv, s_val, total_flags) == expected[name], "sample-data-" + name)

        def tri_edges(h):
            return (
                sum((e & h) == e for e in layers[1])
                + sum(popcount(q) - 3 for q in layers[2] if (q & h) == q)
            )

        d2 = sum(popcount(f) - 3 for f in layers[2])
        e3 = sum(popcount(f) - 4 for f in layers[3])
        e4 = sum(popcount(f) - 5 for f in layers[4])
        g4 = {r: tri_edges(r) - 4 * popcount(r) + 10 for r in layers[4]}
        g5 = {u: tri_edges(u) - 5 * popcount(u) + 15 for u in fs}
        k4 = sum(g4.values())
        u_sum = sum(popcount(u) - 6 for u in fs)
        v_sum = sum(g5.values())
        rhs = (4 * (fv[1] + d2) - 2 * fv[0] + 1  # m34
               + sum(8 + 6 * (popcount(u) - 6) + 4 * g5[u] for u in fs)
               - 2 * d2 - 2 * e3 - 2 * e4 - 4 * k4)
        need(rhs == s_val, "sample-toric-eq1-" + name)
        g3 = fv[5] + u_sum + v_sum - 3 * (fv[1] + d2) + 13 * fv[0] - 35
        need(g3 >= 5, "sample-cs-g3-" + name)
        if p == 9 and not name.startswith("H"):
            total_w = Q(0)
            for u in fs:
                q_cnt = sum(popcount(x) == 4 and (x & u) == x for x in layers[2])
                a_cnt = b_cnt = c_cnt = d_cnt = 0
                for r in layers[4]:
                    if popcount(r) != 6 or (r & u) != r:
                        continue
                    if any(popcount(y) == 4 and (y & r) == y for y in layers[2]):
                        a_cnt += 1
                    elif any(popcount(y) == 5 and (y & r) == y for y in layers[3]):
                        b_cnt += 1
                    elif g4[r]:
                        d_cnt += 1
                    else:
                        c_cnt += 1
                z_cnt, rem = divmod(b_cnt, 2)
                need(rem == 0, "sample-b-even-" + name)
                _, lf, w_f, _ = facet_bills(popcount(u), g5[u], a_cnt, z_cnt, c_cnt, d_cnt, q_cnt)
                need(lf == flags[u], "sample-facet-flag-" + name)
                total_w += w_f
            need(s_val >= 4 * (fv[1] + d2) - 35 + total_w, "sample-apportion-" + name)
        if name == "Q18":
            need(min(int_rank(reps[i] for i in ids) for ids in it.combinations(range(9), 7)) == 6,
                 "q18-rank7")
            need(any(popcount(r) == 6 and flags[r] == 160 for r in layers[4]), "q18-a-ridge")
            check_q18_same_graph(reps, fs, layers)
    return "PASS samples H16,H18,Q18,M16,M18 Q18=(24,15,4,12)"


GROUPS = (
    ("rigidity", check_rigidity),
    ("ridges", check_ridges),
    ("farkas", check_farkas),
    ("local", check_local),
    ("double", check_double_lines),
    ("readout", check_readout),
    ("sample", check_samples),
)


MUTANTS = (
    ("m01", "local", "4 * (n - 6)", "3 * (n - 6)", "local-table"),
    ("m02", "ridges", "160 * a", "159 * a", "ridge-unit-flags"),
    ("m03", "local", "Q(3 * a, 2)", "Q(2 * a, 2)", "local-table"),
    ("m04", "local", "Q(flags, 120)", "Q(flags, 119)", "local-table"),
    ("m05", "rigidity", "i // 2 != j // 2", "i // 2 == j // 2", "rigidity-b4-h20"),
    ("m06", "rigidity", "any({i, j} <= cell", "all({i, j} <= cell", "rigidity-b4-h20"),
    ("m07", "rigidity", "verts[i][d] - verts[j][d]", "verts[i][d] + verts[j][d]", "rigidity-b4-h20"),
    ("m08", "ridges", "dim[s] + 1 == dim[f]", "dim[s] == dim[f]", "ridge-types"),
    ("m09", "ridges", "e + quads - 4 * n + 10", "e - 4 * n + 10", "ridge-types"),
    ("m10", "farkas", "3 * e + 173", "3 * e + 172", "farkas-identity"),
    ("m11", "farkas", "92 * (e - 84)", "91 * (e - 84)", "farkas-identity"),
    ("m12", "farkas", "84 + 2 * j", "84 + j", "farkas-branches"),
    ("m13", "farkas", "Q(17, 4) * 94", "Q(17, 4) * 93", "uncond-n-le-7"),
    ("m14", "farkas", "4 * 96 - 35 +", "4 * 96 - 34 +", "global-bound"),
    ("m15", "local", "(0, 1, 2, 4, 5, 8, 12)", "(0, 2, 2, 4, 5, 8, 12)", "local-table"),
    ("m16", "local", "q + z + c > hi - k", "q + z + c > hi", "local-ratio-17-4"),
    ("m17", "local", "4 * q + 3 * z + 2 * (c + j) > 8", "4 * q + 3 * z + 2 * (c + j) > 9", "local-table"),
    ("m18", "local", "q and z > 1", "q and z > 2", "local-table"),
    ("m19", "local", "Q(a, 3)", "Q(a, 2)", "local-ratio-17-4"),
    ("m20", "local", "min(36, 1 << t)", "(1 << t)", "local-binary-rank"),
    ("m21", "double", "if sz == 3 and bareiss_det(sub):", "if sz == 3:", "double-6x6-grid"),
    ("m22", "double", "((-1) ** i) * bareiss_det", "(1 ** i) * bareiss_det", "double-6x6-grid"),
    ("m23", "double", "or all(x < 0 for x in cof):", "or all(x > 0 for x in cof):", "double-6x6-grid"),
    ("m24", "double", "k = e + len(quads) - 30", "k = e - 30", "double-simplex-residual"),
    ("m25", "readout", "wt[(-u, -v)] = -a[i] * b[j]", "wt[(-u, -v)] = a[i] * b[j]", "readout-key"),
    ("m26", "readout", "w * (pu - pv)", "(w * w) * (pu - pv)", "readout-equilibrium"),
    ("m27", "readout", "+ pm * wt.get", "- pm * wt.get", "readout-key"),
    ("m28", "sample:Q18", "5 * x for x in p", "x for x in p", "sample-data-Q18"),
    ("m29", "sample:H16", "if abs(val) > abs(den):", "if abs(val) >= abs(den):", "poly-extreme"),
    ("m30", "sample:M16", "if val != den else", "if val == den else", "sample-data-M16"),
    ("m31", "sample:Q18", "wt[opp] = -wt[e]", "wt[opp] = wt[e]", "q18-readout-inject"),
    ("m32", "sample:Q18", "force[y][d] -= delta", "force[y][d] += delta", "q18-force-zero"),
    ("m33", "sample:Q18", "+ mode * wt.get(opp, 0)", "- mode * wt.get(opp, 0)", "q18-readout-inject"),
    ("m34", "sample:H16", "- 2 * fv[0] + 1", "- 2 * fv[0]", "sample-toric-eq1-H16"),
)


def check_hygiene(raw):
    lf = bytes([10])
    cr = bytes([13])
    need(not raw.startswith(b"#!"), "no-shebang")
    need(raw.isascii() and cr not in raw and raw.endswith(lf), "ascii-lf")
    need(max(map(len, raw.splitlines())) <= 115, "line-width")
    banned = (
        bytes([102, 108, 111, 97, 116]),
        bytes([97, 115, 115, 101, 114, 116]),
        bytes([119, 114, 105, 116, 101, 95, 116, 101, 120, 116]),
    )
    for tok in banned:
        need(tok not in raw, "banned-token")
    tree = ast.parse(raw.decode("ascii"), feature_version=(3, 9))
    allowed = (int, str, bytes, bool, type(None))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Assert, ast.Div)), "banned-ast")
        if isinstance(node, ast.Constant):
            need(type(node.value) in allowed, "const-type")


def run_both_modes(script_path, extra_args):
    outcomes = []
    for opt in ([], ["-O"]):
        cmd = [sys.executable, "-B", "-S"] + opt + [os.fspath(script_path)] + extra_args
        cp = subprocess.run(cmd, capture_output=True, check=False, timeout=60)
        outcomes.append((cp.returncode, cp.stdout, cp.stderr))
    need(outcomes[0] == outcomes[1], "mode-parity")
    return outcomes[0]


def execute_leaf():
    for _, fn in GROUPS:
        print(fn())


def execute_one(spec):
    group, _, arg = spec.partition(":")
    fn_map = dict(GROUPS)
    need(group in fn_map, "unknown-group")
    out = check_samples(arg) if group == "sample" and arg else fn_map[group]()
    print(out)


def run_harness():
    here = Path(__file__)
    raw = here.read_bytes()
    check_hygiene(raw)
    lines = raw.decode("ascii").splitlines()
    rc, out, err = run_both_modes(here, ["--leaf"])
    expected_lines = [
        b"PASS rigidity B4=(24,22) H20=(20,19)",
        b"PASS ridges flags=120,160,180,192,216",
        b"PASS farkas 3677/5,823,1497/2,10963/15",
        b"PASS local Zmin=-1/30 W'/mass=17/4 join=-2/3",
        b"PASS double_lines 24/36 accepted 12 rejected minZ=1",
        b"PASS readout 36/36 balanced distinct",
        b"PASS samples H16,H18,Q18,M16,M18 Q18=(24,15,4,12)",
        b"",
    ]
    expected_out = bytes([10]).join(expected_lines)
    need((rc, out, err) == (0, expected_out, b""), "baseline")
    with tempfile.TemporaryDirectory(prefix="kalai-d6-") as tmp:
        for mid, group, old, new, tag in MUTANTS:
            mut_lines = lines.copy()
            hits = [idx for idx, line in enumerate(mut_lines) if line.endswith("  # " + mid)]
            need(len(hits) == 1 and old in mut_lines[hits[0]], "site-" + mid)
            mut_lines[hits[0]] = mut_lines[hits[0]].replace(old, new, 1)
            src_text = chr(10).join(mut_lines) + chr(10)
            ast.parse(src_text, feature_version=(3, 9))
            target = Path(tmp).joinpath(mid + ".py")
            target.write_bytes(src_text.encode("ascii"))
            mrc, mout, merr = run_both_modes(target, ["--one", group])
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
        elif len(sys.argv) == 3 and sys.argv[1] == "--one":
            execute_one(sys.argv[2])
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
