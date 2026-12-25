"""Exact verifier for Guo arXiv 2612.33821v1 Seifert faithful real linearity theorems."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import itertools as it
import os
import pathlib
import subprocess
import sys
import tempfile


def check(cond, tag):
    if not cond:
        raise ValueError("CHECK:" + tag)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def pair(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def rig_idx(spec):
    return pair(spec, spec) - pow(sum(spec[0]), 2)


def is_self_conj(spec, sg):
    shift = 1 if sg == -1 else 0
    return all(
        all(row[j] == row[(-j - shift) % len(row)] for j in range(len(row)))
        for row in spec
    )


@lru_cache(None)
def gen_rows(m, d, sg):
    out = []
    modv = m if sg == 1 else 2 * m
    for inds in it.combinations_with_replacement(range(m), d):
        total = sum(inds) if sg == 1 else (2 * sum(inds) + d)
        if total % modv != 0:
            continue
        row = tuple(inds.count(i) for i in range(m))
        if d > 1 and max(row) == d:
            continue
        out.append(row)
    return tuple(out)


@lru_cache(None)
def gen_specs(sg, d):
    if sg == -1 and (d % 2 != 0):
        return ()
    return tuple(
        s for s in it.product(*(gen_rows(m, d, sg) for m in (2, 3, 7)))
        if rig_idx(s) <= 2 and (sg == -1 or d == 1 or sum(r[0] for r in s) <= d)
    )


def make_spec(mults):
    return tuple(tuple(seq.count(j) for j in range(n)) for seq, n in zip(mults, (2, 3, 7)))


ONE_S = make_spec(((0,), (0,), (0,)))
W3_S = make_spec(((0, 1, 1), (0, 1, 2), (1, 2, 4)))
W3B_S = make_spec(((0, 1, 1), (0, 1, 2), (3, 5, 6)))
V6_S = make_spec(((0, 0, 1, 1, 1, 1), (0, 0, 1, 1, 2, 2), tuple(range(1, 7))))
M7_S = make_spec(((0, 0, 0, 1, 1, 1, 1), (0, 1, 1, 1, 2, 2, 2), tuple(range(7))))
SYM3_S = make_spec(((0, 0, 1, 1), (0, 1, 1, 2), (1, 2, 4, 5)))


def weil_upper(a, b):
    same_bonus = 2 if a == b else 0
    return sum(a[0]) * sum(b[0]) - pair(a, b) + same_bonus


def real_options(sg, d):
    for s in gen_specs(sg, d):
        if is_self_conj(s, sg):
            yield s
    if d % 2 == 0:
        half = divmod(d, 2)[0]
        if half > 1:
            for s in gen_specs(sg, half):
                yield s


def check_spectrum():
    counts_pos = tuple(
        (len(gen_specs(1, d)), sum(1 for s in gen_specs(1, d) if is_self_conj(s, 1)))
        for d in range(1, 10)
    )
    counts_neg = tuple(
        (len(gen_specs(-1, d)), sum(1 for s in gen_specs(-1, d) if is_self_conj(s, -1)))
        for d in range(1, 10)
    )
    check(
        counts_pos == ((1, 1), (0, 0), (5, 3), (3, 3), (3, 3), (2, 2), (2, 2), (16, 4), (11, 3)),
        "POS_TABLE",
    )
    check(
        counts_neg == ((0, 0), (3, 3), (0, 0), (5, 3), (0, 0), (16, 4), (0, 0), (17, 5), (0, 0)),
        "NEG_TABLE",
    )
    split_nu1 = make_spec(((0, 1), (0, 2), (0, 6)))
    neg_hits = []
    pos_hits = []
    for sg in (1, -1):
        for p in range(1, 5):
            for q in range(1, 10 - 2 * p):
                for a, b in it.product(real_options(sg, p), real_options(sg, q)):
                    if sg == -1 and a != split_nu1:
                        continue
                    if weil_upper(a, b) > 0:
                        if sg == 1:
                            pos_hits.append((p, q, a, b))
                        else:
                            neg_hits.append((p, q, a, b))
    check(
        set(pos_hits) == {(1, 6, ONE_S, W3_S), (1, 6, ONE_S, W3B_S), (1, 6, ONE_S, V6_S), (1, 7, ONE_S, M7_S)},
        "POS_HITS",
    )
    check(set(neg_hits) == {(2, 4, split_nu1, SYM3_S)}, "NEG_HITS")
    check([dot(x, y) for x, y in zip(W3_S, V6_S)] == [10, 6, 3] and weil_upper(W3_S, V6_S) == -1, "WEIL_V6")
    check(all(rig_idx(s) == 2 for s in (W3_S, W3B_S, M7_S, SYM3_S)), "RIGID_IDX")

    def sym_cube(n, nu):
        exps = [(w * nu) % (2 * n) for w in (-3, -1, 1, 3)]
        return tuple(exps.count(2 * j + 1) for j in range(n))

    check(tuple(sym_cube(n, nu) for n, nu in ((2, 1), (3, 1), (7, 3))) == SYM3_S, "SYM3_SPEC")

    def poly_f(t):
        return pow(t, 3) - pow(t, 2) - 2 * t + 1

    def poly_q(v):
        return pow(v, 3) + 2 * pow(v, 2) - 8 * v - 8

    for k in range(-4, 5):
        tk = Fraction(k, 3)
        check(poly_q(-2 * tk) == -8 * poly_f(tk), "V_EQ_NEG2T")

    intervals = (
        (Fraction(-5, 4), Fraction(-6, 5)),
        (Fraction(2, 5), Fraction(1, 2)),
        (Fraction(9, 5), Fraction(19, 10)),
    )
    check(all(poly_f(a) * poly_f(b) < 0 for a, b in intervals), "COS_ROOTS")
    check(max(max(a * a, b * b) for a, b in intervals[:2]) < 3 < pow(intervals[2][0], 2), "REAL_QUAT_TYPE")
    return len(pos_hits), len(neg_hits)


def perm_comp(g, h):
    return tuple(g[i] for i in h)


def perm_inv(g):
    out = [0] * len(g)
    for i, j in enumerate(g):
        out[j] = i
    return tuple(out)


def perm_pow(g, k):
    out = tuple(range(len(g)))
    for _ in range(k):
        out = perm_comp(out, g)
    return out


def perm_order(g):
    ident_p = tuple(range(len(g)))
    cur = g
    ordv = 1
    while cur != ident_p:
        cur = perm_comp(cur, g)
        ordv += 1
    return ordv


def psl_gens(q):
    def fadd(a, b):
        return (a + b) % 7 if q == 7 else (a ^ b)

    def fmul(a, b):
        if q == 7:
            return (a * b) % 7
        res = 0
        aa, bb = a, b
        while bb:
            if bb & 1:
                res ^= aa
            aa <<= 1
            if aa & 8:
                aa ^= 11
            bb >>= 1
        return res

    def fdiv(a, b):
        if b == 0:
            return q
        return next(r for r in range(q) if fmul(r, b) == a)

    def mob(a, b, c, d):
        return tuple(fdiv(fadd(fmul(a, i), b), fadd(fmul(c, i), d)) for i in range(q)) + (fdiv(a, c),)

    if q == 7:
        return mob(0, 6, 1, 0), mob(0, 6, 1, 1)
    return mob(1, 2, 0, 1), mob(0, 1, 1, 1)


def zu_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def zu_mul(a, b):
    x, y = a
    z, w = b
    return x * z - 2 * y * w, x * w + y * z - y * w


def zu_scale(n, a):
    return n * a[0], n * a[1]


def zu_sum(items):
    acc = (0, 0)
    for itm in items:
        acc = zu_add(acc, itm)
    return acc


def zu_conj(a):
    return a[0] - a[1], -a[1]


def check_psl(q):
    x, y = psl_gens(q)
    z = perm_inv(perm_comp(x, y))
    e = perm_pow(x, 0)
    check([perm_order(g) for g in (x, y, z)] == [2, 3, 7], "PSL_REL")
    grp = [e]
    seen = {e}
    for g in grp:
        for h in (x, y):
            t = perm_comp(g, h)
            if t not in seen:
                seen.add(t)
                grp.append(t)
    exp_ords = {1: 1, 2: 21, 3: 56, 4: 42, 7: 48} if q == 7 else {1: 1, 2: 63, 3: 56, 7: 216, 9: 168}
    check(Counter(map(perm_order, grp)) == exp_ords, "PSL_ORDERS")
    invs = {g: perm_inv(g) for g in grp}
    classes = []
    tag = {}
    for g in grp:
        if g in tag:
            continue
        cls = {perm_comp(perm_comp(h, g), invs[h]) for h in grp}
        for t in cls:
            tag[t] = len(classes)
        classes.append(tuple(sorted(cls)))
    exp_cls = [1, 21, 24, 24, 42, 56] if q == 7 else [1, 56, 56, 56, 56, 63, 72, 72, 72]
    check(sorted(map(len, classes)) == exp_cls, "PSL_CLASSES")

    def chi(g):
        n = perm_order(g)
        if q == 7:
            if n == 7:
                return (0, 1) if tag[g] == tag[z] else (-1, -1)
            return ({1: 3, 2: -1, 3: 0, 4: 1}[n], 0)
        return ({1: 7, 2: -1, 3: -2, 7: 0, 9: 1}[n], 0)

    vals = {g: chi(g) for g in grp}
    deg = vals[e][0]
    eqs = 0
    for c_t in classes:
        s_el = c_t[0]
        for c_c in classes:
            lhs = zu_scale(deg, zu_sum(vals[perm_comp(invs[g], s_el)] for g in c_c))
            rhs = zu_scale(len(c_c), zu_mul(vals[invs[c_c[0]]], vals[s_el]))
            check(lhs == rhs, "PSL_CENTRE")
            eqs += 1
    check(eqs == (36 if q == 7 else 81), "PSL_EQ_COUNT")
    check(zu_sum(zu_mul(zu_conj(v), v) for v in vals.values()) == (len(grp), 0), "PSL_NORM")
    fs = zu_sum(vals[perm_comp(g, g)] for g in grp)
    check(fs == ((0, 0) if q == 7 else (len(grp), 0)), "PSL_FS")
    check(sum(1 for v in vals.values() if v == (deg, 0)) == 1, "PSL_FAITHFUL")

    target_spec = W3_S if q == 7 else M7_S
    for n, g, row in zip((2, 3, 7), (x, y, z), target_spec):
        for k in range(n):
            coeffs = [0] * n
            for j, mult in enumerate(row):
                coeffs[(j * k) % n] += mult
            a, b = vals[perm_pow(g, k)]
            coeffs[0] -= a
            if n == 7:
                for j in (1, 2, 4):
                    coeffs[j] -= b
            else:
                check(b == 0, "PSL_CYCLIC")
            check(len(set(coeffs)) == 1, "PSL_CYCLIC")
    return len(grp), len(classes), eqs, fs[0]


def mat_ident(n):
    return tuple(tuple(1 if i == j else 0 for j in range(n)) for i in range(n))


def mat_mul(a, b):
    return tuple(tuple(dot(r, c) for c in zip(*b)) for r in a)


def mat_pow(a, n):
    out = mat_ident(len(a))
    for _ in range(n):
        out = mat_mul(out, a)
    return out


def mat_det(a):
    if len(a) == 0:
        return 1
    return sum(
        pow(-1, j) * v * mat_det(tuple(r[:j] + r[j + 1:] for r in a[1:]))
        for j, v in enumerate(a[0])
    )


def mat_vec(a, v):
    return tuple(dot(r, v) for r in a)


def vec_mat(v, a):
    return tuple(dot(v, c) for c in zip(*a))


def vec_sub(v, w):
    return tuple(x - y for x, y in zip(v, w))


def inv2(a):
    (x, y), (z, w) = a
    dv = mat_det(a)
    return tuple(tuple(Fraction(t, dv) for t in r) for r in ((w, -y), (-z, x)))


def adj_sl2(a):
    basis = (((1, 0), (0, -1)), ((0, 1), (0, 0)), ((0, 0), (1, 0)))
    cols = []
    ai = inv2(a)
    for bv in basis:
        m = mat_mul(mat_mul(a, bv), ai)
        cols.append((m[0][0], m[0][1], m[1][0]))
    return tuple(zip(*cols))


def check_flag():
    rel = ((2, 0, 0, 1), (0, 3, 0, -1), (0, 0, 7, -1), (1, 1, 1, 0))
    check(abs(mat_det(rel)) == 1, "PERFECT_DET")

    def partitions(n, upper):
        if n == 0:
            yield ()
            return
        for j in range(1, min(n, upper) + 1):
            for rest in partitions(n - j, j):
                yield (j,) + rest

    trials = 0
    for d in range(1, 10):
        for part in partitions(d, d):
            if max(part) < 2:
                continue
            survivors = {(i, j) for i, ell in enumerate(part) for j in range(ell) if j + 2 >= ell}
            edges = {(i, j): (i, j - 1) for i, j in survivors if (i, j - 1) in survivors}
            rk = len(set(edges.values()))
            ker_dim = len(survivors) - rk
            check(rk > 0 and all(v not in edges for v in edges.values()), "FLAG_N2")
            check(rk == sum(1 for ell in part if ell > 1) and ker_dim - rk == part.count(1), "FLAG_RANK")
            trials += 1
    check(trials == 87, "JORDAN_COUNT")

    def pack3(a, d, b, c, e):
        z = (0, 0)
        top = tuple(a[i] + b[i] + c[i] for i in range(2))
        mid = tuple(z + d[i] + e[i] for i in range(2))
        bot = tuple(z + z + a[i] for i in range(2))
        return top + mid + bot

    a = ((1, 1), (0, 1))
    d = ((1, 0), (2, 1))
    b = ((2, 3), (1, 1))
    c = ((0, 1), (-1, 0))
    u = pack3(a, d, b, c, d)
    v = pack3(d, a, c, b, a)
    uv = mat_mul(u, v)

    def tr_block(w):
        hblk = tuple(r[:2] for r in w[:2])
        cblk = tuple(r[4:] for r in w[:2])
        tmat = mat_mul(cblk, inv2(hblk))
        return tmat[0][0] + tmat[1][1]

    cross_term = mat_mul(mat_mul(b, a), inv2(mat_mul(a, d)))
    check(tr_block(uv) - tr_block(u) - tr_block(v) == cross_term[0][0] + cross_term[1][1], "TRACE_CUP")
    return trials


def check_topology():
    id3 = mat_ident(3)
    flip = ((1, 0), (0, -1))
    a0 = ((2, 1), (1, 1))
    kform = ((2, 0, 0), (0, 0, 1), (0, 1, 0))
    for mat in (flip, a0, mat_mul(flip, a0)):
        dmat = adj_sl2(mat)
        check(mat_det(dmat) == 1 and mat_mul(mat_mul(tuple(zip(*dmat)), kform), dmat) == kform, "AD_KILLING")

    row = (1, -2, 3)
    col = (3, 1, 2)

    def block5(eps, dmat, top_val):
        bvec = vec_sub(vec_mat(row, dmat), tuple(eps * i for i in row))
        evec = vec_sub(col, mat_vec(dmat, col))
        r0 = ((eps,) + bvec + (top_val - dot(bvec, col),),)
        rmid = tuple((0,) + r + (s,) for r, s in zip(dmat, evec))
        rlast = ((0, 0, 0, 0, 1),)
        return r0 + rmid + rlast

    g = adj_sl2(flip)
    h = adj_sl2(a0)
    check(mat_mul(block5(-1, g, 4), block5(1, h, 7)) == block5(-1, mat_mul(g, h), 4 - 7), "TWIST_LAW")
    check(mat_mul(block5(1, h, 7), block5(-1, g, 4)) == block5(-1, mat_mul(h, g), 7 + 4), "TWIST_MIX")

    cone_tests = 0
    for m, lmat in (
        (2, ((0, -1), (1, 0))),
        (3, ((0, -1), (1, 1))),
        (4, ((1, -1), (1, 1))),
        (6, ((0, -1), (3, 3))),
    ):
        rmat = adj_sl2(lmat)
        check(mat_pow(rmat, m) == id3 and all(mat_pow(rmat, k) != id3 for k in range(1, m)), "CONE_ORDER")
        for p in (-3, -1, 1, 2):
            check(mat_pow(block5(1, rmat, Fraction(p, m)), m) == block5(1, id3, p), "CONE_POWER")
            cone_tests += 1

    for k, ms in ((1, (2, 3)), (2, (2,)), (3, ())):
        chi = 2 - k - sum(1 - Fraction(1, m) for m in ms)
        dim = 3 * k - 6 + 2 * len(ms)
        check(chi < 0 and dim == {1: 1, 2: 2, 3: 3}[k], "DECK_DIM")
    return cone_tests


SECTIONS = {
    "flag": check_flag,
    "spec": check_spectrum,
    "psl7": lambda: check_psl(7),
    "psl8": lambda: check_psl(8),
    "top": check_topology,
}


MUTANTS = (
    ("perf_sign", "flag", "PERFECT_DET", "(0, 0, 7, -1)", "(0, 0, 7, 1)"),
    ("flag_quot", "flag", "FLAG_N2", "if j + 2 >= ell", "if j + 1 >= ell"),
    ("trace_inv", "flag", "TRACE_CUP", "inv2(mat_mul(a, d))", "mat_mul(a, d)"),
    ("pos_budget", "spec", "POS_HITS", "range(1, 10 - 2 * p)", "range(1, 9 - 2 * p)"),
    ("neg_hit", "spec", "NEG_HITS", "(2, 4, split_nu1, SYM3_S)", "(2, 4, split_nu1, V6_S)"),
    ("weil_v6", "spec", "WEIL_V6", "[10, 6, 3]", "[10, 6, 2]"),
    ("sym3_nu", "spec", "SYM3_SPEC", "(7, 3))) == SYM3_S", "(7, 1))) == SYM3_S"),
    ("cos_iso", "spec", "COS_ROOTS", "(Fraction(2, 5), Fraction(1, 2))", "(Fraction(1, 2), Fraction(3, 5))"),
    ("v_neg2t", "spec", "V_EQ_NEG2T", "poly_q(-2 * tk)", "poly_q(2 * tk)"),
    ("psl7_cent", "psl7", "PSL_CENTRE", "vals[invs[c_c[0]]]", "vals[c_c[0]]"),
    ("psl7_cnt", "psl7", "PSL_EQ_COUNT", "eqs += 1", "eqs += 2"),
    ("psl8_chi", "psl8", "PSL_CENTRE", "3: -2, 7: 0", "3: -1, 7: 0"),
    ("psl8_gen", "psl8", "PSL_REL", "mob(1, 2, 0, 1)", "mob(1, 1, 0, 1)"),
    ("psl8_fs", "psl8", "PSL_FS", "vals[perm_comp(g, g)] for g in grp", "vals[g] for g in grp"),
    ("psl7_cyc", "psl7", "PSL_CYCLIC", "for j in (1, 2, 4):", "for j in (3, 5, 6):"),
    ("twist_sgn", "top", "TWIST_LAW", "4 - 7", "4 + 7"),
    ("twist_dot", "top", "TWIST_LAW", "top_val - dot(bvec, col)", "top_val + dot(bvec, col)"),
    ("cone_den", "top", "CONE_POWER", "Fraction(p, m)", "Fraction(p, m + 1)"),
    ("deck_dim", "top", "DECK_DIM", "3 * k - 6 + 2 * len(ms)", "3 * k - 5 + 2 * len(ms)"),
)


def run_mutants():
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    sep = chr(10) + "MUTANTS = ("
    head, tail_src = src.split(sep, 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for idx, (name, sec, expected, old, new) in enumerate(MUTANTS, 1):
            check(head.count(old) == 1 and old != new, "ANCHOR_" + name)
            mp = pathlib.Path(td).joinpath("mut_" + str(idx) + ".py")
            mp.write_bytes((head.replace(old, new, 1) + sep + tail_src).encode("ascii"))
            proc = subprocess.run(
                [sys.executable] + flags + [os.fspath(mp), "--part", sec],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=90,
            )
            marker = ("ValueError: CHECK:" + expected).encode("ascii")
            check(proc.returncode != 0 and marker in proc.stderr, "SURVIVOR_" + name)
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == "--part":
        SECTIONS[sys.argv[2]]()
        return 0
    check(len(sys.argv) == 1, "CLI_USAGE")
    jordan_n = check_flag()
    pos_n, neg_n = check_spectrum()
    p7 = check_psl(7)
    p8 = check_psl(8)
    cones_n = check_topology()
    killed = run_mutants()
    print("GUO_2612_33821_SEIFERT_LINEARITY_VERIFIED")
    print("jordan_patterns=%d pos_hits=%d neg_hits=%d weil_v6=-1" % (jordan_n, pos_n, neg_n))
    print("psl7_order=%d classes=%d eqs=%d fs=%d" % p7)
    print("psl8_order=%d classes=%d eqs=%d fs=%d" % p8)
    print("twisted_blocks=ok cone_powers=%d deck_bounds=1_2_3" % cones_n)
    print("mutants_killed=%d_of_%d" % (killed, len(MUTANTS)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
