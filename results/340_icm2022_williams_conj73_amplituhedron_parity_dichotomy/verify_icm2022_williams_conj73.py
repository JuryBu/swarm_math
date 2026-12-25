"""Independent exact-integer verifier for Williams ICM 2022 Conj 7.3 amplituhedron parity dichotomy."""
from collections import deque
from functools import lru_cache
from itertools import combinations as comb
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("FAIL:" + tag)


def iprod(vals):
    out = 1
    for v in vals:
        out *= v
    return out


def popcnt(bits):
    return bin(bits).count("1")


def determinant(rows):
    a = [list(r) for r in rows]
    n = len(a)
    sg = 1
    pr = 1
    for i in range(n - 1):
        piv = None
        for v in range(i, n):
            if a[v][i] != 0:
                piv = v
                break
        if piv is None:
            return 0
        if i != piv:
            a[i], a[piv] = a[piv], a[i]
            sg = -sg
        for j in range(i + 1, n):
            for col in range(i + 1, n):
                h = a[j][col] * a[i][i] - a[j][i] * a[i][col]
                q, rem = divmod(h, pr)
                require(rem == 0, "bareiss_exact")
                a[j][col] = q
        pr = a[i][i]
    return sg * a[-1][-1]


def minor(mat, cols):
    return determinant([[row[j] for j in cols] for row in mat])


def sgn(x):
    return (1 if x > 0 else 0) - (1 if x < 0 else 0)


def inv_count(iset, jset):
    return sum(1 for x in iset for y in jset if x < y)


def vand_prod(vals):
    return iprod(y - x for x, y in comb(vals, 2))


def witness_family(k, m):
    n = k + m + 2
    iset = (2,) + tuple(range(4, m + 3))
    sset = (1,) + tuple(range(4, n + 1))
    cmat = [[pow(b + 1, a) for b in range(k + m)] for a in range(k)]
    zmat = [[pow(x, b) for b in range(k + m)] for x in range(1, n + 1)]
    for jcols in comb(range(k + m), k):
        require(minor(cmat, jcols) > 0, "c_pos")
    for hrows in comb(range(n), k + m):
        require(determinant([zmat[x] for x in hrows]) == vand_prod(hrows) > 0, "z_pos")
    aval = 0
    bval = 0
    rem_pool = sorted(set(sset) - set(iset))
    for jtup in comb(rem_pool, k):
        zdet = determinant([zmat[j - 1] for j in jtup + iset])
        cmin = minor(cmat, [sset.index(x) for x in jtup])
        exp_z = pow(-1, inv_count(iset, jtup)) * vand_prod(sorted(jtup + iset))
        require(zdet == exp_z, "cross_det")
        if 1 in jtup:
            aval += abs(zdet) * cmin
        else:
            bval += abs(zdet) * cmin
    vals = []
    for pval, qval in ((bval, 2 * aval), (bval, aval), (2 * bval, aval)):
        ymat = [
            [
                sum(val * (pval if x == 1 else qval) * zmat[x - 1][j] for x, val in zip(sset, row))
                for j in range(k + m)
            ]
            for row in cmat
        ]
        detv = determinant(ymat + [zmat[x - 1] for x in iset])
        vals.append(detv)
        exp_v = pow(-1, k - 1) * (pval * aval - qval * bval) * pow(qval, k - 1)
        require(detv == exp_v, "oriented_direct")
    require(sgn(vals[0]) == pow(-1, k) and vals[1] == 0 and sgn(vals[2]) == pow(-1, k - 1), "odd_signs")
    return (aval, bval, tuple(vals))


def check_minimal_and_kernel():
    iset = (2, 4, 5)
    sset = (1, 4, 5, 6)
    srows = [[pow(x, b) for b in range(4)] for x in sset]
    irows = [[pow(x, b) for b in range(4)] for x in iset]
    mvals = []
    for tval in (1, 2, 4):
        yrow = [sum(z[j] * c for c, z in zip((tval, 3, 3, 3), srows)) for j in range(4)]
        mvals.append(determinant([yrow] + irows))
    require(mvals == [-72, 0, 144], "minimal_mutable")
    for j in range(4):
        yvec = [1 if i == j else 0 for i in range(4)]

        def pval(a):
            return determinant([yvec] + [[pow(x, b) for b in range(4)] for x in (a, 4, 5)])

        require(pval(1) - 4 * pval(2) + 6 * pval(3) == 0, "spec_kernel")
    frows = [[pow(x, b) for b in range(4)] for x in (2, 3, 4)]
    fvals = []
    for tval in (1, 15, 20):
        yrow = [sum(z[j] * c for c, z in zip((tval, 3, 3, 3), srows)) for j in range(4)]
        fvals.append(determinant([yrow] + frows))
    require(fvals == [-168, 0, 60], "frozen_witness")
    return (tuple(mvals), tuple(fvals))


def to_mask(xs):
    return sum(1 << x for x in xs)


def mask_coords(bits):
    return tuple(i for i in range(bits.bit_length()) if (bits >> i) & 1)


def cyclic_intervals(smask, m):
    t = mask_coords(smask)
    u = t + t
    return tuple(to_mask(u[i:i + m]) for i in range(len(t)))


@lru_cache(None)
def weak_sep(imask, fmask):
    seq = [1 if (imask & (1 << j)) else 0 for j in mask_coords(imask ^ fmask)]
    return sum(1 for x, y in zip(seq, seq[1:] + seq[:1]) if x != y) <= 2


def single_gap(imask, umask):
    m = popcnt(imask)
    gaps = set()
    for u in mask_coords(umask):
        below = popcnt(imask & ((1 << u) - 1))
        gaps.add(divmod(below, m)[1])
    return len(gaps) <= 1


def sign_set(imask, umask, k):
    icoords = mask_coords(imask)
    return {pow(-1, inv_count(icoords, jtup)) for jtup in comb(mask_coords(umask), k)}


def odd_straddle(imask, umask):
    ic = mask_coords(imask)
    uc = mask_coords(umask)
    return bool((popcnt(imask) & 1) and min(uc) < min(ic) and max(uc) > max(ic))


def check_table(m, k, n):
    full = (1 << n) - 1
    frozen = set(cyclic_intervals(full, m))
    all_i = [to_mask(x) for x in comb(range(n), m)]
    compat = 0
    changers = 0
    mut_changers = 0
    for stup in comb(range(n), k + m):
        smask = to_mask(stup)
        facets = cyclic_intervals(smask, m)
        for imask in all_i:
            if (imask & smask) == imask:
                continue
            umask = smask & (~imask)
            w_ok = all(weak_sep(imask, fmask) for fmask in facets)
            require(w_ok == single_gap(imask, umask), "single_gap_iff")
            if not w_ok:
                continue
            ch = len(sign_set(imask, umask, k)) > 1
            require(ch == odd_straddle(imask, umask), "parity_iff")
            compat += 1
            if ch:
                changers += 1
                if imask not in frozen:
                    mut_changers += 1
    return (compat, changers, mut_changers)


def check_e6_complex():
    k = 4
    n = 7
    d = 3
    rect = [(r, c) for r in range(1, k) for c in range(1, d)]
    rect += [(r, c) for r in range(1, k + 1) for c in range(1, d + 1) if r == k or c == d] + [(0, 0)]

    def rlabel(r, c):
        return tuple(range(1, k - r + 1)) + tuple(range(k - r + c + 1, k + c + 1))

    init_labels = [rlabel(r, c) for r, c in rect]
    xs = [1, 2, 5, 10, 18, 32, 53]
    ws = [7, 11, 13, 17, 19, 23, 29]

    def eval_pl(jset):
        return vand_prod([xs[j - 1] for j in jset]) * iprod(ws[j - 1] for j in jset)

    pl_map = {eval_pl(jset): jset for jset in comb(range(1, n + 1), k)}
    require(len(pl_map) == 35, "distinct_plucker")
    bmat = [[0] * 6 for _ in range(13)]
    for i, (r, c) in enumerate(rect):
        nbrs = [(1, 1)] if i == 12 else [(r + 1, c), (r, c + 1), (r - 1, c - 1)]
        for rr, cc in nbrs:
            if (rr, cc) == (0, 0) or (rr, cc) not in rect:
                continue
            j = rect.index((rr, cc))
            if j < 6:
                bmat[i][j] += 1
            if i < 6:
                bmat[j][i] -= 1
    initial = tuple(eval_pl(jset) for jset in init_labels)
    degrees = {v: 1 for v in initial}
    visited = {}
    queue = deque()

    def register(avals, bm):
        order = sorted(range(6), key=avals.__getitem__) + list(range(6, 13))
        key = tuple(avals[i] for i in order[:6])
        nb = tuple(tuple(bm[i][j] for j in order[:6]) for i in order)
        if key in visited:
            require(visited[key] == nb, "quiver_consistent")
        else:
            require(len(visited) < 834, "e6_bound")
            visited[key] = nb
            queue.append((key + avals[6:], nb))

    register(initial, bmat)
    while queue:
        avals, bm = queue.popleft()
        for t in range(6):
            up = 1
            dn = 1
            du = 0
            dd = 0
            for i in range(13):
                v = bm[i][t]
                if v > 0:
                    up *= pow(avals[i], v)
                    du += degrees[avals[i]] * v
                elif v < 0:
                    dn *= pow(avals[i], -v)
                    dd += degrees[avals[i]] * (-v)
            require(du == dd, "exchange_homog")
            new_v, rem = divmod(up + dn, avals[t])
            require(rem == 0 and new_v > 0, "exchange_exact")
            deg = du - degrees[avals[t]]
            require(degrees.setdefault(new_v, deg) == deg, "deg_consistent")
            nb = [
                [
                    -bm[i][j] if (i == t or j == t) else
                    bm[i][j] + max(0, bm[i][t]) * max(0, bm[t][j]) - max(0, -bm[i][t]) * max(0, -bm[t][j])
                    for j in range(6)
                ]
                for i in range(13)
            ]
            register(avals[:t] + (new_v,) + avals[t + 1:], nb)

    sset = {1, 2, 4, 5, 7}
    facet_vals = {eval_pl(tuple(sorted(sset - {x}))) for x in sset}
    frozen_vals = set(initial[6:])
    compat_vals = set()
    link_clusters = 0
    for key in visited:
        ext = set(key) | frozen_vals
        if facet_vals <= ext:
            compat_vals |= ext
            link_clusters += 1
    labels = sorted("".join(str(x) for x in pl_map[v]) for v in compat_vals if v in pl_map)
    require(len(visited) == 833 and len(degrees) == 49 and set(pl_map) <= set(degrees), "e6_totals")
    require(sum(1 for dg in degrees.values() if dg == 2) == 14, "e6_quadratics")
    require(len(facet_vals & frozen_vals) == 0 and link_clusters == 2, "link_shape")
    require(len(compat_vals) == len(labels) == 14, "link_all_plucker")
    exp_labels = [
        "1234", "1237", "1245", "1247", "1257", "1267", "1457",
        "1567", "2345", "2456", "2457", "3456", "3457", "4567",
    ]
    require(labels == exp_labels, "link_labels")
    ws_labels = sorted(
        "".join(str(x) for x in jset)
        for jset in comb(range(1, 8), 4)
        if all(weak_sep(to_mask(jset), to_mask(sorted(sset - {x}))) for x in sset)
    )
    require(labels == ws_labels, "link_ws_match")
    pos_cnt = 0
    neg_cnt = 0
    for lab in labels:
        im = to_mask(int(ch) for ch in lab)
        um = to_mask(sset - {int(ch) for ch in lab})
        ss = sign_set(im, um, 1)
        require(len(ss) == 1, "e6_strict_sign")
        if next(iter(ss)) > 0:
            pos_cnt += 1
        else:
            neg_cnt += 1
    require((pos_cnt, neg_cnt) == (10, 4), "e6_sign_split")
    return (len(visited), len(degrees), link_clusters, len(labels), pos_cnt, neg_cnt)


def check_core():
    min_res = check_minimal_and_kernel()
    wcases = ((1, 3), (2, 3), (3, 3), (1, 5), (2, 5))
    exp_ab = [
        (72, 48),
        (60480, 1440),
        (223948800, 414720),
        (518400, 207360),
        (23514624000, 174182400),
    ]
    got_ab = []
    for k, m in wcases:
        aval, bval, _ = witness_family(k, m)
        got_ab.append((aval, bval))
    require(got_ab == exp_ab, "witness_ab_table")

    tcases = (
        (2, 1, 5), (2, 2, 6), (2, 3, 7), (2, 4, 8),
        (3, 1, 6), (3, 2, 7), (3, 3, 8),
        (4, 1, 7), (4, 2, 8), (4, 3, 9), (5, 1, 8),
    )
    exp_tbl = [
        (45, 0, 0), (66, 0, 0), (91, 0, 0), (120, 0, 0),
        (108, 24, 6), (147, 51, 12), (192, 84, 18),
        (210, 0, 0), (272, 0, 0), (342, 0, 0), (360, 60, 20),
    ]
    got_tbl = [check_table(m, k, n) for m, k, n in tcases]
    require(got_tbl == exp_tbl, "enum_restricted_table")

    # Guard example proving I not subset S cannot be omitted in Theorem 3
    gs = to_mask((1, 2, 4, 5, 6))
    gi = to_mask((2, 4, 5))
    gu = gs & (~gi)
    require(all(weak_sep(gi, fm) for fm in cyclic_intervals(gs, 3)), "guard_ws")
    require(odd_straddle(gi, gu) and sign_set(gi, gu, 2) == {-1}, "subset_guard")

    e6_res = check_e6_complex()
    return (min_res[0], min_res[1], len(got_ab), len(got_tbl), e6_res)


MUTANTS = [
    ("h = a[j][col] * a[i][i] - a[j][i] * a[i][col]",
     "h = a[j][col] * a[i][i] + a[j][i] * a[i][col]"),
    ("return sum(1 for x in iset for y in jset if x < y)",
     "return sum(1 for x in iset for y in jset if x > y)"),
    ("cmat = [[pow(b + 1, a) for b in range(k + m)] for a in range(k)]",
     "cmat = [[pow(a + 1, b) for b in range(k + m)] for a in range(k)]"),
    ("if 1 in jtup:", "if 1 not in jtup:"),
    ("pval if x == 1 else qval", "qval if x == 1 else pval"),
    ('require(pval(1) - 4 * pval(2) + 6 * pval(3) == 0, "spec_kernel")',
     'require(pval(1) - 3 * pval(2) + 6 * pval(3) == 0, "spec_kernel")'),
    ('require(fvals == [-168, 0, 60], "frozen_witness")',
     'require(fvals == [-168, 0, 61], "frozen_witness")'),
    ("return sum(1 for x, y in zip(seq, seq[1:] + seq[:1]) if x != y) <= 2",
     "return sum(1 for x, y in zip(seq, seq[1:] + seq[:1]) if x != y) <= 1"),
    ("gaps.add(divmod(below, m)[1])", "gaps.add(below)"),
    ("return bool((popcnt(imask) & 1) and min(uc) < min(ic) and max(uc) > max(ic))",
     "return bool(((popcnt(imask) & 1) == 0) and min(uc) < min(ic) and max(uc) > max(ic))"),
    ("if (imask & smask) == imask:", "if (imask & smask) != imask:"),
    ("new_v, rem = divmod(up + dn, avals[t])", "new_v, rem = divmod(up - dn, avals[t])"),
    ("-bm[i][j] if (i == t or j == t) else", "bm[i][j] if (i == t or j == t) else"),
    ("if facet_vals <= ext:", "if len(facet_vals & ext) >= 4:"),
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
            fp = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            fp.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run(
                    [sys.executable, "-B", "-S"] + fl + [os.fspath(fp), "--probe"],
                    capture_output=True,
                    timeout=90,
                )
                require(
                    (r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                    "survivor_" + str(idx),
                )
            killed += 1
    print("Williams ICM 2022 Conj 7.3 parity dichotomy OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
