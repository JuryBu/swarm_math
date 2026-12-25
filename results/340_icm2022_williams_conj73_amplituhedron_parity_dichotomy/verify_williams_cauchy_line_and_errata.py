"""Exact rational verifier for Cauchy-kernel transverse lines, quotient sign variation, and Conj 7.3 errata."""
from fractions import Fraction
from itertools import combinations as comb
from itertools import product
import os
import pathlib
import subprocess
import sys
import tempfile


class CheckError(Exception):
    pass


def require(cond, tag):
    if not cond:
        raise CheckError(tag)


def iprod(vals):
    out = 1
    for v in vals:
        out *= v
    return out


def fprod(vals):
    out = Fraction(1)
    for v in vals:
        out *= v
    return out


def fdiv(num, den):
    require(den != 0, "zero_den")
    return num * Fraction(den.denominator, den.numerator)


def sgn(x):
    return (1 if x > 0 else 0) - (1 if x < 0 else 0)


def parity_sign(n):
    return -1 if (n & 1) else 1


def det_frac(rows):
    n = len(rows)
    a = [[Fraction(x) for x in r] for r in rows]
    d = Fraction(1)
    for t in range(n):
        piv = next((i for i in range(t, n) if a[i][t] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != t:
            a[piv], a[t] = a[t], a[piv]
            d = -d
        p = a[t][t]
        d *= p
        for i in range(t + 1, n):
            if a[i][t] != 0:
                fac = fdiv(a[i][t], p)
                for j in range(t + 1, n):
                    a[i][j] -= fac * a[t][j]
    return d


def submat(mat, ridx, cidx):
    return [[mat[i][j] for j in cidx] for i in ridx]


def matmul(amat, bmat):
    bcols = list(zip(*bmat))
    return [[sum(x * y for x, y in zip(row, col)) for col in bcols] for row in amat]


def transpose(mat):
    return [list(col) for col in zip(*mat)]


def vdm(vals):
    return iprod(b - a for a, b in comb(vals, 2))


def moment_mat(n, cols):
    return [[pow(t, j) for j in range(cols)] for t in range(1, n + 1)]


def reorient(iset, j):
    return parity_sign(sum(1 for i in iset if i < j))


def cauchy_h(q, u, v):
    return Fraction(2 * pow(q, u + v), pow(q, 2 * u) + pow(q, 2 * v))


def twistor(cmat, sset, iset, zmat):
    return det_frac(matmul(cmat, [zmat[j] for j in sset]) + [zmat[j] for j in iset])


def gate_cauchy():
    n = 5
    counts = []
    for q in (2, 5):
        amat = [[cauchy_h(q, i, j) for j in range(n)] for i in range(n)]
        cnt = 0
        for s in range(1, n + 1):
            for itup in comb(range(n), s):
                for jtup in comb(range(n), s):
                    xvals = [pow(q, 2 * i) for i in itup]
                    yvals = [pow(q, 2 * j) for j in jtup]
                    num = pow(2, s) * pow(q, sum(itup) + sum(jtup)) * vdm(xvals) * vdm(yvals)
                    den = iprod(x + y for x in xvals for y in yvals)
                    exp = Fraction(num, den)
                    require(det_frac(submat(amat, itup, jtup)) == exp and exp > 0, "cauchy_formula")
                    cnt += 1
        require(cnt == 251, "cauchy_count")
        counts.append(cnt)
    for u, v in product(range(n), repeat=2):
        val = cauchy_h(256, u, v)
        require(val == 1 if u == v else val < Fraction(2, 256), "near_identity")
    return tuple(counts)


def gate_quotient():
    checked = 0
    for k, m, n in ((1, 2, 5), (2, 1, 5), (2, 2, 5), (3, 1, 5)):
        n_dim = k + m
        sset = tuple(range(n_dim))
        bmat = [[Fraction(1, 1 + i + 2 * j) for j in range(n_dim)] for i in range(n)]
        for row in bmat:
            row[-1] -= 7 * row[0]
        cmat = [[Fraction(1, 2 + i + 3 * j) for j in range(n_dim)] for i in range(k)]
        for jcols in comb(range(n_dim), k):
            require(det_frac(submat(cmat, range(k), jcols)) > 0, "c_positive")
        for itup in comb(range(n), m):
            uset = [j for j in sset if j not in itup]
            rrows = [bmat[x] for x in uset[:k]] + [bmat[x] for x in itup]
            dval = det_frac(rrows)
            require(dval != 0, "lift_rank")
            qmat = []
            for j in sset:
                coords = [fdiv(det_frac(rrows[:h] + [bmat[j]] + rrows[h + 1:]), dval) for h in range(k)]
                qmat.append(coords)
            fval = det_frac(matmul(cmat, [bmat[x] for x in sset]) + [bmat[x] for x in itup])
            require(fval == dval * det_frac(matmul(cmat, qmat)), "quotient_volume")
            expected = set()
            for jtup in comb(uset, k):
                rsgn = iprod(reorient(itup, j) for j in jtup)
                dsub = det_frac([bmat[x] for x in jtup + itup])
                usub = dval * det_frac([qmat[x] for x in jtup])
                require(dsub == usub and sgn(usub) == rsgn, "quotient_reorient")
                expected.add(rsgn)
            uni = (len(uset) == k) or (len({reorient(itup, j) for j in uset}) == 1)
            require((len(expected) == 1) == uni, "uniform_dichotomy")
            if len(expected) == 1:
                require(sgn(fval) in expected, "strict_nozero")
            checked += 1
    require(checked == 30, "quotient_total")
    return checked


def var_drop_zero(vec):
    w = [sgn(t) for t in vec if t != 0]
    return sum(1 for a, b in zip(w, w[1:]) if a != b)


def gate_variation():
    require(var_drop_zero([1, 0, 0, 2, 0, -1]) == 1, "drop_zero")
    circuit_total = 0
    for k, n in ((1, 4), (2, 5), (3, 6)):
        mmat = transpose(moment_mat(n, k))
        for coeff in product(range(-2, 3), repeat=k):
            if any(coeff):
                vvec = matmul([list(coeff)], mmat)[0]
                require(var_drop_zero(vvec) <= k - 1, "row_upper")
        circuits = []
        mt = transpose(mmat)
        for jtup in comb(range(n), k + 1):
            w = [Fraction(0)] * n
            for t, j in enumerate(jtup):
                w[j] = parity_sign(t) * det_frac(submat(mmat, range(k), jtup[:t] + jtup[t + 1:]))
            require(not any(matmul([w], mt)[0]), "circuit_relation")
            require(var_drop_zero(w) == k, "circuit_variation")
            circuits.append(w)
            circuit_total += 1
        for avec, bvec in comb(circuits, 2):
            vvec = [x - 2 * y for x, y in zip(avec, bvec)]
            require((not any(vvec)) or (var_drop_zero(vvec) >= k), "kernel_lower")
    require(circuit_total == 31, "circuit_total")
    return circuit_total


def gate_lines():
    cases = (
        (1, 3, 6, (0, 3, 4, 5), (1, 3, 4), (0,), (5,)),
        (1, 3, 5, (0, 1, 2, 3), (0, 2, 4), (1,), (3,)),
        (2, 2, 6, (0, 2, 3, 4), (1, 5), (0, 2), (2, 4)),
        (2, 3, 7, (0, 3, 4, 5, 6), (1, 3, 4), (0, 5), (5, 6)),
        (3, 2, 7, (0, 1, 3, 4, 6), (2, 5), (0, 1, 6), (0, 3, 6)),
    )
    opp_parity_cases = 0
    for k, m, n, sset, iset, jset, kset in cases:
        zmat = moment_mat(n, k + m)
        for i, row in enumerate(zmat):
            row[0] += 3 * row[-1]
            zmat[i] = [(i + 2) * x for x in row]
        dset = sorted(set(jset) & set(kset))
        aval = next(iter(set(jset) - set(dset)))
        bval = next(iter(set(kset) - set(dset)))
        rmap = {j: [cauchy_h(1024, sset.index(j), v) for v in range(len(sset))] for j in sset}
        amat = [rmap[j] for j in jset]
        bmat = [rmap[j] for j in kset]
        fa = twistor(amat, sset, iset, zmat)
        fb = twistor(bmat, sset, iset, zmat)
        require(fa * fb < 0, "opposite_endpoints")
        s0 = fdiv(fa, fa - fb)
        require(0 < s0 < 1, "interior_root")
        sa = parity_sign(sum(1 for x in dset if x > aval))
        sb = parity_sign(sum(1 for x in dset if x > bval))
        if sa != sb:
            opp_parity_cases += 1
        samples = (
            Fraction(0),
            s0 * Fraction(1, 2),
            s0,
            (s0 + 1) * Fraction(1, 2),
            Fraction(1),
        )
        for sval in samples:
            last = [(1 - sval) * sa * x + sval * sb * y for x, y in zip(rmap[aval], rmap[bval])]
            lmat = [rmap[j] for j in dset] + [last]
            fval = twistor(lmat, sset, iset, zmat)
            require(fval == (1 - sval) * fa + sval * fb, "affine_functional")
            require((fval == 0) == (sval == s0) and (fb - fa != 0), "unique_root")
            for ttup in comb(range(k + m), k):
                xdet = det_frac(submat(amat, range(k), ttup))
                ydet = det_frac(submat(bmat, range(k), ttup))
                vdet = det_frac(submat(lmat, range(k), ttup))
                require(vdet == (1 - sval) * xdet + sval * ydet and min(xdet, ydet, vdet) > 0, "whole_wedge")
    require(opp_parity_cases == 2, "opposite_wedge_parities")
    return (len(cases), opp_parity_cases)


def weak_sep(iset, fset):
    aset = set(iset) - set(fset)
    bset = set(fset) - set(iset)
    for u, v in comb(aset, 2):
        lo, hi = (u, v) if u < v else (v, u)
        if any(lo < t < hi for t in bset) and any(t < lo or t > hi for t in bset):
            return False
    return True


def slot_between(x, g, y):
    return x < g <= y


def gate_windows():
    cut_total = 0
    for n in range(3, 8):
        for n_dim in range(2, n + 1):
            for sset in comb(range(n), n_dim):
                for m in range(1, n_dim):
                    k = n_dim - m
                    faces = [tuple((sset + sset)[s:s + m]) for s in range(n_dim)]
                    for iset in comb(range(n), m):
                        uset = set(sset) - set(iset)
                        compat = all(weak_sep(iset, w) for w in faces)
                        if set(iset) <= set(sset):
                            require(compat, "contained_guard")
                            continue
                        for cut in set(iset) - set(sset):
                            order = tuple(divmod(cut + j, n)[1] for j in range(1, n + 1))
                            ss = [x for x in order if x in sset]
                            bpos = [idx for idx in range(n_dim) if ss[idx] in uset]
                            left = min(bpos)
                            right = max(bpos)
                            lo = order.index(ss[left])
                            hi = order.index(ss[right])
                            bad = [x for x in iset if lo < order.index(x) < hi]
                            require(compat == (not bad), "window_iff")
                            for v in set(iset) - set(sset):
                                g = sum(1 for t in ss if order.index(t) < order.index(v))
                                require(slot_between(left, g, right) == (v in bad), "gap_endpoints")
                            for v in bad:
                                st = max(left + 1, ss.index(v) + 1 - k) if v in ss else left + 1
                                omit = ss[st:st + k]
                                fc = set(sset) - set(omit)
                                require(
                                    len(omit) == k
                                    and {ss[left], ss[right]} <= fc
                                    and v not in fc
                                    and cut not in fc
                                    and not weak_sep(iset, fc),
                                    "constructed_window",
                                )
                            cut_total += 1
    # Guard showing single-gap fails for contained I subset S: S=(0,1,2,3), I=(0,2).
    gfaces = [((0, 1, 2, 3) + (0, 1, 2, 3))[s:s + 2] for s in range(4)]
    require(all(weak_sep((0, 2), w) for w in gfaces), "contained_two_gap")
    require(cut_total == 6830, "cut_total")
    return cut_total


def gate_examples():
    sset = (0, 3, 4, 5)
    zmat = moment_mat(6, 4)
    for tval in (1, 2, 3, 4, 15, 20):
        cmat1 = [[tval, 1, 3, 3]]
        cmat2 = [[tval, 3, 3, 3]]
        for cmat in (cmat1, cmat2):
            require(twistor(cmat, sset, (1, 3, 4), zmat) == 72 * tval - 144, "mutable_line")
            require(twistor(cmat, sset, (1, 2, 3), zmat) == 12 * tval - 180, "frozen_line")
    # Scope guards: contiguous support non-compatible sign change, and fixed-sign non-compatible.
    require({reorient((0, 2, 4), j) for j in (1, 3)} == {-1, 1}, "contiguous_noncompat_flip")
    require(not weak_sep((0, 2, 4), (0, 1, 3)), "contiguous_noncompat_ws")
    require({reorient((1, 2, 4), j) for j in (0, 3)} == {1}, "fixed_sign_noncompat_sign")
    require(not weak_sep((1, 2, 4), (0, 1, 3)), "fixed_sign_noncompat_ws")
    # Specialization kernel destroyed by positive row rescaling.
    i0 = ((0, 3, 4), (1, 3, 4), (2, 3, 4))

    def ker_val(bmat, uvec):
        return sum(c * det_frac([uvec] + [bmat[x] for x in jtup]) for c, jtup in zip((1, -4, 6), i0))

    ebasis = [[1 if i == j else 0 for i in range(4)] for j in range(4)]
    require(all(ker_val(zmat, uvec) == 0 for uvec in ebasis), "moment_only")
    zscaled = [list(r) for r in zmat]
    zscaled[0] = [2 * x for x in zscaled[0]]
    require(any(ker_val(zscaled, uvec) != 0 for uvec in ebasis), "not_universal")
    # Errata 3: free-ring quadric p12^2 + Plucker in Gr(2,4) has full-rank 6 Hessian (det = -1).
    hess = [[0] * 6 for _ in range(6)]
    hess[0][0] = 2
    for i, j, b in ((0, 5, 1), (1, 4, -1), (2, 3, 1)):
        hess[i][j] = b
        hess[j][i] = b
    require(det_frac(hess) == -1, "ambient_quadric")
    # Errata 4: left nullspace of X^T (transpose of column basis of ker X) and (-1)^(km) block sign.
    xex = [[1, 0, 2], [0, 1, 3]]
    cex = [[-2, -3, 1]]
    require(matmul(cex, transpose(xex)) == [[0, 0]], "kernel_side")
    require(det_frac(submat(xex, (0, 1), (0, 1))) != 0, "right_kernel_zero")
    for k, m in ((1, 1), (1, 2), (3, 1), (2, 3)):
        n_dim = k + m
        bmat = moment_mat(n_dim, n_dim)
        xblk = [row[:m] for row in bmat]
        dblk = [row[m:] for row in bmat]
        rtop = xblk[:m]
        dtop = det_frac(rtop)
        cmat = []
        for j in range(m, n_dim):
            w = [-fdiv(det_frac(rtop[:t] + [xblk[j]] + rtop[t + 1:]), dtop) for t in range(m)]
            cmat.append(w + [1 if j == h else 0 for h in range(m, n_dim)])
        require(all(not any(row) for row in matmul(cmat, xblk)), "left_annihilator")
        for itup in comb(range(n_dim), m):
            lhs = twistor(cmat, tuple(range(n_dim)), itup, bmat)
            rhs = parity_sign(k * m) * det_frac(matmul(cmat, dblk)) * det_frac([xblk[j] for j in itup])
            require(lhs == rhs, "block_common")
    return 6


def gate_link():
    n = 7
    m = 4
    sset = (1, 2, 4, 5, 7)
    all_pl = list(comb(range(1, 8), 4))
    frozen = {tuple(sorted(1 + divmod(i + j, n)[1] for j in range(m))) for i in range(n)}
    fixed = set(comb(sset, m))
    good = {itup for itup in all_pl if all(weak_sep(itup, w) for w in fixed)}
    extras = good - fixed - frozen
    require((not (fixed & frozen)) and extras == {(2, 4, 5, 6), (3, 4, 5, 7)}, "ridge_completions")
    v1, v2 = sorted(extras)
    require((not weak_sep(v1, v2)) and len(good) == 14, "link_vs_union")
    signs = [{reorient(itup, j) for j in sset if j not in itup} for itup in good]
    require(signs.count({1}) == 10 and signs.count({-1}) == 4, "link_signs")
    exps = (1, 4, 5, 7, 8, 11)
    cat_e6 = fprod(Fraction(12 + t + 1, t + 1) for t in exps)
    require(cat_e6 == 833 and 833 * 6 == 4998 and sum(exps) + 6 == 42, "e6_catalan")
    return (len(extras), len(good), 10, 4, 833)


GATES = {
    "cauchy": gate_cauchy,
    "quotient": gate_quotient,
    "variation": gate_variation,
    "lines": gate_lines,
    "windows": gate_windows,
    "examples": gate_examples,
    "link": gate_link,
}


MUTANTS = (
    ("cauchy", "2 * pow(q, u + v)", "pow(q, u + v)", "cauchy_formula"),
    ("cauchy", "pow(q, 2 * v))", "pow(q, 2 * v + 1))", "cauchy_formula"),
    ("quotient", "sum(1 for i in iset if i < j)", "sum(1 for i in iset if i > j)", "quotient_reorient"),
    (
        "quotient",
        "fdiv(det_frac(rrows[:h] + [bmat[j]] + rrows[h + 1:]), dval)",
        "fdiv(det_frac(rrows[:h] + [bmat[j]] + rrows[h + 1:]), -dval)",
        "quotient_volume",
    ),
    (
        "quotient",
        "fval == dval * det_frac(matmul(cmat, qmat))",
        "fval == -dval * det_frac(matmul(cmat, qmat))",
        "quotient_volume",
    ),
    ("variation", "w = [sgn(t) for t in vec if t != 0]", "w = [sgn(t) for t in vec]", "drop_zero"),
    (
        "variation",
        "w[j] = parity_sign(t) * det_frac(submat(mmat, range(k), jtup[:t] + jtup[t + 1:]))",
        "w[j] = det_frac(submat(mmat, range(k), jtup[:t] + jtup[t + 1:]))",
        "circuit_relation",
    ),
    ("variation", "var_drop_zero(vvec) <= k - 1", "var_drop_zero(vvec) < k - 1", "row_upper"),
    ("variation", "var_drop_zero(vvec) >= k", "var_drop_zero(vvec) > k", "kernel_lower"),
    ("lines", "s0 = fdiv(fa, fa - fb)", "s0 = fdiv(fb, fb - fa)", "unique_root"),
    (
        "lines",
        "sa = parity_sign(sum(1 for x in dset if x > aval))",
        "sa = parity_sign(sum(1 for x in dset if x < aval))",
        "affine_functional",
    ),
    ("lines", "sval * sb * y", "sval * sa * y", "affine_functional"),
    ("windows", "return x < g <= y", "return x < g < y", "gap_endpoints"),
    ("windows", "max(left + 1, ss.index(v) + 1 - k)", "max(left + 1, ss.index(v) - k)", "constructed_window"),
    ("examples", "cmat1 = [[tval, 1, 3, 3]]", "cmat1 = [[tval, 1, 3, 2]]", "mutable_line"),
    (
        "examples",
        "parity_sign(k * m) * det_frac(matmul(cmat, dblk))",
        "det_frac(matmul(cmat, dblk))",
        "block_common",
    ),
    ("link", "extras = good - fixed - frozen", "extras = good - fixed", "ridge_completions"),
    (
        "link",
        "{reorient(itup, j) for j in sset if j not in itup}",
        "{1 for j in sset if j not in itup}",
        "link_signs",
    ),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--gate" and args[1] in GATES:
        try:
            GATES[args[1]]()
        except CheckError as exc:
            print("SEMANTIC_REJECT:" + str(exc))
            return 19
        return 0
    require(args in ([], ["--core"]), "usage")
    summary = {}
    for name, fn in GATES.items():
        summary[name] = fn()
    if args == ["--core"]:
        print("Williams Conj 7.3 Cauchy-line and errata core OK:", summary)
        return 0
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = (", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (gate, old, new, expected_tag) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = (" + tail
            fp = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            fp.write_bytes(mut.encode("ascii"))
            expected_out = ("SEMANTIC_REJECT:" + expected_tag).encode("ascii") + bytes([10])
            outs = []
            for flags in ([], ["-O"]):
                proc = subprocess.run(
                    [sys.executable, "-B", "-S"] + flags + [os.fspath(fp), "--gate", gate],
                    capture_output=True,
                    timeout=90,
                )
                require(
                    proc.returncode == 19 and proc.stderr == b"" and proc.stdout == expected_out,
                    "survivor_" + str(idx),
                )
                outs.append(proc.stdout)
            require(outs[0] == outs[1], "mode_mismatch_" + str(idx))
            killed += 1
    print("Williams Conj 7.3 Cauchy-line and errata OK:", summary, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
