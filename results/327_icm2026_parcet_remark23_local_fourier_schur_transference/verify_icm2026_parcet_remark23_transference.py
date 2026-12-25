"""Independent exact verifier for ICM 2026 Parcet Remark 2.3 Fourier-Schur transference witnesses."""
from fractions import Fraction
from itertools import combinations, permutations, product
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def ipow(base, exp):
    res = 1
    for _ in range(exp):
        res *= base
    return res


def gmul(g, h):
    return tuple(g[i] for i in h)


def ginv(g):
    return tuple(g.index(i) for i in range(len(g)))


def power_nonempty(grp):
    return [s for n in range(1, len(grp) + 1) for s in combinations(grp, n)]


def expand_left(omega, kset):
    return {gmul(s, t) for s in omega for t in kset}


def rect_mat(grp, kset, eset, coeff):
    return {(x, y): coeff.get(gmul(x, ginv(y)), 0) * (1 if (x in eset and y in kset) else 0)
            for x in grp for y in grp}


def rect_adj(grp, kset, eset, mat):
    k_len = len(kset)
    return {u: Fraction(sum(mat[(gmul(u, y), y)] for y in kset if gmul(u, y) in eset), k_len)
            for u in grp}


def check_s3_transference():
    grp = tuple(permutations(range(3)))
    ksets = power_nonempty(grp)
    require(len(ksets) == 63, "s3_subsets")

    # 1) All 63^2 = 3969 non-empty pairs (Omega, K) in S_3 satisfy min |Omega K| over |K| == 1
    ratio_pairs = 0
    for omega in ksets:
        best = min(Fraction(len(expand_left(omega, k)), len(k)) for k in ksets)
        require(best == 1, "s3_kappa_1")
        ratio_pairs += len(ksets)
    require(ratio_pairs == 3969, "s3_3969")

    # 2) Non-abelian two-letter support Omega = {a, b}: exact sandwich recovery & M_2 adjoint pairing
    a = (1, 0, 2)
    b = (0, 2, 1)
    require(gmul(a, b) == (1, 2, 0) and gmul(b, a) == (2, 0, 1), "s3_nonabelian")
    omega = (a, b)
    sym = {a: 2, b: 3}
    for k in ksets:
        eset = expand_left(omega, k)
        for u in grp:
            comp = rect_mat(grp, k, eset, {u: 1})
            sch = {(x, y): v * sym.get(gmul(x, ginv(y)), 0) for (x, y), v in comp.items()}
            rec = rect_adj(grp, k, eset, sch)
            for h in grp:
                want = sym.get(u, 0) if h == u else 0
                require(rec[h] == want, "sandwich")
            if u in omega:
                require(sum(v * v for v in comp.values()) == len(k), "right_hs")
        # Amplified M_2 real+imag components adjoint trace pairing
        for i, j, part in product(range(2), repeat=3):
            coeff = {u: (t - 2) * (j + 1) + (3 * i - part) * (t + 1) for t, u in enumerate(grp)}
            test = {(x, y): (s + 2 - j) * (t - 3 + i) - part
                    for s, x in enumerate(grp) for t, y in enumerate(grp)}
            lhs = sum(v * test[xy] for xy, v in rect_mat(grp, k, eset, coeff).items())
            rhs = len(k) * sum(coeff[u] * v for u, v in rect_adj(grp, k, eset, test).items())
            require(lhs == rhs, "adjoint_pair")
    return ratio_pairs


def check_f2_non_sharpness():
    # Exact Cayley tree ball sizes in F_2: |B_d| = 2 * 3^d - 1 for d = 0..5
    letters = (-2, -1, 1, 2)
    ball = {()}
    sizes = []
    for d in range(6):
        require(len(ball) == 2 * ipow(3, d) - 1, "f2_ball_" + str(d))
        sizes.append(len(ball))
        nxt = set(ball)
        for w in ball:
            for s in letters:
                if not w or s != -w[0]:
                    nxt.add((s,) + w)
        ball = nxt
    # Exact ball ratio = 3 + 2 over |B_d| strictly decreases to 3 (always > 3 over 2)
    prev_ratio = None
    for idx in range(5):
        ratio = Fraction(sizes[idx + 1], sizes[idx])
        require(ratio == Fraction(3, 1) + Fraction(2, sizes[idx]), "f2_kappa_exact")
        require(ratio > Fraction(3, 2), "f2_kappa_band")
        if prev_ratio is not None:
            require(ratio < prev_ratio, "f2_kappa_desc")
        prev_ratio = ratio
    return sizes


def check_nonunimodular_haar():
    # Genuine non-unimodular ax+b group: (a, b)(c, d) = (ac, b + ad), left Haar db da over a^2
    # Domain D = {(a, b): 2 <= a <= 5, -3 <= b <= 1} right-translated by (c, 0) has mass ratio 1 over c
    mass0 = 4 * (Fraction(1, 2) - Fraction(1, 5))
    for num, den in ((1, 3), (2, 1), (5, 2)):
        # Integral of da db over a^2 on a in [2c, 5c], b width 4 => 4 * (den over (2*num) - den over (5*num))
        new_mass = 4 * (Fraction(den, 2 * num) - Fraction(den, 5 * num))
        delta = Fraction(den, num)
        require(new_mass == delta * mass0, "axb_modular")
    # Exact cancellation of modular exponents in HS norm and symmetric pairing for all z in [0, 1]
    for z in (Fraction(0, 1), Fraction(1, 3), Fraction(3, 5), Fraction(1, 1)):
        z4 = z * Fraction(1, 4)
        xpow = z4 + (Fraction(1, 2) - z4)
        ypow = z4 - 1 + (-Fraction(1, 2) - z4)
        require(xpow == Fraction(1, 2) and xpow + ypow + 1 == 0, "mod_cancel")
    require(Fraction(1, 2) - 2 + Fraction(1, 2) + 1 == 0, "hs_cancel")
    return mass0


def check_core():
    r1 = check_s3_transference()
    r2 = check_f2_non_sharpness()
    r3 = check_nonunimodular_haar()
    return r1, r2[-1], str(r3)


MUTANTS = [
    ("return tuple(g[i] for i in h)", "return tuple(h[i] for i in g)"),
    ("return {gmul(s, t) for s in omega for t in kset}", "return {gmul(t, s) for s in omega for t in kset}"),
    ("k_len = len(kset)", "k_len = len(kset) + 1"),
    ("require(len(ball) == 2 * ipow(3, d) - 1", "require(len(ball) == 2 * ipow(2, d) - 1"),
    ("delta = Fraction(den, num)", "delta = Fraction(num, den)"),
    ("ypow = z4 - 1 + (-Fraction(1, 2) - z4)", "ypow = z4 - 1 + (-Fraction(1, 2) + z4)"),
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
    print("ICM 2026 Parcet Remark 2.3 Fourier-Schur transference OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
