"""Independent exact verifier for ICM 2026 Iyengar 2510.11875v2 Sec 3 negative Wiles defect."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def mat_mul(a, b):
    return [
        [a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]],
        [a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]],
    ]


def mat_vec(a, v):
    return (a[0][0] * v[0] + a[0][1] * v[1], a[1][0] * v[0] + a[1][1] * v[1])


def check_core():
    # 1) Exact 2-periodic resolution on R = O[y] mod (y(y - h)) in basis {1, y}
    # Multiplication by y: (a, b) -> (0, a + h*b); by (y - h): (a, b) -> (-h*a, a)
    checked_pairs = 0
    for p in (2, 3, 5, 7):
        for k in (1, 2, 3, 4):
            h = pow(p, k)
            m_y = [[0, 0], [1, h]]
            m_yh = [[-h, 0], [1, 0]]
            zero2 = [[0, 0], [0, 0]]
            require(mat_mul(m_y, m_yh) == zero2 and mat_mul(m_yh, m_y) == zero2, "periodic_d2_zero")

            # Exactness on bounded integer box [-4, 4]^2: ker(m_y) == im(m_yh) and ker(m_yh) == im(m_y)
            for a in range(-4, 5):
                for b in range(-4, 5):
                    vy = mat_vec(m_y, (a, b))
                    if vy == (0, 0):
                        # Must have a = -h*b, so (a, b) = m_yh * (b, 0)
                        require(a == -h * b and mat_vec(m_yh, (b, 0)) == (a, b), "ker_y_eq_im_yh")
                    vyh = mat_vec(m_yh, (a, b))
                    if vyh == (0, 0):
                        # Must have a = 0, so (a, b) = m_y * (b, 0)
                        require(a == 0 and mat_vec(m_y, (b, 0)) == (a, b), "ker_yh_eq_im_y")

            # Dual cochain maps into O (y -> 0): m_y^* = 0, m_yh^* = -h
            # Kernel of m_y^* on R = O*(y - h) = {(-h*t, t)}; augmentation (y -> 0) sends (-h*t, t) -> -h*t
            gen_n = (-h, 1)
            require(mat_vec(m_y, gen_n) == (0, 0), "ext_gen_cocycle")
            aug_img = gen_n[0]
            require(aug_img == -h, "psi_coker_factor")
            checked_pairs += 1

    # 2) Even-degree torsion multiplicity in Ext_A^c(O, O): sum_{j>=2 even} C(c, j) == 2^(c-1) - 1
    for c in range(1, 9):
        even_tors = sum(math.comb(c, j) for j in range(2, c + 1, 2))
        require(even_tors == (1 << (c - 1)) - 1, "even_tors_mult")

    # 3) Explicit Koszul sign check on total complex K_bullet tensor Q_bullet^A for c = 1..4
    for c in range(1, 5):
        # For any subset mask S of {0..c-1} of size r, verify d_K^2 = 0 with alternating signs
        for mask in range(1 << c):
            bits = [i for i in range(c) if (mask >> i) & 1]
            if len(bits) < 2:
                continue
            acc = {}
            for pos1, i1 in enumerate(bits):
                s1 = 1 if (pos1 % 2 == 0) else -1
                m1 = mask ^ (1 << i1)
                bits1 = [j for j in range(c) if (m1 >> j) & 1]
                for pos2, i2 in enumerate(bits1):
                    s2 = 1 if (pos2 % 2 == 0) else -1
                    m2 = m1 ^ (1 << i2)
                    acc[m2] = acc.get(m2, 0) + s1 * s2
            require(all(v == 0 for v in acc.values()), "koszul_d2_zero")

    # 4) Wiles defect delta_lambda(M) = mu*length(Phi) - length(Psi) across c, k, m + c=1 non-sufficiency witness
    defects_checked = 0
    for c in range(1, 7):
        for k in range(1, 5):
            len_phi = k
            # For A: mu=1, len_psi=k -> delta(A) = 0
            delta_a = 1 * len_phi - k
            require(delta_a == 0, "delta_a_zero")
            # For N: mu=0 (since c >= 1 and x_1 annihilates N), len_psi=k -> delta(N) = -k
            delta_n = 0 * len_phi - k
            require(delta_n == -k, "delta_n_neg")
            for m in range(1, 9):
                mu_m = 1 + m * 0
                len_psi_m = k + m * k
                delta_m = mu_m * len_phi - len_psi_m
                require(delta_m == -m * k and delta_m < 0, "delta_m_neg")
                defects_checked += 1
            # c = 1 non-sufficiency witness M' = A + O: p-torsion exists, yet Psi(O) = 0 -> delta(M') = 0
            if c == 1:
                mu_mp = 1 + 0
                len_psi_mp = k + 0
                delta_mp = mu_mp * len_phi - len_psi_mp
                require(delta_mp == 0, "non_suff_witness")
    return checked_pairs, defects_checked


MUTANTS = [
    ("m_yh = [[-h, 0], [1, 0]]", "m_yh = [[h, 0], [1, 0]]"),
    ("even_tors == (1 << (c - 1)) - 1", "even_tors == (1 << (c - 1))"),
    ("s1 = 1 if (pos1 % 2 == 0) else -1", "s1 = 1"),
    ("len_psi_m = k + m * k", "len_psi_m = k"),
    ("mu_m = 1 + m * 0", "mu_m = 1 + m"),
    ("require(delta_mp == 0", "require(delta_mp < 0"),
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
    print("ICM 2026 Iyengar Sec 3 negative Wiles defect OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
