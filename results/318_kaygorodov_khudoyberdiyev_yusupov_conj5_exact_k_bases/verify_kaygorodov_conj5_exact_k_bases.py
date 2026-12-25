"""Independent exact verifier for Kaygorodov et al. 2612.38449v1 Q5 & Conj 5 exact k multiplicative bases."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def mul_ak(k, x, y):
    # Basis order: [h, e_1..e_k, e_0, e_*, z, w], dim = k + 5
    dim = k + 5
    idx_e0 = k + 1
    idx_es = k + 2
    idx_z = k + 3
    idx_w = k + 4
    out = [Q(0)] * dim
    xh = x[0]
    if xh != 0:
        out[0] += xh * y[0]
        for i in range(1, k + 1):
            out[i] += xh * (i + 1) * y[i]
        out[idx_e0] += xh * (k + 2) * y[idx_e0]
        out[idx_es] += xh * (k + 3) * y[idx_es]
        out[idx_z] += xh * (k + 4) * y[idx_z]
    yz = y[idx_z]
    if yz != 0:
        sum_e = Q(0)
        for i in range(1, k + 1):
            sum_e += x[i]
        out[idx_e0] += (sum_e - x[idx_w]) * yz
        out[idx_es] += x[idx_w] * yz
    return out


def unit_vec(dim, idx):
    v = [Q(0)] * dim
    v[idx] = Q(1)
    return v


def is_scalar_multiple_of_one_basis_vec(vec, basis):
    # Check whether vec == 0 or vec == lam * b for a unique basis vector b
    if all(c == 0 for c in vec):
        return True
    for b in basis:
        piv = None
        for i, bi in enumerate(b):
            if bi != 0:
                piv = i
                break
        if piv is None:
            continue
        lam = Q(vec[piv], 1) if b[piv] == 1 else None
        if lam is None:
            continue
        if all(vec[i] == lam * b[i] for i in range(len(vec))):
            return True
    return False


def check_core():
    total_bases_found = 0
    for k in range(1, 9):
        dim = k + 5
        idx_e0 = k + 1
        idx_es = k + 2
        idx_z = k + 3
        idx_w = k + 4

        # 1) Verify generic L_u spectrum {0, 1, ..., k+4} on multiple non-zero parameter choices
        # L_u(z) = (k+4)z + c0*e0 + cs*es; check z' = z + (c0 over 2)*e0 + cs*es is exact eigenvector
        for delta in (Q(0), Q(1), Q(-3, 2)):
            u = [Q(1)] + [Q(i) for i in range(1, k + 1)] + [Q(2), Q(-1), Q(5), delta]
            c0 = sum(Q(i) for i in range(1, k + 1)) - delta
            cs = delta
            # Check L_u on h, e_1..e_k, e_0, e_*, w
            for j in range(dim):
                if j == idx_z:
                    continue
                ej = unit_vec(dim, j)
                prod = mul_ak(k, u, ej)
                want_ev = 0 if j == idx_w else (j + 1)
                require(prod == [want_ev * c for c in ej], "lu_eig")
            z_prime = unit_vec(dim, idx_z)
            z_prime[idx_e0] = c0 * Q(1, 2)
            z_prime[idx_es] = cs
            require(mul_ak(k, u, z_prime) == [(k + 4) * c for c in z_prime], "lu_zprime_eig")

        # 2) Verify all nonempty subsets of {1..k+4} of size >= 2 have positive sum (zero-trace obstruction)
        if k <= 5:
            ev_count = k + 4
            for mask in range(1, 1 << ev_count):
                # Check popcount >= 2
                if mask & (mask - 1):
                    s = sum(i + 1 for i in range(ev_count) if (mask >> i) & 1)
                    require(s >= 3, "subset_sum_pos")

        # 3) Exhaustive symbolic branch solver over ALL k+4 coordinate lines w + T * e_j (incl. T=0)
        # For each j in 0..k+3, solve affine equation for (w + T*b_j) * z to lie in F * e_*
        # Since (w + T*b_j)*z = (-1 + T*(b_j*z)_e0) e_0 + 1 * e_* + T*(b_j*z)_z * z
        solutions = []
        # Branch T = 0: v = w
        wz = mul_ak(k, unit_vec(dim, idx_w), unit_vec(dim, idx_z))
        require(wz[idx_e0] == -1 and wz[idx_es] == 1, "w_not_mult")
        for j in range(idx_w):
            bj = unit_vec(dim, j)
            bjz = mul_ak(k, bj, unit_vec(dim, idx_z))
            # Need wz[i] + T * bjz[i] == 0 for all i != idx_es
            t_req = None
            possible = True
            for i in range(dim):
                if i == idx_es:
                    continue
                a_c = bjz[i]
                b_c = wz[i]
                if a_c == 0:
                    if b_c != 0:
                        possible = False
                        break
                else:
                    root = Q(-b_c.numerator * a_c.denominator, b_c.denominator * a_c.numerator)
                    if t_req is None:
                        t_req = root
                    elif t_req != root:
                        possible = False
                        break
            if possible and t_req is not None and t_req != 0:
                solutions.append((j, t_req))
        require(solutions == [(r, Q(1)) for r in range(1, k + 1)], "exact_k_branches")

        # 4) Full multiplication table check on each B_r (r = 1..k)
        for r in range(1, k + 1):
            vn = unit_vec(dim, idx_w)
            vn[r] = Q(1)
            basis = [unit_vec(dim, j) for j in range(idx_w)] + [vn]
            for bx in basis:
                for by in basis:
                    require(is_scalar_multiple_of_one_basis_vec(mul_ak(k, bx, by), basis), "mult_basis_table")
            total_bases_found += 1
    require(total_bases_found == 36, "sum_1_to_8")
    return 8, total_bases_found


MUTANTS = [
    ("out[idx_e0] += (sum_e - x[idx_w]) * yz", "out[idx_e0] += (sum_e + x[idx_w]) * yz"),
    ("out[idx_z] += xh * (k + 4) * y[idx_z]", "out[idx_z] += xh * (k + 3) * y[idx_z]"),
    ("out[idx_es] += x[idx_w] * yz", "out[idx_es] += 0 * yz"),
    ("out[i] += xh * (i + 1) * y[i]", "out[i] += xh * (i + 2) * y[i]"),
    ("vn[r] = Q(1)", "vn[r] = Q(2)"),
    ("out[0] += xh * y[0]", "out[0] += 2 * xh * y[0]"),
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
    print("Kaygorodov-Khudoyberdiyev-Yusupov Q5 & Conj 5 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
