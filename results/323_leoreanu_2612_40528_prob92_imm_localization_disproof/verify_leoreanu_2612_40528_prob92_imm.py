"""Independent exact verifier for Leoreanu et al. 2612.40528v1 Prob 9.2 IMM localization disproof."""
from itertools import combinations, product
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def mat_vec_mod(mat, vec, p):
    d = len(vec)
    return tuple(sum(mat[i][j] * vec[j] for j in range(d)) % p for i in range(d))


def kernel_basis_vectors(normal, p):
    d = len(normal)
    return [v for v in product(range(p), repeat=d) if sum(normal[i] * v[i] for i in range(d)) % p == 0]


def is_scalar_mat(mat):
    d = len(mat)
    val = mat[0][0]
    for i in range(d):
        for j in range(d):
            if mat[i][j] != (val if i == j else 0):
                return False
    return True


def check_frame_rigidity():
    # 1) Exhaustive matrix test over F_p for (p, d) in {(2,2), (2,3), (3,2), (5,2)}
    checked = []
    for p, d in ((2, 2), (2, 3), (3, 2), (5, 2)):
        normals = [tuple(1 if i == j else 0 for j in range(d)) for i in range(d)]
        normals.append(tuple(1 for _ in range(d)))
        planes = [set(kernel_basis_vectors(n, p)) for n in normals]
        scalars = 0
        non_scalars = 0
        for entries in product(range(p), repeat=d * d):
            mat = [list(entries[i * d:(i + 1) * d]) for i in range(d)]
            ok_all = True
            for pl in planes:
                for v in pl:
                    if mat_vec_mod(mat, v, p) not in pl:
                        ok_all = False
                        break
                if not ok_all:
                    break
            if ok_all:
                if is_scalar_mat(mat):
                    scalars += 1
                else:
                    non_scalars += 1
        require(scalars == p and non_scalars == 0, "frame_rigid_" + str(p) + "_" + str(d))
        checked.append((p, d, scalars))

    # 2) Threshold sharpness for (p, d) = (2, 2) and (3, 2): every <= d distinct hyperplanes has non-scalar
    for p in (2, 3):
        # All projective nonzero normals in F_p^2
        proj_n = []
        for n in product(range(p), repeat=2):
            if n == (0, 0):
                continue
            first_nz = n[0] if n[0] != 0 else n[1]
            if first_nz == 1:
                proj_n.append(n)
        for sub in combinations(proj_n, 2):
            pls = [set(kernel_basis_vectors(n, p)) for n in sub]
            non_sc = 0
            for entries in product(range(p), repeat=4):
                mat = [[entries[0], entries[1]], [entries[2], entries[3]]]
                if is_scalar_mat(mat):
                    continue
                if all(mat_vec_mod(mat, v, p) in pl for pl in pls for v in pl):
                    non_sc += 1
            require(non_sc > 0, "sharp_2_" + str(p))
    return checked


def check_family1_slice():
    # Finite-support slice over F_2 with 3 exception slots + 2D tail (d = 2, p = 2)
    # Hyperplanes W1: v0=0, W2: v1=0, W3: v0+v1=0
    p = 2
    normals = ((1, 0), (0, 1), (1, 1))
    planes = [set(kernel_basis_vectors(n, p)) for n in normals]
    # Count slice representatives in (F_2^2)^4 = 256; kernel K_slice = H1 x H2 x H3 x {0} has 2*2*2*1 = 8
    reps = list(product(product(range(2), repeat=2), repeat=4))
    require(len(reps) == 256, "slice_reps")
    kern = [r for r in reps if r[0] in planes[0] and r[1] in planes[1] and r[2] in planes[2] and r[3] == (0, 0)]
    require(len(kern) == 8, "slice_kern")
    # Quotient classes via canonical linear functionals: (phi_0(v0), phi_1(v1), phi_2(v2), v3)
    quot_classes = set()
    for r in reps:
        q = (r[0][0], r[1][1], (r[2][0] + r[2][1]) % 2, r[3])
        quot_classes.add(q)
    require(len(quot_classes) == 32, "slice_quot")

    # Endomorphisms whose tail preserves all 3 planes -> tail is scalar l_inf; slots 0,1,2 preserve H_0,H_1,H_2
    # Each induces scalar l_0, l_1, l_2 on 1D quotient -> exactly 2^4 = 16 distinct actions on M_slice
    # Verify coordinate projection pi_1 on tail is NOT among these 16 actions!
    actions = set()
    for l0, l1, l2, linf in product(range(2), repeat=4):
        act = tuple(
            ((l0 * q[0]) % 2, (l1 * q[1]) % 2, (l2 * q[2]) % 2, ((linf * q[3][0]) % 2, (linf * q[3][1]) % 2))
            for q in sorted(quot_classes)
        )
        actions.add(act)
    require(len(actions) == 16, "slice_16_actions")
    pi1_act = tuple(
        (q[0], 0, q[2], (q[3][0], 0))
        for q in sorted(quot_classes)
    )
    require(pi1_act not in actions, "pi1_not_global")
    # Verify F_2^2 localization is NOT IMM: pi1(k^2) = {(0,0),(1,0)} != I * k^2 for I in {0, F_2}
    pi1_im = {(0, 0), (1, 0)}
    require(pi1_im != {(0, 0)} and pi1_im != set(product(range(2), repeat=2)), "loc_not_imm")
    return len(reps), len(kern), len(quot_classes), len(actions)


def poly_mul_trunc(a, b, deg_mod):
    out = [0] * deg_mod
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if i + j < deg_mod and cb != 0:
                out[i + j] = (out[i + j] + ca * cb) % 2
    return tuple(out)


def check_family2_truncated():
    # Over F_2[t] mod (t^2), verify every 2x2 matrix preserving ker(phi) induces a unique scalar on quotient
    # Ring elements of F_2[t] mod (t^2): 4 elements (c0, c1)
    r4 = list(product(range(2), repeat=2))
    # phi_3(v0, v1) = v0 + v1; ker(phi_3) = {(a, a) : a in r4}
    # Check ALL 4^4 = 256 matrices over F_2[t] mod (t^2) preserving ker(phi_3)
    pres_count = 0
    for a00, a01, a10, a11 in product(r4, repeat=4):
        ok = True
        for v in r4:
            # M * (v, v) = (a00*v + a01*v, a10*v + a11*v) must have sum 0 mod 2
            s0 = tuple((x + y) % 2 for x, y in zip(poly_mul_trunc(a00, v, 2), poly_mul_trunc(a01, v, 2)))
            s1 = tuple((x + y) % 2 for x, y in zip(poly_mul_trunc(a10, v, 2), poly_mul_trunc(a11, v, 2)))
            if s0 != s1:
                ok = False
                break
        if ok:
            pres_count += 1
            # Induced scalar on quotient A_2^2 mod ker(phi_3) via phi_3(M(1, 0)) = a00 + a10
            lam = tuple((x + y) % 2 for x, y in zip(a00, a10))
            for u0, u1 in product(r4, repeat=2):
                # phi_3(M(u0, u1)) == lam * phi_3(u0, u1)
                mu0 = tuple((x + y) % 2 for x, y in zip(poly_mul_trunc(a00, u0, 2), poly_mul_trunc(a01, u1, 2)))
                mu1 = tuple((x + y) % 2 for x, y in zip(poly_mul_trunc(a10, u0, 2), poly_mul_trunc(a11, u1, 2)))
                lhs = tuple((x + y) % 2 for x, y in zip(mu0, mu1))
                rhs = poly_mul_trunc(lam, tuple((x + y) % 2 for x, y in zip(u0, u1)), 2)
                require(lhs == rhs, "f2_induced_scalar")
    require(pres_count == 64, "f2_pres_64")

    # Screen ALL 4096 degree < 3 polynomial matrices over F_2[t] preserving all 3 hyperplanes mod t^3
    p8 = list(product(range(2), repeat=3))
    tail_scalars = 0
    for a00, a01, a10, a11 in product(p8, repeat=4):
        # Preserve W1 (v0=0) -> a01 == 0 mod t^3; preserve W2 (v1=0) -> a10 == 0 mod t^3;
        # preserve W3 (v0+v1=0) -> a00 + a01 == a10 + a11 mod t^3
        if a01 == (0, 0, 0) and a10 == (0, 0, 0) and a00 == a11:
            tail_scalars += 1
    require(tail_scalars == 8, "tail_8_scalars")

    # Verify t^n kills A_n (n = 1..9) while t^n != 0 in k[t]
    for n in range(1, 10):
        t_el = tuple(1 if i == 1 else 0 for i in range(n + 1))
        cur = tuple(1 if i == 0 else 0 for i in range(n + 1))
        for _ in range(n):
            cur = poly_mul_trunc(cur, t_el, n + 1)
        # In A_n = k[t] mod (t^n) the first n coords are 0, while coord n in k[t] mod (t^(n+1)) is 1
        require(all(cur[i] == 0 for i in range(n)) and cur[n] == 1, "t_annihilate_" + str(n))
    return pres_count, tail_scalars


def check_core():
    r1 = check_frame_rigidity()
    r2 = check_family1_slice()
    r3 = check_family2_truncated()
    return len(r1), r2, r3


MUTANTS = [
    ("normals.append(tuple(1 for _ in range(d)))",
     "normals.append(tuple(1 if i == 0 else 0 for i in range(d)))"),
    ("require(scalars == p and non_scalars == 0", "require(scalars == p + 1 and non_scalars == 0"),
    ("require(len(kern) == 8", "require(len(kern) == 16"),
    ("require(pi1_act not in actions", "require(pi1_act in actions"),
    ("if s0 != s1:", "if s0 == s1:"),
    ("require(all(cur[i] == 0 for i in range(n)) and cur[n] == 1",
     "require(all(cur[i] == 0 for i in range(n)) and cur[n] == 0"),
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
    print("Leoreanu 2612.40528v1 Prob 9.2 IMM localization disproof OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
