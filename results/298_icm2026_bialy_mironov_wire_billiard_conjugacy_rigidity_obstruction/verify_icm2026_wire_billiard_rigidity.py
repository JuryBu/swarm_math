"""Independent exact verifier for ICM 2026 Bialy-Mironov Sec 9.7(2) wire billiard conjugacy rigidity."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from operator import truediv as divide


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def det3(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def poly_mul_trunc(a, b, deg):
    out = [Q(0)] * (deg + 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if i + j <= deg and y != 0:
                out[i + j] += x * y
    return out


def poly_add(a, b, sign=1):
    return [x + sign * y for x, y in zip(a, b)]


def check_core():
    # 1) Exact 4-point Gram certificate at s = 0, pi over 2, pi, 3pi over 2 for rational epsilons
    # Points: y0=(2,0,0), y1=(0,1,0), y2=(-2,0,0), y3=(0,-1,eps)
    eps_list = (Q(1, 1000), Q(1, 10), Q(1, 3), Q(1, 1), Q(7, 2))
    for eps in eps_list:
        pts = ((Q(2), Q(0), Q(0)), (Q(0), Q(1), Q(0)), (Q(-2), Q(0), Q(0)), (Q(0), Q(-1), eps))
        diffs = [[pts[i][k] - pts[0][k] for k in range(3)] for i in range(1, 4)]
        g_mat = [[sum(diffs[i][k] * diffs[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        d_val = det3(g_mat)
        tr_val = g_mat[0][0] + g_mat[1][1] + g_mat[2][2]
        require(d_val == 16 * eps * eps and tr_val == 26 + eps * eps, "gram_exact")
        lb = divide(2 * d_val, 9 * tr_val * tr_val)
        require(lb == divide(32 * eps * eps, 9 * pow(26 + eps * eps, 2)) and lb <= eps * eps, "a2_bound")

    # Affine normal perturbation gives det G = 0 (no false obstruction)
    aff_pts = ((Q(2), Q(0), Q(5)), (Q(0), Q(1), Q(2)), (Q(-2), Q(0), Q(-3)), (Q(0), Q(-1), Q(0)))
    adiffs = [[aff_pts[i][k] - aff_pts[0][k] for k in range(3)] for i in range(1, 4)]
    ag = [[sum(adiffs[i][k] * adiffs[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    require(det3(ag) == 0, "affine_zero")

    # 2) Exact Q[h] mod (h^7) series of symplectic second-order kernel numerator N(s, s+h)
    # K2(s,t) = B(s,t) over (2*sqrt(A(s,t))), B = (z(t)-z(s))^2, A = |g(t)-g(s)|^2
    # d_s d_t K2 = N over (8 * A^(5 over 2)) where:
    # N = 4*A^2*B_st - 2*A*(A_s*B_t + A_t*B_s) - 2*A*A_st*B + 3*A_s*A_t*B
    # Series for cos(h) and sin(h) up to h^6
    deg = 6
    fact = [1]
    for k in range(1, deg + 1):
        fact.append(fact[-1] * k)
    cos_h = [Q(pow(-1, divmod(k, 2)[0]), fact[k]) if k % 2 == 0 else Q(0) for k in range(deg + 1)]
    sin_h = [Q(pow(-1, divmod(k - 1, 2)[0]), fact[k]) if k % 2 == 1 else Q(0) for k in range(deg + 1)]

    pyth = ((Q(1), Q(0)), (Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13)), (Q(0), Q(1)), (Q(-3, 5), Q(4, 5)))
    for cs, sn in pyth:
        # g(s+h) = (2*(cs*cos_h - sn*sin_h), sn*cos_h + cs*sin_h)
        c_t = [cs * cos_h[k] - sn * sin_h[k] for k in range(deg + 1)]
        s_t = [sn * cos_h[k] + cs * sin_h[k] for k in range(deg + 1)]
        dx = [2 * (c_t[k] - (cs if k == 0 else Q(0))) for k in range(deg + 1)]
        dy = [s_t[k] - (sn if k == 0 else Q(0)) for k in range(deg + 1)]
        a_ser = poly_add(poly_mul_trunc(dx, dx, deg), poly_mul_trunc(dy, dy, deg))
        require(a_ser[0] == 0 and a_ser[1] == 0 and a_ser[2] > 0, "a_order2")
        # d_t g = (-2*s_t, c_t), d_s g = (-2*sn, cs)
        # A_s = 2*(dx*(-(-2*sn)) + dy*(-cs)) = 4*sn*dx - 2*cs*dy
        a_s = [4 * sn * dx[k] - 2 * cs * dy[k] for k in range(deg + 1)]
        a_t = poly_add(
            poly_mul_trunc(dx, [-4 * x for x in s_t], deg),
            poly_mul_trunc(dy, [2 * x for x in c_t], deg),
        )
        # A_st = -2*(4*sn*s_t + cs*c_t)
        a_st = [-2 * (4 * sn * s_t[k] + cs * c_t[k]) for k in range(deg + 1)]
        # z(u) = (sin(u)^2 - sin(u)) over 2
        z_s = Q(1, 2) * (sn * sn - sn)
        z_t = [Q(1, 2) * (x - y) for x, y in zip(poly_mul_trunc(s_t, s_t, deg), s_t)]
        dz = [z_t[k] - (z_s if k == 0 else Q(0)) for k in range(deg + 1)]
        b_ser = poly_mul_trunc(dz, dz, deg)
        zp_s = Q(1, 2) * (2 * sn * cs - cs)
        zp_t = [Q(1, 2) * (2 * x - y) for x, y in zip(poly_mul_trunc(s_t, c_t, deg), c_t)]
        b_s = [-2 * zp_s * x for x in dz]
        b_t = [2 * x for x in poly_mul_trunc(dz, zp_t, deg)]
        b_st = [-2 * zp_s * x for x in zp_t]
        t1 = [4 * x for x in poly_mul_trunc(poly_mul_trunc(a_ser, a_ser, deg), b_st, deg)]
        t2 = [-2 * x for x in poly_mul_trunc(a_ser, poly_add(
            poly_mul_trunc(a_s, b_t, deg), poly_mul_trunc(a_t, b_s, deg)), deg)]
        t3 = [-2 * x for x in poly_mul_trunc(poly_mul_trunc(a_ser, a_st, deg), b_ser, deg)]
        t4 = [3 * x for x in poly_mul_trunc(poly_mul_trunc(a_s, a_t, deg), b_ser, deg)]
        n_ser = [t1[k] + t2[k] + t3[k] + t4[k] for k in range(deg + 1)]
        require(all(n_ser[k] == 0 for k in range(6)), "no_diag_singularity")

    # 3) Non-diagonal evaluation at (s=0, t=3pi over 2): N = 32 != 0
    # g(0)=(2,0), g'(0)=(0,1), z(0)=0, z'(0)=-1 over 2
    # g(3pi over 2)=(0,-1), g'(3pi over 2)=(2,0), z(3pi over 2)=1, z'(3pi over 2)=0
    dx0, dy0 = Q(-2), Q(-1)
    a0 = dx0 * dx0 + dy0 * dy0
    as0 = -2 * (dx0 * 0 + dy0 * 1)
    at0 = 2 * (dx0 * 2 + dy0 * 0)
    ast0 = -2 * (0 * 2 + 1 * 0)
    b0, bs0, bt0, bst0 = Q(1), Q(1), Q(0), Q(0)
    n_nondiag = 4 * a0 * a0 * bst0 - 2 * a0 * (as0 * bt0 + at0 * bs0) - 2 * a0 * ast0 * b0 + 3 * as0 * at0 * b0
    require(n_nondiag == 32, "nondiag_32")
    return len(eps_list), len(pyth), n_nondiag


MUTANTS = [
    ("d_val == 16 * eps * eps", "d_val == 8 * eps * eps"),
    ("det3(ag) == 0", "det3(ag) == 1"),
    ("n_nondiag == 32", "n_nondiag == 0"),
    ("3 * as0 * at0 * b0", "2 * as0 * at0 * b0"),
    ("[3 * x for x in poly_mul_trunc(poly_mul_trunc(a_s, a_t, deg), b_ser, deg)]",
     "[2 * x for x in poly_mul_trunc(poly_mul_trunc(a_s, a_t, deg), b_ser, deg)]"),
    ("divide(32 * eps * eps, 9 * pow(26 + eps * eps, 2))",
     "divide(32 * eps * eps, 8 * pow(26 + eps * eps, 2))"),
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
    print("ICM2026 Bialy-Mironov wire billiard rigidity OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
