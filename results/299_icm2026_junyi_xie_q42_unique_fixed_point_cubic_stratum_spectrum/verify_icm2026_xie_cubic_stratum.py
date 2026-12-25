"""Independent exact verifier for ICM 2026 Junyi Xie Q4.2 unique-fixed-point cubic rational stratum."""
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


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(a, b, sign=1):
    m = max(len(a), len(b))
    return poly_trim([(a[i] if i < len(a) else Q(0)) + sign * (b[i] if i < len(b) else Q(0)) for i in range(m)])


def poly_mul(a, b):
    res = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return poly_trim(res)


def poly_divmod(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    db = len(b) - 1
    lb = b[-1]
    q = [Q(0)] * max(1, len(a) - db)
    while len(a) - 1 >= db and any(a):
        shift = len(a) - 1 - db
        coef = divide(a[-1], lb)
        q[shift] = coef
        for i in range(db + 1):
            a[shift + i] -= coef * b[i]
        a = poly_trim(a)
    return poly_trim(q), a


def poly_extgcd(a, b):
    r0, r1 = poly_trim(a), poly_trim(b)
    s0, s1 = [Q(1)], [Q(0)]
    while any(r1):
        q, r2 = poly_divmod(r0, r1)
        r0, r1 = r1, r2
        s0, s1 = s1, poly_add(s0, poly_mul(q, s1), -1)
    inv = divide(Q(1), r0[-1])
    return [x * inv for x in r0], [x * inv for x in s0]


def poly_deriv(p):
    return poly_trim([p[i] * i for i in range(1, len(p))]) if len(p) > 1 else [Q(0)]


def mat_charpoly(mat):
    # Faddeev-LeVerrier exact rational characteristic polynomial (ascending powers of lambda)
    n = len(mat)
    eye = [[Q(int(i == j)) for j in range(n)] for i in range(n)]
    r_mat = [row[:] for row in eye]
    coeffs_desc = [Q(1)]
    for k in range(1, n + 1):
        mr = [[sum(mat[i][t] * r_mat[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        ck = -divide(sum(mr[i][i] for i in range(n)), Q(k))
        coeffs_desc.append(ck)
        r_mat = [[mr[i][j] + (ck if i == j else Q(0)) for j in range(n)] for i in range(n)]
    return list(reversed(coeffs_desc))


def check_core():
    # Evaluate F_c(z) = z + 1 over (z^2 + c) at 8 rational parameters (including c=0 and c=-3 over 4)
    cs = (Q(0), Q(-3, 4), Q(1), Q(-1), Q(1, 2), Q(2), Q(-2), Q(3, 5))
    for c in cs:
        p = [c, Q(0), Q(1)]
        a1 = poly_add(poly_mul([Q(0), Q(1)], p), [Q(1)])
        b1 = p
        # Compose F_c(F_c(z)) = A2 over B2:
        # F(A1 over B1) = A1 over B1 + B1^2 over (A1^2 + c*B1^2)
        den_in = poly_add(poly_mul(a1, a1), [c * x for x in poly_mul(b1, b1)])
        a2 = poly_add(poly_mul(a1, den_in), poly_mul(b1, poly_mul(b1, b1)))
        b2 = poly_mul(b1, den_in)
        n_poly = poly_add(a2, poly_mul([Q(0), Q(1)], b2), -1)
        require(len(n_poly) == 7 and n_poly[-1] == 2, "deg6_n")
        g_gcd, _ = poly_extgcd(n_poly, b2)
        require(g_gcd == [Q(1)], "coprime_nb2")
        # Derivative (A2' B2 - A2 B2') over B2^2 modulo N
        num_d = poly_add(poly_mul(poly_deriv(a2), b2), poly_mul(a2, poly_deriv(b2)), -1)
        den_d = poly_mul(b2, b2)
        _, inv_d = poly_extgcd(den_d, n_poly)
        _, mult_op = poly_divmod(poly_mul(num_d, inv_d), n_poly)
        # Build 6x6 multiplication matrix of mult_op on Q[z] mod (N)
        cols = []
        for j in range(6):
            basis = [Q(0)] * j + [Q(1)]
            _, rem = poly_divmod(poly_mul(mult_op, basis), n_poly)
            cols.append(rem + [Q(0)] * (6 - len(rem)))
        mat = [[cols[j][i] for j in range(6)] for i in range(6)]
        cp = mat_charpoly(mat)
        # Expected D_t(Lambda - 9)^2 where t = c^3
        t = c * c * c
        # D_t(U) = U^3 - (12 + 64t) U^2 + 48 U - 64 with U = Lambda - 9
        u_poly = [Q(-9), Q(1)]
        u2 = poly_mul(u_poly, u_poly)
        u3 = poly_mul(u2, u_poly)
        dt = poly_add(poly_add(u3, [-(12 + 64 * t) * x for x in u2]), poly_add([48 * x for x in u_poly], [Q(-64)]))
        want = poly_mul(dt, dt)
        require(cp == want, "charpoly_match")
        # Total trace of S2 = 4 (from infinity) + (-cp[5]) = 82 + 128*c^3
        require(4 - cp[5] == 82 + 128 * t, "trace_formula")
        if c == 0:
            # P2 finite part = (Lambda - 13)^6
            p13 = [Q(1)]
            for _ in range(6):
                p13 = poly_mul(p13, [Q(-13), Q(1)])
            require(cp == p13, "bifurcation_c0")
        if c == Q(-3, 4):
            # P2 finite part = (Lambda - 1)^4 * (Lambda - 10)^2
            p_bif = poly_mul(poly_mul([Q(-1), Q(1)], [Q(-1), Q(1)]), poly_mul([Q(-1), Q(1)], [Q(-1), Q(1)]))
            p_bif = poly_mul(p_bif, poly_mul([Q(-10), Q(1)], [Q(-10), Q(1)]))
            require(cp == p_bif, "bifurcation_m3_4")
        # Exact discriminant of D_t(U): -2^20 * t^2 * (27 + 64*t)
        a_c, b_c, c_c, d_c = Q(1), -(12 + 64 * t), Q(48), Q(-64)
        disc = (
            18 * a_c * b_c * c_c * d_c - 4 * pow(b_c, 3) * d_c
            + b_c * b_c * c_c * c_c - 4 * a_c * pow(c_c, 3) - 27 * a_c * a_c * d_c * d_c
        )
        require(disc == -pow(2, 20) * t * t * (27 + 64 * t), "disc_exact")
    return len(cs)


MUTANTS = [
    ("82 + 128 * t", "82 + 64 * t"),
    ("[Q(-9), Q(1)]", "[Q(-8), Q(1)]"),
    ("[-(12 + 64 * t) * x for x in u2]", "[-(12 + 32 * t) * x for x in u2]"),
    ("-pow(2, 20) * t * t * (27 + 64 * t)", "-pow(2, 19) * t * t * (27 + 64 * t)"),
    ("poly_mul([Q(-10), Q(1)], [Q(-10), Q(1)])", "poly_mul([Q(-11), Q(1)], [Q(-10), Q(1)])"),
    ("[Q(-13), Q(1)]", "[Q(-12), Q(1)]"),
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
    print("ICM2026 Junyi Xie Q4.2 cubic stratum OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
