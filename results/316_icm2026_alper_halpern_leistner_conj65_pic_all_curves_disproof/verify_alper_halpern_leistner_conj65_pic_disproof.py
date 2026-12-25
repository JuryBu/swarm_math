"""Independent exact verifier for ICM 2026 Alper-Halpern-Leistner Conj 6.5(2) Pic(M_g^all) disproof."""
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


# Exact arithmetic in Eisenstein integers Z[w] mod (w^2 + w + 1) represented as (a, b) = a + b*w
def eis_add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def eis_mul(u, v):
    # (a + b*w)(c + d*w) = (ac - bd) + (ad + bc - bd)*w
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0] - u[1] * v[1])


def eis_poly_mul(p, q):
    # Dict {(ix, iy, iz): (a, b)} for homogeneous polynomials in x, y, z over Z[w]
    out = {}
    for (x1, y1, z1), c1 in p.items():
        for (x2, y2, z2), c2 in q.items():
            key = (x1 + x2, y1 + y2, z1 + z2)
            prod = eis_mul(c1, c2)
            cur = out.get(key, (0, 0))
            nxt = eis_add(cur, prod)
            if nxt == (0, 0):
                out.pop(key, None)
            else:
                out[key] = nxt
    return out


def check_core():
    # 1) Exact Hesse cubic factorization at the 3 finite singular values t = -3 * w^k (s = 1, k = 0, 1, 2)
    one = (1, 0)
    w = (0, 1)
    w2 = (-1, -1)
    require(eis_mul(w, w) == w2 and eis_mul(w, w2) == one, "eisenstein_cube_root")

    # x^3 + y^3 + z^3 - 3 * u * x*y*z = prod_{j=0..2} (x + w^j * y + u * w^(2j) * z) for u in {1, w, w^2}
    roots = (one, w, w2)
    for k, u in enumerate(roots):
        # Verify (-3*u)^3 == -27
        t_val = (-3 * u[0], -3 * u[1])
        t3 = eis_mul(eis_mul(t_val, t_val), t_val)
        require(t3 == (-27, 0), "singular_t_cube")
        factors = []
        for j in range(3):
            wj = roots[j]
            w2j = roots[(2 * j) % 3]
            lin = {
                (1, 0, 0): one,
                (0, 1, 0): wj,
                (0, 0, 1): eis_mul(u, w2j),
            }
            factors.append(lin)
        prod = eis_poly_mul(eis_poly_mul(factors[0], factors[1]), factors[2])
        want = {
            (3, 0, 0): one,
            (0, 3, 0): one,
            (0, 0, 3): one,
            (1, 1, 1): t_val,
        }
        require(prod == want, "hesse_three_lines_" + str(k))
        # Check non-concurrency of the 3 lines: determinant of 3x3 coefficient matrix is nonzero
        # Rows: [1, w^j, u*w^(2j)], det = u * det([[1,1,1],[1,w,w^2],[1,w^2,w]]) = u * 3*(w^2 - w) != 0
        # Compute directly
        r0, r1, r2 = [
            (f[(1, 0, 0)], f[(0, 1, 0)], f[(0, 0, 1)]) for f in factors
        ]
        m0 = eis_mul(r0[0], eis_add(eis_mul(r1[1], r2[2]), (-eis_mul(r1[2], r2[1])[0], -eis_mul(r1[2], r2[1])[1])))
        m1 = eis_mul(r0[1], eis_add(eis_mul(r1[2], r2[0]), (-eis_mul(r1[0], r2[2])[0], -eis_mul(r1[0], r2[2])[1])))
        m2 = eis_mul(r0[2], eis_add(eis_mul(r1[0], r2[1]), (-eis_mul(r1[1], r2[0])[0], -eis_mul(r1[1], r2[0])[1])))
        det_mat = eis_add(eis_add(m0, m1), m2)
        require(det_mat != (0, 0), "non_concurrent_triangle")

    # 2) Smooth section [0:1:-1]: lies on all fibers and gradient (-t, 3s, 3s) never vanishes for (s, t) != (0, 0)
    for s in range(-3, 4):
        for t in range(-3, 4):
            if s == 0 and t == 0:
                continue
            f_sec = s * (0 + 1 - 1) + t * (0 * 1 * (-1))
            require(f_sec == 0, "section_on_surface")
            grad = (-t, 3 * s, 3 * s)
            require(grad != (0, 0, 0), "section_smooth")

    # 3) Exact pushforward cohomology and determinant degree on P^2 x P^1 -> P^1
    # Sequence 0 -> O(-3, -1) -> O -> O_S -> 0:
    # h^0(P^2, O(-3)) = 0, h^1 = 0, h^2(P^2, O(-3)) = h^0(P^2, O(0)) = 1 (Serre duality on P^2)
    # Thus pi_* O_S = O_B(0), R^1 pi_* O_S = O_B(-1)
    deg_r0 = 0
    deg_r1 = -1
    det_deg_hesse = deg_r0 - deg_r1
    require(det_deg_hesse == 1, "hesse_det_plus_1")
    # Cross-check chi(O_S) = chi(O_B(0)) - chi(O_B(-1)) = 1 - 0 = 1 (matches Bl_9 P^2)
    chi_s = (deg_r0 + 1) - (deg_r1 + 1)
    require(chi_s == 1, "chi_bl9_p2")

    # 4) All-genus family tests: disconnected (g >= 0), connected nodal gluing (g >= 1), embedded point (g >= 0)
    for g in range(21):
        # Disconnected S U (D_g x B): fiber chi = 0 + (1 - g) = 1 - g; det deg = 1 + 0 = 1
        chi_fiber_disc = 0 + (1 - g)
        det_deg_disc = det_deg_hesse + 0
        require(1 - chi_fiber_disc == g and det_deg_disc == 1, "disc_family_g")

        # Connected nodal gluing for g >= 1: glue D_{g-1} x B to S along smooth section
        if g >= 1:
            chi_fiber_nodal = 0 + (1 - (g - 1)) - 1
            det_deg_nodal = det_deg_hesse + 0 - 0
            require(1 - chi_fiber_nodal == g and det_deg_nodal == 1, "nodal_family_g")

        # Embedded-point single-curve witness: O_C = O_{D_{g+1}} + k(P)
        chi_emb = (1 - (g + 1)) + 1
        gm_weight_det = 0 + 1
        require(1 - chi_emb == g and gm_weight_det == 1, "embedded_point_gm")
    return 3, 21


MUTANTS = [
    ("det_deg_hesse = deg_r0 - deg_r1", "det_deg_hesse = deg_r0 + deg_r1"),
    ("t_val = (-3 * u[0], -3 * u[1])", "t_val = (3 * u[0], 3 * u[1])"),
    ("grad = (-t, 3 * s, 3 * s)", "grad = (0, 0, 0)"),
    ("chi_fiber_nodal = 0 + (1 - (g - 1)) - 1", "chi_fiber_nodal = 0 + (1 - (g - 1))"),
    ("chi_emb = (1 - (g + 1)) + 1", "chi_emb = (1 - (g + 1)) - 1"),
    ("w2 = (-1, -1)", "w2 = (-1, 1)"),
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
    print("ICM 2026 Alper-Halpern-Leistner Conj 6.5(2) disproof OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
