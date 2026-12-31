"""Independent zero-shared-code finite witness verifier for Geometriae Dedicata 220 (2026) Q2.17.

Verifies four orthogonal algebraic and metric mechanisms of the proof:
  1. Non-geodesic left-invariant integer metric on G2 = (Z x C3) |x C2 explicitly separating
     the three distinct subgroups H = ker(G2 -> Sym(D)), K_D = {g : h(g)=0 for all h in D},
     and N = H cap K_D (strictly N < K_D, N < H, K_D not subset of H, [K_D:N] = [G2:H] = 2),
     plus non-geodesicity, left-increment identity, and component-formula exactness.
  2. Non-abelian order-24 finite normal kernel N = Q8 x C3 inside the central quotient
     W = Q8 |x_rho (Heis_3(Z) / 3Z) where rho(u, v, z) = Ad(i^u j^v) in Inn(Q8) = C2 x C2:
     explicitly exercises BOTH steps of the rank >= 2 lift: (a) taking powers to centralize
     non-abelian N via W -> Aut(N), and (b) taking commutator-order power m=3 to obtain
     commuting independent generators of Z^2.
  3. Rectangular exterior connectivity on Z^2 minus [-R1, R1] x [-R2, R2] via explicit BFS and
     exact symmetric-pair upper bound L(x) + L(-x) = 2c on exterior points.
  4. A posteriori quasi-isometry and boundary unboundedness on non-geodesic scaled Z (2|x-y|).
Python 3.9+ standard library only.
"""
import ast
import subprocess
import sys
import tempfile
from collections import deque
from pathlib import Path

for _stream in (sys.stdout, sys.stderr):
    _stream.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


# ---- 1. Non-geodesic metric on G2 = (Z x C3) |x C2 separating H, K_D, and N ----
# Elements are (n, r, e) with n in Z, r in {0,1,2}, e in {0,1}.
# Multiplication: (n1, r1, e1) * (n2, r2, e2) = (n1 + (-1)^e1 * n2, (r1 + r2) % 3, (e1 + e2) % 2)
def g2_mul(g, h):
    n1, r1, e1 = g
    n2, r2, e2 = h
    sign = 1 if e1 == 0 else -1
    return (n1 + sign * n2, (r1 + r2) % 3, (e1 + e2) % 2)


def g2_inv(g):
    n, r, e = g
    n_inv = -n if e == 0 else n
    return (n_inv, (-r) % 3, e)


def g2_len(g):
    """Non-geodesic proper symmetric length: max(4|n|, 2*(r!=0), 3*e)."""
    n, r, e = g
    a = 4 * abs(n)
    b = 2 if r != 0 else 0
    c = 3 if e != 0 else 0
    return max(a, b, c)


def g2_dist(g, x):
    return g2_len(g2_mul(g2_inv(g), x))


def g2_bx(g, y):
    return g2_dist(g, y) - g2_len(g)


def g2_limit(sigma, y):
    """Limiting horofunction h_sigma for sigma in (+1, -1): h_sigma(n, r, e) = -4 * sigma * n."""
    return -4 * sigma * y[0]


def g2_act(s, fn, y):
    si = g2_inv(s)
    return fn(g2_mul(si, y)) - fn(si)


def verify_three_subgroups_separation():
    """Verify triangle inequality, non-geodesicity, and strict H != K_D != N separation."""
    id_el = (0, 0, 0)
    box = [(n, r, e) for n in range(-3, 4) for r in range(3) for e in range(2)]
    # Check group laws, left invariance, symmetry, and non-geodesicity
    for g in box:
        need(g2_mul(g, g2_inv(g)) == id_el and g2_mul(g2_inv(g), g) == id_el, "g2_inverse")
        need(g2_len(g2_inv(g)) == g2_len(g), "g2_len_sym")
    # Non-geodesic witness: (1, 0, 0) has length 4, yet no element y has L(y)=1 (min nonzero len is 2)
    min_nonzero = min(g2_len(g) for g in box if g != id_el)
    need(min_nonzero == 2 and g2_len((1, 0, 0)) == 4, "g2_nongeodesic_gap")
    # Check triangle inequality on a centered sub-box
    sub = [(n, r, e) for n in range(-2, 3) for r in range(3) for e in range(2)]
    for x in sub:
        for y in sub:
            need(g2_len(g2_mul(x, y)) <= g2_len(x) + g2_len(y), "g2_subadditive")
    # Check tail convergence to h_+ and h_- on box
    for tail_n in (-15, 15):
        sigma = 1 if tail_n > 0 else -1
        for r0 in range(3):
            for e0 in range(2):
                g = (tail_n, r0, e0)
                for y in box:
                    need(g2_bx(g, y) == g2_limit(sigma, y), "g2_tail_limit_exact")
    # Compute H (fixes both h_+ and h_-), K_D (vanishes under both), and N = H cap K_D on box
    h_sub = []
    kd_sub = []
    for s in box:
        fixes_d = True
        for sigma in (1, -1):
            for y in sub:
                if g2_act(s, lambda z, sg=sigma: g2_limit(sg, z), y) != g2_limit(sigma, y):
                    fixes_d = False
                    break
        if fixes_d:
            h_sub.append(s)
        if g2_limit(1, s) == 0 and g2_limit(-1, s) == 0:
            kd_sub.append(s)
    n_sub = [s for s in h_sub if s in kd_sub]
    # Exact cardinalities on box n in [-3..3]: |H|=21, |K_D|=6, |N|=3
    need(len(h_sub) == 21 and len(kd_sub) == 6 and len(n_sub) == 3, "subgroup_sizes_exact")
    # Witness tau = (0, 0, 1) lies in K_D \ H, showing N < K_D and K_D not subset H
    tau = (0, 0, 1)
    need(tau in kd_sub and tau not in h_sub and tau not in n_sub, "tau_separates_KD_and_H")
    # Verify [K_D : N] = 2 = [G2 : H]
    need(len(kd_sub) == 2 * len(n_sub) and len(box) == 2 * len(h_sub), "index_bound_tight")
    # Verify left-increment identity L(s*x) - L(x) = b_x(s^-1) on non-abelian element s=(1,0,1)
    s_flip = (1, 0, 1)
    x_pos = (10, 0, 0)
    inc_flip = g2_len(g2_mul(s_flip, x_pos)) - g2_len(x_pos)
    need(inc_flip == g2_bx(x_pos, g2_inv(s_flip)) and inc_flip == -4, "g2_nonabelian_left_inc")
    # Verify left-increment identity L(s*x) - L(x) = -chi_h(s) on exterior H-points
    for s in h_sub:
        if abs(s[0]) <= 1:
            for x in ((10, 1, 0), (-10, 2, 0)):
                sigma = 1 if x[0] > 0 else -1
                inc = g2_len(g2_mul(s, x)) - g2_len(x)
                need(inc == -g2_limit(sigma, s), "g2_left_increment")
                need(g2_len(x) + g2_limit(sigma, x) == 0, "g2_component_const")
    return len(h_sub), len(kd_sub), len(n_sub)


# ---- 2. Non-abelian order-24 finite normal kernel N = Q8 x C3 in Q8 |x (Heis_3(Z)/3Z) ----
# Q8 elements encoded as (sign, idx) with sign in (+1, -1), idx in {0:1, 1:i, 2:j, 3:k}
Q8_TABLE = {
    (0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3),
    (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
    (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
    (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0),
}


def q8_mul(p, q):
    s1, i1 = p
    s2, i2 = q
    s3, i3 = Q8_TABLE[(i1, i2)]
    return (s1 * s2 * s3, i3)


def q8_inv(p):
    s, i = p
    return (s, 0) if i == 0 else (-s, i)


def q8_conj_by_uv(q, u, v):
    """Apply rho(u, v) = Ad(i^u j^v) in Inn(Q8) = C2 x C2 to q in Q8."""
    # Ad(i) flips j, k; Ad(j) flips i, k
    s, idx = q
    if (u % 2) == 1 and idx in (2, 3):
        s = -s
    if (v % 2) == 1 and idx in (1, 3):
        s = -s
    return (s, idx)


def w_mul(x, y):
    """Multiply in W = Q8 |x_rho (Heis_3(Z)/3Z): elements are (q, u, v, z) with z mod 3."""
    q1, u1, v1, z1 = x
    q2, u2, v2, z2 = y
    q_new = q8_mul(q1, q8_conj_by_uv(q2, u1, v1))
    return (q_new, u1 + u2, v1 + v2, (z1 + z2 + u1 * v2) % 3)


def w_inv(x):
    q, u, v, z = x
    q_inv = q8_conj_by_uv(q8_inv(q), -u, -v)
    return (q_inv, -u, -v, (u * v - z) % 3)


def w_pow(x, k):
    acc = ((1, 0), 0, 0, 0)
    if k < 0:
        x = w_inv(x)
        k = -k
    for _ in range(k):
        acc = w_mul(acc, x)
    return acc


def w_comm(x, y):
    return w_mul(w_mul(x, y), w_mul(w_inv(x), w_inv(y)))


def verify_nonabelian_kernel_z2_lift():
    """Verify Aut(N) power-centralization and commutator-order step on order-24 non-abelian N."""
    id_w = ((1, 0), 0, 0, 0)
    q8_all = [(s, i) for s in (1, -1) for i in range(4)]
    kernel_n = [(q, 0, 0, z) for q in q8_all for z in range(3)]
    need(len(kernel_n) == 24, "kernel_order_24")
    # Confirm N is genuinely non-abelian: (i,0,0,0)*(j,0,0,0) != (j,0,0,0)*(i,0,0,0)
    ni = ((1, 1), 0, 0, 0)
    nj = ((1, 2), 0, 0, 0)
    need(w_mul(ni, nj) != w_mul(nj, ni), "kernel_nonabelian")
    # Check W associativity and inverse on sample generators + N
    a = ((1, 0), 1, 0, 0)
    b = ((1, 0), 0, 1, 0)
    for g in (a, b, ni, nj, w_mul(a, b), w_mul(a, nj), w_mul(b, ni)):
        need(w_mul(g, w_inv(g)) == id_w and w_mul(w_inv(g), g) == id_w, "w_inverse")
    for x in (a, b, ni):
        for y in (a, b, nj):
            for z in (ni, nj, ((1, 0), 0, 0, 1)):
                need(w_mul(w_mul(x, y), z) == w_mul(x, w_mul(y, z)), "w_assoc")
    # Step 1: Neither a nor b centralizes N; specifically a acts as Ad(i) and b as Ad(j)
    need(
        w_mul(w_mul(a, ni), w_inv(a)) == ni and w_mul(w_mul(a, nj), w_inv(a)) == ((-1, 2), 0, 0, 0),
        "a_acts_as_Ad_i",
    )
    need(
        w_mul(w_mul(b, nj), w_inv(b)) == nj and w_mul(w_mul(b, ni), w_inv(b)) == ((-1, 1), 0, 0, 0),
        "b_acts_as_Ad_j",
    )
    a_cent = all(w_mul(a, n) == w_mul(n, a) for n in kernel_n)
    b_cent = all(w_mul(b, n) == w_mul(n, b) for n in kernel_n)
    need((not a_cent) and (not b_cent), "raw_lifts_do_not_centralize_N")
    # Replacing by positive power 2 makes both a1=a^2 and b1=b^2 centralize all 24 elements of N!
    a1 = w_pow(a, 2)
    b1 = w_pow(b, 2)
    need(all(w_mul(a1, n) == w_mul(n, a1) for n in kernel_n), "a1_centralizes_N")
    need(all(w_mul(b1, n) == w_mul(n, b1) for n in kernel_n), "b1_centralizes_N")
    # Step 2: Their commutator c = [a1, b1] lies in N, is STILL nontrivial, of order m=3!
    c = w_comm(a1, b1)
    need(c in kernel_n and c != id_w, "commutator_nontrivial_in_N")
    need(w_pow(c, 3) == id_w and w_pow(c, 2) != id_w, "commutator_order_3")
    # Induction identity a1^k * b1 * a1^-k == c^k * b1 for k=1..4
    for k in range(1, 5):
        lhs = w_mul(w_mul(w_pow(a1, k), b1), w_inv(w_pow(a1, k)))
        rhs = w_mul(w_pow(c, k), b1)
        need(lhs == rhs, "commutator_induction")
    # Taking m=3 power yields a2 = a1^3 = a^6 commuting with b1 and generating Z^2
    a2 = w_pow(a1, 3)
    need(w_comm(a2, b1) == id_w, "lifted_z2_commutes")
    # Verify (u, v) image determinant of a2=(6,0) and b1=(0,2) is 12 != 0 (linearly independent)
    det_uv = a2[1] * b1[2] - a2[2] * b1[1]
    need(det_uv == 12, "lifted_z2_independent")
    return len(kernel_n), det_uv


# ---- 3. Rectangular Exterior Connectivity & Rank-2 Symmetric-Pair Obstruction ----
def verify_rectangular_exterior_and_obstruction():
    """Verify single exterior component outside arbitrary rectangle [-R1, R1] x [-R2, R2]."""
    checked_rects = 0
    for r1, r2, bound in ((1, 2, 5), (2, 1, 5), (2, 3, 6)):
        ext = {
            (x, y)
            for x in range(-bound, bound + 1)
            for y in range(-bound, bound + 1)
            if abs(x) > r1 or abs(y) > r2
        }
        start = (r1 + 1, 0)
        need(start in ext, "rect_start_in_ext")
        vis = {start}
        dq = deque([start])
        while dq:
            ux, uy = dq.popleft()
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nb = (ux + dx, uy + dy)
                if nb in ext and nb not in vis:
                    vis.add(nb)
                    dq.append(nb)
        need(vis == ext, "rect_exterior_single_component")
        # For every exterior x, -x is also exterior; verify L(x) + L(-x) = 2c obstruction
        for x, y in ext:
            need((-x, -y) in ext, "rect_exterior_symmetric")
        for p, q, c in ((2, -3, 7), (0, 0, 5), (-1, 4, 3)):
            for x, y in ext:
                val_pos = c - (p * x + q * y)
                val_neg = c - (p * (-x) + q * (-y))
                need(val_pos + val_neg == 2 * c, "affine_pair_sum_2c")
                # Nonnegativity would trap L(x) <= 2c on all of ext; check non-zero chi goes negative
            if p != 0 or q != 0:
                min_v = min(c - (p * x + q * y) for x, y in ext)
                need(min_v < 0, "nonzero_char_violates_nonneg")
        checked_rects += 1
    return checked_rects


# ---- 4. A Posteriori Non-Geodesic Scaled-Z Quasi-Isometry & Unbounded Boundary ----
def verify_scaled_z_nongeodesic():
    """Verify d(x,y) = 2|x-y| on Z is non-geodesic, finite-boundary (|D|=2), and QI to word metric."""
    pts = list(range(-8, 9))
    d2 = lambda a, b: 2 * abs(a - b)
    # Non-geodesic: d2(0, 1) = 2, no point at distance 1
    need(min(d2(0, x) for x in pts if x != 0) == 2, "scaled_z_nongeodesic")
    # Tail convergence to two unbounded boundary functions h_+(y) = -2y, h_-(y) = 2y
    h_pos = tuple(d2(20, y) - d2(20, 0) for y in pts)
    h_neg = tuple(d2(-20, y) - d2(-20, 0) for y in pts)
    need(h_pos == tuple(-2 * y for y in pts), "scaled_z_hpos")
    need(h_neg == tuple(2 * y for y in pts), "scaled_z_hneg")
    need(h_pos != h_neg, "scaled_z_two_boundary_pts")
    # Quasi-isometry ratio exactly 2 with word metric |x-y|
    for x in pts:
        need(d2(0, x) == 2 * abs(x), "scaled_z_qi_exact")
    return 2


def audit_source():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(not isinstance(node, ast.Div), "no_ast_div")
        need(not isinstance(node, ast.Assert), "no_assert")
        if isinstance(node, ast.Attribute):
            need(node.attr != "write_text", "no_write_text")


def run_all(verbose=True):
    audit_source()
    nh, nkd, nn = verify_three_subgroups_separation()
    kord, det_uv = verify_nonabelian_kernel_z2_lift()
    rects = verify_rectangular_exterior_and_obstruction()
    bdry_n = verify_scaled_z_nongeodesic()
    if verbose:
        print("INDEP_SUBGROUPS H=%d KD=%d N=%d sep=PASS" % (nh, nkd, nn))
        print("INDEP_NONABELIAN_LIFT N_ord=%d det=%d Z2_lift=PASS" % (kord, det_uv))
        print("INDEP_RECT_EXT rects=%d scaled_Z_D=%d" % (rects, bdry_n))


# MUTATION_MARKER
MUTANTS = [
    ("sign = 1 if e1 == 0 else -1", "sign = 1"),
    ("n_inv = -n if e == 0 else n", "n_inv = -n"),
    ("a = 4 * abs(n)", "a = 3 * abs(n)"),
    ("b = 2 if r != 0 else 0", "b = 1 if r != 0 else 0"),
    ("c = 3 if e != 0 else 0", "c = 1 if e != 0 else 0"),
    ("return -4 * sigma * y[0]", "return 4 * sigma * y[0]"),
    ("return fn(g2_mul(si, y)) - fn(si)", "return fn(g2_mul(si, y))"),
    ("if g2_limit(1, s) == 0 and g2_limit(-1, s) == 0:",
     "if g2_limit(1, s) == 0 and g2_limit(-1, s) == 0 and s[2] == 0:"),
    ("n_sub = [s for s in h_sub if s in kd_sub]",
     "n_sub = [s for s in h_sub if s[2] == 1]"),
    ("inc_flip = g2_len(g2_mul(s_flip, x_pos)) - g2_len(x_pos)",
     "inc_flip = g2_len(g2_mul(x_pos, s_flip)) - g2_len(x_pos)"),
    ("if (u % 2) == 1 and idx in (2, 3):", "if (u % 2) == 1 and idx in (1, 3):"),
    ("if (v % 2) == 1 and idx in (1, 3):", "if (v % 2) == 1 and idx in (2, 3):"),
    ("return (q_new, u1 + u2, v1 + v2, (z1 + z2 + u1 * v2) % 3)",
     "return (q_new, u1 + u2, v1 + v2, (z1 + z2) % 3)"),
    ("return (q_inv, -u, -v, (u * v - z) % 3)", "return (q_inv, -u, -v, (-z) % 3)"),
    ("a1 = w_pow(a, 2)", "a1 = w_pow(a, 1)"),
    ("b1 = w_pow(b, 2)", "b1 = w_pow(b, 1)"),
    ("a2 = w_pow(a1, 3)", "a2 = w_pow(a1, 2)"),
    ("det_uv = a2[1] * b1[2] - a2[2] * b1[1]", "det_uv = a2[1] * b1[1] - a2[2] * b1[2]"),
    ("if abs(x) > r1 or abs(y) > r2", "if abs(x) > r1 and abs(y) > r2"),
    ("for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):",
     "for dx, dy in ((1, 0), (-1, 0), (0, 1)):"),
    ("val_neg = c - (p * (-x) + q * (-y))", "val_neg = c - (p * x + q * y)"),
    ("d2 = lambda a, b: 2 * abs(a - b)", "d2 = lambda a, b: abs(a - b)"),
]


def child_flags():
    return (
        int(sys.flags.dont_write_bytecode),
        int(sys.flags.no_site),
        int(sys.flags.optimize),
    )


def run_mutations():
    raw = Path(__file__).read_bytes()
    marker = b"# MUTATION_MARKER"
    head, tail = raw.split(marker, 1)
    f_b, f_s, f_o = child_flags()
    cmd_base = [sys.executable]
    if f_b:
        cmd_base.append("-B")
    if f_s:
        cmd_base.append("-S")
    if f_o:
        cmd_base.append("-" + "O" * f_o)
    sig = "%d,%d,%d" % (f_b, f_s, f_o)
    drv_src = (
        "import importlib.util, sys\n"
        "sp = importlib.util.spec_from_file_location('cand', sys.argv[1])\n"
        "m = importlib.util.module_from_spec(sp)\n"
        "sp.loader.exec_module(m)\n"
        "fb, fs, fo = m.child_flags()\n"
        "if sys.argv[2] != '%d,%d,%d' % (fb, fs, fo):\n"
        "    sys.exit(53)\n"
        "try:\n"
        "    m.run_all(verbose=False)\n"
        "except m.Fail as exc:\n"
        "    print('FAIL: %s' % exc)\n"
        "    sys.exit(41)\n"
        "print('PASS')\n"
    )
    with tempfile.TemporaryDirectory(prefix="indep-mbdry-mut-") as td:
        target = Path(td).joinpath("mut_trial.py")
        drv = Path(td).joinpath("run_mut.py")
        drv.write_bytes(drv_src.encode("ascii"))
        cmd = cmd_base + [str(drv), str(target), sig]
        target.write_bytes(raw)
        base = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
        need(base.returncode == 0 and base.stdout == b"PASS\n" and base.stderr == b"", "baseline_failed")
        killed = 0
        for idx, (old_s, new_s) in enumerate(MUTANTS, 1):
            old_b = old_s.encode("ascii")
            new_b = new_s.encode("ascii")
            need(head.count(old_b) == 1, "mutant_locate_%d" % idx)
            mut_bytes = head.replace(old_b, new_b, 1) + marker + tail
            diff_lines = sum(1 for x, y in zip(raw.splitlines(), mut_bytes.splitlines()) if x != y)
            need(diff_lines == 1 and raw.count(b"\n") == mut_bytes.count(b"\n"), "mutant_multiline_%d" % idx)
            target.write_bytes(mut_bytes)
            res = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
            if res.returncode == 41 and res.stdout.startswith(b"FAIL: ") and res.stderr == b"":
                killed += 1
            else:
                raise Fail("mutant_surv_%d_rc_%d" % (idx, res.returncode))
    print("INDEP_MUTATIONS_KILLED %d/%d" % (killed, len(MUTANTS)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()
    elif not sys.argv[1:]:
        run_all(verbose=True)
    else:
        sys.exit(2)
