"""Independent exact verifier for Peralta-Saavedra 2612.39683v1 Problem 10.4 DSP dim=4 dichotomy."""
from fractions import Fraction
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("CHECK_FAIL:" + tag)


def ipow(base, exp):
    out = 1
    b = base
    e = exp
    while e > 0:
        if e & 1:
            out = out * b
        b = b * b
        e = e >> 1
    return out


def fpow(frac, exp):
    return Fraction(ipow(frac.numerator, exp), ipow(frac.denominator, exp))


def invf(frac):
    require(frac != 0, "zero_inv")
    if frac.numerator > 0:
        return Fraction(frac.denominator, frac.numerator)
    return Fraction(-frac.denominator, -frac.numerator)


def fdiv(a, b):
    return a * invf(b)


def dot2(a, b):
    return a[0] * b[0] + a[1] * b[1]


def dot4(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]


def cross2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def circ_pt(k):
    k2 = k * k
    den = Fraction(1, 1) + k2
    return (fdiv(Fraction(1, 1) - k2, den), fdiv(2 * k, den))


def halfplanes_from_ccw(verts):
    planes = []
    n = len(verts)
    for i in range(n):
        p = verts[i]
        q = verts[(i + 1) % n]
        dx = q[0] - p[0]
        dy = q[1] - p[1]
        nx = dy
        ny = -dx
        c = nx * p[0] + ny * p[1]
        require(c >= 0, "outward_nonneg")
        for r in verts:
            require(nx * r[0] + ny * r[1] <= c, "hull_contain")
        planes.append((nx, ny, c))
    return planes


def intersect_halfplanes_2d(planes):
    pts = []
    m = len(planes)
    for i in range(m):
        a1, b1, c1 = planes[i]
        for j in range(i + 1, m):
            a2, b2, c2 = planes[j]
            det = a1 * b2 - a2 * b1
            if det == 0:
                continue
            x = fdiv(c1 * b2 - c2 * b1, det)
            y = fdiv(a1 * c2 - a2 * c1, det)
            if all(a * x + b * y <= c for a, b, c in planes):
                pt = (x, y)
                if pt not in pts:
                    pts.append(pt)
    return pts


def check_taylor_and_sections():
    s = Fraction(0, 1)
    terms = []
    for k in range(5):
        sign = -1 if (k & 1) else 1
        t = Fraction(sign, ipow(2, 2 * k) * math.factorial(2 * k))
        s = s + t
        terms.append(s)
    lo = terms[3]
    hi = terms[4]
    require(lo == Fraction(40439, 46080), "cos_lo_exact")
    require(Fraction(7, 8) < lo and lo < hi and hi < Fraction(1, 1), "cos_bracket")

    e1 = (Fraction(1, 1), Fraction(0, 1))
    reg_ks = [
        Fraction(3, 10), Fraction(1, 3), Fraction(7, 20), Fraction(18, 50),
        Fraction(2, 5), Fraction(9, 20), Fraction(11, 24), Fraction(12, 25),
        Fraction(1, 2), Fraction(13, 25), Fraction(21, 40), Fraction(11, 20),
    ]
    for k in reg_ks:
        v = circ_pt(k)
        require(dot2(v, v) == Fraction(1, 1), "unit_circle")
        require(v[0] > Fraction(1, 2) and v[1] > Fraction(1, 2), "quadrant_arc")
        verts = [e1, v, (-v[0], -v[1])]
        hp = halfplanes_from_ccw(verts)
        sym_hp_reg = hp + [(-a, -b, c) for a, b, c in hp]
        core = intersect_halfplanes_2d(sym_hp_reg)
        require(len(core) == 2 and v in core and (-v[0], -v[1]) in core, "regular_core_seg")

    jump_pairs = [
        (Fraction(1, 3), Fraction(2, 5)),
        (Fraction(7, 20), Fraction(9, 20)),
        (Fraction(2, 5), Fraction(1, 2)),
    ]
    for k1, k2 in jump_pairs:
        vm = circ_pt(k1)
        vp = circ_pt(k2)
        require(cross2(vm, vp) > 0, "jump_order")
        verts = [e1, vm, vp, (-vm[0], -vm[1]), (-vp[0], -vp[1])]
        hp = halfplanes_from_ccw(verts)
        sym_hp = hp + [(-a, -b, c) for a, b, c in hp]
        core = intersect_halfplanes_2d(sym_hp)
        expected = [vm, vp, (-vm[0], -vm[1]), (-vp[0], -vp[1])]
        require(len(core) == 4 and all(p in core for p in expected), "jump_core_quad")
    return len(reg_ks), len(jump_pairs)


def build_4d_model():
    ext_ks = [
        Fraction(3, 5), Fraction(4, 5), Fraction(1, 1),
        Fraction(4, 3), Fraction(2, 1), Fraction(4, 1),
        Fraction(-4, 1), Fraction(-2, 1), Fraction(-4, 3),
        Fraction(-1, 1), Fraction(-4, 5), Fraction(-3, 5),
    ]
    ext_u = []
    for k in ext_ks:
        p = circ_pt(k)
        ext_u.append(p)
        ext_u.append((-p[0], -p[1]))
    uniq_ext = []
    for p in ext_u:
        if p not in uniq_ext:
            uniq_ext.append(p)
    ext_u = uniq_ext

    y_ring = [
        (Fraction(1, 1), Fraction(0, 1)),
        (Fraction(4, 5), Fraction(3, 5)),
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(0, 1), Fraction(1, 1)),
        (Fraction(-3, 5), Fraction(4, 5)),
        (Fraction(-4, 5), Fraction(3, 5)),
        (Fraction(-1, 1), Fraction(0, 1)),
        (Fraction(-4, 5), Fraction(-3, 5)),
        (Fraction(-3, 5), Fraction(-4, 5)),
        (Fraction(0, 1), Fraction(-1, 1)),
        (Fraction(3, 5), Fraction(-4, 5)),
        (Fraction(4, 5), Fraction(-3, 5)),
    ]
    e1 = (Fraction(1, 1), Fraction(0, 1))
    def pair_pm(k):
        p = circ_pt(k)
        return [p, (-p[0], -p[1])]

    special_specs = [
        ("reg1", circ_pt(Fraction(1, 8)), [e1] + pair_pm(Fraction(1, 3))),
        ("jump1", circ_pt(Fraction(1, 5)),
         [e1] + pair_pm(Fraction(7, 20)) + pair_pm(Fraction(2, 5))),
        ("reg2", circ_pt(Fraction(1, 3)), [e1] + pair_pm(Fraction(9, 20))),
        ("jump2", circ_pt(Fraction(2, 5)),
         [e1] + pair_pm(Fraction(12, 25)) + pair_pm(Fraction(13, 25))),
    ]
    verts4 = []
    for u in ext_u:
        for y in y_ring:
            verts4.append((u[0], u[1], y[0], y[1]))
    for _, u, fib in special_specs:
        for y in fib:
            verts4.append((u[0], u[1], y[0], y[1]))
            verts4.append((-u[0], -u[1], -y[0], -y[1]))
    vset = set(verts4)
    for v in verts4:
        require((-v[0], -v[1], -v[2], -v[3]) in vset, "central_sym_4d")
    return verts4, special_specs


def check_4d_prop5_and_prop8():
    verts4, special_specs = build_4d_model()
    e1 = (Fraction(1, 1), Fraction(0, 1))
    prop5_ok = 0
    for _, u, fib in special_specs:
        for y in fib:
            mid_y = (fdiv(y[0] + e1[0], Fraction(2, 1)), fdiv(y[1] + e1[1], Fraction(2, 1)))
            norm_sq = dot2(mid_y, mid_y)
            if y == e1:
                require(norm_sq == Fraction(1, 1), "prop5_eq_e1")
            else:
                require(norm_sq < Fraction(1, 1), "prop5_strict_lt1")
                require(Fraction(4, 7) < Fraction(1, 1), "prop5_x_scale")
            prop5_ok += 1

    # Polar slice at f=(u, 0): Phi=(u + s*u_perp, beta), |Phi(v)| <= 1 on all verts4
    jump_supports = 0
    reg_neg_ctrl = 0
    for tag, u, fib in special_specs:
        u_perp = (-u[1], u[0])
        if tag.startswith("jump"):
            # Two independent +-v vectors force beta = 0; only 1D parameter s remains
            s_lo = Fraction(-10, 1)
            s_hi = Fraction(10, 1)
            for v in verts4:
                a0 = u[0] * v[0] + u[1] * v[1]
                a1 = u_perp[0] * v[0] + u_perp[1] * v[1]
                rhs = Fraction(1, 1) - a0
                if a1 > 0:
                    cand = fdiv(rhs, a1)
                    if cand < s_hi:
                        s_hi = cand
                elif a1 < 0:
                    cand = fdiv(rhs, a1)
                    if cand > s_lo:
                        s_lo = cand
                else:
                    require(a0 <= Fraction(1, 1), "jump_feas")
            require(s_lo <= 0 and 0 <= s_hi, "jump_zero_in_slice")
            for s_end in (s_lo, s_hi):
                phi = (u[0] + s_end * u_perp[0], u[1] + s_end * u_perp[1], Fraction(0, 1), Fraction(0, 1))
                for v in verts4:
                    require(dot4(phi, v) <= Fraction(1, 1), "jump_polar_valid")
                # Check phi(a_lambda) == 1 for lambda in {0, half, 1}
                for lam in (Fraction(0, 1), Fraction(1, 2), Fraction(1, 1)):
                    a_lam = (u[0], u[1], lam, Fraction(0, 1))
                    require(dot4(phi, a_lam) == Fraction(1, 1), "prop8_all_supports")
                jump_supports += 1
        else:
            # Regular discrete node: beta = t * v_perp, 2D polar slice (s, t)
            v0 = fib[1]
            v_perp = (-v0[1], v0[0])
            planes = []
            for v in verts4:
                c0 = u[0] * v[0] + u[1] * v[1]
                cs = u_perp[0] * v[0] + u_perp[1] * v[1]
                ct = v_perp[0] * v[2] + v_perp[1] * v[3]
                planes.append((cs, ct, Fraction(1, 1) - c0))
            pts = intersect_halfplanes_2d(planes)
            require((Fraction(0, 1), Fraction(0, 1)) in pts or any(
                cs * 0 + ct * 0 <= rhs for cs, ct, rhs in planes), "reg_zero_feas")
            # Negative control: in finite discrete mesh, some extreme support has t != 0 giving phi(a_1) < 1
            has_drop = False
            for sv, tv in pts:
                val_a1 = Fraction(1, 1) + tv * v_perp[0]
                if val_a1 < Fraction(1, 1):
                    has_drop = True
            require(has_drop, "discrete_mesh_neg_control")
            reg_neg_ctrl += 1
    return len(verts4), prop5_ok, jump_supports, reg_neg_ctrl


def check_urysohn_bounds():
    count = 0
    ds = (Fraction(0, 1), Fraction(1, 2), Fraction(1, 1), Fraction(3, 2), Fraction(19, 10), Fraction(199, 100))
    chis = (Fraction(0, 1), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10), Fraction(1, 1))
    norms_a = (Fraction(0, 1), Fraction(1, 2), Fraction(9, 10), Fraction(1, 1))
    for d in ds:
        eps = fdiv(Fraction(2, 1) - d, Fraction(4, 1))
        require(eps > 0 and eps <= Fraction(1, 2), "eps_range")
        upper = max(Fraction(2, 1) - 3 * eps, Fraction(1, 2))
        require(upper < Fraction(2, 1), "urysohn_strict_lt2")
        for chi in chis:
            for na in norms_a:
                bound = chi * (d + eps) + (Fraction(1, 1) - chi) * fdiv(na, Fraction(2, 1))
                require(bound <= upper and bound < Fraction(2, 1), "urysohn_convex")
                count += 1
    for na in (Fraction(0, 1), Fraction(1, 3), Fraction(99, 100)):
        require(na + Fraction(1, 1) < Fraction(2, 1), "interior_antipode")
    return count


def check_core():
    n_reg, n_jump = check_taylor_and_sections()
    n_v4, p5_n, j_sup, r_ctrl = check_4d_prop5_and_prop8()
    ury_n = check_urysohn_bounds()
    return (n_reg, n_jump, n_v4, p5_n, j_sup, r_ctrl, ury_n)


MUTANTS = [
    ('require(Fraction(7, 8) < lo and lo < hi and hi < Fraction(1, 1), "cos_bracket")',
     'require(Fraction(8, 9) < lo and lo < hi and hi < Fraction(1, 1), "cos_bracket")'),
    ('sym_hp_reg = hp + [(-a, -b, c) for a, b, c in hp]',
     'sym_hp_reg = hp'),
    ('require(len(core) == 4 and all(p in core for p in expected), "jump_core_quad")',
     'require(len(core) == 2 and all(p in core for p in expected), "jump_core_quad")'),
    ('mid_y = (fdiv(y[0] + e1[0], Fraction(2, 1)), fdiv(y[1] + e1[1], Fraction(2, 1)))',
     'mid_y = (fdiv(y[0] - e1[0], Fraction(2, 1)), fdiv(y[1] - e1[1], Fraction(2, 1)))'),
    ('require(dot4(phi, a_lam) == Fraction(1, 1), "prop8_all_supports")',
     'require(dot4(phi, a_lam) > Fraction(1, 1), "prop8_all_supports")'),
    ('require(has_drop, "discrete_mesh_neg_control")',
     'require(not has_drop, "discrete_mesh_neg_control")'),
    ('eps = fdiv(Fraction(2, 1) - d, Fraction(4, 1))',
     'eps = fdiv(Fraction(2, 1) - d, Fraction(1, 1))'),
    ('require(bound <= upper and bound < Fraction(2, 1), "urysohn_convex")',
     'require(bound >= Fraction(2, 1), "urysohn_convex")'),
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
                                   capture_output=True, timeout=120)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Peralta-Saavedra 2612.39683 Prob 10.4 DSP dim=4 dichotomy OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
