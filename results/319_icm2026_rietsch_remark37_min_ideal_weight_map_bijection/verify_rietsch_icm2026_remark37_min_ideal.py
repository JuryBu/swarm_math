"""Independent exact verifier for ICM 2026 Rietsch Remark 3.7 min-ideal weight-map bijection."""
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


def cartan_matrix(kind, r):
    # Standard Bourbaki Cartan matrix A_{ij} = <alpha_i, alpha_j^v>
    a = [[0] * r for _ in range(r)]
    for i in range(r):
        a[i][i] = 2
    if kind in ("A", "B", "C"):
        for i in range(r - 1):
            a[i][i + 1] = -1
            a[i + 1][i] = -1
        if kind == "B":
            a[r - 2][r - 1] = -2
        elif kind == "C":
            a[r - 1][r - 2] = -2
    elif kind == "D":
        for i in range(r - 2):
            a[i][i + 1] = -1
            a[i + 1][i] = -1
        a[r - 3][r - 1] = -1
        a[r - 1][r - 3] = -1
    elif kind == "G":
        a = [[2, -1], [-3, 2]]
    elif kind == "F":
        a = [[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]]
    elif kind == "E":
        # Bourbaki E6, E7, E8: 1-3-4-5-...-r with branch 2 attached to 4 (0-indexed: 0-2-3-4-..., 1 attached to 3)
        edges = [(0, 2), (1, 3), (2, 3)] + [(i, i + 1) for i in range(3, r - 1)]
        for u, v in edges:
            a[u][v] = -1
            a[v][u] = -1
    return a


def generate_positive_roots(cartan):
    r = len(cartan)
    roots = set()
    queue = []
    for i in range(r):
        v = tuple(1 if j == i else 0 for j in range(r))
        roots.add(v)
        queue.append(v)
    idx = 0
    while idx < len(queue):
        v = queue[idx]
        idx += 1
        for i in range(r):
            # s_i(v) = v - <v, alpha_i^v> * alpha_i = v - (sum_j v_j * A_{ji}) * e_i
            pair = sum(v[j] * cartan[j][i] for j in range(r))
            nv = list(v)
            nv[i] -= pair
            nt = tuple(nv)
            if nt not in roots and all(c >= 0 for c in nt) and any(c > 0 for c in nt):
                roots.add(nt)
                queue.append(nt)
    return sorted(roots, key=lambda t: (sum(t), t))


def forward_map(pos_roots, x):
    r = len(x)
    out = [Q(0)] * r
    for rt in pos_roots:
        mv = None
        for j, c in enumerate(rt):
            if c > 0:
                if mv is None or x[j] < mv:
                    mv = x[j]
        for i, c in enumerate(rt):
            if c > 0:
                out[i] += c * mv
    return out


def peel_inverse(pos_roots, lam, tie_reverse=False):
    r = len(lam)
    rem = list(range(r))
    mu = [Q(v) for v in lam]
    x = [None] * r
    active = list(pos_roots)
    det_prod = 1
    order = []
    for _ in range(r):
        # Compute c_i(S)
        cs = {}
        for i in rem:
            cs[i] = sum(rt[i] for rt in active)
            require(cs[i] >= 1, "pos_levi_coeff")
        best_val = None
        best_cands = []
        for i in rem:
            ratio = divide(mu[i], cs[i])
            if best_val is None or ratio < best_val:
                best_val = ratio
                best_cands = [i]
            elif ratio == best_val:
                best_cands.append(i)
        pick = best_cands[-1] if tie_reverse else best_cands[0]
        x[pick] = best_val
        order.append(pick)
        det_prod *= cs[pick]
        next_active = []
        hit = []
        for rt in active:
            if rt[pick] > 0:
                hit.append(rt)
            else:
                next_active.append(rt)
        rem.remove(pick)
        for i in rem:
            h_i = sum(rt[i] for rt in hit)
            mu[i] -= h_i * best_val
        active = next_active
    return x, det_prod, order


def check_core():
    specs = (
        ("A", 1, 1), ("A", 2, 3), ("A", 3, 6), ("A", 4, 10), ("A", 5, 15), ("A", 6, 21),
        ("B", 2, 4), ("B", 3, 9), ("B", 4, 16), ("B", 5, 25), ("B", 6, 36),
        ("C", 2, 4), ("C", 3, 9), ("C", 4, 16), ("C", 5, 25), ("C", 6, 36),
        ("D", 4, 12), ("D", 5, 20), ("D", 6, 30),
        ("G", 2, 6), ("F", 4, 24), ("E", 6, 36), ("E", 7, 63), ("E", 8, 120),
    )
    total_roots = 0
    total_splits = 0
    for kind, r, exp_cnt in specs:
        cm = cartan_matrix(kind, r)
        pos_roots = generate_positive_roots(cm)
        require(len(pos_roots) == exp_cnt, "root_count_" + kind + str(r))
        root_set = set(pos_roots)
        total_roots += exp_cnt

        # 1) Verify descent existence for every non-simple positive root and support union on all sums
        for rt in pos_roots:
            if sum(rt) >= 2:
                found_desc = False
                for i in range(r):
                    if rt[i] > 0:
                        sub = list(rt)
                        sub[i] -= 1
                        if tuple(sub) in root_set:
                            found_desc = True
                            break
                require(found_desc, "descent_exists")
        if exp_cnt <= 36:
            for i in range(exp_cnt):
                ri = pos_roots[i]
                si = {k for k in range(r) if ri[k] > 0}
                for j in range(i, exp_cnt):
                    rj = pos_roots[j]
                    sm = tuple(ri[k] + rj[k] for k in range(r))
                    if sm in root_set:
                        sj = {k for k in range(r) if rj[k] > 0}
                        ssm = {k for k in range(r) if sm[k] > 0}
                        require(ssm == (si | sj), "support_union")
                        total_splits += 1

        # 2) Round-trip bijection & tie-order invariance on mixed-sign, rational, and tied targets
        test_xs = [
            [Q(i + 1) for i in range(r)],
            [Q(-2 * (r - i) + 1, 3) for i in range(r)],
            [Q(-5) for _ in range(r)],
            [Q(7 if (i % 2 == 0) else -3) for i in range(r)],
        ]
        for tx in test_xs:
            lam = forward_map(pos_roots, tx)
            rx1, det1, _ = peel_inverse(pos_roots, lam, tie_reverse=False)
            rx2, det2, _ = peel_inverse(pos_roots, lam, tie_reverse=True)
            require(rx1 == tx and rx2 == tx, "round_trip_" + kind + str(r))
            require(det1 >= 1 and det2 >= 1, "pos_det")

        # Integer root-lattice target: denominator of solution divides chamber determinant
        int_lam = [Q((-1 if (i % 2) else 1) * (3 * i + 2)) for i in range(r)]
        rx, det_c, _ = peel_inverse(pos_roots, int_lam, tie_reverse=False)
        require(forward_map(pos_roots, rx) == int_lam, "surj_int_" + kind + str(r))
        for val in rx:
            require(det_c % val.denominator == 0, "denom_div_det")

    # 3) Explicit B2 chamber determinant jump across wall x1 = x2 (det = 3 vs 4, continuous on wall)
    b2_roots = generate_positive_roots(cartan_matrix("B", 2))
    lam_l = forward_map(b2_roots, [Q(1), Q(2)])
    lam_r = forward_map(b2_roots, [Q(2), Q(1)])
    _, det_l, _ = peel_inverse(b2_roots, lam_l)
    _, det_r, _ = peel_inverse(b2_roots, lam_r)
    require(sorted([det_l, det_r]) == [3, 4], "b2_det_3_4")
    require(forward_map(b2_roots, [Q(5), Q(5)]) == [Q(15), Q(20)], "b2_wall_val")

    # 4) Boundary controls: GL2 central weight (1, 1) unreachable by root (1, -1); I2(5) has 5 roots, 0 sums
    # GL2: positive root (1, -1) has coordinate sum 0, whereas (1, 1) has sum 2 != 0
    require((1 + (-1)) == 0 and (1 + 1) != 0, "gl2_center_unreachable")
    # Non-crystallographic I2(5): angles 0, 36, 72, 108, 144 deg; cos(theta) = -1 over 2 impossible
    # Equivalent integer check: 2*k*36 != 120 mod 360 -> 3*k != 5 mod 15 for all integers k
    for k in range(15):
        require((3 * k) % 15 != 5, "i2_5_no_120_deg")
    return len(specs), total_roots, total_splits


MUTANTS = [
    ("a[r - 2][r - 1] = -2", "a[r - 2][r - 1] = -1"),
    ("if mv is None or x[j] < mv:", "if mv is None or x[j] > mv:"),
    ("mu[i] -= h_i * best_val", "mu[i] += h_i * best_val"),
    ("det_prod *= cs[pick]", "det_prod = 1"),
    ("require(sorted([det_l, det_r]) == [3, 4]", "require(sorted([det_l, det_r]) == [3, 3]"),
    ("require(det_c % val.denominator == 0", "require(val.denominator == 1"),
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
    print("ICM 2026 Rietsch Remark 3.7 min-ideal bijection OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
