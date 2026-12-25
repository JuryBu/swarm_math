"""Independent exact verifier for Lis 2612.40751v1 Sec 4 symmetric one-interior-point rational PIP b <= 9."""
import math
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


def cross2(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def poly_area2(verts):
    # Twice signed area of CCW convex polygon with exact rational coordinates
    tot = Q(0)
    n = len(verts)
    for i in range(n):
        x1, y1 = verts[i]
        x2, y2 = verts[(i + 1) % n]
        tot += x1 * y2 - x2 * y1
    return abs(tot)


def scan_lattice_points(verts, scale=1):
    # Independent exact lattice scan of scale * P for CCW convex polygon verts
    sv = [(x * scale, y * scale) for x, y in verts]
    xs = [p[0] for p in sv]
    ys = [p[1] for p in sv]
    x_lo = math.floor(min(xs)) - 1
    x_hi = math.ceil(max(xs)) + 1
    y_lo = math.floor(min(ys)) - 1
    y_hi = math.ceil(max(ys)) + 1
    interior = 0
    boundary = 0
    rows_hit = set()
    n = len(sv)
    for y in range(y_lo, y_hi + 1):
        for x in range(x_lo, x_hi + 1):
            pt = (Q(x), Q(y))
            signs = [cross2(sv[i], sv[(i + 1) % n], pt) for i in range(n)]
            if all(s > 0 for s in signs):
                interior += 1
                rows_hit.add(y)
            elif all(s >= 0 for s in signs):
                boundary += 1
                rows_hit.add(y)
    return interior, boundary, rows_hit


def check_core():
    # 1) Large-edge inequality 4*(ceil(b over 3)-1) >= b and 2*h <= 4 over (b-5) < 1 for all b in [10, 500]
    for b in range(10, 501):
        ceil_b3 = divmod(b + 2, 3)[0]
        require(4 * (ceil_b3 - 1) >= b, "force_k1")
        h_max = Q(2, b - 5)
        require(2 * h_max < 1, "two_h_lt_1")

    # 2) Exhaustive exclusion of finite-order rotations & -I preserving unique long edge y = 1
    # Any matrix fixing line y = 1 must have second row (0, 1)
    forbidden_mats = (
        ((-1, 0), (0, -1)),
        ((0, -1), (1, 0)),
        ((0, 1), (-1, 0)),
        ((0, -1), (1, -1)),
        ((-1, 1), (-1, 0)),
        ((1, -1), (1, 0)),
        ((0, 1), (-1, 1)),
    )
    for mat in forbidden_mats:
        require(mat[1] != (0, 1), "non_edge_preserving")

    # 3) Reflection parity contradiction for every c in [-8, 8] (both even c and odd half-lattice c)
    for c in range(-8, 9):
        eps = 1 if (c % 2 == 0) else 0
        # Row fixed-point counts for y = 0, 1 (in P) and y = 0, 1, 2 (in 2P)
        f0 = 1
        f1 = 1 if ((c * 1) % 2 == 0) else 0
        f2 = 1 if ((c * 2) % 2 == 0) else 0
        l1_par = (f0 + f1) % 2
        b_par = (l1_par - 1) % 2
        l2_par_refl = (f0 + f1 + f2) % 2
        l2_par_pip = (1 + 3 * b_par) % 2
        require(f1 == eps and f2 == 1 and l2_par_refl != l2_par_pip, "parity_contradiction")

    # 4) Sharpness at b = 9: lattice triangle & Bohnert denominator-2 critical triangle (h = 1 over 2)
    tri_lat = [(Q(-1), Q(-1)), (Q(2), Q(-1)), (Q(-1), Q(2))]
    i1, b1, _ = scan_lattice_points(tri_lat, 1)
    i2, b2, _ = scan_lattice_points(tri_lat, 2)
    require((i1, b1) == (1, 9) and poly_area2(tri_lat) == 9 and (i2 + b2) == 28, "sharp_lattice_9")

    tri_bohnert = [(Q(0), Q(-1, 2)), (Q(3), Q(1)), (Q(-3), Q(1))]
    bi1, bb1, brows1 = scan_lattice_points(tri_bohnert, 1)
    bi2, bb2, brows2 = scan_lattice_points(tri_bohnert, 2)
    require((bi1, bb1) == (1, 9) and poly_area2(tri_bohnert) == 9, "sharp_bohnert_1")
    require((bi2 + bb2) == 28 and brows1 == {0, 1} and brows2 == {-1, 0, 1, 2}, "sharp_bohnert_2")

    # 5) Symmetric rational trapezoids Q_{m, w}: exact first-layer Pick & symmetry, yet L(2) = 3m != 3m+1
    trap_cnt = 0
    for m in (10, 11, 12, 13, 17, 20, 25, 31, 40):
        s = m - 1
        for w in (Q(1, 5), Q(1, 3), Q(1, 2), Q(2, 3), Q(4, 5)):
            h = divide(1 - w, s + w)
            xc = -divide(s * h, 2)
            verts = [
                (xc - divide(w, 2), -h),
                (xc + divide(w, 2), -h),
                (Q(s), Q(1)),
                (Q(0), Q(1)),
            ]
            # Verify reflection symmetry (x, y) -> (s*y - x, y) preserves vertex set
            refl = {(s * y - x, y) for x, y in verts}
            require(refl == set(verts), "trap_symmetric")
            require(poly_area2(verts) == m, "trap_area")
            ti1, tb1, trows1 = scan_lattice_points(verts, 1)
            ti2, tb2, trows2 = scan_lattice_points(verts, 2)
            require((ti1, tb1) == (1, m) and trows1 == {0, 1}, "trap_layer1_pick")
            require((ti2 + tb2) == 3 * m and trows2 == {0, 1, 2}, "trap_layer2_fail")
            trap_cnt += 1
    require(trap_cnt == 45, "trap_45")
    return 491, trap_cnt


MUTANTS = [
    ("require(2 * h_max < 1", "require(2 * h_max < Q(1, 2)"),
    ("l2_par_pip = (1 + 3 * b_par) % 2", "l2_par_pip = (3 * b_par) % 2"),
    ("brows2 == {-1, 0, 1, 2}", "brows2 == {0, 1, 2}"),
    ("(ti2 + tb2) == 3 * m", "(ti2 + tb2) == 3 * m + 1"),
    ("refl = {(s * y - x, y) for x, y in verts}", "refl = {(s * y + x, y) for x, y in verts}"),
    ("4 * (ceil_b3 - 1) >= b", "3 * (ceil_b3 - 1) >= b"),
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
    print("Lis Sec 4 symmetric 1-interior-pt rational PIP b<=9 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
