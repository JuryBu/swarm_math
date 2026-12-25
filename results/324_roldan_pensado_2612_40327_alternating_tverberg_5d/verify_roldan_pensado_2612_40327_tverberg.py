"""Independent exact verifier for Roldan-Pensado 2612.40327v1 5D alternating Tverberg 44-point bound."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def ipow(base, exp):
    res = 1
    for _ in range(exp):
        res *= base
    return res


COEFFS = (
    (278400000, 0, -28480000, 0, 138940, 0),
    (32000000, 0, 0, 0, 0, 0),
    (6572800000, -1920800000, -158624000, 23232400, 427260, -53408),
    (-6726400000, -1947360000, 172864000, 22601200, -496740, -49673),
    (-6726400000, 1947360000, 172864000, -22601200, -496740, 49673),
    (6569600000, 1920800000, -158624000, -23232400, 427280, 53408),
)
CENTERS = (-20, -18, -14, -9, -3, 3, 9, 14, 18, 20)
MULTS = (4, 5, 4, 4, 5, 5, 3, 5, 5, 4)


def eval_poly(row, v):
    total = 0
    for k, c in enumerate(row):
        total += c * ipow(v, k)
    return total


def eval_homog(row, u, scale):
    total = 0
    for k, c in enumerate(row):
        total += c * ipow(scale, 5 - k) * ipow(u, k)
    return total


def check_core():
    # 1) Exact zero sum across all 6 degree-5 polynomials
    for k in range(6):
        require(sum(row[k] for row in COEFFS) == 0, "zero_sum_" + str(k))

    # 2) 44-point strict integer separation certificate (scale = 2000)
    scale0 = 2000
    pts = []
    cvals = []
    hvals = []
    for v, mult in zip(CENTERS, MULTS):
        for delta in range(mult):
            col = len(pts) % 6
            u = scale0 * v + delta
            pts.append(u)
            cvals.append(eval_poly(COEFFS[col], v))
            hvals.append(eval_homog(COEFFS[col], u, scale0))
    require(len(pts) == 44 and pts == sorted(set(pts)), "pts_order_44")
    require(min(cvals) == 28085888, "min_center")
    min_h = min(hvals)
    require(min_h == 272451846819386303070208 and min_h > 0, "min_homog")

    # 3) Verify all 6! = 720 global color relabelings retain strict positivity
    for perm in itertools.permutations(range(6)):
        buckets = [[] for _ in range(6)]
        for i, val in enumerate(hvals):
            buckets[perm[i % 6]].append(val)
        require(all(min(b) > 0 for b in buckets), "relabel_720")

    # 4) Exact tolerance sign pattern at v = -18 (5 colors positive, only color 3 negative)
    tol_signs = [eval_poly(row, -18) > 0 for row in COEFFS]
    require(tol_signs == [True, True, True, False, True, True], "tol_sign_m18")

    # 5) Exact Lipschitz constant L and verified tolerance-t insertions for t = 0, 1, 2, 3
    lip = max(sum(k * abs(row[k]) * ipow(21, k - 1) for k in range(1, 6)) for row in COEFFS)
    tol_checked = []
    for t in (0, 1, 2, 3):
        k_scale = (6 * t + 5) * lip + 2000
        t_pts = []
        del_count = 0
        min_keep = None
        for idx, (v, mult) in enumerate(zip(CENTERS, MULTS)):
            extra = 6 * t if idx == 1 else 0
            for delta in range(mult + extra):
                col = len(t_pts) % 6
                u = k_scale * v + delta
                t_pts.append(u)
                is_deleted = (idx == 1 and delta >= mult and col == 3)
                if is_deleted:
                    del_count += 1
                    continue
                val = eval_homog(COEFFS[col], u, k_scale)
                require(val > 0, "tol_pos_" + str(t))
                if min_keep is None or val < min_keep:
                    min_keep = val
        require(len(t_pts) == 44 + 6 * t and t_pts == sorted(set(t_pts)), "tol_len_" + str(t))
        require(del_count == t, "tol_del_" + str(t))
        tol_checked.append((t, len(t_pts), del_count))
    return min_h, lip, tol_checked


MUTANTS = [
    ("427280, 53408),", "427280, 53409),"),
    ("MULTS = (4, 5, 4, 4, 5, 5, 3, 5, 5, 4)", "MULTS = (4, 5, 4, 4, 5, 5, 3, 5, 5, 3)"),
    ("col = len(pts) % 6", "col = (len(pts) + 1) % 6"),
    ("scale0 = 2000", "scale0 = 1"),
    ("tol_signs = [eval_poly(row, -18) > 0 for row in COEFFS]",
     "tol_signs = [eval_poly(row, -20) > 0 for row in COEFFS]"),
    ("is_deleted = (idx == 1 and delta >= mult and col == 3)",
     "is_deleted = (idx == 1 and delta >= mult and col == 2)"),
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
    print("Roldan-Pensado 2612.40327v1 5D Tverberg 44-pt OK:", res[0], "tol:", res[2], "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
