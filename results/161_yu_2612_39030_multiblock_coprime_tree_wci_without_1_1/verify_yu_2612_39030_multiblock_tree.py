import itertools
import math
import subprocess
import sys
import tempfile
from pathlib import Path


class Reject(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Reject(why)


def frob(weights):
    m = min(weights)
    reach = [True]
    streak = 0
    x = 1
    last = -1
    while streak < m:
        ok = any(x >= w and reach[x - w] for w in weights)  # M01
        reach.append(ok)
        if ok:
            streak += 1
        else:
            last = x  # M02
            streak = 0
        x += 1
    return last


def gluing(a, b, f, h):
    return a * b + a * f + b * h  # M03


def admiss(d, w):
    for k in range(2, max(w) + 1):  # M04
        if sum(v % k == 0 for v in w) > sum(v % k == 0 for v in d):  # M05
            return False
    return True


def amp(d, w):
    return sum(d) - sum(w)  # M06


def threshold(a, b, c1, c2):
    return b >= 2 * c1 and a >= 2 * c2  # M07


def quick():
    need(frob((3, 5)) == 7 and frob((2, 3)) == 1, "Y_base")
    need(gluing(7, 11, 2, 5) == 146, "Y_gluing")
    need(not admiss((2, 2), (2, 4)) and admiss((2, 3), (2, 3)), "Y_composite")
    need(amp((9, 11), (2, 3)) == 15, "Y_amp")
    need(threshold(10, 14, 7, 5) and not threshold(9, 14, 7, 5), "Y_thresh")


def yu_test():
    cases = 0
    for u, v in itertools.product(((2, 3), (3, 5), (4, 7), (6, 10, 15)), repeat=2):
        for a in range(2, 8):
            for b in range(2, 9):
                if math.gcd(a, b) != 1:
                    continue
                f, h = frob(u), frob(v)
                g = frob([a * x for x in u] + [b * x for x in v])
                ub = gluing(a, b, f, h)
                need(g <= ub, "Y_ub")
                if a > h and b > f:
                    need(g == ub, "Y_eq")
                cases += 1
    return cases


def block_samples():
    u, v = (2, 3, 5), (2, 3)
    a, b = 13, 23
    w = [a * x for x in u] + [b * x for x in v]
    d = (a * b, 6 * a, 5 * a, 6 * b)
    need(admiss(d, w) and amp(d, w) == frob(w) == 335, "Y_sharp_c4")
    need(threshold(a, b, 11, 11) is False, "Y_sep")
    a, b = 23, 29
    w2 = [a * x for x in u] + [b * x for x in u]
    d2 = (30 * a * b,) * 3 + (1, 1)
    need(threshold(a, b, 11, 11) and admiss(d2, w2) and frob(w2) == 719, "Y_two_defects")
    need(min(w2) > 1 and amp(d2, w2) >= frob(w2), "Y_two_amp")
    tri = [10, 15, 14, 21]
    f = frob(tri)
    more = [5 * x for x in tri] + [53 * 2, 53 * 3]
    need(53 > f and frob(more) == gluing(5, 53, f, 1) == 553, "Y_third_leaf")
    a3 = [13 * x for x in (26, 39, 34, 51)] + [809 * 2, 809 * 3]
    d3 = [13 * x for x in (221, 78, 102)] + [13 * 809, 6 * 809]
    need(set(a3).isdisjoint(d3) and admiss(d3, a3), "Y_depth2_reg")
    need(threshold(13, 809, 401, 6) and frob(a3) == amp(d3, a3) == 14589, "Y_depth2_sharp")
    return (335, 719, 553, 14589)


MUT = (
    ("reach[x - w]", "(reach[x - w] or x == w + 1)"),
    ("last = x", "last = x - 1"),
    ("a * f", "b * f"),
    ("max(w) + 1", "max(w)"),
    (" > ", " >= "),
    (" - ", " + "),
    ("a >= 2 * c2", "a > 2 * c2"),
)


def mutant_runs():
    rows = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as dd:
        dest = Path(dd).joinpath("variant.py")
        for i, (old, new) in enumerate(MUT, 1):
            tag = "# M" + str(i).zfill(2)
            hits = [j for j, row in enumerate(rows) if row.endswith(tag)]
            need(len(hits) == 1 and rows[hits[0]].count(old) == 1, "anchor_" + tag)
            copy = rows[:]
            copy[hits[0]] = copy[hits[0]].replace(old, new)
            dest.write_bytes((chr(10).join(copy) + chr(10)).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--mutant"]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            need(r.returncode == 19 and r.stdout.startswith(b"REJECT ") and not r.stderr, "survived_" + tag)
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--mutant" in sys.argv:
        try:
            quick()
        except Reject as reason:
            print("REJECT", reason)
            return 19
        return 0
    quick()
    cases = yu_test()
    ex = block_samples()
    killed = mutant_runs()
    print("YU 2612.39030v1 MULTIBLOCK: verified", cases, "gluings and witnesses", ex)
    print("Physical mathematical mutants rejected:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
