"""Independent exact verifier for Novik-Zheng 2505.20699v2 Problem 5.8 at (10, 40)."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def det4(a):
    if len(a) == 1:
        return a[0][0]
    return sum(pow(-1, j) * x * det4([r[:j] + r[j + 1:] for r in a[1:]]) for j, x in enumerate(a[0]))


def facets(coords):
    n = len(coords)
    vals = {}
    for ids in itertools.combinations(range(n), 5):
        rows = [[x - y for x, y in zip(coords[i], coords[ids[0]])] for i in ids[1:]]
        d = det4(rows)
        vals[ids] = (d > 0) - (d < 0)
    ck(any(vals.values()), "Full dimensional")
    out = []
    for facet in itertools.combinations(range(n), 4):
        sides = []
        for k in range(n):
            if k not in facet:
                p = tuple(sorted(facet + (k,)))
                flips = sum(i > k for i in facet)
                sides.append(pow(-1, flips) * vals[p])
        if min(sides) < 0 < max(sides) or not any(sides):
            continue
        ck(0 not in sides, "Simplicial facet")
        out.append(facet)
    return out


def hull_stats(coords):
    fs = facets(coords)
    pts = {i for t in fs for i in t}
    edges = {p for t in fs for p in itertools.combinations(t, 2)}
    tris = {p for t in fs for p in itertools.combinations(t, 3)}
    holes = sum(
        all(p in edges for p in itertools.combinations(q, 2)) and q not in tris
        for q in itertools.combinations(sorted(pts), 3)
    )
    return len(pts), len(edges), len(tris), len(fs), holes


def shadow(t):
    return {
        math.comb(a, 2) + math.comb(b, 2) + c
        for a in range(1, t + 1)
        for b in range(min(a, t - a) + 1)
        for c in range(b + 1)
    }


POINTS = {
    20: (
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 1, 1),
        (-1, 0, 0, 0), (0, -1, 0, 0), (0, 0, -1, 0), (0, 0, 0, -1), (-1, -1, -1, -1),
    ),
    21: (
        (18, 16, 9, 4), (-6, -11, 0, -18), (3, -13, 15, 17), (10, 2, -14, -11), (8, -14, -5, -7),
        (-3, -3, -7, 11), (13, -17, 4, 16), (8, 18, 18, 3), (-11, 6, 1, 10), (18, 18, 1, 3),
    ),
    22: (
        (17, -16, 14, 9), (4, 6, -4, -15), (-15, 6, 18, -8), (14, -17, 13, 15), (-18, -2, 3, 16),
        (4, 4, -5, -18), (-8, -10, -7, -1), (-18, 8, 16, -5), (13, 2, -13, -1), (-7, -8, -1, -11),
    ),
    23: (
        (-4, 3, -15, 11), (-16, -5, -13, 17), (-3, 11, 12, 8), (-5, 9, 13, 7), (16, -13, 17, 7),
        (16, -4, -2, 17), (6, 6, -1, -12), (15, -6, 8, -4), (1, -17, 8, 13), (5, 10, 10, 13),
    ),
    24: (
        (11, 16, 3, -10), (13, -9, -12, -9), (-7, 16, -11, 3), (-15, 2, -7, -9), (-17, 4, 13, -3),
        (-11, 15, 4, 9), (-8, 12, -13, 1), (3, -11, -14, 14), (5, 11, 9, 15), (-15, 1, 10, -14),
    ),
    25: (
        (-16, -8, -17, -3), (18, -17, -7, -6), (-1, -16, 16, 4), (17, 7, -11, 8), (-1, 13, -17, 6),
        (-6, -2, 3, -14), (7, -1, 9, -18), (10, 6, 1, 14), (15, 12, -9, -14), (12, -3, -12, -10),
    ),
    26: (
        (-10, -13, 6, -2), (-13, -7, 12, 14), (1, -3, 18, -14), (-7, 4, -1, -14), (-14, 16, -11, -10),
        (-4, -16, -8, -14), (-7, -3, -13, 18), (-13, 9, -17, -6), (-9, 18, 13, 3), (-2, -1, 6, 10),
    ),
    27: (
        (-16, 0, -6, -5), (-8, 15, 10, -14), (-1, 16, -12, 13), (18, -17, 14, 7), (-2, 17, -6, 15),
        (2, 2, 12, 16), (12, 3, -2, -16), (-14, -13, 17, -5), (-7, 4, -12, 3), (13, -12, 13, -9),
    ),
    30: (
        (0, 0, 0, 0), (4096, 4096, 4096, 4096), (8192, 16384, 32768, 65536),
        (12288, 36864, 110592, 331776), (16384, 65536, 262144, 1048576),
        (20480, 102400, 512000, 2560000), (24576, 147456, 884736, 5308416),
        (28672, 200704, 1404928, 9834496), (32768, 262144, 2097152, 16777216),
        (6144, 14336, 36864, 100351),
    ),
}


def verify_core():
    ck(shadow(5) == set(range(8)) | {10}, "Shadow spectrum I(5)")
    for t in range(4, 41):
        v = sorted(shadow(t))
        ck(v[-1] - v[-2] == t - 2, "Upper tail gap")
    realized = []
    for h, coords in sorted(POINTS.items()):
        ck(hull_stats(coords) == (10, 40, 60, 30, h), "Convex 4-polytope witness " + str(h))
        realized.append(h)
    ck(realized == [20, 21, 22, 23, 24, 25, 26, 27, 30], "Exact 9-value spectrum")
    return realized


def mutations():
    return [
        ("sum(i > k for i in facet)", "sum(i >= k + 2 for i in facet)"),
        ("and q not in tris", "and q in tris"),
        ("math.comb(b, 2) + c", "math.comb(b, 2) - c"),
        ("min(a, t - a) + 1", "min(a, t - a)"),
        ("(d > 0) - (d < 0)", "(d > 0) + (d < 0)"),
        ("v[-1] - v[-2] == t - 2", "v[-1] - v[-2] == t - 1"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    realized = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Novik-Zheng (10,40) convex 4-polytopes:", realized, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
