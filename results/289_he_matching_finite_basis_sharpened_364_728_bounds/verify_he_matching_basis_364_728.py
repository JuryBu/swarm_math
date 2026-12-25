"""Independent exact verifier for He 2612.41226v1 sharpened 364 & 728 finite-basis bounds."""
import collections
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def pattern_bound(rows, cols, limit):
    hist = collections.Counter()

    def visit(w, r, c):
        n = len(w)
        if n:
            arcs = [[], [], []]
            for j in range(n):
                arcs[0].append((2 * j, 2 * j + 1))
                for h in (0, 1):
                    for i in range(j - 1, -1, -1):
                        if w[i][h] == w[j][h]:
                            if w[i][1 - h] == w[j][1 - h]:
                                return
                            arcs[h + 1].append((2 * i + 1, 2 * j))
                            break
            for color in (1, 2):
                ed = []
                for h, edges in enumerate(arcs):
                    for a, b in edges:
                        ed.append((b, a) if h in (0, color) else (a, b))
                inc = [0] * (2 * n)
                adj = [[] for _ in inc]
                for a, b in ed:
                    adj[a].append(b)
                    inc[b] += 1
                stk = [i for i, z in enumerate(inc) if z == 0]
                used = 0
                while stk:
                    used += 1
                    for v in adj[stk.pop()]:
                        inc[v] -= 1
                        if inc[v] == 0:
                            stk.append(v)
                if used < 2 * n:
                    return
            if (r, c) == (rows, cols):
                hist[n] += 1
        if n < limit:
            for i, j in itertools.product(range(min(r + 1, rows)), range(min(c + 1, cols))):
                visit(w + [(i, j)], max(r, i + 1), max(c, j + 1))

    visit([], 0, 0)
    return max(hist, default=0)


def check_core():
    require(pattern_bound(2, 2, 5) == 5 and pattern_bound(2, 3, 10) == 8, "small_extrema")

    # 20-vertex (3, 3) 3-color acyclic witness
    covers = [
        [(0, 1), (1, 7), (2, 3), (3, 4), (4, 6), (7, 8), (8, 9)],
        [(0, 3), (1, 2), (2, 5), (3, 7), (4, 9), (5, 6), (6, 8)],
    ]
    ed = [[(2 * i, 2 * i + 1) for i in range(10)]]
    for pairs in covers:
        require(len({i for i, j in pairs}) == 7 and len({j for i, j in pairs}) == 7, "path_cover")
        ed.append([(2 * j, 2 * i + 1) for i, j in pairs])
    for j in range(3):
        arcs = {(a, b) if i == j else (b, a) for i in range(3) for a, b in ed[i]}
        while arcs:
            srcs = {u for u, v in arcs} - {v for u, v in arcs}
            require(bool(srcs), "acyclic_20")
            arcs = {(u, v) for u, v in arcs if u not in srcs}

    # Terminal child budget 3A + 2B <= 6 => max(82A + 6B) = 164 => 198 + 164 + 2 = 364
    best_child = max(82 * a + 6 * b for a, b in itertools.product(range(5), repeat=2) if 3 * a + 2 * b <= 6)
    require(best_child == 164, "terminal_children")
    del_cnt = 2 * (4 * 4 * (8 - 2) + 2) + 2
    require(del_cnt == 198 and del_cnt + best_child + 2 == 364 and 2 * 364 == 728, "exact_364_728")

    # 15 residue classes Newton forward-difference positivity certificate for all h >= 2
    def gap(h, b):
        m = Q(15 * h - b, 4)
        u = m + 1 + h
        return 512 * (Q(333, 8) * (m + 4) * h * (m - h) - 20 * h - 4 * u * u * (u - 1) - 4)

    for b in range(15):
        row = [gap(t, b) for t in range(2, 6)]
        for _ in range(4):
            require(row[0] > 0, "newton_pos")
            row = [v - u for u, v in zip(row, row[1:])]
    return del_cnt + best_child + 2, 728


MUTANTS = [
    ("3 * a + 2 * b <= 6", "3 * a + 2 * b <= 8"),
    ("- 20 * h - 4 * u", "- 2000 * h - 4 * u"),
    ("pattern_bound(2, 3, 10) == 8", "pattern_bound(2, 3, 10) == 9"),
    ("del_cnt + best_child + 2 == 364", "del_cnt + best_child + 2 == 376"),
    ("(7, 8), (8, 9)", "(7, 8), (8, 0)"),
    ("Q(333, 8)", "Q(100, 8)"),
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
    print("He matching finite basis 364 and 728 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
