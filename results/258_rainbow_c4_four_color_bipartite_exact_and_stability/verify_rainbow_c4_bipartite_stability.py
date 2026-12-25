"""Independent exact verifier for 4-color bipartite rainbow C4 bound 3m^2n^2_over_32 and stability."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def chi(j, x):
    return -1 if (((j & 1) & (x & 1)) ^ (((j >> 1) & 1) & ((x >> 1) & 1))) else 1


def eval_coloring(grid):
    m = len(grid)
    n = len(grid[0])
    rb = 0
    for a1, a2 in itertools.combinations(range(m), 2):
        for b1, b2 in itertools.combinations(range(n), 2):
            if len({grid[a1][b1], grid[a1][b2], grid[a2][b1], grid[a2][b2]}) == 4:
                rb += 1
    gs = []
    for j in range(4):
        mat = [[chi(j, grid[a][b]) for b in range(n)] for a in range(m)]
        g = [[sum(mat[a][b] * mat[a2][b] for b in range(n)) for a2 in range(m)] for a in range(m)]
        gs.append(g)
    frob = [sum(g[a][a2] * g[a][a2] for a in range(m) for a2 in range(m)) for g in gs]
    cross = sum(
        gs[j][a][a2] * gs[k][a][a2]
        for j, k in itertools.combinations(range(4), 2)
        for a in range(m)
        for a2 in range(m)
    )
    nd_sq = 0
    bad_rect = 0
    for a in range(m):
        for a2 in range(m):
            cnt = [0, 0, 0, 0]
            for b in range(n):
                cnt[grid[a][b] ^ grid[a2][b]] += 1
            nd_sq += sum(cnt[d] * cnt[d] for d in (1, 2, 3))
            for b in range(n):
                for b2 in range(n):
                    if (grid[a][b] ^ grid[a][b2] ^ grid[a2][b] ^ grid[a2][b2]) != 0:
                        bad_rect += 1
    t_val = m * m * n * n
    ck(16 * nd_sq == 3 * sum(frob) - 2 * cross, "Exact character Gram identity")
    ck(128 * rb <= 16 * nd_sq <= 12 * t_val, "Main upper bound chain")
    eta0 = F(bad_rect, t_val)
    ck(4 * eta0 == 3 - F(sum(frob[1:]), t_val), "Exact bad-quad identity")
    deficit = F(3, 32) - F(rb, t_val)
    ck(eta0 <= F(32, 3) * deficit, "Quantitative stability bound")
    return rb, eta0, deficit


def verify_core():
    cnt = 0
    for bits in itertools.product(range(4), repeat=6):
        g = [list(bits[:3]), list(bits[3:])]
        eval_coloring(g)
        cnt += 1
    ck(cnt == 4096, "Exhausted all 4096 2x3 colorings")
    g33 = [[0, 1, 2], [1, 0, 3], [2, 3, 0]]
    ck(eval_coloring(g33)[0] == 6, "Sharp 3x3 rainbow count 6")
    g44 = [[a ^ b for b in range(4)] for a in range(4)]
    rb4, eta4, def4 = eval_coloring(g44)
    ck(rb4 == 24 and eta4 == 0 and def4 == 0, "Exact 4x4 XOR equality")
    g44_pert = [row[:] for row in g44]
    g44_pert[0][0] = 1
    rb_p, eta_p, def_p = eval_coloring(g44_pert)
    ck(rb_p < 24 and 0 < eta_p <= F(32, 3) * def_p, "Perturbed stability check")
    return cnt, rb4, rb_p


def mutations():
    return [
        ("== 4:", "== 3:"),
        ("3 * sum(frob) - 2 * cross", "3 * sum(frob) + 2 * cross"),
        ("F(32, 3) * deficit", "F(16, 3) * deficit"),
        ("grid[a][b] ^ grid[a2][b]", "(grid[a][b] + grid[a2][b]) % 4"),
        ("rb4 == 24", "rb4 == 25"),
        ("!= 0:", "== 0:"),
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
    res = verify_core()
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
    print("Rainbow C4 bipartite exact_stability cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
