import ast
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F
from pathlib import Path


def check(ok, why):
    if not ok:
        raise RuntimeError("AUDIT: " + why)


def edge(i, j):
    return tuple(sorted((i, j)))


def raw(c):
    if c == 1:
        return F(3, 2)
    if c < 6:
        return F(32 * c - 6, 17 * c)
    return F(20, 11)


def raw_lp(c, t, b):
    return (b >= 0 and t + b <= 2 and 2 * t + b + F(1, c) <= 4
            and 5 * t <= 8 + 6 * b)


def better(c):
    if c == 1:
        return F(8, 5), F(0)
    if c == 2:
        return F(7, 4), F(1, 6)
    return F(20, 11), F(2, 11)


def envelope(c, t, m, b):
    if m == 3:
        return t
    opts = [m * t * F(1, 2)]
    if b < m - 1:
        opts.append(F(1, c) + (m - 1) * t * F(1, 2))
    if b == 0:
        opts.append(t + F(m - 2, c))
    return min(opts)


def krs():
    check([raw(c) for c in range(1, 7)] ==
          [F(3, 2), F(29, 17), F(30, 17), F(61, 34), F(154, 85), F(20, 11)], "piecewise")
    for c in range(1, 50):
        t = raw(c)
        b = max(F(0), (5 * t - 8) * F(1, 6))
        check(raw_lp(c, t, b), "three constraints")
        u = t + F(1, 10000)
        check(not raw_lp(c, u, max(F(0), (5 * u - 8) * F(1, 6))), "LP optimum")
        u, beta = better(c)
        check(u >= t and ((u > t) == (c <= 5)), "strict improvement")
        for m in range(3, 28, 2):
            for v in range(m + 2):
                check(envelope(c, u, m, v) <= m - 1 + beta * (v - 1), "new potential")
    check(envelope(2, F(7, 4), 5, 0) == F(13, 4), "all four leaves")
    check(envelope(1, F(8, 5), 5, 0) == 4, "adjacent pairs all")
    check(14 * (22 - 14) == 112 and 14 * F(1, 30 - 22) == F(7, 4), "secant")
    for q in range(3, 55):
        check(F(2 * q + 1, q) > 2 and F(2 * q + 1, q) < F(2 * q - 1, q - 1),
              "complete obstruction")


def strong():
    es = []
    for base in [0, 16]:
        es.extend((base + i, base + 4 + j) for i in range(4) for j in range(4))
        es.extend((base + i, base + 8 + i) for i in range(8))
        for off in (8, 12):
            es.extend((base + off + i, base + off + j) for i, j in itertools.combinations(range(4), 2))
    es.extend((8 + i, 24 + i) for i in range(8))
    check(len(es) == 80 and all(0 <= u < v < 32 for u, v in es) and len(set(es)) == 80, "simple")
    deg = Counter(v for e in es for v in e)
    check(deg == Counter({i: 5 for i in range(32)}), "regular")
    line = [{j for j, f in enumerate(es) if i != j and set(e).intersection(f)}
            for i, e in enumerate(es)]
    H = [nb.union(*(line[j] for j in nb)) - {i} for i, nb in enumerate(line)]
    E = set(es)
    for i, e in enumerate(es):
        direct = {j for j, f in enumerate(es) if j != i and
                  any(a == b or edge(a, b) in E for a in e for b in f)}
        check(direct == H[i], "two hops")
    dv = list(map(len, H))
    check(dv == ([31] * 16 + [37] * 8 + [28] * 12) * 2 + [31] * 8, "edge degrees")
    Q = set(range(24))
    check(all(j in H[i] for i, j in itertools.combinations(Q, 2)), "strong pairs")

    def wt(q, S):
        return sum((F(1, 3 * q - dv[i]) for i in S if dv[i] >= 2 * q), F(0))

    check(wt(15, Q) == F(15, 7) > F(31, 15) > 2, "wall")
    check(wt(16, Q) == F(8, 11), "filter")
    hi = [i for i, dv0 in enumerate(dv) if dv0 >= 32]
    check(hi == list(range(16, 24)) + list(range(52, 60)), "high")
    halves = [hi[:8], hi[8:]]
    for j, half in enumerate(halves):
        for k, v in enumerate(half):
            check((H[v] & set(hi)) == (set(half) - {v}) | {halves[1 - j][k]}, "two cliques")
    cc = [9, 11, 18, 22, 15, 19, 10, 20, 17, 14, 8, 16, 21, 12, 13, 23, 1, 0, 4, 2, 7, 5, 3, 6,
          7, 10, 8, 6, 5, 3, 4, 0, 8, 1, 2, 9, 22, 20, 21, 10, 23, 11, 7, 14, 16, 13, 17, 15,
          18, 1, 19, 12, 4, 8, 5, 6, 3, 9, 2, 0, 3, 2, 0, 1, 10, 7, 6, 5, 1, 8, 7, 4, 12, 9, 11, 14,
          12, 10, 14, 11]
    check(set(cc) == set(range(24)) and len(cc) == len(H), "color range")
    conflicts = [(i, j) for i, nb in enumerate(H) for j in nb if i < j]
    check(len(conflicts) == 1252 and all(cc[i] != cc[j] for i, j in conflicts), "24 coloring")
    return dv


def kernel():
    krs()
    dv = strong()
    print("PASS: LIU_WANG_SHAO_2612_33441 SHARPENED=(8:5,7:4,20:11) G32_EDGES=" + str(len(dv)) +
          " Q15_WEIGHT=15:7 Q16_FILTER=8:11 CHI_S=24 CONFLICTS=1252")


# END KERNEL
MUTATIONS = [
    ("return F(3, 2)", "return F(4, 3)"),
    ("32 * c - 6, 17 * c", "32 * c - 5, 17 * c"),
    ("if c < 6:", "if c < 5:"),
    ("5 * t <= 8 + 6 * b", "5 * t <= 7 + 6 * b"),
    ("return F(8, 5), F(0)", "return F(7, 5), F(0)"),
    ("return F(7, 4), F(1, 6)", "return F(9, 5), F(1, 6)"),
    ("opts = [m * t * F(1, 2)]", "opts = [m * t]"),
    ("t + F(m - 2, c)", "t + F(m - 1, c)"),
    ("base + 4 + j", "base + 3 + j"),
    ("base + 8 + i", "base + 7 + i"),
    ("for off in (8, 12)", "for off in (8, 11)"),
    ("(8 + i, 24 + i)", "(8 + i, 23 + i)"),
    ("union(*(line[j] for j in nb)) - {i}", "union(*(line[j] for j in nb))"),
    ("a == b or edge(a, b) in E", "a == b and edge(a, b) in E"),
    ("dv[i] >= 2 * q", "dv[i] > 2 * q + 1"),
    ("3 * q - dv[i]", "3 * q + dv[i]"),
    ("Q = set(range(24))", "Q = set(range(25))"),
    ("cc = [9, 11, 18", "cc = [11, 11, 18"),
]


def process(path, opt):
    args = [sys.executable, "-B", "-S"]
    if opt:
        args.append("-O")
    env = dict(os.environ, PYTHONUTF8="0")
    return subprocess.run(args + [str(path)], env=env, capture_output=True, timeout=60)


def physical():
    here = Path(__file__)
    data = here.read_bytes()
    check(max(data) < 128 and not any(x in data for x in (47, 92)), "source characters")
    txt = data.decode("ascii")
    a = process(here, False)
    b = process(here, True)
    check(a.returncode == b.returncode == 0 and a.stdout == b.stdout and not a.stderr and not b.stderr,
          "cold baseline")
    prefix, rest = txt.split("# END KERNEL" + chr(10), 1)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(MUTATIONS):
            check(before in prefix, "anchor " + str(i + 1))
            mutated = prefix.replace(before, after, 1) + "# END KERNEL" + chr(10) + rest
            ast.parse(mutated)
            dest = Path(tmp).joinpath("m" + str(i + 1) + ".py")
            dest.write_bytes(mutated.encode("ascii"))
            for opt in (False, True):
                result = process(dest, opt)
                check(result.returncode != 0 and b"RuntimeError: AUDIT:" in result.stderr,
                      "survivor " + str(i + 1) + " " + str(opt))
    print("PASS: LIU_WANG_SHAO_2612_33441 PHYSICAL_MUTATIONS=" + str(len(MUTATIONS)) +
          "_IN_BOTH_MODES BASELINE_SHA16=" + hashlib.sha256(a.stdout).hexdigest()[:16])


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["--mutate"]:
        physical()
    else:
        check(len(sys.argv) == 1, "unknown option")
        kernel()


if __name__ == "__main__":
    main()
