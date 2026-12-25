"""Independent exact verifier for Tu 2610.26125v1-v2 8D 15-vertex smooth Fano polytope."""
import functools
import itertools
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


def vertices():
    out = []
    u = [tuple(int(i == j) for i in range(8)) for j in range(8)]
    for i, tail in enumerate(((1, 1), (-1, 2), (2, -1))):
        a, b = u[2 * i:2 * i + 2]
        out.extend((a, b, tuple(-s - t for s, t in zip(a[:6], b[:6])) + tail))
    for tail in ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)):
        out.append((0,) * 6 + tail)
    return out


def minors(v, n):
    @functools.lru_cache(None)
    def det(rows):
        if not rows:
            return 1
        j = n - len(rows)
        s = 0
        for i, r in enumerate(rows):
            if v[r][j]:
                s += pow(-1, i) * v[r][j] * det(rows[:i] + rows[i + 1:])
        return s
    return det


def verify_core():
    v = vertices()
    weights = [1] * 9 + [1, 1, 1, 3, 3, 1]
    ck(all(sum(w * row[j] for w, row in zip(weights, v)) == 0 for j in range(8)), "Interior origin")
    det = minors(v, 8)
    side = minors([r + (1,) for r in v], 9)
    bad, facets, bases = [], set(), []
    hist = {0: 0, 1: 0, 2: 0, 3: 0}
    universe = tuple(range(15))
    for g in itertools.combinations(universe, 8):
        value = abs(det(g))
        ck(value in hist, "Minor range")
        hist[value] += 1
        if not value:
            continue
        gs = frozenset(g)
        bases.append(gs)
        if value > 1:
            bad.append(gs)
        heights = {}
        for j in universe:
            if j not in gs:
                inv = sum(x > j for x in g)
                heights[j] = pow(-1, inv) * side(tuple(sorted(g + (j,))))
        if min(heights.values()) >= 0 or max(heights.values()) <= 0:
            facets.add(gs.union(j for j, h in heights.items() if not h))
    ck(hist == {0: 5940, 1: 432, 2: 54, 3: 9}, "Exact minor histogram")
    ck(len(facets) == 162, "162 facets")
    ck(all(len(g) == 8 and abs(det(tuple(sorted(g)))) == 1 for g in facets), "Unimodular facets")
    ck(len(v) == 15 and len(set.union(*(set(g) for g in facets))) == 15, "All 15 vertices")
    ck(all(any(i not in g for g in bases) for i in universe), "No coloop")
    hits = [b for b in itertools.combinations(universe, 2) if all(not g.isdisjoint(b) for g in bad)]
    expected = [b for k in range(3) for b in itertools.combinations(range(3 * k, 3 * k + 3), 2)]
    ck(hits == expected and not any(all(i in g for g in bad) for i in universe), "Exact 9 hitting pairs")
    ck(all(all(not g.isdisjoint(b) for g in bases) for b in hits), "Cocircuit pairs")
    adj = set().union(*(set(itertools.combinations(sorted(g), 2)) for g in facets))
    for n in range(1, 5):
        for b in itertools.combinations(universe, n):
            if all(pair not in adj for pair in itertools.combinations(b, 2)):
                ck(n < 4 and any(g.isdisjoint(b) for g in bad), "No independent transversal")
    return len(bases), len(bad), len(facets)


def mutations():
    return [
        ("(-1, 2), (2, -1)", "(-1, 1), (2, -1)"),
        ("s += pow(-1, i)", "s += pow(1, i)"),
        ("if value > 1:", "if value > 2:"),
        ("pow(-1, inv) * side", "pow(1, inv) * side"),
        ("if not h))", "if h))"),
        ("[1, 1, 1, 3, 3, 1]", "[1, 1, 1, 2, 3, 1]"),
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
    print("Tu 8D smooth Fano bases_bad_facets:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
