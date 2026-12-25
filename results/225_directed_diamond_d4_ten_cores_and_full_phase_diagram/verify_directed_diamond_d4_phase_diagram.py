"""Independent exact verifier for directed diamond D_4 10 cores and full phase diagram."""
import itertools as it
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def graph_masks(n):
    vertices = range(n)
    pairs = tuple(it.combinations(vertices, 2))

    def bit(i, j):
        return 1 << (n * i + j)

    edgeopts = [(bit(i, j), bit(j, i), bit(i, j) | bit(j, i)) for i, j in pairs]
    bad = set()
    for i, j, k, l in it.product(vertices, repeat=4):
        arcs = ((i, j), (i, k), (j, k), (j, l), (k, l))
        if all(u != v for u, v in arcs):
            bad.add(sum({bit(u, v) for u, v in arcs}))
    forbidden = tuple(sorted(bad))
    classes = set()
    total = 0
    for choice in it.product(*edgeopts):
        code = sum(choice)
        if any(code & f == f for f in forbidden):
            continue
        total += 1
        reps = [
            sum(bit(p[u], p[v]) for u in vertices for v in vertices if code & bit(u, v))
            for p in it.permutations(vertices)
        ]
        classes.add(min(reps))
    return total, len(classes)


def verify_core():
    census = [graph_masks(n) for n in range(1, 6)]
    ck(census == [(1, 1), (3, 2), (20, 5), (16, 2), (0, 0)], "Template census")
    for a in map(Q, (0, Q(3, 4), Q(4, 3), Q(3, 2), 2, 3, 4, Q(11, 2))):
        for s in (Q(i, 12) for i in range(13)):
            for t in (Q(i, 12) for i in range(13)):
                if s + t > 1:
                    continue
                z = 1 - s - t
                w = 2 * a * s * t + 2 * z * (s + t)
                v = (s - t) * Q(1, 2)
                u = s + t
                ck(w == 2 * u + (a * Q(1, 2) - 2) * u * u - 2 * a * v * v, "Quadratic identity")
                if a <= 2:
                    opt = Q(2, 4 - a)
                    gap = (4 - a) * Q(1, 2) * pow(u - opt, 2) + 2 * a * v * v
                else:
                    opt = a * Q(1, 2)
                    gap = 2 * a * v * v + z * ((a - 2) * (1 - z) + a * z * Q(1, 2))
                ck(w + gap == opt and gap >= 0, "KKT deficit")
        if 0 < a < 4:
            ck(4 - pow(2 - a, 2) == a * (4 - a) > 0, "Hessian minor")
    return census


def mutations():
    return [
        ("(j, l), (k, l)", "(j, l), (l, k)"),
        ("bit(i, j) | bit(j, i)", "bit(i, j) & bit(j, i)"),
        ("2 * a * s * t + 2 * z", "a * s * t + 2 * z"),
        ("u = s + t", "u = s - t"),
        ("a * z * Q(1, 2)", "a * z * Q(1, 3)"),
        ("4 - pow(2 - a, 2)", "4 + pow(2 - a, 2)"),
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
    census = verify_core()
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
    print("D4 templates:", census, "phase criticals 4:3, 2:1, pi=1:2 mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
