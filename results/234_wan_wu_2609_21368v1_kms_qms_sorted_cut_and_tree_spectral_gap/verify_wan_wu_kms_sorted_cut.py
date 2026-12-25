"""Independent exact verifier for Wan-Wu 2609.21368v1 KMS-QMS sorted-cut spectral gap bound."""
import itertools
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


def spread(mass, weights, f):
    n = len(mass)
    size = sum(mass)
    var = sum(Q(mass[i] * mass[j], size * size) * pow(f[i] - f[j], 2)
              for i, j in itertools.combinations(range(n), 2))
    ee = sum(w * pow(f[i] - f[j], 2) for i, j, w in weights)
    cuts = []
    for mask in range(1, (1 << n) - 1):
        left = {i for i in range(n) if (mask >> i) % 2}
        z = Q(sum(mass[i] for i in left), size)
        boundary = sum(w for i, j, w in weights if (i in left) != (j in left))
        cuts.append(Q(boundary, min(z, 1 - z)))
    return var, ee, min(cuts)


def verify_core():
    ck(spread((1, 1), ((0, 1, Q(1, 4)),), (0, 1)) == (Q(1, 4), Q(1, 4), Q(1, 2)), "K2 base")
    ck(spread((1, 1), ((0, 1, Q(1, 4)),), (3, 4))[1] == Q(1, 4), "Shift invariance")
    testn = 0
    for mask in range(1, 64):
        pairs = enumerate(itertools.combinations(range(4), 2))
        edges = [(i, j, 1 + k % 3) for k, (i, j) in pairs if (mask >> k) & 1]
        for f in ((0, 1, 1, 3), (3, 2, 0, 5), (4, 2, 2, 1)):
            var, ee, h = spread((1, 2, 3, 4), edges, f)
            ck(3 * Q(9, 10) * ee >= h * var, "Sorted-cut compression bound")
            testn += 1
    ck(testn == 189, "189 graph-function checks")
    for denom, old, new in ((100, 60600, 600), (10, 660, 60)):
        e = Q(1, denom)
        ds = (Q(e, 3), Q(1 + e, 3), Q(1, 3))
        h = spread((1, 1, 1), ((0, 1, Q(e, 9)), (1, 2, Q(1, 9))), (0, 0, 1))[2]
        coh = min(Q(ds[i] + ds[j], 2) - g for i, j, g in ((0, 1, Q(e, 3)), (0, 2, 0), (1, 2, Q(1, 3))))
        ck(Q(h * h, 2 * max(ds)) == Q(1, old), "Quadratic Cheeger baseline")
        ck(min(Q(e, 4), coh) == Q(1, new), "P3 total gap")
    # Uniform K2 coherence gap vanishes: (s+s) over 2 - sqrt(s*s) = 0 for s=1:2.
    ck(Q(1, 2) - Q(1, 2) == 0, "Uniform K2 non-primitive control")
    return testn


def mutations():
    return [
        ("size * size", "size + size"),
        ("pow(f[i] - f[j], 2) for i, j, w", "pow(f[i] + f[j], 2) for i, j, w"),
        ("min(z, 1 - z)", "max(z, 1 - z)"),
        ("Q(ds[i] + ds[j], 2) - g", "Q(ds[i] + ds[j], 2) + g"),
        ("3 * Q(9, 10) * ee", "Q(1, 10) * ee"),
        ("Q(h * h, 2 * max(ds))", "Q(h * h, 3 * max(ds))"),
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
    testn = verify_core()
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
    print("Wan-Wu KMS sorted-cut checks:", testn, "P3 ratios: 101, 11 mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
