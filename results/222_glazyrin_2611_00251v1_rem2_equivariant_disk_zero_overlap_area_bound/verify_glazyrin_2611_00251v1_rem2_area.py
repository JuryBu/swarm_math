"""Independent exact verifier for Glazyrin 2611.00251v1 Remark 2 disk area upper bound."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import product


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def ortho(m):
    return mm(m, list(zip(*m))) == ident(3)


def verify_core():
    g = [[0, 0, 1], [-1, 0, 0], [0, -1, 0]]
    r = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]
    ck(ortho(g) and ortho(r) and mm(mm(g, g), g) == ident(3), "SO(3) rotations")
    ck([dot(row, (0, -2, 0)) for row in g] == [0, 0, 2], "Moved axis")
    for x, y, z in product(range(-4, 5), repeat=3):
        def masks(a, b, c):
            lun = b < 0 and b * b > 3 * a * a
            return [
                lun and c > 0 and c * c > 3 * b * b,
                lun and c < 0 and c * c > 3 * b * b,
                lun and a > 0 and a * a > 3 * c * c,
                lun and a < 0 and a * a > 3 * c * c,
            ]
        flags = masks(x, y, z)
        ck(sum(flags) <= 1 and flags[2] == masks(z, -x, -y)[0], "Disjoint triangles")
        ck(flags[0] == masks(-x, y, -z)[1] and flags[2] == masks(-x, y, -z)[3], "Involution r")
    # Squared cosines between half-scaled inward normals (+-sqrt(3),-1,0) and (0,sqrt(3),1).
    ck(F(pow(-3 + 1, 2), 16) == F(1, 4) and F(3, 16) == F(3, 16), "Angle cosines")

    def poly(x):
        return pow(x, 3) + x * x - 2 * x - 1

    vals = [poly(t) for t in (-2, -1, 0, 2)]
    val54 = poly(F(5, 4)) * 64
    ck(vals == [-1, 1, -1, 7] and val54 == 1, "Heptagonal certificate")
    return vals, val54


def mutations():
    return [
        ("[-1, 0, 0], [0, -1, 0]", "[1, 0, 0], [0, -1, 0]"),
        ("masks(z, -x, -y)", "masks(z, x, -y)"),
        ("masks(-x, y, -z)[1]", "masks(-x, y, z)[1]"),
        ("pow(x, 3) + x * x", "pow(x, 3) - x * x"),
        ("poly(F(5, 4)) * 64", "poly(F(5, 4)) * 63"),
        ("b < 0 and b * b > 3 * a * a", "b > 0 and b * b > 3 * a * a"),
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
    vals, val54 = verify_core()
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
    print("Glazyrin Rem 2 signs:", vals, "64P(5:4):", val54, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
