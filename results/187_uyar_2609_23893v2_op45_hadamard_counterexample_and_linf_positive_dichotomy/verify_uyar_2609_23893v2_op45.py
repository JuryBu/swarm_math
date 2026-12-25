"""Exact rational verification for Uyar 2609.23893v2 Open Problem 4.5 block-Hadamard counterexample."""
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


def equal(x, y, label):
    if x != y:
        raise ValueError("FAIL " + label)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def had(a, b):
    return 1 - 2 * (bin(a & b).count("1") % 2)


def scaled(k):
    side = 1 << (2 * k)
    amp = Q(1, k * (1 << k))
    modentry = Q(1, 1 << k)
    return side * amp * amp, side * pow(side * modentry * amp, 2)


def suite():
    for m in range(5):
        d = 1 << m
        rows = [[had(i, j) for j in range(d)] for i in range(d)]
        for i, row in enumerate(rows):
            for j, other in enumerate(rows):
                equal(dot(row, other), d * int(i == j), "Gram")
    equal([had(5, j) for j in range(8)], [1, -1, 1, -1, -1, 1, -1, 1], "Walsh")
    for k in range(1, 10):
        equal(scaled(k), (Q(1, k * k), Q(pow(4, k), k * k)), "norms")
    box = [1, 2, 5, 0]
    for i in range(4):
        row = [had(i, j) for j in range(4)]
        vals = [abs(dot(row, [x * s for x, s in zip(box, signs)])) for signs in product((-1, 1), repeat=4)]
        equal(max(vals), 8, "row envelope")
    equal(max(abs(a + b) + abs(a - b) for a, b in product((-1, 1), repeat=2)), 2, "different witnesses")
    # Confirm non-preservation of binary join by l2 norm: ||e1 v e2||_2^2 = 2 != 1.
    e1 = (1, 0)
    e2 = (0, 1)
    join = tuple(max(x, y) for x, y in zip(e1, e2))
    equal(dot(join, join), 2, "join-norm")


# MUTATION TABLE
def mutations():
    return [
        ("a & b", "a | b"),
        ("1 - 2 *", "1 + 2 *"),
        ("side = 1 << (2 * k)", "side = 1 << k"),
        ("amp = Q(1, k *", "amp = Q(2, k *"),
        ("modentry = Q(1,", "modentry = Q(2,"),
        ("pow(side * modentry * amp, 2)", "pow(side * modentry * amp, 1)"),
        ("sum(i * j", "sum(i + j"),
        ("max(x, y)", "min(x, y)"),
    ]


def physical():
    raw = Path(__file__).read_bytes()
    equal(raw.isascii() and chr(13).encode() not in raw and raw.endswith(bytes([10])), True, "ascii-lf")
    source = raw.decode("ascii")
    equal(max(map(len, source.splitlines())) <= 115, True, "line-width")
    for bad in (chr(47), chr(92), chr(42) * 2, ".bit" + "_count(", "as" + "sert "):
        equal(bad not in source, True, "forbidden")
    head, tail = source.split("# MUTATION TABLE", 1)
    mods = mutations()
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as td:
        file = Path(td).joinpath("variant.py")
        for old, new in mods:
            equal(head.count(old), 1, "mutation target " + old)
            src = head.replace(old, new, 1) + "# MUTATION TABLE" + tail
            file.write_bytes(src.encode("ascii"))
            p = subprocess.run([sys.executable, *flags, str(file), "child"], capture_output=True, timeout=10)
            equal((p.returncode, p.stdout, p.stderr.startswith(b"FAIL ")), (1, b"", True), "survivor " + old)
    return len(mods)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        suite()
        if sys.argv[1:] != ["child"]:
            n = physical()
            print("DIR187_UYAR_OP45_VERIFIED mutants=" + str(n))
    except ValueError as ex:
        print(ex, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
