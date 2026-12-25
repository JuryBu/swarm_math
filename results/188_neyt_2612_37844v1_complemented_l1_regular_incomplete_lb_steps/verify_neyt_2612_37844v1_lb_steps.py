"""Exact rational verification of Neyt 2612.37844v1 step norms 3m, trace, and weight lower bound."""
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


def equal(x, y, label):
    if x != y:
        raise ValueError("FAIL " + label)


def weight(n, i, a):
    return Q(1, i if a <= n else a)


def shear(n, diag, edges):
    d = dict(diag)
    for (i, j, a), v in edges.items():
        if a <= n:
            d[i] = d.get(i, 0) + v
            d[j] = d.get(j, 0) - v
    return d


def lens(n, d, e):
    x = shear(n, d, e)
    return sum(map(abs, x.values())) + sum(abs(v) * weight(n, i, a) for (i, j, a), v in e.items())


def common(i, a):
    return Q(1, max(i, a))


def suite():
    e = {(2, 4, 1): 3, (2, 3, 3): -2}
    d = {2: 2, 3: 1}
    equal(shear(1, d, e), {2: 5, 3: 1, 4: -3}, "direction")
    equal(lens(1, d, e), Q(67, 6), "first norm")
    equal(lens(3, d, e), Q(23, 2), "later norm")
    for m in range(2, 9):
        for n in range(1, m):
            x = {(1, 2, m): 1}
            equal(lens(m, {}, x), 3 * m * lens(n, {}, x), "attains")
            for i, a in product(range(1, 10), repeat=2):
                v = {(i, i + 1, a): 1}
                equal(common(i, a), min(weight(s, i, a) for s in (1, a + 1)) if a > 1 else Q(1, i), "weight")
                equal(lens(m, {}, v) <= 3 * m * lens(n, {}, v), True, "bound")
        v = {(m, m + 1, m): -1}
        equal(lens(m, {m: 1, m + 1: -1}, v), Q(1, m), "Cauchy")
        equal(lens(1, {}, v), Q(1, m), "cheap layer")
        equal(sum(shear(m, d, e).values()), 3, "trace")


# MUTATION TABLE
def mutations():
    return [
        ("i if a <= n else a", "i if a < n else a"),
        ("if a <= n:", "if a < n:"),
        ("d.get(i, 0) + v", "d.get(i, 0) - v"),
        ("d.get(j, 0) - v", "d.get(j, 0) + v"),
        ("d = dict(diag)", "d = dict()"),
        ("sum(map(abs, x.values()))", "abs(sum(x.values()))"),
        ("abs(v) * weight", "v * weight"),
        ("max(i, a)", "min(i, a)"),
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
            print("DIR188_NEYT_LB_STEPS_VERIFIED mutants=" + str(n))
    except ValueError as ex:
        print(ex, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
