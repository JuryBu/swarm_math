"""Independent exact verifier for Boyer 3x3 semimagic cubes 6552^2 difference-product divisibility."""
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


def diff(a, b):
    return a * b * (b - a)


def verify_core():
    # Verify F_3^2 reindexing bijection (i, j) -> ((i+j)%3, (i-j)%3).
    img = {((i + j) % 3, (i - j) % 3) for i in range(3) for j in range(3)}
    ck(len(img) == 9, "F3^2 bijection")
    counts = []
    for m, expect in ((7, 87), (9, 87), (13, 389), (8, None)):
        cubes = {pow(z, 3, m) for z in range(m)}
        got = 0
        best = 0
        for base in cubes:
            offsets = [(x - base) % m for x in cubes]
            for a, b, c, d in itertools.product(offsets, repeat=4):
                if not all((base + x + y) % m in cubes for x in (a, b) for y in (c, d)):
                    continue
                got += 1
                best = max(best, len({0, a, b}) + len({0, c, d}))
                mod = 64 if m == 8 else m * m
                ck(diff(a, b) * diff(c, d) % mod == 0, "Modulus divisibility")
        if expect is not None:
            ck((got, best) == (expect, 4), "Exact tuple count and support cap")
        counts.append((m, got))
    ck(8 * 7 * 9 * 13 == 6552 and diff(2, 5) == 30, "6552 product")
    return counts


def mutations():
    return [
        ("pow(z, 3, m)", "pow(z, 2, m)"),
        ("(base + x + y) % m", "(base + x - y) % m"),
        ("a * b * (b - a)", "a * b * (b + a)"),
        ("offsets = [(x - base) % m for x in cubes]", "offsets = list(range(m))"),
        ("((i + j) % 3, (i - j) % 3)", "((i + j) % 3, (i + j) % 3)"),
        ("8 * 7 * 9 * 13 == 6552", "8 * 7 * 9 * 13 == 1638"),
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
    counts = verify_core()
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
    print("Boyer 6552^2 divisibility counts:", counts, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
