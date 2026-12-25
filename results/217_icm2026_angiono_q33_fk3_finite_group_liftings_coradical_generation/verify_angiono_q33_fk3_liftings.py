"""Independent exact verifier for ICM 2026 Angiono Question 3.3 FK_3 finite-group liftings."""
import itertools
import math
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


def gram(m, l):
    a = 3 * m
    return [[a, l, -l], [l, a, l], [-l, l, a]]


def det3(a):
    return sum(
        a[0][j] * (a[1][(j + 1) % 3] * a[2][(j + 2) % 3] - a[2][(j + 1) % 3] * a[1][(j + 2) % 3])
        for j in range(3)
    )


def rank(rr):
    basis = {}
    for z in rr:
        a = {k: v for k, v in z.items() if v}
        while a:
            k = min(a)
            if k not in basis:
                basis[k] = a
                break
            b = basis[k]
            x, y = a[k], b[k]
            a = {i: y * a.get(i, 0) - x * b.get(i, 0) for i in set(a) | set(b)}
            g = math.gcd(*a.values())
            a = {i: divmod(c, g)[0] for i, c in a.items() if c}
    return len(basis)


def verify_core():
    checked = 0
    for m, l in itertools.product(range(-5, 6), repeat=2):
        a = gram(m, l)
        ck(det3(a) == (3 * m - 2 * l) * pow(3 * m + l, 2), "Trace determinant factorization")
        ck(all(any(row) for row in a) == bool(m or l), "Odd-layer individual pairing")
        checked += 1
    r1 = rank([dict(enumerate(v)) for v in gram(2, 3)])
    r2 = rank([dict(enumerate(v)) for v in gram(1, -3)])
    r0 = rank([dict(enumerate(v)) for v in gram(0, 0)])
    ck((r1, r2, r0) == (2, 1, 0), "Resonance ranks")
    return checked, r1, r2


def mutations():
    return [
        ("a = 3 * m", "a = 2 * m"),
        ("[l, a, l]", "[l, a, -l]"),
        ("[-l, l, a]", "[l, l, a]"),
        ("(3 * m - 2 * l) * pow(3 * m + l, 2)", "(3 * m + 2 * l) * pow(3 * m + l, 2)"),
        ("gram(2, 3)", "gram(2, 2)"),
        ("gram(1, -3)", "gram(1, 3)"),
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
    checked, r1, r2 = verify_core()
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
    print("Angiono Q3.3 FK3 grid:", checked, "resonances:", r1, r2, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
