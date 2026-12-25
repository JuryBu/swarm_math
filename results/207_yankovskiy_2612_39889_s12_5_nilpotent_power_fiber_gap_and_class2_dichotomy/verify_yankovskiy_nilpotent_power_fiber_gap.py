import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter


def need(ok, label):
    if not ok:
        raise ValueError(label)


def upstep(a, b):
    c = []
    for row in a:
        out = 0
        for j, v in enumerate(b):
            if row & (1 << j):
                out ^= v
        c.append(out)
    return tuple(c)


def utbits(d):
    slots = [(i, j) for i in range(d + 1) for j in range(i + 1, d + 1)]
    bad = 0
    for z in range(1 << len(slots)):
        n = [0] * (d + 1)
        for u, (i, j) in enumerate(slots):
            if z & (1 << u):
                n[i] |= 1 << j
        b = tuple(n)
        m = 1
        while m < d:
            b = upstep(b, b)
            m *= 2
        cond = all(n[i] & (1 << (i + 1)) for i in range(d))
        need(any(b) == cond, "upper")
        bad += any(b)
    need(bad * (1 << d) == (1 << len(slots)), "upper")
    return bad


def groups():
    need(upstep((6, 8, 8, 0), (6, 8, 8, 0)) == (0, 0, 0, 0), "upper")
    ut = [utbits(d) for d in (1, 2, 4)]
    need(ut == [1, 2, 64], "upper")
    for a in (1, 2, 3):
        m = 1 << a
        for odd in (1, 3, 5):
            n = m * odd
            yes = 0
            for x, y, z in itertools.product(range(m), repeat=3):
                b = c = d = 0
                for j in range(n):
                    b, c, d = (b + x) % m, (c + y) % m, (d + z + b * y) % m
                hit = (b, c, d) == (0, 0, 0)
                need(hit == ((x * y) % 2 == 0), "heis")
                yes += hit
            need(4 * yes == 3 * pow(m, 3), "heis")
    for p, a in ((3, 1), (3, 2), (5, 1)):
        s = pow(p, a)
        m = p * s
        powers = Counter()
        for i, j in itertools.product(range(m), range(p)):
            x = y = 0
            for k in range(s):
                x, y = (x + pow(1 + s, y, m) * i) % m, (y + j) % p
            need((x, y) == ((s * i) % m, 0), "odd")
            powers[(x, y)] += 1
        need(len(powers) == p and max(powers.values()) == m, "odd")
        need(powers[(0, 0)] * p == m * p, "odd")
    for n in (1, 3, 9, 15):
        c = Counter((n * a % 8, n * b % 9) for a, b in itertools.product(range(8), range(9)))
        need(c[(0, 0)] == math.gcd(n, 8) * math.gcd(n, 9), "odd")
    return ut


def probe():
    groups()


CHANGES = (
    ("n[i] |= 1 << j", "n[i] |= 1 << i", "upper"),
    ("out ^= v", "out |= v", "upper"),
    ("(1 << (i + 1))", "(1 << i)", "upper"),
    ("d + z + b * y", "d + z + x * y", "heis"),
    ("((x * y) % 2 == 0)", "((x * y) % 2 == 1)", "heis"),
    ("pow(1 + s, y, m) * i", "pow(1 + s, y, m) * (i + 1)", "odd"),
    ("n * a % 8, n * b % 9", "n * a % 4, n * b % 9", "odd"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        try:
            probe()
        except ValueError as exc:
            print("REJECT", exc)
            return 23
        return 0
    need(not sys.argv[1:], "args")
    ut = groups()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    core, sep, tail = src.partition("CHANGES = (")
    need(bool(sep), "source")
    with tempfile.TemporaryDirectory() as td:
        for old, new, why in CHANGES:
            need(core.count(old) == 1, old)
            path = pathlib.Path(td).joinpath("changed.py")
            path.write_bytes((core.replace(old, new) + sep + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cp = subprocess.run([sys.executable] + flags + [str(path), "probe"], capture_output=True)
            want = ("REJECT " + why + chr(10)).encode("ascii")
            need((cp.returncode, cp.stdout, cp.stderr) == (23, want, b""), old)
    print("YANKOVSKIY_S12_5_PASS UT=", ut, " mutations=", len(CHANGES), sep="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
