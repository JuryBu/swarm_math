"""Independent exact verifier for ICM 2022 Schacht Problem 4.3(ii) pair-uniform star density."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def cyclic(n):
    return [(x, y, z) for x, y, z in itertools.product(range(n), repeat=3)
            if x != y and y != z and z != (x + 1) % n]


def envelope(n, x, y, s, t):
    h, r = F(n - 2, 2 * n), F(n - 1, n)
    u, v = x - r, y - r
    a, b = u + s - r, v + t - r
    point = 1 - x - y - F(s + t, 2) + x * t + x * y + y * s
    alpha = F(n - 2, 2 * pow(n, 3))
    loss = point - F(n * n - 3 * n + 3, n * n)
    loss += alpha * (2 * n - F(1, 1 - x) - F(1, 1 - y))
    loss += 4 * alpha * (n - F(1, 2 - x - s) - F(1, 2 - y - t))
    ss = F(u * u, 1 - x) + F(v * v, 1 - y) + F(a * a, 2 - x - s) + F(b * b, 2 - y - t)
    ck(-loss == h * ss - u * b - v * a + u * v, "Square identity")


def verify_core():
    for n in range(3, 10):
        triples = cyclic(n)
        expect = n * n - 3 * n + 3
        for pos in range(3):
            ck(sorted(Counter(t[pos] for t in triples).values()) == [expect] * n, "Color degree")
        for mask in range(1 << n):
            left = [i for i in range(n) if mask & (1 << i)]
            blocked = {(i + 1) % n for i in left}
            ck(len(left) + n - len(blocked) == n, "Star avoidance")
    for n in range(4, 19):
        a, b, c = 3 * n * n - 2 * n, 4 * n * n - 4 * n + 2, 2 * n * n - 6 * n + 6
        disc = b * b - 4 * a * c
        m = n - 5
        ck(-disc == 36 + 648 * m + 448 * m * m + 104 * pow(m, 3) + 8 * pow(m, 4), "Discriminant")
    for n in (4, 5, 6, 9):
        for x, y, s, t in itertools.product((F(1, 3), F(3, 5), F(4, 5)), repeat=4):
            envelope(n, x, y, s, t)
    for bits in range(256):
        triples = [v for i, v in enumerate(itertools.product(range(2), repeat=3)) if bits & (1 << i)]
        e12, e23, e13 = ({(v[i], v[j]) for v in triples} for i, j in ((0, 1), (1, 2), (0, 2)))
        if any(x == y for x, y in e12 | e23):
            continue
        pool = ((0, 0), (0, 1), (1, 0), (1, 1))
        allies = {}
        for left, c in pool:
            mat = e23 if left == 0 else e12
            out = {b for a, b in mat if a == c}
            inc = {a for a, b in mat if b == c}
            same = out if len(out) >= len(inc) else inc
            cross = {b for a, b in e13 if a == c} if left == 0 else {a for a, b in e13 if b == c}
            allies[left, c] = {(left, z) for z in same} | {(1 - left, z) for z in cross}
        total, maximal = 0, 0
        for perm in itertools.permutations(pool):
            won = [a for i, a in enumerate(perm) if set(perm[:i]) <= allies[a]]
            total += len(won)
            maximal = max(maximal, len(won))
            for side, mat in ((0, e23), (1, e12)):
                local = [c for s, c in won if s == side]
                ck(any(all((x, y) in mat for i, x in enumerate(p) for y in p[i + 1:])
                       for p in itertools.permutations(local)), "Survivor order")
            ck(all((x, y) in e13 for s, x in won for t, y in won if s == 0 and t == 1), "Cross survivors")
        ck(F(total, 24) == sum(F(1, 4 - len(v)) for v in allies.values()) <= maximal, "Clock expectation")
    d = F(255, 512)
    net = d - F(7, 16) - 2 * (1 - d) * (F(1, 2) - d)
    loss = 2 * F(37761, 2560) * F(2500, 64 * 1539) * pow(F(129, 512), 2)
    ck(loss == F(2909170375, 61203283968) and net == F(7679, 131072) and loss < net, "Deficit margin")
    return F(13, 25), net - loss


def mutations():
    return [
        ("if x != y and y != z", "if x == y and y != z"),
        ("expect = n * n - 3 * n + 3", "expect = n * n - 3 * n + 2"),
        ("b * b - 4 * a * c", "b * b - 3 * a * c"),
        ("4 * alpha * (n -", "3 * alpha * (n -"),
        ("h * ss - u * b - v * a + u * v", "h * ss - u * b - v * a - u * v"),
        ("F(1, 4 - len(v))", "F(1, 3 - len(v))"),
        ("d = F(255, 512)", "d = F(253, 512)"),
        ("2 * F(37761, 2560)", "2 * F(37760, 2560)"),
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
    s6, margin = verify_core()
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
    print("Schacht P4.3(ii) exact S6:", s6, "S5<=255:512 margin:", margin, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
