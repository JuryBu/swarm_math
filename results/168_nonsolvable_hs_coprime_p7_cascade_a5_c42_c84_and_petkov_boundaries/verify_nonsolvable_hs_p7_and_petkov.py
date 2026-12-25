from fractions import Fraction as F
from itertools import combinations as C, permutations, product
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
import sys


def check(ok):
    if not ok:
        raise ValueError("mismatch")


def div(a, b):
    return divmod(a, b)[0]


def sign(seq):
    d = sum(a > b for a, b in C(seq, 2))
    return 1 - 2 * (d % 2)


def orders(m):
    small = (1, 2, 3, 4, 5, 6, 10, 12, 60)
    return {d * a for d in range(1, m + 1) if not m % d for a in small}


def cascade():
    for m, removed, cap in ((1, set(), 43), (2, {60}, 95), (3, {60}, 151), (6, {180, 120}, 335)):
        check(sum(orders(m) - removed - {60 * m}) == cap)
    for m, want in (
        (2, [120, 39, 13, 7, 3, 0]),
        (6, [360, 142, 65, 37, 29, 19, 13, 8, 4, 1, 0]),
        (12, [720, 314, 160, 100, 62, 52, 43, 37, 31, 26, 21, 18, 15, 10, 6, 3, 0]),
    ):
        s = 60 * m
        seq = [s]
        while s > 0:
            nxt = div(sum(x for x in orders(m) if x <= s), 7)
            check(nxt < s)
            s = nxt
            seq.append(s)
        check(seq == want)
    packs = ((48,), (3, 45), (8, 40), (12, 36), (18, 30), (4, 20, 24), (1, 6, 16, 25))
    vert = (1800, 1200, 360, 120, 72)
    flat = [x for t in packs for x in t]
    check(all(sum(t) == 48 for t in packs) and len(packs) == 7 and len(flat) == len(set(flat)))
    check(sum(vert) + 48 == 3600 and set(vert + tuple(flat)) <= orders(60))
    check(len(set(flat) | {7 * x for x in vert}) == len(flat) + len(vert))


def cone():
    gen = ((0, 0, 1), (1, 1, 0), (1, 0, 1), (2, 1, 0), (0, 1, 1), (2, 0, 1), (1, 1, 1), (2, 1, 1))
    got = {(0, 0, 0)}
    for b, c in product(range(7), repeat=2):
        for a in range(26):
            if (a, b, c) in got:
                got.update((a + i, b + j, c + k) for i, j, k in gen)
            check(((a, b, c) in got) == (max(0, b - c) <= a <= 2 * (b + c)))
    lo = F(2) * F(15, 14) * F(5, 4)
    hi = F(1, 3) * F(15, 14) * F(6, 5)
    tail = F(12, 11) * F(20, 19)
    total = lo + hi - tail
    check(total - 1 == F(5611, 5852))
    check(F(7, 6) * total - 1 == F(2149, 1672) > 1)


def boundary():
    v = [{0, 1}, {0, 2}, {0, 3}, {1, 2}]
    det = sum(sign(t) for t in permutations(range(4)) if all(x in s for x, s in zip(t, v)))
    check(det == 2)
    a = (1, 2, 0, 3, 4)
    u = (0, 2, 3, 1, 4)

    def comp(x, y):
        return tuple(x[i] for i in y)

    check(comp(a, u) != comp(u, a))
    rot = (1, 2, 3, 4, 0)
    cur = tuple(range(5))
    diag = set()
    for i in range(5):
        diag.add((cur, i))
        cur = comp(rot, cur)
    check(cur == tuple(range(5)) and len({x for x, _ in diag}) == 5)
    check(len(diag) == 5 and (rot, 0) not in diag and (rot, 1) in diag)


TESTS = {f.__name__: f for f in (cascade, cone, boundary)}

OPS = [
    ("cascade", "if not m % d for a in small", "if m % d for a in small"),
    ("cascade", "if x <= s), 7", "if x < s), 7"),
    ("cascade", "if x <= s), 7", "if x <= s), 6"),
    ("cascade", "(4, 20, 24), (1, 6, 16, 25)", "(4, 20, 24), (1, 5, 16, 25)"),
    ("cone", "(0, 0, 1), (1, 1, 0)", "(0, 0, 2), (1, 1, 0)"),
    ("cone", "max(0, b - c) <= a", "max(0, b + c) <= a"),
    ("cone", "F(6, 5)", "F(5, 6)"),
    ("cone", "total = lo + hi - tail", "total = lo - hi - tail"),
    ("boundary", "{0, 2}, {0, 3}", "{0, 3}, {0, 2}"),
    ("boundary", "diag.add((cur, i))", "diag.add((cur, 0))"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2:
        key = sys.argv[1]
        try:
            TESTS[key]()
        except ValueError as e:
            if str(e) != "mismatch":
                raise
            print("REJECT:" + key)
            return 19
        print("PASS:" + key)
        return 0
    for f in TESTS.values():
        f()
    raw = Path(__file__).read_bytes()
    check(raw.isascii() and 13 not in raw and raw.endswith(bytes([10])))
    check(not any(c in raw for c in [bytes([47]), bytes([92]), bytes([42, 42])]))
    check(max(map(len, raw.splitlines())) <= 115)
    code = raw.decode("ascii")
    head, data = code.split(chr(10) + "OPS = [", 1)
    with TemporaryDirectory() as td:
        for num, (key, old, new) in enumerate(OPS, 1):
            check(head.count(old) == 1 and old != new)
            dest = Path(td).joinpath("variant" + str(num) + ".py")
            dest.write_bytes((head.replace(old, new) + chr(10) + "OPS = [" + data).encode("ascii"))
            for options in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + options + [str(dest), key]
                proc = run(args, stdout=PIPE, stderr=PIPE, timeout=60)
                target = ("REJECT:" + key + chr(10)).encode("ascii")
                if (proc.returncode, proc.stdout, proc.stderr) != (19, target, b""):
                    raise RuntimeError("variant " + str(num))
    print("NONSOLVABLE_HS_P7_PETKOV_OK", len(TESTS), "suites", len(OPS), "mutants x 2 modes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
