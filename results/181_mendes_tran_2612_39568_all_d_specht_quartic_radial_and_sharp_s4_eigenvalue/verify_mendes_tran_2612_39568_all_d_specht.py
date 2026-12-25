"""Exact integer verification for Mendes-Tran arXiv:2612.39568v1 all-degree closure."""
from collections import Counter
from functools import lru_cache
from math import comb, factorial, gcd, prod
from pathlib import Path
import subprocess
import sys
import tempfile


class Failed(Exception):
    pass


def need(test):
    if not test:
        raise Failed("certificate failure")


def exact(a, b):
    q, r = divmod(a, b)
    need(r == 0)
    return q


@lru_cache(None)
def parts(n, bound):
    if n == 0:
        return ((),)
    return tuple((i,) + t for i in range(min(n, bound), 0, -1) for t in parts(n - i, i))


def transpose(s):
    return tuple(sum(x > j for x in s) for j in range(s[0]))


def data(s):
    d, z = sum(s), transpose(s)
    hooks = [s[i] + z[j] - i - j - 1 for i in range(len(s)) for j in range(s[i])]
    f = exact(factorial(d), prod(hooks))
    r, c = (sum(comb(x, 2) for x in shape) for shape in (s, z))
    n = comb(d, 2)
    tr = exact(f * (r - c), n)
    gap = max(r, c) * f * (f + 2) - n * (2 * f + tr * tr)
    return f, tr, gap


@lru_cache(None)
def remove(beta, cycles):
    if not cycles:
        return int(beta == tuple(range(len(beta) - 1, -1, -1)))
    total = 0
    for i, x in enumerate(beta):
        y = x - cycles[0]
        if y < 0 or y in beta:
            continue
        others = beta[:i] + beta[i + 1:]
        j = sum(v > y for v in others)
        nxt = others[:j] + (y,) + others[j:]
        total += (-1 if (j - i) % 2 else 1) * remove(nxt, cycles[1:])
    return total


@lru_cache(None)
def char(s, cycles):
    return remove(tuple(x + len(s) - i - 1 for i, x in enumerate(s)), cycles)


@lru_cache(None)
def power(cycles, e):
    out = []
    for v in cycles:
        g = gcd(v, e)
        out.extend([exact(v, g)] * g)
    return tuple(sorted(out, reverse=True))


def size(cycles):
    z = prod(pow(i, m) * factorial(m) for i, m in Counter(cycles).items())
    return exact(factorial(sum(cycles)), z)


def multiply(x, y):
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * c + b * d


def split_trace(s, cycles, e, side):
    cp = power(cycles, e)
    if 5 in cp:
        need(5 in cycles)
        square = e % 5 in (1, 4)
        return (0, 1) if square == side else (1, -1)
    return exact(char(s, cp), 2), 0


def sym(s, alt, split, top):
    d = sum(s)
    group = exact(factorial(d), 2 if alt else 1)
    avg = [[0, 0] for _ in range(top + 1)]
    for mu in parts(d, d):
        if alt and (d - len(mu)) % 2:
            continue
        weight = size(mu)
        for side in ((False, True) if split and 5 in mu else (False,)):
            w = exact(weight, 2) if split and 5 in mu else weight
            p = [None] + [
                split_trace(s, mu, e, side) if split else (char(s, power(mu, e)), 0)
                for e in range(1, top + 1)
            ]
            h = [(1, 0)]
            for j in range(1, top + 1):
                vals = [multiply(p[i], h[j - i]) for i in range(1, j + 1)]
                h.append(tuple(exact(sum(v[c] for v in vals), j) for c in (0, 1)))
            for i, (a, b) in enumerate(h):
                avg[i][0] += w * a
                avg[i][1] += w * b
    need(all(b == 0 for a, b in avg))
    return tuple(exact(a, group) for a, b in avg)


def harmonic(h):
    return tuple(v - (h[i - 2] if i >= 2 else 0) for i, v in enumerate(h))


def verify_small():
    need(len(parts(9, 9)) == 30 and len(parts(4, 3)) == 4)
    need(transpose((3, 2)) == (2, 2, 1))
    need(data((4, 2)) == (9, 3, 288))
    need(data((2, 1)) == (2, 0, -4))
    need(char((3, 1), (4,)) == -1 and char((2, 2), (2, 2)) == 2)
    need(power((4, 2), 2) == (2, 2, 1, 1))
    need(size((2, 2, 1)) == 15)
    need(multiply((2, 3), (5, 7)) == (31, 50))
    need(split_trace((3, 1, 1), (5,), 2, True) == (1, -1))
    need(split_trace((3, 1, 1), (5,), 5, False) == (3, 0))
    need(sym((2, 1), False, False, 4) == (1, 0, 1, 1, 1))
    need(harmonic((1, 0, 1, 1, 2)) == (1, 0, 0, 1, 1))
    # Verify sharpness distinction between S4[3,1] (cubic) and S4[2,1,1] (quartic).
    need(harmonic(sym((3, 1), False, False, 4)) == (1, 0, 0, 1, 1))
    need(harmonic(sym((2, 1, 1), False, False, 4)) == (1, 0, 0, 0, 1))


def verify_all_tables():
    bad = []
    non1d = 0
    counts = (2, 3, 5, 7, 11, 15, 22, 30)
    altmax = {3: 3, 4: 3, 5: 6, 6: 4, 7: 4, 8: 4}
    for d in range(2, 10):
        shapes = parts(d, d)
        need(len(shapes) == counts[d - 2])
        sizes = [size(mu) for mu in shapes]
        rows = [[char(s, mu) for mu in shapes] for s in shapes]
        for i, row in enumerate(rows):
            for j in range(i + 1):
                need(sum(x * y * z for x, y, z in zip(row, rows[j], sizes)) == factorial(d) * int(i == j))
        amax = 0
        for s in shapes:
            f, tr, gap = data(s)
            need(char(s, (1,) * d) == f and char(s, (2,) + (1,) * (d - 2)) == tr)
            if f == 1:
                continue
            non1d += 1
            hs = harmonic(sym(s, False, False, 4))
            need(hs[:3] == (1, 0, 0))
            if gap <= 0:
                bad.append(s)
                need(hs[4] == 0)
            else:
                need(hs[4] > 0)
            if d <= 8 and s >= transpose(s):
                sp = s == transpose(s) and d in (5, 6)
                ha = harmonic(sym(s, True, sp, 6))
                need(ha[:3] == (1, 0, 0))
                degree = next(i for i in range(1, 7) if ha[i])
                amax = max(amax, degree)
                if sp:
                    need((f, ha[3:]) == ((6, (0, 0, 0, 1)) if d == 5 else (16, (1, 1, 2, 7))))
        if d in altmax:
            need(amax == altmax[d])
    need(non1d == 79 and bad == [(2, 1), (2, 2)])


def mutations():
    return [
        ("min(n, " + "bound)", "min(n, bound - 1)"),
        ("sum(x " + "> j", "sum(x >= j"),
        ("- i - " + "j - 1", "- i - j"),
        ("r - " + "c), n", "r + c), n"),
        ("max(r, " + "c) * f", "min(r, c) * f"),
        ("f + " + "2) - n", "f + 3) - n"),
        ("2 * f " + "+ tr * tr", "2 * f - tr * tr"),
        ("y = x - " + "cycles[0]", "y = x - (cycles[0] + 1)"),
        ("(-1 if " + "(j - i)", "(1 if (j - i)"),
        ("g = gcd(v" + ", e)", "g = 1"),
        ("* facto" + "rial(m) for i", "* 1 for i"),
        ("a * c + " + "b * d,", "a * c,"),
        ("b * c + b " + "* d", "b * c - b * d"),
        ("e % 5 " + "in (1, 4)", "e % 5 in (1, 2)"),
        ("char(s, " + "cp), 2)", "char(s, cp), 1)"),
        ("2 if alt " + "else 1)", "1 if alt else 2)"),
        ("p[i], h[j " + "- i]", "p[i], h[0]"),
        ("i >= " + "2 else 0", "i > 2 else 0"),
    ]


def campaign():
    src = Path(__file__).read_bytes().decode("ascii")
    edits = mutations()
    need(len(set(a for a, _b in edits)) == len(edits))
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(edits):
            need(src.count(before) == 1)
            f = Path(tmp).joinpath("case" + str(i) + ".py")
            f.write_bytes(src.replace(before, after, 1).encode("ascii"))
            got = subprocess.run([sys.executable] + flags + [str(f), "child"], capture_output=True)
            need(got.returncode == 17 and b"MATH_CHECK_FAILED" in got.stdout and not got.stderr)
    return len(edits)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        verify_small()
        if "child" in sys.argv[1:]:
            return 0
        verify_all_tables()
        killed = campaign()
    except Failed:
        print("MATH_CHECK_FAILED")
        return 17
    print("MENDES_TRAN_2612_39568_VERIFIED | non1d=79 | radial=2 | sharp_S4_211 | mutants=" + str(killed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
