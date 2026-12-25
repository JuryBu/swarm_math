import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


def need(ok, code):
    if not ok:
        print("FAIL:" + code)
        raise SystemExit(3)


def static(blob):
    need(blob.isascii() and blob.endswith(bytes([10])), "ASCII")
    need(13 not in blob and 0 not in blob, "LF")
    need(all(len(x) <= 115 for x in blob.splitlines()), "width")
    need(all(t not in blob for t in (bytes([47]), bytes([92]), bytes([42, 42]))), "bytes")
    tree = ast.parse(blob)
    forbidden = (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)
    need(not any(isinstance(n, forbidden) for n in ast.walk(tree)), "syntax")
    nums = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant)]
    need(not any(type(x) in (float, complex) for x in nums), "real")


def sl2_tensor(a, b):
    res = {}
    for s, mult in a.items():
        lo = abs(s - b)  # m01
        for t in range(lo, s + b + 1, 2):
            res[t] = res.get(t, 0) + mult  # m02
    return res


def mult_power(s, h, target):
    if target < 0:
        return 0
    cur = {0: 1}
    for _ in range(h):
        cur = sl2_tensor(cur, s)
    return cur.get(target, 0)


def witten_pair(r, m, d):
    if m * d != 3 * r:
        return F(0), F(0)
    fac = F(math.factorial(m - 1), pow(r, m - 3))  # m03
    a0, a1 = F(0), F(0)
    for h in range(1, m - 1):
        j = 2 * r - 2 - h * d  # m04
        if 0 <= j <= r - 2:
            t_h = mult_power(d - 2, h, j) * mult_power(d - 2, m - h, h * d - r)  # m05
            a0 += F(t_h, m - h)  # m06
            a1 += F(t_h, h)  # m07
    return fac * a0, fac * a1


def ppz_primary(r, spins):
    n = len(spins)
    if n < 3:
        return F(0)
    if sum(spins) + 2 - r != r * (n - 3):
        return F(0)
    cur = {0: 1}
    for a in spins:
        cur = sl2_tensor(cur, r - 2 - a)  # m08
    return F(math.factorial(n - 3) * cur.get(0, 0), pow(r, n - 3))


def trr_corr(r, insertions):
    @lru_cache(maxsize=None)
    def solve(items):
        if len(items) < 3:
            return F(0)
        if all(d == 0 for d, _ in items):
            return ppz_primary(r, [a for _, a in items])
        idx = next(i for i, (d, _) in enumerate(items) if d > 0)
        d1, a1 = items[idx]
        rest = items[:idx] + items[idx + 1:]
        b2, b3 = rest[0], rest[1]
        tail = rest[2:]
        total = F(0)
        nt = len(tail)
        for mask in range(1 << nt):
            s1 = tuple(tail[i] for i in range(nt) if (mask >> i) & 1)
            s2 = tuple(tail[i] for i in range(nt) if not ((mask >> i) & 1))
            for alpha in range(r - 1):
                left = solve(tuple(sorted(((d1 - 1, a1), (0, alpha)) + s1)))
                if left:
                    right = solve(tuple(sorted(((0, r - 2 - alpha), b2, b3) + s2)))  # m09
                    total += left * right
        return total
    return solve(tuple(sorted(insertions)))


def tests():
    for k in range(3, 10):
        r = 2 * k
        a0, a1 = witten_pair(r, 6, k)
        closed1 = F(5 * (k - 1) * (k - 2), pow(k, 3))  # m10
        need(a0 == closed1 and a1 == closed1 and a0 > 0, "fam1")
        b0, b1 = witten_pair(r, r, 3)
        closed2 = F(math.factorial(2 * k - 1) * (k - 1), k * pow(2 * k, 2 * k - 3))  # m11
        need(b0 == closed2 and b1 == closed2 and b0 > 0, "fam2")
        ro = 2 * k + 1
        o0, o1 = witten_pair(ro, ro, 3)
        need(o0 > 0 and o1 * k == o0 * (k + 1), "odd")
    c0, c1 = witten_pair(15, 9, 5)
    need(c0 > 0 and c1 * 229 == c0 * 248, "counter_odd")
    # Direct TRR cross-check on r=6 (k=3) including dilaton insertion tau_{1,0}
    base0 = trr_corr(6, ((0, 4), (2, 0)) + ((0, 3),) * 6)
    base1 = trr_corr(6, ((1, 4), (1, 0)) + ((0, 3),) * 6)
    need(base0 == F(10, 27) and base1 == F(10, 27), "trr")
    dil0 = trr_corr(6, ((0, 4), (2, 0), (1, 0)) + ((0, 3),) * 6)
    dil1 = trr_corr(6, ((1, 4), (1, 0), (1, 0)) + ((0, 3),) * 6)
    need(dil0 == 6 * base0 and dil1 == 6 * base1, "dilaton")


EDITS = [
    ("abs(s - b)", "abs(s + b)", "fam1"),
    ("+ mult", "+ 2 * mult", "fam1"),
    ("m - 1", "m - 2", "fam1"),
    ("2 * r - 2 - h * d", "2 * r - 1 - h * d", "fam1"),
    ("h * d - r", "h * d - r + 1", "fam1"),
    ("m - h", "m - h + 1", "fam1"),
    ("F(t_h, h)", "F(t_h, h + 1)", "fam1"),
    ("r - 2 - a", "r - 1 - a", "trr"),
    ("r - 2 - alpha", "r - 1 - alpha", "trr"),
    ("(k - 1) * (k - 2)", "(k - 1) * (k - 1)", "fam1"),
    ("2 * k - 3", "2 * k - 2", "fam2"),
]


def mutate(source):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("neg.py")
        for k, (old, new, code) in enumerate(EDITS, 1):
            suffix = "  # " + "m" + str(k).zfill(2)
            lines = [x for x in source.splitlines() if x.endswith(suffix)]
            need(len(lines) == 1 and lines[0].count(old) == 1, "anchor" + str(k))
            line = lines[0]
            mutant = source.replace(line, line.replace(old, new))
            path.write_bytes(mutant.encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path), "leaf"]
                got = subprocess.run(cmd, capture_output=True)
                wanted = ("FAIL:" + code).encode("ascii") + bytes([10])
                need(got.returncode == 3 and got.stdout == wanted and not got.stderr, "escape" + str(k))


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    src = Path(__file__).read_bytes()
    static(src)
    tests()
    if len(sys.argv) == 1:
        mutate(src.decode("ascii"))
        print("WITTEN_RSPIN_TIGHT_EQUALITIES_DILATON_VERIFIED mutations=11")


if __name__ == "__main__":
    main()
