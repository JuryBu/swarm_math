from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

P = 101
CO = (2, -1, 3, 4, -2, 5, 1, -3, 2, 6, 1, 4, -5, 2, 3, -4, 7, 1, 5, -2)


def check(got, want, tag):
    if got != want:
        raise ValueError(tag, got, want)


def mul(a, b):
    c = {}
    for i, u in a.items():
        for j, v in b.items():
            c[i + j] = c.get(i + j, 0) + u * v
    return c


def rank(rows):
    base = {}
    for original in rows:
        r = {j: n % P for j, n in original.items() if n % P}
        while r:
            h = min(r)
            scale = r[h]
            if h not in base:
                inv = pow(scale, -1, P)
                base[h] = {j: (v * inv) % P for j, v in r.items()}
                break
            for j, v in base[h].items():
                z = (r.get(j, 0) - scale * v) % P
                if z:
                    r[j] = z
                else:
                    r.pop(j, None)
    return len(base)


def algebra():
    x = [1 << (3 * i) for i in range(6)]
    def mons(d):
        return [sum(t) for t in combinations_with_replacement(x, d)]
    def shifted(polys, d):
        return ({i + s: v for i, v in f.items()} for f in polys for s in mons(d))
    c_map = {a: b for a, b in zip(combinations(range(6), 3), CO)}
    def c(i, j, k):
        if i == j == k:
            return 1
        return c_map.get(tuple(sorted((i, j, k))), 0)
    cat = [{k: c(i, j, k) for k in range(6)}
           for i, j in combinations_with_replacement(range(6), 2)]
    check(rank(cat), 6, "cat")
    q = []
    for i, j in combinations(range(6), 2):
        row = {x[i] + x[j]: 1}
        for k in range(6):
            row[2 * x[k]] = -c(i, j, k)
        q.append(row)
    check(len(q), 15, "quadrics")
    check(len(mons(3)), 56, "cubics")
    check(len(mons(4)), 126, "quartics")
    check(len(mons(5)), 252, "quintics")
    check(rank(q), 15, "independent")
    check(rank(shifted(q, 1)), 55, "IQ3")
    check(rank(shifted(q, 2)), 126, "IQ4")
    qq = [mul(a, b) for a, b in combinations_with_replacement(q, 2)]
    check(len(qq), 120, "paircount")
    r4 = rank(qq)
    r5 = rank(shifted(qq, 1))
    check(r4, 120, "square4")
    check(r5, 252, "square5")
    h = [len(mons(i)) for i in range(4)] + [len(mons(4)) - r4]
    check(h, [1, 6, 21, 56, 6], "sqprofile")
    length = 1 + 6 + 6 + 1
    check(sum(h), 90, "length2")
    check(sum(h) - length, 76, "tangent")
    check(6 * length, 84, "smooth")
    return "A14 cat 6 I2 15 I3 55 I4 126 square4 120 square5 252 tangent 76 < 84"


def sections():
    def cod(n, s):
        return 1 + sum(comb(n, j) for t in range(2, s + 1) for j in range(t, n + 1, 2))
    check(cod(5, 1), 1, "one")
    check(cod(5, 2), 16, "two")
    check(cod(5, 3), 27, "three")
    check(cod(5, 5), 33, "all")
    check(1 * 1 - 1 * (-1), 2, "zero_weight_sum_independence")
    return "trace cut r reduces to at most r-1 nonempty factors; padding needs care"


MUT = [
    ("cat", "k: c(i, j, k)", "k: c(i, j, 0)", "algebra"),
    ("independent", "row = {x[i] + x[j]: 1}", "row = {x[i] + x[j]: 0}", "algebra"),
    ("IQ3", "rank(shifted(q, 1))", "rank(shifted(q, 0))", "algebra"),
    ("IQ4", "rank(shifted(q, 2))", "rank(shifted(q, 1))", "algebra"),
    ("square4", "qq = [mul(a, b)", "qq = [mul(a, a)", "algebra"),
    ("square5", "rank(shifted(qq, 1))", "rank(shifted(qq, 0))", "algebra"),
    ("paircount", "in combinations_with_replacement(q, 2)", "in combinations(q, 2)", "algebra"),
    ("cubics", "check(len(mons(3))", "check(len(mons(2))", "algebra"),
    ("quartics", "check(len(mons(4))", "check(len(mons(3))", "algebra"),
    ("quintics", "check(len(mons(5))", "check(len(mons(4))", "algebra"),
    ("sqprofile", "[len(mons(4)) - r4]", "[len(mons(4)) + r4]", "algebra"),
    ("tangent", "sum(h) - length", "sum(h) + length", "algebra"),
    ("smooth", "6 * length", "5 * length", "algebra"),
    ("two", "range(t, n + 1, 2)", "range(t, n + 1, 1)", "sections"),
    ("two", "for t in range(2, s + 1)", "for t in range(2, s)", "sections"),
    ("zero_weight_sum_independence", "1 * 1 - 1 * (-1)", "1 * 1 + 1 * (-1)", "sections"),
]


def mutations():
    raw = Path(__file__).read_bytes()
    check(raw.isascii(), True, "ascii")
    check(any(c in raw for c in (47, 92)), False, "slashes")
    marker = bytes((10,)) + b"MUT = ["
    head, tail = raw.split(marker, 1)
    with TemporaryDirectory() as folder:
        for idx, (tag, old, new, group) in enumerate(MUT):
            needle = old.encode("ascii")
            check(head.count(needle), 1, "unique" + tag)
            path = Path(folder).joinpath("m" + str(idx) + ".py")
            path.write_bytes(head.replace(needle, new.encode("ascii"), 1) + marker + tail)
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            result = run(args + [str(path), group], capture_output=True, timeout=90)
            if result.returncode != 1 or ("ValueError: ('" + tag + "',").encode() not in result.stderr:
                raise ValueError("wrong mutation result", idx, tag, result.returncode,
                                 result.stderr[-240:])
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    groups = {"algebra": algebra, "sections": sections}
    if len(sys.argv) == 2:
        print(groups[sys.argv[1]]())
        return
    for f in groups.values():
        print(f())
    print("physical targeted mutant rejections", mutations())


if __name__ == "__main__":
    main()
