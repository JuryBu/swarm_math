from itertools import product
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

GRAPHS = ((14, 20, 56, 50, 33, 3), (14, 28, 24, 16, 1), (4, 4, 24, 16, 3))
TYPES = ((1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2), (2, 2), (3, 3))


def check(got, want, tag):
    if got != want:
        raise ValueError(tag, got, want)


def pc(x):
    return bin(x).count("1")


def setup(rows):
    n = len(rows)
    d = [[0 if i == j else 1 if rows[i] & (1 << j) else 99 for j in range(n)]
         for i in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                d[i][j] = min(d[i][j], d[i][k] + d[k][j])
    t = [[-1 if i == j else TYPES.index((d[i][j], d[j][i])) for j in range(n)]
         for i in range(n)]
    bad = [i for i, row in enumerate(rows)
           if pc(row) + d[i].count(2) < 2 * sum((r >> i) & 1 for r in rows)]
    return t, bad, max(map(max, d))


def envelope(a, b, i):
    n = len(a)
    u = 0
    for j in range(n):
        if a[i] & (1 << j):
            u |= b[j]
        if b[i] & (1 << j):
            u |= a[j]
    return u


def subset(t, bad, m):
    n = len(t)
    a = [1 << i for i in range(n)]
    b = a.copy()
    for i, j in product(range(n), repeat=2):
        if i == j:
            continue
        if m[t[i][j]] == 1:
            a[i] |= 1 << j
        if m[t[j][i]] == 2:
            b[i] |= 1 << j
    for i in bad:
        u = envelope(a, b, i)
        if pc(u) + 1 >= pc(a[i]) + pc(b[i]):
            return False
    return True


def graphs():
    modes = list(product(range(3), repeat=8))
    check(len(modes), 6561, "modecount")
    counts = []
    first = None
    for rows in GRAPHS:
        t, bad, diam = setup(rows)
        counts.append((bad, diam))
        modes = [m for m in modes if subset(t, bad, m)]
        counts[-1] += (len(modes),)
        if first is None:
            first = {m[:2] for m in modes}
    check(counts[0], ([1, 4, 5], 2, 729), "T6")
    check(counts[1], ([2, 3, 4], 3, 81), "T5")
    check(counts[2], ([4], 3, 0), "E5")
    check([pc(r) for r in GRAPHS[2]], [1, 1, 2, 1, 2], "eulerout")
    check([sum((r >> i) & 1 for r in GRAPHS[2]) for i in range(5)],
          [1, 1, 2, 1, 2], "eulerin")
    check(first, {(2, 1)}, "labels")
    check(envelope((3, 2, 4), (1, 6, 4), 0), 7, "AB")
    check(envelope((1, 6, 4), (3, 2, 4), 0), 7, "BA")
    return "distance rule survivor counts 6561 729 81 0 diameters 2 3 3"


def star():
    check(min(int(c) - int(a) - int(b)
              for a, b, c in product(range(2), repeat=3) if c >= max(a, b)),
          -1, "unitwall")
    check(1 - 1 - 1, -1, "attained")
    w = [2, 3, 5]
    check(-2 * sum(w), -20, "target")
    check(-sum(w), -10, "bound")
    return "off diagonal coefficient minimum -1; target incoming coefficient -2"


MUT = [
    ("modecount", "product(range(3), repeat=8)", "product(range(3), repeat=7)", "graphs"),
    ("T6", "if m[t[j][i]] == 2:", "if m[t[i][j]] == 2:", "graphs"),
    ("T6", "if pc(u) + 1 >=", "if pc(u) + 1 >", "graphs"),
    ("E5", "if pc(row) + d[i].count(2) <", "if pc(row) + d[i].count(2) <=", "graphs"),
    ("T5", "if a[i] & (1 << j):", "if a[j] & (1 << i):", "graphs"),
    ("T6", "b = a.copy()", "b = [0] * n", "graphs"),
    ("labels", "if m[t[i][j]] == 1:", "if m[t[i][j]] == 0:", "graphs"),
    ("AB", "u |= b[j]", "u |= a[j]", "graphs"),
    ("unitwall", "if c >= max(a, b)", "if c >= min(a, b) - 1", "star"),
    ("attained", "check(1 - 1 - 1", "check(1 - 1 + 1", "star"),
    ("target", "-2 * sum(w)", "-1 * sum(w)", "star"),
    ("bound", "check(-sum(w)", "check(sum(w)", "star"),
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
    groups = {"graphs": graphs, "star": star}
    if len(sys.argv) == 2:
        print(groups[sys.argv[1]]())
        return
    for f in groups.values():
        print(f())
    print("physical targeted mutant rejections", mutations())


if __name__ == "__main__":
    main()
