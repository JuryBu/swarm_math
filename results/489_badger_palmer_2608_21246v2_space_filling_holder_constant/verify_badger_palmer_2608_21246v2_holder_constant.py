"""Finite integer controls for a dimension-independent space-filling construction."""
import ast
import itertools
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def need(value, label):
    if not value:
        raise Rejected(label)


def radix(m):
    return 1 << m  # M01


def mirror(a, mod):
    return mod - 1 - a  # M02


def digit(a, bit, mod):
    return mirror(a, mod) if bit else a  # M03


def alphabet(m):
    mod = radix(m)
    return [(u, v) for u in range(mod) for v in range(mod) if u == v or u + v == mod - 1]  # M04


def chain(d):
    r = [d[0][0]]  # M05
    for i in range(1, len(d)):
        r.append(d[i][0] + 2 * d[i - 1][1])  # M06
    r.append(d[-1][1])  # M07
    return tuple(r)


def forward(y, mask, m):
    mod = radix(m)
    d = []
    b = 0  # M08
    for i in range(m):
        a = (y[i] - 2 * b) % mod  # M09
        b = digit(a, (mask >> i) & 1, mod)  # M10
        d.append((a, b))
    return tuple(d)


def invert(y, m):
    p = radix(m)
    b = y[-1] % p  # M11
    mask = 0
    for i in range(m - 1, -1, -1):
        s = (y[i] ^ b) & 1  # M12
        mask |= s << i  # M13
        a = digit(b, s, p)  # M14
        b = ((y[i] - a) % p) // 2  # M15
        p //= 2  # M16
    return forward(y, mask, m)


def minimum_power(n):
    return (abs(n) & -abs(n)).bit_length() - 1  # M17


def lift(z, m, k):
    mod = radix(m)
    state = tuple(z)
    packed = [0] * (2 * m)
    place = 1  # M18
    for unused in range(k):
        d = invert(state, m)
        row = chain(d)
        diff = [x - y for x, y in zip(state, row)]  # M19
        need(all(t % mod == 0 for t in diff), "nonintegral carry")
        state = tuple(t // mod for t in diff)  # M20
        flat = tuple(v for pair in d for v in pair)
        for i, v in enumerate(flat):
            packed[i] += place * v  # M21
        place *= mod  # M22
    return tuple(zip(packed[::2], packed[1::2])), state


def fold(n, den):
    r = n % den  # M23
    return 2 * min(r, den - r)  # M24


def bound(a, b, dt, total, den, m, h):
    dist = max(abs(x - y) for x, y in zip(a, b))  # M25
    return dist ** (m + 1) * total ** m <= (h * den) ** (m + 1) * dt ** m  # M26


def vertices(mod):
    v = [(0, 0)]
    for j in range(mod):
        if 2 * j < mod:
            v.extend(((j + 1, j), (j + 1, j + 1)))  # M27
        else:
            v.extend(((j, mod - 1 - j), (j + 1, mod - 1 - j)))  # M28
    return v


def staircase(m, k):
    mod = radix(m)
    points = [(0, 0), (1, 0)]
    for unused in range(k):
        out = []
        for (x, y), (u, v) in zip(points, points[1:]):
            dx, dy = u - x, v - y
            for aa, bb in vertices(mod)[:-1]:
                xx = mod * x + dx * aa - dy * bb  # M29
                yy = mod * y + dy * aa + dx * bb  # M30
                out.append((xx, yy))
        out.append((points[-1][0] * mod, points[-1][1] * mod))  # M31
        points = out
    total = mod ** k
    v = []
    for unused in range(4):
        v.extend(points[:-1])  # M32
        points = [(total - b, a) for a, b in points]  # M33
    return v + [v[0]]


def hilbert(k):
    pts = [(0, 0), (1, 0)]
    den = 1
    for unused in range(k):
        segs = [[], [], [], []]
        for x, y in pts:
            segs[0].append((y, x))  # M34
            segs[1].append((x, den + y))  # M35
            segs[2].append((den + x, den + y))  # M36
            segs[3].append((2 * den - y, den - x))  # M37
        need(all(a[-1] == b[0] for a, b in zip(segs, segs[1:])), "Hilbert seam")
        pts = sum((s[:-1] for s in segs), []) + [segs[-1][-1]]
        den *= 2  # M38
    return pts


def face_cell(a, b):
    x, y = a
    u, v = b
    dx, dy = u - x, v - y
    cx = (3 * (x + u) - dy) // 6  # M39
    cy = (3 * (y + v) + dx) // 6  # M40
    return cx, cy


def in_x(x, y, mod, k):
    for unused in range(k):
        u, v = x % mod, y % mod  # M41
        if u != v and u + v != mod - 1:  # M42
            return False
        x //= mod  # M43
        y //= mod  # M44
    return x == 0 and y == 0


def matrix(m):
    rows = []
    for i in range(m + 1):
        row = [0] * (2 * m)
        if i < m:
            row[2 * i] = 1  # M45
        if i:
            row[2 * i - 1] = 1 if i == m else 2  # M46
        rows.append(row)
    return rows


def apply(rows, w):
    return tuple(sum(x * y for x, y in zip(row, w)) for row in rows)  # M47


def sample_fold(g, pts, den):
    d = tuple(g[i] for i in pts)
    return tuple(fold(a, den) for a in chain(d))  # M48


def common_checks():
    need(radix(3) == 8 and mirror(1, 8) == 6 and digit(3, 0, 8) == 3, "digit")
    need(len(alphabet(2)) == 8 and (3, 0) in alphabet(2), "X")
    need(chain(((1, 5), (3, 7), (9, 11))) == (1, 13, 23, 11), "chain")
    for m in (2, 3, 4):
        mod = 1 << m
        x = tuple((i * 5 + 1) % mod for i in range(m))
        seen = set()
        for mask in range(mod):
            d = forward(x, mask, m)
            need(all((a ^ b) == ((mod - 1) * ((mask >> i) & 1)) for i, (a, b) in enumerate(d)), "reflection")
            y = tuple(v % mod for v in chain(d))
            need(y[:-1] == x and invert(y, m) == d, "inverse")
            need(y[-1] not in seen, "different endpoints")
            seen.add(y[-1])
    need(minimum_power(12) == 2, "valuation")
    need([fold(i, 6) for i in range(-2, 8)] == [4, 2, 0, 2, 4, 6, 4, 2, 0, 2], "tent")
    need(bound((0, 0), (2, 0), 1, 4, 1, 1, 4), "critical not Lipschitz")
    need(not bound((0, 0), (3, 0), 1, 4, 1, 1, 4), "too far")
    for m in (2, 3):
        mod = 1 << m
        k = 3
        den = mod ** k
        z = tuple(((-1) ** i) * (i * 175 + 57) for i in range(m + 1))
        d, carry = lift(z, m, k)
        need(all(0 <= a < den and 0 <= b < den and in_x(a, b, mod, k) for a, b in d), "address")
        need(tuple(u + den * v for u, v in zip(chain(d), carry)) == z, "signed carry telescope")
        rows = matrix(m)
        w = tuple(range(1, 2 * m + 1))
        need(chain(tuple(zip(w[::2], w[1::2]))) == apply(rows, w), "matrix")
        need([sum(r) for r in rows] == [1] + [3] * (m - 1) + [1], "row sum")
        g = staircase(m, 2)
        den = mod * mod
        need(g[0] == (0, 0) and g[-1] == (0, 0), "closure")
        need(g[1] == (1, 0), "orientation")
        need(all(abs(a - c) + abs(b - d) == 1 for (a, b), (c, d) in zip(g, g[1:])), "unit edges")
        cells = {}
        for a, b in zip(g, g[1:]):
            cell = face_cell(a, b)
            cells[cell] = cells.get(cell, 0) + 1
        expected = {(a, b) for a in range(den) for b in range(den) if in_x(a, b, mod, 2)}
        direct = {(mod * a + c, mod * b + d) for a, b in alphabet(m) for c, d in alphabet(m)}
        need(expected == direct == set(cells) and set(cells.values()) == {4}, "triangle coverage")
        need(sample_fold(g, (0,) * m, den) == (0,) * (m + 1), "anchor")
    need(hilbert(2)[5:8] == [(0, 3), (1, 3), (2, 3)], "Hilbert interior samples")
    pts = hilbert(3)
    need(len(pts) == 65 and pts[-1] == (8, 0), "Hilbert endpoints")
    need(all(0 <= x <= 8 and 0 <= y <= 8 for x, y in pts), "Hilbert range")


def hilbert_cells(k):
    pts = hilbert(k)
    side = 1 << k
    stack = [(0, side, (0, 0), (1, 0), (0, 1))]
    cells = set()
    while stack:
        t, size, p, u, v = stack.pop()
        def xy(a, b):
            return p[0] + a * u[0] + b * v[0], p[1] + a * u[1] + b * v[1]
        if size == 1:
            corners = [xy(a, b) for a in (0, 1) for b in (0, 1)]
            cells.add(tuple(map(min, zip(*corners))))
            need(pts[t] == p and pts[t + 1] == xy(1, 0), "Hilbert address")
            continue
        h = size // 2
        nu = tuple(-x for x in u)
        nv = tuple(-x for x in v)
        children = [(p, v, u), (xy(0, h), u, v), (xy(h, h), u, v), (xy(size, h), nv, nu)]
        for i, (cp, cu, cv) in enumerate(children):
            stack.append((t + i * h * h, h, cp, cu, cv))
    need(cells == set(itertools.product(range(side), repeat=2)), "all Hilbert squares")


def suite():
    common_checks()
    for k in range(1, 6):
        hilbert_cells(k)
    rng = random.Random(7091)
    words = 0
    for m in (1, 2, 3):
        mod = 1 << m
        seen = set()
        for d in itertools.product(alphabet(m), repeat=m):
            y = tuple(t % mod for t in chain(d))
            need(y not in seen and invert(y, m) == d, "complete residue")
            seen.add(y)
        need(len(seen) == mod ** (m + 1), "full grid")
        words += len(seen)
    meshes = 0
    for m, k in ((1, 4), (2, 2)):
        mod = 1 << m
        den = mod ** k
        for z in itertools.product(range(den), repeat=m + 1):
            d, c = lift(z, m, k)
            need(all(in_x(i, j, mod, k) for i, j in d), "X address")
            need(tuple(t + den * u for t, u in zip(chain(d), c)) == z, "torus grid")
            meshes += 1
    checks = 0
    for m in range(1, 65):
        mod = 1 << m
        for unused in range(12):
            z = [rng.randrange(-mod ** 4, mod ** 4) for i in range(m + 1)]
            d, c = lift(z, m, 4)
            need(tuple(t + mod ** 4 * u for t, u in zip(chain(d), c)) == tuple(z), "wide lift")
            s = rng.randrange(mod)
            t = s ^ rng.randrange(1, mod)
            u, v = forward(z, s, m), forward(z, t, m)
            need(minimum_power(u[-1][1] - v[-1][1]) == m - (s ^ t).bit_length(), "last differing bit")
            checks += 1
        rows = matrix(m)
        for i, a in enumerate(rows):
            for j, b in enumerate(rows):
                dot = sum(x * y for x, y in zip(a, b))
                need(dot == (1 if i in (0, m) else 5) if i == j else dot == 0, "row Gram")
        need(m * 2 ** (m + 1) <= 3 ** (m + 1), "Euclidean factor")
    pairs = 0
    for m, k in ((1, 3), (2, 2), (3, 1)):
        g = hilbert(k) if m == 1 else staircase(m, k)
        den = (1 << m) ** k
        total = len(g) - 1
        for i, a in enumerate(g):
            for j, b in enumerate(g[i:], i):
                need(bound(a, b, j - i, total, den, m, 4), "curve Holder sample")
                pairs += 1
        if m > 1:
            for unused in range(1000):
                i = [rng.randrange(total + 1) for unused2 in range(m)]
                j = [rng.randrange(total + 1) for unused2 in range(m)]
                u, v = sample_fold(g, i, den), sample_fold(g, j, den)
                dt = max(abs(x - y) for x, y in zip(i, j))
                need(bound(u, v, dt, total, den, m, 24), "surface Holder sample")
                e2 = sum((a - b) ** 2 for a, b in zip(u, v))
                t2 = sum((a - b) ** 2 for a, b in zip(i, j))
                need(e2 ** (m + 1) * total ** (2 * m) <= (960 * den ** 2) ** (m + 1) * t2 ** m, "Euclidean")
    for den in (6, 8, 16):
        for r in range(-den, 2 * den + 1):
            for s in range(-den, 2 * den + 1):
                need(abs(fold(r, den) - fold(s, den)) <= 2 * abs(r - s), "periodic Lipschitz")
        need({fold(x, 2 * den) for x in range(2 * den)} == set(range(0, 2 * den + 1, 2)), "fold onto")
    print("Exact finite controls: words=%d meshes=%d signed-and-parity=%d" % (words, meshes, checks))
    print("Curve pairs=%d; product map pairs=2000; both estimates tested by integer powers." % pairs)
    print("Hilbert quadrants depth 1..5; row Gram dimension 1..64; Euclidean product samples=2000.")
    print("Infinite surjectivity and all-dimension bounds are proved on paper, not by enumeration.")


def source_check(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "transport")
    need(max(map(len, raw.splitlines())) <= 115 and not raw.startswith(b"#!"), "layout")
    for node in ast.walk(ast.parse(raw)):
        need(not isinstance(node, (ast.Assert, ast.Div)), "arithmetic syntax")
        need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "constant")
        need(not (isinstance(node, ast.Attribute) and node.attr == "write_text"), "writer")


PATCH = {
    1: "return (1 << m) + 1",
    2: "return mod - a",
    3: "return a if bit else mirror(a, mod)",
    4: "return [(u, u) for u in range(mod)]",
    5: "r = [d[0][1]]",
    6: "r.append(d[i][0] + d[i - 1][1])",
    7: "r.append(d[-1][0])",
    8: "b = 1",
    9: "a = (y[i] + 2 * b) % mod",
    10: "b = digit(a, (mask >> (i + 1)) & 1, mod)",
    11: "b = y[0] % p",
    12: "s = (y[i] ^ b ^ 1) & 1",
    13: "mask |= s << (i + 1)",
    14: "a = digit(b, 1 - s, p)",
    15: "b = ((a - y[i]) % p) // 2",
    16: "p = max(2, p // 4)",
    17: "return abs(n).bit_length() - 1",
    18: "place = mod",
    19: "diff = [x + y for x, y in zip(state, row)]",
    20: "state = tuple(t % mod for t in diff)",
    21: "packed[i] += v",
    22: "place *= 2",
    23: "r = abs(n) % (den + 1)",
    24: "return min(r, den - r)",
    25: "dist = min(abs(x - y) for x, y in zip(a, b))",
    26: "return dist * total <= h * den * dt",
    27: "v.extend(((j, j + 1), (j + 1, j + 1)))",
    28: "v.extend(((j, mod - j), (j + 1, mod - 1 - j)))",
    29: "xx = mod * x + dx * aa + dy * bb",
    30: "yy = mod * y - dy * aa + dx * bb",
    31: "out.append((points[-1][0], points[-1][1]))",
    32: "v.extend(points[1:])",
    33: "points = [(b, total - a) for a, b in points]",
    34: "segs[0].append((x, y))",
    35: "segs[1].append((x, den - y))",
    36: "segs[2].append((den - x, den + y))",
    37: "segs[3].append((2 * den - x, den - y))",
    38: "den *= 3",
    39: "cx = (3 * (x + u) + dy) // 6",
    40: "cy = (3 * (y + v) - dx) // 6",
    41: "u, v = x % mod, y // mod",
    42: "if u != v and u + v != mod:",
    43: "x %= mod",
    44: "y %= mod",
    45: "row[2 * i] = 2",
    46: "row[2 * i - 1] = 2 if i == m else 1",
    47: "return tuple(sum(row) for row in rows)",
    48: "return tuple(fold(a + 1, den) for a in chain(d))",
}


def mutations():
    raw = Path(__file__).read_bytes()
    lines = raw.decode("ascii").splitlines()
    fixes = []
    for n, alt in sorted(PATCH.items()):
        label = "  # M%02d" % n
        hits = [i for i, line in enumerate(lines) if line.endswith(label)]
        need(len(hits) == 1, "unique site")
        i = hits[0]
        indent = lines[i][:len(lines[i]) - len(lines[i].lstrip())]
        variant = list(lines)
        variant[i] = indent + alt
        fixes.append((n, ("\n".join(variant) + "\n").encode("ascii")))
    with tempfile.TemporaryDirectory() as tmp:
        for n, data in fixes:
            p = Path(tmp).joinpath("mutant_%02d.py" % n)
            p.write_bytes(data)
            for flags in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + flags + [os.fspath(p), "--quick"]
                run = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=25)
                need((run.returncode, run.stdout, run.stderr) == (31, b"REJECT\n", b""), "surviving mutant %d" % n)
    print("Physical one-line mutants: %d distinct sites, %d fresh subprocesses." % (len(fixes), 2 * len(fixes)))
    print("All rejected in normal and optimized modes: code 31, stdout REJECT, empty stderr.")


def main():
    mode = sys.argv[1:]
    if mode == ["--quick"]:
        try:
            common_checks()
        except Rejected:
            print("REJECT")
            return 31
    elif mode in ([], ["--mutations"]):
        source_check(Path(__file__).read_bytes())
        if mode:
            mutations()
        else:
            suite()
    else:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
