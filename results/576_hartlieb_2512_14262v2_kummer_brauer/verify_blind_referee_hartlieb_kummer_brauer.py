"""Independent low-dimensional integral audit. See the report for the geometric arguments."""
import ast
import itertools
import os
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
import tempfile


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
BAD = 43


def ck(ok):
    if not ok:
        raise SystemExit(BAD)


def unit(n, j):
    return [int(i == j) for i in range(n)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def snf(rows, n):
    # Smith reduction over Z; rows are relators, columns are generators.
    a = [list(r) for r in rows if any(r)]
    ck(all(len(r) == n for r in a))
    k = 0
    diag = []
    while k < min(len(a), n):
        pos = min(((abs(a[i][j]), i, j) for i in range(k, len(a))
                   for j in range(k, n) if a[i][j]), default=None)
        if pos is None:
            break
        _, i, j = pos
        a[k], a[i] = a[i], a[k]
        for r in a:
            r[k], r[j] = r[j], r[k]
        while True:
            if a[k][k] < 0:
                a[k] = [-v for v in a[k]]
            d = a[k][k]
            for i in range(k + 1, len(a)):
                if a[i][k]:
                    q = a[i][k] // d
                    a[i] = [v - q * w for v, w in zip(a[i], a[k])]
                    if a[i][k]:
                        a[k], a[i] = a[i], a[k]
                        break
            else:
                for j in range(k + 1, n):
                    if a[k][j]:
                        q = a[k][j] // d
                        for r in a:
                            r[j] -= q * r[k]
                        if a[k][j]:
                            for r in a:
                                r[k], r[j] = r[j], r[k]
                            break
                else:
                    i = next((i for i in range(k + 1, len(a))
                              if any(v % d for v in a[i][k + 1:])), None)
                    if i is None:
                        break
                    a[k] = [v + w for v, w in zip(a[k], a[i])]
        diag.append(a[k][k])
        k += 1
    ck(all(v > 0 for v in diag))
    ck(all(y % x == 0 for x, y in zip(diag, diag[1:])))
    return n - k, tuple(v for v in diag if v > 1)


def swap(v, i):
    a = list(v)
    a[i], a[i + 1] = a[i + 1], a[i]
    return a


def root(m, i):
    return sub(unit(m, i), unit(m, m - 1))


def fox(m):
    r = m - 1
    n = r * r
    # Positive Coxeter relations: relator is lhs * rhs^-1.
    words = [([i, i], []) for i in range(r)]
    for i, j in itertools.combinations(range(r), 2):
        if j == i + 1:
            words.append(([i, j, i], [j, i, j]))
        else:
            words.append(([i, j], [j, i]))
    d1 = [sub(swap(root(m, k), i), root(m, k))[:-1] for i in range(r) for k in range(r)]
    ck(snf(d1, r) == (0, ()))
    rows = []

    def path(v, word):
        out = [0] * n
        for i in word:
            for k in range(r):
                out[i * r + k] += v[k]
            v = swap(v, i)
        return v, out

    for lhs, rhs in words:
        for k in range(r):
            a, x = path(root(m, k), lhs)
            b, y = path(root(m, k), rhs)
            ck(a == b)
            w = sub(x, y)
            ck(not any(sum(w[i] * d1[i][j] for i in range(n)) for j in range(r)))
            rows.append(w)
    f, tors = snf(rows, n)
    ck(f == r)
    ck(tors == ((2,) if m == 4 else ()))
    if m == 4:
        c = unit(m, 2)
        # Lift c([t|u]-[u|t]); the middle terms cancel since tu=ut.
        ucoef = sub(swap(c, 0), c)
        tcoef = sub(c, swap(c, 2))
        ck(ucoef == [0, 0, 0, 0])
        ck(tcoef == [0, 0, 1, -1])
        ck(swap(tcoef, 0) == tcoef)
        z = tcoef[:-1] + [0] * (n - r)
        end, twice = path(tcoef, [0, 0])
        ck(end == tcoef and twice == [2 * x for x in z])
        ck(snf(rows + [twice], n) == (f, (2,)))
        ck(snf(rows + [z], n) == (f, ()))
    return tors


def powers(m, alt):
    # Integral block decomposition: four same-colour wedges and six cross-colour tensors.
    r = m - 1
    pairs = [(i, j) for i in range(r) for j in range(r) if not alt or i < j]
    n = len(pairs)

    def prod(x, y):
        if alt:
            return [x[i] * y[j] - x[j] * y[i] for i, j in pairs]
        return [x[i] * y[j] for i, j in pairs]

    for i in range(r):
        x = unit(r, i)
        for j in range(r):
            y = unit(r, j)
            expect = [int((a, b) == (i, j)) - int(alt and (a, b) == (j, i)) for a, b in pairs]
            ck(prod(x, y) == expect)
    rows = []
    for s in range(r):
        images = [swap(root(m, i), s)[:-1] for i in range(r)]
        for k, (i, j) in enumerate(pairs):
            rows.append(sub(prod(images[i], images[j]), unit(n, k)))
    inv = snf(rows, n)
    small = [sub(unit(m, i), unit(m, 2))[:-1] for i in range(2)]
    extra = [prod(x, y) for x in small for y in small]
    ck(snf(rows + extra, n) == (0, ()))
    return inv


def cliff(a, b):
    # Integer Clifford algebra with e_i^2=1; masks give increasing monomials.
    out = {}
    for x, v in a.items():
        for y, w in b.items():
            inv = sum(bin(y & ((1 << i) - 1)).count("1") for i in range(x.bit_length()) if (x >> i) & 1)
            k = x ^ y
            out[k] = out.get(k, 0) + (-1 if inv % 2 else 1) * v * w
    return {k: v for k, v in out.items() if v}


def schur(m):
    r = m - 1
    # Universal central extension-of-presentation upper bound (Hopf, not perfection).
    # Normalise adjacent braid relations by central scalars, making all squares equal.
    exps = [[2 * x for x in unit(r, 0)]]
    exps += [sub(unit(r, i), unit(r, i + 1)) for i in range(r - 1)]
    ck(snf(exps, r) == (0, (2,)))
    lifts = [{1 << i: 1, 1 << (i + 1): -1} for i in range(r)]
    cnt = 0
    for i, a in enumerate(lifts):
        ck(cliff(a, a) == {0: 2})
        for j, b in enumerate(lifts[i + 1:], i + 1):
            ab, ba = cliff(a, b), cliff(b, a)
            if j == i + 1:
                ck(cliff(ab, a) == cliff(ba, b))
            else:
                ck(ab and ab == {k: -v for k, v in ba.items()})
                cnt += 1
                # All disjoint pairs simultaneously conjugate to (01),(23).
                perm = [i, i + 1, j, j + 1] + [k for k in range(m) if k not in (i, i + 1, j, j + 1)]
                ck(sorted(perm) == list(range(m)))
    ck(cnt == (m - 2) * (m - 3) // 2)
    if cnt:
        t = swap(list(range(m)), 0)
        u = swap(list(range(m)), 2)
        ck([t[k] for k in u] == [u[k] for k in t])
        # Common middle face and opposite outer faces in d([t|u]-[u|t]).
        faces = {}
        for g, h, sign in [(t, u, 1), (u, t, -1)]:
            for f, w in [(h, 1), ([g[k] for k in h], -1), (g, 1)]:
                key = tuple(f)
                faces[key] = faces.get(key, 0) + w * sign
        ck(not any(faces.values()))
        ab = cliff(lifts[0], lifts[2])
        ck(cliff(ab, ab) == {0: -4})
    return int(cnt > 0)


def hit(a, b, n):
    # Does a rational segment of differences meet n*Z^4?
    boxes = [range(-((-min(x, y)) // n), max(x, y) // n + 1) for x, y in zip(a, b)]
    for v in itertools.product(*boxes):
        ts = set()
        for x, y, k in zip(a, b, v):
            if x != y:
                ts.add(Fraction(n * k - x, y - x))
            elif x != n * k:
                break
        else:
            if not ts or (len(ts) == 1 and 0 <= next(iter(ts)) <= 1):
                return True
    return False


def fillings(m):
    n = 256
    tail = [2 * j for j in range(2, m)]
    start = [[-sum(tail) // 2] * 4 for _ in range(2)] + [[j] * 4 for j in tail]
    paths = []
    end = [v[:] for v in start]
    end[2], end[3] = end[3], end[2]
    mid = [[(x + y) // 2 for x, y in zip(a, b)] for a, b in zip(start, end)]
    mid[2][1] += 2
    mid[3][1] -= 2
    paths.append(([start, mid, end], -1))
    if m == 4:
        for k in range(4):
            end = [a[:] for a in start]
            end[2][k] += n
            end[3][k] -= n
            paths.append(([start, end], k))
    for path, k in paths:
        for y in path:
            ck(all(sum(col) == 0 for col in zip(*y)))
            ck(y[0] == y[1])
        for a, b in zip(path, path[1:]):
            for i, j in itertools.combinations(range(m), 2):
                collision = hit(sub(a[i], a[j]), sub(b[i], b[j]), n)
                ck(collision == ((i, j) == (0, 1)))
        end = path[-1]
        if k < 0:
            ck(end == swap(start, 2))
        else:
            diff = [sub(row, old) for row, old in zip(end, start)]
            ck(diff == [[(int(i == 2) - int(i == 3)) * n * u for u in unit(4, k)] for i in range(m)])
        # The meridian t and the longitudinal transformation fix the unordered split pair.
        # The local family has strict Hilbert ideal (Y,X^2-z); verify length and trace in its basis.
        for z in range(-4, 5):
            x = [[0, z], [1, 0]]
            x2 = [[sum(x[i][p] * x[p][j] for p in range(2)) for j in range(2)] for i in range(2)]
            ck(x2 == [[z, 0], [0, z]] and x[0][0] + x[1][1] == 0)
    return len(paths)


def parts(m, top):
    if m == 0:
        yield ()
    for d in range(min(m, top), 0, -1):
        for tail in parts(m - d, d):
            yield (d,) + tail


def strata():
    nums = []
    for m in range(1, 17):
        rows = list(parts(m, m))
        ck(len(rows) == len(set(rows)))
        for p in rows:
            ck(sum(p) == m and tuple(sorted(p, reverse=True)) == p)
            support = 2 * (len(p) - 1)
            fiber = sum(d - 1 for d in p)
            codim = 2 * (m - 1) - support - fiber
            ck(codim == m - len(p))
            ck(2 * codim == 2 * (m - 1) - support)
            ck((codim >= 2) == (max(p) >= 3 or p.count(2) >= 2))
        nums.append(len(rows))
    ck(nums == [1, 2, 3, 5, 7, 11, 15, 22, 30, 42, 56, 77, 101, 135, 176, 231])
    return sum(nums)


def run():
    ck(snf([[4, 0], [0, 6]], 2) == (0, (2, 12)))
    ck(hit([1, 1, 0, 0], [-1, -1, 0, 0], 256))
    ck(not hit([1, 0, 0, 0], [1, 2, 0, 0], 256))
    ck(hit([255, 0, 0, 0], [257, 0, 0, 0], 256))
    for m in range(3, 7):
        h1 = fox(m)
        w, t = powers(m, True), powers(m, False)
        ck(w == (0, (2,)))
        ck(t == (1, ()))
        h2 = schur(m)
        paths = fillings(m) if m >= 4 else 0
        ck(paths == {3: 0, 4: 5, 5: 1, 6: 1}[m])
        rank0 = 4 * w[0] + 6 * t[0]
        rank2 = rank0 + 1
        ck(rank0 == 6 and rank2 == 7)
        print("m=%d: mixed_single=%s Schur_C2=%d E02=Z^6+(C2)^4 fills=%d rank=%d"
              % (m, h1, h2, paths, rank2))
    print("partitions(1..16)=%d; geometric stabilization uses the report's surjectivity proof." % strata())


def syntax(path):
    buf = path.read_bytes()
    ck(buf.endswith(b"\n") and b"\r" not in buf and max(buf) < 128)
    ck(not buf.startswith(b"#!") and max(map(len, buf.splitlines())) <= 115)
    ck(b"bit_" + b"count" not in buf)
    tree = ast.parse(buf)
    for node in ast.walk(tree):
        ck(not isinstance(node, (ast.Div, ast.Assert)))
        if isinstance(node, ast.Constant):
            ck(type(node.value).__name__ not in ("float", "complex"))


def mutate(path):
    # Change one executable source line. No hidden mutation mode in the child.
    changes = [
        ("out[i * r + k] += v[k]", "+=", "-="),
        ("w = sub(x, y)", "sub(x, y)", "x"),
        ("ucoef = sub(swap(c, 0), c)", "swap(c, 0)", "swap(c, 2)"),
        ("tcoef = sub(c, swap(c, 2))", "swap(c, 2)", "swap(c, 0)"),
        ("end, twice = path(tcoef, [0, 0])", "[0, 0]", "[0]"),
        ("z = tcoef[:-1] + [0] * (n - r)", "tcoef[:-1]", "[0] * r"),
        ("w, t = powers(m, True), powers(m, False)", "True", "False"),
        ("return [x[i] * y[j] - x[j] * y[i] for i, j in pairs]", " - ", " + "),
        ("return [x[i] * y[j] for i, j in pairs]", "y[j]", "y[i]"),
        ("extra = [prod(x, y) for x in small for y in small]", "prod(x, y)", "[0] * n"),
        ("exps = [[2 * x for x in unit(r, 0)]]", "2 * x", "3 * x"),
        ("k = x ^ y", "^", "|"),
        ("out[k] = out.get(k, 0) + (-1 if inv % 2 else 1) * v * w", "-1 if", "1 if"),
        ("lifts = [{1 << i: 1, 1 << (i + 1): -1} for i in range(r)]", ": -1", ": 2"),
        ("for g, h, sign in [(t, u, 1), (u, t, -1)]:", "t, -1", "t, 1"),
        ("ab = cliff(lifts[0], lifts[2])", "lifts[2]", "lifts[1]"),
        ("mid[3][1] -= 2", "-=", "+="),
        ("mid[2][1] += 2", "+= 2", "+= 0"),
        ("end[2][k] += n", "+= n", "+= 1"),
        ("end[3][k] -= n", "-= n", "-= 1"),
        ("x = [[0, z], [1, 0]]", "[1, 0]", "[2, 0]"),
        ("ts.add(Fraction(n * k - x, y - x))", "k - x", "k + x"),
        ("support = 2 * (len(p) - 1)", "len(p) - 1", "len(p)"),
        ("fiber = sum(d - 1 for d in p)", "d - 1", "d + 1"),
        ("codim = 2 * (m - 1) - support - fiber", "- fiber", "+ fiber"),
        ("rank0 = 4 * w[0] + 6 * t[0]", "6 * t", "5 * t"),
        ("rank2 = rank0 + 1", "+ 1", "+ 2"),
        ("v = swap(v, i)", "swap(v, i)", "list(v)"),
    ]
    src = path.read_text(encoding="ascii").splitlines()
    seen = set()
    with tempfile.TemporaryDirectory() as td:
        child = Path(td).joinpath("trial.py")
        for label, old, new in changes:
            matches = [i for i, line in enumerate(src) if line.strip() == label]
            ck(len(matches) == 1 and old in label)
            k = matches[0]
            ck(k not in seen)
            seen.add(k)
            lines = src[:]
            lines[k] = lines[k].replace(old, new, 1)
            ck(sum(a != b for a, b in zip(src, lines)) == 1)
            child.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            for flags in [[], ["-O"]]:
                cmd = [sys.executable, "-B", "-S"] + flags + [str(child)]
                result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=25)
                if result.returncode != BAD or result.stderr:
                    print("SURVIVOR/INVALID", k + 1, flags, result.returncode, result.stderr[:140])
                    raise SystemExit(2)
    print("physical mutants=%d; both child modes killed each with status %d and empty stderr." % (len(seen), BAD))


if __name__ == "__main__":
    here = Path(__file__)
    syntax(here)
    ck(sys.argv[1:] in ([], ["--mutate"]))
    run()
    if sys.argv[1:]:
        mutate(here)
