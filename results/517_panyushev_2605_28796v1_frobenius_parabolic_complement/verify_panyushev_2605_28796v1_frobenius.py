import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import math
import os
from pathlib import Path
import subprocess
import tempfile


class Rejected(Exception):
    pass


def need(test, reason):
    if not test:
        raise Rejected(reason)


def roots(n):
    k = n // 2
    if n % 2:
        return set(range(2, n, 2))  # R1
    left = set(range(2, k, 2))  # R2
    right = set(range(k + 1 + k % 2, n, 2))  # R3
    return left | right


def covector(k, odd):
    if odd:
        a = [(-1) ** j for j in range(k)]  # C1
        a[-1] = 1  # C2
        return a
    a = [1, -1] * (k // 2)  # C3
    if k % 2:
        a = a[:-2] + [1, 1, -2]  # C4
    return a


def mat(n):
    k, odd = divmod(n, 2)
    w = k + odd
    a = covector(k, odd)
    e = [[0] * n for _ in range(n)]
    for i in range(k):
        e[w + i][k - 1 - i] = 1  # E1
        if odd:
            e[k][k - 1 - i] = a[i]  # E2
            e[w + i][k] = 1  # E3
        else:
            for j in range(k):
                e[w + i][w + j] = a[j]  # E4
    return e


def product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def part(n):
    k = n // 2
    if n % 2:
        return [3] + [2] * (k - 1)  # P1
    return [3] + [2] * (k - 2) + [1]  # P2


def meander(n, aa):
    graph = [[] for _ in range(n)]
    edges = [(j, n - 1 - j) for j in range(n // 2)]  # G1
    edges += [(i - 1, i) for i in sorted(aa)]  # G2
    for i, j in edges:
        graph[i].append(j)
        graph[j].append(i)
    seen = set()
    paths = cycles = 0
    for v in range(n):
        if v in seen:
            continue
        stack = [v]
        ring = True
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            need(len(graph[x]) <= 2, "degree")
            if len(graph[x]) < 2:  # G3
                ring = False
            stack.extend(graph[x])
        if ring:
            cycles += 1  # G4
        else:
            paths += 1  # G5
    return paths + 2 * cycles - 1  # G6


def rank(columns, p=0):
    piv = {}
    for column in columns:
        z = {j: (v % p if p else v) for j, v in column.items() if (v % p if p else v)}
        while z:
            i = min(z)
            w = piv.get(i)
            if w is None:
                if p:
                    a = pow(z[i], -1, p)
                    z = {j: (x * a) % p for j, x in z.items()}
                piv[i] = z
                break
            a, b = w[i], z[i]
            z = {j: a * z.get(j, 0) - b * w.get(j, 0) for j in z.keys() | w.keys()}  # L1
            if p:
                z = {j: x % p for j, x in z.items() if x % p}
            else:
                g = math.gcd(*z.values())
                z = {j: x // g for j, x in z.items() if x}
    return len(piv)


def compact(m):
    return [{i: x for i, x in enumerate(r) if x} for r in m]


def slbasis(n, aa):
    basis = []
    for i in range(n):
        for j in range(n):
            if i < j or (i == j + 1 and i in aa):  # B1
                basis.append([(i, j, 1)])
    for i in range(n - 1):
        basis.append([(i, i, 1), (n - 1, n - 1, -1)])  # B2
    return basis


def adcol(e, x):
    n = len(e)
    v = {}
    for i, j, a in x:
        for h in range(n):
            left = h * n + j  # A1
            right = i * n + h  # A2
            v[left] = v.get(left, 0) + a * e[h][i]  # A3
            v[right] = v.get(right, 0) - a * e[j][h]  # A4
    return {j: a for j, a in v.items() if a}


def one(n):
    k, odd = divmod(n, 2)
    aa = roots(n)
    expect = {j for j in range(1, n) if (j % 2 == 0 if odd or j < k else j > k and j % 2 == 1)}
    need(aa == expect, "parabolic roots")
    e = mat(n)
    m = covector(k, odd)
    need(len(m) == k and all(m), "nonzero covector")
    need(sum(m) == (1 + int(k % 2 == 0) if odd else 0), "covector pairing")
    need(all(m[j] == (1 if j % 2 == 0 else -1) for j in range(k - (1 if odd else 3))), "prefix")
    if not odd and k % 2:
        need(m[-3:] == [1, 1, -2], "odd length zero sum")
    need(sum(e[i][i] for i in range(n)) == 0, "trace")
    if not odd:
        need(all(row[k:] == m for row in e[k:]), "rank-one orientation")
    s = product(e, e)
    need(not any(any(r) for r in product(s, e)), "cube")
    need(rank(compact(s)) == 1, "square")
    r = rank(compact(e))
    parts = part(n)
    need(sum(parts) == n and sum(x - 1 for x in parts) == r == k + odd, "partition")
    heights = [sum(x >= j for x in parts) for j in (1, 2, 3)]
    dim = n * n - sum(v * v for v in heights)  # D1
    ind_b = meander(n, set())
    need(ind_b == (n - 1) // 2 == len(aa), "Borel index")
    need(meander(n, aa) == 0, "parabolic index")
    basis = slbasis(n, aa)
    need(len(basis) == dim == n * (n + 1) // 2 - 1 + ind_b, "dimension")
    columns = []
    for x in basis:
        need(not sum(v for i, j, v in x if i == j), "basis trace")
        c = adcol(e, x)
        if n <= 7:
            y = [[0] * n for _ in range(n)]
            for i, j, a in x:
                y[i][j] = a
            ey, ye = product(e, y), product(y, e)
            need(all(c.get(i * n + j, 0) == ey[i][j] - ye[i][j] for i in range(n) for j in range(n)), "ad")
        columns.append(c)
    mod = rank(columns, 101)
    need(mod == dim, "modular injection")
    if n <= 12:
        for p in (3, 5, 7):
            need(rank(columns, p) == dim - int(n % p == 0), "positive characteristic")
        forms = []
        for c in columns:
            forms.append({i: sum(a * c.get(v * n + u, 0) for u, v, a in y) for i, y in enumerate(basis)})
        need(rank(forms) == dim, "Kirillov form")
    if n <= 16:
        need(rank(columns) == dim, "rational injection")
    return n, r, dim


def cases(quiet):
    need(meander(2, {1}) == 1 and meander(1, set()) == 0, "cycles and singleton")
    for n in range(3, 25):
        n, r, d = one(n)
        if not quiet:
            print("n=%d rank(e)=%d rank(e^2)=1 ind(p)=0 dim(p)=rank(ad)=%d %s" %
                  (n, r, d, "Q+F101" if n <= 16 else "F101"))


# Each entry replaces exactly one executable line identified by its terminal marker.
CHANGES = (
    ("R1", "range(2,", "range(1,"), ("R2", "range(2,", "range(4,"),
    ("R3", "k % 2", "1 - k % 2"), ("C1", "(-1) ** j", "1"),
    ("C2", "= 1", "= -1"), ("C3", "[1, -1]", "[1, 1]"),
    ("C4", "[1, 1, -2]", "[1, -1, -2]"), ("E1", "[k - 1 - i]", "[i]"),
    ("E2", "a[i]", "0"), ("E3", "= 1", "= 0"), ("E4", "a[j]", "a[i]"),
    ("P1", "k - 1", "k"), ("P2", "+ [1]", "+ [2]"),
    ("G1", "range(n // 2)", "range(max(0, n // 2 - 1))"),
    ("G2", "sorted(aa)", "sorted(aa)[1:]"), ("G3", "< 2", "< 1"),
    ("G4", "+= 1", "+= 2"), ("G5", "+= 1", "+= 2"), ("G6", "2 * cycles", "cycles"),
    ("B1", "i < j", "i + 1 < j"), ("B2", "n - 1, -1", "n - 1, 1"),
    ("A1", "h * n + j", "j * n + h"), ("A2", "i * n + h", "h * n + i"),
    ("A3", "a * e[h][i]", "a * e[i][h]"), ("A4", "- a *", "+ a *"),
    ("D1", "v * v", "v"), ("L1", "a * z.get(j, 0) - b", "0 * z.get(j, 0) - 0 * b"),
)


def mutations(source):
    lines = source.splitlines(True)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as td:
        for label, old, new in CHANGES:
            loc = [i for i, s in enumerate(lines) if s.rstrip().endswith("  # " + label)]
            need(len(loc) == 1, "source anchor")
            ix = loc[0]
            need(lines[ix].count(old) == 1, "source edit")
            altered = list(lines)
            altered[ix] = altered[ix].replace(old, new)
            p = os.path.join(td, label + ".py")
            with open(p, "wb") as f:
                f.write("".join(altered).encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [p, "--child"], capture_output=True, timeout=45)
            need(run.returncode == 1 and not run.stderr and run.stdout.startswith(b"REJECT "), "survived " + label)
    print("physical mathematical mutants rejected: %d/%d; empty child stderr" % (len(CHANGES), len(CHANGES)))


def main():
    child = sys.argv[1:] == ["--child"]
    if not child:
        raw = Path(__file__).read_bytes()
        need(b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "format")
        code = raw.decode("ascii")
        tree = ast.parse(code)
        need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "AST")
    cases(child)
    if not child:
        mutations(code)
        print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Rejected as err:
        print("REJECT", err)
        sys.exit(1)
