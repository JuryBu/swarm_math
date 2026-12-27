from __future__ import annotations

import ast
import hashlib
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, name):
    if not ok:
        raise ValueError(name)


def eye(h, n):
    return [[h * int(i == j) for j in range(n)] for i in range(n)]


def edge(a, i, j, u, v):
    a[i][j], a[j][i] = -u, -v


def sub(a, ids):
    return [[a[i][j] for j in ids] for i in ids]


def det(a):
    b = [r[:] for r in a]
    n = len(b)
    old = sign = 1
    for k in range(n - 1):
        if not b[k][k]:
            p = next((i for i in range(k + 1, n) if b[i][k]), None)
            if p is None:
                return 0
            b[k], b[p] = b[p], b[k]
            sign = -sign
        piv = b[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = b[i][j] * piv - b[i][k] * b[k][j]
                need(num % old == 0, "division")
                b[i][j] = num // old
        old = piv
    return sign * b[-1][-1] if n else 1


def gadget(h):
    if h == 3:
        weights = (2, 1, 1, 5, 2, 2, 1, 1, 1)
        a = eye(h, 3 + len(weights))
        edge(a, 0, 1, 1, 1)
        edge(a, 1, 2, 2, 1)
        edge(a, 2, 0, 2, 1)
    else:
        weights = (1, 1)
        a = eye(h, 5)
        edge(a, 0, 1, h + 1, 1)
        edge(a, 1, 2, h, 1)
        edge(a, 2, 0, 1, h*h - 4*h + 1)
    for i, w in enumerate(weights, 2):
        edge(a, i, i + 1, 1, w)
    return a


def expanded(h, m):
    g = gadget(h)
    if m == 1:
        return g
    n, k = m - 1, len(g)
    a = eye(h, n * (1 + (h - 2) * k))
    base = n
    for i in range(n):
        if i:
            edge(a, i - 1, i, 1, 1)
        for j in range(h - 2):
            for p in range(k):
                a[base+p][base:base+k] = g[p][:]
            edge(a, i, base + k - 1, 1, 1)
            base += k
    return a


def gadgets():
    for h in (3, 4, 5, 6, 11, 31, 255):
        a = gadget(h)
        prefix = [det(sub(a, range(i))) for i in range(1, len(a) + 1)]
        ref = [3, 8, 7, 5, 8, 19, 17, 13, 5, 2, 1, 1] if h == 3 else [h, h*h-h-1, h-1, 1, 1]
        need(prefix == ref, "prefix")
        n = len(a)
        for i in range(n):
            need(a[i][i] == h, "diagonal")
            for j in range(i):
                u, v = -a[i][j], -a[j][i]
                need(min(u, v) >= 0 and (u == v or min(u, v) == 1), "alphabet")
        for mask in range(1, 1 << n):
            need(det(sub(a, [i for i in range(n) if (mask >> i) & 1])) > 0, "minor")


def chains():
    for h in range(3, 52):
        a = gadget(h)
        b = det(a)
        c = det(sub(a, range(len(a) - 1)))
        diag = h * b - (h - 2) * c
        need(b == 1 and diag == 2, "unit reduction")
        old, now = 1, diag
        for m in range(3, 8193):
            old, now = now, diag * now - old
            need(now == m, "reduced")
    for h in range(3, 10):
        for m in (1, 2, 3, 4):
            need(det(expanded(h, m)) == m, "expanded")


def ldl(a):
    b = [[Q(t) for t in row] for row in a]
    for k in range(len(b)):
        p = b[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, len(b)):
            for j in range(k + 1, len(b)):
                b[i][j] -= b[i][k] * b[k][j] * Q(1, p)
    return True


def tree(h, parents, weights):
    a = eye(h, len(parents)+1)
    for j, (i, w) in enumerate(zip(parents, weights), 1):
        edge(a, i, j, w, w)
    return a


def messages(parents, weights):
    r = [Q(3)] * (len(parents) + 1)
    for j in range(len(parents), 0, -1):
        if r[j] <= 0:
            return False
        r[parents[j-1]] -= weights[j-1] ** 2 * Q(1, r[j])
    return r[0] > 0


def graphchecks():
    for n in range(1, 6):
        for p in itertools.product(*(range(j) for j in range(1, n))):
            for w in itertools.product((1, 2), repeat=n-1):
                a = tree(3, p, w)
                need(messages(p, w) == ldl(a), "messages")
    for d in range(1, 11):
        for w in ((1,) * d, (2,) + (1,) * (d-1)):
            need(ldl(tree(3, [0]*d, w)) == (sum(t*t for t in w) < 9), "stars")
    for d in range(4, 9):
        p = [0]*d + list(range(d, d+17))
        need(messages(p, [1]*len(p)), "long arm")
    for n in (4, 6, 10):
        w = [2 if j%2 == 0 else 1 for j in range(n-1)]
        need(messages(list(range(n-1)), w), "alternating")
    for n in (3, 4, 5, 7):
        a = eye(3, 2*n)
        for j in range(n):
            for t in (0, n):
                edge(a, t+j, t+(j+1)%n, 1, 1)
            edge(a, j, j+n, 1, 1)
        need(det(a) == 0 and not ldl(a), "cubic")
        for j in range(2*n):
            need(ldl(sub(a, [i for i in range(2*n) if i != j])), "proper deletion")
    for w in (1, 2, 3):
        a = tree(1, [0], [w])
        need(det(a) == 1-w*w, "one edge")
    need(det(tree(1, [0, 1], [1, 1])) == -1, "induced path")
    a = eye(1, 3)
    for i in range(3):
        edge(a, i, (i+1)%3, 1, 1)
    need(det(a) == -4, "triangle")


def census(n):
    pairs = list(itertools.combinations(range(n), 2))
    perms = []
    for p in itertools.permutations(range(n)):
        perms.append([pairs.index(tuple(sorted((p[i], p[j])))) for i, j in pairs])
    seen, bad = set(), []
    pdcount = 0
    for w in itertools.product(range(3), repeat=len(pairs)):
        if w in seen:
            continue
        seen.update(tuple(w[i] for i in pp) for pp in perms)
        a = eye(3, n)
        for (i, j), x in zip(pairs, w):
            edge(a, i, j, x, x)
        pd = ldl(a)
        pdcount += int(pd)
        if not pd and all(ldl(sub(a, [j for j in range(n) if i != j])) for i in range(n)):
            bad.append(''.join(map(str, w)))
    return pdcount, bad


def quick():
    gadgets()
    graphchecks()
    chains()


MUT = [
    ("sign = -sign", "sign = sign"),
    ("piv - b[i][k] * b[k][j]", "piv + b[i][k] * b[k][j]"),
    ("old = piv", "old = 1"),
    ("num // old", "num // old + 1"),
    ("int(i == j)", "int(i != j)"),
    ("a[i][j], a[j][i] = -u, -v", "a[i][j], a[j][i] = -v, -v"),
    ("(2, 1, 1, 5, 2, 2, 1, 1, 1)", "(2, 1, 1, 4, 2, 2, 1, 1, 1)"),
    ("h*h - 4*h + 1", "h*h - 3*h + 1"),
    ("0, 1, h + 1, 1", "0, 1, h, 1"),
    ("1, 2, h, 1", "1, 2, 1, h"),
    ("2, 0, 2, 1", "2, 0, 1, 2"),
    ("1, 2, 2, 1", "1, 2, 1, 2"),
    ("enumerate(weights, 2)", "enumerate(weights, 1)"),
    ("weights = (1, 1)", "weights = (2, 1)"),
    ("base + k - 1", "base + k - 2"),
    ("base += k", "base += k - 1"),
    ("h * b - (h - 2) * c", "h * b - (h - 1) * c"),
    ("diag * now - old", "diag * now + old"),
    ("weights[j-1] ** 2", "weights[j-1]"),
    ("return r[0] > 0", "return r[0] >= 0"),
    ("if p <= 0:", "if p < 0:"),
    ("b[i][j] -= b[i][k]", "b[i][j] += b[i][k]"),
    ("Q(1, r[j])", "Q(1, 3)"),
    ("edge(a, i, j, w, w)", "edge(a, i, j, 1, w)"),
]


def extensionchecks():
    for n in range(1, 4):
        pairs = list(itertools.combinations(range(n), 2))
        for weights in itertools.product(range(3), repeat=len(pairs)):
            a = eye(3, n)
            for (i, j), w in zip(pairs, weights):
                edge(a, i, j, w, w)
            if not ldl(a):
                continue
            adj = []
            for i in range(n):
                row = []
                for j in range(n):
                    minor = [r[:i]+r[i+1:] for k, r in enumerate(a) if k != j]
                    row.append((-1)**(i+j)*det(minor))
                adj.append(row)
            for v in itertools.product(range(3), repeat=n):
                k = 3*det(a) - sum(x*adj[i][j]*y for i, x in enumerate(v) for j, y in enumerate(v))
                b = [row+[-x] for row, x in zip(a, v)] + [[-x for x in v]+[3]]
                need(k == det(b) and (k > 0) == ldl(b), "extensions")


def cyclechecks():
    for n in (3, 4, 5):
        for w in itertools.product((1, 2), repeat=n):
            a = eye(3, n)
            for i, t in enumerate(w):
                edge(a, i, (i+1)%n, t, t)
            for tails in ((), (0,), (0, 2)):
                b = [row[:] + [0]*len(tails) for row in a]
                for j, v in enumerate(tails):
                    b.append([0]*(n+len(tails)))
                    b[n+j][n+j] = 3
                    edge(b, v, n+j, 1, 1)
                diag = [Q(3) - Q(tails.count(i), 3) for i in range(n)]
                def cont(start, end):
                    last, now = Q(0), Q(1)
                    for j in range(start, end):
                        last, now = now, diag[j]*now - (w[j-1]**2)*last
                    return now
                prod = 1
                for t in w:
                    prod *= t
                cd = cont(0, n) - w[-1]**2 * cont(1, n-1) - 2*prod
                need(cd * 3**len(tails) == det(b), "cyclic")
                good = cd > 0 and all(cont(0, j) > 0 for j in range(1, n))
                need(good == ldl(b), "cyclic pivots")


def dynkin():
    # For A_n (n>=3), D_n and E6/E7/E8 use an induced simple path on three nodes.
    # B_n/C_n (n>=2), F4 and G2 have a two-node multiple edge (both orientations).
    for hproduct in (2, 3):
        for u, v in ((1, hproduct), (hproduct, 1)):
            a = eye(1, 2)
            edge(a, 0, 1, u, v)
            need(det(a) == 1-hproduct and det(a) < 0, "non-simple Dynkin")
    for n in range(3, 14):
        p = list(range(n-1))
        families = [p]
        if n >= 4:
            families.append(p[:-1]+[n-3])
        if n in (6, 7, 8):
            families.append(p[:-1]+[2])
        for parents in families:
            a = tree(1, parents, [1]*(n-1))
            need(any(det(sub(a, t)) < 0 for t in itertools.combinations(range(n), 3)), "Dynkin path")
    need(det(eye(1, 1)) == 1 and det(tree(1, [0], [1])) == 0, "small Dynkin")


def core():
    need(det([[0, 1], [2, 3]]) == -2, "pivot")
    quick()
    extensionchecks()
    cyclechecks()
    dynkin()


def mutations():
    f = Path(__file__)
    source = f.read_text(encoding="ascii")
    before, after = source.split("\nMUT = [", 1)
    with tempfile.TemporaryDirectory() as dirname:
        path = Path(dirname).joinpath("changed.py")
        for i, (x, y) in enumerate(MUT):
            need(before.count(x) == 1, "unique " + str(i))
            path.write_bytes((before.replace(x, y) + "\nMUT = [" + after).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            p = subprocess.run(cmd + [str(path), "--core"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(p.returncode != 0 and b"SyntaxError" not in p.stderr, "survivor " + str(i))
    print("physical mutants killed:", len(MUT), "survivors: 0")


def main():
    if "--mutate" in sys.argv:
        mutations()
        return
    core()
    if "--core" in sys.argv:
        return
    raw = Path(__file__).read_bytes()
    need(max(map(len, raw.splitlines())) <= 115 and b"\r" not in raw, "layout")
    nodes = ast.walk(ast.parse(raw))
    need(not any(isinstance(n, (ast.Div, ast.Assert)) or
                 isinstance(n, ast.Constant) and type(n.value).__name__ == "float" for n in nodes), "hygiene")
    print("all principal minors: 7 gadgets; compressed h=3..51, m=2..8192; direct h=3..9, m=1..4")
    for n in range(2, 6):
        p, b = census(n)
        need((p, len(b)) == [(3, 0), (8, 2), (25, 16), (80, 19)][n-2], "census")
        print(n, p, len(b), hashlib.sha256(" ".join(b).encode("ascii")).hexdigest())
        if "--list" in sys.argv:
            print(" ".join(b))


if __name__ == "__main__":
    main()
