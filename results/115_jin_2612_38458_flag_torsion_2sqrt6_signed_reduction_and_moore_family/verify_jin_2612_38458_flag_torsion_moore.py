import sys
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import combinations
from collections import Counter

def ck(ok, tag):
    if not ok:
        raise ValueError(tag)

def edge(a, b):
    return (a, b) if a < b else (b, a)

def faces(tris):
    return {e for h in tris for e in combinations(h, 2)}

def presentation(tris, edges):
    edges = sorted(edges)
    pos = {e: i for i, e in enumerate(edges)}
    m = [[0]*len(tris) for e in edges]
    for j, (a, b, c) in enumerate(sorted(tris)):
        for e, v in [((a, b), 1), ((b, c), 1), ((a, c), -1)]:
            m[pos[e]][j] = v
    return m

def smith(m):
    a = [row[:] for row in m]
    h = len(a)
    w = len(a[0]) if h else 0
    k = 0
    diag = []
    while k < min(h, w):
        nz = [(abs(a[i][j]), i, j) for i in range(k, h) for j in range(k, w) if a[i][j]]
        if not nz:
            break
        _, i, j = min(nz)
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[j] = row[j], row[k]
        while True:
            if a[k][k] < 0:
                a[k] = [-v for v in a[k]]
            i = next((i for i in range(k+1, h) if a[i][k]), None)
            if i is not None:
                z, r = divmod(a[i][k], a[k][k])
                a[i] = [x - z*y for x, y in zip(a[i], a[k])]
                if r:
                    a[i], a[k] = a[k], a[i]
                continue
            j = next((j for j in range(k+1, w) if a[k][j]), None)
            if j is not None:
                z, r = divmod(a[k][j], a[k][k])
                for row in a:
                    row[j] -= z*row[k]
                if r:
                    for row in a:
                        row[j], row[k] = row[k], row[j]
                continue
            i = next((i for i in range(k+1, h) if any(v % a[k][k] for v in a[i][k+1:])), None)
            if i is None:
                break
            a[k] = [x + y for x, y in zip(a[k], a[i])]
        diag.append(a[k][k])
        k += 1
    ck(all(x > 0 for x in diag) and all(y % x == 0 for x, y in zip(diag, diag[1:])), "smith divisibility")
    return diag

def base():
    ring = [5, 6, 7, 8, 9, 10]
    outer = [(1, 2, 9), (2, 9, 10), (2, 3, 10), (3, 4, 10), (4, 5, 10), (1, 4, 5), (1, 5, 6),
             (1, 2, 6), (2, 6, 7), (2, 3, 7), (3, 4, 7), (4, 7, 8), (1, 4, 8), (1, 8, 9)]
    return set(outer) | {tuple(sorted((11, x, ring[(i+1)%6]))) for i, x in enumerate(ring)}

def family(r):
    f = base()
    return {tuple(sorted((12 + 4*j + x - 1 if x < 5 else x) for x in h)) for h in f for j in range(r)}

def cliques(vertices, es, d):
    return {h for h in combinations(sorted(vertices), d) if all(e in es for e in combinations(h, 2))}

def top():
    ck(smith([[2, 0], [0, 3]]) == [1, 6], "coprime diagonal")
    ck(smith([[0, -6, 0], [4, 0, 0], [0, 0, 0]]) == [2, 12], "signed rectangular")
    ck(smith([[6, 4, 2], [0, 2, 4]]) == [2, 6], "mixed minors")
    out = []
    for r in range(1, 5):
        f = family(r)
        es = sorted(faces(f))
        vertices = sorted({v for e in es for v in e})
        fc = (len(vertices), len(es), len(f))
        ck(fc == (7 + 4*r, 12 + 18*r, 6 + 14*r), "gluing counts")
        ck(f == cliques(vertices, es, 3) and not cliques(vertices, es, 4), "flag")
        m = presentation(f, es)
        vpos = {v: i for i, v in enumerate(vertices)}
        b = [[0]*len(es) for v in vertices]
        for i, (x, y) in enumerate(es):
            b[vpos[x]][i] = -1
            b[vpos[y]][i] = 1
        for a in b:
            z = [0]*len(f)
            for i, x in enumerate(a):
                if x:
                    z = [h + x*y for h, y in zip(z, m[i])]
            ck(not any(z), "chain condition")
        s1 = smith(b)
        s2 = smith(m)
        ck(s1 == [1]*(len(vertices) - 1), "connected")
        ck(s2 == [1]*(len(f) - r) + [2]*r, "torsion diagonal")
        ck(len(es) - len(s1) - len(s2) == 0 and len(f) == len(s2), "free homology")
        out.append((fc, len(s1), len(s2) - r, r))
    return out

def expanded(paths):
    cum = Counter()
    for p in paths:
        for a, b in zip(p, p[1:]):
            cum[edge(a, b)] += 1 if a < b else -1
    return {e: v for e, v in cum.items() if v}

def eliminate(h, f):
    paths = []
    for i, x in enumerate(h):
        y = h[(i+1)%3]
        avail = sorted({a for e in f for a in e if edge(x, a) in f and edge(a, y) in f})
        paths.append([x, min(avail), y] if edge(x, y) not in f and avail else [x, y])
    return expanded(paths)

def signed(cols, vertices):
    adj = {v: [] for v in vertices}
    pins = set()
    for col in cols:
        x = list(col.items())
        ck(len(x) <= 2 and all(abs(v) == 1 for _, v in x), "signed shape")
        if len(x) == 1:
            pins.add(x[0][0])
        elif len(x) == 2:
            (a, s), (b, t) = x
            adj[a].append((b, -s*t))
            adj[b].append((a, -s*t))
    signs = {}
    tors = 0
    for root in vertices:
        if root in signs:
            continue
        signs[root] = 1
        stack = [root]
        unbalanced = False
        pinned = False
        while stack:
            a = stack.pop()
            pinned |= a in pins
            for b, s in adj[a]:
                val = signs[a]*s
                if b not in signs:
                    signs[b] = val
                    stack.append(b)
                elif signs[b] != val:
                    unbalanced = True
        tors += int(unbalanced and not pinned)
    return tors

def proj():
    cols = [{0: 1, 1: 1}, {0: 1, 1: -1}]
    ck(signed(cols, [0, 1]) == 1 and signed(cols + [{1: -1}], [0, 1]) == 0, "signed pin")
    ck(signed([{0: 1, 1: -1}, {1: 1, 2: -1}, {0: 1, 2: -1}], [0, 1, 2]) == 0, "balanced triangle")
    hexagon = [0, 3, 1, 4, 2, 5]
    mark = set()
    for i, x in enumerate(hexagon):
        y = hexagon[(i+1)%6]
        mark.update((edge(x, y), edge(x, 6+i), edge(y, 6+i)))
    ck(sum(v*v for v in eliminate((0, 1, 2), mark).values()) == 6, "tight marked column")
    ck(eliminate((0, 1, 3), mark) == {}, "cancellation through opposite vertex")
    es = list(combinations(range(6), 2))
    ts = list(combinations(range(6), 3))
    selected = 0
    for mask in range(1 << len(es)):
        f = {e for i, e in enumerate(es) if (mask >> i) & 1}
        mult = Counter(e for h in ts if all(e in f for e in combinations(h, 2)) for e in combinations(h, 2))
        if set(mult) != f or any(v != 1 for v in mult.values()):
            continue
        selected += 1
        for h in ts:
            p = eliminate(h, f)
            ck(all(abs(x) == 1 for x in p.values()) and sum(x*x for x in p.values()) <= 6, "marked norm")
    ff = sorted(base())
    f = set()
    for h in ff:
        g = f | set(combinations(h, 2))
        tri = [s for s in ff if all(e in g for e in combinations(s, 2))]
        count = Counter(e for s in tri for e in combinations(s, 2))
        if set(count) == g and all(v == 1 for v in count.values()):
            f = g
    for h in ff:
        if not any(e in f for e in combinations(h, 2)):
            g = f | set(combinations(h, 2))
            cnt = Counter(e for s in ff if all(e in g for e in combinations(s, 2)) for e in combinations(s, 2))
            ck(any(x != 1 for x in cnt.values()), "maximal marked graph")
    allcols = [eliminate(h, f) for h in ff]
    small = [{e: x for e, x in col.items() if e not in f} for col in allcols]
    u = sorted(set(e for col in small for e in col))
    g = signed(small, u)
    ck(g == 0 and len(f) == 18 and selected == 121, "RP signed contrast")
    e2 = len([x for x in smith(presentation(set(ff), sorted(faces(ff)))) if x % 2 == 0])
    ck(e2 == 1, "RP actual 2-torsion")
    return selected, len(f), g, e2

def controls():
    return [
        ("t", "((a, c), -1)", "((a, c), 1)"),
        ("t", "((a, b), 1)", "((a, b), -1)"),
        ("t", "12 + 4*j + x - 1", "12 + 3*j + x - 1"),
        ("t", "if x < 5 else x", "if x < 6 else x"),
        ("t", "(3, 4, 7), (4, 7, 8)", "(3, 4, 7), (4, 7, 10)"),
        ("t", "b[vpos[y]][i] = 1", "b[vpos[y]][i] = -1"),
        ("t", "b[vpos[x]][i] = -1", "b[vpos[x]][i] = 1"),
        ("t", "diag.append(a[k][k])", "diag.append(abs(a[k][k]) + 1)"),
        ("t", "return diag", "return diag[::-1]"),
        ("t", "ring[(i+1)%6]", "ring[(i+2)%6]"),
        ("t", "((b, c), 1)", "((b, c), -1)"),
        ("p", "for i, x in enumerate(h):", "for i, x in enumerate(reversed(h)):"),
        ("p", "1 if a < b else -1", "1 if a < b else 1"),
        ("p", "(b, -s*t)", "(b, s*t)"),
        ("p", "unbalanced and not pinned", "unbalanced or pinned"),
        ("p", "if edge(x, y) not in f and avail", "if edge(x, y) in f and avail"),
        ("p", "hexagon = [0, 3, 1, 4, 2, 5]", "hexagon = [0, 1, 2, 3, 4, 5]"),
        ("p", "val = signs[a]*s", "val = -signs[a]*s"),
    ]

def tests(tag):
    if tag == "t":
        return top()
    if tag == "p":
        return proj()
    raise ValueError("bad probe tag")

def mutation_suite():
    src = Path(__file__).read_bytes()
    ck(src.isascii() and 47 not in src and 92 not in src and 13 not in src, "source format")
    pre, post = src.decode("ascii").split("def controls():", 1)
    opts = ["-B", "-S"]
    if sys.flags.optimize:
        opts.append("-O")
    cases = controls()
    with TemporaryDirectory() as td:
        for i, (g, a, b) in enumerate(cases):
            ck(pre.count(a) == 1, "ambiguous mutation " + str(i))
            m = pre.replace(a, b) + "def controls():" + post
            dest = Path(td).joinpath("physical" + str(i) + ".py")
            dest.write_bytes(m.encode("ascii"))
            ck(dest.read_bytes() != src, "missing physical mutation")
            sub = subprocess.run(
                [sys.executable] + opts + [str(dest), "probe", g],
                capture_output=True,
                timeout=35,
            )
            ck(
                sub.returncode == 1 and b"ValueError:" in sub.stderr and not sub.stdout,
                "surviving mutation " + str(i),
            )
    return len(cases)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == "probe":
        tests(sys.argv[2])
        return
    ck(len(sys.argv) == 1, "arguments")
    t_res = top()
    p_res = proj()
    muts = mutation_suite()
    print("JIN_2612_38458_PASS", t_res, p_res, "mutations", muts)

if __name__ == "__main__":
    main()
