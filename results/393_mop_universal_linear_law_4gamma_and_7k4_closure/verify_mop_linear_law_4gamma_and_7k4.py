"""Integer certificates for domination and packing in a triangulated disk."""
import argparse
import ast
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache


def require(ok, label):
    if not ok:
        raise ValueError(label)


D = ((0, 0), (0, 1), (1, 0), (1, 1), (1, 2), (2, 1), (2, 2))
DE = (2, 1, 1, 1, 1, 1, 0)
PE = (0, 0, 0, 0, 1, 1)
E = (2, DE, PE)


def moves():
    rows = [[] for _ in D]
    for i, (a, b) in enumerate(D):
        for j, (c, d) in enumerate(D):
            if (b == 0) != (c == 0) or min(b, c) == 2:
                continue
            x = min(a, 1 + d)
            y = min(d, 1 + a)
            for t, (p, q) in enumerate(D):
                if x <= p and y <= q:
                    rows[t].append((i, j, int(b == 0)))
    return tuple(rows)


ROWS = moves()


@lru_cache(None)
def dom(l, r):
    v = [min(l[i] + r[j] - h for i, j, h in row) for row in ROWS]
    base = v[6]
    return tuple(z - base for z in v), base


@lru_cache(None)
def pack(l, r):
    # Indices 0,1,2,3 denote thresholds 11,12,21,22.
    b = []
    for i in (0, 1):
        for j in (0, 1):
            b.append(max(l[2*i+1] + r[j], l[2*i] + r[2+j]))
    b[0] = max(b[0], l[5] & r[4])
    shift = b[3]
    z = tuple(k - shift for k in b)
    return z + (int(l[4] and shift == 0), int(r[5] and shift == 0)), shift


def join(l, r):
    d, ds = dom(l[1], r[1])
    p, ps = pack(l[2], r[2])
    return (min(7, l[0] + r[0] - 1), d, p), ds, ps


def normvals(q):
    return q[1][3], max(q[2][0], q[2][4], q[2][5])


def full(l, r):
    n, dl, pl, ql = l
    m, dr, pr, qr = r
    q, ds, ps = join(ql, qr)
    return n + m - 1, dl + dr + ds, pl + pr + ps, q


LEAF = (2, 0, 0, E)


def values(state):
    n, d, p, q = state
    g, r = normvals(q)
    return n, d + g, p + r


def grammar():
    st = {E}
    while True:
        ext = {join(x, y)[0] for x in st for y in st}
        if ext <= st:
            break
        st.update(ext)
        require(len(st) <= 232, "closure overflow")
    states = sorted(st)
    ids = {x: i for i, x in enumerate(states)}
    edges = []
    for i, x in enumerate(states):
        for j, y in enumerate(states):
            q, d, p = join(x, y)
            edges.append((i, j, ids[q], d, p))
    require(Counter(x[0] for x in states) == {2: 1, 3: 1, 4: 2, 5: 4, 6: 8, 7: 216}, "layer census")
    require(len({q[1] for q in states}) == 9 and len({q[2] for q in states}) == 24, "factor census")
    return states, edges


def bound(states, edges, a, b, c):
    w = [(i, j, k, -a + b*p - c*d) for i, j, k, d, p in edges]
    h = [None] * len(states)
    leaf = states.index(E)
    h[leaf] = 2*a
    for step in range(1, 33):
        u = h[:]
        for i, j, k, val in w:
            if h[i] is None or h[j] is None:
                continue
            x = h[i] + h[j] + val
            if u[k] is None or x < u[k]:
                u[k] = x
        if u == h:
            break
        h = u
    else:
        raise ValueError("no fixed point")
    require(None not in h and h[leaf] == 2*a, "finite potential")
    slack = [h[i] + h[j] + v - h[k] for i, j, k, v in w]
    require(min(slack) == 0, "production slack")
    root = [x + b*normvals(q)[1] - c*normvals(q)[0] for x, q in zip(h, states)]
    cell = [min(x for x, q in zip(root, states) if q[0] == n) for n in range(3, 8)]
    wanted = [0, 1, 2, -1, 0] if a else [1, 1, 1, 0, 1]
    require(cell == wanted, "root bounds")
    bad = [q for x, q in zip(root, states) if q[0] >= 3 and x < (0 if a else 1)]
    require(len(bad) == 2 and all(q[0] == 6 for q in bad), "exceptional states")
    return h, root, slack, step


@lru_cache(None)
def triangulations(n):
    if n == 2:
        return ((LEAF, ((0, 1),)),)
    ans = []
    for w in range(1, n-1):
        for l, le in triangulations(w+1):
            for r, re in triangulations(n-w):
                shifted = tuple((a+w, b+w) for a, b in re)
                ans.append((full(l, r), le + shifted + ((0, n-1),)))
    return tuple(ans)


def closed(n, ed):
    adj = [1 << i for i in range(n)]
    for a, b in ed:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    return adj


def oracle(n, ed):
    adj = closed(n, ed)
    end = 1 << (n-1)
    mask = (1 << n)-1
    cover = [0]*(mask+1)
    cnt = [0]*(mask+1)
    valid = [True]*(mask+1)
    rawd = [[n]*3 for _ in range(3)]
    rawp = [[0]*4 for _ in range(4)]
    for s in range(mask+1):
        if s:
            bit = s & -s
            h = s ^ bit
            v = bit.bit_length()-1
            cover[s] = cover[h] | adj[v]
            cnt[s] = cnt[h]+1
            valid[s] = valid[h] and not (adj[v] & cover[h])
        if (cover[s] | 1 | end) == mask:
            a = 0 if s & 1 else 1 if cover[s] & 1 else 2
            b = 0 if s & end else 1 if cover[s] & end else 2
            rawd[a][b] = min(rawd[a][b], cnt[s])
        if valid[s] and not (s & (1 | end)):
            a = 1 if s & adj[0] else 2 if cover[s] & adj[0] else 3
            b = 1 if s & adj[-1] else 2 if cover[s] & adj[-1] else 3
            rawp[a][b] = max(rawp[a][b], cnt[s])
    d = tuple(min(rawd[x][y] for x in range(a+1) for y in range(b+1)) for a, b in D)
    p = [max(rawp[x][y] for x in range(a, 4) for y in range(b, 4))
         for a, b in ((1, 1), (1, 2), (2, 1), (2, 2), (3, 2), (2, 3))]
    base = p[3]
    pnorm = tuple(x-base for x in p[:4]) + (int(p[4] == base), int(p[5] == base))
    q = min(n, 7), tuple(x-d[6] for x in d), pnorm
    g = min(cnt[s] for s in range(mask+1) if cover[s] == mask)
    r = max(cnt[s] for s in range(mask+1) if valid[s])
    return (n, d[6], base, q), (n, g, r)


def orbit(n, edges):
    def perm(t, f):
        return tuple(sorted(tuple(sorted(((t+f*a) % n, (t+f*b) % n))) for a, b in edges))
    return min(perm(t, f) for t in range(n) for f in (1, -1))


def census(top):
    cats = [1, 1, 2, 5, 14, 42, 132, 429, 1430, 4862]
    exceptions = Counter()
    orbit_two = set()
    total = 0
    for n in range(2, top+1):
        layer = triangulations(n)
        require(len(layer) == cats[n-2], "Catalan census")
        for state, ed in layer:
            direct, val = oracle(n, ed)
            require(direct == state, "subset profile oracle")
            require(values(state) == val, "subset root oracle")
            _, g, r = val
            if n >= 3 and (n+r < 4*g or 2*r <= g):
                deg = sorted(sum(i in e for e in ed) for i in range(n))
                require(deg == [2, 2, 2, 4, 4, 4] and val == (6, 2, 1), "sun uniqueness")
                exceptions[n] += 1
            if n == 10 and (g, r) == (3, 2):
                orbit_two.add(orbit(n, ed))
            total += n >= 3
    require(top < 6 or exceptions == {6: 2}, "hexagon exceptions")
    if top >= 10:
        print("minimum order, packing two: unlabeled count", len(orbit_two))
    return total


def family(k):
    # Keep the polygon order separate from the undirected edge dictionary.
    cyc = [0, 1, 2]
    edges = {(0, 1), (1, 2), (0, 2)}
    def add(a, b):
        c = len(cyc)
        pos = cyc.index(a)
        if cyc[(pos+1) % c] != b:
            pos = cyc.index(b)
            require(cyc[(pos+1) % c] == a, "ear on boundary")
        cyc.insert(pos+1, c)
        edges.add(tuple(sorted((a, c))))
        edges.add(tuple(sorted((b, c))))
        return c
    hub, old, y = 0, 1, 2
    z = add(hub, y)
    packing = {z}
    dominating = {hub}
    for i in range(1, k):
        link = add(old, hub) if i < k-1 else hub
        p = add(old, link)
        q = add(old, p)
        r = add(p, q)
        s = add(p, r)
        add(p, s)
        v = add(s, r)
        packing.add(v)
        dominating.update((p, s))
        old = link
    n = len(cyc)
    ad = closed(n, edges)
    cov = 0
    for x in packing:
        require(not (cov & ad[x]), "packing witness")
        cov |= ad[x]
    cov = 0
    for x in dominating:
        cov |= ad[x]
    require(cov == (1 << n)-1, "domination witness")
    def parse(i, j):
        if i+1 == j:
            return LEAF
        w = [a for a in range(i+1, j) if (ad[cyc[i]] & ad[cyc[j]]) & (1 << cyc[a])]
        require(len(w) == 1, "unique root triangle")
        return full(parse(i, w[0]), parse(w[0], j))
    got = values(parse(0, n-1))
    require(got == (7*k-4, 2*k-1, k), "family parameters")
    return got


def equality_census(states, edges, slack):
    # Reachable sizes for the grammar of zero-slack productions only.
    leaf = states.index(E)
    reverse = [[] for _ in states]
    zero = set()
    for (i, j, k, _, _), x in zip(edges, slack):
        if x == 0:
            reverse[k].append((i, j))
            zero.add((i, j, k))
    possible = [set() for _ in range(18)]
    possible[2].add(leaf)
    for n in range(3, 18):
        for i, j, k in zero:
            if any(i in possible[t] and j in possible[n+1-t] for t in range(2, n)):
                possible[n].add(k)
    @lru_cache(None)
    def shapes(n, k):
        if k not in possible[n]:
            return ()
        if n == 2:
            return ((LEAF, ((0, 1),)),)
        records = []
        for i, j in reverse[k]:
            for t in range(2, n):
                m = n+1-t
                if i not in possible[t] or j not in possible[m]:
                    continue
                for x, ex in shapes(t, i):
                    for y, ey in shapes(m, j):
                        ed = ex + tuple((a+t-1, b+t-1) for a, b in ey) + ((0, n-1),)
                        records.append((full(x, y), ed))
        return tuple(records)
    _, root, _, _ = bound(states, edges, 1, 1, 4)
    for r, count in ((2, 4), (3, 15)):
        n = 7*r-4
        keys = []
        for k in possible[n]:
            if root[k] == 0:
                keys.extend(ed for st, ed in shapes(n, k) if values(st) == (n, 2*r-1, r))
        types = {orbit(n, ed) for ed in keys}
        require(len(types) == count and len(keys) == {2: 60, 3: 510}[r], "unrooted tight census")
        print("tight labelled/unlabelled at", n, len(keys), len(types))


PAPER = (
"""A    2   8   000011    2   -1
B    3   1   100011   -1    0
C    4   2   110011    0    1
D    4   3   101011    0    1
E    5   2   110011    1    2
F    5   3   101011    1    2
G    5   4   111011    1    2
H    5   5   000000    2    2
I    6   0   211011   -2    0
J    6   2   110011    2    3
K    6   3   101011    2    3
L    6   6   000000    3   -1
M    6   7   000000    3   -1
N    7   0   211000   -2    0
O    7   1   000001    0    1
P    7   1   000010    0    1
Q    7   1   100000    0    1
R    7   2   110000    0    1
S    7   3   101000    0    1
T    7   5   000000    2    2
U    7   6   000001    3    0
V    7   7   000010    3    0
/
A BDHFLKMMSTNPPSSSSTSVOP
B CGLITNQRSONRRSTTTTNRRR
C EIRNRNRRNRNRRNNNNRNRRR
D HLTSOSSTSOSTTSTTTTSTTT
E JNRNRNRRNNNNNNNNNRNRNN
F LTOSOSSTNONTTNOOOOSTTT
G LQRSRSTTNNNUTNOOORSTUT
H LSTSTSTTSTNUTSSSSTSTOT
I RRRNNNNRNNNRRNRRRRNRRR
J NNRNNNNNNNNNNNNNNRNNNN
K TOOSONNTNNNOONOOOOSTOO
L OSTSTNTTSONOOSSSSTSTOO
M OSTSTNVVSONOOSSSSTSVOO
N RRRNNNNRNNNRRNRRRRNRRR
O RTTNONORSONRRSTNNTNRRR
P RTTNONORSONRRSTTNTNRRR
Q RTTNONORSONRRSNNNTNRRR
R RNRNRNRRNRNRRNNNNRNRRR
S TTTSOSSTSOSTTSTTTTSTTT
T USTSTSTTSTNUTSSSSTSTOT
U OSTSTNTTSONOOSSSSTSTOO
V OSTSTNVPSONOOSSSSTSPOO""",
"""A    2   8   000011    0    1
B    3   1   100011   -1    1
C    4   2   110011   -1    1
D    4   3   101011   -1    1
E    5   2   110011   -1    1
F    5   3   101011   -1    1
G    5   4   111011   -1    1
H    5   5   000000    1    1
I    6   0   211011   -2    2
J    6   2   110011   -1    1
K    6   3   101011   -1    1
L    6   6   000000    1    0
M    6   7   000000    1    0
N    7   0   101001   -1    1
O    7   0   110010   -1    1
P    7   0   211000   -1    3
Q    7   0   211011   -2    2
R    7   1   000001    0    2
S    7   1   000010    0    2
T    7   1   100000    0    2
U    7   2   000011    0    2
V    7   2   100001    0    2
W    7   2   110000    0    2
X    7   2   110011   -1    1
Y    7   3   000011    0    2
Z    7   3   100010    0    2
a    7   3   101000    0    2
b    7   3   101011   -1    1
c    7   4   111000    0    2
d    7   5   000000    1    1
e    7   5   100011    0    2
/
A BDHFLKMMadbSSbbQaYZZebXdYZZbXSb
B CGLIdQTOadQOOQbQaOOOXXXdOOOQQOX
C EIWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
D HLdadaaXadaXXQbQaXXXXXXdbbQaQXd
E JQWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
F LddadaaXadaXXQbQaXXXXXXdbbQaQXd
G LTWaWacXPWaXXQQPPXXQXQQWbQQaQXT
H LNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
I WWWPWPPQPWPQQPQPPQQQQQQWQQPPPQW
J XQWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
K dddadaaXadaXXQbQaXXXXXXdbbQaQXd
L RNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
M RNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
N XXXQXQQNQXQNNNNNQNNNNNNXNNNQNNX
O XQQQQQQOPQQOONNNPOOOONNQOOOQNOQ
P QQQPQPPNPQPNNNNNPNNNNNNQNNNPNNQ
Q WWWPWPPQPWPQQPQPPQQQQQQWQQPPPQW
R VNXNXNXXQXNXXNNNQRQQRNNXQQQNNXN
S UNXNXNXSQXNSSNNNQRSQRNNXRQQNNSN
T VNXNXNQQQXNQQNNNQQQQRNNXQQPNNQN
U UNXNXNXSQXNSSNNNQRQQUNNXQQQNNSN
V VNXNXNQQQXNQQNNNQQQQVNNXQQPNNQN
W VNQNQNQQPQNQQNNNPQQPVNNQQPPNNQN
X XQWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
Y ebXbXbbSQXbSSNNNQRSSRNNXYZZbNSb
Z XXXQXQQOQXQOONNNQOOOONNXOOOQNOX
a XXXQXQQNQXQNNNNNQNNNNNNXNNNQNNX
b dddadaaXadaXXQbQaXXXXXXdbbQaQXd
c XQQQQQQNPQQNNNNNPNNNNNNQNNNQNNQ
d RNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
e XbdQdQTOadQOOQbQaOOOXXXdOOOQQOX""",
)


def compact(states, coeff, raw):
    profiles = sorted({q[1] for q in states})
    records, witness = raw.strip().split("\n/\n")
    basis = []
    for line in records.splitlines():
        letter, size, di, p, h, terminal = line.split()
        q = int(size), profiles[int(di)], tuple(map(int, p))
        a, b, c = coeff
        g, r = normvals(q)
        require(int(h)+b*r-c*g == int(terminal), "template terminal")
        require(q[0] < 7 or int(terminal) >= (0 if a else 1), "large terminal")
        basis.append((letter, q, int(h)))
    require(basis[0][1:] == (E, 2*a), "initial template")
    names = {k: (q, h) for k, q, h in basis}
    words = [line.split() for line in witness.splitlines()]
    require(len(words) == len(basis), "template row count")
    for (name, l, lh), (label, word) in zip(basis, words):
        require(label == name and len(word) == len(basis), "template row width")
        for letter, (_, r, rh) in zip(word, basis):
            q, ds, ps = join(l, r)
            z = lh+rh-a+b*ps-c*ds
            target, h = names[letter]
            require(q[0] == target[0], "template order")
            for i in range(7):
                for j in range(6):
                    require(h-c*target[1][i]+b*target[2][j] <= z-c*q[1][i]+b*q[2][j], "template entry")
    print("one-sided templates/large/pairs", len(basis), sum(q[0] == 7 for _, q, _ in basis), len(basis)**2)



def audit(quick=False):
    for n in range(2, 8):
        for st, ed in triangulations(n):
            independent, vals = oracle(n, ed)
            require(independent == st and values(st) == vals, "small boundary controls")
    states, edges = grammar()
    for coeff in ((1, 1, 4), (0, 2, 1)):
        compact(states, coeff, PAPER[0 if coeff[0] else 1])
        h, roots, slack, step = bound(states, edges, *coeff)
        expected = (4377, 11) if coeff[0] else (3504, 9)
        require((slack.count(0), max(slack)) == expected and step == 10, "potential census")
        print("coefficients/height/slack range/tight", coeff, step, (min(slack), max(slack)), slack.count(0))
        if coeff[0]:
            first = slack
    print("states/transitions", len(states), len(edges))
    print("family", [family(k) for k in range(2, 11)])
    if not quick:
        print("labelled polygon subset controls", census(11))
        equality_census(states, edges, first)


# Physical single-site substitutions. Only a mathematical rejection counts.
CHANGES = (
    ("(b == 0) != (c == 0)", "(b == 0) == (c == 0)"),
    ("min(b, c) == 2", "max(b, c) == 2"),
    ("min(a, 1 + d)", "a"),
    ("min(d, 1 + a)", "d"),
    ("x <= p and y <= q", "x <= q and y <= p"),
    ("int(b == 0)))", "int(b == 1)))"),
    ("base = v[6]", "base = v[3]"),
    ("l[2*i+1] + r[j]", "l[2*i] + r[j]"),
    ("l[2*i] + r[2+j]", "l[2*i] + r[j]"),
    ("l[5] & r[4]", "l[5] | r[4]"),
    ("l[5] & r[4]", "l[4] & r[5]"),
    ("shift = b[3]", "shift = b[0]"),
    ("l[4] and shift == 0", "l[4] or shift == 0"),
    ("r[5] and shift == 0", "r[5] or shift == 0"),
    ("min(7, l[0] + r[0] - 1)", "min(6, l[0] + r[0] - 1)"),
    ("return q[1][3],", "return q[1][6],"),
    ("max(q[2][0], q[2][4], q[2][5])", "q[2][0]"),
    ("dl + dr + ds", "dl + dr - ds"),
    ("pl + pr + ps", "pl + pr - ps"),
    ("n + m - 1, dl", "n + m, dl"),
    ("-a + b*p - c*d", "a + b*p - c*d"),
    ("-a + b*p - c*d", "-a - b*p - c*d"),
    ("-a + b*p - c*d", "-a + b*p + c*d"),
    ("x + b*normvals(q)[1]", "x - b*normvals(q)[1]"),
    ("PE = (0, 0, 0, 0, 1, 1)", "PE = (0, 0, 0, 0, 0, 1)"),
    ("DE = (2, 1, 1, 1, 1, 1, 0)", "DE = (2, 1, 1, 0, 1, 1, 0)"),
    ("p = add(old, link)", "p = add(hub, link)"),
    ("h-c*target[1][i]+b*target[2][j] <=", "h-c*target[1][i]+b*target[2][j] <"),
    ("BDHFLKMMSTNPPSSSSTSVOP", "ADHFLKMMSTNPPSSSSTSVOP"),
    ("BDHFLKMMadbSSbbQaYZZebXdYZZbXSb", "BDHFLKMMadbSSbbQaYZZebXdYZZbXSA"),
    ("packing.add(v)", "packing.add(p)"),
    ("dominating.update((p, s))", "dominating.update((r, v))"),
)


def mutants(source):
    front, sep, back = source.partition("# Physical single-site substitutions.")
    require(sep != "", "source split")
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp).joinpath("variant.py")
        for mode in ([], ["-O"]):
            for i, (a, b) in enumerate(CHANGES):
                require(front.count(a) == 1, "single source site " + str(i+1))
                variant = front.replace(a, b) + sep + back
                compile(variant, str(path), "exec")
                path.write_bytes(variant.encode("ascii"))
                args = [sys.executable, "-B", "-S"] + mode + [str(path), "--control"]
                cp = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
                if cp.returncode != 3 or not cp.stderr.startswith(b"mathematical rejection: "):
                    raise ValueError("survivor/unrelated failure %d: %r" % (i+1, cp.stderr[-250:]))
                print("kill", "optimized" if mode else "ordinary", i+1, cp.stderr.decode("ascii").strip())


def style(path):
    data = path.read_bytes()
    src = data.decode("ascii")
    require(b"\r" not in data and data.endswith(b"\n") and not data.startswith(b"#!"), "ASCII LF")
    require(max(map(len, src.splitlines())) <= 115, "line width")
    for x in ast.walk(ast.parse(src)):
        require(not isinstance(x, (ast.Div, ast.Assert)), "forbidden source construct")
        require(not isinstance(x, ast.Constant) or not isinstance(x.value, float), "float literal")
    return src


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mutate", action="store_true")
    ap.add_argument("--control", action="store_true", help=argparse.SUPPRESS)
    opts = ap.parse_args()
    src = style(pathlib.Path(__file__))
    if opts.control:
        try:
            audit(True)
        except ValueError as exc:
            print("mathematical rejection:", exc, file=sys.stderr)
            return 3
        return 0
    audit()
    if opts.mutate:
        mutants(src)
    return 0


if __name__ == "__main__":
    sys.exit(main())

