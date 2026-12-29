"""Independent integral verifier. Optional --tex compares the archived TeX itself."""
import hashlib
import itertools
import math
from functools import lru_cache
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
memo = lru_cache(None)
C = range(1, 6)
X = ()
BAD = 73


def ck(ok, tag):
    if not ok:
        print("FAIL:", tag)
        raise SystemExit(BAD)


# TeX source order, independent L/M/R notation (outer, child position, inner).
BREMNER = """
+2L4 -4R2
+2L5 -5R2
+3L4 -4R3
+3L5 -5R3
+1L1 +1L2 -1M5
+3M1 +3M2 -3R5
+4L1 +4L2 -4M5
+1L1 +1L4 -4R1
+2M4 +2M5 -3R1
+5L4 +5L5 -4M1
+5L4 +4M2 -4R5
+1M3 -1R1 -1R4
+2M3 -2R1 -2R4
+5L3 -5M1 -5M4
+2L1 -1R1 -1R2
+2L3 -2M4 -3R2
+2M1 -3R2 -3R3
+5L1 -4M2 -4M3
+1M2 -1R2 -1R3 -1R5
+2L2 -2M5 -2R1 -2R2
+2M2 -2R2 -2R3 -2R5
+3L3 -3M1 -3M4 -3R3
+3M3 +3M4 +3M5 -3R4
+4L3 +4L4 +4L5 -4M4
+4L1 +4L4 +4M3 -4R4
+5L2 -5M2 -5M3 -5M5
+5L5 +5M1 +5M2 -5R5
+1L2 +1L3 +1L5 -5R1
+1M4 +1M5 -4R1 -5R1
+3L1 -1M2 +1R2 -1R4
+1M1 -4R2 -5R2 -4R3 -5R3
+3L2 -2M2 -3M2 +3M4 +2R2 -2R4 -3R4
+4L2 +5L2 -4L4 -5M2 +4M4 +5M4 -5R4
"""

APPENDIX = """
114 : -111 +431
115 : -112 -113 +531
121 : +432 +433 +532 +533
122 : +132 +133 +135
123 : +131 +134
124 : -111 -112 +431 +531
125 : +111 +112
211 : +131 +132
213 : -212 +231 +232 +331 +332
214 : +432
215 : +532
221 : +332 +333
222 : +232 +233 +235
223 : +231 +234
224 : -212 +231 +232 +331
225 : +212 -231 -232
311 : +133 +134 +135
313 : +233 +234 +235 -312 +333 +334 +335
314 : +433
315 : +533
321 : -322 +335
324 : +233 +234 +235 -312 +322 +334
325 : -233 -234 -235 +312 -322 -323
421 : -411 -412 -413 -414 -415 +434 +435 -511 -512 -513 +534 +535
422 : +411 +414 -434 +511
423 : -411 -414 +434
424 : +413 +414 +415
425 : +411 +412
514 : -411 -414 +434 +435 -511
515 : -412 -413 -415 -512 -513 +534 +535
521 : +412 +413 +415 +512 +513 -522 -534
524 : -412 -413 -415 -512 +522 +534
525 : +512 -522 -523
"""


def tern(c):
    return (c, X, X, X)


def code(t):
    a, u, v = map(int, t)
    c = [X, X, X]
    c[u - 1] = tern(v)
    return (a, *c)


def dectex(archive):
    data = Path(archive).read_bytes()
    digest = "218766dda6c35b9787059c233ed8c24f315f796fd1b7b4b4d1a168546a80a5c1"
    ck(hashlib.sha256(data).hexdigest() == digest, "v2 TeX bytes")
    s = data.decode("utf-8").split(r"\label{maintheorem}")[1].split(r"\end{theorem}")[0]
    ans = []
    for v in s.split("% new sorted relation ")[1:]:
        row = []
        for l in v.splitlines():
            m = re.fullmatch(r"\s*([+-]?)\s*(\(.+\))_([1-5])[,\.]?\s*", l)
            if not m:
                continue
            sign, form, outer = m.groups()
            n = re.search(r"\(([vwx]),[wxy],[xyz]\)_([1-5])", form)
            start, inn = n.groups()
            row.append((sign or "+") + outer + "LMR"["vwx".index(start)] + inn)
        ans.append(" ".join(row))
    ck(ans == BREMNER.strip().splitlines(), "TeX rows")


def rows():
    original = []
    tails = {}
    for line in BREMNER.strip().splitlines():
        row = {}
        for term in line.split():
            sign, outer, slot, inner = term
            tag = outer + str(1 + "LMR".index(slot)) + inner
            row[tag] = 1 if sign == "+" else -1
        original.append(row)
    for line in APPENDIX.strip().splitlines():
        head, data = line.split(" : ")
        tails[head] = {x[1:]: 1 if x[0] == "+" else -1 for x in data.split()}
    return original, tails


ORIG, TAIL = rows()


def add(m, k, v):
    m[k] = m.get(k, 0) + v
    if not m[k]:
        del m[k]


def scaled_add(m, p, c):
    for k, v in p.items():
        add(m, k, c * v)


@memo
def ts(n):
    if n == 0:
        return (X,)
    return tuple((c, x, y, z) for i in range(n) for j in range(n - i)
                 for x, y, z in itertools.product(ts(i), ts(j), ts(n - 1 - i - j)) for c in C)


@memo
def bs(n):
    if n == 0:
        return (X,)
    return tuple((p, q) for i in range(n) for p in bs(i) for q in bs(n - 1 - i))


@memo
def paths(t):
    if not t:
        return ((0, ()),)
    col = (0, 2, 1, 3, 4, 5)[t[0]]
    return tuple((h - int(i == 2), (col,) + p) for i, x in enumerate(t[1:]) for h, p in paths(x))


@memo
def key(t):
    hp = paths(t)
    return (len(hp), tuple(h for h, p in hp), tuple((len(p), p) for h, p in hp))


@memo
def addr(t):
    if not t:
        return ((),)
    return tuple((i,) + j for i in (1, 2, 3) for j in addr(t[i]))


def at(t, path):
    for i in path:
        t = t[i]
    return t


def put(t, path, s):
    if not path:
        return s
    i = path[0]
    return t[:i] + (put(t[i], path[1:], s),) + t[i + 1:]


def coproduct_test():
    # Exhaust all composites with result arity <= 7, including both unit factors.
    # Test both partial monotonicities via adjacent strict comparisons.
    nc = 0
    for a in range(4):
        tree = sorted(ts(a), key=key)
        ck(len(set(map(key, tree))) == len(tree), "order distinguishes colored trees")
        for b in range(4 - a):
            fixed = sorted(ts(b), key=key)
            for slot in range(2 * a + 1):
                last = None
                for t in tree:
                    inds = [key(put(t, addr(t)[slot], s)) for s in fixed]
                    ck(all(x < y for x, y in zip(inds, inds[1:])), "vary inner")
                    if last is not None:
                        ck(all(x < y for x, y in zip(last, inds)), "vary outer")
                        nc += len(inds)
                    nc += len(inds) - 1
                    last = inds
    return nc


@memo
def prod(a, b, op):
    if op == "*":
        if not a or not b:
            return {a or b: 1}
        r = prod(a, b, "P").copy()
        scaled_add(r, prod(a, b, "S"), 1)
        return r
    if op == "P":
        return {(a[0], t): v for t, v in prod(a[1], b, "*").items()}
    return {(t, b[1]): v for t, v in prod(a, b[0], "*").items()}


def product(u, v, op):
    out = {}
    for a, ca in u.items():
        for b, cb in v.items():
            scaled_add(out, prod(a, b, op), ca * cb)
    return out


@memo
def ev(t):
    if not t:
        return {(X, X): 1}
    c = t[0]
    a, b, d = map(ev, t[1:])
    if c == 1:
        return product(a, product(b, d, "P"), "S")
    if c == 2:
        return product(a, product(b, d, "P"), "P")
    if c == 3:
        return product(a, product(b, d, "S"), "P")
    if c == 4:
        return product(product(a, b, "S"), d, "S")
    return product(product(a, b, "P"), d, "S")


def det(mat):
    # Bareiss, with row swaps; reject any inexact quotient.
    a = [r[:] for r in mat]
    s, prev = 1, 1
    for i in range(len(a) - 1):
        idx = next((j for j in range(i, len(a)) if a[j][i]), None)
        if idx is None:
            return 0
        if idx != i:
            a[idx], a[i] = a[i], a[idx]
            s = -s
        p = a[i][i]
        for j in range(i + 1, len(a)):
            for l in range(i + 1, len(a)):
                num = p * a[j][l] - a[i][l] * a[j][i]
                ck(num % prev == 0, "fraction-free exact")
                a[j][l] = num // prev
        prev = p
    return s * a[-1][-1]


def finite_rows():
    red = []
    for h, u in TAIL.items():
        ck(not set(u).intersection(TAIL), "reduced tails")
        ck(all(key(code(h)) > key(code(x)) for x in u), "strict leading term")
        r = {h: 1}
        scaled_add(r, u, -1)
        red.append(r)
    ck(len(ORIG) == len(red) == 33, "relation count")
    single = {a for t in ts(1) for a in ev(t) if ev(t) == {a: 1}}
    ck(single == set(bs(3)), "ternary generators form integral basis")
    for j, r in enumerate(ORIG + red):
        im = {}
        for x, v in r.items():
            scaled_add(im, ev(code(x)), v)
        ck(not im, "Loday row %d" % (j + 1))
    matrix = [[r.get(h, 0) for h in TAIL] for r in ORIG]
    for row, rr in zip(matrix, ORIG):
        check = {}
        for v, r in zip(row, red):
            scaled_add(check, r, v)
        ck(check == rr, "75-coordinate integral identity")
    d = det(matrix)
    ck(abs(d) == 1, "unimodular original-to-appendix")
    return d


ALLOWED = (("123", "", "12345"), ("2", "", "12345"), ("2", "23", "12345"),
           ("12345", "", "12345"), ("123", "23", "12345"))


def edge_test():
    bad = {str(c) + str(i + 1) + str(j) for c in C for i in range(3) for j in C
           if str(j) not in ALLOWED[c - 1][i]}
    ck(bad == set(TAIL), "edge-table complement")


@memo
def redex(t):
    found = []
    if t:
        for i in (1, 2, 3):
            if not t[i]:
                continue
            h = "%d%d%d" % (t[0], i, t[i][0])
            if h in TAIL:
                found.append(((), i, h))
            found.extend(((i,) + p, j, tag) for p, j, tag in redex(t[i]))
    return tuple(found)


def change(t, r):
    path, i, h = r
    u = at(t, path)
    boundary = u[1:i] + u[i][1:] + u[i + 1:]
    im = {}
    for x, v in TAIL[h].items():
        a, s, b = map(int, x)
        z = (b,) + boundary[s - 1:s + 2]
        out = (a,) + boundary[:s - 1] + (z,) + boundary[s + 2:]
        add(im, put(t, path, out), v)
    return im


@memo
def nf(t):
    if not redex(t):
        return {t: 1}
    w = change(t, redex(t)[0])
    ck(all(key(x) < key(t) for x in w), "rewrite descends in context")
    return reduce_sum(w)


def reduce_sum(w):
    res = {}
    for x, c in w.items():
        scaled_add(res, nf(x), c)
    return res


def diamond():
    counts = [0, 0, 0]
    fork = 0
    digest = hashlib.sha256()
    for t in ts(3):
        occurrences = redex(t)
        counts[len(occurrences)] += 1
        if len(occurrences) == 2:
            u, v = occurrences
            fork += int(u[0] == v[0])
            a = reduce_sum(change(t, u))
            b = reduce_sum(change(t, v))
            ck(a == b, "critical fork joins")
            digest.update(repr((t, sorted(a.items()))).encode("ascii") + b"\n")
    ck(counts == [429, 822, 249], "complete redex census")
    return counts, fork, digest.hexdigest()


def counts():
    # Direct polynomial grammar (root and three independently sized children).
    state = [[0] * 5]
    for k in range(1, 11):
        row = []
        for outer in ALLOWED:
            val = 0
            for i in range(k):
                for j in range(k - i):
                    p = 1
                    for n, allowed in zip((i, j, k - 1 - i - j), outer):
                        p *= 1 if n == 0 else sum(state[n][int(c) - 1] for c in allowed)
                    val += p
            row.append(val)
        state.append(row)
        n = 2 * k + 1
        ck(sum(row) == math.comb(2 * n, n) // (n + 1), "grammar Catalan")
    for k in range(5):
        found = [t for t in ts(k) if not redex(t)]
        actual = [sum(1 for t in found if t and t[0] == c) for c in C]
        ck(actual == state[k] and (k != 0 or found == [X]), "brute force vs root grammar")
    return [1] + [sum(v) for v in state[1:5]]


def unit_rank(k):
    # Unit Gaussian elimination on the actual images, not a modular rank.
    order = {t: i for i, t in enumerate(bs(2 * k + 1))}
    piv = {}
    for t in ts(k):
        if redex(t):
            continue
        v = {order[b]: c for b, c in ev(t).items()}
        while v:
            j = min(v)
            d = v[j]
            if j not in piv:
                ck(abs(d) == 1, "integral evaluation pivot")
                piv[j] = {l: c * d for l, c in v.items()}
                break
            scaled_add(v, piv[j], -d)
    ck(len(piv) == len(order), "evaluation onto every binary basis vector")
    return len(piv)


@memo
def digit(word):
    v = 1
    for d in word:
        v = (v << 3) + d
    return v


def packed(t):
    hp = paths(t)
    h, w = 0, 0
    for y, p in hp:
        h = (h << 4) + y
        w = (w << 24) + digit(p)
    return (h << (24 * len(hp))) + w


def comp_grid():
    # Exact radix encoding: h in [-6,0], word length <=6, symbols 1..5 in base 8.
    # Each new route concatenates the leaf prefix and the inserted-tree suffix.
    # A + B + x*Y equals the packed key of the REAL graft, not a rank estimate.
    total = 0
    witnesses = 0
    for a, b in itertools.product((2, 3), repeat=2):
        outer = sorted(ts(a), key=key)
        inner = sorted(ts(b), key=key)
        n, m = 2 * a + 1, 2 * b + 1
        length = n + m - 1
        H = [1 << (24 * length + 4 * (length - 1 - i)) for i in range(length)]
        W = [1 << (24 * (length - 1 - i)) for i in range(length)]
        for i in range(n):
            fixed = []
            for t in inner:
                v = sum(h * H[i + j] for j, (h, p) in enumerate(paths(t)))
                y = 0
                for j, (_, p) in enumerate(paths(t)):
                    pow8 = 1 << (3 * len(p))
                    v += (digit(p) - pow8) * W[i + j]
                    y += pow8 * W[i + j]
                fixed.append((v, y))
            last = None
            for row, t in enumerate(outer):
                off = 0
                for j, (h, p) in enumerate(paths(t)):
                    if j == i:
                        off += h * sum(H[i:i + m])
                        x = digit(p)
                    else:
                        k = j if j < i else j + m - 1
                        off += h * H[k] + digit(p) * W[k]
                data = [off + v + x * y for v, y in fixed]
                ck(all(p < q for p, q in zip(data, data[1:])), "all fixed-outers grid")
                if last is not None:
                    ck(all(p < q for p, q in zip(last, data)), "all fixed-inners grid")
                # Reconstruct real grafts at both boundaries and a varying interior position.
                for j in {0, len(inner) - 1, row % len(inner)}:
                    actual = put(t, addr(t)[i], inner[j])
                    ck(data[j] == packed(actual), "graft agrees with compact route arithmetic")
                    witnesses += 1
                total += len(data)
                last = data
    return total, witnesses


def loday_identities():
    leaves = bs(1) + bs(2) + bs(3)
    for a, b, c in itertools.product(leaves, repeat=3):
        aa, bb, cc = {a: 1}, {b: 1}, {c: 1}
        for i, j, k, l in (("S", "P", "P", "S"), ("P", "P", "*", "P"), ("*", "S", "S", "S")):
            lhs = product(product(aa, bb, i), cc, j)
            rhs = product(aa, product(bb, cc, k), l)
            ck(lhs == rhs, "three dendriform identities on all small binary triples")
    return len(leaves) ** 3 * 3


def peel(t, color):
    w = []
    while t and t[0] == color:
        w.append(t[3])
        t = t[1]
    return w, t


def hword(t):
    seq = []
    while t and t[0] == 3:
        z, q = peel(t[1], 2)
        ck(not q, "B ends at leaf")
        seq += [(0, v) for v in z] + [(1, t[3])]
        t = t[2]
    z, q = peel(t, 2)
    ck(not q, "H ends at B")
    return seq + [(0, v) for v in z]


@memo
def binary_image(t):
    w, t = peel(t, 4)
    cut = bool(t and t[0] == 5)
    j = t[1] if cut else t
    a, h = peel(j, 1)
    left = hword(h)
    right = [(0, v) for v in a]
    if cut:
        right += [(1, t[3])] + hword(t[2])

    def even(word):
        q = X
        for side, v in reversed(word):
            odd = binary_image(v)
            q = (q, odd) if side else (odd, q)
        return q
    r = (even(left), even(right))
    for v in reversed(w):
        r = (r, binary_image(v))
    return r


def bijection():
    for k in range(5):
        image = {binary_image(t) for t in ts(k) if not redex(t)}
        ck(image == set(bs(2 * k + 1)), "token bijection covers every binary tree")


def prolong():
    # Independently generate the appendix's optional arity-7/9 prolongation rows.
    # Integer sparse row reduction uses the natural tuple order of colored trees.
    polys = [tuple(sorted((code(tag), c) for tag, c in r.items())) for r in ORIG]
    numbers = []
    for ar, goal in ((5, (1320, 1071)), (7, (45375, 29513))):
        generated = set()
        for row in polys:
            for g in ts(1):
                for i in range(ar):
                    v = ((put(t, addr(t)[i], g), c) for t, c in row)
                    generated.add(tuple(sorted(v)))
                for i in range(1, 4):
                    v = ((put(g, (i,), t), c) for t, c in row)
                    generated.add(tuple(sorted(v)))
        # Largest pivot w.r.t. admissible order; sparsity in indexed columns.
        order = {t: i for i, t in enumerate(sorted(ts((ar + 1) // 2), key=key))}
        piv = {}
        for row in sorted(generated):
            v = {order[t]: c for t, c in row}
            while v:
                j = max(v)
                d = v[j]
                if j not in piv:
                    ck(abs(d) == 1, "prolongation integral pivot")
                    piv[j] = {s: x * d for s, x in v.items()}
                    break
                scaled_add(v, piv[j], -d)
        numbers.append((len(generated), len(piv)))
        ck(numbers[-1] == goal, "independent prolongation count/rank")
        polys = generated
    return numbers


def nongeneric_star():
    colors = (0, 1)
    edges = set(itertools.product(colors, colors, colors))
    count = 0
    for drop in itertools.combinations(sorted(edges), 3):
        allow = edges.difference(drop)
        hit = any(all(any((c, side, x) in allow for x in colors) for side in colors)
                  and any((p, side, c) in allow for p in colors for side in colors) for c in colors)
        ck(hit, "unblocked four-vertex star")
        count += 1
    return count


def echelon():
    order = {str(a) + str(j) + str(h): key(code(str(a) + str(j) + str(h)))
             for a in C for j in (1, 2, 3) for h in C}
    piv = {}
    signs = []
    for r in ORIG:
        v = dict(r)
        while v:
            h = max(v, key=order.get)
            c = v[h]
            if h not in piv:
                ck(abs(c) == 1, "echelon pivot integral")
                piv[h] = {k: x * c for k, x in v.items()}
                signs.append(c)
                break
            scaled_add(v, piv[h], -c)
    ck(set(piv) == set(TAIL), "original-derived leading set")
    for h in sorted(piv, key=order.get):
        r = piv[h]
        for k in tuple(r):
            if k != h and k in piv:
                scaled_add(r, piv[k], -r[k])
        ref = {h: 1}
        scaled_add(ref, TAIL[h], -1)
        ck(ref == r, "original reduction reproduces all appendix coefficients")
    return signs.count(1), signs.count(-1)


def verify():
    d = finite_rows()
    ck(d == 1, "signed transition determinant")
    signs = echelon()
    edge_test()
    ids = loday_identities()
    small = coproduct_test()
    hits, forks, digest = diamond()
    count = counts()
    ranks = [unit_rank(k) for k in range(1, 5)]
    bijection()
    stars = nongeneric_star()
    prolongations = prolong()
    grid, rebuilt = comp_grid()
    print("PASS integral blind referee; original 33 + reduced 33 Loday zeros; determinant", d)
    print("original input-order unit pivots (+,-)", signs)
    print("arities 1,3,5,7,9 total trees", [len(ts(k)) for k in range(5)], "normal", count)
    print("integral unit evaluation pivots", ranks, "dendriform identities", ids)
    print("arity-7 edge count", hits, "fork", forks, "chain", 249 - forks, "overlap SHA256", digest)
    print("prolongations (distinct, integral unit rank)", prolongations)
    print("order comparisons through arity 7", small, "arity 5/7 composition grid", grid, "raw witnesses", rebuilt)
    print("grammar through weight 10; explicit bijection through 9; forbidden binary-edge triples", stars)


# Physical faults: the find/replace scripts edit only the earlier mathematical lines.
def mutants(source):
    lines = source.splitlines(keepends=True)
    top = next(i for i, l in enumerate(lines) if l.startswith("# Physical faults"))

    def chan(i, new, why):
        out = list(lines)
        out[i] = new + "\n"
        ck(out[i] != lines[i], "source line changed")
        return "".join(out), why

    for i, l in enumerate(BREMNER.strip().splitlines()):
        q = lines.index(l + "\n")
        yield chan(q, "-" + l[1:], "Loday row %d" % (i + 1))
    for i, l in enumerate(APPENDIX.strip().splitlines()):
        q = lines.index(l + "\n")
        h, rest = l.split(" : ")
        flipped = ("-" if rest[0] == "+" else "+") + rest[1:]
        yield chan(q, h + " : " + flipped, "Loday row %d" % (i + 34))

    changes = [
        ("h - int(i == 2)", "h + int(i == 2)", "strict leading term"),
        ("(0, 2, 1, 3, 4, 5)", "(0, 1, 2, 3, 4, 5)", "strict leading term"),
        ('prod(a, b, "S"), 1)', 'prod(a, b, "S"), -1)', "Loday row"),
        ('return product(a, product(b, d, "S"), "P")', 'return product(a, product(b, d, "P"), "P")',
         "ternary generators"),
        ('("2", "23", "12345")', '("2", "3", "12345")', "edge-table complement"),
        ("return s * a[-1][-1]", "return -s * a[-1][-1]", "signed transition determinant"),
        ("put(t, path, out), v)", 'put(t, path, out), -v if h == "121" else v)', "critical fork joins"),
        ("val += p", "val += 2 * p", "grammar Catalan"),
        ("right += [(1, t[3])]", "right += [(0, t[3])]", "token bijection"),
        ("boundary = u[1:i] + u[i][1:]", "boundary = u[1:i] + tuple(reversed(u[i][1:]))", "rewrite descends"),
    ]
    for old, new, why in changes:
        ii = [i for i in range(top) if old in lines[i]]
        ck(len(ii) == 1, "unique physical source target: " + old)
        q = ii[0]
        yield chan(q, lines[q].rstrip("\n").replace(old, new), why)


def mutation_run():
    src = Path(__file__).read_bytes().decode("ascii")
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    fingerprint = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    recorded = set()
    with tempfile.TemporaryDirectory(prefix="blind_dendr_") as td:
        for n, (variant, why) in enumerate(mutants(src)):
            ident = hashlib.sha256(variant.encode("ascii")).hexdigest()
            ck(ident not in recorded, "distinct mutant bytes")
            recorded.add(ident)
            fp = Path(td).joinpath("fault_%02d.py" % (n + 1))
            fp.write_bytes(variant.encode("ascii"))
            out = subprocess.run([sys.executable, *flags, str(fp), "--child", fingerprint],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
            msg = out.stdout.decode("utf-8")
            ck(out.returncode == BAD and out.stderr == b"" and msg.startswith("FAIL: " + why),
               "mutant %d unexpected result %d %s %s" % (n + 1, out.returncode, msg[:160], out.stderr[:200]))
    ck(len(recorded) >= 25, "mutation threshold")
    print("PASS physical single-line mathematical faults %d/%d killed; exit 73; empty stderr" %
          (len(recorded), len(recorded)))


def main():
    if sys.argv[1:2] == ["--child"]:
        got = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if got != sys.argv[2]:
            raise SystemExit(74)
    elif sys.argv[1:] == ["--mutate"]:
        mutation_run()
        return
    elif sys.argv[1:2] == ["--tex"] and len(sys.argv) == 3:
        dectex(sys.argv[2])
    elif sys.argv[1:]:
        raise SystemExit(2)
    verify()


if __name__ == "__main__":
    main()
