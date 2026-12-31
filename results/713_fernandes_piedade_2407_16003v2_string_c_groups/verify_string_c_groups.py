"""Exact permutation/coset checks for the Fernandes--Piedade tables, independent of the kernel proof."""
import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, msg):
    if not ok:
        raise ValueError("FAIL: " + msg)


def one(n):
    return bytes(range(n))


def mul(p, q):
    return q.translate(p.ljust(256, b"\0"))


def inv(p):
    a = bytearray(len(p))
    for i, j in enumerate(p):
        a[j] = i
    return bytes(a)


def step(n, pairs):
    p = bytearray(range(n))
    for a, b in pairs:
        need(a != b and p[a] == a and p[b] == b, "not a matching")
        p[a], p[b] = b, a
    return bytes(p)


class Chain:
    """Exact deterministic Schreier-Sims closure; transversals map the base point to the key."""
    def __init__(self, n, gens):
        self.n = n
        self.e = one(n)
        strong = set(gens) - {self.e}
        while True:
            levels = []
            moves = sorted(strong)
            for i in range(n):
                tab = {i: self.e}
                todo = [i]
                for x in todo:
                    for g in moves:
                        y = g[x]
                        if y not in tab:
                            tab[y] = mul(g, tab[x])
                            todo.append(y)
                levels.append((tab, {x: inv(v) for x, v in tab.items()}, moves))
                moves = [g for g in moves if g[i] == i]
            self.levels = levels
            extra = self.schreier()
            if extra is None:
                break
            need(extra not in strong, "nonprogressing stabilizer chain")
            strong.add(extra)
        self.order = 1
        for tab, _, _ in self.levels:
            self.order *= len(tab)

    def sift(self, g, k=0):
        for i in range(k, self.n):
            h = self.levels[i][1].get(g[i])
            if h is None:
                return g
            if g[i] != i:
                g = mul(h, g)
        return g

    def schreier(self):
        for i, (tab, ti, moves) in enumerate(self.levels):
            for x, v in tab.items():
                for g in moves:
                    s = mul(ti[g[x]], mul(g, v))
                    if s != self.e:
                        s = self.sift(s, i + 1)
                        if s != self.e:
                            return s
        return None

    def coset(self, g):
        # Lexicographically least representative of gH (right multiplication by H).
        for i, (tab, _, _) in enumerate(self.levels):
            if len(tab) > 1:
                key = min(tab, key=g.__getitem__)
                if key != i:
                    g = mul(g, tab[key])
        return g


def horizontal(m, labels):
    h = {}
    for a, k in enumerate(labels):
        h.setdefault(k, []).append(a)
    return h


def diagram(row, m, p=0):
    # Column 0..m-1 with points a and m+a. p is the paper's i or x.
    n = 2 * m
    if row in range(1, 13):
        f = (row - 1) % 6 + 1
        twist = row > 6
        r = m + (f in (1, 2))
        w = 1 if f in (1, 3, 5) else r - 1
        if f == 1:
            lab = list(range(2, r))
            v = set(range(1, m))
        elif f == 2:
            lab = list(range(1, r - 1))
            v = set(range(m - 1))
        elif f == 3:
            lab = [3, 2, 3] + list(range(4, r))
            v = {0, 1}
        elif f == 4:
            lab = [2, 1, 2] + list(range(3, r - 1))
            v = set(range(m - 1))
        elif f == 5:
            lab = list(range(2, r)) + [r - 2]
            v = set(range(1, m))
        else:
            lab = list(range(1, r - 1)) + [r - 3]
            v = {m - 2, m - 1}
        need(len(lab) == m - 1, "wrong path")
        hs = horizontal(m, lab)
        vs = {0: set(range(m)), w: v}
        for k, edges in hs.items():
            if twist and len(edges) == 1:
                a = edges[0]
                vs[k] = set(range(m)) - {a, a + 1}
    elif row < 31:
        r = m
        hs = horizontal(m, range(1, m))
        first = row in (13, 15, 18, 20, 21, 23)
        if row <= 24:
            vs = {0: {0} if first else set(range(1, m))}
        else:
            vs = {0: set(range(m))}
        for k in range(1, m):
            marked = (row in (15, 16, 26, 28, 30) or (row in (17, 18) and k <= p)
                      or (row in (19, 20) and k > p) or (row in (21, 22) and k == 1)
                      or (row in (23, 24) and k == m - 1))
            outside = set(range(m)) - {k - 1, k}
            vs[k] = outside if marked else set()
            if row in (25, 26, 27, 28) and k == p + 1:
                mask = set(range(p)) if row in (25, 26) else set(range(p + 2, m))
                vs[k] = vs[k] ^ mask
    else:
        # Two rows are the two blocks; m is the number of columns, not the paper's block count.
        r = m
        t = 0 if row == 31 else p
        gs = []
        labels = [j for j in range(r) if j != t]
        for k in range(r):
            if k == t:
                pairs = [(a, m + a) for a in range(m)]
            else:
                a = labels.index(k)
                copies = [0, m]
                if row == 31 and k == 1:
                    copies = [m]
                if row == 32 and k == t - 1:
                    copies = [0]
                if row == 32 and k == t + 1:
                    copies = [m]
                pairs = [(b + a, b + a + 1) for b in copies]
            gs.append(step(n, pairs))
        return tuple(gs)
    gs = []
    for k in range(r):
        ps = [(a, a + 1) for a in hs.get(k, [])]
        pairs = ps + [(a + m, b + m) for a, b in ps]
        pairs += [(a, a + m) for a in sorted(vs.get(k, set()))]
        gs.append(step(n, pairs))
    return tuple(gs)


def parameters(row, m):
    if row in (17, 18):
        return range(2, m - 1)
    if row in (19, 20):
        return range(1, m - 2)
    if row in (25, 26):
        return range(2, m - 2, 2)
    if row in (27, 28):
        return range(1, m - 2, 2)
    if row == 32:
        return range(1, m - 1)
    return [0]


def intersection(gs, hs, small, other, mid):
    todo = [mid.e]
    seen = set(todo)
    for g in todo:
        if g != mid.e and other.sift(g) == mid.e:
            return False, len(todo)
        for s in gs:
            v = mid.coset(mul(s, g))
            if v not in seen:
                seen.add(v)
                todo.append(v)
    need(len(todo) * mid.order == small.order, "coset count")
    return True, len(todo)


def test(row, m, p, gs):
    n, r = 2 * m, len(gs)
    e = one(n)
    reach = [0]
    for x in reach:
        for g in gs:
            if g[x] not in reach:
                reach.append(g[x])
    need(len(reach) == n, "not transitive")
    for k, g in enumerate(gs):
        need(sorted(g) == list(e) and mul(g, g) == e and g != e, "not a proper involution")
        for h in gs[k + 2:]:
            need(mul(g, h) == mul(h, g), "not string")
        if row <= 28:
            for j in range(m):
                need(g[j] % m == g[j + m] % m, "pair block")
        else:
            delta = int(row == 30)
            block = [a + m * (delta * (a % 2)) for a in range(m)]
            need(len({(g[a] // m) ^ (delta * ((g[a] % m) % 2)) for a in block}) == 1, "layer block")
    spans = {(): Chain(n, [])}
    pairs = 0
    cosets = 0
    for k in range(1, r + 1):
        for i in range(r + 1 - k):
            seg = gs[i:i + k]
            spans[seg] = Chain(n, seg)
            if k == 1:
                continue
            a, b, c = seg[:-1], seg[1:], seg[1:-1]
            if spans[a].order > spans[b].order:
                a, b = b, a
            ok, cnt = intersection(a, b, spans[a], spans[b], spans[c])
            need(ok, "IP failure row %d degree %d parameter %d interval %d:%d" % (row, n, p, i, k))
            pairs += 1
            cosets += cnt
    return pairs, cosets, spans[gs].order


def cases():
    for row in range(1, 33):
        odd = row <= 12 or row in (25, 26, 27, 28)
        for m in (7, 9 if odd else 8):
            for p in parameters(row, m):
                yield row, m, p


def binrank(vs):
    piv = {}
    for v in vs:
        while v:
            k = v.bit_length()
            if k not in piv:
                piv[k] = v
                break
            v ^= piv[k]
    return len(piv)


def column_orbit(qs, j):
    reached = [j]
    for x in reached:
        for q in qs:
            if q[x] not in reached:
                reached.append(q[x])
    return sorted(reached)


def orbit_masks(qs, b, m):
    reached = [b]
    for v in reached:
        for q in qs:
            w = sum(1 << q[j] for j in range(m) if v & (1 << j))
            if w not in reached:
                reached.append(w)
    return reached


def predict(row, m, p, gs, ids):
    z = (1 << m) - 1
    qs = [bytes(g[a] % m for a in range(m)) for g in gs]
    q = [qs[k] for k in ids if qs[k] != one(m)]
    quo = Chain(m, q).order
    vs = []
    if row <= 12:
        f = (row - 1) % 6 + 1
        w = 1 if f in (1, 3, 5) else len(gs) - 1
        if 0 in ids:
            vs.append(z)
        if w in ids:
            end_pair = (3 << (m - 2)) if f == 6 else 3
            j = 0 if f in (1, 5) else m - 1
            v = end_pair if f in (3, 6) else z ^ (1 << j)
            vs.extend(orbit_masks(q, v, m))
    elif row <= 24:
        if 0 in ids:
            d = row not in (13, 15, 18, 20, 21, 23)
            vs.extend((1 << j) ^ (z if d else 0) for j in column_orbit(q, 0))
        h = p if 17 <= row <= 20 else (1 if row in (21, 22) else m - 2)
        if row >= 17 and h in ids and h + 1 in ids:
            vs.append(z)
    else:
        if 0 in ids:
            vs.append(z)
        h = p + 1
        v = (1 << p) - 1 if row in (25, 26) else z ^ ((1 << (p + 2)) - 1)
        u = v ^ (3 << (h - 1))
        left, right = (h - 1 in ids and h in ids), (h in ids and h + 1 in ids)
        if row in (27, 28):
            left, right = right, left
        if left:
            vs.append(u)
        if right:
            vs.append(v)
        if left and right:
            comp = column_orbit(q, h - 1)
            vs.extend((1 << comp[0]) ^ (1 << j) for j in comp[1:])
    return quo * (1 << binrank(vs))


def kernel_audit():
    total = 0
    for row, m, p in cases():
        if m != 7 or row > 28:
            continue
        gs = diagram(row, m, p)
        for mask in range(1 << len(gs)):
            ids = [i for i in range(len(gs)) if mask & (1 << i)]
            actual = Chain(2 * m, [gs[i] for i in ids]).order
            need(actual == predict(row, m, p, gs, ids), "parabolic kernel formula")
            total += 1
    return total


def transcript():
    enc = hashlib.sha256()
    orders = hashlib.sha256()
    cnt = ptest = ncos = 0
    for row, m, p in cases():
        gs = diagram(row, m, p)
        a, b, order = test(row, m, p, gs)
        cnt += 1
        ptest += a
        ncos += b
        enc.update(bytes([row, m, p]) + b"".join(gs))
        orders.update(("%d:%d:%d:%d:%d:%d\n" % (row, m, p, a, b, order)).encode())
    return cnt, ptest, ncos, enc.hexdigest(), orders.hexdigest()


ENC = "505075e29783f1c99ec0f5763f2f8ac864c06081bac2226d2e3deb1492826663"
ORD = "fa3aedaa4eb5cbe09cf233ed300ab87b314822bd658c83bc9a4eb466bb8463f8"


def micro():
    # An index-preserving degenerate string with independent endpoint groups but failed intersection.
    e = one(4)
    a = step(4, [(0, 1)])
    b = step(4, [(2, 3)])
    c = mul(a, b)
    ab = Chain(4, [a, b])
    mid = Chain(4, [c])
    need(ab.order == 4 and mid.order == 2, "known Klein orders")
    need(ab.sift(b) == e and mid.sift(b) != e, "known containment")
    need(not intersection([a, c], [c, b], ab, ab, mid)[0], "known non-IP string")
    t = step(4, [(1, 2)])
    g = mul(a, t)
    need(mul(g, inv(g)) == e and g == bytes((1, 2, 0, 3)), "orientation")
    s3 = Chain(4, [a, t])
    need(s3.order == 6 and s3.sift(g) == e and s3.sift(b) != e, "known S3")
    need(intersection([a, t], [t, b], s3, Chain(4, [t, b]), Chain(4, [t]))[0], "A3 flag intersection")
    need(s3.coset(e) == e, "identity coset canonical representative")
    for h in (a, t, g):
        need(s3.coset(mul(b, h)) == s3.coset(b), "lexicographic coset")
    sig = hashlib.sha256()
    for row, m, p in cases():
        sig.update(bytes([row, m, p]) + b"".join(diagram(row, m, p)))
    need(sig.hexdigest() == ENC, "diagram transcriptions")


# Replace a short fragment of one selected source line, never a checksum or expected PASS string.
MUT = [
    ("return q.translate", "q.translate(p.", "p.translate(q."),
    ("a[j] = i", "a[j] = i", "a[i] = j"),
    ("self.order *= len(tab)", "*=", "+="),
    ("g = mul(h, g)", "mul(h, g)", "g"),
    ("key = min(tab", "min(", "max("),
    ("if g != mid.e and other", "g != mid.e", "g == mid.e"),
    ("w = 1 if f", "(1, 3, 5)", "(2, 3, 5)"),
    ("r = m + (f", "(1, 2)", "(2,)"),
    ("twist = row > 6", "> 6", "> 7"),
    ("lab = list(range(2, r))", "range(2, r)", "range(1, r)"),
    ("v = set(range(1, m))", "range(1, m)", "range(2, m)"),
    ("lab = list(range(1, r - 1))", "r - 1", "r - 2"),
    ("v = set(range(m - 1))", "m - 1", "m - 2"),
    ("lab = [3, 2, 3]", "[3, 2, 3]", "[2, 3, 2]"),
    ("v = {0, 1}", "{0, 1}", "{0, 2}"),
    ("lab = [2, 1, 2]", "[2, 1, 2]", "[1, 2, 1]"),
    ("+ [r - 2]", "[r - 2]", "[r - 3]"),
    ("+ [r - 3]", "[r - 3]", "[r - 4]"),
    ("v = {m - 2, m - 1}", "m - 2", "m - 3"),
    ("if twist and len(edges)", "== 1", "== 2"),
    ("first = row in", "13, 15,", "14, 15,"),
    ("marked = (row in", "15, 16", "15, 17"),
    ("(17, 18) and k <= p", "k <= p", "k < p"),
    ("(19, 20) and k > p", "k > p", "k >= p"),
    ("(21, 22) and k == 1", "k == 1", "k == 2"),
    ("(23, 24) and k == m - 1", "m - 1", "m - 2"),
    ("(25, 26, 27, 28) and k == p + 1", "p + 1", "p"),
    ("mask = set(range(p))", "range(p)", "range(p + 1)"),
    ("vs[k] = vs[k] ^ mask", "^ mask", "| mask"),
    ("t = 0 if row == 31", "0 if", "1 if"),
    ("if row == 31 and k == 1", "k == 1", "k == 2"),
    ("if row == 32 and k == t - 1", "t - 1", "t - 2"),
    ("if row == 32 and k == t + 1", "t + 1", "t + 2"),
    ("return range(2, m - 1)", "m - 1", "m - 2"),
    ("return range(1, m - 2)", "m - 2", "m - 3"),
    ("return range(2, m - 2, 2)", "m - 2", "m - 3"),
    ("return range(1, m - 2, 2)", "m - 2", "m - 4"),
    ("return range(1, m - 1)", "m - 1", "m - 2"),
]


def mutate():
    src = pathlib.Path(__file__).read_bytes()
    need(src.isascii() and b"\r" not in src, "encoding")
    need(max(len(line) for line in src.splitlines()) <= 115, "line width")
    nodes = list(ast.walk(ast.parse(src)))
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes), "forbidden syntax")
    has_flt = any(isinstance(n, ast.Constant) and type(n.value).__name__ == "float" for n in nodes)
    need(not has_flt, "float literal")
    code, tail = src.split(b"# Replace a short fragment", 1)
    lines = code.decode("ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as d:
        path = pathlib.Path(d, "mutant.py")
        for anchor, old, new in MUT:
            pos = [i for i, line in enumerate(lines) if anchor in line and old in line]
            need(bool(pos), "missing mutant: " + anchor)
            i = pos[0]
            alt = lines[:]
            alt[i] = alt[i].replace(old, new, 1)
            need(sum(x != y for x, y in zip(alt, lines)) == 1, "physical single-line mutant")
            path.write_bytes("".join(alt).encode("ascii") + b"# Replace a short fragment" + tail)
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run(args + [str(path), "--micro"], capture_output=True, timeout=18)
            ok = run.returncode != 0 and b"ValueError: FAIL:" in run.stderr and b"SyntaxError" not in run.stderr
            need(ok, "surviving mutant: " + anchor)
    print("PASS physical one-line mutants %d/%d" % (len(MUT), len(MUT)))


def main():
    micro()
    if sys.argv[1:] == ["--micro"]:
        return
    if sys.argv[1:] == ["--mutate"]:
        mutate()
        return
    need(not sys.argv[1:], "unknown mode")
    nk = kernel_audit()
    need(nk == 6144, "all signed subsets at degree fourteen")
    cnt, checks, reps, enc, order = transcript()
    need((cnt, checks, reps) == (113, 3056, 13359), "extent")
    need((enc, order) == (ENC, ORD), "full receipt")
    print("PASS 32 diagram families; 113 parameter instances; 3056 endpoint intersections; 13359 cosets")
    print("Signed parabolic kernel orders checked over all label subsets at degree 14: %d" % nk)
    print("Exact Schreier closure, block systems, transitivity, involutions and string relations: PASS")


if __name__ == "__main__":
    main()
