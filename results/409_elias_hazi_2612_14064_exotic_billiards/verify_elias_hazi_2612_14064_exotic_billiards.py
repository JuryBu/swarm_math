"""Exact affine type A calculations. Use --mutate for independent physical edits."""
from collections import Counter, defaultdict, deque
from functools import lru_cache
from pathlib import Path
from fractions import Fraction
import ast
import base64
import hashlib
import re
import zlib
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def ident(n):
    return tuple(range(1, n + 1))


def at(w, j):
    k, i = divmod(j - 1, len(w))
    return w[i] + len(w) * k


def mul(x, y):
    return tuple(at(x, j) for j in y)


def inv(w):
    n = len(w)
    z = [0] * n
    for i, v in enumerate(w, 1):
        k, j = divmod(v - 1, n)
        z[j] = i - k * n
    return tuple(z)


@lru_cache(None)
def simple(n, s):
    z = list(ident(n))
    if s == 0:
        z[0], z[-1] = 0, n + 1
    else:
        z[s-1], z[s] = z[s], z[s-1]
    return tuple(z)


@lru_cache(None)
def length(w):
    n = len(w)
    return sum(abs((w[j] - w[i]) // n) for i in range(n) for j in range(i+1, n))


def word(n, letters):
    w = ident(n)
    for s in letters:
        w = mul(w, simple(n, s))
    return w


@lru_cache(None)
def desc(w):
    return tuple(s for s in range(len(w)) if at(w, s) > at(w, s+1))


@lru_cache(None)
def minimal(w):
    z = inv(w)
    return all(a < b for a, b in zip(z, z[1:]))


def frob(w, p):
    n = len(w)
    return tuple((v-1) % n + 1 + n*p*((v-1)//n) for v in w)


def unfrob(w, p):
    n = len(w)
    check(all((v-1)//n % p == 0 for v in w), "outside dilation subgroup")
    return tuple((v-1) % n + 1 + n*((v-1)//n//p) for v in w)


def key(w, p):
    return tuple((v-1)//len(w) % p for v in w)


class Recursion:
    """Matrices over the integer group ring; each group element acts monomially."""

    def __init__(self, n, p):
        self.n, self.p = n, p
        e = ident(n)
        self.reps = {key(e, p): e}
        q = deque([e])
        while q:
            u = q.popleft()
            for s in range(n):
                v = mul(u, simple(n, s))
                a = key(v, p)
                if a not in self.reps:
                    self.reps[a] = v
                    q.append(v)
        check(len(self.reps) == p**(n-1), "coset count")
        self.rows = tuple(self.reps.values())

    def split(self, w):
        r = self.reps[key(w, self.p)]
        return unfrob(mul(w, inv(r)), self.p), r

    def matrix(self, w):
        return {r: self.split(mul(r, w)) for r in self.rows}

    def mix(self, a, b):
        return {r: (mul(u, b[t][0]), b[t][1]) for r, (u, t) in a.items()}

    def group_ring(self, coeff):
        rows = {r: Counter() for r in self.rows}
        for w, c in coeff.items():
            for r, entry in self.matrix(w).items():
                rows[r][entry] += c
        return {r: {m: c for m, c in row.items() if c} for r, row in rows.items()}


def qsum(p, powers):
    """Evaluate a sum of monomials in Z[T] modulo the prime cyclotomic polynomial."""
    arr = [0] * p
    for k, c in powers:
        arr[k % p] += c
    return tuple(v - arr[-1] for v in arr[:-1])


def quantum(p, i):
    return qsum(p, ((i-1-2*j, 1) for j in range(i)))


def exotic(w, p):
    n = len(w)
    return tuple(((v-1) % n, qsum(p, [(-2*((v-1)//n), 1)])) for v in w)


def polyadd(dest, w, k, c):
    row = dest.setdefault(w, {})
    row[k] = row.get(k, 0) + c
    if row[k] == 0:
        del row[k]
    if not row:
        del dest[w]


@lru_cache(None)
def kl(w):
    """Antispherical KL column in the standard basis; never the spherical module."""
    check(minimal(w), "non-dominant index")
    if not length(w):
        return {w: {0: 1}}
    n = len(w)
    s = desc(w)[0]
    g = simple(n, s)
    out = {}
    for z, poly in kl(mul(w, g)).items():
        t = mul(z, g)
        if not minimal(t):
            continue
        shift = 1 if length(t) > length(z) else -1
        for k, c in poly.items():
            polyadd(out, t, k, c)
            polyadd(out, z, k + shift, c)
    for z in sorted(list(out), key=length, reverse=True):
        if z == w:
            continue
        # Products by a simple generator introduce at most a constant obstruction.
        row = out.get(z, {})
        check(all(k >= 0 for k in row), "unexpected negative KL obstruction")
        a = row.get(0, 0)
        if a:
            for t, poly in kl(z).items():
                for k, c in poly.items():
                    polyadd(out, t, k, -a*c)
    check(out[w] == {0: 1}, "KL head")
    return out


def coords(w, p):
    """Shifted dot weight w(rho) with affine translations dilated by p, reversed gaps in A2."""
    n = len(w)
    vals = [0]*n
    for i, v in enumerate(w):
        k, j = divmod(v-1, n)
        vals[j] = n-1-i + p*k
    return tuple(vals[j] - vals[j+1] for j in reversed(range(n-1)))


def box(w):
    return tuple(v//len(w) for v in coords(w, len(w)))


@lru_cache(None)
def dom(n, hi):
    e = ident(n)
    seen = {e}
    layer = {e}
    for _ in range(hi):
        layer = {mul(w, simple(n, s)) for w in layer for s in range(n)} - seen
        layer = {w for w in layer if minimal(w)}
        seen.update(layer)
    return tuple(sorted(seen, key=lambda w: (length(w), w)))


def spiral(i):
    return word(3, (j % 3 for j in range(i)))


def cone(mat, column):
    """Coordinates of the ungraded sign projection in the dilated KL/coset basis."""
    blocks = defaultdict(Counter)
    for w, c in column.items():
        for t, poly in kl(w).items():
            y, r = mat.split(t)
            check(minimal(y), "sign block nonminimal")
            blocks[r][y] += c*sum(poly.values())
    ans = {}
    for r, block in blocks.items():
        while any(block.values()):
            y = max((t for t in block if block[t]), key=length)
            c = block[y]
            ans[y, r] = c
            for t, poly in kl(y).items():
                block[t] -= c*sum(poly.values())
        check(not any(block.values()), "missing elimination pivot")
    return ans


def digits(i, p):
    k, r = divmod(i, p)
    if k and r:
        return [i, k*p-r]
    return [i]


def bracket(m):
    return Counter(range(1-m, m, 2))


def rankone(i, p):
    """Independent Laurent expansion by the quantum tensor-product character formula."""
    k, r = divmod(i, p)
    if not k:
        return bracket(i)
    local = bracket(p+r)
    if r:
        local.update(bracket(p-r))
    out = Counter()
    for a in bracket(k):
        for t, c in local.items():
            out[p*a+t] += c
    return out

DIR = ((1, 0), (-1, 1), (0, -1))


def plus(a, d, j=1):
    return a[0] + j*d[0], a[1] + j*d[1]


def onwalls(a, p):
    return tuple(j for j, b in enumerate((a[0], a[1], sum(a))) if b % p == 0)


def wallpoint(a, p):
    return min(a) >= 0 and bool(onwalls(a, p)) and (min(a) > 0 or len(onwalls(a, p)) == 3)


def along(a, p):
    w = set(onwalls(a, p))
    return [d for d in DIR if wallpoint(plus(a, d), p) and w.intersection(onwalls(plus(a, d), p))]


def almost(a, p):
    return any(min(plus(a, d, -1)) >= 0 and len(onwalls(plus(a, d, -1), p)) == 3 for d in DIR)


def reflect(d, h):
    u, v = d
    return ((-u, u+v), (u+v, -v), (-v, -u))[h]


def inside(a, b, t, p, cap):
    if len(onwalls(a, p)) == 3 or almost(a, p):
        return
    starts = [d for d in DIR if not onwalls(plus(a, d), p)]
    check(len(starts) == 2, "launch pair")
    for d in starts:
        x, label, grade, sign = a, b, t, 1
        while label < cap:
            y = plus(x, d)
            hits = onwalls(y, p)
            if not hits:
                x, label = y, label+2
            else:
                check(len(hits) == 1, "interior corner collision")
                d, grade = reflect(d, hits[0]), grade+sign
                sign, label = -sign, label+3
            if label <= cap:
                yield x, label, grade


def balls(p, cap):
    """Truncated corrected multiset after deleting the initial axis; all labels grow strictly."""
    out, merges = Counter(), Counter()
    for k in range(1, cap//(2*p)+1):
        seeds = [((k*p, 0), 2*k*p, 0)]
        while seeds:
            normal = []
            jumps = defaultdict(list)
            for a, b, t in seeds:
                if len(onwalls(a, p)) == 3 or almost(a, p):
                    corner = len(onwalls(a, p)) == 3
                    if not corner:
                        b, t = b+3, t+1
                        if b <= cap:
                            out[a, b, t] += 1
                    for _ in range(p-1 if corner else p-2):
                        dirs = along(a, p)
                        check(len(dirs) == 1, "small step")
                        a, b = plus(a, dirs[0]), b+2
                        if b <= cap:
                            out[a, b, t] += 1
                    b, t = b+3, t+1
                    if b <= cap:
                        normal.append((a, b, t))
                elif b+2*p+1 <= cap:
                    d, = along(a, p)
                    j = 1
                    while len(onwalls(plus(a, d, j), p)) != 3:
                        j += 1
                        check(j < p, "giant failed")
                    c = plus(a, d, j)
                    for h in along(c, p):
                        if h != d:
                            v = plus(c, h, p-1-j)
                            jumps[c].append((v, b+2*p+1, t+1))
            for c, batch in jumps.items():
                freq = Counter(batch)
                shared = [u for u, count in freq.items() if count > 1]
                normal.extend(shared if shared else batch)
                if shared:
                    merges[k, c, shared[0][1], shared[0][2]] = len(shared)
            seeds = normal
            for x in seeds:
                out[x] += 1
                out.update(inside(*x, p, cap))
    return out, merges


def lookup(n):
    boxes = {}
    for w in dom(3, n):
        for s in desc(w):
            b = box(w)
            check((b, s) not in boxes, "box descent overlap")
            boxes[b, s] = w
    return boxes


def candidate(i, labels, boxes):
    x = spiral(i)
    col = {x: {0: 1}}
    if not i:
        return col
    s, = desc(x)
    for (u, b, t), c in labels.items():
        if b not in (i, i-1, i-2):
            continue
        y = boxes[u, s]
        polyadd(col, y, t, c)
        if t:
            polyadd(col, y, -t, c)
    return col


def mass(col):
    return {x: sum(q.values()) for x, q in col.items()}


def star(w, s, t):
    n = len(w)
    pair = {s, t}
    right = pair.intersection(desc(w))
    if len(right) != 1:
        return None
    picks = [mul(w, simple(n, a)) for a in pair]
    picks = [y for y in picks if pair.intersection(desc(y)) == pair-right]
    check(len(picks) == 1, "type three star")
    return picks[0]


def solve_bounds(mat, upper_cols):
    """Couple all coordinate bounds by KL star bijections. Zero deficit is always allowed."""
    parents = {}

    def find(z):
        while z in parents and parents[z] != z:
            parents[z] = parents.get(parents[z], parents[z])
            z = parents[z]
        return z

    caps = {}
    for i, u in enumerate(upper_cols):
        for w, q in u.items():
            caps[i, w] = 0 if w == spiral(i) else sum(q.values())
    for i in range(1, len(upper_cols)-1):
        s, t = (i-1) % 3, i % 3
        for y in upper_cols[i]:
            q = star(y, s, t)
            if q is None or not minimal(q):
                continue
            left, right = (i, y), (i+1, q)
            check(sum(upper_cols[i][y].values()) == sum(upper_cols[i+1].get(q, {}).values()), "upper star")
            l, r = find(left), find(right)
            if l != r:
                parents[r] = l
    bounds = {}
    for z, u in caps.items():
        j = find(z)
        bounds[j] = min(bounds.get(j, u), u)
    equations = []
    cache = {}
    for i, col in enumerate(upper_cols):
        rows = defaultdict(Counter)
        baseline = Counter()
        for w, u in mass(col).items():
            if w not in cache:
                cache[w] = cone(mat, {w: 1})
            for row, c in cache[w].items():
                baseline[row] += u*c
                j = find((i, w))
                if bounds[j]:
                    rows[row][j] += c
        check(min(baseline.values(), default=0) >= 0, "published column outside positive cone")
        equations.extend((baseline[row], b) for row, b in rows.items())
    while True:
        old = sum(bounds.values())
        for hi, row in equations:
            neg = sum(c*bounds[j] for j, c in row.items() if c < 0)
            pos = sum(c*bounds[j] for j, c in row.items() if c > 0)
            for j, c in row.items():
                if c > 0:
                    bounds[j] = min(bounds[j], (hi-neg)//c)
                elif c < 0:
                    bounds[j] = min(bounds[j], pos//(-c))
        if old == sum(bounds.values()):
            break
    return [{w: bounds[find((i, w))] for w in u if bounds[find((i, w))]} for i, u in enumerate(upper_cols)]


def act(w, point, p):
    """Affine action on shifted weights in coordinates of the chosen simple coroots."""
    n = len(w)
    old = [0]
    for a in point:
        old.append(old[-1]+a)
    old.reverse()
    new = [0]*n
    for i, j in enumerate(w):
        k, pos = divmod(j-1, n)
        new[pos] = old[i]+p*k
    return tuple(new[j]-new[j+1] for j in reversed(range(n-1)))


def lift(point, p):
    n = len(point)+1
    den = n+1
    z = tuple(den*a+1 for a in point)
    level = den*p
    x = ident(n)
    while min(z) < 0 or sum(z) > level:
        s = next((n-1-i for i, a in enumerate(z) if a < 0), 0)
        r = simple(n, s)
        z = act(r, z, level)
        x = mul(x, r)
    check(min(z) > 0 and sum(z) < level, "perturbation singular")
    return x


@lru_cache(None)
def tilting(point, p):
    check(min(point) > 0, "strictly dominant shifted weight required")
    n = len(point)+1
    check(n in (2, 3, 4), "rank not supported")
    w = lift(point, p)
    base = act(inv(w), point, p)
    walls = base.count(0)+int(sum(base) == p)
    if n <= 3:
        stab = (1, 2, 6)[walls]
    else:
        on = {0} if sum(base) == p else set()
        on.update(n-1-i for i,k in enumerate(base) if k == 0)
        stab = 1
        # The proper affine A subdiagram is a disjoint union of paths.
        for start in on:
            if (start-1)%n not in on:
                j = 1
                while (start+j-1)%n in on:
                    stab *= j+1
                    j += 1
    out = Counter()
    for y, q in kl(w).items():
        z = act(y, base, p)
        if min(z) > 0:
            out[z] += sum(q.values())
    check(all(c % stab == 0 for c in out.values()), "singular translation multiplicity")
    return {z: c//stab for z, c in out.items()}


def theta2(point, p):
    """Map shifted weights to first-generation multiplicities, INCLUDING the leading term."""
    a = tuple(k//p for k in point)
    r = tuple(k % p for k in point)
    return {tuple(j+p*t for j, t in zip(r, b)): c for b, c in tilting(a, p).items()}


def qmul(a, b):
    return qsum(len(a)+1, ((i+j, a[i]*b[j]) for i in range(len(a)) for j in range(len(b))))


def qmatrix_product(a, b):
    return tuple((a[j][0], qmul(a[j][1], c)) for j, c in b)


def packed(labels):
    rows = ("%d,%d,%d,%d,%d" % (a,b,i,t,c) for ((a,b),i,t),c in sorted(labels.items()))
    return ";".join(rows).encode("ascii")


def frombytes(blob):
    d = Counter()
    for line in blob.split(b";"):
        a, b, i, t, c = (int(k) for k in line.split(b","))
        d[(a,b),i,t] += c
    check(packed(d) == blob, "record round trip")
    return d


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def decode_chart(raw, cap):
    """Decode the specific vector plates identified by their SHA-256; not a general PDF reader."""
    streams = []
    for item in re.finditer(rb"\bstream\r?\n(.*?)\r?\nendstream", raw, re.S):
        try:
            b = zlib.decompress(item.group(1))
        except zlib.error:
            continue
        if b" cm\nBT" in b and b" rg " in b:
            streams.append(b)
    check(len(streams) == 1, "vector content stream")
    data, = streams
    number = rb"(-?[0-9]+(?:\.[0-9]+)?)"
    pair = number + rb" " + number
    tri = pair + rb" m\s+" + pair + rb" l\s+" + pair + rb" l\s+f\b"
    prev = 0
    found = Counter()
    for m in re.finditer(rb"BT\b(.*?)\bET", data, re.S):
        last = list(re.finditer(tri, data[prev:m.start()]))[-1]
        c = [Fraction(v.decode("ascii")) for v in last.groups()]
        sx, sy = sum(c[::2]), sum(c[1::2])
        mu = (sx//510, (170*sy-98*sx)//99960)
        # Allow small printing-coordinate drift; centroids must be far from a cell boundary.
        for v, d in ((sx,510),(170*sy-98*sx,99960)):
            check(d <= 8*(v % d) <= 7*d, "ambiguous cell coordinate")
        text = b"".join(re.findall(rb"\(([^()]*?)\)", m.group(1)))
        text = text.replace(rb"\050", b"(").replace(rb"\051", b")")
        toks = re.findall(rb"(\d+)\(([0-9v+]*)\)", text)
        check(b",".join(b"%s(%s)" % x for x in toks) == text, "unread label")
        for j, polynomial in toks:
            if int(j) > cap:
                continue
            for monomial in polynomial.decode("ascii").split("+"):
                if "v" in monomial:
                    coeff, degree = monomial.split("v")
                    t, k = int(degree or 1), int(coeff or 1)
                else:
                    t, k = 0, int(monomial)
                found[mu,int(j),t] += k
        prev = m.end()
    return found


def local_full(p, cap):
    z, merges = balls(p, cap)
    mat = Recursion(3, p)
    boxes = lookup(cap+1)
    cache = {}
    lowest = 0
    for i in range(cap+1):
        col = mass(candidate(i, z, boxes))
        block = Counter()
        for w, a in col.items():
            if w not in cache:
                cache[w] = cone(mat, {w: 1})
            for t, k in cache[w].items():
                block[t] += a*k
        lowest = min(lowest, min(block.values(), default=0))
        check(lowest >= 0, "submitted candidate FAILS necessary block cone")
    return len(z), len(merges)


def wallrun(p, quick=False):
    cap, last, pdfsha, rawsha, enc = CHARTS[p]
    blob = zlib.decompress(base64.b85decode(enc.encode("ascii")))
    check(digest(blob) == rawsha, "independent data integrity")
    data = frombytes(blob)
    if quick:
        cap = min(cap, 16)
    mat = Recursion(3,p)
    labels, _ = balls(p, cap)
    boxes = lookup(cap+2)
    upp = [candidate(i,data,boxes) for i in range(cap+1)]
    cand = [candidate(i,labels,boxes) for i in range(cap+1)]
    bounds = solve_bounds(mat,upp)
    for i in range(cap+1):
        c, u = mass(cand[i]), mass(upp[i])
        d = Counter(u)
        d.subtract(c)
        check(all(0 <= a <= bounds[i].get(w,0) for w,a in d.items()), "candidate interval")
        for w, poly in cand[i].items():
            check(all(k <= upp[i].get(w,{}).get(t,0) for t,k in poly.items()), "graded upper")
        check(min(cone(mat,c).values(),default=0) >= 0, "candidate cone")
        check(min(cone(mat,d).values(),default=0) >= 0, "deficit cone")
    fixed = [i for i in range(cap+1) if not bounds[i]]
    check(fixed == list(range(min(last,cap)+1)), "certified interval changed")
    check(all(upp[i] == cand[i] for i in fixed), "forced != candidate")
    diff = next((i for i in range(cap+1) if upp[i] != cand[i]), None)
    return cap, len(fixed), diff


# Factual positive half-polynomials, independently decoded from Jensen, Figures 5--8.
CHARTS = {
    3: (53, 23,
        "98d3d11e7385e278b26dbd021758938ba799d2b915ec3d20d09a8d0cb862f841",
        "e44ae9f945cce47fc42a9252192369efe218230264137082131b3de8569e79ed",
        (
            "c-l>vOOh-h2t_wk15?0H^#1qN0{4oOj`Mh?@<;3YeZSBA&)?^N*RKQnccooRI<HjPm5P*flyqOI_AAvoP3ts^&51Ll=l|N"
            "T5qU)a>G%!eF6qW+^6S*>pqxL6O4a3OzOSFAZiR+a-3lX)lI|-#R#1Aa2(-dUq-}v(xPbQE9S&My?qEM{F!Lad54;ODY&!"
            "~2v!gfnJ*Y5qxWygPgNsP-1n$6DahnylSr*T-ZKf4+aQ#FPtb=s*b{#r#;<OXi%7XT!L8DjBzt1)er0JhP4W~H5j=)qtlr"
            "?P7naqy;yHX@`;Ji{KGf;_A3j{iJra16ym$+-Kr%X!WKp@v@DH+*wrIXT9J+h}07o?~cpcT%*llT_S4qPxuJWpCIIC*U_="
            "-`4=mEj7U*g@UDxz@@|E88p$>cmN@ThWPH(gh4FlxQW*9fp^B>N~R39gkWasj*6(RqCu#XO#}CPTMS~zzs7ut0?-8F(I6@"
            "O#B=93N=<cqErL3KE+SXJPF+Rtkds-3!im*SUeh8M}e83j!GTWouWX*(?5n&0v8T8FC8IrGh_dgbG$TsHtFoZbhfwyKYX^"
            ">PaMNNK-aAQY0V6+nV~f^v}T6Z%+Q({Kqc;4kUdyyk^s3D1qHOiNnG_=78GznYNa{~N^2H{Eh8KiNX<IKqB)inh_C=hNQL"
            "<jxbc~=;xs1|rI8Q5gO;PT9Hr$bO-FU2K^l(gM6L}-3GuFV?+8)xS-4~nt)%G^^TyJELiZWd2skL+IM_I;y^|wp0~w*gqz"
            "z>53?{ACgwmQ&$_bSVQ1w8?0yF?%8o$^J0vVRYUZCC<n6#UnK%Y?+nU^ISzD+YM$CeQ1U3<`gun0IpdS{i@tg@O_R<p`Dp"
            "nBp6lZ{ge3wABoIJh%6tfrE2Dhbgj&D=1KqC~jTIDf8m#u36s8K_W4=<C3J7r@u%nhbbS*?53PRQODJ7jQJXL>VGCKzN$5"
            "a*PwK2VOr|8E<9r9b3j(HHcQyw0N*@2QpZL4Z?DmDG&|9`;#)pllAY2d0-r7KqlAX1;BEG`GVnstjLj*ic-maM@}jwW^o4"
            "A4k*r%^Q!?Rt8C=_5+K47sMt(AY4bB>xC1vnQ-*uEe--;0jdw)z8}5g6)Ntb`Hd`#5S;J-4aG4w~xd3%BIZ+Z3`B`IRa*T"
            "AMQMzjFx@&Rsog5ffIs?xa+1mmQN(!Co2&V?7Q)jjNS?zwZ$0usP(yO|b>RPI6seT*#WMdbih18g-GyApz5dh!_>0o+JHd"
            "V*PG+M4nUMp5!&i#m0O>9*YTh+u?HL+ElYgM~iY*+aiEM9C^kgi&r?P{@IU9>=9wXAGcA2Acr5!JG?UF8C0i(lE8ggEa4w"
            "D^^csf9Yq7Qd>kEVh-4`Prg$=Y`U*S34_Kfr!P<TVxMuPj!H)gCh>!S%vZJYR{v+J+JomJloszZg0=Sy*)4YR`;o3K5AQC"
            "qrSK)rl*7Dt`WL27{2re;e9f<=b_x5mvYMq9eYM29OV0GONL!vJ<x(_*H@3R<n_p*!^iw7wq#+=BoD5?52i1k$oLVXXLl7"
            "c-|RixXTLnT<~|F)&bxlFJ$nw<GgzM3$rC$yVkb}R<cU|jMwI*X`+%3ape92%dEz3x^O3I(<LVig_)e}^=o1TlVxdngw4S"
            "@4*2N*1K2+Wef^SuQ%2|8ZvVw}CgQfo)nLm|S`d^a8^^7&+@#lE_Ii8=fVk9=M@An6sk^XFCo;C8yFUjTGnK#OoT>hDlf9"
            "B(#nR$ryw`;|Ng?sLNtF+5_Lbv>Rr6u2-@0|~t!@^tZ_YW<}<g)"
        )),
    5: (93, 58,
        "8e2a33dee880b7fdeb6a7bd764b01390d801c08507b3253b0e6ca1907bfa1b45",
        "e6749b38977febd408cf037d271e62d0901715e69c57bb639290f0ecb29d4068",
        (
            "c-mE)S(YU$2t_A!Kf)#eSIvK36*Pxqe$-q0`jD^zQ8dSI{HA{Y8UMb2zxDhkaCPZR0il3UK<9501^E6JQGrHTYgywb4nJ}"
            "5iTRsv<4e@1lm$wmL16vnYTVlR;u9ZIK+ua1(ew|ErD*T^DU}(O8I>I>I~bC$z<y8R93{JbBwwJE?E8~l8a~t#5H?cSNMR"
            "#|9~ORCe@m*7AD*iADILV!0)jzRZ%&u8nvEM3NDUua;i0mF8M5DtMw-v&0$P{ayb;xmvIdL#@T%4p^>~kVGX`)B>T_<p99"
            "P}xb4r%#jPrr~x-5NN_Ps8v7Vok(f0pp^bl*w?brhoIP!&qxHw+M%m>5T8>0#+XwdEgt3S~s+eMHM09LpUX%N+tK5SBI*e"
            "cTI;rB+|ta0f@DGNZCXWnq=;!`E#pTlN*~swTfJ#56ib8AQq|I{zW7DXVGDnB$>_<M!yy(cebthtR7&BpWC!JuR!OrmSYH"
            ")>Ei%L6c}eDhspn=9n*p+1>*u34BZTz)2i!-YB8rz)1=frB^j8S$7P~fIGmbPdo2w=NPoA(W`7ShW6vrbz^NT-f)2Ac7WI"
            "0;N@;0D{aSdr|kr;F0IZ7W-lCt)s)qg)oOGK1xRJ({DIV4%fR|Yo1enZFBUL|%nNE&4Ll{V;IWRez|KUslEm=iLSgA?S)~"
            "S}hMJ#1Dyx}tJk%R=wm#g5oQ~yWjvF7|>12s7Wo2}!?3Pu0V#5>ysZ6P??8DKh_fT(np+~<pt7Wfy)(h0qAU>!Ih{+OcJO"
            "U}8mjGt7*W$pm#N|GZiB;O9!TlZW4@$Jx;KzZddU3EoJN9H9&d|YHU6{%~FBEk7^EN??-SgUR7f18s1LdEEc1xU7X8$5sJ"
            "%tqrckblgzzMf=EVm0>U0Tb}&K;M}SzxaJjzSGe4N46*TejAxox8I|R3P<+2d)nn0;OZE(}8J^J9l!sN?&2=sZT7#S4SOP"
            "s?=aleRyGh1F5VAIFNd4)_rIv#$jXs9Jso)Y&X!Vy&Jn~M`1N#HO264>@@;0d>gxtK%=ZxFE)17j)$K(_{8gz^#Y|np=__"
            "Ry$W9|gsf7wo1^f+!fcMh0|V0o-7^$ZXjoDLVakSOV!MN(4F|j5Kx3(uhJ%f8VYb124PACdpGU8*$-5dl!w21w+>9)%24>"
            "CIT_%?<M;j$D5y!oewZu5;DS_=KxPe-wf(dzZKa-zOEQx{8YuG)#-fbv5I4gYr4%<E-AADzF#1%$dVZ?PT*B1s~Vel0OUt"
            "#bS246w&oj^fp+O9D83WDzhO5lX+JJ!C;vHU$ySbD0F6aMa4TeLuGD1R>$lv0^dS*@qyD-rs(;2wb(k_C5`jPDc3YKkFQ@"
            "ZmsXsa10p99J@uL)n3{uZGoZehba$(y|`Okete1Sej%&O@R)b!q6!Uox;#5z6xM;6gzT98N}TJiWySu$OBnTF{p|id7;KQ"
            "7@Ry1Ei*W|<C!<6!MHc0pU&tgqo~9_6;tkBJ}+)_T-X7MpVoWGN9>y)@WG(FXQh|<l-1VHvCh_-0eBYH4k1ujdRkVg!KlH"
            "gp*DGi5;!qKfl$_&5=R+bD!XMB$|fc&kQ$5{4mH&NL*0s{I=`?=DTALf%qhd1GR!H%oHDj41DYbBrL0lep|S&IFBVw!Z6d"
            "lUSSkY1H^KT4NLj-S3D$=|YN-7{AeGgAK$%rhW>u6~6=haMnN?9{Rg_s3WmZL*RZ(VD6j>Gja7RaFbW}!1Wk^(pL=9)bpt"
            "-Z))69bCmHE(c5Cz9ZxQzc`9?Ts<8!NjINP%jrWeUV+Juqk8QK`YG!Kk593WXB*h2lK3IZDRe!0e&<k}aid!BZT|Q!LXZ*"
            "_?%gk7IdCps@6`tWm?Eh8j-q)`Gx>X*#}8wy|rqOt?T+N0;huSwnL+W+{-$jLK^2zEchMDvq^R3Dgo0g!@3N84?_&3k68o"
            "T0R4>YF5*tI6wOds~o}c{K1qxh#-zVe4mvn8az64Y+;S)-Ut`***~7uo{be4PHtS@zzGvQxvQAK)um;kCwCP-nt^Gej!F$"
            "i4Mq)RqJ<LJ`GJG{Kw(bqL4F`hD?f0UA2`ep9OefOlLCjCfP+kc<Ho+vaihH(`@WOM{{^&a!^URs<e4AUl+_H~+%S)mXa0"
            "rKG><@|tX0ci?5qQ&G$@;+Y>vVh3n6Qi?XM|}u`s{ZNBV;!ec`EU2YaJH=snmQ6=pTJOSIh?jrXkv28ajt<7rt-!~CS<g5"
            "yn&^Y#Rvf${~{3ATgs?bE%R73G4lOs?yMCxgn{oE|@(JZV+=!B#Q3b!Kw>=^wTE@gEZbAb*_hL!P4WfA-z$*GD~m3`UAz+"
            "{+BcieOxN3`7gCv0N`bcImN8Px&KQvb=Nb!MF$+Ot>e@ResQh&cp}fVkG#|Q|<_^?=HAr@Z0@beGw9uPD&Z=el7T4uywx{"
            "+%DO!a>IAOg}^ZW+w&>|4AU7IOG^H2QyUp9N~YsNa<{)@0J!vYDm}T!u#@S@n=;np-%0f3t1hl&{Q5_`J=V96!L*a7Z9IQ"
            ";Zw4<RM`gVyfB0ah;qZDfZhJ2CT9-|Y*tS0X!+Mn6{L2?+p05YE_UOqq3^R||yIHRCLwUROoYvE)<mAJ0Y56`VCvVEvCL{"
            "UMW34Ar;13up%w$vvh6ztbkmO4SCOjEAlI<!lQ}U}Ltb{(|Z?{?6O@q6g(ykeN$)6ruY1f=Q+$OiYUUQ+>T<A3ydX2wg<#"
            ")5`)p0V!B)^dFAQNmoZl}#LxW~;cxCesA+mZJ$JvF26;zr)S)XKcB%l&oT?yu{5e_i+c3%B~SxF%;^H~8zi!e7@NzF(cJ{"
            "%+)nS9A4YA&m<@km*EjaP5hcbJr6LgI&zvCLhS}UhCt!W8+&JJFVnPUN3nYEVoVh)8E}a1-_Ibq&p*|uj}T1U03((y1QT3"
            "<-OlbNRL%yPK!Hr8f@K8YXgkihn6|*#KAqbz6<EaT^HdiF8OFG`})RsJMhPk(>=|b?hx}EhgEBxGgjW6;rdOUZGt;P?rdH"
            "xhY9WsxiJmFWr90%t}TBqJ#0@O^n&5zn@7E14D04$FZtlRecTJK^WNCJRu6u=4Slg5jOpLFPcPQ1u3dHQs*5em#!Y&ZzrB"
            "<6<T~~1rC%>S+NM@qdaT#R&EpxkWcuDYxxdwS%;1uD^XkU=59$9CD+|nHU-LKiHGyMy{M~hTj5=@cMc+KI&E(ZC^Jd<(SU"
            "M`d850H=<M-ye{(!A@YP+x}-{BW;o*b(Dbcf!&_}k428DFz&|0~z}E7$rf*ZM2h`YYF~D!JZL$+iB<wf@Sr{>t@oN|*%<h"
            "QSN-fXN5n;;u)K3Y^Y-Kqc3+DY@QF$@N-FuIEy6y_XU^m<pY7OIG8v{fIokn50Ngw@$fqO6r`+r^k&?ndExQBzbE!z}O@R"
            "5^pp4^!QkBTI71AB-h&{xn3kmrr#d0c3<2GW*foNrjkDt-5lI_NoC<M`RktXbx(O;6b$79qhM_GG#BFuMvTzB*@}J#*Mg_"
            "l`A4twk6z~=z0N<1^H0@9eALXpJt?!=xilBiH<^p2Vo{vQG0)(|a@daMLRf9?heE+B7kB$5?YiV)*Ls~v^g5I1btX}qNlK"
            "n$Wj<Eb$J6$r*TSjS!l~E7sdYYi`UjR4tw%YSGWw&|^BYX;>R4>Ns0+r{+jvzMj8++M=#ne6T3*3DDH92<)m-f}<f_02GL"
            "@~G$=E>|@>MGt7Giva5{wx%zA{NZ(6f664X;Z==iA}HnPbw|UCD;NOZwAHJ`cVn9ega00yPfWJ6K~%DY?hN+F>oX`2%d-u"
            "YMFVtTISX|1i$v(+&~|P~-f~j&Gje+_kElyfxa*wWb_C+z5tI96a5a$uNq;7aPfC6zAHKA8g6N<@yI(@+yykS;Z$O>hOvv"
            "Sh_uZNfeApJGdJv#-trw34yyW@n*KhL@zyh>CsD%UV8M>V{K^X+G3x~lnt<T`%f=XhgUBn(}dQO^z<$yepG~;PiD6sa7B*"
            "!<VyU2H7#U5xrKeeWt;QKhn!XZ`tTMjd}4YMuvX1@lw9T!T;`FS-3i9i!@(zY$%gVyF$Cj{<Um>hELZt~p1wB^)|chl`WL"
            "1wxTY+*+Zk!>C*|WsTj_jzOa}bE_;i2!7&8Zt`pMl+#VQ<J(PKu&sdZYvhz(vWFO!%P*S<5kqG)oB+r-UpaPQKR59B9IH2"
            "AchI8{H%?N-4U!%6o^UMPRtt|l)^gDd(a=XyLRcT~abOYf+H*%!kqHz(a>&T@vRypZ0V$+ZngUMxrDm1*1u4C7un&yC^({"
            "i_FV;XJpT`z9_JonN?WE16o$ru#0OGoCL_$O{5)FdSwvRXSIm&#Ju7VZj)zl{aD`v-6qGlRSHTHZG&Ui{%)f&7d4?t+Ru2"
            "FuuE)!wbfuu#v-?$>`Tc-Y)p<g>2{R&eEfoyk7DhK$B~Z-i%4nuQ!hlQ7%mV2gBKfssCW~U9QLT!fk3W`YTMY2cw;WlzQ;"
            ")eo0=_mOS5k%k|1znWGKHVxd?B!3X85ZAqCcoyz>>ROT9|@dy}<h0J&aoR-JFCwX-{4e>a*Q(nRNR@@U$aHpZ>$?KUXxpO"
            "eVXv1L+W*+8Fg3<nS{T0Ev{*2%-{}GQXD`>5U=lXU10nxhtf@ocTLbR^G3tHEo>a6kWOnq=g<28SsKwa10GOYFMoY=ZwHZ"
            "N{6*Zy^4V_nZM*Yyr_T@NwW^|otC`pyHc{KnFpuP2#xEp0f;PX^|A_q%_1y7(U?ly)@"
        )),
    7: (124, 111,
        "5a1b0fb7fbce87335a6df824b700934fc9a5feea0c6513b55afb3b8383e47249",
        "55464031ed3eb27817ecbd0efc6eac3925e0a3fad78807f332c9242c52cca183",
        (
            "c-mE5TejsY2%JzpRD7<U|GatwRlxbU=T>DKlPCxRcK`Y(@As$w`~COL@eRTiS8q=^qrp9KwGROvpPYc_1?+8qGw}Ns@nGN"
            "b$qIN*z{?wd@csTc?Cm7(Et>SsXU<O~;8_8Gue|^t@B97jeB%0~2i$q}G<^9FN?g@%3EW3C>77s9-`HOxWb6CAj`#S%`TI"
            "%X`%cGa{UC?>eQ)4Je{kWpUr$}4aqpWG)4s#ziWl1a@RNdfw&{IV!jbL2Hw=0B;g#3l%<HeT*Uw%_F1u9`(T^NSuKzOZ)$"
            "z-)`CCE8D8Kv&?h$**6J#|0GVP%|$WOY^Y~eXUD1%DuIY#z(;-$9={vy^vibnd#nMBy^m=K`Z@10t7pd?25n#`ivZ}QrxB"
            "!*B4zee?>%}RU(hN`MdslxjL^5KsC**cv!;d^K??6E@JdFM~(R>0TMLUhh~RX^DK`@P-5(<epNAiJ3M*52Yb$<x$AKOGvU"
            "aG!wCID-;bAKz_LZ*1_|ix$*F$9$!uW8-)J#&n~_4?cX=<$7Rnqw8yPz{WZ<-uiue;_}lsorF8CzHA%g^=u_%iyXUWg6r3"
            "RqOn@yJrbXTE>(le^>@*aDsY?mgRT)P3BOe*_$1!(xUMo0*Htj%2UmarGWf~8hXM@O;6=fd&}|UcZ70y}AlL7i)*CulI-H"
            "Z3iwnptzYI!(Ds8;XuAhHW+D%PEIdp~_Z@*!wKte-Ws42**zg+&(?H+x971`-hsqpx?D!e}H3SW-~`W7>=L~C8d5>K=llm"
            "&(OWQC9fF*VN1oO<nc3!W*o4ho+n+~`B>GufDC!ZDxz6SiTBtnjdt#kD}88MWb1Wz(Up5P-`B!(JCFgkdvqxNZhc@up!{x"
            "bvzhvct2Y0nEKZQ*Uno^%h$>Zgk=5P0SbhtsETGtDhx=dG+puFB-gyr`+&Y40lfS`=%?s!p*UJYJ+(7&S?8uT!kph_hR8T"
            "45>Ce*j(3;5TRBCu@y;dRsLEPzy_N(Kt|~+<x!s;9e0~LD8ZmfHGKJowp2{^JFubz5lDpg!@;#RWaSUO29S*COv1qsT~JQ"
            "E<EA+?{3sf_HgKxU=r#~l?H;7t`07{vy8D)Eu0nj@bXR!+K8XfgE$5eur7FT^AA=uhOLvpF%r(#P%{Ex^=4Wr&0P(5%ce9"
            "g8e{i}ZtOBm^Ny2U8Xg5RQ4V%K_x+%Qk<(ALk;fF1^e17%vrI#B)ziQ*{(2XE)A9%`w5mdan9Z(3RGsrR6+$1Qx{DAHH=M"
            "a->Bh^k^cKsuM=;YV08)k)<54@`Tyh_1v%n3^?F;!n1nm=8Y1(3d&V@}e8bPdO2;8s()khD(iH4N=Fd^xW@tp|u?D{8NkQ"
            "Tn3xPE*puAHtp(emC2=MHwXVDv~1B!>Aa3Qt-|;v?Y_?JX$R}j*cluJr;7qFTORF@~P%JCVaGT#HTB+U^quE4k};EwZx!L"
            "zrhz*-%5C+fzBr{b1PvOJBjs~`_KscL6Z^gjSdpFR|b91^zUZhvGgf?u5`=2Zvo_5Vc6CR0oG{)wzWd>q+_Yj{K{eQu*1o"
            "zU+%)Q!SjW7*#a@+vde=2KXkHa)fB?2DLfZ9F1Kn9&8h*qe`u55R`ljpO&kw4-;6XUoSeJOpo7B8KDKMILu#?(jbYl*V&K"
            "6!INzM;`-TVTc;Rg?{6EFdX2eJEg)6w+q;}i@Cw&INDzHr1Ibglh_%Hb7i*0E0o%HB;a6LARRoF20B92eC=MH3<f)2iu&?"
            "Q@@hMgTP?zxt!WC;GD8ZK8oHX1$l155oxI{N#wopU3^rhUWRJ%$Ih)1c3=!53Gdo!cE>HlTJI#tvkE3@(Uc(^SPmQ*O{#B"
            "8A%}O(6`tLKyh%9y4!yF8kXwa>RXfa15IdAi#nbncN~M#5%9=u*2!Ayu;U{t*`e3SfVvod&8sW^)b<YF<zkX@*|g<E5H{G"
            "D7B6!K4FE-8Xo-Q&0wNJ1QQLexO#iS84d1<t5h<_3s2vnWQGUF{zh12!_9W#d8MCM`gx@vIK7a(hSeZ`dALQDa$#l^Qy5f"
            "1cfl{)ypZP}uD=ub{@WDvK$cV~Ih~3(?-uHwV}5Ag<@zqyUpR(AT-{77+3jdyw497lehC#d<>h#e9&xs#I_TP_Uk11Tm>~"
            "LUV&8>z@YvW~T-UFDy#B%%9)BkvH78gGZW`&EM*60azG<Xy8tGe%v|)VwEe87*gROThHXjU#D0~uE5gM^4ATnYY%bj8DV("
            "yolnEShH@@0iuuJF8o@a3+@+1Qp^eqri`xbw9owEV)<d;3W(S9tk3lTN9@7Y*p2UKn`x!QGGH!B1Y)XN9*XoYCN(xXMV0<"
            "BR@Q=&)XyzJ)Q!t7&d;F}Jsv+pA9Y!uLFS>i5en+(p1`qBWKJ+U9p-$Q5%YJeanLsl1nV8h3Pt5FN+eoxZ8#5V{^=#7mov"
            "I|fzRF-1w$nj)c?V`#DCKjgC24duV4TPgCd%KWQBpSITtv`!@hZm2?p`wjYdJOruOg8TCK_1Kobug4obRjPqrVzZ&}<<-a"
            "gMg%e6m%EM^aV*6`PwBaV9)R$f6e3{q+(0itx|W9FJ3Sa^Z$9ZnDujR;ywQL{<@lkK8IGel8omK|Y5!i@znAv!rTu$h^N2"
            "5oFKwQ=lvrG!ZczE!m&*OVOg+5shDN{dhTS$iIQB0`@Z|`;9Kn|(m?5VZA*bOuMo=Fz6C)^Y7@nx(gFaz=qY>Rw5Wbu4f8"
            "+Mf44L5<H*_k?V<1YB#4{EZ^_5W2^UyHI*3^sgYw8uZ+=%16YFl5mt*_eF=j!F=PCtqP8pF)k8AhJ1c??NK)v-&QVMb}3A"
            "WQ>tc+21%7{<=P@y_cA&^ShJv>{^~jToZ=x%@@w89BauL}qYXN#Qo;aED_CWt<=?1M+zL&*4P=w0ZUxk6V#mZXR($Pm6m!"
            "!_-p{Bo~b^^Q`(XPhz;lj$`~c&81sJCia}f`0q^Y+5g}es|tj3q}GO(-|#Kh8O8yTY(>Z33BouallMF>vW8C#*5fkk_-1="
            "9v`(<ng2X$PJaVgv<W@7u?N2JX{mCUaQ`fv}L`vJq;%Ih>tbEhh?TuGeEq&2!N32^}NxL?;c9U$hutB;2FfC!2$#%mS2E}"
            "~0{>55in7Iij%)a+87nZIy4ZGsUMk9(46!Rm!9^&Q=^bA1afxm}&zSJ;>rF-zE6I0W=yLTqL9eLLz)U=MU4Q`JJjbT^;!-"
            "&y1ejJdD(l~)7a5CbSP3PC}i2>Om_}$aG(S}|xi0~OZr@13YlfS_8)y)Rocf&6pc*ARVg3Y;;(eidW?%fJ5LNH#GI(Ws!%"
            "0_f~oFLw21}7B9YbB(Tn5^DYalqn98N2~GA&?oq=~f7lv){8=#!DpHsjP?e^_8VLU@^bFtaD)bj%B4oK?7z+%MDmIqnLFw"
            "h9$2@<%|)Q&J6gH_+@<J$;Gav22?D=_`Km+%uY<jveE>k_M9NM2NG{M!%8Yf62tI|8)l69fbSQL!ZJFE2d-F&6>}vXp7)G"
            "4@OTX~u<C>>v6II)+1#ZX-Z8eD`&7rJJ>yYMxG)+)L<+=1QW`_#?!J4;1IlxpJhr+KLhD|>5F?b^`i`=L#czQ(H<Pg}$O;"
            "K^m^_9ugOu^;Jx!BU9B`#F!sW?p5#XqTae?xh19}EvFMi7{E7=Xv-r;(8)Db`lbo9k{v0W4HQ~`0<YXp|O9x5Pku||@`Un"
            "ESHCG4>jh$s7OVl8Elb-*xQUf^QI&CI8RY~CKpLc?6JBy)t0F<w%#gih#xO34%2d|?Y|_{G~UCNSL5Zjy~cRODNc!*D`D("
            "cJusTQ(y?j$dAXtKge$7!`8DnlM2waPbjQd*&JY%Vsx=%H(^sgI7CvwS%4^aWGmNFyU>P;B#_gT1$$LOiII8ex+vl$Y$I("
            "a!Ch^xibw(X_nLiuo#2B|NNHQ)NYw<$g$<4@s6HBhMn<5FP4kRIwSnlM{3wAreqaUvWh8L)s(DiN>()`nt9s=)7`U-Ts!$"
            "gxOEH312l`W8N<|(m4!2o@rkRH&N!ittSFu_GDAl!%@%Jp!`D~{@JFMlv0Sh?lU;?Qs|{9+$qHRqZgK{3=)(F+N#y!UNu*"
            "}O7CcYGF;+K)e}!onAQb-Pkpq0mOApLQkN1746AK0eot4TIvKa85X<jf2{;Jg}-IHl4J)Mz~j&xdW7fRr4q&STfd$1cVcl"
            "uFa7|rcl`c53)z9+u$z8hP2G|Mge{?h;3bz8pcwtUxZ`S$I%5OeEi7)I4IRWpBJ)B^+##C98ix0*4P8^Qh&gtO-av!}_S1"
            "qW`I^?8@|d6)Hh*Y$bFl1xIG+`9g90oh(aJp#v<XQUM5@)d8IlU?@4yX=j3-5c-N8wZJj(7kcaXk*B%BZ;(1yV$aB8UeQK"
            "3^Rh<@=M4SSjyE($=!dp#41PJ7V7`FF*skOsa)2$Ei}Sy;X#fBw~zR~lhwn9`Kc%BhX+W$$jI+Jnei}8<90IV;oBan`zcu"
            "uC*1L!lI!Tl>l&Kh;>ip=WQFt|-@4-Nm2UCDZgnPs^d9xF<GprxFot8`cCO9`1;;DNWxqRDXG^K|n35Y7<apt6T#r4Wlfz"
            "a~Wo-EMydJB=Db>XwF^QS(a1xutQ<EIs6L<MjIm7|>LfRxH@mLLSi$|9#T-_!{)J`#l-Z0+JGk18<{ffk2R0rVp5i9!j5?"
            "BfRvQ50#MbaO4h!&|d;&|ViS$0pXP!?~=vpb<I-jZGKw`}k(H+bD~Z18Su@c0YYTeT<jGp=vyByfz$PT%5UQ#W~c_!gQdq"
            "nBezvmSljbZjmX;z?+cZpmr)TNBw}Jw~SPv~KRSoJk$SE@{4<jsAzlWc8JYEWlETikgANF!!Qpubf?a<?zxgr<YzmzN8tZ"
            "iD<Lsk{WN25U}S#>`oj4<~bzHy(N(@@17Asd)Pcl5DwLY6-BcZI{sKi2^`^vSBfV=E`QnK?J7R;;XA!uBis=_Y=&_A2`}C"
            "gD)D%1HSob%9_S>5`qctKWs++w7#7+0=QPgya~$XS+@ARDWTn66Iwnq#=%8Vq9peCm;gi=n&!f2|3XFBgv5(>K1O?6lIKf"
            "$f21|t7BLZs}8snl1^XdfV6(pX%=pBxR1UVkRB4h;;Psvj<tsIkS<(y2bM`Bt%6VvLUm{wwvAo0N^CP{XpVHPHnU4C32e<"
            "n#{a=|dU13~=!Egig}vG0pxG8XQ}lRJ}m6D&(B$4F&&3?Ue)?1n=KMxIbK3<KmQVnk1o$}-I99pwz76D)@y(QlkR93DE1h"
            "s-=oG|B<QG4g=n80Cba6HenOXAEuBwp%m9Ctf}e34-hxl+4wT#n<EkKal!M9K0EMtk2oV=^S}{&siRsBg4TQDTmhN%l+1n"
            "bTEh118P!y$|2=knm}XYhd5p(sEEZc<s6!zidB+C2TKFa&2g%hRMnEIT2fU@>d7&wN5`Zd0+V_QOzJT(sb{?8&%rMFbC^r"
            "&sV(_)Y)k$e)sjDFwdBt!s+nhz4AW+VV1Q;EM;avVdW@Ns9FC*ktmSY5S7*!&ojBgSBSR-nD5kT7PVBiG>;FVl1byWpA}6"
            "qMAa3JKY)?ETj{!O9@r`*9$ZP4S^Rpb}88b^I#w-OAPDcDvq8DIrf5_rXdyj3*n0Y)V8D??jIT&XdXB#UIp*V(&c*qQswa"
            "W1n5Ol2pFfIejivxt1TOKETyhX`;yFV5}%=jTg#!fh=tAvclD&CC~YQ`$w%~*N%W2`vaLDJ(}@^r^od5~kQa@Jz38cGG@o"
            "U9r=9jm%DW7R_pWO$986^V}V;9Y7G$M!12=2&8+H|zU>W2E<2CVI0xADCMUCseV`)NOYhV!2C(cI+&gH+<uDvkrb}$b}Yp"
            "*An!xYaVjwv@DpSlLgw2(eWuI+T&y)wPOtMDW%j-D5NI}sEx#aZJgMmk#MOxWs5dW7C4Vns+Y&f>MX~T?;G`5<CH?Iaq6x"
            "JjN<2ePYk|qF(Fp3h{r49@v3;dtUMjB)SHf%!IJU5+)g<ey%I?0%UaLzN+IWXS*U3^KJ0mNz6H+L%>X7C%$l@P5h$%J`%Z"
            "ZNv_%CT3C}6EQa&fmYtx(K7=LMH{H2u|Hfi<DW2+TqU@)xGYFQW=TJ};~<%DNm`<EWD^b&}50{I8I{3V@4ssB=i)PJf%y6"
            "+X6<E%`Qo>fQEOF5DBQUU}LubE*>Cmi@c|G0z1zt&)El;RdA9G+2%TV#}C6&a;i1tdDKgG<eEZgympWk*I9eaMJvjv)A+Q"
            "K~j%)NP0#0)`{z1dbTU;xCr%X^tg7K%yuh$l)zBr&mf|UnIgf9fZRxnSvLIw7ZcL3xP<@Ud!~#zveje!A|%!v*d$imYl8="
            "&eSY9U8yHIC68|!$&{<ijKj;!IK0dfhnGL+2IbGeL0Kq&A5J7iYS-D>b#`{0on7*8vP;TMc0GN*>yh(aGGekz8cVi^$y(r"
            "ie(o$}Gt^}5PRYE;sp@+o6Jo?t*tn$(&#AF|Io$YI!&@Tha?8F&ZdtA6mepFWn|9ov(Pg=1cOaLZy|sHKGAgeGIt69WXqA"
            "COc_j)cQD$rBh+Eku&*nR0{2+NswMD$j$clHHtwfoe;5pOEAR#WZVMA(Nch6D)XQ*cO5^R~ZU~Tpi6q&v3%4RRSGLXezJg"
            "RQb8Q8#p<h;!Ry96?GYzFoaAiMVFRftBU4xyBQ!j!V|PbnM!DP>DP1+HvM61|;#=tRf}q<rZ_lEHpiSkORnPc!Xo9zTvrL"
            "6CAf+A?k&kOO}NB)!CGnGFu&#WoTo?e>qH82Ht&+#Bie$BYa}m=SK_jZ7>QMi$KUkNgMTo^Mk"
        )),
    11: (183, 183,
        "c2d2c0549adda71ca1c6b56605640af157ad5001ad3355c82f1843b24bc25119",
        "c422ed0831064dfa07fe4226310b76bcb1709ee2aaf89e41de7ef15b10b869be",
        (
            "c-mE6Nw(ZD2)xi=XdYhff3H|n70{a>swLZ+KnM`2fAw$m?@#?#AG!XT$m_q>mgwHRO6`-sx4%`LtZkF-fAcz7+YGvozv1+"
            "Le?NNsO+EP)wjT8Nq3QJDqu+0O<M(e<1J>W{PS$#Z-i1#-y7P_uZ|ceK<8=qUE8F#GwfCcsUjH@ZI$7%s`skJSZ)_)PNpv"
            "k7$4B@0eP?<_o$Yh*^`iY1r}f$QlBy;f7@DaM?43%EzWr6HwXtgkrmB5lpHy=E)zca?9UOnbH?CiIr-NDEP!pU7n!p==1K"
            "*Gg|IP<y)eE+LbOU^Y`VDq>F#V(V?|4T)+WUF!`z=6cNqa3*Gap!57jNOt!!|##)R^{t@~b)mXaxGJre`{q&1>`b;lGV#("
            "2Q3$>1I4MjDD*h3lTJWXr-gD&b0S~evMU~w}>a7-L_Ux=WAS<{MNDNfc}<Zv1QY2*{C@mt#t{&g-Os;$^HQ=Rpa7(y#HY@"
            "c|gs5V7FAVr%Jwm%1}wS7K{KZmF$wiO4W|P`unY9P`AD_Y$T&(Zw{ZW@2+a!Z^gg!fuT`;V69ZLk1gr;mh|;EKQ8d5EnBL"
            "~!5XRBH*8!g`|tXTw{cN-FttJ+Sl+escM^R^(2t=4%%Qd%Tk0(NSjDI2{@oV8*Eyr$@dHYp_?{XH<DtcV84qbmKelNjfu-"
            "g@w&_)?ec4#z1;#er#^Nn8t~2}FFcL<0tP9YWb((D~T{J&nli50d|Nf3jde~Os^k{tNu=aqSwr_ONOKn)bnvCZ9G5Y9RUn"
            "h#%zg?gjy>9$Y*=qDrd(PjtxfPO+_we&|jyBqad?Wp)oisTe^o}|v?H~R4N=-1fUr_)?6{s^+Gp<#Majn477md@^Qv>Rra"
            "e7T9+(|pwUR^X!$4UcOH<eJ%buhQTZKP>>VDwbYC(Ss08Kd^cwbvhcyzQ-d^E^|@H-cP`A8-4+mWhJ^A9F1S%X_o`xWyWM"
            "XZ-#|gBOUO0G4;`W9J_9W3&;#oBwgGp7<C}Vxogl)vm{zO>4YC01<5KF`qfU6MbKvRt+yO-kdfT<MAd|#xUMQy9QOnDSA}"
            "aX)X$e@nZ{mpo2y))p@*Gf*$F2&do61Jp6sxYN(>?ir?3c-?!SfTv-`khdvQhNIpKo&&S!<=-T4<iluKfS=ne~W&VCD>s;"
            "<>q^r7hxufy-T@t<cp3Cj*(cgnpT{Je;I2h1C7|-rhZL1vy248GEtKJzis#ylQrm)*QGzX)mlI0)m_UeUKhg=018o3&h6("
            "CmAOzWV|v=F`_+D8powh{tx-vL<uneAE~!1BIbvD3hgwxU4n^u53MR{4SI>L$R{XIir%L<imxWoS4am>Q_ZkVD@w?rd!I<"
            "4#}XZKhTJxYI|itu$(nRYyr+siVfXGXpiJ4;vhO)R-6o?eXu%QZZH@opkfTv?WF{XMZW!=3n&cee+&E3fbxO!9tqf$G=t-"
            "l8-m=^LDm1y6TPF+16-d+YZ{;_R)vhT?1XQ&lzpH9ckN|S>Lwi_xtq?$LOm1m)i|#+il*nkM}e>#$h)BW1TM0^++?-1pRz"
            "qT|4MZ>AwpA(y*ag_t^!o*;O^_MH3vR<{O9A1Wc0KGv9bEy?NS-3b49rEkEf1*h$AqwlM{JaL81Rz?jOw)wVXJGfov~C!5"
            "Ap)MWvt8eklD_%h?Lno4-?n_#!bb{e~FHqF?rq>}Rkv;-gTalZhdHV?2h1Z}$d0I-)zmdihY<!@V*e+G7%__jIm0^7TA>?"
            "FvN>qkd`t!{ssuC(J1RNsz2(44J5&}~KtwjU_g<8dt3WjsEEri?V2BGQ%%RS}~(f9tRN^chVR<MHd=eC2QvXf!3D(KIZrK"
            "Wla&srh`}yJ}=u4vgl+8og%Jp$%dE$%N29dh@*2Kv%V9`(zuvR@C9aZJ9VxXAjj${yx;%LuHb`Q<q#%R5X3}`XVvf)<_4<"
            "EpnMS@rfvIu>#=Q0ie)WQos3p^|iAgXw*{^G>1b*jhpMBn+nz((8K`1CH4mYZ+orbCn|tZQVAF0f;iDk*5wOvL4uqFC|j1"
            "4S(Y4bI976{WE-vB2VnX)ukS?*vSsmklPzjZD~S_K&}h_5(5RgzXtbaVbhfi~-<1HiW~X&mAr~Zwzk2#PWkEDJbA`EaK>*"
            "wYRtDR<aD9^p;5M)z8uT3#4SMwx4L<I@x%Fz9XrM@aY|CStaWL&b_LqtgXsnZMqG9m&{$ze7DFw-B>PJQ|y?(sL79*zwhV"
            "_Yp-)PExqbV@<AI&MvNX@d*oMfZdV4bZ)ovAp~u8baok8U0z9(|~)k{*q94ppxH(U%)^13e1sT;HCzF|-d~af>wowK4*A*"
            "m&57xw#>nV6zt=bJA9}!NMznuCX?7R5ILH0?;)Kk2%}Q;HqiMd3YPAHgC;#WnmkqHvi~xr5#{th#wDY8tP5+U<{pV=`aUC"
            "y>uJfQg{Ol4WThKMD{jLt?JGL`?8(J!<x*eIaGD$@fPJX0Qc<;-kNMduP&c9m<C*T9@AiQ&mWEkpxZlHh^$jT+j+VeIm9y"
            "7v4Q=?=!upZO_n*2Pq0lL<CD$m(={ifS7RMFO&Hsc$?9R4FnV?VzI`5z9_e?R#s1NUT4n=1YS7d%k1@w!6RsN$K&yw3IW!"
            ")|95aDF*mnc!<;Mav@E)*3XWtAgl{|hp3G}LJ(^&w3EO4;ur%INa36E^D7%O7||LArV8^F6?kDqk`hNiMgga~kH9b4(epS"
            "f<i0vH;>dfjpbKyBlIJ5*u}vDutf-28aJ9hzeUGnLTlc%)>r<fIm~<I3*=cWic{7hhIyVh<+NNKD5gZ}ng6%=GXol|u9Wn"
            "d!I~+2zGC68(H6`O5}tLfg7jMZ43Nb%sphkGzAm2Myw+C)S?POK+Sq*gcX58<Ub_c@3R$j9!)BcT2_nlc54XOOhD9aDIJC"
            "2~TIHpHSW!JsKYk(R)9x+ZvX`C5)f7f{h;P#?`iQjYpUNj7>wdM&skY<#SZTd>8z>qX3-P1oYZ(Gh06M(>JCI4(n{6fy)u"
            "CVfMe^u)=oL?K>*~HJ%F&Q*Y~`cHIc5USDun*LSX)kO8*lt`)b&0nm+f!3LAxX~$28*VurH2LQFpHyTe1ETEfs0yKukXmS"
            "NyYx4(;s3peuK-Yc)nx4-`Un~=&wGjbKtPX;sYD4;-(X@nN1jdd6Xn#%M>RnSONuza?1fXdEV8I~r)|3oPM$5tkAor>P9t"
            "_^nlVRCtceMi0)oNgPUyl4lMnmv7f?m{@<F29)TzO=T#xBwbde!sSowa6T_4o*YrTKc`rV@{m08*Spkv6EZ8PN|!TT^1JG"
            "Syo{M;)mv{LDZ+<k=a~4;4f_K@#x@Y35%ZOagVUdELA$biAE6;vtB<55_lJUw=q`f1vY=y4Sqn;D2!=m)`pK8G1IVMSM&)"
            "!(;$$Qx&lX)TJw;3V1rMaM9Dw@X&Qt?x_;arY-g^qs68z?Op^UYB`&}85Wy9nod-soi!VcD?NaJu{&!vY;|3<v!(&DX5(("
            "x0fw_CA_isx3UFxL=J@<{*0jKa(GyUx!yC5k?^?lgFV0~1prvd9P}w5zh8^cQ3rA?)`Qw@!fj8_rV>M&b47!i;4X&~vghe"
            "?F;4iD)6-lAxb2)++iM&U)x{jBv;4nJ!$zk;5lf&So-#*^l$W-$L7d7o(`oi_d38CvXug6XZ#exb47m?y|;C>hP5p}P5BJ"
            "c)CkvDIKsdgd!Lt!)k9Lr8C0jo7dAQ-I(1ORGW0Lx$2rD(y?O~)tzt&srKwQ8qRkky9UkE->GmTmxAMXEXHn}27yIjeSVG"
            "y$l;5O@zxM6?;`J_08e)AO`1hGq4<H}s#qq5td+{bz50f4up3YYPtP*$hAw%}s`Y3Ws+a8BzVJ@NBpE`gG3&5jC(1hjxpJ"
            "4=Xqkl`tY|VHKY28g1FGhY?W`tMF!*Xy@@*AEI4;(DHU35BI4ZXQ>#a8*y)4=7m&t{GDyO@vg!%PIa%sH9q`%#v5Et&%ez"
            "BeI0+*PxJsh(gP?W^0kJ+J!lzE^#JkW=D|JndBu6Kufv^jjey5_7&k@+G{sc&lJg)7z+*fB&4<;_a#|?{y7y*Byruz(NdW"
            "J`H)JsJ8U2<rzj=dc25kg<<oXH1qB(qffO}dx8Bq6T(@>zAEjAw@?LPEgdpqb{V;7STjff|FA|CN8+|ez{rn_c|c*?KvLh"
            "~?BG-9zVKh6{JJYV6XE<WLP`|+NLM=K(p_K8mP;Y83TkfJt$PW0h=NKu7Pdiy#^9<NGAw9mIKf7W~}f`(j#2x$kIe>FA`1"
            "JatGW0|pWMmuA{<2+Q-WjsW0^nLiBx%_8}-U861Opo8PYDvl&kdT{y)9vcjoYKvkxnjS6Mw<x>p3$ymPM*T6gFaG;_+qBh"
            "H$eAx#`)U<4PBv{I(7Fz-J4Apk!tqX?dUS5jxiMorMD!hFmuEc5iPM5PGE*T5{;Pj<$;exw8mEWi)n!+q6xOb7hK~DHx?("
            "*@u^G)@d_94j<Onh61=;+{GhIOw&CtsBHDQ?J-j{(ZF+b`ojES5(t8^<Pbkws3KxDZR5~y#+^I7G>0JP9qK%<O8LrlqfOa"
            "5rw$fS%AOT~5-betk?PBy)bD$mCfCggaSa}0<KmpJJRo_b|Y;)B-rs9)D-H0P_+!73+4FulNsYYM7QQ0!{;{`mN!<$pXg+"
            "(M20UVZ6{(z=;-B_ThyLGq&k!X7F>u?vM#Xz`hf=5%r326FgFgi&!Q=t3$iF98-q3$bU-MgXfQ7{z_P;t(ZR--Q5*bbKTm"
            ">FfqyU<E#Saf|()ilm2dZ(f8Wj#;5@sanoMf^F@^4_+jK)|=TVsWRCc{ntuf1&p{k=qW!5Fh}Z*X$n+iUEy@c_Ou68qoL{"
            "&~9l!V`YHhKd4OuAwczKx<>#3Xb7JV)31;i&~O5DRr~7m_-UTW=6zc+$_BO%!FCTLfCha3MSxe`?vD|WCb!)qV<p!O$N-u"
            "Y^FQtw-4cg>Ak7zilhfN;TgW}2<z27oxCS)6A+>w_h}m~t_k~w->{R61FVOPYtus^$pc&0vKMN@xakq3Mt)8&q)}5U$L~C"
            "axK?--HgeRSk!^>)(P-7`?OY0#T;bx4%eg61pXK%45m`9N@rvSQ<13*D$K!-{Lj5`Hj;3<~0PE`hI>?T;LL<cN@rMI;>UL"
            "E5ZZ$S@}paI>MGO)b`-9t_Rj(6@me(;QZ7-U}^h_e7Vi8gzTvH@7$>j=N9aBWt#bH`SH82ZC!PMnzF()4y-cisSKJ24;Sj"
            "&UzxXaf?H04?u@v6GLMvD5lN*C)2S@dO@CSx<l%enGT+(&~siQ9v^m&I$$s5(6DYp{wkKPDlr4thk#;wcb3e#z3)VN(eBZ"
            "<-_urq<dRh3w0Xa#^sFAYcQ;hIIleb=#&q@0W+W@B*0G9bl$&zaWRSDs#=S?dj@1_1DL7W@$Y<1=DFAWh++f-VuVY*Yd8="
            "iTt=}sl+4(D3~2Ycf9Ys>|5j*z1|+bq2f7I8yaeZ92C^NPACSIH07-BI%e(MgC^5Pv4AVfeOcQx8YFNWBR=ba5O(yV*1zv"
            "to_nI>n_?1G&UQz|?fwY&<uNdFkq4C`uzCyHohOBW>cEdVw6}G}Jv=T<Oiv{lE-)fkV;YW<;dhuy{uZWv>26Xcdpr?}k16"
            "Hc0n|JTgfg@`(2Vn79J#OI{;9>{h<sJeo6#z~<qIh&a&j2ql0PqF_0hR;6@mJ5dl4n3y@(M3EMm1_~0My)?ZJWghXL&3q0"
            "3}9y{z2WsgRhXc@CpN5_{j0QcIF<WISxQ~?F=mM!1eoe<{lg;3S`{|SUwt$abnhr->`!}aNJZR&#jQZ{gZe%*2Ijvd~g8j"
            "HeOK#HwU$D-@Y20e9OC4<6QREOo_{=aL-X}H@N4xznVHba2#xQ#arvPQp0EgdMepJV5MqWx0M=30E&46&RV605!HCZ4S-k"
            "Nnz;*$e>5&M1FV}$s6GKueQLHz7XQxllL-J%CIGyX&}sxS8!bBk0F^$1uIIPxXhv(V2H;i=u)H@%mS>}7c?O{68DM$)uN*"
            "l>D}aWe>-p=BoMu<b&&=Rx*4`qnsYD)9p^+-eN7~?~rRF1aH77N$ViQq+YBeH<QFh%pMnvOSt2vC8h&nlJfR&tQ-cwpY5e"
            "9eo3Uhz*VBX;RqvqClg_m#dS!VYvvwN1=J<IH#Wp>Xp+x%f#`v$1h0BE^)9%;LS;~(v@+&g7^cd%|M(Q@yU?Hypma)(E4C"
            "$PQS!w=%E$IYMC)72jUo@!c0Y+@Dd>-ag>?hINxJODR%faMK4zK+f5HogDH^#uZN*!9I~mtf})@L|5OQq386DC7YAWwpnx"
            "Xrkj2I%0hjd5`LJb7AXo&j#qavyX_*z6O`m_UGDhBWD{t6IKVhR1d&L4xR~FElz#_x<^0K$q(T8+j{KNa66q;qO0?R=ev#"
            "<jJO~VPty<xbq!$ocXr%YH=sSv!19Kk*fb4H@9Bxzc;2N0Lrfc4V2vMvHGTxv_z_reCr$ruZL!2gKAjOobJOXp(YdrT(gr"
            "<bhi`#&eVz`an9{JXwV{AHl^yp86ZL4>bw9OG%>Ryz5^(P*kAy8No@D@dmLZ^~GilOhwdR&I0G?$4;?-fr2H;tyO~2l2V7"
            "l%Oz!OWGya~YXEI*_)^Uw@$^$vCf@a9;?gn|NC_4%0_Yis`9(8mC%j+qnYdarHGlvLy!>eN|CHCqTdAW1oTa=aZhW3!9Nj"
            "7`L2Oq==YED`+|ZOT{Q1Fe|f?H*sE9xXe5aB1+*bpLv~j@sY_kpwXR1`Rm?5?t%AhTO7=qk95COVGR+v@!tbL+dYmSpe#!"
            "`6|Rg>n}0TVjz5Vu)H~TE5C^LEq?J7P#w&bO0<4f*8G=i{*^$QzqvH7H-O514>Y}{G{3554|%!djn;EBk4jzc-XvNv88;@"
            "8#(HmMJF%rNg~(Z%b)H7+W>#~(f2Twm09sm`{#RCuXtK5u6kR~?n2-Gz_p%$T**wT?>a88%23Kqv<5=wt?$+CE0R5viOsq"
            "mwx3_M)v8}bosd49Q5kxwo!}P3G3#4TWqyy59m@r3DLSbGOpKbV4eBe`5R)f)4im2Ij>34&oAkH<Q7oNWecmU8Afh#9fFR"
            "+Wj1$2bvwnOug4KU25Y}|44k${9TETsO-o0O}!)e<V<QOW^zsQz@X#d-vij(L=6fc>aR<p5H;9vD7r)Eto_=_uWRo|_?@h"
            "@xd-?Rmr7W1XHHwu(3|MgRcN@<YINWadI`&Nt_L0yrw^ajY?*Q_W>QD1OK8XBN;iCKY!M$Q;-2^i+c7O*^s0!oaumj0GtB"
            ">uQN3z*TCe8Aua!F_qrf+T6EKMBje9KUtjaPa3EDlgH`)Byzf#ym-s-D1Zio-!4BWCMfAQH?HIW-8@9~<}ormO3YH+kAA5"
            "6e$fl_5>*G(v<R5s#rjAEAAtHjfxp1+`W4V4G8+{Ju2}A!@)w(WFYePY5ciXN;pOAzKskyGP*Lx&Gbv3`(VgRjcv>Xlaq*"
            "!zq!RI9N~E+m1vA@z(Da%!k^&XUQH^cnI3rT_pQ1Y=DhpplFZtFm(ehboC9>-jTmtsdYjN4N=VXUHXFKdU-C=(QtPM>9Q>"
            "s};I>V}$^_XR3G+e4SJO~KacqrHby0<3w`CfUmH2{}*NAf{$!Epr~K%-YZ^^5>5x4ow1GXS*Q_NtUK8jupRUzKMjl_~2K("
            "DC=z>Q<P}1cFPAuPKq1=LXblgdXq)Ju<XB|LMDXR6w_wHRac90j5fNu&q+>^#DwUWdfl2GZ7Qs8>1>&5^nx(A@B7jK-omV"
            "#7d1BOR57NuLy9w0yzGi8|k<VC>>Y(yOEB|!13m!q<;M;t6%>~>(_ts`t_g0e*Gu2U-yJ}Barfzc`~~hh#N(3;gd(%b$yt"
            "K`fx}3Hm)w486H16>?qu9I_xOaBKpWIJ2K0T%(5fpB?XX}9w{{`faZIoETny;xT!u;X3;)U-cSIEwvjT20vvx^Bn$=E-s%"
            "&Qa->|MeWXmG0Q(1ce<E3E_cT!@Q1$nvyr4u9-y`S$Bs$)!l=QQY2yp_6w3|ZYvYE1A_L;OGOtYlkOi3>LBrml96dcM5#F"
            "9vK*_HpNJ2?IV+_5NZPGW@l!wB<-5#|pg%$&(mXnGfWZg0|Vh@!<Q8zs?+fr><vede^0edZ*PedcVBedY|0edbh-Lae!R2"
            "1WZ0j|_d~T!||uKU@sHXbz-Jteo3$<>ZFTvm079#QPVN;4I2lr|g9*r!QPNf8qK`O}Kt?6Rw}+gzG0e;rdBJxPGz_uAgLs"
            ">nC&I`bi47ep39cpIm<HCx74i$<xOaCVb~k`SH3Pw0VMt(4lJDcS?DOOKn;XJ0-UR5GUH<x=@oeAc?tC#yS8^&`vq)`p!z"
            "hcBP;aNGaGk+Z>SwcSpWCN0NCvXL9R1XJ6|lWg>%AP`#6KkpXB54h=%A7LJI1=r1k+kyZ>q19no<FaWLS^B32L`^mY#`pH"
            "SP`pN08z)-Yx^vhWH<{+wt(GNiUd{fpWyKQzUxo>hS_M5U9_3P?C8W4Gf`pwyU`u)*~Z_Z>hO3DNSpd5K6<$}SRC~ZbbnP"
            "C7Zc}7XeVF0FoC(^@Mw9sV=#*(tXjFNJ@jN<VuXicP9871F)8YO2I86}c|05xX^a3Afx0F;she4)9ixs?%gRf}XFCMz$b+"
            "Ndd)2X0Hza5d^*2#-;7LX3w(9T_!8CXSkuJ3JIQ9Ei9pk9=iy<SVNqUs)ZzrdmKp><vNJ%Oa}+BEB^1EoDs@%@ZV4g5|AA"
            "NgJDIH!yH~O^)WbA<)i9J3!R^<+ZwUI9k5m|6UxI2TX=su>R=jw*BbowmrdCN!+9#{V!a71dtG;ryKJC;)|Xx#*dzCYon("
            "t>!YX3=%c4==Hus%;P|;CIDYO3j-GE~3y}$NpNu1Bnk;vnG4tY>d2!6VIA*%H3?N>Z=}Izy`aaXmV_X<f-)FiyJZ8ESJZ8"
            "G?J7&7bJN(*9Nyy)quE7d%qE@<$iUlcQwEiL<c`V-gFMK8q?8;XT$I6!s$I2H8iKtUzOvLg#UE+g)7t14#o6>IQ+iYX!+g"
            "@Ym`(0z_J6wZt${hKVZdrjnxfzb*ccu)$<x}`fTqGJNU+fttU&+BL;EpqHx~T%eE&+9EqbPhPZgY&AFHMY_uPw}yV*Vk4*"
            "nfbi7RuSQJ)&W0%#tJ7ABymCtaGY602G-3?BT4*5k9Ls!Uc}MtvkaJ3{{KR=80e<EUj5{nDDIGGdx=gSS4VB%$5RHXG@W&"
            "1XI-_5_KY`1?vjCtQypEwB~F%>~iM#l$qmGW{yvp3P~vdVbCLBgL;Y<oZVvr1*kV7vTk_`W=wPci)A>w2kRL)F|Xa-Y-nh"
            "N(GjKYRhNWwFr>Z!L{!=wDJqTNswBeA=J<<qG5}8`(0-Ob6NltEQs@{iA1OiZNI_k5q;Rb{QXtm+30Rmv0SogdU|~+)9BT"
            "mGCB$5Lnpd9Ym8W^7U?Tu6!j+<k0Mx&gVuj|)34m7$_L(b%@ywM1bmmH-H`5)XB_Y0Vr%0B$GiUC<@B_`w__o4l(g2+lt}"
            "x-#BA=e@sh^iIqXi&&XOY@+fD=~9en-Uf@IPc(HG997{vVG5kbEoa=Rd8$Cc)JIt7mik>e;NmWVtE;H(oKaIhH7%s@0bW8"
            "ppiMYbIOcn#qW`ek>yE$0D+REFx<s%huY-WVLp(MJ+!YmV`JQhlb4pkl$_x99rAg%?JBkXa+9;>9DygMT!+Qh9VhI-UtH-"
            "Y+{m1X*>oNPeGQ&&$x=QBS#!!U~_x<z<)oTWyb"
        )),
}


def reflection_orbit(point):
    ans, layer = {point}, {point}
    n = len(point)+1
    while layer:
        layer = {act(simple(n,s),v,1) for v in layer for s in range(1,n)} - ans
        ans.update(layer)
    return ans


def coarse_weyl(x, p, m):
    """Read the high Weyl multiplicities directly off the obligatory coarse column."""
    z = coords(x,p)
    a = tuple(i//p for i in z)
    r = tuple(i % p for i in z)
    check(min(a) > 0 and sum(r) < p, "lower interior alcove")
    head, rep = m.split(x)
    out = {}
    for t, q in kl(head).items():
        zz = coords(mul(frob(t,p),rep),p)
        owners = set()
        for v in reflection_orbit(r):
            dif = tuple(h-k for h,k in zip(zz,v))
            if any(j%p for j in dif):
                continue
            nu = tuple(j//p for j in dif)
            if sum(i*(h-k) for i,(h,k) in enumerate(zip(nu,a),1)) % len(x) == 0:
                owners.add(nu)
        check(len(owners) == 1, "disjoint regular residue orbit")
        nu, = owners
        if min(nu) > 0:
            val = sum(q.values())
            check(out.get(nu,val) == val, "singular coset constancy")
            out[nu] = val
    return out


def interior_checks(p, stop):
    mat = Recursion(3,p)
    count = 0
    for x in dom(3,stop):
        a = box(x)
        if min(a) < 1:
            continue
        z = coords(x,p)
        r = tuple(i%p for i in z)
        if sum(r) >= p:
            continue
        c = coarse_weyl(x,p,mat)
        check(c == tilting(a,p), "coarse read versus translation on the facet")
        upper, = (mul(x,simple(3,s)) for s in range(3) if s not in desc(x))
        check(box(upper) == a, "upper partner box")
        s, = desc(upper)
        t = desc(x)[0]
        check(star(x,s,t) == upper, "box star")
        paired = {}
        for nu, h in c.items():
            yz = tuple(p*j+k for j,k in zip(nu,r))
            y = lift(yz,p)
            twin = star(y,s,t)
            check(twin is not None and box(twin) == nu, "translated box star")
            paired[coords(twin,p)] = h
        check(theta2(coords(upper,p),p) == paired, "upper-box coefficients")
        count += 1
    check(count >= 1, "interior witnesses")
    return count


def nested_boxes(p, k):
    for a in range(p):
        for b in range(p):
            s = (a,b)
            kap = tuple(p*k+i for i in s)
            c = tilting(kap,p)
            if min(s) > 0 and sum(s) != p:
                roots = reflection_orbit(s)
                if sum(s) > p:
                    roots |= reflection_orbit((p-b,p-a))
                # All shifted Weyl labels are strictly dominant for k >= 2.
                predicted = {(p*k+i,p*k+j):1 for i,j in roots}
                check(c == predicted, "six/twelve translated weights")
            check(all(v >= 1 for v in c.values()), "positive Weyl expansion")


def gt_weights(nu):
    """SL3 Weyl weight multiplicities via integral Gelfand--Tsetlin interlacing."""
    a, b = nu[0]-1, nu[1]-1
    wt = Counter()
    for j in range(b,a+b+1):
        for k in range(b+1):
            for i in range(k,j+1):
                x, y, z = i, j+k-i, a+2*b-j-k
                wt[x-y,y-z] += 1
    check(2*sum(wt.values()) == (a+1)*(b+1)*(a+b+2), "GL3 dimension")
    return wt


def dominant_sign(pt):
    # Three epsilon-coordinates, up to common translation.
    a, b = pt
    e = [a+b,b,0]
    if len(set(e)) != 3:
        return None, 0
    parity = sum(e[i] < e[j] for i,j in ((0,1),(1,2),(0,2)))
    u, v, w = sorted(e,reverse=True)
    return (u-v,v-w), (-1 if parity%2 else 1)


def satake_check(kap, p):
    c = tilting(kap,p)
    candidates = []
    for res in sorted({(1,1),(p-2,1),(1,p-2)}):
        z = tuple(p*i+j for i,j in zip(kap,res))
        if coords(lift(z,p),p) == z:
            candidates.append(res)
    r, = candidates
    offsets = reflection_orbit(r)
    weights = Counter()
    right = Counter()
    for nu, h in c.items():
        for wt,v in gt_weights(nu).items():
            weights[wt] += h*v
        z = tuple(p*i+j for i,j in zip(nu,r))
        for y,q in kl(lift(z,p)).items():
            right[coords(y,p)] += h*sum(q.values())
    lhs = [Counter(),Counter()]
    for b in (0,1):
        for wt, m in weights.items():
            for off in offsets:
                val = tuple(p*(j+b)+k for j,k in zip(wt,off))
                z, s = dominant_sign(val)
                if s:
                    lhs[b][z] += s*m
    check(not any(lhs[0].values()), "finite-invariant term annihilated by sign")
    check({k:v for k,v in lhs[1].items() if v} == dict(right), "Satake alternation")
    return c


def matrix_checks():
    for p in (3,5):
        for n in (2,3):
            m, e = Recursion(n,p), ident(n)
            for j in range(1,2*p+2):
                q = quantum(p,j)
                check(any(q) == (j % p != 0), "quantum integer")
            for s in range(n):
                g = simple(n,s)
                check(m.mix(m.matrix(g),m.matrix(g)) == m.matrix(e), "matrix reflection")
                check(exotic(frob(g,p),p) == exotic(tuple((j-1)%n+1 for j in g),p), "twisted action")
                for t in range(n):
                    h = simple(n,t)
                    a = m.matrix(mul(g,h))
                    check(m.mix(m.matrix(g),m.matrix(h)) == a, "composition")
                    check(qmatrix_product(exotic(g,p),exotic(h,p)) == exotic(mul(g,h),p), "exotic reflection")
                    for r, (v,z) in a.items():
                        check(mul(r,mul(g,h)) == mul(frob(v,p),z), "entry reconstruction")
                    if n == 3 and s != t:
                        check(mul(mul(g,h),g) == mul(mul(h,g),h), "finite braid")
                ring = m.group_ring({e:1,g:1})
                check(all(sum(z.values()) == 2 for z in ring.values()), "group-ring object")
            check(m.group_ring({e:1})[e] == {(e,e):1}, "group ring identity")
            x = word(n, (k % n for k in range(2*p+3)))
            check(mul(inv(x),x) == e and mul(x,inv(x)) == e, "periodic inverse")
            check(kl(simple(n,0)) == {e:{1:1},simple(n,0):{0:1}}, "simple column")
            check(exotic(simple(n,0),p)[0] == (n-1,qsum(p,[(2,1)])), "affine seam sign")
    check(qsum(3,[(2,1)]) == (-1,-1), "cyclotomic reduction")
    check(quantum(5,2) == (-1,0,-1,-1), "cyclotomic quantum two")


def a1_checks(stop):
    for p in (3,5,7):
        m = Recursion(2,p)
        cols = [word(2,(j%2 for j in range(i))) for i in range(stop+1)]
        for i in range(1,stop+1):
            hi = coords(word(2,(k % 2 for k in range(i))),p)[0]
            rr = 1 if i % 2 == 0 else p-1
            check(hi == p*i+rr, "dihedral weight")
            dk = digits(i,p)
            check(min(cone(m,{cols[j]:1 for j in dk}).values()) == 1, "rank-one full block")
            check((min(cone(m,{cols[i]:1}).values()) < 0) == (len(dk) > 1), "rank-one negative block")
            expected = sum((bracket(j) for j in dk), Counter())
            check(expected == rankone(i,p), "tensor versus reflected weights")
            check(tilting((i,),p) == {(j,):1 for j in dk}, "singular A1")
            check(theta2((hi,),p) == {(j*p+rr,):1 for j in dk}, "dihedral generations")
    check(digits(1,3) == [1] and digits(4,3) == [4,2], "rank-one controls")


def box_checks(primes):
    for p in primes:
        m = Recursion(3,p)
        W = dom(3,4*p+2)
        selected = [w for w in W if min(box(w)) >= 1 and max(box(w)) <= p]
        check(len(selected) == 2*p*p, "first square count")
        links = 0
        for w in selected:
            a, b = box(w)
            z = coords(w,p)
            check(act(w,(1,1),p) == z, "weight action")
            mu = theta2(z,p)
            ans = {z:1}
            if max(a,b) < p and a+b > p:
                y = tuple(h % p+p*j for h,j in zip(z,(p-b,p-a)))
                ans[y] = 1
                u = (p*p-z[1],p*p-z[0])
                check(all(coords(t,p) != u for t in kl(w)), "reflected standard must be missing")
                check(min(cone(m,{w:1}).values()) < 0, "single column not excluded")
                low = lift(y,p)
                check(coords(low,p) == y, "same regular orbit")
                check(min(cone(m,{w:1,low:1}).values()) >= 0, "two-column cone")
                links += 1
            check(mu == ans, "singular square prediction")
        check(links == (p-1)*(p-2), "nontrivial square cases")


def deep(p, a):
    k = p**a
    center = p*p*k
    top = (center+p+1,)*2
    roots = {(1,1),(2,-1),(-1,2),(-1,-1),(-2,1),(1,-2)}
    expected = {(center+p*u+1,center+p*v+1):1 for u,v in roots}
    check(theta2(top,p) == expected, "deep first-generation multiplicities")
    matrix = Recursion(3,p)
    x = lift(top,p)
    head, r = matrix.split(x)
    check(r == word(3,[0,1,2,1]), "deep leading coset")
    obligatory = {coords(mul(frob(y,p),r),p) for y in kl(head)}
    vert = {(center+(p+1)*u,center+(p+1)*v) for u,v in roots}
    check(obligatory == vert, "deep six block vertices")
    for u,v in roots:
        y = lift((center+p*u+1,center+p*v+1),p)
        cover = {coords(z,p) for z in kl(y)}
        check(cover.intersection(vert) == {(center+(p+1)*u,center+(p+1)*v)}, "vertex owner")


def smoke():
    matrix_checks()
    satake_check((2,4),5)
    a1_checks(12)
    interior_checks(3,11)
    box_checks((3,))
    deep(3,0)
    e, b = ident(3), simple(3,0)
    check(box(spiral(2)) == (1,0), "wall convention")
    check(kl(spiral(2)) == {spiral(2):{0:1},b:{1:1}}, "sign quotient")
    check(len(dom(3,8)) == 25, "dominant alcove enumeration")
    check(star(spiral(2),1,2) == spiral(3), "string action")
    check(star(e,1,2) is None, "string domain")
    labels, merges = balls(5,88)
    for z in [((4,1),12,0),((1,4),21,1),((3,7),88,8)]:
        check(labels[z] == 1, "published billiard label")
    check(merges[1,(5,5),88,8] == 1 and merges[2,(5,5),87,7] == 3, "type II/III merges")
    check(list(inside((1,4),21,1,5,33))[4] == ((4,4),33,1), "alternating flight charge")
    check(reflect((1,0),2) == (0,-1), "highest-root reflection")
    check(reflect((1,0),0) == (-1,1), "simple wall reflection")
    check(list(inside((1,4),21,1,5,37))[6] == ((4,2),37,1), "reflected flight direction")
    q = candidate(21,labels,lookup(23))[lookup(23)[(1,4),2]]
    check(q.get(-1,0) == q.get(1,0) == 1, "first reflected grading")
    check(wallrun(3,True) == (16,17,None), "first nontrivial wall")
    m = Recursion(3,3)
    y = word(3,[0,1,2,1,0,1])
    check(candidate(8,balls(3,8)[0],lookup(9)) == {spiral(8):{0:1},y:{0:1}},
          "independent modular example")
    check(min(cone(m,{spiral(8):1}).values()) == -1, "negative witness")


MUTATIONS = (
    ("affine inverse", "z[j] = i - k * n", "z[j] = i + k * n"),
    ("excluded finite step", "if not minimal(t):\n            continue",
     "if False and not minimal(t):\n            continue"),
    ("affine seam", "z[0], z[-1] = 0, n + 1", "z[0], z[-1] = n, 1"),
    ("window length", "abs((w[j] - w[i]) // n)", "abs((w[i] - w[j]) // n)"),
    ("dilation", "n*p*((v-1)//n)", "n*(p+1)*((v-1)//n)"),
    ("undilation", "n*((v-1)//n//p)", "n*((v-1)//n)"),
    ("group ring content", "rows[r][entry] += c", "rows[r][entry] -= c"),
    ("side of multiplication", "self.split(mul(r, w))", "self.split(mul(w, r))"),
    ("cyclotomic seam", "(-2*((v-1)//n), 1)", "(2*((v-1)//n), 1)"),
    ("cyclotomic modulus", "v - arr[-1]", "v + arr[-1]"),
    ("quantum spacing", "i-1-2*j, 1", "i-1-j, 1"),
    ("coefficient product", "a[i]*b[j]", "a[i]+b[j]"),
    ("descent grading", "else -1\n        for k", "else 0\n        for k"),
    ("canonical subtraction", "polyadd(out, t, k, -a*c)", "polyadd(out, t, k, a*c)"),
    ("cone triangular inversion", "block[t] -= c*sum(poly.values())",
     "block[t] -= (2 if t != y else 1)*c*sum(poly.values())"),
    ("dihedral reflection", "k*p-r]", "k*p+r]"),
    ("quantum tensor weight", "out[p*a+t] += c", "out[p*a-t+1] += c"),
    ("labelling axes", "for j in reversed(range(n-1))", "for j in range(n-1)"),
    ("small wall step", "plus(a, dirs[0]), b+2", "plus(a, dirs[0]), b+1"),
    ("rest valuation", "b+3, t+1", "b+3, t"),
    ("giant displacement", "plus(c, h, p-1-j)", "plus(c, h, p-j)"),
    ("giant label", "jumps[c].append((v, b+2*p+1, t+1))", "jumps[c].append((v, b+2*p+2, t+1))"),
    ("merge rule", "shared if shared else batch", "batch"),
    ("wall test", "b in enumerate((a[0], a[1], sum(a)))", "b in enumerate((a[0], a[1], a[0]-a[1]))"),
    ("flight sign", "sign, label = -sign, label+3", "sign, label = sign, label+3"),
    ("reflection", "(-v, -u))[h]", "(v, u))[h]"),
    ("candidate window", "(i, i-1, i-2)", "(i, i-1)"),
    ("negative Laurent term", "polyadd(col, y, -t, c)", "polyadd(col, y, t, c)"),
    ("singular multiplicity", "stab = (1, 2, 6)[walls]", "stab = (1, 1, 1)[walls]"),
    ("tensor residue", "k % p for k in point", "k % p+1 for k in point"),
    ("star descent", "== pair-right]", "== right]"),
    ("finite alternation", "(-1 if parity%2 else 1)", "(1 if parity%2 else 1)"),
    ("rho shift", "p*(j+b)+k", "p*j+k"),
    ("interlacing", "range(k,j+1)", "range(k,j)"),
    ("coarse witness", "out[nu] = val", "out[nu] = val+1"),
    ("cone bound", "(hi-neg)//c", "(hi-neg)//c+1"),
)


def mutate(src):
    before, sep, after = src.partition("MUTATIONS = (")
    check(bool(sep), "mutation boundary")
    # Only the algorithm (before its independent test suite) may be edited.
    impl, marker, tests = before.partition("def matrix_checks():")
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "variant.py")
        for name, old, new in MUTATIONS:
            # Some formulae occur in two production functions. Mutate the first owner only.
            check(old in impl and old != new, "absent mutation owner: "+name)
            modified = impl.replace(old, new, 1)+marker+tests+sep+after
            ast.parse(modified)
            path.write_bytes(modified.encode("ascii"))
            flags = ["-B","-S"] + (["-O"] if not __debug__ else [])
            r = subprocess.run([sys.executable]+flags+[str(path),"--smoke"], capture_output=True, timeout=30)
            check(r.returncode != 0 and b"Traceback" in r.stderr, "survived: "+name)
    print("physical-source variants killed: %d/%d" % (len(MUTATIONS),len(MUTATIONS)))


def main():
    if sys.argv[1:] == ["--smoke"]:
        smoke()
        return
    if len(sys.argv) == 3 and sys.argv[1] == "--figures":
        for p, (cap, _, src, h, _) in CHARTS.items():
            file = Path(sys.argv[2],"AffA2-%dcan-Wall2-Triples.pdf" % p)
            buf = file.read_bytes()
            check(digest(buf) == src and digest(packed(decode_chart(buf,cap))) == h, "plate decoding")
        print("4/4 original Jensen vector plates verified")
        return
    if len(sys.argv) == 4 and sys.argv[1] == "--scan":
        p, n = map(int,sys.argv[2:])
        check(p >= 3 and n >= 0, "scan limits")
        sys.setrecursionlimit(max(1000,10*n+100))
        labels, merges = local_full(p,n)
        print("candidate cone only: p=%d i=0..%d records=%d merges=%d" % (p,n,labels,merges))
        return
    check(sys.argv[1:] in ([],["--mutate"]), "usage: [--mutate | --figures DIR | --scan P LENGTH]")
    src = Path(__file__).read_bytes()
    code = src.decode("ascii")
    check(b"\r" not in src and src.endswith(b"\n"), "line endings")
    check(max(map(len,code.splitlines())) <= 115, "line width")
    for node in ast.walk(ast.parse(code)):
        check(not isinstance(node,(ast.Div,ast.Assert)), "forbidden arithmetic or check")
    smoke()
    a1_checks(90)
    box_checks((3,5,7,11))
    for p in (3,5,7):
        deep(p,1)
        nested_boxes(p,p)
    counts = [interior_checks(p,48) for p in (3,5,7)]
    for p in (3,5):
        for a in range(1,p+1):
            for b in range(1,p+1):
                satake_check((a,b),p)
        k = p*((p+1)//2)
        check(satake_check((k,k),p) == {(k,k):1}, "quantum Steinberg separation")
    print("SL3 singular-to-regular Satake sandwich: 34 small and 2 Steinberg separation checks")
    high = (3,2,3)
    pt = tuple(7*k+1 for k in high)
    x = lift(pt,7)
    ans = {high:1,(2,2,2):1}
    check(coords(x,7) == pt and tilting(high,7) == ans, "rank-three quantum tilting")
    check(coarse_weyl(x,7,Recursion(4,7)) == ans, "rank-three coarse witness")
    print("A3: p=7, high digit (3,2,3); two columns certified")
    print("global interior bound: both triangles, lengths <=48, box pairs=%s" % counts)
    print("rank one: independent tensor, quantum translation and digit checks; i=1..90, p=3,5,7")
    print("interior first square: p=3,5,7,11; six-vertex fixtures: p=3,5,7, K=p*rho")
    for p in CHARTS:
        cap, count, diff = wallrun(p)
        print("p=%d examined=0..%d forced=0..%d first-modular-divergence=%s" % (p,cap,count-1,diff))
    if sys.argv[1:]:
        mutate(code)


if __name__ == "__main__":
    main()
