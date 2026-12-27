"""Independent referee checks; no input files or third-party dependencies."""
import ast
import itertools as it
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')


def ck(condition, label):
    if not condition:
        raise ValueError(label)


def inv(p):
    out = [None] * len(p)
    for i, j in enumerate(p):
        out[j] = i
    return tuple(out)


def lengths(p):
    ck(sorted(p) == list(range(len(p))), "permutation")
    seen = set()
    parts = []
    for i in range(len(p)):
        if i not in seen:
            j, size = i, 0
            while j not in seen:
                seen.add(j)
                size += 1
                j = p[j]
            parts.append(size)
    return sorted(parts)


def norm(a, b):
    lookup = {v: i for i, v in enumerate(a)}
    return tuple(lookup[v] for v in b)


def move(a, b, side):
    if side == 'B':
        y, x = move(b, a, 'T')
        return x, y
    j = b.index(a[-1]) + 1
    return a, b[:j] + b[-1:] + b[j:-1]


def mirror(a, b):
    return b[::-1], a[::-1]


def split(a, label, added):
    j = a.index(label) + 1
    return a[:j] + added + a[j:]


def split_check(nmax):
    total = 0
    for n in range(1, nmax + 1):
        a = tuple(range(n))
        for b in it.permutations(a):
            p = inv(b)
            for i, j in enumerate(p):
                for k in range(2 * n + 1):
                    extra = tuple(range(n, n + k))
                    aa = split(a, i, extra)
                    bb = split(b, i, extra)
                    perm = norm(bb, aa)
                    ck(inv(perm) == norm(aa, bb), "inverse")
                    if i == j:
                        ck(lengths(perm) == sorted(lengths(p) + [1] * k), "fixed split")
                    else:
                        if i < j:
                            lo, hi, pp, cp = i, j, p, perm
                        else:
                            lo, hi, pp, cp = j, i, b, inv(perm)
                        keep = [t + k * (t > lo) for t in a]
                        got = []
                        for t in keep:
                            v = cp[t]
                            for _ in range(k + 1):
                                if v in keep:
                                    break
                                v = cp[v]
                            got.append(keep.index(v))
                        want = [lo + 1 + (v - lo - 1 - k) % (hi - lo) if lo < v <= hi else v for v in pp]
                        ck(got == want, "return-residue")
                        ck(len(lengths(cp)) == len(lengths(got)), "lost orbit")
                    total += 1
    return total


def corners(a, b):
    # Flattened suspension: only internal boundary vertices contribute one half-turn.
    d = len(a)
    span = d + 1
    parents = list(range(2 * span))

    def root(x):
        while x != parents[x]:
            x = parents[x]
        return x

    def join(i, j):
        parents[root(i)] = root(j)

    join(0, span)
    join(d, span + d)
    for j, v in enumerate(b):
        i = a.index(v)
        join(i, span + j)
        join(i + 1, span + j + 1)
    weights = {}
    for i in range(2 * span):
        r = root(i)
        weights[r] = weights.get(r, 0) + int(i % span not in (0, d))
    ck(all(w > 0 and w % 2 == 0 for w in weights.values()), "cone multiplicity")
    return weights[root(0)] // 2 - 1, sorted(w // 2 - 1 for w in weights.values())


def bridge(a, b):
    z = (len(a),)
    aa, bb = z + a, b + z
    for _ in range(len(a) - 1):
        aa, bb = move(aa, bb, 'B')
    old = dict(zip(a, b))
    new = dict(zip(aa, bb))
    ck(new[a[0]] == z[0] and new[z[0]] == b[0], "special arrows")
    ck(all(new[v] == old[v] for v in a[1:]), "other arrows")
    return aa, bb


def bridges(nmax):
    total = 0
    for n in range(2, nmax + 1):
        a = tuple(range(n))
        for b in it.permutations(a):
            if lengths(b) == [n]:
                for j in range(n):
                    aa, bb = a[j:] + a[:j], b[j:] + b[:j]
                    rr = bridge(aa, bb)
                    ck(lengths(norm(*rr)) == [n + 1], "spliced cycle")
                    ck(corners(*rr) == corners((n,) + aa, bb + (n,)), "root preserved")
                    total += 1
    return total


def alternating(n):
    a = tuple(range(1, n + 1))
    b = a[::-1]
    for j in range(n - 2):
        a, b = move(a, b, 'BT'[j % 2])
    return a, b


def hyper(nmax):
    for n in range(4, nmax + 1):
        a, b = alternating(n)
        ck(a[:3] == (1, n, 2) and b[:3] == (n, n - 1, 1), "base")
        aa, bb = (0,) + a, b[:3] + (0,) + b[3:]
        ck(lengths(norm(aa, bb)) == [n + 1], "hyper cycle")
        ck(bb.index(1) - aa.index(1) == 1, "positive unit")
        m, t = move(*mirror(aa, bb), 'T')
        for row in (m, t):
            z = row.index(0)
            ck(row[z:z + 2] == (0, 1), "mirror pair")
        ck((tuple(v for v in m if v), tuple(v for v in t if v)) == mirror(a, b), "mirror parent")
        profile = [n - 2] if n % 2 == 0 else [(n - 3) // 2] * 2
        ck(corners(a, b) == (profile[0], profile), "old profile")
        ck(corners(aa, bb) == (0, [0] + profile), "new root")
        for k in (1, 3):
            add = tuple(range(n + 1, n + k + 1))
            sa, sb = split(aa, 1, add), split(bb, 1, add)
            ck(corners(sa, sb) == (0, [0] * (k + 1) + profile), "marked root")
            ck(lengths(norm(sa, sb)) == [len(sa)], "marked cycle")


def reversal(nmax):
    total = 0
    for n in range(2, nmax + 1):
        a = tuple(range(n))
        stack = [(a, a[::-1], '')]
        seen = set()
        while stack:
            x, y, w = stack.pop()
            v = norm(x, y)
            ck(v not in seen, "unique bounded word")
            seen.add(v)
            sizes = [len(list(g)) for _, g in it.groupby(w)]
            want = [2 + len(sizes)]
            for m in [n - 2 - len(w)] + [r - 1 for r in sizes]:
                want.extend([2] * (m // 2) + [1] * (m % 2))
            ck(lengths(v) == sorted(want), "run decomposition")
            if len(w) < n - 2:
                for side in "TB":
                    stack.append((*move(x, y, side), w + side))
        for v in seen:
            for side in "TB":
                ck(norm(*move(a, v, side)) in seen, "diagram closed")
        ck(len(seen) == 2 ** (n - 1) - 1, "diagram size")
        total += len(seen)
    return total


def blocks(nmax):
    for n in range(2, nmax + 1):
        a = tuple(range(n))
        cnt = 0
        for l in range(1, n):
            for r in range(1, n - l + 1):
                m = n - l - r
                b = a[n-r:] + a[l:n-r] + a[:l]
                ck(len(lengths(b)) == math.gcd(l + m, r + m), "gcd")
                action = []
                for side in "TB":
                    v = norm(*move(a, b, side))
                    action.append((v[-1] + 1, n - v[0]))
                lt, rt = (l - 2) % (n - r) + 1, (r - 2) % (n - l) + 1
                ck(action == [(lt, r), (l, rt)], "triple dynamics")
                cnt += lengths(b) == [n]
        ns = sum(math.gcd(j, h) == 1 for h in range(1, n) for j in range(1, h + 1))
        ck(cnt == ns, "totient count")


def square_orders(p):
    n = len(p)
    up = inv(p)
    comm = tuple((up[(p[i] - 1) % n] + 1) % n for i in range(n))
    return sorted(k - 1 for k in lengths(comm))


def parity(row):
    # Veech's crossing form, q(e_i)=1. Track q during symplectic elimination.
    d = len(row) + 1
    b = tuple(row) + (0,)
    pos = inv(b)
    mat = [sum(1 << j for j in range(d) if (i - j) * (pos[i] - pos[j]) < 0) for i in range(d)]
    q = [1] * d
    live = list(range(d))
    arf = 0
    while live:
        i = live.pop()
        j = next((j for j in live if (mat[i] >> j) & 1), None)
        if j is None:
            ck(q[i] == 0, "spin radical")
            continue
        live.remove(j)
        arf ^= q[i] * q[j]
        for u in live:
            a, b = (mat[u] >> j) & 1, (mat[u] >> i) & 1
            q[u] ^= (a * q[i]) ^ (b * q[j]) ^ (a * b)
        ni, nj = mat[i], mat[j]
        for u in live:
            if (ni >> u) & 1:
                mat[u] ^= nj
            if (nj >> u) & 1:
                mat[u] ^= ni
    return arf


def joined(p, q):
    n = len(p)
    v = list(p) + [n + x for x in q]
    return [n + 1 if x == 1 else 1 if x == n + 1 else x for x in v]


def swap(v, a, b):
    out = list(v)
    out[a-1], out[b-1] = out[b-1], out[a-1]
    return [b if x == a else a if x == b else x for x in out]


def append_graph(v, path):
    # Replace the directed strand ending at top 1; new vertices on the right rim.
    chain = [len(v) + i for i in path] + [1]
    out = list(v) + [None] * len(path)
    out[out.index(1)] = chain[0]
    for u, w in zip(chain, chain[1:]):
        out[u-1] = w
    return out


def spin_base(order, even):
    n = order + 1
    head = [2, 7, 6, 5, 3, 9, 4] if even else [2, 5, 4, 7, 3]
    if n == len(head):
        return [2, 7, 6, 5, 3, 1, 4] if even else [2, 5, 4, 1, 3]
    pre = [head[j] if j < len(head) else j + (4 if j % 2 else 0) for j in range(n - 2)]
    return pre + [1, n - 1]


def family(label, k):
    if label in (8, 10, 12):
        base = spin_base(2*k - 2, label == 10)
        return append_graph(base, [4, 5, 2, 1, 3] if label == 12 else [1, 3, 2, 5, 4])
    if label in (13, 14):
        t = 4 * k
        if label == 13:
            h = [2, t+10, t+6, t+5, 1]
            end = [t+8, t+4, t+7, t+3, t+9]
            stop = t+5
        else:
            h = [2, t+8, t+5, t+4, 1]
            end = [t+3, t-1, t+2, t+6, t+1, t, t+7]
            stop = t+1
        return h + [j - (1 if j % 2 else 3) for j in range(5, stop)] + end
    if label == 16:
        head = [2, 6, 4, 10, 8, 3, 12, 9, 7, 5]
        return head + [j + (0 if j % 2 else 4) for j in range(10, 4*k+4)] + [1, 4*k+5]
    if label == 17:
        head = [2, 6, 4, 1]
        return head + [j + (2 if j % 2 else 4) for j in range(4, 4*k+4)] + [4*k+7, 5, 3]
    head = [2, 7, 4, 1]
    return head + [j + (3 if j % 2 else 5) for j in range(4, 4*k+1)] + [5, 4*k+4, 6, 3]


def origami(row, orders, spin=None, marks=False):
    r = tuple(row)
    n = len(r)
    z = tuple(x - 1 for x in r)
    ck(r[0] == 2 and lengths(z) == [n], "Jeffreys first bottom = second top")
    ck(square_orders(z) == sorted(orders), "Jeffreys commutator signature")
    if spin is not None:
        ck(parity(row) == spin, "Jeffreys spin")
    if marks:
        a = tuple(range(n))
        for k in (0, 2):
            new = tuple(range(n, n+k))
            aa, bb = split(a, 1, new), split(z, 1, new)
            z2 = norm(aa, bb)
            ck(lengths(z2) == [n+k], "refined vertical cycle")
            wanted = sorted(list(orders) + [0] * k)
            roots = set()
            for i in range(n+k):
                u, v = aa[i:] + aa[:i], bb[i:] + bb[:i]
                h, prof = corners(*bridge(u, v))
                ck(prof == wanted, "recut profile")
                roots.add(h)
            ck(roots == set(wanted), "all recut roots")


# All finite unnumbered models in sections 4.3--4.5, plus the isolated numbered bases.
MODELS = (
    ((4,), 1, (2,5,4,1,3)),
    ((6,), 0, (2,7,6,5,3,1,4)),
    ((4,4), 0, (2,10,7,5,8,1,9,6,4,3)),
    ((6,2), 1, (2,5,4,6,3,8,10,7,1,9)),
    ((8,2), 0, (2,7,6,5,3,8,4,10,12,9,1,11)),
    ((2,2), 1, (2,4,6,3,1,5)),
    ((2,2,2), 1, (2,8,6,9,4,1,3,5,7)),
    ((2,2,2), 0, (2,9,8,7,6,3,5,1,4)),
    ((2,2,2,2), 0, (2,5,4,1,12,3,10,7,11,9,6,8)),
    ((4,2), 1, (2,5,8,3,6,4,1,7)),
    ((4,2), 0, (2,4,1,8,7,5,3,6)),
    ((4,2,2), 0, (2,8,5,3,1,10,9,6,4,11,7)),
    ((6,2), 0, (2,10,9,8,6,3,5,1,4,7)),
    ((3,3), None, (2,8,6,5,7,4,1,3)),
    ((7,1), None, (2,5,4,9,3,8,6,1,10,7)),
    ((3,1), None, (2,5,1,6,4,3)),
    ((5,1), None, (2,4,7,3,1,8,6,5)),
    ((1,1,1,1), None, (2,6,5,3,1,8,4,7)),
    ((1,1,1,1,1,1), None, (2,8,1,5,11,7,3,10,6,12,9,4)),
    ((3,1,1,1), None, (2,10,6,5,1,8,4,7,3,9)),
    ((2,1,1,1,1), None, (2,7,11,6,3,9,5,1,8,4,10)),
    ((3,1,2), None, (2,6,8,3,7,4,1,9,5)),
    ((5,3), None, (2,6,4,10,8,3,1,9,7,5)),
    ((3,1), None, (2,6,5,1,4,3)),
    ((2,2,1,1), None, (2,4,9,7,3,8,5,1,10,6)),
    ((2,1,1), None, (2,6,4,1,7,5,3)),
    ((4,1,1), None, (2,7,4,1,9,5,8,6,3)),
)


def jeff(bound, marked):
    count = 0
    def check(row, orders, spin=None, marks=False):
        nonlocal count
        origami(row, orders, spin, marks)
        count += 1
    for orders, spin, row in MODELS:
        check(row, orders, spin, marked)
        if len(orders) == 2 and all(x % 2 for x in orders):
            u, v = orders
            if row[1] == 6:
                u, v = v, u
            check(append_graph(row,(1,3,2,5,4)), (u+2,v,2))
            check(append_graph(row,(1,3,5,6,4,2)), (u+2,v,1,1))
    for u in range(4, 2*bound+1, 2):
        for even in (0, 1):
            if even and u < 6:
                continue
            r = spin_base(u, even)
            check(r, (u,), 1-even)
            check(joined(r, r), (u,u), 1)
            check(append_graph(r, (1,3,5,6,4,2)), (u+2,1,1))
    for k in range(1, bound+1):
        cases = [(13, (4*k+3,1,1,1),1), (14,(4*k+1,1,1,1),2), (16,(2*k+3,2*k+1),2),
                 (17,(4*k+2,1,1),1), (18,(4*k,1,1),2), (8,(2*k,2),4), (10,(2*k,2),5), (12,(2*k+1,1),4)]
        for label, orders, low in cases:
            if k >= low:
                row = family(label,k)
                check(row, orders, {8:1,10:0}.get(label))
                if label in (8,10,12):
                    # Independently read the two panels of (4.8), (4.10), (4.12), through the join.
                    t = 2*k
                    lead = [2,7,6,5,3,9,4] if label == 10 else [2,5,4,7,3]
                    pre = [lead[j] if j < len(lead) else j + 4*(j%2) for j in range(t-3)]
                    end = [t,t-2,t+2,t+4,t+1,1,t+3] if label != 12 else [t+3,t-2,t+2,t,1,t+4,t+1]
                    ck(row == pre+end, 'printed family vs graph')
                if label == 16:
                    check(append_graph(row, (1,3,2,5,4)), (2*k+3,2*k+3,2))
                if label == 12:
                    check(append_graph(row, (1,3,5,6,4,2)), (2*k+3,1,1,1))
    for j,k in it.product(range(1,bound//2+1), repeat=2):
        for side, ld, rd, orders in (
            ('R',4*j,4*k,(2*(j+k)+1,2*(j+k)-1)),
            ('R',4*j+2,4*k,(2*(j+k)+1,2*(j+k)+1)),
            ('L',4*j+2,4*k,(2*(j+2*k)+1,2*j+1)),
            ('L',4*j+2,4*k+2,(2*(j+2*k)+3,2*j+1))):
            left, right = spin_base(ld,False), spin_base(rd,False)
            n = len(left)
            t = joined(left,right)
            r = swap(t, n+1, n+2 if side == 'R' else n)
            check(r, orders)
            check(append_graph(r,(1,3,2,5,4)), (min(orders),max(orders)+2,2))
    return count

CENSUS = (
    (1,1,1,1,1,1), (3,1,2,2,2,2), (13,2,2,6,2,6), (71,4,2,24,2,22),
    (461,7,2,120,2,110), (3447,13,2,720,2,654), (29093,21,2,5040,2,4550),
    (273343,34,2,40320,2,36214), (2829325,50,2,362880,2,324606),
)


def back_top(p):
    j = p.index(len(p)-1) + 1
    return p[:j] + p[j+1:] + p[j:j+1]


def census(n):
    # Inverse directed generators, rather than the manuscript's forward normalized formulas.
    seen, stats = set(), []
    for pi in it.permutations(range(n)):
        p = bytes(pi)
        if p in seen:
            continue
        h, red = -1, False
        for j, i in enumerate(p[:-1]):
            h = max(h,i)
            if h == j:
                red = True
                break
        if red:
            continue
        q = [p]
        seen.add(p)
        hits, units = 0, 0
        while q:
            v = q.pop()
            x, k = v[0], 1
            while x != 0:
                x, k = v[x], k+1
            if k == n:
                hits += 1
                units += any(abs(x-j) == 1 for j,x in enumerate(v))
            nxt = (back_top(v), bytes(inv(back_top(inv(v)))))
            for w in nxt:
                if w not in seen:
                    q.append(w)
                    seen.add(w)
        stats.append((hits,units))
    c,u = zip(*stats)
    obs = (len(seen),len(stats),min(c),sum(c),min(u),sum(u))
    ck(obs == CENSUS[n-2], "full census")
    ck(sum(c) == math.factorial(n-1), "cycle count")
    return obs


def quick(key):
    jobs = dict(split=lambda: split_check(4), bridge=lambda: bridges(4), hyper=lambda: hyper(10),
                runs=lambda: reversal(8), blocks=lambda: blocks(10), jeff=lambda: jeff(6, True),
                census=lambda: census(5))
    jobs[key]()


# Physical mutation bank: each substitution is confined to executable code above this divider.
MUT = (
    ('split','v - lo - 1 - k','v - lo - 1 + k'),
    ('split','lo < v <= hi','lo <= v < hi'),
    ('split','v - lo - 1 - k','v - lo - k'),
    ('split','(hi - lo) if','(hi - lo + 1) if'),
    ('split','cp[t]','t'),
    ('split','cp[v]','cp[cp[v]]'),
    ('split','t + k * (t > lo)','t + k * (t >= lo)'),
    ('bridge','range(len(a) - 1)','range(len(a))'),
    ('bridge','z + a, b + z','z + a, z + b'),
    ('bridge','b[-1:] + b[j:-1]','b[j:-1] + b[-1:]'),
    ('hyper',"b[::-1], a[::-1]","a[::-1], b[::-1]"),
    ('hyper','b[:3] + (0,) + b[3:]','b[:2] + (0,) + b[2:]'),
    ('hyper','int(i % span not in (0, d))','int(i % span != 0)'),
    ('hyper','join(i + 1, span + j + 1)','join(i + 1, span + j)'),
    ('hyper','b[:3] + (0,)','b[:3][::-1] + (0,)'),
    ('hyper',"'BT'[j % 2]","'TB'[j % 2]"),
    ('runs','[2 + len(sizes)]','[1 + len(sizes)]'),
    ('runs','n - 2 - len(w)','n - 1 - len(w)'),
    ('runs','[r - 1 for r in sizes]','[r for r in sizes]'),
    ('runs','[2] * (m // 2)','[1] * (m // 2)'),
    ('blocks','a[n-r:] + a[l:n-r] + a[:l]','a[n-r:] + a[:l] + a[l:n-r]'),
    ('blocks','math.gcd(l + m, r + m)','math.gcd(l, r)'),
    ('blocks','(r - 2) % (n - l)','(r - 1) % (n - l)'),
    ('blocks','for j in range(1, h + 1)','for j in range(1, h)'),
    ('jeff','(2,5,4,1,3)','(5,2,4,1,3)'),
    ('jeff','(2,7,6,5,3,1,4)','(2,7,5,6,3,1,4)'),
    ('jeff','p[i] - 1','p[i] + 1'),
    ('jeff','q[i] * q[j]','q[i] | q[j]'),
    ('jeff','if x == 1 else 1 if x == n + 1','if x == 2 else 2 if x == n + 1'),
    ('jeff',"n+2 if side == 'R' else n","n if side == 'R' else n+2"),
    ('jeff','(1,3,5,6,4,2)','(1,3,5,4,6,2)'),
    ('jeff','[4, 5, 2, 1, 3]','[4, 2, 5, 1, 3]'),
    ('jeff','r[0] == 2','r[1] == 2'),
    ('census','abs(x-j) == 1','x-j == 1'),
    ('census','if h == j:','if h <= j+1:'),
    ('census','p[j+1:] + p[j:j+1]','p[j:j+1] + p[j+1:]'),
)


def mutate(src):
    body, tail = src.split('# Physical mutation bank:',1)
    for j,(key,old,new) in enumerate(MUT,1):
        ck(old in body, 'missing mutation ' + str(j))
        altered = body.replace(old,new,1) + '# Physical mutation bank:' + tail
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp, 'physical.py')
            f.write_bytes(altered.encode('ascii'))
            receipts = []
            for mode in ([], ['-O']):
                cmd = [sys.executable,'-B','-S'] + mode + [str(f),'--probe',key]
                r = subprocess.run(cmd,capture_output=True,timeout=25)
                receipts.append((r.returncode,r.stdout,r.stderr))
            rc,out,err = receipts[0]
            ck(receipts[0] == receipts[1], 'unequal kill ' + str(j))
            ck(rc == 1 and err.startswith(b'REJECT:') and not out, 'surviving mutation ' + str(j))
            print('M%02d' % j, key, err.decode('ascii').strip())
    print('physical-mutations',len(MUT),'identical in -B -S and -B -S -O')


def main():
    args = sys.argv[1:]
    if args[:1] == ['--probe']:
        try:
            quick(args[1])
        except (ValueError, IndexError, KeyError) as e:
            print('REJECT:',type(e).__name__,str(e),file=sys.stderr)
            return 1
        return 0
    src = Path(__file__).read_bytes()
    ck(src.isascii() and b'\r' not in src and not src.startswith(b'#!'), 'encoding')
    ck(max(map(len,src.splitlines())) <= 115, 'line width')
    tree = ast.parse(src)
    ck(not any(type(x).__name__ in ('Assert','Div') for x in ast.walk(tree)), 'forbidden syntax')
    ck(not any(isinstance(x,ast.Constant) and isinstance(x.value,float) for x in ast.walk(tree)), 'floats')
    if args == ['--mutate']:
        mutate(src.decode('ascii'))
    elif args in ([], ['--full']):
        print('residues',split_check(6))
        print('bridges and root checks',bridges(7))
        hyper(60)
        print('hyper roots n=4..60 OK')
        print('bounded words',reversal(14))
        blocks(45)
        print('three-block diagrams d=2..45 OK')
        print('Jeffreys models and constructions',jeff(16,True))
        for n in range(2,11 if args else 9):
            print('census', n, *census(n), flush=True)
    else:
        raise SystemExit('usage: [--full | --mutate]')
    return 0


if __name__ == '__main__':
    sys.exit(main())
