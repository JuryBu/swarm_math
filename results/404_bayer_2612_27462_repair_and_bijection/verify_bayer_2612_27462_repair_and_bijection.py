"""Finite exact checks for the source-fiber toggle. Use --quick, --mutate, or the exhaustive default."""
import argparse
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def ck(condition, message):
    if not condition:
        raise ValueError(message)


def pc(m):
    return bin(m).count("1")


@lru_cache(None)
def vs(m):
    return tuple(i for i in range(m.bit_length()) if m & (1 << i))


def low(m):
    return (m & -m).bit_length() - 1


def mask(seq):
    return sum(1 << i for i in seq)


def sub(m):
    x = m
    while x:
        yield x
        x = (x - 1) & m
    yield 0


def closer(n, covers):
    p = [0] * n
    for v, w in covers:
        p[v] |= 1 << w
    for j in range(n):
        for v in range(n):
            if p[v] & (1 << j):
                p[v] |= p[j]
    return tuple(p)


def incom(p):
    n = len(p)
    return tuple(mask(w for w in range(n) if w != v and not (p[v] >> w | p[w] >> v) & 1) for v in range(n))


def induced(p, size, kind):
    g = incom(p)
    for c in it.combinations(range(len(p)), size):
        h = mask(c)
        ds = sorted(pc(g[i] & h) for i in c)
        if ds == kind:
            return True
    return False


def natgen(n):
    if n == 0:
        yield ()
        return
    for p in natgen(n - 1):
        for down in range(1 << (n - 1)):
            if any((p[v] & down) and not down >> v & 1 for v in range(n - 1)):
                continue
            q = tuple(x | ((1 << (n - 1)) if down >> v & 1 else 0) for v, x in enumerate(p)) + (0,)
            if not induced(q, 4, [1, 1, 1, 3]):
                yield q


def renamed(p, lab):
    r = [0] * len(p)
    for v, up in enumerate(p):
        r[lab[v]] = mask(lab[w] for w in vs(up))
    return tuple(r)


def orbit(p):
    by = {}
    for lab in it.permutations(range(len(p))):
        by.setdefault(renamed(p, lab), lab)
    return by


def nat(p):
    return all(not (a & ((1 << (v + 1)) - 1)) for v, a in enumerate(p))


def shapes(n):
    for b in range(1, n // 2 + 1):
        for a in range(b, n - b + 1):
            yield (a, b) + (1,) * (n - a - b)


@lru_cache(None)
def permsizes(sh):
    out = []
    for sig in it.permutations(range(len(sh))):
        size = tuple(x + s - i for i, (x, s) in enumerate(zip(sh, sig)))
        if min(size) >= 0:
            inv = sum(v > w for i, v in enumerate(sig) for w in sig[i + 1:])
            out.append((sig, size, (-1) ** inv))
    return tuple(out)


class Fiber:
    def __init__(self, p, labs):
        self.p = p
        self.g = incom(p)
        self.n = len(p)
        self.V = (1 << self.n) - 1
        self.labs = tuple(labs)
        self.all = (1 << len(labs)) - 1
        self.nat = mask(i for i, la in enumerate(labs) if nat(renamed(p, la)))
        self.lt = [[mask(j for j, la in enumerate(labs) if la[v] < la[w]) for w in range(self.n)]
                   for v in range(self.n)]
        self.ind = tuple(all(not (self.g[i] & h) for i in vs(h)) for h in range(self.V + 1))
        self.adj = tuple(self.union_neigh(h) for h in range(self.V + 1))
        self.chain = tuple(tuple(sorted(vs(h), key=lambda v: -pc(p[v] & h))) for h in range(self.V + 1))
        self.ac = {}
        self.piv = {}
        self.co = {}
        self.minlt = {}
        self.parts = {}

    def union_neigh(self, h):
        a = 0
        for i in vs(h):
            a |= self.g[i]
        return a

    def comp(self, h):
        if h not in self.co:
            rem, out = h, []
            while rem:
                c = rem & -rem
                while self.adj[c] & rem & ~c:
                    c |= self.adj[c] & rem
                ends = mask(i for i in vs(c) if pc(self.g[i] & c) <= 1)
                out.append((c, ends))
                rem ^= c
            self.co[h] = tuple(out)
        return self.co[h]

    def lessmin(self, a, b):
        if (a, b) not in self.minlt:
            m = 0
            for v in vs(a):
                t = self.all
                for w in vs(b):
                    t &= self.lt[v][w]
                m |= t
            self.minlt[a, b] = m
        return self.minlt[a, b]

    def alpha(self, x, y, gap):
        key = (x, y, gap)
        if key not in self.ac:
            items = [(c, ends, 1 if ends & y else -1) for c, ends in self.comp(x | y) if pc(c) % 2]
            out = Counter()

            def rec(tail, diff, toggled, bits):
                if diff == gap or not tail:
                    out[toggled if diff == gap else 0] |= bits
                    return
                for i, (c, e, d) in enumerate(tail):
                    b = bits
                    for j, (_, f, _) in enumerate(tail):
                        if j != i:
                            b &= self.lessmin(e, f)
                    if b:
                        rec(tail[:i] + tail[i + 1:], diff + d, toggled | c, b)
            rec(items, 0, 0, self.all)
            self.ac[key] = out
        return self.ac[key]

    def pivot(self, x, y, pool):
        k = (x, y, pool)
        if k not in self.piv:
            levels = [[], [], []]
            for v in vs(pool):
                b = 1 << v
                c, e = next((c, e) for c, e in self.comp(x | y | b) if c & b)
                one = (self.lessmin(b, e ^ b) if e != b else self.all) if e & b and pc(c) % 2 else 0
                two = self.all if e & b and pc(c) % 2 == 0 else 0
                levels[0].append((v, one))
                levels[1].append((v, two))
                levels[2].append((v, self.all))
            out = Counter()
            left = self.all
            for rows in levels:
                used = 0
                for v, can in rows:
                    m = left & can
                    for w, alt in rows:
                        if w != v:
                            m &= self.lt[v][w] | ~alt
                    if m:
                        out[v] |= m
                        used |= m
                left &= ~used
                if not left:
                    break
            self.piv[k] = out
        return self.piv[k]

    def ranks(self, u):
        r = [0] * self.n
        for h in u:
            for v in vs(h):
                r[v] = 1 + max((r[w] for w in vs(self.g[v])), default=0)
        return r

    def less(self, v, w, r):
        if r[v] == r[w]:
            return self.lt[v][w]
        return self.all if r[v] < r[w] else 0

    def blocks(self, sizes, avail):
        key = (sizes, avail)
        if key not in self.parts:
            self.parts[key] = tuple((h,) + rest for h in sub(avail) if self.ind[h] and pc(h) == sizes[0]
                                    for rest in (self.blocks(sizes[1:], avail ^ h) if len(sizes) > 1 else [()]))
        return self.parts[key]

    def gash(self, u, sig):
        ell = len(u)
        pi = [sig.index(i) for i in range(ell)]
        rows = [self.chain[u[i]] for i in pi]
        for c in range(max(map(len, rows))):
            for j in range(ell - 2, -1, -1):
                top, bot = rows[j:j + 2]
                if c < len(bot) and (c >= len(top) or self.p[bot[c]] >> top[c] & 1):
                    z = list(u)
                    z[pi[j + 1]] = mask(top[:c] + bot[c + 1:])
                    z[pi[j]] = mask(bot[:c + 1] + top[c:])
                    return tuple(z)
        return u

    def edges(self, u, sig, fixed):
        x, y = u[:2]
        live = self.all
        for swap, bits in self.alpha(x, y, sig[1] - sig[0]).items():
            if swap:
                yield (x ^ swap, y ^ swap) + u[2:], bits
                live &= ~bits
        if not live:
            return
        r = self.ranks(u)
        slots = [(i, h) for i, h in enumerate(u) if i >= 2 and h]
        for j, (i, h) in enumerate(slots):
            if pc(h) > 1:
                for v in vs(h):
                    m = live
                    for w in vs(h ^ (1 << v)):
                        m &= self.less(w, v, r)
                    if m:
                        yield u[:i] + (1 << v, h ^ (1 << v)) + u[i + 2:], m
                return
            if j + 1 < len(slots):
                _, h2 = slots[j + 1]
                m = live
                for w in vs(h2):
                    m &= self.less(w, low(h), r)
                if m:
                    yield u[:i] + (h | h2, 0) + u[i + 2:], m
                    live &= ~m
                if not live:
                    return
        tail = tuple(h for _, h in slots)
        pool = y
        end = 0
        seen = y
        for i, h in enumerate(tail):
            if fixed:
                if not (seen & self.adj[h]):
                    pool |= h
            elif self.ind[pool | h]:
                pool |= h
                end = i + 1
            else:
                break
            seen |= h
        if fixed:
            end = len(tail)
        for v, pbits in self.pivot(x, y, pool).items():
            m = live & pbits
            if not m:
                continue
            b = 1 << v
            if not (y & b):
                yield (x, y | b) + (0,) * (sig[1]) + tuple(h for h in tail if h != b), m
            elif sig[1] == 1:
                yield u, m
            else:
                front = (x, y ^ b) + (0,) * (sig[1] - 2)
                for j in range(end):
                    part = m & self.less(v, low(tail[j]), r)
                    if part:
                        yield front + tail[:j] + (b,) + tail[j:], part
                        m &= ~part
                if m:
                    yield front + tail[:end] + (b,) + tail[end:], m


def parts(n, cap=None):
    if not n:
        yield ()
        return
    for h in range(min(n, cap or n), 0, -1):
        for tail in parts(n - h, h):
            yield (h,) + tail


@lru_cache(None)
def kostka(sh, wt):
    if not wt:
        return int(not sh)
    return sum(kostka(t, wt[:-1]) for t in parts(sum(sh) - wt[-1])
               if len(t) <= len(sh) and all(sh[i] >= (t[i] if i < len(t) else 0)
               >= (sh[i + 1] if i + 1 < len(sh) else 0) for i in range(len(sh))))


def spectrum(f):
    from math import factorial
    mon = Counter()

    def rec(rem, sizes):
        if not rem:
            k = tuple(sorted(sizes, reverse=True))
            mult = 1
            for a in Counter(k).values():
                mult *= factorial(a)
            mon[k] += mult
            return
        first = rem & -rem
        for z in sub(rem ^ first):
            h = first | z
            if f.ind[h]:
                rec(rem ^ h, sizes + (pc(h),))
    rec(f.V, ())
    ans = {}
    for wt in parts(f.n):
        ans[wt] = mon[wt] - sum(v * kostka(sh, wt) for sh, v in ans.items())
    return ans


class Raw:
    """Position-permutation oracle: no signed states, transitions, or canonical filling."""
    def __init__(self, f):
        self.f = f
        self.letter = {}
        self.chosen = {}

    def components(self, nodes):
        f = self.f
        left, rows = set(nodes), []
        while left:
            c = {min(left)}
            todo = list(c)
            while todo:
                v = todo.pop()
                for w in nodes:
                    if w not in c and f.g[v] >> w & 1:
                        todo.append(w)
                        c.add(w)
            left -= c
            ep = tuple(v for v in c if sum((f.g[v] >> w) & 1 for w in c) <= 1)
            rows.append((c, ep))
        return rows

    def ballot(self, x, y):
        if (x, y) not in self.letter:
            cs = [(e, 1 if e[0] in x else -1) for c, e in self.components(x + y) if len(c) % 2]
            if all(d == 1 for _, d in cs):
                ok = self.f.all
            elif sum(d for _, d in cs) < 0:
                ok = 0
            else:
                ok = 0
                for idx, la in enumerate(self.f.labs):
                    ordered = sorted((min(la[v] for v in ep), d) for ep, d in cs)
                    if all(j >= 0 for j in it.accumulate(d for _, d in ordered)):
                        ok |= 1 << idx
            self.letter[x, y] = ok
        return self.letter[x, y]

    def selected(self, x, y, d):
        key = x, y, d
        if key not in self.chosen:
            if d == y:
                self.chosen[key] = self.f.all
            else:
                terms = []
                for v in d:
                    cs = self.components(tuple(sorted(set(x + y + (v,)))))
                    c, e = next((c, e) for c, e in cs if v in c)
                    other = next((w for w in e if w != v), v)
                    terms.append((v, len(c) % 2, v in e, other))
                out = 0
                for j, la in enumerate(self.f.labs):
                    winner = min((0 if end and odd and la[v] <= la[w] else 1 if end and not odd else 2,
                                  la[v], v) for v, odd, end, w in terms)[2]
                    if winner in y:
                        out |= 1 << j
                self.chosen[key] = out
        return self.chosen[key]

    def check(self, sh):
        f = self.f
        a, b = sh[:2]
        coef = 0
        tiers = [Counter(), Counter()]
        hmask = [0] * len(f.labs)
        nmask = [0] * len(f.labs)
        totals = [0] * 3
        for w in it.permutations(range(f.n)):
            rows = [w[:a], w[a:a + b]] + [(v,) for v in w[a + b:]]
            if (all(all(f.p[i] >> j & 1 for i, j in zip(row, row[1:])) for row in rows) and
                all(not (f.p[j] >> i & 1) for up, dn in zip(rows, rows[1:]) for i, j in zip(up, dn))):
                coef += 1
            rank = []
            for i, v in enumerate(w):
                rank.append(1 + max((rank[j] for j in range(i) if f.g[v] >> w[j] & 1), default=0))
            descent = [(f.all if rank[i] > rank[i + 1] else 0) if rank[i] != rank[i + 1]
                       else f.lt[w[i + 1]][v] for i, v in enumerate(w[:-1])]
            live = f.all
            for i in list(range(a - 1)) + list(range(a, a + b - 1)):
                live &= descent[i]
            if not live:
                continue
            totals[0] += pc(live)
            x, y = tuple(sorted(rows[0])), tuple(sorted(rows[1]))
            live &= self.ballot(x, y)
            totals[1] += pc(live)
            for dm in descent[a + b:]:
                live &= ~dm
            if not live:
                continue
            totals[2] += pc(live)
            cont, src, prior = list(y), list(y), list(y)
            contiguous = True
            for v in w[a + b:]:
                if all(not (f.g[v] >> t & 1) for t in prior):
                    src.append(v)
                if contiguous and all(not (f.g[v] >> t & 1) for t in cont):
                    cont.append(v)
                else:
                    contiguous = False
                prior.append(v)
            om = self.selected(x, y, tuple(sorted(cont))) & live
            nm = self.selected(x, y, tuple(sorted(src))) & live
            for arr, bits in ((hmask, om), (nmask, nm)):
                tiers[0 if arr is hmask else 1][bits] += 1
        for arr, counts in zip((hmask, nmask), tiers):
            for bits, mult in counts.items():
                for j in vs(bits):
                    arr[j] += mult
        return coef, hmask, nmask, totals[:3]


def walk(start, bits, go_b, A, B):
    stack = [(start, bits, go_b)]
    seen = Counter()
    ends = Counter()
    while stack:
        u, m, b = stack.pop()
        ck(not (seen[u, b] & m), ("cycle", u, b))
        seen[u, b] |= m
        steps = B[u].items() if b else ((A[u], m),)
        for v, e in steps:
            k = e & m
            if not k:
                continue
            if u == v:
                ends[u] |= k
            else:
                stack.append((v, k, not b))
    return ends


def expected_sigma(u, v, sig):
    if u[0] != v[0]:
        i, j = 0, 1
    elif u[1] != v[1]:
        i = 1
        j = sig[1] + int(pc(v[1]) > pc(u[1]))
    else:
        i = next(t for t in range(2, len(u)) if u[t] != v[t])
        j = i + 1
    out = list(sig)
    out[i], out[j] = out[j], out[i]
    return tuple(out)


def shape_audit(f, sh, raw, cof, witnesses):
    states, sign = {}, {}
    old, new, A = {}, {}, {}
    for sig, sizes, sgn in permsizes(sh):
        for u in f.blocks(sizes, f.V):
            states[u] = sig
            sign[u] = sgn
    for u, sig in states.items():
        A[u] = f.gash(u, sig)
        for fixed, tab in ((False, old), (True, new)):
            d, total = Counter(), 0
            for v, m in f.edges(u, sig, fixed):
                ck(v in states and (v == u or sign[u] != sign[v]), ("sign or domain", u, v))
                if v != u:
                    ck(states[v] == expected_sigma(u, v, sig), "explicit branch permutation")
                ck(not (total & m), "overlapping bits")
                d[v] |= m
                total |= m
            ck(total == f.all, "missing labels")
            tab[u] = d
    bad = bad_nat = 0
    old_targets, new_targets = Counter(), Counter()
    tableaux = []
    backward = defaultdict(Counter)
    for u in states:
        v = A[u]
        ck(v in A and A[v] == u and (v == u or sign[u] != sign[v]), "tableau matching")
        if u == v:
            ck(sign[u] == 1, "negative tableau")
            tableaux.append(u)
        for v, bits in old[u].items():
            fail = bits & ~old[v][u]
            bad += pc(fail)
            bad_nat += pc(fail & f.nat)
            if fail & f.nat and "natural_involution" not in witnesses:
                la = f.labs[low(fail & f.nat)]
                witnesses["natural_involution"] = friendly(f, la, sh, u, v)
            if v == u:
                old_targets[bits] += 1
        for v, bits in new[u].items():
            ck(not (bits & ~new[v][u]), ("source toggle not involutive", u, v, sh, f.p))
            if v == u:
                ck(sign[u] == 1 and states[u] == tuple(range(len(sh))), "nonidentity target")
                new_targets[bits] += 1
    for u in tableaux:
        for v, bits in walk(u, f.all, True, A, new).items():
            ck(bits & new[v][v] == bits, "wrong endpoint")
            backward[v][u] |= bits
    for u, d in new.items():
        if d[u]:
            ck(walk(u, d[u], False, A, new) == backward[u], "inverse mismatch")
    tab, o, z, _ = raw.check(sh)
    ck(tab == len(tableaux) == cof, "raw tableau or symmetric coefficient")
    for targets, oracle in ((new_targets, z), (old_targets, o)):
        obs = [0] * len(f.labs)
        for bits, count in targets.items():
            for j in vs(bits):
                obs[j] += count
        ck(obs == oracle, "raw word mismatch")
    ck(all(t == tab for t in z), "incorrect target count")
    if f.n <= 5:
        ck(all(v == tab for v in o), "smaller counting obstruction")
    for u in tableaux:
        if f.nat:
            for v, bits in walk(u, f.nat, True, A, old).items():
                ck(walk(v, bits, False, A, old) == {u: bits}, "natural old walk")
    for j in vs(f.nat):
        if o[j] != tab and "natural_count" not in witnesses:
            witnesses["natural_count"] = [friendly(f, f.labs[j], sh), tab, o[j]]
    return (len(states) * len(o), bad, bad_nat, tab * len(o), sum(o), tab * pc(f.nat),
            sum(o[j] for j in vs(f.nat)), len(states) * pc(f.nat))


def friendly(f, lab, sh, u=(), v=()):
    covers = sorted((lab[i] + 1, lab[j] + 1) for i, h in enumerate(f.p) for j in vs(h)
                    if not any(f.p[t] >> j & 1 for t in vs(h)))
    return (sh, covers, tuple(tuple(sorted(lab[i] + 1 for i in vs(h))) for h in u),
            tuple(tuple(sorted(lab[i] + 1 for i in vs(h))) for h in v))


def addvec(a, b):
    return [v + w for v, w in zip(a, b)]


def full(n, sample=False):
    seen = set()
    acc = [0] * 8
    classes = labels = naturals = doubled = 0
    ws = {}
    if sample:
        examples = [
            [(1, 4), (2, 6), (3, 0), (3, 1), (5, 3), (6, 3)],
            [(0, 2), (1, 3)] + [(i, 4) for i in range(4)] + [(4, 5), (4, 6)],
            [(0, 2), (1, 3), (0, 4), (1, 4), (0, 5), (1, 5), (0, 6), (1, 6)],
            [(0, 2), (1, 3), (4, 5), (4, 6)],
        ]
        source = [closer(n, c) for c in examples]
        fingerprints = set()
        for j, p in enumerate(natgen(n)):
            if j % 41:
                continue
            fp = tuple(sorted(pc(v) for v in incom(p)))
            if fp in fingerprints:
                continue
            fingerprints.add(fp)
            source.append(p)
            if len(fingerprints) == 14:
                break
    else:
        source = natgen(n)
    for p in source:
        if p in seen:
            continue
        by = orbit(p)
        seen.update(by)
        labs = list(by.values())
        if sample:
            labs = list(dict.fromkeys(labs[:1] + labs[::max(1, len(labs) // (128 if classes < 4 else 24))]))
        ck(not induced(p, 4, [1, 1, 1, 3]), "claw in sample")
        f = Fiber(p, labs)
        doubled += len(labs) if induced(p, 4, [2, 2, 2, 2]) else 0
        r, co = Raw(f), spectrum(f)
        for sh in shapes(n):
            acc = addvec(acc, shape_audit(f, sh, r, co[sh], ws))
        classes += 1
        labels += len(labs)
        naturals += pc(f.nat)
    return [classes, labels, naturals, doubled] + acc, ws


def g_with(adj, labs):
    n = len(adj)
    f = Fiber(tuple(0 for _ in adj), labs)
    f.g = tuple(adj)
    f.ind = tuple(all(not (f.g[i] & h) for i in vs(h)) for h in range(1 << n))
    f.adj = tuple(f.union_neigh(h) for h in range(1 << n))
    return f


def small_graphs():
    output = []
    for n in range(2, 6):
        es = tuple(it.combinations(range(n), 2))
        seen = set()
        classes = labels = defects = 0
        for m in range(1 << len(es)):
            adj = [0] * n
            for i in vs(m):
                v, w = es[i]
                adj[v] |= 1 << w
                adj[w] |= 1 << v
            if tuple(adj) in seen:
                continue
            claw = any(sorted(pc(adj[v] & mask(t)) for v in t) == [1, 1, 1, 3]
                       for t in it.combinations(range(n), 4))
            if claw:
                continue
            by = orbit(tuple(adj))
            seen.update(by)
            f = g_with(adj, tuple(by.values()))
            co = spectrum(f)
            raw = Raw(f)
            for sh in shapes(n):
                d = {}
                for sig, sizes, sgn in permsizes(sh):
                    for u in f.blocks(sizes, f.V):
                        row = Counter()
                        for z, b in f.edges(u, sig, False):
                            row[z] |= b
                        d[u] = row
                for u, row in d.items():
                    defects += sum(pc(b & ~d[z][u]) for z, b in row.items())
                _, old, new, _ = raw.check(sh)
                ck(all(z == co[sh] for z in old + new), "small graph coefficient")
            classes += 1
            labels += len(by)
        output.append((n, classes, labels, defects))
    return output


def general_graphs():
    ans = []
    for n, edges in ((5, [(i, (i + 1) % 5) for i in range(5)]),
                     (6, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5)]),
                     (7, [(i, (i + 1) % 7) for i in range(7)])):
        adj = [0] * n
        for v, w in edges:
            adj[v] |= 1 << w
            adj[w] |= 1 << v
        f = g_with(adj, list(it.islice(it.permutations(range(n)), 0, None, 13)))
        co = spectrum(f)
        count = checks = 0
        for sh in shapes(n):
            d = {}
            s = {}
            for sig, sizes, sign in permsizes(sh):
                for u in f.blocks(sizes, f.V):
                    e = Counter()
                    seen = 0
                    for v, m in f.edges(u, sig, True):
                        ck(not (seen & m), "graph double edge")
                        seen |= m
                        e[v] |= m
                    ck(seen == f.all, "graph missing edge")
                    d[u], s[u] = e, sign
            got = [0] * len(f.labs)
            for u, e in d.items():
                checks += len(got)
                for v, bits in e.items():
                    ck(v in d and bits & d[v][u] == bits, "graph square")
                    if u == v:
                        ck(s[u] == 1, "graph sign at fixed point")
                        for j in vs(bits):
                            got[j] += 1
                    else:
                        ck(s[u] != s[v], "graph edge sign")
            ck(all(t == co[sh] for t in got), "graph Schur mismatch")
            count += sum(got)
        ans.append((n, len(f.labs), checks, count))
    return ans


def examples():
    p = closer(6, [(0, 3), (3, 2), (3, 4), (1, 2), (1, 4), (2, 5)])
    q = closer(5, [(1, 4), (4, 0), (4, 2), (3, 0), (3, 2)])
    return p, q


def pieri(wt, sh):
    if not wt:
        return int(not sh)
    n = sum(sh) - wt[-1]
    if n < 0:
        return 0
    return sum(pieri(wt[:-1], t) for t in parts(n)
               if len(t) <= len(sh) and all(a - (t[i] if i < len(t) else 0) in (0, 1)
                                           for i, a in enumerate(sh)))


def quick():
    p, q = examples()
    sh = (2, 2, 1, 1)
    orders = (tuple(range(6)), (2, 1, 0, 3, 4, 5))
    stats = []
    for lab in orders:
        f = Fiber(p, [lab])
        stats.append(Raw(f).check(sh))
    ck(stats == [(25, [26], [25], [100, 64, 36]), (25, [25], [25], [100, 64, 36])], "word funnel")
    path = [pieri(wt, sh) for wt in ((1, 1, 2, 2), (1, 2, 3), (3, 3))]
    ck(path == [4, 2, 1] and path[0] + 6 * path[1] + 9 * path[2] == 25, "Pieri")
    f = Fiber(q, [tuple(range(5))])
    u = (8, 18, 0, 4, 1)
    sig = (0, 2, 1, 3, 4)
    one = (8, 16, 4, 2, 1)
    two = (8, 16, 4, 3, 0)
    good = (8, 16, 4, 1, 2)
    ident = tuple(range(5))
    ck(list(f.edges(u, sig, False)) == [(one, 1)], "printed first step")
    ck(list(f.edges(one, ident, False)) == [(two, 1)], "printed second step")
    ck(list(f.edges(u, sig, True)) == [(good, 1)], "new first step")
    ck(list(f.edges(good, ident, True)) == [(u, 1)], "new second step")
    f6 = Fiber(p, [orders[0]])
    z = [(17, 36, 8, 2), (17, 44, 0, 2), (17, 40, 4, 2), (17, 40, 6, 0), (17, 40, 4, 2)]
    for j, state in enumerate(z[:-1]):
        sig6 = tuple(i + pc(h) - t for i, (h, t) in enumerate(zip(state, sh)))
        nxt = f6.gash(state, sig6) if not j % 2 else next(f6.edges(state, sig6, False))[0]
        ck(nxt == z[j + 1], "old inverse cycle")
    vec = [0] * 8
    for pos in (q, p, closer(4, [(0, 2), (1, 3)]), closer(5, [(i, i + 1) for i in range(4)])):
        by = orbit(pos)
        labs = list(by.values())[::max(1, len(by) // 15)]
        f = Fiber(pos, labs)
        raw, co = Raw(f), spectrum(f)
        for sh in shapes(f.n):
            vec = addvec(vec, shape_audit(f, sh, raw, co[sh], {}))
    ck(full(3)[0][:4] == [5, 19, 7, 0], "poset and orbit generation")
    ck(vec == [78852, 73, 0, 2376, 2379, 111, 111, 1431], "canary census")
    return vec


# Physical single-site changes: each original is searched in the implementation, not in this table.
CHANGES = [
    ("closure", "p[v] |= p[j]", "p[v] |= 0"),
    ("ideal", "if any((p[v] & down)", "if any((0 & down)"),
    ("natural", "not (a & ((1 << (v + 1)) - 1))", "not (a >> v)"),
    ("rank", "r[v] = 1 + max(", "r[v] = 0 * max("),
    ("tie", "return self.lt[v][w]\n        return self.all", "return self.lt[w][v]\n        return self.all"),
    ("gap", "diff == gap", "diff == -gap"),
    ("odd", "if pc(c) % 2]", "if not pc(c) % 2]"),
    ("colors", "1 if ends & y else -1", "-1 if ends & y else 1"),
    ("odd-order", "self.lessmin(e, f)", "self.lessmin(f, e)"),
    ("prefix", "diff + d, toggled | c", "diff + d, c"),
    ("alpha-recolor", "(x ^ swap, y ^ swap)", "(x, y ^ swap)"),
    ("priority", "self.lessmin(b, e ^ b)", "self.lessmin(e ^ b, b)"),
    ("even-rank", "if e & b and pc(c) % 2 == 0", "if e & b and pc(c) % 2 == 1"),
    ("fallback", "levels[2].append((v, self.all))", "levels[2].append((v, 0))"),
    ("pivot-order", "self.lt[v][w] | ~alt", "self.lt[w][v] | ~alt"),
    ("beta-split", "self.less(w, v, r)", "self.less(v, w, r)"),
    ("beta-merge", "self.less(w, low(h), r)", "self.less(low(h), w, r)"),
    ("source", "if not (seen & self.adj[h]):", "if not (y & self.adj[h]):"),
    ("past", "seen |= h", "seen = h"),
    ("contiguous", "elif self.ind[pool | h]:", "elif self.ind[y | h]:"),
    ("sort-window", "end = len(tail)", "end = 0"),
    ("insert", "self.less(v, low(tail[j]), r)", "self.less(low(tail[j]), v, r)"),
    ("lower-floor", "elif sig[1] == 1:", "elif sig[1] <= 2:"),
    ("gamma-in", "(x, y | b) + (0,)", "(x, y) + (0,)"),
    ("gamma-out", "front = (x, y ^ b)", "front = (x, y)"),
    ("row-order", "key=lambda v: -pc(p[v] & h)", "key=lambda v: pc(p[v] & h)"),
    ("column", "self.p[bot[c]] >> top[c]", "self.p[top[c]] >> bot[c]"),
    ("splice", "bot[:c + 1] + top[c:]", "bot[:c] + top[c:]"),
    ("strips", "in (0, 1)\n", "in (0, 2)\n"),
    ("colors-weight", "mult *= factorial(a)", "mult *= 1"),
    ("kostka", "(sh[i + 1] if i + 1 < len(sh) else 0)", "0"),
    ("raw-tie", "else f.lt[w[i + 1]][v]", "else f.lt[v][w[i + 1]]"),
    ("ballot", "if all(j >= 0 for j in it.accumulate", "if all(j > 0 for j in it.accumulate"),
    ("raw-src", "for t in prior):", "for t in y):"),
    ("raw-priority", "la[v] <= la[w] else 1", "la[v] >= la[w] else 1"),
    ("gamma-sigma", "sig[1] + int(pc(v[1]) > pc(u[1]))", "sig[1] + int(pc(v[1]) < pc(u[1]))"),
    ("pieri-base", "return int(not sh)\n    n = sum(sh)", "return 0\n    n = sum(sh)"),
]


def mutate():
    path = Path(__file__)
    source = path.read_text(encoding="ascii")
    core, tail = source.split("# Physical single-site changes:", 1)
    kills = []
    with tempfile.TemporaryDirectory() as tmp:
        for i, (name, a, b) in enumerate(CHANGES):
            ck(a in core and a != b, ("missing mutation site", name))
            changed = core.replace(a, b, 1) + "# Physical single-site changes:" + tail
            compile(changed, "variant", "exec")
            p = Path(tmp, "variant_%02d.py" % i)
            p.write_bytes(changed.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run(args + [str(p), "--canary"], capture_output=True, timeout=90)
            if run.returncode == 9 and run.stdout.startswith(b"REFUTED ") and not run.stderr:
                kills.append(name)
            else:
                print("SURVIVOR/ERROR", name, run.returncode, run.stdout[-200:], run.stderr[-250:])
    ck(len(kills) == len(CHANGES), "physical variant gate")
    print("physical mutants killed", len(kills), "of", len(CHANGES), *kills)


def main():
    parser = argparse.ArgumentParser()
    for arg in ("quick", "mutate", "canary"):
        parser.add_argument("--" + arg, action="store_true")
    args = parser.parse_args()
    if args.canary:
        try:
            quick()
        except ValueError as e:
            print("REFUTED", str(e)[:200])
            sys.exit(9)
        print("canary passed")
        return
    if args.mutate:
        mutate()
        return
    print("case 2P3: tableaux=25; old=26,25; new=25,25; Pieri=4+6*2+9=25")
    print("canary vector", quick(), flush=True)
    if args.quick:
        return
    print("order: classes labels natural contains22 states old_B2 old_B2_natural "
          "tableaux old_targets natural_tableaux natural_old_targets natural_states")
    for n in range(2, 8):
        line, witnesses = full(n, n == 7)
        ck(not witnesses, "unexpected natural failure")
        print("n", n, *line, "new_B2=0 F_cycle=0 I_cycle=0 inverse_mismatch=0", flush=True)
    print("all claw-free graphs through five (n,classes,graphs,old_B2 defects):", small_graphs())
    print("claw-free non-poset checks C5/net/C7 (n,label orders,states,fixed):", general_graphs())
    print("PASS")


if __name__ == "__main__":
    main()

