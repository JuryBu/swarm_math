"""Independent referee checks. Python 3.9+, standard library; no external files or network."""
import itertools as it
import math
import sys
from collections import Counter, deque
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
stats = Counter()


def check(ok, label):
    if not ok:
        raise RuntimeError(label)
    stats[label.split(":")[0]] += 1


def lcm(values):
    return math.lcm(*values)


def comp(a, b):
    return tuple(a[j] for j in b)


def invperm(a):
    b = [0] * len(a)
    for i, j in enumerate(a):
        b[j] = i
    return tuple(b)


def cyc(g, x):
    seen = []
    y = g.identity
    while not seen or y != g.identity:
        seen.append(y)
        y = g.mul(y, x)
    return seen


def lens(items, step):
    unseen = set(items)
    answer = Counter()
    while unseen:
        x = next(iter(unseen))
        y, n = x, 0
        while y in unseen:
            unseen.remove(y)
            y = step(y)
            n += 1
        check(y == x, "permutation")
        answer[n] += 1
    return answer


def closure(x, steps):
    seen, todo = {x}, deque([x])
    while todo:
        y = todo.popleft()
        for z in steps(y):
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return seen


class Group:
    def __init__(self, name, elems, op):
        self.name = name
        self.raw = list(elems)
        self.index = {z: i for i, z in enumerate(self.raw)}
        self.t = [[self.index[op(a, b)] for b in self.raw] for a in self.raw]
        self.n, self.identity = len(self.raw), 0
        self.el = tuple(range(self.n))
        check(self.t[0] == list(self.el), "identity")
        self.inv = [row.index(0) for row in self.t]
        self.c = [[self.t[row[y]][self.inv[x]] for y in self.el] for x, row in enumerate(self.t)]
        self.cs = sorted({tuple(sorted({r[y] for r in self.c})) for y in self.el})
        self.reps = [C[0] for C in self.cs]
        self.classid = {y: j for j, C in enumerate(self.cs) for y in C}
        self.p = [cyc(self, x) for x in self.el]
        self.cent = [{y for y in self.el if self.c[x][y] == y} for x in self.el]
        self.core = [set.intersection(*(self.cent[y] for y in C)) for C in self.cs]
        self.Z = set.intersection(*self.cent)
        self.rowcache = {}

    def mul(self, x, y):
        return self.t[x][y]

    def row(self, x):
        if x not in self.rowcache:
            self.rowcache[x] = tuple(frozenset(lens(C, self.c[x].__getitem__)) for C in self.cs)
        return self.rowcache[x]


def prod(g, h):
    return Group(g.name + "x" + h.name, it.product(g.el, h.el),
                 lambda a, b: (g.mul(a[0], b[0]), h.mul(a[1], b[1])))


def met(m, n, r, twist=0):
    check(pow(r, n, m) == 1 % m and (r-1)*twist % m == 0, "presentation")
    def op(a, b):
        i, j = a
        k, s = b
        return ((i + pow(r, j, m)*k + ((j+s)//n)*twist) % m, (j+s) % n)
    return Group("M%d,%d,%d,%d" % (m, n, r, twist), it.product(range(m), range(n)), op)


def ut(p, complement=1, scale=1):
    def op(a, b):
        x, y, z, j = a
        d, e, f, k = b
        m = pow(scale, j, p)
        return ((x+m*d) % p, (y+m*e) % p, (z+m*m*f+x*m*e) % p, (j+k) % complement)
    return Group("U%d:%d" % (p, complement), it.product(range(p), range(p), range(p),
                                                          range(complement)), op)


def sym(n, even=False):
    def parity(p):
        return sum(a > b for i, a in enumerate(p) for b in p[i+1:]) % 2
    return Group(("A" if even else "S")+str(n),
                 [p for p in it.permutations(range(n)) if not even or not parity(p)], comp)


def reg(s):
    return lcm(s) in s


def comparable(a, b):
    return a % b == 0 or b % a == 0


@lru_cache(None)
def mu(n):
    if n == 1:
        return 1
    return -sum(mu(k) for k in range(1, n) if n % k == 0)


def direct(row, j):
    # Exact subset oracle: merge states only when their *entire* cycle supports agree.
    anchor = row[j]
    states = {anchor}
    for k, s in enumerate(row):
        if k != j:
            states.update({u | s for u in states})
    return all(map(reg, states))


def bounded(row, j, cap):
    unique = set(row)
    return all(reg(row[j].union(*other)) for n in range(cap)
               for other in it.combinations(unique, n))


def arithmetic(row, j):
    d = [lcm((lcm(row[j]), lcm(s))) for s in row]
    return (all(comparable(v, w) for v, w in it.combinations(set(d), 2))
            and all(v in row[j] or v in s for v, s in zip(d, row)))


def canon(g, y):
    return min(tuple(sorted(g.p[r[y]])) for r in g.c)


def examine(g):
    # Fixed-point marks obtained by testing conjugated generators against the actual H.
    # No orbit lengths enter this branch; the independent cycle walker is used only as oracle.
    classes, reps = g.cs, g.reps
    keys = {b: canon(g, b) for b in reps}
    keep = {z: min(b for b in reps if keys[b] == z) for z in set(keys.values())}
    rb = sorted(keep.values())

    @lru_cache(None)
    def mark(t, b):
        num = sum(r[t] in g.cent[b] for r in g.c)
        den = len(g.cent[b])
        check(num % den == 0, "integral_mark")
        return num // den

    strong, full, rows = True, True, {}
    for x in reps:
        j, power = g.classid[x], g.p[x]
        row = g.row(x)
        true = direct(row, j)
        check(true == bounded(row, j, 3), "three_class")
        check(true == arithmetic(row, j), "orbit_chain")
        inn = len(power) // len(set(power) & g.Z)
        full &= inn in row[j]
        # Literal subset enumeration as a cross-check for the compact truth table.
        if len(classes) <= 10:
            for mask in range(1 << len(classes)):
                if mask >> j & 1:
                    sel = [row[k] for k in range(len(classes)) if mask >> k & 1]
                    one = frozenset.union(*sel)
                    check(reg(one) == (max(one) == lcm(one)), "literal_subset")
            brute = all(reg(frozenset.union(*(row[k] for k in range(len(classes)) if m >> k & 1)))
                        for m in range(1 << len(classes)) if m >> j & 1)
            check(brute == true, "literal_actor")
        calc = {}
        for b in reps:
            i = g.classid[b]
            ker = set(power) & g.core[i]
            k = len(ker)
            z = 0
            for size in range(k, len(power)+1, k):
                if len(power) % size == 0:
                    creator = power[(len(power)//size) % len(power)]
                    z += mu(size//k)*mark(creator, b)
            # The target is a count of points, not a number of cycles.
            exact = sum(set(power) & g.cent[y] == ker for y in classes[i])
            check(z == exact, "exact_mark")
            check(len(power)//k == lcm(row[i]), "core_order")
            calc[b] = (k, z)
        for b in reps:
            check(calc[b] == calc[keep[keys[b]]], "generator_choice")
        f = calc[x][0]
        small = [k for k, z in (calc[b] for b in rb) if k < f and f % k == 0]
        cond = (all(comparable(calc[b][0], f) for b in rb),
                all(comparable(k, h) for k, h in it.combinations(set(small), 2)),
                calc[x][1] > 0,
                all(z > 0 for k, z in (calc[b] for b in rb) if k < f and f % k == 0))
        check(all(cond) == true, "T1_actor")
        strong &= true
        rows[x] = (true, cond)
    check(strong == all(rows[x][0] for x in rb), "cyclic_reps")
    # Every nongenerator is also tested in its own entry (or that of a conjugate).
    for y in g.el:
        z = keep[canon(g, y)]
        check(rows[g.reps[g.classid[y]]][0] == rows[z][0], "actor_generator")
    stats["catalogue"] += 1
    return strong, full, rows


def frobenius(g, kernel, complement):
    conjugates = {frozenset(r[h] for h in complement) for r in g.c}
    check(all(S & T == {0} for S, T in it.combinations(conjugates, 2)), "Frob_intersections")
    check(set.union(set(kernel), *conjugates) == set(g.el), "Frob_cover")
    for h in complement - {0}:
        check(g.cent[h] <= complement, "Frob_centralizer")
        check(len(g.p[h]) in g.row(h)[g.classid[h]], "Frob_anchor")
    for x in kernel:
        for y in set(g.el) - kernel:
            check(len(set(g.p[x]) & g.cent[y]) == 1, "Frob_outside")


def seven():
    x = (1, 2, 0, 4, 5, 6, 3)
    i, t = invperm(x), (1, 0, 2, 3, 4, 5, 6)
    def conj(g, h):
        return comp(comp(g, h), invperm(g))
    W = list(it.permutations(range(7)))
    C = {conj(g, x) for g in W}
    T = {conj(g, t) for g in W}
    def act(y):
        return comp(comp(x, y), i)
    a, b = lens(C, act), lens(T, act)
    check(len(C) == 420 and len(T) == 21, "S7_sizes")
    check(set(b) == {2, 3, 4, 12} and 6 not in a and 12 in a, "S7_actor")
    check(reg(set(lens(C | T, lambda h: conj(t, h)))), "S7_second")
    print("S7 anchor / transpositions cycles:", sorted(a.items()), sorted(b.items()))


def wreath_bad():
    # W = D24 wr S2. A rotation pair has commuting anchor but a one-reflection
    # class moves in cycles of two or three, never six. No large table needed.
    D = met(12, 2, 11)
    r, s, u = (D.index[z] for z in [(3, 0), (0, 1), (2, 0)])
    def mul(a, b):
        i, j, k = b
        if a[2]:
            i, j = j, i
        return D.mul(a[0], i), D.mul(a[1], j), a[2] ^ k
    def inverse(a):
        i, j, k = a
        return (D.inv[j], D.inv[i], k) if k else (D.inv[i], D.inv[j], k)
    def conj(a, b):
        return mul(mul(a, b), inverse(a))
    x = (r, u, 0)
    W = list(it.product(D.el, D.el, range(2)))
    Cs, rest = [], set(W)
    while rest:
        y = min(rest)
        C = {conj(g, y) for g in W}
        rest.difference_update(C)
        Cs.append(C)
    rows = [set(lens(C, lambda y: conj(x, y))) for C in Cs]
    A = next(i for i, C in enumerate(Cs) if x in C)
    B = next(i for i, C in enumerate(Cs) if (s, 0, 0) in C)
    es = set(map(lcm, rows))
    check(rows[A] == {1} and rows[B] == {2, 3}, "drop_strict_mark")
    check(all(comparable(i, j) for i, j in it.combinations(es, 2)), "only_strict_mark")
    print("D24 wr S2 actor: class orders", sorted(es), "bad class lengths", sorted(rows[B]))


def graham():
    # Graham, Hexagon 2611.00856v1, Appendix A, size 1890. Mathematical matrices only.
    # Realize affine maps as ordinary permutations on the disjoint union of four planes.
    I = (1, 0, 0, 1)
    data = [(2, (0,1,1,1), I, (1,1,0,1), (0,1)),
            (3, I, (1,1,0,1), (2,0,0,1), (0,1)),
            (5, (0,4,1,4), (0,4,1,4), (1,4,0,4), (1,0)),
            (7, (2,0,0,4), (4,0,0,2), (0,1,1,0), (1,0))]
    def perm(which):
        result = []
        for j, (q, a, b, p, v) in enumerate(data):
            start = len(result)
            M, shift = I, (0, 0)
            if which in (0, 1):
                M = (a, b)[which]
            elif which == 2:
                M = p
                shift = (M[0]*v[0]+M[1]*v[1], M[2]*v[0]+M[3]*v[1])
            elif (which-3)//2 == j:
                shift = ((1, 0), (0, 1))[(which-3) % 2]
            for i, k in it.product(range(q), repeat=2):
                d = (M[0]*i+M[1]*k+shift[0]) % q
                e = (M[2]*i+M[3]*k+shift[1]) % q
                result.append(start+d*q+e)
        return tuple(result)
    x = perm(2)
    gens = [(p, invperm(p)) for p in map(perm, range(11))]
    C = closure(x, lambda y: (comp(comp(g, y), h) for g, h in gens))
    ix = invperm(x)
    cycles = lens(C, lambda y: comp(comp(x, y), ix))
    order = lcm(lens(range(len(x)), x.__getitem__))
    check(len(C) == 1890 and order == lcm(cycles) == 420 and order not in cycles, "drop_anchor_mark")
    print("Graham conjugacy class cycles:", sorted(cycles.items()))


def special(p, r, T):
    # Heisenberg group with alternating cocycle and semidirect action by T (2x2).
    # Let the determinant scale the central coordinate, for both symplectic and
    # fixed-point-free examples. Enumerate classes by generators, not a Cayley table.
    def mm(a, b):
        A, B, C, D = a
        e, f, g, h = b
        return tuple(t % p for t in (A*e+B*g, A*f+B*h, C*e+D*g, C*f+D*h))
    mats = [(1, 0, 0, 1)]
    for j in range(r):
        mats.append(mm(T, mats[-1]))
    check(mats[-1] == mats[0] and len(set(mats[:-1])) == r, "matrix_order")
    def mult(x, y):
        a, b, c, j = x
        u, v, w, k = y
        A, B, C, D = mats[j]
        s, t = (A*u+B*v) % p, (C*u+D*v) % p
        return (a+s) % p, (b+t) % p, (c+(A*D-B*C)*w+a*t-b*s) % p, (j+k) % r
    e = (0, 0, 0, 0)
    def inverse(x):
        a, b, c, j = x
        return mult((0, 0, 0, -j % r), (-a, -b, -c, 0))
    gens = [(1,0,0,0), (0,1,0,0), (0,0,0,1)]
    def cc(g, h):
        return mult(mult(g, h), inverse(g))
    E = set(it.product(range(p), range(p), range(p), range(r)))
    check(len(closure(e, lambda y: (mult(y, g) for g in gens))) == len(E), "generated")
    ans, rest = [], E.copy()
    while rest:
        x = min(rest)
        C = closure(x, lambda y: (cc(g, y) for g in gens))
        rest -= C
        powx = [e]
        z = x
        while z != e:
            powx.append(z)
            z = mult(z, x)
        ds = [i for i in range(1, len(powx)+1) if len(powx) % i == 0]
        def comm(k, y):
            h = powx[k % len(powx)]
            return mult(y, h) == mult(h, y)
        inn = next(k for k in ds if all(comm(k, g) for g in gens))
        def period(y):
            return next(k for k in ds if comm(k, y))
        y = next((y for y in sorted(C) if period(y) == inn), None)
        if p == 7:
            # Type with nonabelian Frobenius kernel and complement action by a scalar.
            if x[3]:
                check(y is not None, "Frob_nonabelian_complement")
            else:
                inside = {period(z) for z in E if z[3] == 0}
                outside = {period(z) for z in E if z[3]}
                check(inside <= {1, 7} and outside == {len(powx)}, "Frob_nonabelian_kernel")
        ans.append((x, y, inn))
    return ans, mult


def actor_product_cert():
    # Coprime positive nonabelian example, neither a direct enumeration of all
    # subsets of 922740 points nor a substitution of Theorem 5 as an oracle.
    G = sym(5, True)
    witnesses = []
    for x in G.reps:
        n = len(G.p[x]) // len(set(G.p[x]) & G.Z)
        y = next(y for y in G.cs[G.classid[x]] if len(G.p[x])//len(set(G.p[x]) & G.cent[y]) == n)
        witnesses.append((x, y, n))
    # Find a determinant-one nonsplit torus element of order 7 over F_13.
    def mat7(t):
        u, v = 0, 1
        for k in range(7):
            u, v = -v % 13, (u+t*v) % 13
        return (u, v) == (0, 1)
    t = next(t for t in range(13) if mat7(t))
    W, mul = special(13, 7, (0,-1,1,t))
    check(math.gcd(G.n, 13**3*7) == 1 and all(y is not None for x,y,n in W), "T5_positive")
    for (a,b,n), (x,y,m) in it.product(witnesses, W):
        v, w, count = 0, (0,0,0,0), 0
        while True:
            v, w, count = G.mul(v,a), mul(w,x), count+1
            if G.mul(v,b) == G.mul(b,v) and mul(w,y) == mul(y,w):
                break
        check(count == lcm((n,m)), "T5_positive_pair")
    print("A5 x (Heis13:C7):", len(witnesses)*len(W), "anchor witnesses")


def catalogue():
    for n in range(1, 14):
        check(examine(met(n,1,1))[:2] == (True,True), "abelian")
    for n in range(3, 19):
        check(examine(met(n,2,n-1))[0], "dihedral")
    for n in (4,6,8,10,12,14,16):
        examine(met(n,2,n-1,n//2))
    for m in range(3, 17):
        for r in range(2, m-1):
            if math.gcd(r,m) != 1:
                continue
            order = next(k for k in range(1,m) if pow(r,k,m) == 1)
            if order <= 6:
                examine(met(m,order,r))
    for n in (3,4,5):
        examine(sym(n))
        examine(sym(n,True))
    for m,n,r in [(5,4,2),(7,3,2),(11,5,3),(13,6,4),(15,2,14)]:
        g = met(m,n,r)
        K = {i for i,(a,b) in enumerate(g.raw) if not b}
        H = {i for i,(a,b) in enumerate(g.raw) if not a}
        frobenius(g,K,H)
        check(examine(g)[0], "Frob_strong")
    # Q8 acting freely on the additive plane over F3. Complement is not cyclic.
    I = (1,0,0,1)
    def mm(x,y):
        a,b,c,d = x
        e,f,g,h = y
        return tuple(k % 3 for k in (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h))
    H = sorted(closure(I, lambda y: (mm(y,z) for z in [(0,1,2,0),(1,1,1,2)])))
    H = [I] + [h for h in H if h != I]
    def qop(x,y):
        a,b,M = x
        u,v,N = y
        j,k,l,m = M
        return (a+j*u+k*v) % 3, (b+l*u+m*v) % 3, mm(M,N)
    G = Group("F9:Q8", it.product(range(3),range(3),H), qop)
    K = {i for i,(a,b,M) in enumerate(G.raw) if M == I}
    HH = {i for i,(a,b,M) in enumerate(G.raw) if (a,b) == (0,0)}
    check(len(HH) == 8 and len(K) == 9, "Frob_Q8")
    frobenius(G,K,HH)
    check(examine(G)[0], "Frob_strong")
    special(7,3,(2,0,0,2))
    d, h, f = met(4,2,3), ut(3), met(7,3,2)
    q = met(4,2,3,2)
    for P in (d,q,h,ut(2),met(8,2,3)):
        check(examine(P)[0], "T4_p")
        check(examine(prod(P,met(3,1,1)))[0], "T4_one")
    for P in (d,q):
        G = prod(P,h)
        yes, af, rows = examine(G)
        check(not yes and G.n == 216, "T4_two")
        for x in G.reps:
            check(bounded(G.row(x),G.classid[x],2), "all_pairs_216")
        check(any(c == (True,False,True,True) for _,c in rows.values()), "drop_chain")
        # Exhibit s, t and actual spectra at a single concrete noncentral actor.
        a,b = P.index[(1,0)], h.index[(1,0,0,0)]
        s,t = P.index[(0,1)], h.index[(0,1,0,0)]
        x = G.index[(a,b)]
        inds = [G.classid[G.index[z]] for z in [(a,b),(s,0),(0,t)]]
        check([G.row(x)[j] for j in inds] == [{1},{2},{3}], "displayed_216")
    s3 = met(3,2,2)
    E = prod(s3,s3)
    x, z = s3.index[(0,1)], s3.index[(1,0)]
    a, b = E.index[(x,z)], E.index[(0,x)]
    r = E.row(a)
    check(r[E.classid[a]] == {1,2} and r[E.classid[b]] == {3}, "KSS_2.8")
    check(examine(E)[2][E.reps[E.classid[a]]][1] == (False,True,True,True), "drop_comparable")
    for P,H,status in [(d,d,True),(d,met(3,1,1),True),(met(3,1,1),d,True),(d,f,False),(f,d,False)]:
        G = prod(P,H)
        check(examine(G)[0] == status, "T5_hypotheses")
    G = prod(d,f)
    x, k = d.index[(1,0)], d.index[(0,1)]
    for y, L, expect in [(f.index[(0,1)],None,[3,2]),(f.index[(1,0)],f.index[(0,1)],[1,2,7])]:
        a = G.index[(x,y)]
        selected = [a,G.index[(k,0)]]
        if L is not None:
            selected.append(G.index[(0,L)])
        spectra = [G.row(a)[G.classid[v]] for v in selected]
        check([lcm(s) for s in spectra] == expect and not reg(frozenset.union(*spectra)), "T5_branches")
    # Dropping just one factor's anchor-fullness, in either order: A5 and C29:C7.
    good, bad = sym(5,True), met(29,7,16)
    check(examine(good)[:2] == (True,True) and examine(bad)[:2] == (True,False), "T5_one_anchor")
    check(math.gcd(good.n,bad.n) == 1, "coprime")
    x = bad.index[(1,0)]
    y = good.index[(1,2,0,3,4)]
    s = bad.index[(0,1)]
    r = bad.row(x)
    a = good.row(y)[good.classid[y]]
    pair = {lcm((b,c)) for b in r[bad.classid[x]] for c in a}
    check(lcm(pair) == 3 and r[bad.classid[s]] == {29} and not reg(pair | {29}), "T5_one_missing")
    actor_product_cert()


def arithmetic_mutations():
    g = met(3,2,2)
    s, r = g.index[(0,1)], g.index[(1,0)]
    C = g.cs[g.classid[r]]
    H = g.cent[r]
    B = set(g.p[r])
    NG = {y for y in g.el if {g.c[y][v] for v in B} == B}
    check(len(H) == 3 and len(NG) == 6 and g.row(s)[g.classid[r]] == {2}, "normalizer_not_centralizer")
    check(sum(s in g.cent[y] for y in C) == 0 and all(s in NG for y in C), "wrong_target_mark")
    # A point on the anchor need not be a kernel point. The inversion sign matters
    # even when the anchor DOES have full-length points.
    A = set(g.p[s])
    T = g.cs[g.classid[s]]
    K = A & g.core[g.classid[s]]
    check(len(K) == 1 < len(A & g.cent[s]), "core_not_representative")
    masks = [sum(U <= g.cent[y] for y in T) for U in (K,A)]
    check(masks == [3,1] and sum(masks) != masks[0]-masks[1] == 2, "mobius_sign")
    check(len(T) != len(g.el) and len(g.el) == len(g.cent[s])*len(T), "mark_denominator")
    # Above-anchor kernels need NOT form a chain. A5 x A5 is anchor-full;
    # (involution,3-cycle) acts with full order six on its anchor, but with
    # respective orders two and three on axis classes.
    a = sym(5,True)
    check(examine(a)[:2] == (True,True), "full_factor")
    w = a.index[(1,0,3,2,4)]
    v = a.index[(1,2,0,3,4)]
    W,V = a.cs[a.classid[w]],a.cs[a.classid[v]]
    def f(y):
        return a.c[w][y[0]],a.c[v][y[1]]
    an = set(lens(it.product(W,V),f))
    ax = set(lens(it.product(W,[0]),f))
    ay = set(lens(it.product([0],V),f))
    check(lcm(an) == 6 and 6 in an and (lcm(ax),lcm(ay)) == (2,3), "too_strong_chain")
    # All anchor-full groups pass every union: Cartesian full witnesses can
    # be checked directly on every A5 x A5 anchor class, with no Theorem 5.
    for x,y in it.product(a.reps,repeat=2):
        E = it.product(a.cs[a.classid[x]],a.cs[a.classid[y]])
        f = lambda pair: (a.c[x][pair[0]],a.c[y][pair[1]])
        check(lcm((len(a.p[x]),len(a.p[y]))) in lens(E,f), "noncoprime_positive")


if __name__ == "__main__":
    arithmetic_mutations()
    seven()
    wreath_bad()
    graham()
    catalogue()
    print("COUNTS", " ".join("%s=%d" % kv for kv in sorted(stats.items())))
    print("PASS")
