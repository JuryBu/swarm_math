"""Blind, offline checks. No manuscript imports. --mutate: actual source changes in temporary files."""
from itertools import combinations as comb, permutations, product
from collections import defaultdict, deque
from functools import lru_cache
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def ok(b, name):
    if not b:
        raise Failure(name)


R = tuple(permutations(range(3)))
H = tuple(range(6))
I = (0, 0)
HT = tuple(tuple(R.index(tuple(a[i] for i in b)) for b in R) for a in R)
HI = tuple(row.index(0) for row in HT)


def prod(x, y):
    return HT[x[0]][y[0]], x[1] + y[1]  #! chart | HT[y[0]][x[0]], x[1] + y[1]


def inv(x):
    return HI[x[0]], -x[1]  #! chart | x[0], -x[1]


def act(h, x):
    return HT[HT[h][x[0]]][HI[h]], x[1]  #! chart | HT[HT[HI[h]][x[0]]][h], x[1]


def lab(a, b, c):
    return prod(c, inv(prod(a, b)))  #! chart | prod(inv(prod(a, b)), c)


def le(a, b):
    return b[1] >= a[1]  #! chart | b[1] > a[1]


def frame(f, a, s):
    e = {(i, j): HT[HT[HI[s[i]]][h]][s[j]] for (i, j), h in f.items()}
    t = {idx: act(HI[s[idx[0]]], x) for idx, x in a.items()}
    return e, t


def typ(f, a):
    return all(HT[x[0]][HT[f[i, j]][f[j, k]]] == f[i, k] for (i, j, k), x in a.items())


def tet(f, a, verts):
    for i, j, k, l in comb(verts, 4):
        faces = ((i, k, l), (i, j, k), (i, j, l), (j, k, l))
        if all(t in a for t in faces):
            x, y, z, w = (a[t] for t in faces)
            if prod(x, y) != prod(z, act(f[i, j], w)):
                return False
    return True


def labels(g, verts):
    out = {}
    for i, j, k in comb(verts, 3):
        if all(e in g for e in ((i, j), (j, k), (i, k))):
            out[i, j, k] = lab(g[i, j], g[j, k], g[i, k])
    return out


def chart_edge(a, i, j, r):
    if r == i or r == j:
        return I
    if r < i:
        return inv(a[r, i, j])  #! chart | a[r, i, j]
    if j < r:
        return inv(a[i, j, r])  #! chart | a[i, j, r]
    return a[i, r, j]  #! chart | inv(a[i, r, j])


def bounds(g, n, p, q):
    lo = [prod(g[p, j], g[j, q]) for j in range(p + 1, q)]
    hi = [prod(inv(g[i, p]), g[i, q]) for i in range(p)]
    hi += [prod(g[p, k], inv(g[q, k])) for k in range(q + 1, n + 1)]
    return lo, hi


def chart():
    count = checked = 0
    # Test the nonabelian order of every matrix operation separately from the cone comparisons.
    for a, b in product(H, repeat=2):
        u = (a, -2)
        v = (b, 3)
        ok(prod(u, v) == (R.index(tuple(R[a][x] for x in R[b])), 1), "product")
        ok(inv(u) == (R.index(tuple(R[a].index(i) for i in range(3))), 2), "inverse")
        ok(prod(act(a, v), u) == prod(u, v), "action")
    ok(le(I, I) and le((2, 4), (3, 4)) and not le((0, 1), I), "preorder")
    for n in range(2, 8):
        vs = range(n + 1)
        for p, q in comb(vs, 2):
            for r in vs:
                if r in (p, q):
                    continue
                count += 1
                g = {(i, j): ((2*i*i + 3*j + i*j + r) % 6, (j-i)**2) for i, j in comb(vs, 2)}
                f = {e: x[0] for e, x in g.items()}
                a = labels(g, vs)
                s = [(i**2 + r + p + 2*q) % 6 for i in vs]
                f0, a0 = frame(f, a, s)
                ok(typ(f0, a0) and tet(f0, a0, vs), "initial simplex")
                missing = (p, q)
                ef = {e: h for e, h in f0.items() if e != missing}
                af = {t: x for t, x in a0.items() if not (p in t and q in t)}
                ss = [ef[i, r] if i < r else HI[ef[r, i]] if r < i else 0 for i in vs]
                en, an = frame(ef, af, ss)
                gg = {e: chart_edge(an, *e, r) for e in en}
                ok(all(en[e] == x[0] for e, x in gg.items()) and labels(gg, vs) == an, "chart recovery")
                lo, hi = bounds(gg, n, p, q)
                ok(all(le(x, y) for x in lo for y in hi), "chart compatibility")
                lv = max([x[1] for x in lo] or [-150])
                hv = min([x[1] for x in hi] or [150])
                ok(lv <= hv, "chart range")
                for v in {lv - 1, lv, hv, hv + 1, 0}:
                    for h in H:
                        cand = (h, v)
                        gg[missing] = cand
                        anew = labels(gg, vs)
                        good = all(x[1] >= 0 for x in anew.values())
                        interval = all(le(x, cand) for x in lo) and all(le(cand, x) for x in hi)
                        ok(good == interval, "exact admissible set")
                        if good:
                            ff = dict(en)
                            ff[missing] = h
                            rr, aa = frame(ff, anew, [HI[x] for x in ss])
                            ok(typ(rr, aa) and tet(rr, aa, vs), "filled equations")
                            ok(all(rr[e] == z for e, z in ef.items()), "known edges")
                            ok(all(aa[t] == z for t, z in af.items()), "known triangles")
                        checked += 1
    return count, checked


# Each letter in a formal P word is an H-action word and a base symbol. Free H on h,k;
# only Peiffer and equivariant CW=DW may be used. NO cancellation of P words.
def red(s):
    a = []
    for c in s:
        if a and a[-1] == c.swapcase():
            a.pop()
        else:
            a.append(c)
    return ''.join(a)


def rev(s):
    return s[::-1].swapcase()


def ac(s, w):
    return tuple((red(s+h), b) for h, b in w)


def deg(w):
    return red(''.join(h + ('k' if b == 'w' else 'h') + rev(h) for h, b in w))


def rew(w):
    for i in range(len(w) - 1):
        x, y = w[i:i+2]
        start, end = w[:i], w[i+2:]
        yield start + ac(deg((x,)), (y,)) + (x,) + end
        yield start + (y,) + ac(rev(deg((y,))), (x,)) + end
        if x[0] == y[0] and y[1] == 'w' and x[1] in ('c', 'd'):
            z = 'c' if x[1] == 'd' else 'd'
            yield start + ((x[0], z), y) + end


def equiv(u, v):
    if u == v:
        return True
    if len(u) != len(v):
        return False
    seen = {u}
    todo = deque([(u, 0)])
    while todo:
        w, n = todo.popleft()
        if n >= 5:
            continue
        for w1 in rew(w):
            if w1 == v:
                return True
            if w1 not in seen:
                seen.add(w1)
                todo.append((w1, n+1))
    return False


def symbolic():
    w, c, d = ((('', b),) for b in 'wcd')
    D = ac('h', w)  #! symbolic | ac('H', w)
    C = c + w  #! symbolic | w + c
    vs = range(6)
    f = {e: '' for e in comb(vs, 2) if e != (0, 3)}
    a = {t: () for t in comb(vs, 3) if not (0 in t and 3 in t)}
    f[1, 2] = 'K'  #! symbolic | 'k'
    f[2, 3] = f[2, 4] = f[2, 5] = 'H'  #! symbolic | 'h'
    f[4, 5] = rev(deg(D))  #! symbolic | deg(D)
    a[0, 1, 2] = w
    a[0, 2, 4] = c
    a[0, 2, 5] = d
    a[0, 4, 5] = a[1, 4, 5] = a[3, 4, 5] = D
    a[1, 2, 3] = a[1, 2, 4] = a[1, 2, 5] = C
    a[2, 4, 5] = w
    for (i, j, k), b in a.items():
        ok(red(deg(b) + f[i, j] + f[j, k]) == f[i, k], "symbolic type")
    ids = []
    for i, j, k, l in comb(vs, 4):
        if not (i == 0 and 3 in (j, k, l)):
            u = a[i, k, l] + a[i, j, k]
            v = a[i, j, l] + ac(f[i, j], a[j, k, l])
            ok(equiv(u, v), "formal Peiffer diagram " + str((i, j, k, l)))
            ids.append(1000*i+100*j+10*k+l)
    ok(ids == [124, 125, 145, 245, 1234, 1235, 1245, 1345, 2345], "nine diagrams")
    rhs = [a[0, j, k] + ac(f[0, j], a[j, 3, k]) for j in (1, 2) for k in (4, 5)]
    ok(rhs == [(), (), c, d], "four mixed constraints")
    ok(not equiv(c, d) and not equiv(c, ()) and equiv(c+w, d+w), "no P cancellation")
    return len(f), len(a), len(ids), len(rhs)


def section_four():
    cases = tests = 0
    # Group G = S3 x Z. P has nontrivial units; independently test also S3 x <2,3>.
    for kk in ((0, 1, 3, 4), (1, -1, 5, 4), (0, 0, 0, 0), (-3, -3, 0, 2)):
        for hole in (False, True):
            def positive(x):
                return x[1] >= 0 and (not hole or x[1] != 1)
            for shift in H:
                L = {1: (shift, kk[0]), 2: (HT[shift][3], kk[1])}
                U = {4: (HT[4][shift], kk[2]), 5: (HT[5][shift], kk[3])}
                g = {(0, j): I for j in L}
                for j in L:
                    g[j, 3] = L[j]
                for k in U:
                    g[3, k] = I
                    g[0, k] = g[1, k] = g[2, k] = U[k]
                # Slack of at least two: common lower bounds even in the perforated cone.
                g[1, 2] = (2, min(0, kk[0]-kk[1])-2)
                g[4, 5] = (4, min(0, kk[3]-kk[2])-2)
                a = labels(g, range(6))
                f = {e: x[0] for e, x in g.items()}
                ok(len(g) == 14 and len(a) == 16 and typ(f, a) and tet(f, a, range(6)), "visible data")
                ok(all(positive(x) for x in a.values()), "downward slack")
                m = {(j,k): prod(a[0,j,k], act(f[0,j], a[j,3,k])) for j in L for k in U}
                ok(all(prod(m[j,k], L[j]) == U[k] for j in L for k in U), "mixed visible RHS")
                want = {(h,v) for h in H for v in range(max(kk[:2]), min(kk[2:])+1)
                        if all(positive(prod((h,v), inv(x))) for x in L.values())
                        and all(positive(prod(x, inv((h,v)))) for x in U.values())}
                seen = set()
                # Enumerate arbitrary first missing face, no choice of missing edge. Other faces are forced.
                for u in product(H, range(min(kk[2:])-kk[0]+1)):
                    z = {k: prod(m[1,k], inv(u)) for k in U}
                    y2 = prod(inv(z[4]), m[2,4])  #! section_four | prod(m[2,4], inv(z[4]))
                    if not all(positive(x) for x in [u, y2, *z.values()]):
                        continue
                    ok(prod(z[5], y2) == m[2,5], "fourth rectangle corner")
                    t = prod(u, L[1])  #! section_four | prod(L[1], u)
                    ok(prod(y2, L[2]) == t, "free filler lower")
                    ok(all(prod(z[k], t) == U[k] for k in U), "free filler upper")
                    af = dict(a)
                    for j, yy in [(1,u),(2,y2)]:
                        af[0,j,3] = yy
                    for k, zz in z.items():
                        af[0,3,k] = zz
                    ef = dict(f)
                    ef[0,3] = HT[u[0]][HT[f[0,1]][f[1,3]]]
                    ok(typ(ef, af) and tet(ef, af, range(6)), "all six hidden diagrams")
                    seen.add(t)
                    tests += 1
                ok(want == seen, "all free fillers")
                if kk == (0,1,3,4):
                    ok(len(seen) == (0 if hole else 18), "three scalar factorizations")
                cases += 1
    return cases, tests


def refine():
    tested = 0
    for a,b,c in product(range(9), repeat=3):
        d = a+b-c
        if d < 0:
            continue
        sols = set()
        for x in range(max(0, c-b), min(a,c)+1):
            row1 = x, a-x
            row2 = c-x, b-c+x  #! refine | c-x, b+c-x
            ok(sum(row1) == a and sum(row2) == b, "row sums")
            ok(row1[0]+row2[0] == c and row1[1]+row2[1] == d, "column sums")
            sols.add(row1+row2)
        ok(sols and all(min(s) >= 0 for s in sols), "positive refinement")
        tested += 1
    for l1,l2,u1,u2 in product(range(-3,4), repeat=4):
        if max(l1,l2) > min(u1,u2):
            continue
        a, b = u1-l1, u2-l2
        c, d = u2-l1, u1-l2  #! refine | u1-l2, u2-l1
        got = set()
        for x in range(a+1):
            y,z = a-x,c-x
            w = b-z
            if min(y,z,w) < 0 or y+w != d:
                continue
            ok(l1+x == u1-y == u2-z == l2+w, "matrix interpolation")
            got.add(l1+x)
        ok(got == set(range(max(l1,l2), min(u1,u2)+1)), "all interpolants")
        tested += 1
    return tested


# Direct commutative nerve: enumerate every simplex by assigning triangle entries,
# accepting exactly tetrahedron equalities. No charts, cancellation or theorem.
@lru_cache(None)
def tri(n):
    return tuple(comb(range(n+1), 3))


def face_tuple(v, n, p):
    return tuple(x for t, x in zip(tri(n), v) if p not in t)


def compatible_count(facets, n, p, q):
    lc = defaultdict(int)
    rc = defaultdict(int)
    for x in facets:
        lc[face_tuple(x,n-1,q-1)] += 1
        rc[face_tuple(x,n-1,p)] += 1
    return sum(k*rc[a] for a,k in lc.items())


def all_comm(tab,n):
    tt = tri(n)
    at = {t:i for i,t in enumerate(tt)}
    gates = [[] for _ in tt]
    for i,j,k,l in comb(range(n+1),4):
        g = [at[t] for t in ((i,k,l),(i,j,k),(i,j,l),(j,k,l))]
        gates[max(g)].append(g)
    x = [0]*len(tt)
    def back(s):
        if s == len(tt):
            yield tuple(x)
            return
        for v in range(len(tab)):
            x[s] = v
            if all(tab[x[i]][x[j]] == tab[x[k]][x[l]] for i,j,k,l in gates[s]):
                yield from back(s+1)
    return tuple(back(0))


def comm_span():
    all_stats = []
    for tab in (((0,1),(1,0)), ((0,1),(1,1))):
        sims = [all_comm(tab,n) for n in range(6)]
        ok(len(sims[2]) == 2 and len(sims[3]) in (8,10), "small simplices")
        if tab[1][1] == 1:
            ok((0,1,0,1) not in sims[3] and (1,1,0,0) in sims[3], "or boundary orientation")
        if tab[1][1] == 0:
            ok([len(z) for z in sims] == [1,1,2,8,64,1024], "C2 dimensions")
        spans = bad = 0
        for n in range(2,6):
            for p,q in comb(range(n+1),2):
                need = compatible_count(sims[n-1],n,p,q)
                actual = {(face_tuple(x,n,p),face_tuple(x,n,q)) for x in sims[n]}
                ok(len(actual) <= need, "restriction square")
                if tab[1][1] == 0:
                    ok(len(actual) == need, "C2 span")
                if n == 5 and (p,q) == (0,3) and tab[1][1]:
                    ok(need > len(actual), "idempotent missing filler")
                spans += need
                bad += need-len(actual)
        all_stats.append(([len(z) for z in sims],spans,bad))
    return all_stats


def gen_tables(n):
    # Identity fixed at 0. A negative cell is undecided. DFS forces all implications
    # (ij)k=i(jk) whose two inner products exist and one outer value is known.
    A = list(range(n)) + sum(([i]+[-1]*(n-1) for i in range(1,n)), [])
    triples = [(i*n+j,j*n+k,k,i*n) for i,j,k in product(range(1,n), repeat=3)]
    slots = [i*n+j for i in range(1,n) for j in range(1,n)]
    slots.sort(key=lambda a:(a//n != a%n,a))
    def close(t):
        dirty = True
        while dirty:
            dirty = False
            for u,v,k,i in triples:
                if t[u] < 0 or t[v] < 0:
                    continue
                l,r = t[u]*n+k,i+t[v]
                if l == r:
                    continue
                a,b = t[l],t[r]
                if a >= 0 and b >= 0:
                    if a != b:
                        return False
                elif a >= 0:
                    t[r] = a
                    dirty = True
                elif b >= 0:
                    t[l] = b
                    dirty = True
        return True
    def back(t):
        if not close(t):
            return
        k = next((i for i in slots if t[i] < 0),None)
        if k is None:
            yield tuple(tuple(t[i*n:(i+1)*n]) for i in range(n))
        else:
            for v in range(n):
                s = t.copy()
                s[k] = v
                yield from back(s)
    yield from back(A)


def autos(T):
    n = len(T)
    return tuple(h for h in permutations(range(n)) if h[0] == 0
                 and all(h[T[i][j]] == T[h[i]][h[j]] for i,j in product(range(n),repeat=2)))


def Pdata(T):
    n = len(T)
    hs = autos(T)
    P = [(a,h) for a,h in product(range(n),hs) if all(T[a][x] == T[h[x]][a] for x in range(n))]
    def m(x,y):
        a,h = x
        b,k = y
        return T[a][b],tuple(h[i] for i in k)
    table = tuple(tuple(P.index(m(x,y)) for y in P) for x in P)
    return hs,P,table


def finite():
    stats = []
    for n in range(2,6):
        seen = set()
        label = iso = pos = ncpos = 0
        for t in gen_tables(n):
            label += 1
            if t in seen:
                continue
            iso += 1
            for tail in permutations(range(1,n)):
                a = (0,)+tail
                seen.add(tuple(tuple(a[t[a.index(i)][a.index(j)]] for j in range(n)) for i in range(n)))
            ok(all(t[t[i][j]][k] == t[i][t[j][k]] for i,j,k in product(range(n),repeat=3)), "associativity")
            hs,P,T = Pdata(t)
            c = {a for a in range(n) if all(t[a][x] == t[x][a] for x in range(n))}
            units = {a for a in range(n) if any(t[a][b] == t[b][a] == 0 for b in range(n))}
            good = c <= units
            ok((all(len(set(row)) == len(P) for row in T) and
                all(len(set(col)) == len(P) for col in zip(*T))) == good, "finite center")
            if not good:
                e = next(a for a in c-units if t[a][a] == a)
                finite_obstruction(t,e)
            ker = {a for a,h in P if h == tuple(range(n))}
            ok(ker == c, "kernel center")
            for a,h in P:
                hh,v = h,a
                while hh != tuple(range(n)):
                    v = t[v][a]
                    hh = tuple(hh[i] for i in h)
                ok(v in c and (not good or a in units), "power central")
                if good:
                    ainv = next(b for b in units if t[a][b] == t[b][a] == 0)
                    ok((ainv, tuple(h.index(i) for i in range(n))) in P, "graded inverse")
            pos += int(good)
            ncpos += int(good and len(units) != n)
        ok(len(seen) == label, "orbit sizes")
        stats.append((n,label,iso,pos,ncpos))
    ok([row[1:3] for row in stats] == [(2,2),(11,7),(156,35),(4122,228)], "monoid counts")
    return stats


def nat(T, h, k):
    return tuple(a for a in range(len(T)) if all(T[a][h[x]] == T[k[x]][a] for x in range(len(T))))


def mulperm(h,k):
    return tuple(h[x] for x in k)  #! native | tuple(k[x] for x in h)


def native():
    # Exact low-dimensional Duskin nerve via M-valued transformations BETWEEN known endpoint arrows.
    # S3: all its automorphisms are generated here as table bijections, not assumed inner.
    L = ((0,1,2),(1,1,1),(2,2,2))
    J = tuple(tuple(min(i+j,3) for j in range(4)) for i in range(4))
    ans = []
    for T in (L,HT,J):
        hs = autos(T)
        hom = {(h,k): nat(T,h,k) for h in hs for k in hs}
        f2 = list(comb(range(3),2))
        f3 = list(comb(range(4),2))
        fs = tuple(hs)
        base = {}
        need = {}
        for x in product(fs,repeat=3):
            h01,h02,h12 = x
            for a in hom[mulperm(h01,h12), h02]:
                base[x+(a,)] = x
        for p,q in comb(range(3),2):
            cp = {(x[2-p],x[2-q]) for x in base}
            ok(len(cp) == len(fs)**2, "two faces of triangle")
        facet = [[f3.index(e) for e in f3 if p not in e] for p in range(4)]
        # x uses lexicographic edges of triangle: indices 0:01, 1:02, 2:12.
        pairs = tuple(comb(range(4),2))
        for p,q in pairs:
            c0,c1 = defaultdict(int),defaultdict(int)
            for x in base:
                c0[x[2-(q-1)]] += 1
                c1[x[2-p]] += 1
            need[p,q] = sum(c0[i]*c1[i] for i in fs)
        outputs = {s:set() for s in pairs}
        ns = 0
        for f in product(fs,repeat=6):
            # Face indexed by omitted vertex; test the four independently typed labels directly.
            ee = [tuple(f[i] for i in row) for row in facet]
            hs4 = [hom[mulperm(x[0],x[2]),x[1]] for x in ee]
            for b in product(*hs4):
                a123,a023,a013,a012 = b
                lhs = T[a023][a012]
                rhs = T[a013][f[0][a123]]  #! native | T[a013][a123]
                if lhs != rhs:
                    continue
                ns += 1
                facets = [x+(v,) for x,v in zip(ee,b)]
                for p,q in pairs:
                    outputs[p,q].add((facets[p],facets[q]))
        got = [len(outputs[p,q]) for p,q in pairs]
        ok(all(g <= need[s] for s,g in zip(pairs,got)), "direct restriction")
        if T == HT:
            ok(len(hs) == 6 and len(base) == 216 and ns == 46656, "S3 counts")
            ok(got == [need[s] for s in pairs], "S3 direct spans")
        ans.append((len(T),len(fs),len(base),ns,sum(need.values()),sum(got)))
    return ans


def finite_obstruction(T,e):
    # Natural transformations at identity for each visible triangle.
    a = {t:(0 if t in ((0,1,5),(0,2,4),(1,3,5),(2,3,4)) else e)
         for t in comb(range(6),3) if not (0 in t and 3 in t)}
    for i,j,k,l in comb(range(6),4):
        if not (i == 0 and 3 in (j,k,l)):
            ok(T[a[i,k,l]][a[i,j,k]] == T[a[i,j,l]][a[j,k,l]], "finite witness coherent")
    rhs = {(j,k):T[a[0,j,k]][a[j,3,k]] for j in (1,2) for k in (4,5)}
    ok(rhs == {(1,4):e,(1,5):0,(2,4):0,(2,5):e}, "finite mixed square")
    # Enlarged untyped search over M^4: if even this fails, no choice of edge/degree can help.
    sol = [(y,v) for y,v in product(range(len(T)),repeat=2)
           if all(any(T[z][y] == rhs[1,k] and T[z][v] == rhs[2,k] for z in range(len(T))) for k in (4,5))]
    ok(not sol, "untyped checkerboard has no lift")


def extras():
    # Free monoid: irreducibles are exactly the letters. Quantify over BOTH possible letter images.
    letters = 'ab'
    negative = 0
    for n in range(1,6):
        for w in product(letters,repeat=n):
            for h in permutations(letters):
                s = ''.join(w)
                ok(any(s+x != h[i]+s for i,x in enumerate(letters)), "free word first letter")
                negative += 1
    # S3 x N: candidate target h(x) tested in the monoid, not assuming an arbitrary extension.
    tested = 0
    for b,j,x,u in product(H,range(3),H,range(4)):
        lhs = prod((b,j),(x,u))
        compatible = [(c,v) for c,v in product(H,range(5)) if prod((c,v),(b,j)) == lhs]
        ok(compatible == [act(b,(x,u))], "forced monoid action")
        tested += 1
    # Kan 3-outer-horn obstruction at identities: no P-inverse for positive central degree.
    ok(not any(prod((0,1),x) == I for x in product(H,range(5))), "no inverse for positive scalar")
    return negative,tested


def abstract_guard():
    # M = identity at height 0, ALL of S3 at positive heights. Compare M with N; both centers are N.
    lo = [I,(1,0)]
    hi = [(0,1),(1,1)]
    def pos(x):
        return x == I or x[1] > 0
    def above(x,y):
        return pos(divx(x,y))
    def divx(x,y):
        return prod(x,inv(y))
    ok(all(above(u,l) for u in hi for l in lo), "complete adjacent comparisons")
    cand = list(product(H,range(2)))
    ok(not any(all(above(t,l) for l in lo) and all(above(u,t) for u in hi) for t in cand),
       "no intermediate fiber element")
    layer = [(h,1) for h in H]
    ok([x for x in layer if all(prod(x,y) == prod(y,x) for y in layer)] == [(0,1)], "layer center")
    # Aut permutes six atoms, preserving length and the equalities of all atom pairs.
    ats = [s for s in permutations(H)
           if all(s[HT[a][b]] == HT[HI[s[0]]][HT[s[a]][s[b]]] for a,b in product(H,repeat=2))]
    # Additionally (1,1) is central, so its image has first coordinate 0.
    ats = [s for s in ats if s[0] == 0]
    ok(len(ats) == 6, "finite automorphism group")
    return len(ats),len(cand)


# Semantic replacements for actual implementation lines; independent gates reject a wrong result.
# Explicit match of the mathematical line (not self-hash), so mutants really execute in a fresh child.
def pull(f,a,seq):
    e = {(i,j):(0 if seq[i] == seq[j] else f[seq[i],seq[j]]) for i,j in comb(range(len(seq)),2)}
    labl = {}
    for i,j,k in comb(range(len(seq)),3):
        t = seq[i],seq[j],seq[k]
        labl[i,j,k] = I if len(set(t)) < 3 else a[t]
    return e,labl


def simplicial():
    count = 0
    for n in range(2,8):
        vs = list(range(n+1))
        g = {(i,j):((2*i+3*j+i*j) % 6,(j-i)**2) for i,j in comb(vs,2)}
        f = {e:x[0] for e,x in g.items()}
        a = labels(g,vs)
        changes = [vs[:i]+vs[i+1:] for i in vs] + [vs[:i]+[i]+vs[i:] for i in vs]
        for u in changes:
            e,t = pull(f,a,u)
            ok(all(z == I for a0,z in t.items() if len({u[i] for i in a0}) < 3), "degenerate triangles")
            ok(all(z == 0 for (i,j),z in e.items() if u[i] == u[j]), "degenerate edges")
            ok(typ(e,t) and tet(e,t,range(len(u))), "simplicial pullback")
            w = list(range(len(u)))
            for v in [w[:i]+w[i+1:] for i in w]+[w[:i]+[i]+w[i:] for i in w]:
                ok(pull(e,t,v) == pull(f,a,[u[i] for i in v]), "two elementary simplicial maps")
                count += 1
    # Free monoid on two letters: P=1, H=S2, the nerve is ordinary with all arrow strings.
    bad = 0
    for n in range(2,7):
        def ner(seq):
            return tuple(sum(seq[i:j]) % 2 for i,j in comb(range(len(seq)+1),2))
        sims = [ner(x) for x in product(range(2),repeat=n)]
        facets = [ner(x) for x in product(range(2),repeat=n-1)]
        def d(x,n,i):
            return tuple(v for e,v in zip(comb(range(n+1),2),x) if i not in e)
        for p,q in comb(range(n+1),2):
            give = {(d(z,n,p),d(z,n,q)) for z in sims}
            need = {(u,v) for u,v in product(facets,repeat=2) if d(v,n-1,p) == d(u,n-1,q-1)}
            ok(give == need, "free automorphism groupoid square")
            bad += len(need-give)
    return count,bad


# A nonabelian bi-ordered Heisenberg group. Full lex cone distinguishes central commutators:
# unlike S3 x Z the test can see xy vs yx in a comparison. Coordinate c is upper right.
E = (0,0,0)


def hm(x,y):
    a,b,c = x
    d,e,f = y
    return a+d,b+e,c+f+a*e


def hn(x):
    a,b,c = x
    return -a,-b,a*b-c


def divr(x,y):
    return hm(x,hn(y))


def fracpair(xy,zw,slack):
    a,b = xy
    c,d = zw
    k = hm(max(b,c),slack)
    x,y = hm(hn(b),k),hm(hn(c),k)
    ok(min(x,y) >= E and hm(b,x) == hm(c,y), "common Ore multiple")
    return hm(a,x),hm(d,y)


def ore():
    K = [((i*i+3*i)%5-2,(2*i)%7-3,4-i) for i in range(11)]
    P = sorted({max(x,hn(x)) for x in [E]+K})
    data = []
    for g in K:
        b = max(E,hn(g))
        a = hm(g,b)
        c = max(E,hn(g))
        d = hm(c,g)
        ok(min(a,b,c,d) >= E and divr(a,b) == hm(hn(c),d) == g, "both fractions")
        data.append((a,b))
    changed = checked = 0
    for a,b in product(K,repeat=2):
        ok((a <= b) == (divr(b,a) >= E), "lex preorder")
        changed += int(hm(a,b) > hm(b,a))
        for x in K:
            ok((a <= b) == (hm(a,x) <= hm(b,x)) == (hm(x,a) <= hm(x,b)), "bi-invariance")
    ok(changed > 0, "not abelian")
    for i,j,k in product(range(len(K)),repeat=3):
        r,s,t = data[i],data[j],data[k]
        slack = P[(i+j+k) % len(P)]
        left = fracpair(fracpair(r,s,E),t,slack)
        right = fracpair(r,fracpair(s,t,E),slack)
        u,v = fracpair(r,s,slack)
        ok(divr(u,v) == hm(K[i],K[j]), "fraction multiplication")
        e = (hm(r[0],slack), hm(r[1],slack))
        ex = fracpair(e,s,P[1])
        ok(divr(*ex) == divr(u,v), "representative independence")
        ok(divr(*left) == divr(*right) == hm(hm(K[i],K[j]),K[k]), "associative fractions")
        # Exact three possible relative positions for one new triangle; compare cone membership.
        a,b,c = K[i],K[j],K[k]
        ok((hm(a,b) <= c) == (divr(c,hm(a,b)) >= E), "lower bound")
        ok((b <= hm(hn(a),c)) == (divr(c,hm(a,b)) >= E), "before upper bound")
        ok((a <= divr(c,b)) == (divr(c,hm(a,b)) >= E), "after upper bound")
        checked += 1
    return len(P),changed,checked



MUT = [
    ("abstract_guard","return x == I or x[1] > 0","return x[1] >= 0"),
    ("ore","c+f+a*e","c+f+a*e+a*d"),
    ("ore","return -a,-b,a*b-c","return -a,-b,-c"),
    ("ore","return hm(a,x),hm(d,y)","return hm(x,a),hm(d,y)"),
    ("simplicial","I if len(set(t)) < 3 else a[t]","(0,1) if len(set(t)) < 3 else a[t]"),
    ("symbolic","a[0, 1, 2] = w","a[0, 1, 2] = ()"),
    ("symbolic","a[0, 2, 4] = c","a[0, 2, 4] = d"),
    ("symbolic","a[0, 2, 5] = d","a[0, 2, 5] = c"),
    ("symbolic","a[2, 4, 5] = w","a[2, 4, 5] = ()"),
    ("symbolic","return s[::-1].swapcase()","return s[::-1]"),
    ("symbolic","a.pop()","a.append(c)"),
    ("symbolic","yield start + ((x[0], z), y) + end","yield w"),
    ("chart","act(HI[s[idx[0]]], x)","act(s[idx[0]], x)"),
    ("chart","HT[HT[HI[s[i]]][h]][s[j]]","HT[HT[s[i]][h]][s[j]]"),
    ("chart","HI[ef[r, i]] if r < i","ef[r, i] if r < i"),
    ("chart","prod(g[p, j], g[j, q])","prod(inv(g[p, j]), g[j, q])"),
    ("chart","prod(inv(g[i, p]), g[i, q])","prod(g[i, p], g[i, q])"),
    ("chart","prod(g[p, k], inv(g[q, k]))","prod(g[p, k], g[q, k])"),
    ("section_four","min(0, kk[0]-kk[1])-2","max(0, kk[0]-kk[1])+1"),
    ("section_four","min(0, kk[3]-kk[2])-2","max(0, kk[3]-kk[2])+1"),
    ("section_four","g[j, 3] = L[j]","g[j, 3] = inv(L[j])"),
    ("section_four","g[0, k] = g[1, k] = g[2, k] = U[k]","g[0, k] = g[1, k] = g[2, k] = inv(U[k])"),
    ("section_four","prod(m[1,k], inv(u))","prod(inv(u), m[1,k])"),
    ("section_four","not hole or x[1] != 1","not hole or x[1] != 2"),
    ("refine","range(max(0, c-b), min(a,c)+1)","range(max(0, c-b)+1, min(a,c)+1)"),
    ("comm_span","tab[x[i]][x[j]] == tab[x[k]][x[l]]","tab[x[i]][x[k]] == tab[x[j]][x[l]]"),
]


def suites():
    funs = (symbolic,chart,section_four,refine,comm_span,native,extras,finite,simplicial,ore,abstract_guard)
    return {f.__name__:f for f in funs}


def mutations():
    with open(__file__,"rb") as fp:
        src = fp.read().decode("ascii")
    rows = src.splitlines()
    jobs = []
    for i,s in enumerate(rows[:rows.index("MUT = [")]):
        if "  #! " not in s:
            continue
        old, note = s.split("  #! ",1)
        suite, new = note.split(" | ",1)
        if "return " in old:
            prefix = old.split("return ",1)[0]+"return "
        else:
            prefix = old.rsplit(" = ",1)[0]+" = "
        jobs.append((suite,i,prefix+new))
    for suite,old,new in MUT:
        ids = [i for i,s in enumerate(rows[:rows.index("MUT = [")]) if old in s]
        ok(len(ids) == 1,"unique mutation site: "+old)
        i = ids[0]
        jobs.append((suite,i,rows[i].replace(old,new)))
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        f = os.path.join(tmp,"mutant.py")
        for suite,i,new in jobs:
            lines = rows[:]
            lines[i] = new
            code = "\n".join(lines)+"\n"
            compile(code,f,"exec")
            with open(f,"wb") as fp:
                fp.write(code.encode("ascii"))
            args = [sys.executable,"-B","-S"]
            if sys.flags.optimize:
                args.append("-O")
            run = subprocess.run(args+[f,"--only",suite],capture_output=True,timeout=120)
            ok(run.returncode == 3 and run.stderr.startswith(b"MATHEMATICAL CHECK FAILED:"),
               "survived or invalid failure at "+str(i+1)+": "+new+" / "+str(run.stderr[:200]))
            killed += 1
    return killed


def main():
    if sys.argv[1:2] == ["--only"] and sys.argv[2:] in ([k] for k in suites()):
        suites()[sys.argv[2]]()
        return
    if sys.argv[1:] == ["--mutate"]:
        print("semantic mutations killed:",mutations())
        return
    if sys.argv[1:]:
        raise SystemExit("usage: python audit_verify_chakhvashvili_ss_complex.py [--mutate]")
    for k,fn in suites().items():
        print(k,fn())


if __name__ == "__main__":
    try:
        main()
    except Failure as problem:
        print("MATHEMATICAL CHECK FAILED:",problem,file=sys.stderr)
        sys.exit(3)

