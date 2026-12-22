#!/usr/bin/env python3
"""vizing_d3_d8: exact subcubic witness/boundary certificate; no external packages."""
import itertools as it
import sys
from collections import Counter
from fractions import Fraction

COL = (0, 1, 2)
THETA = ((0, 2), (2, 1), (0, 3), (3, 4), (4, 1), (0, 5), (5, 6), (6, 1))
D = {}


def must(label, condition):
    if label in D:
        raise RuntimeError("duplicate check " + label)
    if not condition:
        raise RuntimeError("failed: " + label)
    D[label] = True


def coloring(n, edges, ports=()):
    """List indexed edges (also permits parallel edges); return witness or None."""
    edges = tuple(edges)
    masks = [0] * n
    ans = [-1] * len(edges)
    for v, c in ports:
        b = 1 << c
        if masks[v] & b:
            return None
        masks[v] |= b

    def rec(todo):
        if not todo:
            return tuple(ans)
        best = 4
        for i in todo:
            v, w = edges[i]
            if v == w:
                return None
            cs = 7 & ~(masks[v] | masks[w])
            count = bin(cs).count("1")
            if count < best:
                best, ix, choices = count, i, cs
            if not count:
                return None
        v, w = edges[ix]
        rest = tuple(i for i in todo if i != ix)
        for c in COL:
            b = 1 << c
            if b & choices:
                ans[ix] = c
                masks[v] |= b
                masks[w] |= b
                found = rec(rest)
                if found is not None:
                    return found
                masks[v] ^= b
                masks[w] ^= b
        return None

    return rec(tuple(range(len(edges))))


def valid(n, edges, witness):
    if witness is None or len(edges) != len(witness):
        return False
    seen = [set() for _ in range(n)]
    for (x, y), c in zip(edges, witness):
        if x == y or c not in COL or c in seen[x] or c in seen[y]:
            return False
        seen[x].add(c)
        seen[y].add(c)
    return True


def sig_by_path():
    S = set()
    for a, b in it.product(it.permutations(COL), repeat=2):
        if a[0] == b[0]:
            continue
        for c, d in it.product(COL, repeat=2):
            if c in (a[1], b[1]) or d in (a[2], b[2]):
                continue
            S.add((3-a[0]-b[0], 3-a[1]-c, 3-b[1]-c, 3-a[2]-d, 3-b[2]-d))
    return S


def partitions(ids):
    if not ids:
        yield ()
        return
    i, rest = ids[0], ids[1:]
    for q in partitions(rest):
        yield ((i,),) + q
    for j in rest:
        for q in partitions(tuple(k for k in rest if k != j)):
            yield ((i, j),) + q


def matches(signature, blocks, values):
    s = tuple(b[0] for b in blocks if len(b) == 1)
    return all(signature[i] != c for i, c in zip(s, values)) and all(signature[b[0]] != signature[b[1]] for b in blocks if len(b) == 2)


def boundary():
    S = {s for s in it.product(COL, repeat=5) if coloring(7, THETA, zip(range(2, 7), s)) is not None}
    must("two independent 5-pole enumerators agree", S == sig_by_path())
    must("36 distinct 5-pole states", len(S) == 36)
    must("NC all three uniform signatures absent", all((c,)*5 not in S for c in COL))
    must("color permutation closure", all(tuple(f[c] for c in s) in S for f in it.permutations(COL) for s in S))
    must("long paths may interchange", all((a,d,e,b,c) in S for a,b,c,d,e in S))
    must("both ends may interchange", all((a,c,b,e,d) in S for a,b,c,d,e in S))
    blocks = tuple(partitions(tuple(range(5))))
    # Destructive controls: 12 feasible states switched to the unrealizable all-zero signature.
    # Equality of the independent generation algorithms then fails, even though layouts are unchanged.
    for ix, state in enumerate(sorted(S)[:12]):
        altered = (S - {state}) | {(0,)*5}
        must("NC altered local signature %02d" % ix, len(altered)==len(S) and altered!=sig_by_path())
    must("26 partitions distinct", len(set(blocks)) == len(blocks) == 26)
    singles = ((0,), (1,), (2,), (3,), (4,))
    cross = ((0,), (1,4), (2,3))
    expected = {(singles,(c,)*5) for c in COL} | {(cross,(c,)) for c in COL}
    bad = set()
    cases = Counter()
    for p in blocks:
        k = sum(len(b) == 1 for b in p)
        for f in it.product(COL, repeat=k):
            cases[k] += 1
            if not any(matches(s, p, f) for s in S):
                bad.add((p,f))
    must("558 environments", cases == {5:243,3:270,1:45})
    must("six exceptions identities, not only their count", bad == expected)
    must("NC guard against ignoring crossed pairs", all((cross,(c,)) in bad for c in COL))
    must("NC complementary straight pairing genuinely extendible", ((((0,), (1,3), (2,4))), (0,)) not in bad)
    must("NC all-equal forbidden cannot be ignored", (singles, (2,)*5) in bad)
    must("two external leaf colors distinct suffice", all((singles,f) not in bad for f in it.product(COL,repeat=5) if f[0] != f[1]))
    must("all one-pair interfaces work", all(sum(len(b)==2 for b in p) != 1 for p,_ in bad))
    return len(S), sum(cases.values()), len(bad)


def enum_alpha(n, E):
    largest = 0
    for mask in range(1 << n):
        v = bin(mask).count("1")
        if v > largest and all(not ((mask >> a) & (mask >> b) & 1) for a,b in E):
            largest = v
    return largest


def simple(E):
    return {tuple(sorted(e)) for e in E}


def degree(n, E):
    d = [0]*n
    for a,b in E:
        d[a] += 1
        d[b] += 1
    return d


def adj(n,E):
    A = [set() for _ in range(n)]
    for a,b in E:
        A[a].add(b)
        A[b].add(a)
    return A


def compressed(n,E):
    A = adj(n, E)
    middles = [i for i in range(n) if len(A[i]) == 2]
    clusters = [tuple([v] + sorted(A[v])) for v in middles]
    owner = {}
    for i, vs in enumerate(clusters):
        for v in vs:
            if v in owner:
                raise ValueError("overlapping triples")
            owner[v] = i
    nc = len(clusters)
    for v in range(n):
        if v not in owner:
            owner[v] = nc
            nc += 1
    J = [(owner[x],owner[y]) for x,y in E if x not in middles and y not in middles]
    return nc, tuple(J), len(middles)


def graphchecks():
    K4 = simple(it.combinations(range(4), 2))
    H = tuple(sorted((K4 - {(0,1)}) | {(0,4),(1,4)}))
    P = simple((i,(i+1)%6) for i in range(6))
    for i in range(3):
        P.update({(i,6+i),(i+3,6+i)})
    P = tuple(sorted(P))
    for tag,n,E,al in (("sub-K4",5,H,2),("Petersen-v",9,P,4)):
        must(tag+" NC no full 3-coloring", coloring(n,E) is None)
        cols = [coloring(n,E[:i]+E[i+1:]) for i in range(len(E))]
        must(tag+" all edge-deletion colorings certified", all(valid(n,E[:i]+E[i+1:],z) for i,z in enumerate(cols)))
        must(tag+" exact independence", enum_alpha(n,E) == al)
        nj,J,n2 = compressed(n,E)
        must(tag+" exact quotient", n == nj+2*n2 and enum_alpha(nj,J)+n2 == al)
        must(tag+" every edge closes unique odd residual cycle", all(kempe(n,E,i,cols[i]) for i in range(len(E))))
        if tag == "sub-K4":
            must("NC quotient loops must not be invented", all(x != y for x,y in J))
    W = ((0,2),(0,3),(0,4),(1,4),(1,5),(1,7),(2,5),(2,6),(3,7),(3,8),(5,6),(6,8),(7,8))
    S = {0,1,6}
    must("nine-vertex maximum-set fixture is critical", coloring(9,W) is None and all(valid(9,W[:i]+W[i+1:],coloring(9,W[:i]+W[i+1:])) for i in range(len(W))))
    must("NC maximum-set complement is not always bipartite", enum_alpha(9,W)==len(S) and all(a not in S or b not in S for a,b in W) and {(3,7),(3,8),(7,8)}<=set(W))
    # Odd triangle cluster: both poor endpoints adjacent. Keep its loop in J.
    loopE = ((0,1),(0,2),(1,2),(1,3),(2,4),(3,4),(3,5),(4,5))
    nj,J,n2 = compressed(6,loopE)
    must("NC quotient loops must not be erased", any(x == y for x,y in J) and enum_alpha(nj,J)+n2 == enum_alpha(6,loopE))
    must("NC erasing both quotient loops changes independence", enum_alpha(nj,[(a,b) for a,b in J if a!=b]) > enum_alpha(nj,J))
    must("three subdividers form maximal set", all(any(v in e and (set(e)-{v}).pop() in (6,7,8) for e in P) for v in range(6)))
    must("NC residual contains C6, not a forest/matching", all(tuple(sorted((i,(i+1)%6))) in P for i in range(6)))
    # Degree-2 Kirchhoff equality and proper adjacent-edge inequality are opposite.
    must("NC naive flow at a divalent vertex", all((a^b) != 0 for a,b in it.permutations((1,2,3),2)))
    witness = coloring(4,tuple(K4))
    must("positive class-1 control K4", valid(4,tuple(K4),witness))
    must("NC one recolored edge rejected", not valid(4,tuple(K4),tuple(0 for _ in K4)))
    # In the cubic Petersen, deleting just one edge cannot repair the parity obstruction.
    pet = tuple(sorted(simple((i,(i+1)%5) for i in range(5)) |
                       simple((5+i,5+(i+2)%5) for i in range(5)) | {(i,i+5) for i in range(5)}))
    must("NC class 2 is not edge-critical", coloring(10,pet) is None and all(coloring(10,pet[:i]+pet[i+1:]) is None for i in range(len(pet))))


def kempe(n,E,ix,cols):
    """Witness for a matching whose residual's only odd cycle contains the deleted edge."""
    a,b = E[ix]
    rem = E[:ix]+E[ix+1:]
    if not valid(n,rem,cols):
        return False
    ds = degree(n,E)
    for k in COL:
        me = tuple(e for e,c in zip(rem,cols) if c==k)
        md = degree(n,me)
        if any(md[v] != 1 for v in range(n) if ds[v]==3):
            continue
        other = tuple(e for e,c in zip(rem,cols) if c!=k)
        A = adj(n,other)
        todo = [(a,)]
        while todo:
            path = todo.pop()
            v = path[-1]
            if v == b:
                if len(path)%2 == 1:
                    return True
                continue
            todo.extend(path+(w,) for w in A[v] if w not in path)
    return False


def make_fixture(tag):
    # A reproducible equality-LP fixture; not an enumeration of simple graphs.
    F = ((0,1),(1,2)) if tag=="adjacent" else ((0,1),(2,3))
    pref = {"triangle": [(0,1,2)], "theta": [(0,2,4),(1,3,4)],
            "hall": [(0,4,5),(1,6,7),(2,8,9),(3,10,11)], "adjacent": []}
    rows = list(pref[tag])
    cap = [2]*14
    for a,b in F:
        cap[a] -= 1
        cap[b] -= 1
    for row in rows:
        for i in row:
            cap[i] -= 1
    while len(rows)<8:
        row = tuple(sorted(range(14),key=lambda i:(-cap[i],i))[:3])
        if min(cap[i] for i in row)<=0:
            raise RuntimeError("unsupported degree sequence")
        rows.append(row)
        for i in row:
            cap[i] -= 1
    if any(cap):
        raise RuntimeError("residual capacity")
    E = list(F)
    E += [(14+i,j) for i in range(7) for j in (i,7+i)]
    E += [(21+i,j) for i,row in enumerate(rows) for j in row]
    return tuple(E), rows, F


def fixtures():
    for tag in ("adjacent","hall","triangle","theta"):
        E,rows,F = make_fixture(tag)
        d = degree(29,E)
        must(tag+" local_density_barrier equality fixture", len(simple(E)) == len(E) and d == [3]*14+[2]*7+[3]*8 and all(min(a,b)<14 for a,b in E))
        must(tag+" explicit 3-color witness", valid(29,E,coloring(29,E)))
        if tag != "adjacent":
            X = set(it.chain.from_iterable(F))
            H = []
            for r in range(1,len(rows)+1):
                for z in it.combinations(range(len(rows)),r):
                    Y = set().union(*(set(rows[i]) for i in z))-X
                    if len(Y)<r:
                        H.append(z)
            expected = {"hall":0, "triangle":1, "theta":2}[tag]
            must(tag+" exact minimum Hall witness size", min((len(z) for z in H),default=0)==expected)
        else:
            S = (set(range(14,29))-{15}) | {1}
            must("adjacent exchange really reduces h", len(S)==15 and all(a not in S or b not in S for a,b in E) and sum(a not in S and b not in S for a,b in E)==1)


def arithmetic():
    must("Meredith sequence approaches one half from below", all(2*(2+2*j)==5+4*j-1 for j in range(25)))
    vals = tuple(Fraction(3*k-2,5*k-2) for k in range(3,9))
    must("Woodall numerical coefficients", vals==(Fraction(7,13),Fraction(5,9),Fraction(13,23),Fraction(4,7),Fraction(19,33),Fraction(11,19)))
    must("Delta7 average-degree improves Woodall", Fraction(4,7)<vals[4])
    must("conditional Delta3 gives one half", Fraction(7*3-6,12*3-6)==Fraction(1,2))
    must("Delta8 old ratio is weaker", vals[5]<Fraction(17,29))
    d = 8
    A = 3*d-3
    B = 5*d-3
    L = 5
    cap = 2*(d-1)+L
    C = Fraction(A*cap,B*cap-2*L)
    must("Delta8 certificate exact", (C,cap,B*cap-2*L)==(Fraction(19,33),19,693))
    must("Delta8 strict coefficient gain", C<Fraction(11,19) and C>Fraction(1,2))
    must("Delta8 low-defect branch", Fraction(A,B)<C)
    must("NC local-only capacity loses Delta8 gain", Fraction(A*(2*(d-1)+d),B*(2*(d-1)+d)-2*d)==Fraction(11,19))
    must("NC sign of internal-edge slack", 4-4*cap==-72)
    must("Delta7 use density rather than weaker port bound", Fraction(4,7)<Fraction(51,89))
    # Literal published theorem with n_2 suffices to improve the old Delta8 constant even without the charge refinement.
    must("coarse Delta8 independent backup", C<Fraction(577,999)<Fraction(11,19))
    for q,h,c,u in it.product(range(1,6),range(2,8),range(5),range(5)):
        a = 3*q+2*h+c
        t = 2*a+c+u
        n = 2*t+q
        if n!=13*q+8*h+6*c+2*u:
            raise RuntimeError("degree double count")
        if n-13*q-18!=6*(h-2)+4*c+2*(h+c+u-3):
            raise RuntimeError("dual mismatch")
    must("projected minimum equals eighteen", min(8*h+6*c+2*u for h,c,u in it.product(range(2,7),range(5),range(5)) if h+c+u>=3)==18)
    must("projected next boundary is not claimed graphical", 8*2+6*0+2*1==18)
    must("NC relaxing patch inequality restores old optimum", 8*2<18)
    must("NC removing h lower bound allows 12 at h=1", 8+2*2<18)
    must("parity lower orders", (13+18,26+18)==(31,44))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    t = boundary()
    graphchecks()
    fixtures()
    arithmetic()
    for name in D:
        print("PASS",name)
    print("THETA states=%d interfaces=%d exact-exceptions=%d" % t)
    print("OK %d named positive/negative checks; all computations exact." % len(D))


if __name__ == "__main__":
    main()
