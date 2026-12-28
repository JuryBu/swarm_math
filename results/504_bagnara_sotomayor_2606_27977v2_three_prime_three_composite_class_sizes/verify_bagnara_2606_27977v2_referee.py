import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

F = frozenset


def chk(b, msg):
    if not b:
        raise ValueError(msg)


def prime(x):
    return x > 1 and all(x % i for i in range(2, math.isqrt(x) + 1))


class Table:
    def __init__(self, elems, product):
        self.e = tuple(elems)
        self.id = {v: i for i, v in enumerate(self.e)}
        self.g = F(range(len(self.e)))
        self.m = [[self.id[product(a, b)] for b in self.e] for a in self.e]
        self.i = [row.index(0) for row in self.m]
        chk(all(self.m[0][a] == self.m[a][0] == a for a in self.g), "unit")
        chk(all(self.m[self.i[a]][a] == 0 for a in self.g), "inverses")
        self.j = [[self.m[self.m[self.i[h]][a]][h] for a in self.g] for h in self.g]

    def sub(self, gs):
        s, todo = {0}, [0]
        while todo:
            row = self.m[todo.pop()]
            for g in gs:
                t = row[g]
                if t not in s:
                    s.add(t)
                    todo.append(t)
        return F(s)

    def prod(self, a, b):
        return F(self.m[x][y] for x in a for y in b)

    def orbit(self, x, h):
        return F(self.j[a][x] for a in h)

    def cls(self, h):
        todo, out = set(h), []
        while todo:
            c = self.orbit(min(todo), h)
            out.append(c)
            todo -= c
        return out

    def central(self, a, h):
        return F(x for x in h if all(self.j[x][v] == v for v in a))

    def acts(self, h, a):
        return F(tuple(self.j[g][x] for x in sorted(a)) for g in h)

    def diff(self, a):
        return self.prod(F(self.i[i] for i in a), a)


def absorb(g, S, A, B):
    p, q = len(A), len(B)
    a, b = min(A), min(B)
    pairs = {(g.j[h][a], g.j[h][b]) for h in S}
    chk(len(pairs) == p*q, "pair orbit")
    ab = g.prod(A, B)
    chk(ab == g.orbit(g.m[a][b], S) and len(ab) in (q, p*q), "product orbit")
    if len(ab) != q:
        return None
    N = g.sub(g.diff(A))
    H, K = g.central(N, S), g.central(B, S)
    chk(len(N) == q and g.diff(B) == N and B == g.prod({b}, N), "absorber")
    chk(all(g.orbit(n, S) <= N for n in N), "normality")
    chk(A <= g.prod({a}, N) and g.central(A, S) == H, "kernel on A")
    chk(len(S) == p*len(H) and K <= H, "multiplier index")
    chk(len(g.acts(H, B)) == q and len(g.acts(S, B)) == p*q, "affine image")
    chk(all(len(g.orbit(x, H)) == q for x in B), "translations transitive")
    return b, N, H, K


def branches(g, S, A, B):
    ret = absorb(g, S, A, B)
    if not ret:
        return 0
    b, N, H, K = ret
    p, q = len(A), len(B)
    L = g.sub(N | {b})
    if b not in H:
        chk(g.orbit(b, N) == B and N & K == {0}, "translations from N")
        chk(g.prod(K, L) == S and K <= g.central(L, S), "central product")
        der = g.sub({g.m[g.i[x]][g.j[y][x]] for x in L for y in L})
        chk(der == N and (K & L) <= g.central(L, L), "derived intersection")
        csL = {len(C) for C in g.cls(L)}
        chk(csL == {1, p, q}, "quotient class sizes")
        for x in L:
            pre = F(y for y in L if g.m[g.i[x]][g.j[y][x]] in K)
            chk(pre == g.central({x}, L), "no cancellation mod K")
        csK = {len(C) for C in g.cls(K)}
        chk({u*v for u in csK for v in csL} == {len(C) for C in g.cls(S)}, "product formula")
        for k in K:
            for ell in L:
                c = g.central({g.m[k][ell]}, S)
                chk(c == g.prod(g.central({k}, K), g.central({ell}, L)), "centralizer pullback")
        return 1
    chk(L == g.sub(B) and L <= K and L <= g.central(L, L), "abelian V")
    chk(all(g.orbit(v, S) <= L for v in L), "normal V")
    for x in S-K:
        cx = g.central({x}, S)
        u = len(S) // len(g.prod(K, cx))
        v = len(K) // len(K & cx)
        y = len(S) // len(cx)
        chk(y == u*v, "index factors")
        if x not in H:
            chk(u % q == 0 and v % q == 0 and y % (q*q) == 0, "multiplier divisibility")
        else:
            mp = {l: g.m[g.i[l]][g.j[x][l]] for l in L}
            chk(F(mp.values()) == N and F(l for l in L if mp[l] == 0) == L & cx, "commutator onto")
            chk(all(mp[g.m[i][j]] == g.m[mp[i]][mp[j]] for i in L for j in L), "homomorphism")
            chk(u % p == 0 and v % q == 0 and y % (p*q) == 0, "translation divisibility")
    return 2


def class2model():
    # Upper unitriangular 3 by 3 matrices over F3, followed by an involution.
    def mul(a, b):
        x, y, z, i = a
        h, k, l, j = b
        s = (-1)**i
        return ((x + s*h) % 3, (y + k) % 3, (z + s*l + x*k) % 3, (i+j) % 2)

    g = Table(itertools.product(range(3), range(3), range(3), range(2)), mul)
    z = g.id[0, 0, 1, 0]
    y = g.id[0, 1, 0, 0]
    A, B = g.orbit(z, g.g), g.orbit(y, g.g)
    chk((len(A), len(B)) == (2, 3) and branches(g, g.g, A, B) == 2, "Heisenberg case")
    b, N, H, K = absorb(g, g.g, A, B)
    chk((len(N), len(K), len(H)) == (3, 9, 27), "Heisenberg layers")
    outside = [Counter(len(g.orbit(x, g.g)) for x in s) for s in (H-K, g.g-H)]
    chk(outside == [{6: 18}, {9: 27}], "nonuniform exterior")
    return outside


def centralprod():
    # Q8 is represented by i^a j^b, j^2=i^2.  The other factor is C3:C4.
    # Identify i^2 in Q8 with the square of the order-four complement.
    def normalize(a, b, c, d):
        return ((a + 2*(d//2)) % 4, b % 2, c % 3, d % 2)

    def mul(x, y):
        a, b, c, d = x
        A, B, C, D = y
        return normalize(a + (-1)**b*A + 2*b*B, b+B, c + (-1)**d*C, d+D)

    g = Table(itertools.product(range(4), range(2), range(3), range(2)), mul)
    n, b = g.id[(0, 0, 1, 0)], g.id[(0, 0, 0, 1)]
    A, B = g.orbit(n, g.g), g.orbit(b, g.g)
    chk(branches(g, g.g, A, B) == 1, "genuine central product")
    _, N, H, K = absorb(g, g.g, A, B)
    L = g.sub(N | {b})
    chk(len(K & L) == 2 and len(K) == 8 and len(L) == 12, "nondirect")
    return sorted({len(c) for c in g.cls(g.g)})


def sylow_control():
    # S3 times D10 times a central C5; r=5, nonabelian quotient S3.
    def mul(x, y):
        a,b,c,d,e = x
        u,v,w,s,t = y
        return ((a+(-1)**b*u)%3, (b+v)%2, (c+(-1)**d*w)%5, (d+s)%2, (e+t)%5)

    g = Table(itertools.product(range(3), range(2), range(5), range(2), range(5)), mul)
    z, h, u = [g.id[a] for a in [(0,0,0,1,0), (1,0,0,0,0), (0,0,1,0,0)]]
    X = g.orbit(z, g.g)
    w = g.id[(0,1,0,0,0)]
    chk(branches(g, g.g, g.orbit(w, g.g), X) == 0, "unabsorbed coprime classes")
    K = F(i for i, (a,b,c,d,e) in enumerate(g.e) if not a and not b)
    R = F(i for i, (a,b,c,d,e) in enumerate(g.e) if not a and not b and not d)
    normal = F(x for x in g.g if all(g.j[x][v] in R for v in R))
    ker = g.central(X, g.g)
    U = F(x for x in normal if all(g.m[g.i[v]][g.j[x][v]] in ker for v in R))
    fiber = F(v for v in R if g.m[g.i[u]][v] in ker)
    chk(len(X) == 5 and R <= K and len(R) == 25 and len(g.acts(R,X)) == 5, "Sylow image")
    chk(h in U-K and h in ker and g.prod(normal,K) == g.g, "normalizer lift")
    chk(len(fiber) == 5 and F(g.j[h][v] for v in fiber) == fiber, "stable nontrivial fiber")
    chk(u in fiber and u not in ker and g.j[h][u] == u, "coprime fixed point")
    hu = g.m[h][u]
    chk(hu not in K and g.central({hu},g.g) == g.central({h,u},g.g), "intersection")
    chk((len(g.orbit(h,g.g)),len(g.orbit(hu,g.g))) == (2,4), "failed uniformity")


def uniform_example():
    # Free class-three two-generator Lie algebra over F5, with BCH group law.
    # [a,b]=c,[a,c]=d,[b,c]=e. In class <5, commutation iff bracket is zero.
    # exp/ad: for each X, ker(exp(ad X)-I)=ker(ad X), since 1+ad X/2!+... is a unit.
    # Enumerate every (a,b,c) and every candidate (u,v,w); last two coordinates are central.
    shapes = list(itertools.product(range(5), repeat=3))
    hist = Counter()
    for a,b,c in shapes:
        cent = sum(all(t % 5 == 0 for t in (a*v-b*u,a*w-c*u,b*w-c*v)) for u,v,w in shapes)
        hist[125//cent] += 25
    chk(hist == {1:25, 25:3100}, "uniform nonabelian quotient")
    # Modulo center the bracket of first two basis vectors is c, not central kernel d,e.
    chk((1*1-0*0)%5 != 0, "quotient nonabelian")
    return hist


def catalog():
    elems = tuple(itertools.permutations(range(5)))
    g = Table(elems, lambda x, y: tuple(x[k] for k in y))
    one = F({0})
    reps, allsubs = {one: ()}, [one]
    for H in allsubs:
        gs = reps[H]
        unseen = set(g.g - H)
        while unseen:
            x = min(unseen)
            unseen -= g.prod(H, {x})
            new = g.sub(gs + (x,))
            if new not in reps:
                reps[new] = gs + (x,)
                allsubs.append(new)
    chk(len(allsubs) == 156, "subgroup catalogue")
    stats = Counter()
    for S in allsubs:
        cs = g.cls(S)
        sizes = {len(c) for c in cs}
        chk(not (sum(map(prime,sizes)) == 3 and sum(n>1 and not prime(n) for n in sizes) == 3), "target")
        for A in cs:
            for B in cs:
                if prime(len(A)) and prime(len(B)) and len(A) < len(B):
                    stats[branches(g,S,A,B)] += 1
        for K in allsubs:
            if not K < S or any(not (c <= K or c.isdisjoint(K)) for c in cs):
                continue
            if all(g.m[g.i[x]][g.j[y][x]] in K for x in S for y in S):
                continue
            stats["quot"] += 1
            if len({len(c) for c in cs if c.isdisjoint(K)}) == 1:
                stats["uniform"] += 1
                chk(all((len(S)//len(K)) % r == 0 for r in sizes if prime(r)), "Lemma 2")
    return tuple(stats[k] for k in (0,1,2,"quot","uniform"))


def split_controls():
    # D8 times C7:C3 gives precisely three primes, only TWO composites.
    def mul(a,b):
        u,v,x,i = a
        t,w,y,j = b
        return ((u+(-1)**v*t)%4, (v+w)%2, (x+pow(2,i,7)*y)%7, (i+j)%3)

    g = Table(itertools.product(range(4),range(2),range(7),range(3)),mul)
    A = g.orbit(g.id[0,0,1,0],g.g)
    B = g.orbit(g.id[0,0,0,1],g.g)
    chk((len(A),len(B)) == (3,7) and branches(g,g.g,A,B) == 1, "split multiplicative case")
    chk({len(c) for c in g.cls(g.g)} == {1,2,3,6,7,14}, "two composites positive")
    # A5 appears already in the complete S5 catalogue. Explicit independent target control.
    g = Table([a for a in itertools.permutations(range(5))
               if sum(a[i]>a[j] for i in range(5) for j in range(i+1,5))%2==0],
              lambda a,b: tuple(a[j] for j in b))
    chk(sorted(len(c) for c in g.cls(g.g)) == [1,12,12,15,20], "A5 multiplicity versus set")


def arithmetic():
    n = 0
    for p,q,r in itertools.permutations((2,3,5,7,11,13), 3):
        if q < p:
            continue
        for t in range(2,141):
            if t == r:
                continue
            chk(len({p*t,q*t,p*r,q*r}) == 4, "four composites")
            n += 1
    return n


def run():
    # Dropping nonabelian quotient from Lemma 2 fails: S3/A3, all exterior classes size 3.
    s = Table(itertools.permutations(range(3)), lambda a,b: tuple(a[j] for j in b))
    k = s.sub({s.id[(1,2,0)]})
    chk({len(s.orbit(y,s.g)) for y in s.g-k} == {3} and len(s.g)//len(k) == 2, "abelian control")
    c = centralprod()
    ext = class2model()
    sylow_control()
    u = uniform_example()
    split_controls()
    n = arithmetic()
    a = catalog()
    chk(a == (0,72,0,84,0), "S5 audit totals")
    print("D8 times C7:C3 sizes 1,2,3,6,7,14; A5 has 3 composite sizes but none prime")
    print("Q8 central product Dic3 sizes:", c)
    print("UT3(3):C2 exterior histograms:", [sorted(k.items()) for k in ext])
    print("Sylow fiber size 5, unequal outside sizes 2,4; BCH histogram:", sorted(u.items()))
    print("arithmetic cases:", n)
    print("S5 156 subgroups; [full product, Case I, Case II, nonabelian quotients, uniform]:", a)


MUT = (
    ("len(pairs) == p*q", "len(pairs) == p+q"),
    ("len(ab) in (q, p*q)", "len(ab) in (p, p*q)"),
    ("g.sub(g.diff(A))", "g.sub(B)"),
    ("g.central(N, S), g.central(B, S)", "g.central(B, S), g.central(N, S)"),
    ("K <= H", "H <= K"),
    ("len(g.acts(H, B)) == q", "len(g.acts(H, B)) == p"),
    ("if b not in H:", "if b in H:"),
    ("N & K == {0}", "N <= K"),
    ("der == N", "der == K"),
    ("pre == g.central({x}, L)", "pre == L"),
    ("g.prod(g.central({k}, K), g.central({ell}, L))", "g.central({k}, K) & g.central({ell}, L)"),
    ("y == u*v", "y == u+v"),
    ("y % (q*q) == 0", "y % (p*q) == 0"),
    ("F(mp.values()) == N", "F(mp.values()) == L"),
    ("y % (p*q) == 0", "y % (q*q) == 0"),
    ("(-1)**b*A + 2*b*B", "(-1)**b*A + b*B"),
    ("a + 2*(d//2)", "a + 0*(d//2)"),
    ("len(fiber) == 5", "len(fiber) == 1"),
    ("u not in ker", "u in ker"),
    ("a*v-b*u,a*w-c*u,b*w-c*v", "a*v-b*u,a*w-c*u,0"),
    ("q*t,p*r,q*r", "p*t,p*r,q*r"),
)


def mutate():
    with open(__file__, "r", encoding="ascii") as f:
        src = f.read()
    body, extra = src.split("\nMUT = ", 1)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "variant.py")
        for a,b in MUT:
            chk(body.count(a) == 1, "mutation selector: "+a)
            with open(path, "wb") as f:
                f.write((body.replace(a,b,1)+"\nMUT = "+extra).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [path]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
            chk(res.returncode == 2 and res.stdout.startswith(b"REJECT ") and not res.stderr, "survivor "+a)
    print("physical mathematical edits rejected:", len(MUT))


if __name__ == "__main__":
    try:
        if "--mutate" in sys.argv:
            mutate()
        else:
            run()
    except (ValueError, KeyError) as e:
        print("REJECT", e)
        sys.exit(2)
