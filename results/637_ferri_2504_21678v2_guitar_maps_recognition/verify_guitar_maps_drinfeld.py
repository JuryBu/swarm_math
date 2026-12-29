"""Exact finite recognition of binary reflection guitars. Public source: Ferri, 2504.21678v2."""
import itertools as it
import functools
import os
import sys
import subprocess
import tempfile
import collections

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def chk(t, label):
    if not t:
        raise Failure(label)


def co(p, q):
    return tuple(p[i] for i in q)


def inv(p):
    return tuple(p.index(i) for i in range(len(p)))


def action(r, n):
    return tuple(tuple(r[a*n+b] % n for a in range(n)) for b in range(n))


def left(r, n):
    return tuple(tuple(r[a*n+b] // n for b in range(n)) for a in range(n))


def jmap(A, n):
    return tuple(A[b][a]*n+b for a in range(n) for b in range(n))


def leg(f, n, i):
    if i == 1:
        return tuple(f[a*n+b]*n+c for a,b,c in it.product(range(n), repeat=3))
    return tuple(a*n*n+f[b*n+c] for a,b,c in it.product(range(n), repeat=3))


def braid(r, n):
    u, v = leg(r,n,1), leg(r,n,2)
    return co(u,co(v,u)) == co(v,co(u,v))


@functools.lru_cache(None)
def refls(r, n):
    R = range(n)
    def works(k):
        for a,b in it.product(R, repeat=2):
            p,q = divmod(r[a*n+b],n)
            x,y = divmod(r[p*n+k[q]],n)
            u,v = divmod(r[a*n+k[b]],n)
            if x*n+k[y] != r[u*n+k[v]]:
                return False
        return True
    return tuple(k for k in it.product(R, repeat=n) if works(k))


@functools.lru_cache(None)
def dt(r, k, n):
    R = range(n)
    d, s = action(r,n), left(r,n)
    f = jmap(tuple(d[k[b]] for b in R),n)
    psi, phi = [], []
    for a,b,c in it.product(R, repeat=3):
        u = s[b][k[c]]
        v = d[k[c]][b]
        x = d[u][a]
        psi.append(x*n*n+v*n+c)
        phi.append(d[k[v]][x]*n*n+b*n+c)
    p,q = tuple(psi),tuple(phi)
    chk(len(set(p)) == n**3 and len(set(q)) == n**3,"triple bijections")
    chk(co(leg(f,n,1),p) == co(leg(f,n,2),q),"dt1")
    l, t = leg(r,n,1),leg(r,n,2)
    chk(co(l,p) == co(p,l),"dt2")
    chk(co(t,q) == co(q,t),"dt3")
    return co(leg(f,n,1),p)


def factors(r, A, n):
    d,s = action(r,n),left(r,n)
    R = range(n)
    D = [tuple(i for i in R if d[i] == A[b]) for b in R]
    if not all(D):
        return D, []
    fs = []
    def factor(keys, test):
        K = tuple(sorted(set(keys)))
        table = {}
        for v in it.product(*(D[i] for i in K)):
            e = dict(zip(K,v))
            if test(*(e[i] for i in keys)):
                table[v] = 1
        if len(table) != prod(len(D[i]) for i in K):
            fs.append((K,table))
    for a,b in it.product(R, repeat=2):
        p = s[a][b]
        u = d[b][a]
        w = A[b][a]
        z = A[u][p]
        factor((z,b),lambda j,t: j == A[w][s[a][t]])
        factor((u,b,w),lambda i,t,j: s[p][i] == s[s[a][t]][j])
    return D, fs


def prod(xs):
    k = 1
    for x in xs:
        k *= x
    return k


@functools.lru_cache(None)
def count(r, A, n):
    D, fs = factors(r,A,n)
    if not all(D):
        return 0
    for b in range(n):
        fs.append(((b,),{(t,):1 for t in D[b]}))
    for b in range(n):
        adj = [(K,V) for K,V in fs if b in K]
        fs = [(K,V) for K,V in fs if b not in K]
        K = tuple(sorted(set().union(*(E for E,T in adj)) - {b}))
        T = {}
        for v in it.product(*(D[i] for i in K)):
            m = dict(zip(K,v))
            weight = 0
            for m[b] in D[b]:
                weight += prod(T0.get(tuple(m[i] for i in E),0) for E,T0 in adj)
            if weight:
                T[v] = weight
        fs.append((K,T))
    return prod(T.get((),0) for _,T in fs)


@functools.lru_cache(None)
def catalog(r,n):
    d = action(r,n)
    return collections.Counter(tuple(d[i] for i in k) for k in refls(r,n))


def inspect(r,n, extra=False):
    R = range(n)
    d = action(r,n)
    chk(braid(r,n),"source braid")
    K = refls(r,n)
    chk(tuple(R) in K,"identity reflection")
    for k in K:
        dt(r,k,n)
    cat = catalog(r,n)
    for A,v in cat.items():
        chk(count(r,A,n) == v,"fiber count")
    S = [len(K),len(cat),0,0,0,0,0]
    for A,am in cat.items():
        f = jmap(A,n)
        rr = co(f,co(r,inv(f)))
        chk(braid(rr,n),"target braid")
        dd = action(rr,n)
        chk(dd == tuple(co(d[b],inv(A[b])) for b in R),"derived right action")
        hf = dt(r,next(k for k in K if tuple(d[t] for t in k) == A),n)
        inverse_t = inv(hf)
        def square(x,y,t):
            for i in (1,2):
                chk(co(t,leg(x,n,i)) == co(leg(y,n,i),t),"intertwining squares")
        square(rr,r,inverse_t)
        cc = catalog(rr,n)
        hdata = {tuple(dd[t] for t in h):dt(rr,h,n) for h in refls(rr,n)}
        B = tuple(inv(z) for z in A)
        chk(count(rr,B,n) == voltage(rr,B,n) == cc[B],"inverse multiplicity")
        S[2] += am * int(cc[B] > 0)
        for H,hm in cc.items():
            J = tuple(co(H[b],A[b]) for b in R)
            j = jmap(J,n)
            square(r,co(j,co(r,inv(j))),co(hdata[H],hf))
            chk(co(jmap(H,n),f) == j,"composition order")
            chk(count(r,J,n) == voltage(r,J,n) == cat[J],"composition multiplicity")
            S[3] += am*hm
            S[4] += am*hm*int(cat[J] > 0)
            if cat[J] == 0 and all(z in d for z in J):
                S[5] += am*hm
            if cc[B] == 0 and all(z in dd for z in B):
                S[6] = 1
    return tuple(S)


def transpose(r,n):
    return tuple((r[b*n+a] % n)*n+(r[b*n+a] // n) for a,b in it.product(range(n),repeat=2))


def canon(r,n):
    P = it.permutations(range(n))
    for p in P:
        q = tuple(p[a]*n+p[b] for a,b in it.product(range(n),repeat=2))
        if co(q,co(r,inv(q))) < r:
            return False
    return True


def build(n):
    R = range(n)
    P = list(it.permutations(R))
    m = [[P.index(co(p,q)) for q in P] for p in P]
    ip = [inv(p) for p in P]
    fam = collections.defaultdict(set)
    for I in it.product(range(len(P)),repeat=n):
        if all(m[I[x]][I[y]] == m[I[P[I[x]][y]]][I[x]] for x,y in it.product(R,repeat=2)):
            r = tuple(P[I[a]][b]*n+a for a,b in it.product(R,repeat=2))
            if canon(r,n):
                fam['left rack'].add(r)
                fam['right rack'].add(transpose(r,n))
        if all(m[I[P[I[x]][y]]][I[x]] == m[I[P[I[y]][x]]][I[y]] for x,y in it.product(R,repeat=2)):
            if len({P[I[x]][x] for x in R}) == n:
                r = tuple(ip[I[a]][b]*n+P[I[ip[I[a]][b]]][a] for a,b in it.product(R,repeat=2))
                if canon(r,n):
                    fam['involutive'].add(r)
    for p,q in it.product(P,repeat=2):
        if co(p,q) == co(q,p):
            r = tuple(p[b]*n+q[a] for a,b in it.product(R,repeat=2))
            if canon(r,n):
                fam['permutation'].add(r)
    return fam


def conjugation():
    G = list(it.permutations(range(3)))
    return tuple(j*6+G.index(co(inv(b),co(a,b))) for a in G for j,b in enumerate(G))


def rack3():
    return tuple(b*3+(2*b-a)%3 for a,b in it.product(range(3),repeat=2))


def split_matching(edges):
    ans = {}
    for x,y in edges:
        i = sum(1 for a,b in edges if a == x and b < y)
        j = sum(1 for a,b in edges if b == y and a < x)
        ans.setdefault((i,j),{})[x] = y
    return tuple(ans.values())


def trees(ds, edges):
    R = range(len(ds))
    adj = [[] for a in R]
    for u,v,M in edges:
        adj[u].append((v,M))
        adj[v].append((u,{y:x for x,y in M.items()}))
    unseen = set(R)
    ans = 1
    while unseen:
        root = min(unseen)
        component = {root}
        todo = [root]
        for v in todo:
            for w,_ in adj[v]:
                if w not in component:
                    component.add(w)
                    todo.append(w)
        unseen -= component
        wins = 0
        for x in ds[root]:
            fixed = {root:x}
            queue = [root]
            good = True
            for v in queue:
                for w,M in adj[v]:
                    y = M.get(fixed[v],-1)
                    if y not in ds[w] or (w in fixed and fixed[w] != y):
                        good = False
                        break
                    if w not in fixed:
                        fixed[w] = y
                        queue.append(w)
                if not good:
                    break
            wins += int(good)
        ans *= wins
    return ans


@functools.lru_cache(None)
def voltage(r,A,n):
    R = range(n)
    d,s = action(r,n),left(r,n)
    profiles = []
    for b in R:
        row = {}
        for t in R:
            if d[t] == A[b]:
                sig = tuple(s[s[a][t]] for a in R)
                row.setdefault(sig,set()).add(t)
        profiles.append(row)
    ans = 0
    for P in it.product(*profiles):
        ds = [profiles[b][P[b]] for b in R]
        raw = []
        for a,b in it.product(R,repeat=2):
            p,u,w = s[a][b],d[b][a],A[b][a]
            z = A[u][p]
            E = [(x,A[w][s[a][x]]) for x in ds[b] if A[w][s[a][x]] in ds[z]]
            H = [(x,y) for x in ds[u] for y in ds[w] if s[p][x] == P[b][a][y]]
            raw.append((b,z,E))
            raw.append((u,w,H))
        # Drop vacuous constraints; intersect parallel oriented relations before coloring.
        joint = {}
        for u,v,E in raw:
            if u == v:
                E = [(x,y) for x,y in E if x == y]
            key = (min(u,v),max(u,v))
            Z = set(E) if u <= v else {(y,x) for x,y in E}
            joint[key] = Z if key not in joint else joint[key] & Z
        bags = []
        for (u,v),Z in joint.items():
            if u == v:
                ds[u] = ds[u] & {x for x,y in Z}
            elif len(Z) < len(profiles[u][P[u]])*len(profiles[v][P[v]]):
                bags.append([(u,v,M) for M in split_matching(Z)])
        if all(ds):
            for edges in it.product(*bags):
                ans += trees(ds,edges)
    return ans


def mathematical_audit():
    R = range(3)
    f,g = (1,2,0),(1,0,2)
    F = tuple(f[a]*3+f[b] for a,b in it.product(R,repeat=2))
    r = tuple(b*3+a for a,b in it.product(R,repeat=2))
    C = tuple(g[a]*9+g[b]*3+g[c] for a,b,c in it.product(R,repeat=3))
    f12 = leg(F,3,1)
    psi = co(inv(f12),C)
    leg2 = leg(r,3,2)
    wrong = co(inv(f12),co(inv(psi),f12))
    raw = co(inv(f12),wrong)
    chk((co(raw,leg2)[0],co(leg2,raw)[0]) == (1,3),"printed inverse ancillary order")
    right = co(f12,co(inv(psi),inv(f12)))
    chk(co(inv(f12),right) == inv(C),"correct inverse ancillary order")
    p,q = (1,2,0),(1,0,2)
    chk(co(p,q) == (2,1,0),"permutation order")
    chk(inv(p) == (2,0,1),"inverse order")
    r = (0,3,6,1,8,5,2,7,4)
    k,h = (0,1,1),(0,0,1)
    witness(r,k,h,3,4,0)
    r = (0,4,8,13,1,5,9,12,2,6,15,11,7,3,14,10)
    witness(r,(0,1,2,2),(3,3,2,2),4,0,2)
    r = (0,3,7,1,4,6,5,2,8)
    d = action(r,3)
    f = jmap((d[2],)*3,3)
    rr = co(f,co(r,inv(f)))
    B = (inv(d[2]),)*3
    chk(all(x in action(rr,3) for x in B),"nonempty inverse fibers")
    chk(count(rr,B,3) == voltage(rr,B,3) == catalog(rr,3)[B] == 0,"inverse obstruction")
    relation = [(0,0),(0,1),(1,1),(1,2),(2,0)]
    parts = split_matching(relation)
    chk(sum(map(len,parts)) == len(relation),"partial matching cover")
    chk(all(len(set(M.values())) == len(M) for M in parts),"partial matching injectivity")
    E = [(0,1,{0:1,1:2,2:0}),(1,0,{0:2,1:0,2:1}),(0,0,{0:1,1:0,2:2})]
    chk(trees([{0,1,2},{0,1,2}],E) == 1,"tree holonomy")
    # A right-nondegenerate, left-degenerate braid: r(a,b)=(0,a).
    r = (0,0,1,1)
    chk(braid(r,2),"degenerate braid")
    for A in it.product(set(action(r,2)),repeat=2):
        chk(count(r,A,2) == voltage(r,A,2) == catalog(r,2)[A],"degenerate certification")
    X = range(3)
    for r in [(0,3,6,1,8,5,2,7,4),(0,3,7,1,4,6,2,5,8),rack3()]:
        d = action(r,3)
        cat = catalog(r,3)
        for A in it.product(set(d),repeat=3):
            chk(count(r,A,3) == voltage(r,A,3) == cat[A],"arbitrary prescribed translations")


def witness(r,k,h,n,c1,c2):
    R = range(n)
    d = action(r,n)
    chk(braid(r,n) and k in refls(r,n),"first witness admissible")
    A = tuple(d[t] for t in k)
    f = jmap(A,n)
    rr = co(f,co(r,inv(f)))
    chk(h in refls(rr,n),"second witness admissible")
    dd = action(rr,n)
    J = tuple(co(dd[h[b]],A[b]) for b in R)
    W = tuple(co(d[h[b]],co(inv(d[h[k[b]]]),A[b])) for b in R)
    chk(catalog(r,n)[J] == voltage(r,J,n) == count(r,J,n) == c1,"correct row witness")
    chk(catalog(r,n)[W] == voltage(r,W,n) == count(r,W,n) == c2,"swapped row witness")
    for z in (k,tuple(R)):
        dt(r,z,n)


def run(quick=False):
    mathematical_audit()
    for n in ([2,3] if quick else [2,3,4]):
        fam = build(n)
        seen = {}
        for typ in sorted(fam):
            for r in sorted(fam[typ]):
                if r not in seen:
                    seen[r] = inspect(r,n)
            rows = [seen[r] for r in fam[typ]]
            total = tuple(map(sum,zip(*rows)))
            expected = {2:(2,2,4,2),3:(5,6,8,6),4:(23,19,21,19)}
            chk(len(rows) == expected[n][sorted(fam).index(typ)],"class census")
            print(n,typ,len(rows),total)
    if not quick:
        print("S3 group conjugation",inspect(conjugation(),6))
    print("R3",inspect(rack3(),3))
    print("PASS")


EDITS = [
    ('p[i] for i in q','q[i] for i in p'),
    ('p.index(i) for i','p[i] for i'),
    ('r[a*n+b] // n for b','r[b*n+a] // n for b'),
    ('f[a*n+b]*n+c','f[b*n+a]*n+c'),
    ('a*n*n+f[b*n+c]','a*n*n+f[c*n+b]'),
    ('r[p*n+k[q]]','r[p*n+q]'),
    ('r[a*n+k[b]]','r[a*n+b]'),
    ('x*n+k[y] != r[u*n+k[v]]','x*n+y != r[u*n+k[v]]'),
    ('u = s[b][k[c]]','u = s[b][c]'),
    ('v = d[k[c]][b]','v = d[c][b]'),
    ('x = d[u][a]','x = d[c][a]'),
    ('psi.append(x*n*n+v*n+c)','psi.append(x*n*n+b*n+c)'),
    ('phi.append(d[k[v]][x]','phi.append(d[v][x]'),
    ('if d[i] == A[b]','if d[i] == A[i]'),
    ('p = s[a][b]','p = s[b][a]'),
    ('u = d[b][a]','u = d[a][b]'),
    ('w = A[b][a]','w = A[a][b]'),
    ('z = A[u][p]','z = A[p][u]'),
    ('weight += prod','weight = prod'),
    ('T[v] = weight','T[v] = 1'),
    ('for i in k) for k in refls','for i in reversed(k)) for k in refls'),
    ('J = tuple(co(H[b],A[b])','J = tuple(co(H[(b+1)%n],A[b])'),
    ('if b == y and a < x','if a == x and a < x'),
    ('adj[v].append((u,{y:x','adj[v].append((u,{x:y'),
    ('fixed[w] != y','fixed[w] == y'),
    ('wins += int(good)','wins = int(good)'),
    ('ans *= wins','ans += wins'),
    ('if d[t] == A[b]','if d[b] == A[b]'),
    ('sig = tuple(s[s[a][t]]','sig = tuple(s[s[t][a]]'),
    ('E = [(x,A[w][s[a][x]])','E = [(x,A[w][s[b][x]])'),
    ('raw.append((b,z,E))','raw.append((z,b,E))'),
    ('ds[u] = ds[u] &','ds[u] = ds[u] |'),
    ('ans += trees(ds,edges)','ans = trees(ds,edges)'),
    ('inv(d[h[k[b]]])','inv(d[k[h[b]]])'),
]


def mutcheck():
    src = open(__file__,'r',encoding='ascii').read()
    head,tail = src.split('EDITS = [',1)
    with tempfile.TemporaryDirectory() as loc:
        for i,(old,new) in enumerate(EDITS):
            chk(old in head,"mutation source "+str(i))
            changed = head.replace(old,new,1)
            chk(sum(x != y for x,y in zip(head.splitlines(),changed.splitlines())) == 1,"physical line")
            path = os.path.join(loc,"mutant_"+str(i)+".py")
            with open(path,'w',encoding='ascii',newline='\n') as out:
                out.write(changed+'EDITS = ['+tail)
            lines = []
            for opt in ([],['-O']):
                proc = subprocess.run([sys.executable,'-B','-S']+opt+[path,'--probe'],capture_output=True)
                if proc.returncode != 3 or proc.stderr or not proc.stdout.startswith(b'REJECT '):
                    raise Failure("mutant not mathematically rejected: "+str(i))
                lines.append(proc.stdout)
            if len(lines) == 2:
                chk(lines[0] == lines[1],"mode mismatch")
                print("KILLED",i,lines[0].decode('ascii').strip())
    print("PASS mutations",len(EDITS),"dual subprocesses",2*len(EDITS))


if __name__ == "__main__":
    try:
        if "--mutate" in sys.argv:
            mutcheck()
        elif "--probe" in sys.argv:
            mathematical_audit()
            inspect(rack3(),3)
            print("PASS")
        else:
            run("--quick" in sys.argv)
    except Failure as e:
        print("REJECT",e)
        sys.exit(3)
