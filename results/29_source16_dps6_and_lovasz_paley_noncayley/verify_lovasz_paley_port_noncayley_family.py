import sys
from array import array
from math import isqrt


class Failure(RuntimeError):
    pass


def need(ok, why):
    if not ok:
        raise Failure(why)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def allowed(p):
    return prime(p) and p >= 13 and p % 4 == 1


def square_set(p):
    return frozenset(i*i % p for i in range(1, (p+1)//2))


def chart(p, x, y):
    if x == p:
        return y
    if y == p:
        return 0
    need(x != y, 'identical coordinates')
    return -pow((y-x) % p, -1, p) % p


def unchart(p, x, z):
    if x == p:
        return z
    if not z:
        return p
    return (x-pow(z, -1, p)) % p


def idx(p, x, y):
    return x*p + y - int(y > x)


def flags(p, v):
    x, r = divmod(v, p)
    return x, r + int(r >= x)


def edge(p, sq, a, b):
    x, y = flags(p, a)
    z, w = flags(p, b)
    if x == z:
        return (chart(p, x, y)-chart(p, x, w)) % p in sq
    return x == w and y == z


def mob(p, mat, x):
    a, b, c, d = mat
    top, bot = (a,c) if x == p else (a*x+b,c*x+d)
    return p if bot % p == 0 else top * pow(bot, -1, p) % p


def rotate(path, j):
    return path[:j+1] + path[j+1:][::-1]


def candidate_word(a,s,p,sq,base):
    word = 0
    for j in range(base,min(base+64,p-2)):
        if (s-a[j]) % p in sq and a[j+1] not in sq and a[j+1] != 0:
            word |= 1 << (j-base)
    return word


def first_pivot(low,base):
    return base + low.bit_length()-1


def rot_search(p, sq, sink):
    # Restricted two-rotation search in one Paley fibre, no arbitrary graph input.
    # Incrementally enumerate legal second pivots in 64-bit chunks.
    initial = list(range(p))
    if sink in sq:
        return [(-sink*i) % p for i in initial]
    for s in sorted(sq):
        a = rotate(initial, s-1)
        for base in range(0,p-2,64):
            word = candidate_word(a,s,p,sq,base)
            while word:
                low = word & -word
                j = first_pivot(low,base)
                path = rotate(a,j)
                u = sink * pow(path[-1],-1,p) % p
                if u in sq:
                    return [(u*t) % p for t in path]
                word ^= low
    return None


def base_order(p, shift, step):
    need(step % p != 0, 'zero affine step')
    return [p] + [(shift + step*i) % p for i in range(p)]


def itinerary(p, order, method='rotate'):
    sq = square_set(p)
    need(len(order)==p+1 and set(order)==set(range(p+1)), 'quotient order')
    cache = {}
    route = array('I')
    for i,x in enumerate(order):
        a = chart(p,x,order[i-1])
        b = chart(p,x,order[(i+1) % len(order)])
        d = (b-a) % p
        if d not in cache:
            w = sat_fibre(p, sq, d) if method == 'sat' else rot_search(p,sq,d)
            if w is None:
                return None
            cache[d] = w
        for k in cache[d]:
            y = unchart(p,x,(a+k)%p)
            route.append(idx(p,x,y))
    return route


def ring_norm(path):
    k = path.index(min(path))
    w = list(path[k:]) + list(path[:k])
    return tuple(w if w[1] < w[-1] else w[:1]+w[:0:-1])


def validate(p, path, closed=True):
    n = p*(p+1)
    if len(path) != n:
        return False
    seen = array('Q',[0])*((n+63)//64)
    sq = square_set(p)
    prev = path[-1] if closed else None
    for v in path:
        if not 0 <= v < n:
            return False
        i, j = divmod(v,64)
        bit = 1 << j
        if seen[i] & bit:
            return False
        seen[i] |= bit
        if prev is not None and not edge(p,sq,prev,v):
            return False
        prev = v
    return True


def dihmul(m,x,y):
    a,e = divmod(x,2)
    b,f = divmod(y,2)
    return 2*((a + (-b if e else b)) % m) + (e ^ f)


def dcover(m,l=4):
    # Circulant base C_l, extra parallel edge at 0->1; regular dihedral cover.
    n = 2*m*l
    ad = [set() for i in range(n)]
    for x in range(2*m):
        for i in range(l):
            vals = [2 if i==l-1 else 0]
            if i == 0:
                vals.append(1)
            for v in vals:
                y = dihmul(m,x,v)
                a,b = x*l+i, y*l+(i+1)%l
                ad[a].add(b)
                ad[b].add(a)
    return ad


def dswitch(m,l):
    ad = dcover(m,l)
    two = [set(s) for s in ad]
    for x in range(2*m):
        y = dihmul(m,x,1)
        a,b = x*l, y*l+1
        need(b in two[a] and a in two[b],'missing switch edge')
        two[a].remove(b)
        two[b].remove(a)
    a,b,c,d = 0,1,l,l+1
    for x,y in [(a,b),(c,d)]:
        need(y in two[x] and x in two[y],'missing switch edge')
        two[x].remove(y)
        two[y].remove(x)
    for x,y in [(a,d),(c,b)]:
        two[x].add(y)
        two[y].add(x)
    return two


def ncomponents(ad):
    left = set(range(len(ad)))
    n = 0
    while left:
        seed = min(left)
        todo = [seed]
        left.remove(seed)
        for v in todo:
            new = left.intersection(ad[v])
            todo.extend(new)
            left.difference_update(new)
        n += 1
    return n


def sat_fibre(p,sq,d):
    # Only paths in the built-in Paley prime fibre. O(p^3) clause cap by p<=41.
    need(p <= 41,'CaDiCaL fibre limited to p<=41; use rotation mode')
    from pysat.solvers import Cadical195
    with Cadical195(bootstrap_with=fibre_clauses(p,sq,d)) as s:
        if not s.solve():
            return None
        yes = set(i for i in s.get_model() if i>0)
        return [next(j for j in range(p) if t*p+j+1 in yes) for t in range(p)]


def fibre_clauses(p,sq,d):
    from itertools import combinations
    def lit(t,j):
        return t*p+j+1
    for i in range(p):
        for row in ([lit(i,j) for j in range(p)],[lit(j,i) for j in range(p)]):
            yield row
            for a,b in combinations(row,2):
                yield [-a,-b]
    for t in range(p-1):
        for j in range(p):
            yield [-lit(t,j)] + [lit(t+1,(j+k)%p) for k in sorted(sq)]
    yield [lit(0,0)]
    yield [lit(p-1,d)]


prange = range


def edge_tally(rows, g, invs, squares):
    errors = 0
    for k in prange(len(rows)):
        v,w = rows[k], rows[(k+1)%len(rows)]
        x,y = divmod(v,g)
        y += int(y>=x)
        z,t = divmod(w,g)
        t += int(t>=z)
        if x==z:
            h = y if x==g else (0 if y==g else -invs[(y-x)%g])
            j = t if x==g else (0 if t==g else -invs[(t-x)%g])
            errors += int(squares[(h-j)%g]==0)
        else:
            errors += int(x!=t or y!=z)
    return errors


def jitted(p, path):
    import numpy as np
    from numba import njit, prange as parallel_range
    global prange
    prange = parallel_range
    inv = np.array([0]+[pow(i,-1,p) for i in range(1,p)],dtype=np.int64)
    residues = np.array([j in square_set(p) for j in range(p)],dtype=np.uint8)
    run = njit(parallel=True,nogil=True)(edge_tally)
    return int(run(np.asarray(path,dtype=np.int64),p,inv,residues)) == 0


def tree_switch(m,l=4):
    need(l>=3 and m>=3,'tree dimensions')
    rings = [{x*l+(i-1)%l,x*l+(i+1)%l} for x in range(2*m) for i in range(l)]
    chain = list(range(0,2*m,2)) + list(range(2*m-1,0,-2))
    for j,(x,y) in enumerate(zip(chain,chain[1:])):
        col = 2 if j==m-1 else (j % 2)
        s = 1 if col==2 else 2
        need(dihmul(m,x,s)==y,'tree label')
        u,v = col,(col+1)%l
        a,b,c,d = x*l+u,x*l+v,y*l+u,y*l+v
        for i,k in [(a,b),(c,d)]:
            need(k in rings[i] and i in rings[k],'missing ring edge')
            rings[i].remove(k)
            rings[k].remove(i)
        for i,k in [(a,d),(c,b)]:
            rings[i].add(k)
            rings[k].add(i)
    return rings


def orbit_code(graph, budget=16):
    # Only invoked on the transitive coset graphs: root 0 is WLOG.
    # Branch invariantly by cell size THEN stable colour. If truncated, no key.
    n = len(graph)
    initial = [0]*n
    initial[0] = 1
    todo = [initial]
    best = None
    while todo:
        budget -= 1
        if budget < 0:
            return None
        c = todo.pop()
        while True:
            sig = [(c[i],tuple(sorted(c[v] for v in graph[i]))) for i in range(n)]
            lut = {s:k for k,s in enumerate(sorted(set(sig)))}
            new = [lut[s] for s in sig]
            if len(set(c)) == len(lut):
                c = new
                break
            c = new
        cells = {}
        for i,key in enumerate(c):
            cells.setdefault(key,[]).append(i)
        if len(cells)==n:
            order = sorted(range(n),key=c.__getitem__)
            code = tuple(tuple(sorted(c[v] for v in graph[i])) for i in order)
            best = code if best is None else min(best,code)
        else:
            _,chosen = min((len(v),k) for k,v in cells.items() if len(v)>1)
            for i in cells[chosen]:
                d = c[:]
                d[i] = max(c)+1
                todo.append(d)
    return best


def sparse_hunt(graph, budget, seed, closed):
    # Internal engine for the supported PSL2 cosets; no external graph input.
    from random import Random
    rng = Random(seed)
    n = len(graph)
    words = array('Q',[0])*((n+63)//64)
    path = [0]
    pos = [-1]*n
    pos[0] = 0
    words[0] = 1
    for _ in range(budget):
        last = path[-1]
        if len(path)==n and (not closed or 0 in graph[last]):
            return path
        choices = [v for v in graph[last] if not words[v//64] & (1 << (v%64))]
        if choices:
            rng.shuffle(choices)
            v = min(choices,key=lambda j:sum(pos[k]<0 for k in graph[j]))
            pos[v] = len(path)
            words[v//64] |= 1 << (v%64)
            path.append(v)
            continue
        piv = [pos[v] for v in graph[last] if 0<=pos[v]<len(path)-2]
        if piv:
            j = rng.choice(piv)
            path[j+1:] = reversed(path[j+1:])
            for i in range(j+1,len(path)):
                pos[path[i]] = i
        else:
            for v in path[1:]:
                words[v//64] &= ~(1 << (v%64))
                pos[v] = -1
            path = [0]
    return None

# PSL2 finite coset certificates. Matrix entries in the prime field.
import base64
import struct
import zlib


def psl_require(ok, msg):
    if not ok:
        raise Failure(msg)


def psl_can(p, a):
    return min(tuple(a), tuple((-x) % p for x in a))


def psl_mul(p, a, b):
    x,y,z,w = a
    u,v,s,t = b
    return psl_can(p, ((x*u+y*s)%p, (x*v+y*t)%p, (z*u+w*s)%p, (z*v+w*t)%p))


def psl_inv(p, a):
    x,y,z,w = a
    return psl_can(p, (w, -y%p, -z%p, x))


def psl_group(p):
    g = set()
    for a in range(p):
        for b in range(p):
            if a:
                for c in range(p):
                    g.add(psl_can(p, (a,b,c,(1+b*c)*pow(a,-1,p)%p)))
            elif b:
                c = -pow(b,-1,p)%p
                for d in range(p):
                    g.add(psl_can(p, (a,b,c,d)))
    psl_require(len(g) == p*(p*p-1)//2, 'PSL2 order')
    psl_require(all((a*d-b*c)%p == 1 for a,b,c,d in g), 'det one')
    return sorted(g)


def psl_cosets(p):
    g = psl_group(p)
    e = (1,0,0,1)
    involutions = [x for x in g if x != e and psl_mul(p,x,x) == e]
    h = involutions[0]
    psl_require(h == (0,1,p-1,0), 'H normalization')
    def key(x):
        return min(x, psl_mul(p,x,h))
    reps = sorted({key(x) for x in g})
    ix = {x:i for i,x in enumerate(reps)}
    psl_require(len(reps)*2 == len(g) and ix[key(e)] == 0, 'coset order/root')
    return g,e,h,involutions,reps,ix,key


def psl_graph(p, seeds):
    g,e,h,inv,reps,ix,key = psl_cosets(p)
    def q(x):
        return ix[key(x)]
    psl_require(0 not in seeds and len(set(seeds)) == len(seeds), 'distinct off-root seeds')
    s = set(seeds)
    for j in seeds:
        a = reps[j]
        psl_require(q(psl_mul(p,h,a)) in s and q(psl_inv(p,a)) in s, 'double coset inverse closure')
    graph = [tuple(sorted(q(psl_mul(p,x,reps[j])) for j in seeds)) for x in reps]
    psl_require(all(len(r)==len(seeds) and len(set(r))==len(r) for r in graph), 'simple regular graph')
    psl_require(all(i not in r and all(i in graph[j] for j in r) for i,r in enumerate(graph)), 'undirected no loop')
    seen = {0}
    todo = [0]
    for i in todo:
        for j in graph[i]:
            if j not in seen:
                seen.add(j)
                todo.append(j)
    psl_require(len(todo)==len(reps), 'connected')
    # Coset action faithful because only H can lie in the kernel, and H is not normal.
    conjugates = {psl_mul(p,psl_mul(p,x,h),psl_inv(p,x)) for x in g}
    psl_require(len(conjugates)>1 and conjugates==set(inv), 'involution conjugates')
    # Standard group construction: all left translations preserve orbital adjacency.
    # Check independent elementary translations produce permutations and preserve edges.
    for m in ((1,1,0,1),(1,0,1,1),h):
        perm = [q(psl_mul(p,psl_can(p,m),x)) for x in reps]
        psl_require(len(set(perm))==len(reps), 'left action perm')
        psl_require(all(set(perm[j] for j in r)==set(graph[perm[i]]) for i,r in enumerate(graph)), 'left action edges')
    return graph, len(g), len(inv)


def psl_stab_upper(graph):
    n = len(graph)
    c = [0]*n
    c[0] = 1
    bound = 1
    while bound <= 2:
        while True:
            keys = [(c[i],tuple(sorted(c[j] for j in graph[i]))) for i in range(n)]
            k = {v:i for i,v in enumerate(sorted(set(keys)))}
            d = [k[x] for x in keys]
            if len(set(d)) == len(set(c)):
                c = d
                break
            c = d
        gr = {}
        for i,j in enumerate(c):
            gr.setdefault(j,[]).append(i)
        if len(gr)==n:
            return bound
        part = min((v for v in gr.values() if len(v)>1),key=lambda x:(len(x),x))
        bound *= len(part)
        c[part[0]] = max(c)+1
    return bound


def psl_signature(graph):
    x = [0]*len(graph)
    x[0] = 1
    sig = []
    for _ in range(16):
        x = [sum(x[j] for j in r) for r in graph]
        sig.append(x[0])
    return tuple(sig)


def psl_cycle(graph, order):
    n = len(graph)
    return (len(order)==n and len(set(order))==n and min(order)==0 and max(order)==n-1
            and all(order[(i+1)%n] in graph[order[i]] for i in range(n)))


def psl_decode(s):
    raw = zlib.decompress(base64.b85decode(s))
    return tuple(x[0] for x in struct.iter_unpack('<H',raw))

PSL_CASES = (
    (11, (104, 290, 314), (0, 3, 0, 15, 0, 89, 0, 575, 0, 3907, 0, 27477, 0, 198327, 22, 1461663),
     'c-jTQ2cQrF00qE%?Y;Njd++_*Lv}?n6A>DS>}cA`s_adXQOPJ<NXe+|qKuN6O&NFe${v**rb61f!#0Z@>ntm^RFGFqHO@_bR'
     'm%X!SmbXF^zgPu24{_Fj@Dmw`*leXXQ-38zE$2p#WPQpOjcBn{Gg&i{<F@o9HC@7xZTC-=;s|x49Jlx8*HY#wRgW~oZ|$&yr'
     'Gprc|kJLh3@l(1@@_?j}y)CyrQ{6-L%SPpSs@fy5}dQjZ!*o+~WcVsN#G5@{5}K8tVps>7Bw(S2J_$R@P|4^O7Pt&_!<5%`y'
     '$rK9zHgVj1Clwf&}VN}8x@+GVTl?sSRz3cT(VHFA|*DmYZxboQ`D>6mwYWuftUtLIPMQcArnwL)_noupPSS14<p>v4^}X@X*'
     '!<PlFg+i{lo%w0Muk;9EhGq36Cc-PtCLoL%Z59*>)4%R;}I?pPtZE~^_8m2?uS3U<Bniih+nEEN?G;isyuFKq_ol^N&+f>hd'
     'd-cg5ZuX^5RLmFy^NQ)7@~E!LWQ#Uwk>a}M8&wT)seA48k#gziA<fe|wR5$?8E&>3e%3SJDPyRAT<J&U9AZdbCd15fo3Fj6b'
     'E@T9|9Z}up3u|=lSH#Dx7rj(xzXo7&?$}cfM+$d-l_fvPQHp*'
    ),
    (13, (383, 425, 513), (0, 3, 0, 15, 0, 87, 0, 543, 0, 3543, 0, 23823, 2, 163765, 150, 1145663),
     'c-jTQ0{|FQ007auKijt1wwk>)G^;h%*o?MjHdb@9t%hdR)~p(ujizSXy$4HNVHsnEXI60;YgkS-UmHKfVJi1bPGt8Im+@RNJ'
     '$)E!s*ud$=x)E`Gt$}Avh?s<veSVrJ}_ZO#6Ltc6E~b-LQ{la{DB(O@UhWDJPr}X!z5rjXSvKt?{kM|oU)Ex$w_LPTY>g|O)'
     '1yA%%j}qg0-D(5(}}N2q6M}{FORXcP+oMj+)k`7b8p^5;?=0rlmWzS;QdUP?C+jHwwL-O+K%3g2hH9giRFW9YYO#a08LTALI'
     'l3JA+)7qqD>9M>Xcq&$sOHg>gbLe{-Q1xIsY|^A%NnWV8^QJw!Ak1E@(kSFoOyd|@pHGR#i4q=*}w=XrkNsuQj2zg{Abm1$='
     'tTUmwzUgxr3I?MPb3WNE_eIE3v!$}%`wkMg1?Ezvjg<Fm{r6t(HJ7dz<1$=60zVjPC_jiYJ$YcKPP|}4T?O-LoHG{3qZeuf='
     'gQj%!C;QTXN-kwJm3?Krkc_eXXG-FFkVvMXH=|7wMzYDGCJ1lb<@bC_7Ta2p9R9~C<`|uiZlx#*oN7Z)_>@PS_Zz2s$8j9tS'
     '0nP)9T@(k0I%6$JHGO)SIFx^zN8x??P4pk(TUAQFh4tq9AvrY7{gsN(1UTN3Gtj{J=>F)thTTUIlajl8`+WVeq^xo_{7iY?i'
     'iDWpZUwf{z&qW)M<Y0B`=cO`Sdad^F7Ti&iR6SJmd+_xyu6{bJ1($w<_IiOditO(#+<j86{ooXcC7MPO*Wf{g=<2MSUu`gjH'
     '1ZsWC$mb`irA+;$?zS>P(m+KBJ{f;OhNiP_9b7yj^x<*mm|1{w*%??egFSn5e8bKP{raW}C{&3z}4n7HAkTm3*W5<A)Ywq~a'
     'fjT(~jH!=N-=<X*WF+y=yI*KFicLeJ!Z0zvdZFc4p8dAd5{zTf4+?m$0Er0rwAx37d$CyBT_7T-oTyq*{SmZ`a+nlbBvOm?C'
     '%K+a~ifu#;n<-3iuWiUe6M9;nW~MP0Ehyv~hj82j4kBepWf5NSgZ~2)iUNf'
    ),
    (13, (52, 205, 339), (0, 3, 0, 15, 0, 87, 0, 543, 6, 3543, 132, 23835, 1874, 164059, 21990, 1150015),
     'c-jTQ0{|FQ007auKijt1wwk>)G^;h%*o?MjHdb@9t%hdR)~p(ujizSXy$4@<i(c$AerVuzdT`Lw{_6$Lc*ucVqLER_Pb9mrn'
     'os=Qw8SGtSZ8M1y3H{Zb%<yA-mls0bnZKoj$UAZ@0e=D(3j(0@|^z|C;Y*2I@p{)ZDs-=Q^Bg1vy#=l%Y4(ikoKNtD|x8FBb'
     'S-Zq-3PEdz?%OBif$CVZAwA#rMRuIRDX;_g3JUbx7iK7Mk6Jq-KptLtHYk(PSYRX=rXzUogjqeomw?*+%qq23d_y>afAj{EK'
     'MRHfq>FcD^E!PnqWf%afPdytE=&*}_S>*n-&_`g7QL;cKr@kQf}`C+|6j49@idsr=U6Hsm|cu#GH~CWM(raD@BG<8nHZD6BH'
     'KhmpeEq@D@Fc5+aQH!koIUs%PO-Y2DP-0663I*%+a_K9V9>nz_g)KX4ii|tHKEK-IJM79Kh`o;`@d(yLB^n`yIJACC0@)5^k'
     '{@_cd*oy5oH5GBl<Xo;f+=ImA8>5Hc$woa=c#j%Zw!GD>=o1oJji*-Oo&C5*F=E-4B;hyn`8Uxi$z}TR(W>O;OXB&EB|i2Gq'
     'J-WY@RXN5?-65#x?ZIek=R2)m(Y$>VYLNZNoQhPh{)_Er%U;np$uXqE9gW_3p-GqW@G+vEG6ydd3F*v?6*6F34TL2e<icaeP'
     'Mk*p%M|obYC;b6Lj)hX83`@mNA;GS<9#X!;fBdB1P=$F?!gHNxosMx13E^n=;;4jP|;-NMmBs(ZU^0;y;JEiwG1Ts-HWR8;<'
     'iM{VnS>Zu_(Qh(beeGk_14<+(LUZcEd%*0doBDQV&^f1$X&J;x4Wgrj!jUy2gl@A!=ojAjTwF`Q8hW({3Q6JnFm#awZW@9E<'
     'y{v;>WN$fM0n$7v#^%sK^ZAo_*klI8f4=c^@dVXXW%gE&lQ_$GGPN0x6Y{NS8y2*4Q0U2mzd>im7n@Jezc#$GRv9#mZY7;tp'
     'gpK5)9IyP<J0!C%uU%w%7jegt?j|C&j24dh1Cc{zK4TL{=_QWx5dQ<L(E^1'
    ),
    (13, (62, 355, 369), (0, 3, 0, 15, 0, 87, 2, 543, 36, 3543, 440, 23843, 4628, 164331, 45280, 1155391),
     'c-jTQ0{|FQ007auKijt1wwk>)G^;h%*o?MjHdb@9t%hdR)~p(ujizSXy$7AGXA1vx2CF$`<S>;_C`}9p^Mdotv^Vj>YTuBFI'
     'J|WXHF;!P^4fqY7!s11kE}3y=uXnm%UGo66<N$rWLjI<td`&#_A`>Wmf@~{l7<LwFlFdtGr#bNqs?gtp7@{JIPXdpv(qHbbp'
     'g9v$_f7<1Mk^rlJJA^Ae?nQbJ*@$X0gZk&hc0Fn#=`Wq?SF6L0bo#ln<VB4O^VeI!?Ng`#!clpW23!jx@KedFnkYlY?Efpd_'
     'iSW=o~3ksQS%&JZp1VZ3)3PE5;^oAHE@gp33;nvaI;B|8(T%QHJs%41eAlf`MqO=_Fa`QD(BJ&fY#e8yzn8K2%ZH7eg($9OL'
     'EDlOT~&phQgv;BeO;deif)`CRid!t&8TRyNF`EAE@Yw-(ts6u3a;xUu$Ny2cFDGnr7ILcHXaGF`(=Lk{5N?((TO<ebdUC3b_'
     'CJ-fDa5-B|<TC%Gz6t!ph5W|9el#`%O%eK$AgmJ8v6CBqK`e)Gh@6xsqCfJG3HBgPIKgv<5#4Tn?Jd4$AGxT=Rkw256)a-0m'
     '-)($#&!hvm}FmKhqF9kG=I~WD=amY4ZTJaN|DZ*errF|h5=0U8RwX0FH(g;CLlFCxZ*><Bac6Mz%q{WsD=H-zb$4*ayix#9`'
     ';9z+LccnW^oTX!Xh5Gx@jy*pp7-$@6Q(UABX#yU-HKG6tp_i_>=<-BAOkHKx509-eN?jmF3N#t}$^KY9ih{j@smNlx6*%0)E'
     '9y?^uCs{6!-Qklm`bGYakf(v;5gU%s)saU9BFnsb{aCUv)SS;98wvy3xt=9;gp!E_>oOK#w{RmsXhno@{}bh56AUF1x5xQfe'
     'eCk5|VZ@MtVxI_$-sK;wN^SOUn$tK36FqwTxa+1;CMBz7MhEq)UE*FR!Hkl@LBYrr>4Eqx!tTR~{U}93Tg_~9)FMDXkb$)do'
     'n@#R=FVVm*Mxuok-DhdXc*rVdvk2ev4_O#Xq;S#SNy}T-nmY8gx&H(H#R7!'
    ),
    (17, (957, 993, 1163), (0, 3, 0, 15, 0, 87, 0, 547, 0, 3623, 0, 24887, 26, 175633, 890, 1265715),
     'c-jTQ0{|EX5CpKp*S2ljwr$(CZQHhOyPa*@wz~wl;W;Q76}(1uqCqr?7EwDEtEzLw2TF@^>KlXHit}_RQbcLqkKQQhd}yfl?'
     '#EA&gN<=5Iv|e=VlkU|lb+|-=*++P9e?H@{Fi<C30~rUwem9NMKkqu55A8~Y>s7^h!re=V(yQdQH&X*i>h)USF3e2kCht6FO'
     '(;0d5IInF1^LZ9O2isJ3e(XtdHFIL=(7F^`mhtS9#}-S*RXW@w2}0)|eZ4^p8F>u{LsGsA}PFedXkM=#1KehurMTx`G>;<{l'
     '{SZ+w7jFanb~!2?jx-+C{PX`k<LH_~Zv3{ZM3j|6z&MJN!TYXDcMnoGoV)Qmb9ul_O8^*LXsB5U+i#8RJO+xUP-Tv^Z~+{RN'
     '#sH?h+3);ukXpih{txoR5uaJhVu@NINgXMJE-%xxT)nYR4I*oSW4vT9}Y>c<`BX;;Ui)m(Ti}(Gb3TQ@biVyv#>Y`H2#1&`L'
     's2HOfs2ndLDZl1PmsK*|#|@;^Lmfk(_>|}Tl)v_2p4U$Qho^nQRV6*pMV!(uuEY>5<WxVY$E>77e#XDxB@Or3$gb_U#)6t1`'
     '{HdU!4qD9!coa<eSzt{AOg3YNqg~#TYW}n@JKT}l{Iz2uljquq9Gm-!&M#M=p%24r}Zyh_a83oLa3)+J`vfXI3GqEEXOwf>Q'
     '{W!b(BQ+a2?5YPe*Y=yZsy9P(QciY@La&?#>_i8$0q#q-GP9Mn3=M&0L3}SkB@o;y#${Tl$X=aSPNn&2$%(a$&SmI(~yL{D('
     'jASN3FIw@_Nv$0qFNVeRr?c+-EmgiB#1>$?bZL<dzS_$D&@EIY(i+*VRu!(BXy&=Z>P*{q^t{*VdyEHZk2q{chm6O-a!CG>w'
     'v<f*Yep3_(lje#nU-}R+8$CN0g@AbJ8<DPTrAZF=Ev~x>kV=G*bQp^&4RFet$9LhvZ{HBtc7zv!h6Jkqz;H0?jv^tChIvCyD'
     'R{61(&3#aBvNebKSsjSUQA9Vn#XsOl|LsEViHTmoaae&JJgy74tLg5DyU`H2`2{-g7yilK{0Pr+r;^1wSN1BkjHb~rmT4$IR'
     'W=OL@W`rdc#8S;hpM4MyoGFD8fh>@qa(ErVXjU`n&_k|B)?*>ILaJ;6)9MrWB8>qV@V{!P3O=7Ojjem!R>15H7tfU>f&QDO>'
     'OxMKSUNbz>O%uRB=A0sySceRwa!ds?NcDUzspgV`7Y(@M-Q<@>t=rUZ+8PM;WjvQu`g4)!0o5VuMezYrM<zuArHmfc0$c&3c'
     '<3ATt}Qv-|Ti<YWuni*6Y2>pF*?@d?kkx~6c7yP~MeU<2zoKQlykJ@!IZchUGt>98hp`Xbl6iu1<X%8J#I%E#G0F5#^9_%2I'
     'mTqJjReB{-ys)SN81(%&uJ1{{fBW;vnT_4gbY`}@S7%8J5FGnX#@*Gx^byFwNCXR8H6UH{x^F|g$1GRNme#@WuJA1K%FGQxu'
     '!-ihP;h4{P?u=W}4jK3^Ugd5%R{K1=#m7A5*ZjK=atQ`w37dJ3Uf{>*!@v1GyRoAisRVNQN5A0j@S+B|Az$Mb{p-F;7sq3Y_'
     'Twt|`jWQr2N!S=G*x%E=jX`9wzwL3nLRqIE=O{qYPe9mr|ei5Y5h7<u_DKDgK9fxEJTf{fMMzv<NUJr#wY$og>;<<eMINcE<'
     'WR9ynzf}5jpXpibrWLQQc@2&0?b}dW{hW^emgQzXwKtWx+=p!W!(Q^l>z1s0Cl<w@A;HxD@>`%kx-EiF9A5aZ(%o4_@*`SJX'
     's~#wzUL&(80@xDy4~z?(P_lQ`GCkk^0u4gZV-zRx3=q-GrK=e0kkM`=Ca9%RtS7_5v~7YXsM|59aCiD@VpUu!sPv%UWDB41|'
     '5IF57L&hP!4kGqVfa}YM58LmWk%=Rn}!)7$W?I^?+Udr)Ui$grB?S6t=ky%%r0`GZ8JfolRvVZYTUepP6k1v^oFCvZ4aix<)'
     'Z&lz}u2sEg6zesDb=XmiWj?}mUKy!y-*Ztl%Hb#F)~whSZ)&LPagGj0AJ<n#zK7SjPl=<SYB3R?M|PiLk9d#CS&pOmnTkXiF'
     'ZX}mp*Ake%yBMyyScKmDIP>gHu55l#bWH|PkzzA;#H0IpctWCSR5(+0uu9cUh?z)1Dkw<h4roKp>)i~BMWc&JLS`p+=nb05+'
     'hXwWn%{NML93hcvfONDHiw=Gx=pC<2yX-@=BoxxQQol2TvohYU{ASV3)YUtbPUMVm|ITy@tgo)kgW4id#;JkNtxxVzfp?D(%'
     'E%wc#kgpg*zAw^&ru;;|ANPGUN#<z%+!#m;z2zhl2oYb)1d45o38ujni~$45-b*HA0wp;)}DJXjURHBUmtcm~1u**i{iv1>Y'
     'ie5_F{%dSct`PkCySQ2&B!)Ifr+Hs&?)8Ba3-#NF-Vl^APC?7>5EX63yWep|J9i2j_IKeDl7XJhCA5{A'
    ),
    (17, (155, 299, 458), (0, 3, 0, 17, 0, 111, 0, 769, 0, 5523, 0, 40721, 0, 306463, 160, 2344961),
     'c-jTQ0{|EX5CpKp*S2ljwr$(CZQHhOyPa*@wz~w_hW;L|pOGL|!~(a_r|9kUtiT!g(RVR5(rXY-=?xe5JDjP9ktud*B^&Y+7'
     'V=X*s>SFW6Lmcf$6NkQuX7n&@I&VD(>|%u$fC({9ov{2SNIq;qr3jW0KKM}E~h)1#k)*_LhQwVl}^KP0$(d<Ty$6T3%d{NyE'
     '>lHbT8ly3MKdx*C>YzW3$r4m6)V=S=2B2u*M;S;NC3El(^5?oZ{y+Qs3cUFOPMurw`D>xmkyk@Rx63W@OVqoWW<x6Bk^>pK_'
     'iqMf%vUO>D<bu@RT>xhi-d^TsK6#@Lt>53!SJvC3`rKDzjGbn<)X;Lp&`8Ca1E@SE>pc8rNmIPd)Np)Ozy(kk4M&0G(|ya!j'
     'j&&gtKtao#Li=NKT8Y~r^^dkmpgty?n54fAEMIv5iE^K8owT!pW0NG=&$|9rdhqRX&vCs|lA^P}B^m1laVU_5u|1eA=eGqqi'
     '(Ct({sxd1&`fD`Sa?cOOHsAIx^m8@Tb9?@$q0tAg`n*OUhmyNLTe}io)g({iJtjbD{=p@B1I=+VzHmVuh?3eBKk7NIV;gpl^'
     '*FAVo!?)xEjRE5{-O<0THB(q_C#)d<)hIOucA&+KYJ09@f6pE;(LtIi<;p%e8^NN!oRsuFQOSv$LB7hjq#J-VkxBaBK^oZu7'
     'a^XgoobZM6o26x{*FYd#7PpmWh7a??>K&;U24B(MuI036F6>B#E7V!uv7MHPO&rn8KMg0T=Y5`(b!YiwF4L^8p^^()iEYeZx'
     '<29<QsK9;uQh_-R!@OLwE3U1M<-@2hxRa(|47>G1@<^;DRrnF;%7HHz2J4q4)m7PB6E#3o$ESE}McEEMP56N6%6Ji?!z2k|5'
     'qMdJ7!gY<@`xvK7|rk+$8-PBCpW^xo{PbPEU=z^op9Uti^mY`=$(fv3T@B2@^$rWtLZm|Yu@udpJVRyvnm=(A2hi4)=&oDFg'
     '^GVE&G@6Lx_(DbFtPA=ZHswZcRn};aXV5C3-As=YOv+jK&NneG`bRgs;4@l{4lzTQ<3xPmZ}b|AAg9;rTjphA?87*Z)8FW-%'
     '8`nfm=jx=RLvrdOJIjmMq@mSrTUo-Tmu7q7+1Z+$zye_bQ67y&Q8m6tQ76F$=7^~3pv}*Ym|OL(pVo$+)6oFi<9w#uVG$f(h'
     '!`&2PzyV+ySE^iTkm+%i$%>_e9=dpcH@OLcNYgI20c{zjj7(ZH|1}7k}v$7DP6$(m%|@MA(Z_9<9I7S!E+7FEBd}GqD=P3uu'
     'TOaZm-2)hqP_i<7v<`JC*xR2gmjC)X*Zi{eFot9N`M+TcwzjwIU59Jt7YoP)3ZG-kxe7=UMeQOnUQns7az=ik~IrSz%KM-#k'
     ')=JA-jm=0@PS6`r;GqEzuMNe(@JwM5*oabjXLVu#8YD9UaV^gj6vPc-a{J^_0$hFYOzi_=$xfr%7W88_UdY>izx{qlkx<)fD'
     ';>-L&n<B5?^O?966Vx%*;fS7dZhy(idK4*Qi<YuJKVU8&bIBOMGM>Pi9?z;C$BKSi=dc!iq7_&1ZT_RZQB)uLSloy?dXL5Zj'
     'L&K$GAgM%vkVjB0Vnf@D(VT9)m_!nc)zalXyM<vTF;{`&c(Yfpe<2C`{NHi%e8FGFIdX2__UUyT};=txEP-}kG99}dWrdv*~'
     '|48>$)ml)>KdDbtXlAc4q?T)L@*@^DgGk*odq7G=J5OD5kf4Fk0g!EY`m)%GB73F&?6y&_xxZCUdZ_-$hF;^5S^xjlSteoWk'
     '3xtg9-o2dbl6s-Zc4MdS4YI;d(?XEt{AH|Xw9&`fK+Fc5ou%SSN8b<o7Wa)q)uKMp8$Jc#*f8=G-iuQ{JTVgoMccBPG*F->h'
     '^11{nd6^TRcfq^k0?&EJyM<r%tYb|pgY-bA9i?`7fXX7*ftXEkY>0LXL>sQZ4VjkhDi1-(SHPi=i-Fw|vwW2Dsu&uvBLoN2o'
     '_{V=>sGia+SJy+;)-}!GO(sJD_F!VC(kL9mr>g8>tnT5g?GY^Jk*wrVtme_I<uNSlu`CwH-5mpBeB8k|UWgPt$E-NWr!Xl7M'
     '=zXoff&m29>UTd%o=`2S1=4&^;lim)OGQu=DLFJtBS5@E}!6KZ*~urj@rz{Hd^5{*uj))7%!tfvc*o7L|V6q1UkShILqK%{N'
     'zy6cn&R)E_Q1Po3nSU!fAZ05^=@_{4r<icBG0uDuWEJ8;Nv?*>Ii-I0e5up;||F7s4iGh*o$9P2xZP;%Oj{b4@sQ`>wZRuxq'
     '2S`!b=2L~k5%zIazBu>$R5f$qkU_{fE{JHFQ&ERNLPpzoQFNpO|ZIMFYtB3ii<6M0zl#cAh?_jDdZky>;ImZY&0qupP>p^vI'
     'ZU8ZJzZEyzc;Vn#wTpEu{deSBQIa_lLpW%1<(#PXo%u<(FhI4w;dHogV>S|<;eaeeWUZ(F@jQ;~-EL8g'
    ),
)



# END PRODUCTION
def psl_probes(full=True):
    p = 11
    a,b = (1,1,0,1),(1,0,1,1)
    psl_require(psl_mul(p,a,psl_inv(p,a))==(1,0,0,1), 'inverse witness')
    psl_require(psl_mul(p,a,b)==psl_can(p,(2,1,1,1)), 'matrix product witness')
    complete = ((1,2,3),(0,2,3),(0,1,3),(0,1,2))
    psl_require(not psl_cycle(complete,(0,1,0,3)), 'reject repeated walk')
    cases = PSL_CASES if full else PSL_CASES[:1]
    seen = set()
    results = []
    for p,seeds,ref,code in cases:
        graph,order,inv = psl_graph(p,seeds)
        n = len(graph)
        psl_require((n,order,inv)=={11:(330,660,55),13:(546,1092,91),17:(1224,2448,153)}[p], 'stage sizes')
        psl_require(all(len(r)==3 for r in graph) and n%2==0, 'cubic even')
        psl_require(psl_stab_upper(graph)==2 and order==2*n, 'full aut exact')
        sig = psl_signature(graph)
        psl_require(sig==ref and (p,sig) not in seen, 'noniso witness')
        seen.add((p,sig))
        cycle = psl_decode(code)
        psl_require(psl_cycle(graph,cycle), 'HC witness')
        psl_require(not psl_cycle(graph,cycle[:-1]), 'reject short cycle')
        psl_require(not psl_cycle(graph,cycle[:-1]+cycle[:1]), 'reject repeated vertex')
        bad = list(range(n))
        psl_require(not psl_cycle(graph,bad), 'reject nonedges')
        results.append((p,n,order,inv,seeds,sig[-1]))
    return tuple(results)


psl_mutations = [
    ('psl.canonical.sign','tuple((-x) % p for x in a)','tuple((x) % p for x in a)'),
    ('psl.det.solution','(1+b*c)*pow(a,-1,p)%p','(1-b*c)*pow(a,-1,p)%p'),
    ('psl.product.entry','(x*u+y*s)%p','(x*u-y*s)%p'),
    ('psl.inverse.entry','(w, -y%p, -z%p, x)','(w, y%p, -z%p, x)'),
    ('psl.coset.side','return min(x, psl_mul(p,x,h))','return min(x, psl_mul(p,h,x))'),
    ('psl.orbit.multiply','q(psl_mul(p,x,reps[j]))','q(psl_mul(p,reps[j],x))'),
    ('psl.conjugate.inverse','psl_mul(p,psl_mul(p,x,h),psl_inv(p,x))','psl_mul(p,psl_mul(p,x,h),x)'),
    ('psl.refine.root','c[0] = 1','c[0] = 0'),
    ('psl.refine.neighbors','tuple(sorted(c[j] for j in graph[i]))','tuple(sorted(c[j] for j in ()))'),
    ('psl.refine.factor','bound *= len(part)','bound += len(part)'),
    ('psl.signature.start','x[0] = 1','x[1] = 1'),
    ('psl.signature.step','sum(x[j] for j in r)','sum(x[j] for j in r)+1'),
    ('psl.cycle.length','len(order)==n and len(set(order))==n','len(order)==n'),
    ('psl.cycle.edge','and all(order[(i+1)%n] in graph[order[i]] for i in range(n))','and True'),
]


def pal_probes():
    need(all(allowed(i) for i in (13,17,29,41,73)), 'admission')
    need(not any(allowed(i) for i in (5,9,21,25,49,121)), 'composite and small')
    need(square_set(13)=={1,3,4,9,10,12}, 'exact residues')
    for p in (13,17):
        sq = square_set(p)
        pairs = [(x,y) for x in range(p+1) for y in range(p+1) if x!=y]
        vertices = [idx(p,x,y) for x,y in pairs]
        need(vertices==list(range(p*(p+1))), 'ordered flags')
        need([flags(p,v) for v in vertices]==pairs,'inverse ordering')
        for x,y in pairs:
            t = chart(p,x,y)
            need(unchart(p,x,t)==y and (x==p or y==p or (y-x)*t%p==p-1),'projective chart')
        ad = [set() for v in vertices]
        for i in vertices:
            x,y = pairs[i]
            ad[i].add(idx(p,y,x))
            for w in range(p+1):
                if w==x or w==y:
                    continue
                if x==p:
                    z = y-w
                elif y==p:
                    z = w-x
                elif w==p:
                    z = x-y
                else:
                    z = (y-w)*(y-x)*(w-x)
                if z%p in sq:
                    ad[i].add(idx(p,x,w))
        need(all(len(r)==(p+1)//2 for r in ad),'valency')
        need(all(edge(p,sq,i,j)==(j in ad[i]) for i in vertices for j in vertices),'coordinate-free edge')
        for i,j in ((i,j) for i in vertices for j in ad[i]):
            x,y = pairs[i]
            got = len(ad[i]&ad[j])
            need(got == (0 if pairs[j]==(y,x) else (p-5)//4), 'triangle locator')
        for mat in ((1,1,0,1),(0,p-1,1,0)):
            perm = [idx(p,mob(p,mat,x),mob(p,mat,y)) for x,y in pairs]
            need(sorted(perm)==vertices and all(perm[j] in ad[perm[i]] for i in vertices for j in ad[i]),'PSL action')
        need(mob(p,(1,1,0,1),1)==2 and mob(p,(0,p-1,1,0),0)==p,'generators')
        for d in range(1,p):
            v = rot_search(p,sq,d)
            if v is None:
                need(d not in (1,2,p-1,p-2),'canonical difference not found')
            else:
                need(v[0]==0 and v[-1]==d and set(v)==set(range(p)),'port path')
                need(all((b-a)%p in sq for a,b in zip(v,v[1:])),'port adjacency')
        base = base_order(p,2,3)
        need(base[0:3]==[p,2,5] and len(set(base))==p+1,'affine order')
        w = itinerary(p,base)
        need(w is not None and validate(p,w), 'Hamilton circuit')
        need(set(w)==set(vertices) and all(w[(j+1)%len(w)] in ad[v] for j,v in enumerate(w)), 'independent edge replay')
        for i,x in enumerate(base):
            need(flags(p,w[i*p])==(x,base[i-1]) and flags(p,w[(i+1)*p-1])==(x,base[(i+1)%len(base)]),'ports')
        canon = ring_norm(w)
        need(canon[0]==0 and canon[1]<canon[-1] and ring_norm(list(reversed(w)))==canon,'dihedral canon')
        need(not validate(p,w[:-1]) and not validate(p,[w[0]]*len(w)),'length and dup')
        bad = list(w)
        bad[2],bad[p+2] = bad[p+2],bad[2]
        need(not validate(p,bad),'reject malformed')
        inv = [0]+[pow(i,-1,p) for i in range(1,p)]
        rs = [i in sq for i in range(p)]
        need(edge_tally(w,p,inv,rs)==0 and edge_tally(bad,p,inv,rs)>0,'independent compiled kernel')
        # Dedicated adjacent and nonadjacent pairs catch a one-coordinate-only seam.
        for i,j in ((idx(p,1,2),idx(p,2,0)),(idx(p,1,2),idx(p,3,1)),(idx(p,1,2),idx(p,2,1))):
            need(edge_tally([i,j],p,inv,rs)==(0 if j in ad[i] else 2),'seam kernel')
    need(rotate([0,1,2,3,4],1)==[0,1,4,3,2],'rotation')
    q=137
    squares=square_set(q)
    line=list(range(q))
    for a in (0,64,128):
        word=candidate_word(line,73,q,squares,a)
        got=[]
        while word:
            lo=word & -word
            got.append(first_pivot(lo,a))
            word ^= lo
        exp=[j for j in range(a,min(a+64,q-2)) if (73-j)%q in squares and j+1 not in squares]
        need(got==exp,'pivot mask/block')
    need(orbit_code([()],0) is None,'no enumeration on zero budget')
    v0=idx(13,0,1)
    v1=idx(13,1,0)
    need(not validate(13,[v0,v1]*91),'repeated legal walk')
    c = list(fibre_clauses(5,{1,4},4))
    ok = {5*i+i+1 for i in range(5)}
    need(c[-2:]==[[1],[25]] and [-1,-2] in c and [-1,-6] in c and [-1,7,10] in c,'SAT structure')
    need(all(any((abs(v) in ok)==(v>0) for v in row) for row in c),'SAT replay')
    for m in (3,4,5,8):
        need(dihmul(m,1,2)==2*(m-1)+1 and dihmul(m,2,1)==3,'noncommute')
        ad = dcover(m)
        s = dswitch(m,4)
        need(len(ad)==8*m and all(s[i]<=ad[i] and len(s[i])==2 for i in range(len(ad))),'switch edges')
        need(ncomponents(s)==1 and ncomponents([{1},{0},{3},{2}])==2,'component count')
        r = tree_switch(m)
        need(len(r)==8*m and all(len(x)==2 for x in r) and ncomponents(r)==1,'tree switch')
        for i,row in enumerate(r):
            g,u = divmod(i,4)
            for j in row:
                h,v = divmod(j,4)
                if v==(u+1)%4:
                    volt = ([0,2,2*(m-1)] if u<2 else ([0,1] if u==2 else [0]))
                    need(h in [dihmul(m,g,a) for a in volt], 'lift edge')
                else:
                    need(u==(v+1)%4,'lift adjacency')
    tetra = [(1,2,3),(0,2,3),(0,1,3),(0,1,2)]
    val = orbit_code(tetra,64)
    need(val==tuple(tuple(i for i in range(4) if i!=j) for j in range(4)) and orbit_code(tetra,0) is None,'canon budget')
    path = sparse_hunt(tetra,16,1,True)
    need(path is not None and len(path)==4 and set(path)==set(range(4)) and sparse_hunt(tetra,0,1,True) is None,'hunt bound')
    bare = [(1,),(0,2),(1,3),(2,)]
    need(sparse_hunt(bare,12,0,True) is None and sparse_hunt(bare,12,0,False)==[0,1,2,3], 'cycle vs path')


MUT = [
    ('prime','isqrt(p) + 1','isqrt(p)'),
    ('admit','p >= 13 and p % 4','p >= 5 and p % 4'),
    ('residues','(p+1)//2))','(p-1)//2))'),
    ('chart.sign','return -pow((y-x)','return pow((y-x)'),
    ('chart.infinity','if y == p:\n        return 0','if y == p:\n        return 1'),
    ('unchart.sign','(x-pow(z','(x+pow(z'),
    ('unchart.infinity','if not z:\n        return p','if not z:\n        return 0'),
    ('index','int(y > x)','int(y < x)'),
    ('flag','int(r >= x)','int(r > x)'),
    ('edge.fibre','chart(p, x, y)-chart(p, x, w)','chart(p, x, y)+chart(p, x, w)'),
    ('edge.seam','x == w and y == z','x == w or y == z'),
    ('mobius','(a*x+b,c*x+d)','(a*x-b,c*x+d)'),
    ('rotate','path[j+1:][::-1]','path[j+1:]'),
    ('word.offset','1 << (j-base)','1 << (j-base+1)'),
    ('word.pivot','base + low.bit_length()-1','base + low.bit_length()'),
    ('ports.direction','(-sink*i) % p','(sink*i) % p'),
    ('ports.scale','pow(path[-1],-1,p)','pow(path[-1],1,p)'),
    ('project.step','(shift + step*i) % p','(shift - step*i) % p'),
    ('project.pred','chart(p,x,order[i-1])','chart(p,x,order[i])'),
    ('project.port','(a+k)%p','(b+k)%p'),
    ('canon.start','path.index(min(path))','path.index(max(path))'),
    ('canon.flip','w[1] < w[-1]','w[1] > w[-1]'),
    ('witness.mark','seen[i] |= bit','seen[i] |= 0'),
    ('witness.link','not edge(p,sq,prev,v)','False'),
    ('group.law','(-b if e else b)','(b if e else -b)'),
    ('group.sign','(e ^ f)','(e & f)'),
    ('voltage.seam','vals.append(1)','vals.append(2)'),
    ('voltage.wrap','[2 if i==l-1 else 0]','[0 if i==l-1 else 2]'),
    ('switch.cross','[(a,d),(c,b)]:\n        two','[(a,c),(d,b)]:\n        two'),
    ('switch.erase','two[b].remove(a)','two[b].discard(b)'),
    ('tree.label','1 if col==2 else 2','2 if col==2 else 1'),
    ('tree.colors','2 if j==m-1 else (j % 2)','2 if j==m-1 else 0'),
    ('components','left.intersection(ad[v])','left.intersection(())'),
    ('components.count','n += 1\n    return n','n += 2\n    return n'),
    ('clause.atmost','yield [-a,-b]','yield [a,b]'),
    ('clause.edge','(j+k)%p) for k in sorted(sq)','(j*k)%p) for k in sorted(sq)'),
    ('clause.end','yield [lit(p-1,d)]','yield [lit(p-1,0)]'),
    ('jit.fibre','squares[(h-j)%g]==0','squares[(h+j)%g]==0'),
    ('jit.seam','int(x!=t or y!=z)','int(x!=t and y!=z)'),
    ('graphcanon.limit','if budget < 0:','if budget < -1:'),
    ('graphcanon.order','key=c.__getitem__','key=lambda i:i'),
    ('search.full','len(path)==n and (not closed','len(path)==n-1 and (not closed'),
    ('search.end','not closed or 0 in graph[last]','not closed or 0 not in graph[last]'),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    import ast
    import hashlib
    from pathlib import Path
    raw = Path(__file__).read_bytes()
    src = raw.decode('utf-8')
    need(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and max(map(len,raw.splitlines()))<=240,'source hygiene')
    for x in ast.walk(ast.parse(src,feature_version=(3,9))):
        need(not isinstance(x,ast.Assert),'no assert')
        need(not (isinstance(x,ast.Constant) and isinstance(x.value,(float,complex))),'number hygiene')
        need(type(x).__name__!='Match','syntax hygiene')
    pal_probes()
    rows = psl_probes(True)
    core = src.split('# END PRODUCTION')[0]
    tests = src[src.index('def psl_probes('):src.index('psl_mutations =')]
    tests += src[src.index('def pal_probes('):src.index('MUT = [')]
    labels = []
    for label,old,new in MUT + psl_mutations:
        need(core.count(old)==1,'nonunique anchor '+label)
        sc = {'__name__':'mutant'}
        exec(compile(core.replace(old,new)+tests,'<'+label+'>','exec'),sc)
        try:
            if label.startswith('psl.'):
                sc['psl_probes'](False)
            else:
                sc['pal_probes']()
        except sc['Failure']:
            labels.append(label)
            continue
        raise Failure('surviving mutant: '+label)
    print('Paley ports: exact finite independent graph, endpoint, involution and switch probes PASS')
    for p,n,o,i,s,m in rows:
        print('PSL2 p=%d n=%d Aut=%d involutions=%d seeds=%s walk16=%d HC' % (p,n,o,i,s,m))
    print('strict production mutations rejected:',len(labels))
    print('No general Lovasz solution or native Windows measurement is asserted.')


if __name__ == '__main__':
    main()
