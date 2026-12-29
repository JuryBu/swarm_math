"""Independent integral affine and quadratic-form checks; no network, author data or packages."""
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter, deque
from functools import lru_cache
from math import prod
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def ck(v, message):
    if not v:
        raise Disagreement(message)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def tr(a):
    return sum(r[i] for i, r in enumerate(a))


def trans(a):
    return tuple(zip(*a))


def mat(a):
    return tuple(map(tuple, a))


def scale(a, c):
    return mat([[c * v for v in row] for row in a])


@lru_cache(maxsize=5000)
def sparse(a):
    return tuple(tuple((i, x) for i, x in enumerate(row) if x) for row in a)


def mul(a, b):
    out = []
    for terms in sparse(a):
        if len(terms) == 1:
            k, v = terms[0]
            out.append(b[k] if v == 1 else tuple(v * x for x in b[k]))
        elif terms:
            row = [0] * len(b[0])
            for k, v in terms:
                for j, x in sparse(b)[k]:
                    row[j] += v * x
            out.append(tuple(row))
        else:
            out.append((0,) * len(b[0]))
    return tuple(out)


def act(a, x):
    return tuple(sum(v * x[k] for k, v in row) for row in sparse(a))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def mp(a, b):
    return mat([[x % 3 for x in row] for row in mul(a, b)])


def bl(parts):
    n = sum(map(len, parts))
    rows = [[0] * n for _ in range(n)]
    i = 0
    for a in parts:
        for k, r in enumerate(a):
            rows[i+k][i:i+len(a)] = r
        i += len(a)
    return mat(rows)


def sgn(a):
    # Fraction-free determinant, also for non-monomial lattice coordinates.
    b = [list(r) for r in a]
    sign = prev = 1
    for i in range(len(b)-1):
        k = next((k for k in range(i, len(b)) if b[k][i]), None)
        if k is None:
            return 0
        if k != i:
            b[k], b[i] = b[i], b[k]
            sign *= -1
        v = b[i][i]
        for k in range(i+1, len(b)):
            w = b[k][i]
            for j in range(i+1, len(b)):
                b[k][j] = (v * b[k][j] - w * b[i][j]) // prev
        prev = v
    return sign * b[-1][-1]


def signed(p):
    return trans(mat([[((b > 0) - (b < 0)) * (j+1 == abs(b)) for j in range(len(p))] for b in p]))


DEN = 12


def ident(n):
    return eye(n), (0,) * n


def compose(f, g):
    a, x = f
    b, y = g
    return mul(a, b), tuple(v % DEN for v in add(x, act(a, y)))


def power(f, m):
    v = ident(len(f[1]))
    for _ in range(m):
        v = compose(v, f)
    return v


def closure(start, gens, op, limit):
    seen = {start}
    todo = deque([start])
    while todo:
        v = todo.popleft()
        for g in gens:
            w = op(g, v)
            if w not in seen:
                seen.add(w)
                ck(len(seen) <= limit, "closure bound")
                todo.append(w)
    return seen


def fixed(f):
    # Unimodular row reduction: transformed zero rows are the complete integral annihilator.
    a, t = f
    n = len(t)
    b = [[int(i == j) - a[i][j] for j in range(n)] + [t[i]] for i in range(n)]
    r = 0
    for j in range(n):
        k = next((k for k in range(r, n) if b[k][j]), None)
        if k is None:
            continue
        b[r], b[k] = b[k], b[r]
        for k in range(r+1, n):
            while b[k][j]:
                d = b[r][j] // b[k][j]
                b[r], b[k] = b[k], [v - d*w for v, w in zip(b[r], b[k])]
        r += 1
    return all(row[-1] % DEN == 0 for row in b[r:])


def det_counts(group):
    return Counter(sgn(a) for a, _ in group)


def symdim(mats):
    total = sum(tr(a)**2 + tr(mul(a, a)) for a in mats)
    d, r = divmod(total, 2 * len(mats))
    ck(r == 0, "character integrality")
    return d


def invariant(g, q):
    return mul(trans(g), mul(q, g)) == q


def check_group(group, order, pos):
    mats = {a for a, _ in group}
    ck(len(group) == len(mats) == order, "affine group and linear image")
    ck(det_counts(group) == Counter({1:pos, -1:order-pos}) if pos != order else
       det_counts(group) == Counter({1:order}), "determinant distribution")
    ck(sum(fixed(f) for f in group) == 1, "fixed point count")
    return mats


def size8():
    table = (
        ((3,4,2,1),(0,0,0,0),(1,-4,-3,2),(3,3,1,3)),
        ((1,-2,3,4),(0,0,0,2),(2,1,-4,-3),(2,2,0,0)),
        ((1,2,3,-4),(2,0,0,0),(-4,3,2,-1),(0,2,2,0)),
        ((-1,2,3,4),(0,0,2,0),(-2,-1,4,3),(2,2,0,0)),
        ((1,2,-3,4),(0,2,0,0),(4,-3,-2,1),(2,0,0,2)),
    )
    els = [(bl((signed(p), signed(q))), tuple(3*v for v in x+y)) for p, x, q, y in table]
    r, *aa = els
    unit = ident(8)
    ck(power(r, 4) == unit, "rotation")
    for i, a in enumerate(aa):
        ck(compose(r, a) == compose(aa[(i+1) % 4], r), "rotated flip")
        ck(power(a, 2) == unit, "square flip")
        ck(all(compose(a,b) == compose(b,a) for b in aa), "commuting flips")
    group = closure(unit, [r, aa[0]], compose, 64)
    reps = []
    for mask in (1,3,5,7,15):
        f = unit
        for i in range(4):
            if mask & (1 << i):
                f = compose(f, aa[i])
        reps.append(f)
    reps.append(power(r, 2))
    classes = []
    for f, axis, size in zip(reps, (3,0,2,2,4,4), (4,4,2,4,1,4)):
        ck(f[0][axis] == eye(8)[axis] and f[1][axis] == 6, "listed half shift")
        conjugates = {compose(compose(g, f), power(g, 7)) for g in group}
        ck(len(conjugates) == size, "involution class")
        classes.extend(conjugates)
    ck(set(classes) == {g for g in group if g != unit and power(g, 2) == unit}, "involution coverage")
    mats = check_group(group, 64, 32)
    ck(sgn(aa[0][0]) == -1 and symdim(mats) == 2, "eight character")
    for i in range(2):
        q = bl(tuple(scale(eye(4), int(i == j)) for j in range(2)))
        ck(all(invariant(g[0], q) for g in els), "eight basis")
    return "8: order=64 orient=32 fixed(nonidentity)=0 involutions=19 invariant=2"


J = ((0,2),(1,0))
U = ((1,1),(0,1))
R = ((0,-1),(1,-1))
TAU = ((1,-1),(0,-1))
B = ((2,-1),(-1,2))
MU = (4,-4)
VV = (4,0)
S = signed((1,-2,-3))
C = signed((2,3,1))
D = ((1,0,0),(0,1,0),(-1,-1,2))
SC = (6,0,6)
Z3 = (0,0,0)
I2 = eye(2)
I3 = eye(3)


def local9():
    xx = I2, tuple(x % DEN for x in MU)
    yy = R, (0,0)
    uu = I2, VV
    zz = TAU, (0,0)
    ck(compose(xx, yy) == compose(yy, xx), "xy relation")
    ck(compose(uu, zz) == compose(zz, uu), "uz relation")
    ck(compose(uu, yy) == compose(compose(xx, yy), uu), "shear relation")
    ck(compose(zz, xx) == compose(power(xx, 2), zz), "sign translation")
    ck(compose(zz, yy) == compose(power(yy, 2), zz), "sign rotation")
    ck(all(power(v, n) == ident(2) for v,n in [(xx,3),(yy,3),(uu,3),(zz,2)]), "local orders")
    ck(invariant(R, B) and invariant(TAU, B), "Eisenstein form")


def dinv(v):
    a, b, c = v
    ck((a+b+c) % 2 == 0, "D3 membership")
    return (a, b, (a+b+c) // 2)


def dmat(a):
    return trans(tuple(dinv(act(a, v)) for v in trans(D)))


def inv2(a):
    (x,y),(z,w) = a
    return ((w, -y % 3),(-z % 3, x))


def geo(gens):
    # Parallel Cayley walks certify J,U -> s,u on the D3 lattice (not just abstract isomorphism).
    pair = [(J, gens[0]), (U, gens[1])]
    def times(x, y):
        return mp(x[0], y[0]), compose(x[1], y[1])
    group = closure((I2, ident(3)), pair, times, 24)
    return dict(group)


def cosets():
    sl = closure(I2, (J, U), mp, 24)
    ck(len(sl) == 24, "SL two")
    stab = {g for g in sl if g[1][0] == 0}
    reps = [I2]
    for g in sorted(sl):
        if all(mp(inv2(r), g) not in stab for r in reps):
            reps.append(g)
    ck(len(reps) == 4 and len(stab) == 6, "coset index")
    return sl, reps


def src9(x, d):
    e = int(d[0][0] == 2)
    j = (d[0][0] * d[0][1]) % 3
    drift = I2, tuple((x[0]*m) % DEN for m in MU)
    rot = power((R,(0,0)), x[1] % 3)
    flip = power((TAU,(0,0)), e)
    shift = I2, tuple(j*v for v in VV)
    return compose(compose(drift, rot), compose(flip, shift))


def induced(reps, a, p, kind, cub):
    n = 1 if kind == "W" else 2
    matout = [[0]*(4*n) for _ in range(4*n)]
    tout = [0]*(4*n)
    for i, ri in enumerate(reps):
        ar = mp(a, ri)
        j = next(j for j,r in enumerate(reps) if mp(inv2(r),ar)[1][0] == 0)
        inv = inv2(reps[j])
        d = mp(inv, ar)
        e = int(d[0][0] == 2)
        k = d[0][0] * d[0][1] % 3
        if kind == "nine":
            m, y = src9(act(inv, p), d)
        elif kind == "E":
            x = act(cub[inv][0], p)
            m = power((R,(0,0)), sum(x) % 3)[0]
            y = tuple(k * v % DEN for v in MU)
        else:
            m, y = ((1-2*e,),), (0,)
        for b in range(n):
            matout[n*j+b][n*i:n*(i+1)] = m[b]
            tout[n*j+b] = y[b]
    return mat(matout), tuple(tout)


def glued(components):
    return bl([f[0] for f in components]), sum((f[1] for f in components), ())


def size9():
    local9()
    sl, reps = cosets()
    gens = []
    for p, a, k in [((1,0),I2,0),((0,1),I2,0),((0,0),J,1)]:
        gens.append(glued([induced(reps, a, p, "nine", None), (((1,),),(3*k,))]))
    group = closure(ident(9), gens, compose, 36)
    mats = check_group(group, 36, 36)
    ck(symdim(mats) == 3, "nine dimension")
    move = [next(j for j,r in enumerate(reps) if mp(inv2(r),mp(J,t))[1][0] == 0) for t in reps]
    orbits = {tuple(sorted((i,move[i]))) for i in range(4)}
    ck(len(orbits) == 2, "two line orbits")
    forms = [bl([scale(B,int(i in o)) for i in range(4)] + [((0,),)]) for o in orbits]
    forms.append(bl([scale(eye(8),0),((1,),)]))
    ck(all(invariant(f[0],q) for q in forms for f in gens), "nine basis")
    return "9: order=36 orient=36 fixed(nonidentity)=0 invariant=3"


def orbit_comm(ws):
    # Signed permutations: transport elementary matrix entries to get a Frobenius-orthogonal basis.
    pairs = set(it.product(range(4), repeat=2))
    basis = []
    while pairs:
        i, j = min(pairs)
        vals = {}
        conflict = False
        for w in ws:
            ci = [row[i] for row in w]
            cj = [row[j] for row in w]
            a = next(k for k in range(4) if ci[k])
            b = next(k for k in range(4) if cj[k])
            sign = ci[a] * cj[b]
            if vals.setdefault((a,b), sign) != sign:
                conflict = True
        pairs.difference_update(vals)
        if not conflict:
            basis.append(mat([[vals.get((a,b),0) for b in range(4)] for a in range(4)]))
    return basis


def prep():
    sl, reps = cosets()
    cub = geo([(S,SC),(C,Z3)])
    dc = geo([(dmat(S),dinv(SC)),(dmat(C),Z3)])
    ck(len(set(cub.values())) == 12 and len(set(dc.values())) == len(sl) == 24, "tetrahedral covers")
    zz = mp(J,J)
    ck(dc[zz] == (I3,(0,0,6)) and cub[zz] == ident(3), "cover center")
    q = [dc[J]]
    for _ in range(2):
        q.append(compose(compose(dc[U],q[-1]),power(dc[U],2)))
    ck(compose(q[0],q[1]) == q[2], "third quaternion unit")
    ck(all(power(x,2) == dc[zz] for x in q), "quaternion squares")
    ck(compose(q[0],q[1]) == compose(dc[zz],compose(q[1],q[0])), "quaternion commutator")
    ck(len(closure(ident(3),q,compose,8)) == 8, "quaternion subgroup")
    for p in it.product(range(3),repeat=3):
        shift = tuple(8*x for x in p)
        ck(all((v % DEN == 0) for v in dinv(shift)) == (not any(p)), "P torsion in D3")
        for i in range(3):
            qv = tuple(v+24*(i == j) for j,v in enumerate(shift))
            ck(tuple(v % DEN for v in dinv(qv)) == tuple(v % DEN for v in dinv(shift)), "lift independence")
    return reps, cub, dc


def family(double):
    reps, cub, dc = prep()
    p0 = (0,0,0)
    gens = []
    for p,a in [(t,I2) for t in I3] + [(p0,J),(p0,U)]:
        if double:
            geom = compose((I3,dinv(tuple(8*x for x in p))),dc[a])
        else:
            geom = compose((I3,tuple(4*x for x in p)),cub[a])
        components = [geom, induced(reps,a,p,"E",cub)]
        if double:
            components.append(induced(reps,a,p,"W",cub))
        gens.append(glued(components))
    order = 648 if double else 324
    n = 15 if double else 11
    group = closure(ident(n),gens,compose,order)
    mats = check_group(group,order,order)
    rank = 3 if double else 2
    ck(symdim(mats) == rank, "base symmetric dimension")
    t3 = mul(trans(D),D) if double else I3
    summands = [t3,bl([B]*4)] + ([eye(4)] if double else [])
    for i in range(rank):
        q = bl([scale(t,int(j == i)) for j,t in enumerate(summands)])
        ck(all(invariant(g[0],q) for g in gens), "family diagonal basis")
    n3outside = 0
    norms = set()
    for a in cub.values():
        norms.add(act(a[0],(1,1,1)))
    ck(len(norms) == 4, "normal orbit")
    for p in it.product(range(3),repeat=3):
        if any(p):
            ck(any(sum(v*w for v,w in zip(p,x)) % 3 for x in norms), "P linear kernel")
    u2 = mp(U,U)
    for a,v in cub.items():
        if a == I2 or mp(mp(a,a),a) != I2:
            continue
        for p in it.product(range(3),repeat=3):
            x = act(v[0],p)
            norm = add(p,add(x,act(v[0],x)))
            if any(z % 3 for z in norm):
                continue
            e, y = induced(reps,a,p,"E",cub)
            witness = any(e[j] == eye(8)[j] and y[j] % DEN for j in range(8))
            ck(witness, "outside order-three witness")
            if a in (U,u2):
                ck(sum(p) % 3 == 0, "order-three trace")
            n3outside += 1
    ck(n3outside == 72, "outside order-three count")
    if not double:
        return "11: order=324 orient=324 fixed(nonidentity)=0 invariant=2 order-three-outside=72"
    wmats = {mat([r[11:] for r in a[11:]]) for a in mats}
    wb = orbit_comm(wmats)
    ck(len(wb) == 2 and wb[0] == eye(4), "commutant dimension")
    v = wb[1]
    ck(trans(v) == scale(v,-1) and mul(v,v) == scale(eye(4),-3), "commutant imaginary axis")
    ck(all(mul(w,v) == mul(v,w) for w in wmats), "commuting skew form")
    dims = []
    for k in range(1,6):
        # Membership and fixed points project to the already free, faithful 15D quotient;
        # linear and affine images in full dimension are actually built, not counted by assumption.
        full = set()
        trace_sum = 0
        positive = 0
        witness_count = 0
        for a, t in group:
            w = mat([r[11:] for r in a[11:]])
            b = bl([a]+[w]*(k-1))
            shift = t+(0,)*(4*(k-1))
            full.add((b,shift))
            trace_sum += tr(b)**2 + sum(x * b[j][i] for i,row in enumerate(b) for j,x in enumerate(row) if x)
            positive += sgn(a)*sgn(w)**(k-1) == 1
            witness_count += not fixed((a,t))
        ck(len(full) == len({a for a,_ in full}) == positive == 648, "lifted groups")
        ck(witness_count == 647, "projected fixed point witnesses")
        dim,rem = divmod(trace_sum,2*len(full))
        ck(rem == 0 and dim == 2+k*k, "repeated invariant dimension")
        dims.append(dim)
        # Build the entire rational, Frobenius-orthogonal basis including both cross-block forms.
        offs = [11+4*j for j in range(k)]
        excludes = lambda s: scale(s,0)
        base = [bl([t3,excludes(summands[1])]+[excludes(eye(4))]*k)]
        base.append(bl([excludes(t3),summands[1]]+[excludes(eye(4))]*k))
        for i in range(k):
            base.append(bl([excludes(t3),excludes(summands[1])]+[scale(eye(4),int(i==j)) for j in range(k)]))
            for j in range(i):
                for coeff in wb:
                    size = 11+4*k
                    b = [[0]*size for _ in range(size)]
                    for l,m in it.product(range(4),repeat=2):
                        b[offs[i]+l][offs[j]+m] = b[offs[j]+m][offs[i]+l] = coeff[l][m]
                    base.append(mat(b))
        extgens = [bl([g]+[mat([r[11:] for r in g[11:]])]*(k-1)) for g,_ in gens]
        ck(len(base) == dim and all(invariant(g,t) for g in extgens for t in base), "all repeated bases")
        ck(all(not sum(x*z for r,s in zip(t,u) for x,z in zip(r,s)) for t,u in it.combinations(base,2)),
           "basis pairwise orthogonal")
    return ("15,19,23,27,31: each order=648 orient=648 fixed(nonidentity)=0 invariant="
            + ",".join(map(str,dims)) + " order-three-outside=72")


def split(x,p):
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return v,x


def hil(a,b,p):
    r,u = split(a,p)
    s,v = split(b,p)
    if p == 2:
        e = ((u-1)//2)*((v-1)//2) + r*((v*v-1)//8) + s*((u*u-1)//8)
    else:
        e = r*s*((p-1)//2)
        e += s*int(pow(u%p,(p-1)//2,p) != 1) + r*int(pow(v%p,(p-1)//2,p) != 1)
    return -1 if e % 2 else 1


def has(diag,p):
    return prod(hil(a,b,p) for a,b in it.combinations(diag,2))


def phi(diag,p):
    return has(diag,p)*hil(prod(diag),-1,p)


def four(t):
    a,b,c,d = t
    return ((a,-b,-c,-d),(b,a,-d,c),(c,d,a,-b),(d,-c,b,a))


def squares():
    ck(sgn(B) == 3, "Eisenstein determinant")
    diagonal = ((1,1),(0,2))
    ck(mul(trans(diagonal),mul(B,diagonal)) == ((2,0),(0,6)), "rational congruence B")
    for p in (2,3,5,7,11,13,17,19):
        ck(has([2,6]*2,p) == hil(3,-1,p), "double form")
        ck(has([2,6]*4,p) == 1, "four forms")
        for a in (2,3,5,7,13,30):
            ck(has([2*a,6*a]*2,p) == has([2,6]*2,p), "rank four scaling")
            ck(has([2*a,6*a]*4,p) == 1 and has([a]*4,p) == 1, "universal norm")
            for rank in (2,4,6,8):
                before = list(range(1,rank+1))
                cc = (-1)**(rank//2)*prod(before)
                ck(has([a*v for v in before],p) == has(before,p)*hil(a,cc,p), "even scaling")
    for t in it.product(range(-2,3),repeat=4):
        norm = sum(x*x for x in t)
        ck(mul(trans(four(t)),four(t)) == scale(eye(4),norm), "four square identity")
    ck(phi([3],3) == -1 and phi([1],3) == 1, "odd introductory counterexample")
    ck(has([3,3],3) == -1 and has([1,1],3) == 1, "even introductory counterexample")
    for i,j in ((1,1),(1,3),(3,3)):
        def form(a,b):
            return [a]*i + [b]*j + [1]*(7-i-j)
        ck(prod(phi(form(a,b),3) for a,b in [(1,1),(1,2),(3,1),(3,2)]) == -1, "mixed difference")
    return "Hasse tests, scaling counterexamples, norm identity: passed"


def partition(n,lo=1):
    if n == 0:
        yield ()
    for v in range(lo,n+1):
        for t in partition(n-v,v):
            yield (v,)+t


def structural():
    odd = [t for t in partition(7) if len(t)>1 and sum(x%2 for x in t)==1 and all(x%4 != 2 for x in t)]
    even = [t for t in partition(8) if len(t)>1 and all(x%4 == 0 for x in t)]
    ck(odd == [(3,4)] and even == [(4,4)], "partitions")
    gl = prod(625-5**i for i in range(4))
    ck(split(gl,3)[0] == 2 and 9-3 > 4, "torsion bounds")
    ck(len(closure(I3,[S,C],mul,12)) == 12, "tetrahedral signs")
    for x in it.product(range(3), repeat=3):
        if not any(x):
            continue
        orbit = {tuple(z%3 for z in act(a,x)) for a in closure(I3,[S,C],mul,12)}
        span = {Z3}
        for w in orbit:
            span = {tuple((t+i*z)%3 for t,z in zip(v,w)) for v in span for i in range(3)}
        ck(len(span) == 27, "irreducibility on 3-torsion")
    for dim in (1,2):
        vectors = list(it.product(range(3),repeat=dim))
        chars = [w for w in vectors if any(w)]
        for a,b in it.product(chars,repeat=2):
            ck(any(sum(u*v for u,v in zip(a,x))%3 and sum(u*v for u,v in zip(b,x))%3
                   for x in vectors), "two kernel test")
    for d in (1,2,3,5,6,7):
        for c in (-7,-5,-3,-2,-1,2,3,5,6,7):
            if c in (1,d):
                continue
            ps = [p for p in range(3,200) if all(p%q for q in range(2,p) if q*q <= p)]
            ck(any((d*c)%p and pow(d,(p-1)//2,p)==1 and pow(c%p,(p-1)//2,p)==p-1
                   for p in ps), "quadratic splitting samples")
    for den in (2,4,8,16,32,64):
        def line(a,b):
            return min(a%den,b%den,(a+b)%den,(a-b)%den) == 0
        for a,b in it.product(range(den),repeat=2):
            if not line(a,b):
                continue
            # Subgroup generated by the C4-orbit: everything is m(a,b)+n(-b,a).
            good = all(line(m*a-n*b,m*b+n*a) for m,n in it.product(range(den),repeat=2))
            if good:
                ck(2*(a+b)%den == 0 and 2*(a-b)%den == 0, "four-line exponent")
    refl = (1,-1)
    ck(sorted(x*y for x in refl for y in refl) == [-1,-1,1,1], "central eigenspaces")
    return "structural arithmetic, F3 lines, dyadic angle grids through 64: passed"


def exterior(a):
    pp = list(it.combinations(range(4),2))
    return mat([[a[i][p]*a[j][q]-a[i][q]*a[j][p] for p,q in pp] for i,j in pp])


def hodge():
    # Independent exercise of the real model by all 384 signed permutation matrices.
    pp = list(it.combinations(range(4),2))
    cols = []
    for i,j in pp:
        x,y = (z for z in range(4) if z not in (i,j))
        perm = i,j,x,y
        parity = sum(a>b for a,b in it.combinations(perm,2))
        cols.append(tuple((-1)**parity*int(pair==(x,y)) for pair in pp))
    star = trans(cols)
    ck(mul(star,star) == eye(6) and tr(star) == 0, "star involution")
    for pi in it.permutations(range(1,5)):
        for ss in it.product((-1,1),repeat=4):
            g = signed(tuple(a*b for a,b in zip(pi,ss)))
            w = exterior(g)
            d = sgn(g)
            m = mat([[int(i == j)-g[i][j] for j in range(4)] for i in range(4)])
            ck(1+d+tr(w)-(1+d)*tr(g) == sgn(m), "exterior virtual character")
            ck(mul(w,star) == scale(mul(star,w),d), "star determinant twist")
    return "exterior-character and Hodge signs: 384 signed orthogonal matrices"


def structure():
    return structural()+"; "+hodge()


def group11():
    return family(False)


def group15():
    return family(True)


TESTS = {"eight":size8,"nine":size9,"eleven":group11,"family":group15,"forms":squares,"limits":structure}
# Each entry changes one physical source line in a fresh file.  Only its pertinent suite is needed.
EDITS = [
    ("eight","(3,4,2,1),(0,0,0,0)","(3,4,2,1),(1,0,0,0)"),
    ("eight","(3,3,1,3)","(3,3,1,1)"),
    ("eight","(2,1,-4,-3),(2,2,0,0)","(2,1,-4,-3),(0,2,0,0)"),
    ("eight","(-4,3,2,-1),(0,2,2,0)","(-4,3,2,-1),(0,0,2,0)"),
    ("eight","(-2,-1,4,3),(2,2,0,0)","(-2,-1,4,3),(0,2,0,0)"),
    ("eight","(4,-3,-2,1),(2,0,0,2)","(4,-3,-2,1),(0,0,0,2)"),
    ("eight","int(i == j) - a[i][j]","int(i == j) + a[i][j]"),
    ("eight","row[-1] % DEN == 0","row[-1] % 2 == 0"),
    ("nine","MU = (4,-4)","MU = (4,4)"),
    ("nine","VV = (4,0)","VV = (0,4)"),
    ("nine","TAU = ((1,-1),(0,-1))","TAU = ((1,0),(0,-1))"),
    ("nine","R = ((0,-1),(1,-1))","R = ((0,1),(1,-1))"),
    ("nine","J = ((0,2),(1,0))","J = ((0,1),(1,0))"),
    ("nine","(3*k,)","(6*k,)"),
    ("eleven","SC = (6,0,6)","SC = (0,0,6)"),
    ("eleven","D = ((1,0,0),(0,1,0),(-1,-1,2))","D = ((1,0,0),(0,1,0),(-1,-1,1))"),
    ("eleven","S = signed((1,-2,-3))","S = signed((-1,-2,-3))"),
    ("eleven","C = signed((2,3,1))","C = signed((3,2,1))"),
    ("eleven","tuple(4*x for x in p)),cub[a]","tuple(0*x for x in p)),cub[a]"),
    ("eleven","k * v % DEN for v in MU","0 * v % DEN for v in MU"),
    ("eleven","sum(x) % 3)[0]","(sum(x)+1) % 3)[0]"),
    ("family","tuple(8*x for x in p))),dc[a]","tuple(0*x for x in p))),dc[a]"),
    ("family","((1-2*e,),), (0,)","((1,),), (0,)"),
    ("family","mul(v,v) == scale(eye(4),-3)","mul(v,v) == scale(eye(4),-1)"),
    ("forms","B = ((2,-1),(-1,2))","B = ((2,0),(0,2))"),
    ("forms","r*s*((p-1)//2)","r*s*((p+1)//2)"),
    ("forms","(-1)**(rank//2)*prod(before)","prod(before)"),
    ("forms","(b,a,-d,c)","(b,a,d,c)"),
    ("limits","gl = prod(625-5**i","gl = prod(625-3**i"),
    ("limits","(a+b)%den,(a-b)%den","(a+b)%den,(a-b)%den,0"),
    ("limits","refl = (1,-1)","refl = (1,1)"),
    ("limits","a[i][p]*a[j][q]-a[i][q]*a[j][p]","a[i][p]*a[j][q]+a[i][q]*a[j][p]"),
    ("limits","(-1)**parity*int(pair==(x,y))","int(pair==(x,y))"),
]


def mutations():
    src = Path(__file__).read_bytes().decode("ascii")
    lines = src.splitlines(keepends=True)
    stop = next(i for i,s in enumerate(lines) if s.startswith("EDITS ="))
    fingerprints = set()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("mutant.py")
        for suite, old, new in EDITS:
            hits = [i for i,s in enumerate(lines[:stop]) if old in s]
            ck(len(hits) == 1 and old != new, "ambiguous mutation")
            i = hits[0]
            clone = lines[:]
            clone[i] = clone[i].replace(old,new,1)
            ck(clone[i] != lines[i], "unchanged mutation")
            fingerprints.add((i,clone[i]))
            path.write_bytes("".join(clone).encode("ascii"))
            flags = ["-B","-S"] + ["-O"]*sys.flags.optimize
            cmd = [sys.executable]+flags+[str(path),"--case",suite,str(sys.flags.optimize)]
            r = subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=100)
            ck(r.returncode == 73 and r.stdout == b"mathematical disagreement\n" and not r.stderr,
               "survived or nonmathematical failure: "+old+" "+str(r.returncode)+" "+repr(r.stderr[:200]))
    ck(len(fingerprints) == len(EDITS), "duplicate mutation")
    return "physical mathematical mutants killed: "+str(len(fingerprints))


def main():
    args = sys.argv[1:]
    if args[:1] == ["--case"]:
        if not (sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize == int(args[2])):
            raise SystemExit(74)
        try:
            TESTS[args[1]]()
        except Disagreement:
            print("mathematical disagreement")
            raise SystemExit(73)
        raise SystemExit(0)
    ck(args in ([],["--mutate"]), "argument")
    for func in TESTS.values():
        print(func())
    if args:
        print(mutations())


if __name__ == "__main__":
    main()
