import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, label):
    if not ok:
        raise ValueError(label)


def trim(a):
    a = [v.numerator if type(v) is F and v.denominator == 1 else v for v in a]
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def divpoly(a, b):
    a = list(a)
    out = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        h = len(a) - len(b)
        z = F(a[-1], b[-1])
        out[h] = z
        for i, t in enumerate(b):
            a[h + i] -= t * z
        while a and not a[-1]:
            a.pop()
    return trim(out), tuple(a)


def pmul(a, b):
    c = [0] * (len(a) + len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return trim(c)


def minus(a, b):
    return trim(x - y for x, y in itertools.zip_longest(a, b, fillvalue=0))


@lru_cache(None)
def phi(k):
    p = (-1,) + (0,) * (k - 1) + (1,)
    for j in range(1, k):
        if k % j == 0:
            p, rem = divpoly(p, phi(j))
            check(not rem, "cyclotomic division")
    return tuple(map(int, p))


def rinv(a):
    if not K:
        return (F(1, a[0]),)
    s, t, u, v = MOD, a, (), (1,)
    while t:
        q, r = divpoly(s, t)
        s, t, u, v = t, r, v, minus(u, pmul(q, v))
    check(len(s) == 1, "not invertible")
    return trim(F(z, s[0]) for z in u)


def init(k):
    global MOD, K, one, zero, ztab
    K, MOD, one, zero = k, phi(k), (1,), ()
    mul.cache_clear()
    ad.cache_clear()
    ztab = [one]
    for i in range(k):
        ztab.append(mul(ztab[-1], (0, 1)))
    check(ztab[k] == one, "order")


@lru_cache(40000)
def mul(a, b):
    if not a or not b:
        return ()
    if a == (1,):
        return b
    if b == (1,):
        return a
    if not K:
        return (a[0] * b[0],)
    c = list(pmul(a, b))
    for j in range(len(c) - 1, len(MOD) - 2, -1):
        if c[j]:
            for i in range(len(MOD) - 1):
                c[j - len(MOD) + 1 + i] -= c[j] * MOD[i]
    return trim(c[:len(MOD) - 1])


@lru_cache(40000)
def ad(a, b):
    return trim(x + y for x, y in itertools.zip_longest(a, b, fillvalue=0))


def zp(n):
    return ztab[n % K] if K else (F(POINT)**n,)


def powr(a, n):
    if n < 0:
        return powr(rinv(a), -n)
    s = one
    while n:
        if n % 2:
            s = mul(s, a)
        n //= 2
        a = mul(a, a)
    return s


def scaled(A, z):
    return {m: t for m, c in A.items() for t in [mul(c, z)] if t}


def accum(A, m, v):
    t = ad(A.get(m, zero), v)
    if t:
        A[m] = t
    elif m in A:
        del A[m]


def linear(pairs):
    a = {}
    for x, c in pairs:
        for m, b in x.items():
            accum(a, m, mul(c, b))
    return a


def qn(n):
    return trim(sum(z) for z in itertools.zip_longest(*(zp(n - 1 - 2*i) for i in range(n)), fillvalue=0))


def factorials():
    return [one, one, qn(2), mul(qn(2), qn(3))]


def wd(i, j):
    return 'x'*i + 'y' + 'x'*j


def roots():
    f = factorials()
    scal = lambda n, e: mul((n,), zp(e))
    u = {wd(3-t, t): mul(scal((-1)**t, t-3), rinv(mul(f[t], f[3-t]))) for t in range(4)}
    v = {'yx': zp(-3), 'xy': (-1,)}
    c = {'xxy': mul(zp(-4), rinv(f[2])), 'xyx': scal(-1, -2), 'yxx': rinv(f[2])}
    def prod(arr):
        a = {'': one}
        for b in arr:
            z = {}
            for i, p in a.items():
                for j, q in b.items():
                    accum(z, i+j, mul(p, q))
            a = z
        return a
    x, y = {'x': one}, {'y': one}
    j = linear((prod([v]*(3-t+h)+[x]+[v]*(t-1-h)), mul(scal((-1)**(t+1), t-3-3*h), rinv(mul(f[t], f[3-t]))))
               for t in range(1, 4) for h in range(t))
    rev = lambda w: {s[::-1]: q for s, q in w.items()}
    return [x, u, c, rev(j), rev(v), y], [j, rev(c)], prod


def d(n):
    return minus(zp(n), zp(-n))


def table():
    p = ad(ad(zp(4), zp(2)), one)
    Z = lambda a, e: mul(a, zp(e))
    return [
        [('000100', zp(-6)),
         ('001010', Z(p, -8)),
         ('010001', Z(minus(one, ad(zp(4), zp(2))), -9)),
         ('100020', Z(p, -9)),
         ('101001', Z(mul(minus(one, zp(4)), p), -11)),
         ('200011', Z(p, -12)),
         ('300002', zp(-12))],
        [('001000', zp(-4)),
         ('100010', Z(ad(zp(2), one), -5)),
         ('200001', zp(-5))]]


def reduce_words(poly):
    s = {}
    for w, c in poly.items():
        i = w.find('yyx')
        if i < 0:
            accum(s, w, c)
            continue
        x, y = w[:i], w[i+3:]
        q = ad(zp(3), zp(-3))
        a = {x+'yxy'+y: mul(q, c), x+'xyy'+y: mul((-1,), c)}
        for t, z in reduce_words(a).items():
            accum(s, t, z)
    return s


def independence(cols):
    piv = {}
    for col in cols:
        v = dict(col)
        while v:
            m = min(v)
            if m not in piv:
                piv[m] = scaled(v, rinv(v[m]))
                break
            v = linear([(v, one), (piv[m], mul((-1,), v[m]))])
        else:
            return False
    return True


def generic(pt):
    global K, MOD, one, zero, POINT
    K, MOD, one, zero, POINT = 0, (), (1,), (), pt
    mul.cache_clear()
    ad.cache_clear()
    A, B, prod = roots()
    # Compute K_i^{-1}[F_i,U] from scratch: move torus left at every deletion.
    c1, c2 = {}, {}
    for w,z in A[1].items():
        for p,h in enumerate(w):
            if h != 'x':
                continue
            a = w[:p].count('x')*2 - w[:p].count('y')*3
            m = w[:p]+w[p+1:]
            accum(c1,m,mul(z,zp(a)))
            accum(c2,m,mul(z,mul((-1,),zp(-a))))
    check(not c1 and c2 == scaled(A[2],d(1)), 'F_i commutator')
    for j, row in enumerate(table()):
        cols = []
        for s, c in row:
            arr = [scaled(a, d(1 + 2*(i%2))) for i, a in enumerate(A) for _ in range(int(s[i]))]
            cols.append(reduce_words(prod(arr)))
        tgt = reduce_words(scaled(B[j], d(3-2*j)))
        check(linear(zip(cols, (c for s, c in row))) == tgt, 'generic table '+str(j))
        if pt == 2:
            check(independence(cols), 'generic independence')

# A Feigin chart. Later variable past earlier variable contributes q^(alpha,beta).
# Input degrees < 128, phases < 18; six products sum to < 16384 (no interfield carries).
SH = 16


def coord(a, i):
    return (a >> (SH*i)) & 65535


class Chart:
    def __init__(self, word):
        self.word = word
        self.n = len(word)
        self.eye = {c: {1 << (SH*i): one for i, h in enumerate(word) if h == c} for c in 'xy'}
        self.phase = lru_cache(100000)(self.phase_raw)

    def phase_raw(self, a, b):
        x, y, p = 0, 0, 0
        for i, h in enumerate(self.word):
            p += coord(a, i) * ((2*x-3*y) if h == 'x' else (6*y-3*x))
            if h == 'x':
                x += coord(b, i)
            else:
                y += coord(b, i)
        return p % K

    def prod(self, a, b):
        out = {}
        for m, c in a.items():
            for n, v in b.items():
                z = mul(mul(c, v), zp(self.phase(m, n)))
                accum(out, m+n, z)
        return out

    def words(self, a):
        out = {}
        for w, coeff in a.items():
            p = {0: coeff}
            for h in w:
                p = self.prod(p, self.eye[h])
            for m, c in p.items():
                accum(out, m, c)
        return out

    def split(self, a, n):
        # Directed cut: for each primitive n-th commutator phase, strongly
        # connected blocks of forbidden cross-pairs permit X+Y binomial collapse.
        seq = sorted(a)
        for b in range(1, K):
            if K // math.gcd(K, b) != n:
                continue
            for start in seq:
                L = {start}
                todo = [start]
                while todo:
                    m = todo.pop()
                    for h in seq:
                        if h not in L and (self.phase(m, h)-self.phase(h, m)) % K != b:
                            L.add(h)
                            todo.append(h)
                if len(L) < len(seq):
                    return {m: a[m] for m in L}, {m: a[m] for m in seq if m not in L}
        return None

    def power(self, a, n):
        if n == 0:
            return {0: one}
        if n == 1 or not a:
            return a
        if len(a) == 1:
            (m, c), = a.items()
            return {m*n: mul(powr(c, n), zp(self.phase(m, m)*(n*(n-1)//2)))}
        split = self.split(a, n)
        if split:
            return linear((self.power(p, n), one) for p in split)
        return self.packed(a, n)

    def packed(self, a, n):
        den = 1
        for c in a.values():
            for v in c:
                den = math.lcm(den, F(v).denominator)
        raw = {m: [int(x*den) for x in c] for m,c in a.items()}
        norm = sum(sum(map(abs,c)) for c in raw.values())**n
        lift = max(sum(map(abs,z)) for z in ztab)
        base = 1 << ((8*norm*lift+8).bit_length())
        def val(c):
            z = 0
            for v in reversed(c):
                z = z*base + v
            return z
        mod = val(MOD)
        terms = [(m, [int(val(c)*val(z)) % mod for z in ztab[:-1]]) for m,c in raw.items()]
        # Compute exponent pairing with a fixed right monomial using byte-position lookup.
        tabs = []
        for m, coeff in terms:
            weights = [self.phase(1 << (SH*i), m) for i in range(self.n)]
            packed = sum(w << (SH*(self.n-1-i)) for i,w in enumerate(weights))
            tabs.append((m, coeff, packed))
        u = {0: 1}
        for _ in range(n):
            h = {}
            for left, z in u.items():
                shift = SH*(self.n-1)
                for m, coeff, w in tabs:
                    ph = ((left*w >> shift) & 65535) % K
                    h[left+m] = h.get(left+m, 0) + z*coeff[ph]
            u = {m: b for m,v in h.items() for b in [v % mod] if b}
        ans = {}
        for m,z in u.items():
            z -= mod if z*2 > mod else 0
            digits = []
            for i in range(len(MOD)-1):
                a = z % base
                a -= base if a*2 > base else 0
                check(abs(a) <= norm*lift, 'certified digit bound')
                digits.append(F(a, den**n))
                z = (z-a)//base
            check(z == 0, 'certified extraction')
            ans[m] = trim(digits)
        return ans


def formula(e):
    return [
        [('000100', 1), ('001010', 3), ('010001', -e),
         ('100020', 3*e), ('101001', 0), ('200011', 3), ('300002', 1)],
        [('001000', 1), ('100010', 2*e), ('200001', e)]]


def hr(dj):
    n = R // math.gcd(R, dj)
    sg = (-1)**(int(K % 4 == 0) + n + 1)
    return mul((sg,), mul(zp(-dj*(n*(n-1)//2)), powr(d(dj), n)))


def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1)**i*c*det([a[:i]+a[i+1:] for a in M[1:]]) for i,c in enumerate(M[0]) if c)


def special(k, words):
    global R
    init(k)
    R = k // math.gcd(2, k)
    g = math.gcd(R, 3)
    e = -1 if k % 4 == 2 else 1
    A, B, prod = roots()
    rows = formula(e)
    if g == 3:
        rows = [[(s[::-1], c) for s, c in row] for row in reversed(rows)]
    for j, row in enumerate(rows):
        for st, c in row:
            a = mul((c,), rinv(hr(3-2*j)))
            for i, h in enumerate(st):
                a = mul(a, powr(hr(1+2*(i%2)), int(h)))
            # A constructive localized-integer witness; do not just compare over Q(z).
            for power in range(2*R+1):
                if all(F(x).denominator == 1 for x in a):
                    break
                a = mul(a, factorials()[3])
            else:
                check(False, 'descent membership')
    joined = [[{} for _ in row] for row in rows]
    for gidx, word in enumerate(words):
        t = Chart(word)
        for u, v, h, dj in [('x','y',4,1), ('y','x',2,3)]:
            co = [one]
            for n in range(1,h+1):
                tmp = [one]*(n+1)
                for b in range(1,n):
                    tmp[b] = ad(mul(zp(-dj*b), co[b]), mul(zp(dj*(n-b)), co[b-1]))
                co = tmp
            ser = {u*(h-b)+v+u*b: mul(((-1)**b,),c) for b,c in enumerate(co)}
            check(not t.words(ser), 'Serre on chart')
        if word == 'xyxyxy':
            weights = (97,-88,-12,-19,-49,70)
            deg = lambda m: (sum(weights[i]*coord(m,i) for i in range(6)),m)
            lead = [max(t.words(a),key=deg) for a in A]
            matrix = [[coord(m,i) for i in range(6)] for m in lead]
            check(abs(det(matrix)) == 1, 'PBW leading determinant; faithfulness')
        def image(a, dj):
            return scaled(t.power(t.words(a), R // math.gcd(R, dj)), hr(dj))
        powers = [image(a, 1+2*(i%2)) for i, a in enumerate(A)]
        for j, row in enumerate(rows):
            cols = []
            for st, c in row:
                v = {0: one}
                for i, num in enumerate(st):
                    for _ in range(int(num)):
                        v = t.prod(v, powers[i])
                cols.append(v)
            lhs = image(B[j], 3-2*j)
            check(linear(zip(cols, ((c,) for s,c in row))) == lhs, 'torus '+str((k,word,j)))
            for i, col in enumerate(cols):
                joined[j][i].update({(gidx, m): z for m,z in col.items()})
        t.phase.cache_clear()
    for cols in joined:
        check(independence(cols), 'torus columns '+str(k))

def signs(k):
    init(k)
    r = k // math.gcd(2,k)
    g = math.gcd(3,r)
    roots2 = [(1,0),(3,1),(2,1),(3,2),(1,1),(0,1)]
    for dj,dk,cart in [(1,3,-3),(3,1,-1)]:
        ru, rv = r//math.gcd(r,dj), r//math.gcd(r,dk)
        ap = (cart*rv)//ru
        for n in range(1,4):
            N = rv*n
            for S in range(-ap*n+1):
                T = -ap*n-S
                for neg in (False, True):
                    sg,ex = (T,S) if neg else (S,-T)
                    raw = mul(((-1)**(ru*sg),),zp(dj*ru*ex))
                    prime = mul(((-1)**sg,),zp(dj*ru*ru*ex))
                    eps = (-1)**(int(k%4==0)*ap*n)
                    check(raw == mul((eps,),prime), 'distinct braid')
            N = ru*n
            for orient in (-1,1):
                raw = mul(((-1)**N,),zp(orient*dj*N*(N-1)))
                prime = mul(((-1)**n,),zp(orient*dj*ru*ru*n*(n-1)))
                check(raw == prime, 'same braid')
    e = -1 if k%4==2 else 1
    rows = formula(e)
    if g==3:
        rows = [[(s[::-1],c) for s,c in row] for row in reversed(rows)]
    ht = []
    for i,(x,y) in enumerate(roots2):
        l = r//math.gcd(r,1+2*(i%2))
        ht.append((x*l)//r + (y*l)//(r//g))
    for j,row in enumerate(rows):
        for st,c in row:
            ms = list(map(int, st))
            check(sum(m*h for m,h in zip(ms,ht))==ht[3-j], 'primed root homogeneity')
            u = sum(m*(h-1) for m,h in zip(ms,ht)) - (ht[3-j]-1)
            check((u+sum(ms)-1)%2==0,'height character')


def probe():
    generic(2)
    for k in (8,10,12):
        signs(k)
        special(k, ['xyxy','yxyx'])

# MUTATION SPECIFICATIONS
EDITS = [
    ("('000100', zp(-6))", "('000100', zp(-5))"),
    ("Z(p, -8)", "Z(p, -7)"),
    ("Z(minus(one, ad(zp(4), zp(2))), -9)", "Z(minus(one, ad(zp(4), zp(2))), -8)"),
    ("Z(p, -9)", "Z(p, -11)"),
    ("Z(mul(minus(one, zp(4)), p), -11)", "Z(mul(minus(one, zp(4)), p), -10)"),
    ("Z(p, -12)", "Z(p, -11)"),
    ("('300002', zp(-12))", "('300002', zp(-13))"),
    ("('001000', zp(-4))", "('001000', zp(-3))"),
    ("Z(ad(zp(2), one), -5)", "Z(ad(zp(2), one), -4)"),
    ("('200001', zp(-5))", "('200001', zp(-6))"),
    ("('000100', 1)", "('000100', -1)"),
    ("('001010', 3)", "('001010', -3)"),
    ("('010001', -e)", "('010001', e)"),
    ("('100020', 3*e)", "('100020', 2*e)"),
    ("('101001', 0)", "('101001', 1)"),
    ("('200011', 3)", "('200011', 2)"),
    ("('300002', 1)", "('300002', 2)"),
    ("('001000', 1)", "('001000', -1)"),
    ("('100010', 2*e)", "('100010', -2*e)"),
    ("('200001', e)", "('200001', -e)"),
    ("'yx': zp(-3)", "'yx': zp(-2)"),
    ("scal((-1)**t, t-3)", "scal((-1)**t, t-2)"),
    ("'xxy': mul(zp(-4)", "'xxy': mul(zp(-3)"),
    ("'xyx': scal(-1, -2)", "'xyx': scal(-1, -1)"),
    ("'yxx': rinv(f[2])", "'yxx': mul((-1,),rinv(f[2]))"),
    ("t-3-3*h", "t-3-2*h"),
    ("'yxy'+y: mul(q, c)", "'yxy'+y: mul(ad(q,one), c)"),
    ("x+'xyy'+y: mul((-1,), c)", "x+'xyy'+y: c"),
    ("int(K % 4 == 0) + n + 1", "int(K % 4 != 0) + n + 1"),
    ("zp(-dj*(n*(n-1)//2))", "zp(-dj*(n*(n+1)//2))"),
    ("powr(d(dj), n)", "powr(d(dj), n-1)"),
    ("e = -1 if k % 4 == 2 else 1", "e = 1"),
    ("s[::-1], c) for s, c in row", "s, c) for s, c in row"),
    ("for row in reversed(rows)]", "for row in rows]"),
    ("(2*x-3*y)", "(2*x-2*y)"),
    ("(6*y-3*x)", "(5*y-3*x)"),
    ("sg,ex = (T,S) if neg", "sg,ex = (T+1,S) if neg"),
    ("int(k%4==0)*ap*n", "int(k%4!=0)*ap*n"),
]


def mutate():
    body = open(__file__, 'rb').read()
    src = body.decode('ascii')
    head, tail = src.split('# MUTATION SPECIFICATIONS', 1)
    kills = []
    with tempfile.TemporaryDirectory() as root:
        for idx,(a,b) in enumerate(EDITS):
            check(a in head, 'bad mutant pattern')
            mut = head.replace(a,b,1)+'# MUTATION SPECIFICATIONS'+tail
            check(sum(x!=y for x,y in zip(mut.splitlines(),src.splitlines()))==1,'not one physical line')
            fn = os.path.join(root,'variant_'+str(idx)+'.py')
            with open(fn,'wb') as f:
                f.write(mut.encode('ascii'))
            for opt in ([], ['-O']):
                cmd = [sys.executable,'-B','-S']+opt+[fn,'--probe']
                r = subprocess.run(cmd, capture_output=True)
                check(r.returncode == 7 and r.stdout.startswith(b'CHECK '), 'survived '+str((idx,opt,r.stdout)))
                check(not r.stderr,'mutant stderr')
            kills.append(idx)
    print('physical single-line math mutants killed in BOTH modes:',len(kills))


def main(args):
    if args == ['--probe']:
        probe()
        return
    if args == ['--mutate']:
        mutate()
        return
    check(not args, 'arguments')
    with open(__file__,'rb') as f:
        data = f.read()
    check(data.isascii() and b'\r' not in data and data.endswith(b'\n'),'source encoding')
    check(max(map(len,data.splitlines()))<=115,'line width')
    check(not any(isinstance(p,(ast.Div,ast.Assert)) for p in ast.walk(ast.parse(data))), 'syntax hygiene')
    for x in range(2,103):
        generic(x)
    print('generic: 101 exact rational evaluations; Laurent span < 100; all 10 unique coefficients')
    for k in range(7,19):
        signs(k)
        special(k, ['xyxyxy'])
        print('cyclotomic', k, 'both identities; faithful 6-torus; integral coordinates; signs OK')


if __name__ == '__main__':
    try:
        main(sys.argv[1:])
    except ValueError as exc:
        print('CHECK', exc)
        sys.exit(7)
