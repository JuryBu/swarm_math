import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Reject(Exception):
    pass


def ck(label, test):
    if not test:
        raise Reject(label)


class Poly(dict):
    """Sparse monomials: a sorted word in indeterminates represents its commutative product."""

    def __init__(self, obj=0):
        if isinstance(obj, dict):
            super().__init__((k, Q(v)) for k, v in obj.items() if v)
        elif isinstance(obj, str):
            super().__init__({obj: Q(1)})
        else:
            super().__init__({"": Q(obj)} if obj else {})

    def __add__(self, other):
        d = dict(self)
        for k, v in Poly(other).items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        for k, v in self.items():
            for l, w in Poly(other).items():
                m = "".join(sorted(k + l))
                d[m] = d.get(m, 0) + v * w
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        return math.prod((self for _ in range(n)), start=Poly(1))

    def diff(self, i):
        return Poly({k.replace(i, "", 1): v * k.count(i) for k, v in self.items() if i in k})

    def sub(self, values):
        return sum((v * math.prod((values.get(c, Poly(c)) for c in k), start=Poly(1))
                    for k, v in self.items()), Poly())

    def coeff(self, word):
        return self.get("".join(sorted(word)), 0)


def basis(n):
    return [tuple(Q(i == j) for i in range(n)) for j in range(n)]


def polar(f, u, v):
    a, b = f(*u), f(*v)
    c = f(*(x + y for x, y in zip(u, v)))
    half = Q(1, 2)  # ~polar|Q(1, 2)|Q(1, 3)
    return tuple(half * (z - x - y) for z, x, y in zip(c, a, b))


def span(rows):
    pivots = {}
    for row in rows:
        w = list(map(Q, row))
        for i in sorted(pivots):
            a = w[i]
            w = [x - a * y for x, y in zip(w, pivots[i])]
        if any(w):
            i = next(j for j in range(len(w)) if w[j])
            pivots[i] = [x * Q(1, w[i]) for x in w]
    return [pivots[i] for i in sorted(pivots)]


def product(f, U, V):
    return span(polar(f, u, v) for u in U for v in V)


def f3(x, y, z):
    return (0, x*x, y*y)  # ~chain2|y*y|x*y


def v6(x, y, a, b, c, d):
    p = x*x  # ~veronese1|x*x|x*y
    q = x*y  # ~veronese2|x*y|y*y
    s = y*y  # ~veronese3|y*y|x*x
    h = a*c-b*b  # ~veronese4|a*c-b*b|a*c+b*b
    return (0, 0, p, q, s, h)


def mixed(x, y, z):
    return (0, x*x, y*z)  # ~mixedmul|y*z|x*z


def rot(x, y, z):
    return (0, -x*z, x*y)  # ~rot|-x*z|x*z


def pencil(a, b, p, q, r):
    first = a*q  # ~pencil1|a*q|b*q
    middle = b*p+a*r  # ~pencil2|b*p+a*r|a*p+b*r
    last = -b*q  # ~pencil3|-b*q|b*q
    return (0, 0, first, middle, last)


def phi(a, b, c, t):
    y = b+a*a*t  # ~chainy|a*a*t|a*b*t
    z1 = b*b*t  # ~chainz1|b*b*t|a*b*t
    z2 = b*a*a*t*t  # ~chainz2|b*a*a|b*b*a
    z3 = Q(1, 3)*a**4*t**3  # ~chainz3|Q(1, 3)|Q(1, 4)
    return (a, y, c+z1+z2+z3)


def geom():
    x, y, z, a, b, c, t, u, v = map(Poly, 'xyzabctuv')
    F = f3(x,y,z)
    g = phi(a,b,c,t)
    ck('chain-flow', [p.diff('t') for p in g] == list(map(Poly, f3(*g))))
    ck('chain-origin', [p.sub({'t': 0}) for p in g] == [a,b,c])
    ck('chain-group', phi(*g,u) == phi(a,b,c,t+u))
    E = basis(3)
    s = product(f3, E, E)
    ck('chain-square', len(s) == 2 and len(product(f3,s,s)) == 1)
    w = polar(f3,E[0],E[0])
    ck('four-factor', polar(f3,w,w) == E[2])
    G = tuple([-F[1]+F[0],F[1],F[2]])  # ~pushforward|-F[1]+F[0]|F[1]+F[0]
    W = (x-y,y,z)
    V = tuple(v.sub({'x': x+y}) for v in map(Poly,G))
    ck('conjugacy', list(map(Poly,G)) == [v.sub(dict(zip('xyz',W))) for v in V])
    ck('conjugate-derivative', G == (-x*x,x*x,y*y))
    six = basis(6)
    S = product(v6,six,six)
    ss = product(v6,S,S)
    ck('veronese-span', (len(S),len(ss)) == (4,1) and polar(v6,six[2],six[4])[-1] == Q(1,2))
    xx = list(map(Poly,'xyabcd'))
    ck('veronese-composition', not any(v6(*v6(*xx))))
    return


def ode_der(f, names, pol):
    return sum((pol.diff(k)*v for k,v in zip(names,f)), Poly())


def planar():
    a,b,c,d,e,x,y,u,v,t = map(Poly, 'abcdexyuvt')
    X = b*x  # ~planarX|b*x|a*x
    Y = b*y+a*x  # ~planarY|a*x|b*x
    ck('normal-form', ode_der((0,a*x*x+b*x*y),'xy',Y) == X*Y)
    P = x*x
    Qy = x*y+x*x  # ~jordan|x*y+x*x|x*y+y*y
    ck('jordan-line', x*Qy-y*P == x**3)
    scalar = a*x+b*y
    ck('radial', not(x*scalar*y-y*scalar*x))
    s0 = basis(2)
    ck('zero-algebra', not product(lambda x,y:(0,0),s0,s0))
    ck('scalar-line', scalar.sub({'x':1,'y':0}) == a)
    k = 9
    h = sum((a**(i+1)*t**i for i in range(k+1)), Poly())
    # y(t)=(b-a log(1-at))/(1-at); multiplying by (1-at) avoids log arithmetic.
    j = sum((Q(1,i)*a**(i+1)*t**i for i in range(1,k+1)), b)
    den = 1-a*t  # ~pole-sign|1-a*t|1+a*t
    ck('jordan-pole', all(m.count('t')>k for m in den*h-a))
    ck('jordan-log', all(m.count('t')>=k for m in (1-a*t)*j.diff('t')-a*a))
    U1 = a*u+b*v+c
    V1 = u*u+d*u-a*v+e  # ~divsign|-a*v|+a*v
    ck('trace', not (U1.diff('u')+V1.diff('v')))
    term1 = b*u*u  # ~accel1|b*u*u|a*u*u
    term2 = (a*a+b*d)*u  # ~accel2|a*a+b*d|a*a-b*d
    term3 = a*c  # ~accel3|a*c|a*e
    term4 = b*e  # ~accel4|b*e|b*c
    ck('acceleration', ode_der((U1,V1),'uv',U1) == term1+term2+term3+term4)
    D = (0,x*x,y*y)
    invariant = x + x*x*x + 3  # ~invariant|x*x*x|x*y*y
    ck('invariant-parts', not ode_der(D,'xyz',invariant))
    for p in (x,y,x*y,(x+y)**4):
        out = ode_der(D,'xyz',p)
        ck('grading', all(len(w) in {len(j)+1 for j in p} for w in out))
    homogeneous = a*x*x + d*x*u + u*u  # ~rehom|d*x*u|d*u*u
    ck('rehom', homogeneous.sub({'x':1}) == a+d*u+u*u)
    ck('rehom-degree', all(len(m)-m.count('a')-m.count('d') == 2 for m in homogeneous))


def compare_cells():
    ex = basis(3)
    cells = [(lambda x,y,z:(0,x*x,0), 1, 0), (lambda x,y,z:(0,x*y,0), 1, 0),
             (f3, 2, 1), (mixed, 2, 1), (rot, 2, 0)]
    for f,dim,obst in cells:
        s = product(f,ex,ex)
        ck('cell-product', (len(s),len(product(f,s,s))) == (dim,obst))
    x,y,z,t,a,b = map(Poly,'xyztab')
    for f,i in [(cells[1][0],1),(mixed,2)]:
        w = [x,y,z][i]
        direction = f(x,y,z)
        vals = {k:v for k,v in zip('xyz',(1,1,1) if i==1 else (0,1,1))}
        for j in range(1,10):
            w = ode_der(direction,'xyz',w)
            ck('nonpolynomial-jets', w.sub(vals) == Poly(1))
    exponent = b*t+Q(1,2)*a*a*t*t  # ~mixedflow|Q(1,2)|Q(1,3)
    ck('mixed-exponent', exponent.diff('t') == b+a*a*t)
    first = rot(x,y,z)
    second = [ode_der(first,'xyz',Poly(k)) for k in first]
    ck('rotation-ode', second == [Poly(),-x*x*y,-x*x*z])
    gg = [Poly(i) for i in ('p','q','r')]
    def L(h):
        return pencil(a,b,*h)[2:]
    one, two = L(gg), L(L(gg))
    m = b*gg[0]+a*gg[2]
    ck('pencil-square', tuple(two) == (a*m,Poly(),-b*m) and not any(L(two)))
    aa = Q(1,2)  # ~pencilexp|Q(1,2)|Q(1,3)
    curve = [h+t*h1+aa*t*t*h2 for h,h1,h2 in zip(gg,one,two)]
    ck('pencil-exp', tuple(h.diff('t') for h in curve) == L(curve))
    fiv = basis(5)
    s = product(pencil,fiv,fiv)
    ck('pencil-split', len(s)==3 and not product(pencil,s,s))
    r = fiv
    for j in range(9):
        r = product(pencil, fiv,r)
        ck('pencil-no-flag', len(r)==3)
    p = fiv[2]
    for j in range(7):
        p = polar(pencil, fiv[1],p)  # ~altB|fiv[1]|fiv[0]
        p = polar(pencil, fiv[0],p)  # ~altA|fiv[0]|fiv[1]
        ck('mixed-word', p[2] == Q(1,4)**(j+1) and sum(p)==p[2])
    # A single two-dimensional Jordan fiber with polynomial forcing; compare both top terms.
    v0,w0,g0,g1 = map(Poly,'vwij')
    y2 = w0+g1*t  # ~forcing2|g1*t|g0*t
    y1 = v0+(g0+a*w0)*t+Q(1,2)*a*g1*t*t  # ~forcing1|a*g1*t*t|a*g0*t*t
    ck('affine-fiber', y1.diff('t') == a*y2+g0 and y2.diff('t') == g1)
    ck('affine-difference', y1-y1.sub({'v':0,'w':0}) == v0+a*w0*t)
    # A Jordan block of every dimension through five, retaining the final forcing term.
    for r in range(1,6):
        def op(values):
            return [a*v for v in values[1:]]+[Poly()]
        h = [Poly(k) for k in 'uvwxy'[:r]]
        g = [b*b*(j+1) for j in range(r)]
        sol = [Poly() for j in range(r)]
        u, v = h[:], g[:]
        for j in range(r):
            alpha = Q(1,math.factorial(j))  # ~fiberexp|factorial(j)|factorial(j+1)
            beta = Q(1,math.factorial(j+1))  # ~fiberint|factorial(j+1)|factorial(j+2)
            sol = [s+alpha*t**j*x+beta*t**(j+1)*y for s,x,y in zip(sol,u,v)]
            u, v = op(u), op(v)
        ck('generic-fiber', [s.diff('t') for s in sol] == [x+y for x,y in zip(op(sol),g)])
        ck('initial-fiber', [s.sub({'t':0}) for s in sol] == h and not any(u+v))



def iterations():
    for k in range(1,7):
        n = k+2
        def chain(*v):
            active = tuple(z*z for z in v[:k])  # ~active|v[:k]|v[:k-1]
            return (0,)+active+(0,)*(n-1-len(active))
        e = basis(n)
        space = e
        for j in range(1,k+2):
            space = product(chain,space,space)
            ck('chain-derived', len(space)==max(0,k+1-j))
        # All attainable leaf counts for each output basis vector; a binary root must have two equal children.
        counts = {1}
        degrees = [0]
        for j in range(k):
            counts = {1} | {v+w for v in counts for w in counts}
            next_degree = 2*degrees[-1]+1  # ~degree|2*degrees[-1]+1|2*degrees[-1]+2
            degrees.append(next_degree)
        threshold = (1 << k)+1  # ~index|(1 << k)+1|(1 << k)
        ck('all-bracketings', counts == set(range(1,threshold)))
        ck('generic-degrees', degrees[-1] == 2**k-1)
        # Univariate integration with all initial values 1; independent top coefficient and differential.
        h = [Q(1)]
        for j in range(k):
            coeff = [Q(0)]*(2*len(h)-1)
            for i,v in enumerate(h):
                for l,w in enumerate(h):
                    coeff[i+l] += v*w
            hh = [Q(1)]+[Q(v,i+1) for i,v in enumerate(coeff)]  # ~integral|Q(v,i+1)|Q(v,i+2)
            ck('chain-integral', [(i+1)*hh[i+1] for i in range(len(coeff))] == coeff)
            ck('chain-top', len(hh)-1 == 2**(j+1)-1 and hh[-1] != 0)
            h = hh
    z,t = map(Poly,'zt')
    for r in range(2,12):
        v = sum((z**j*t**(j-1) for j in range(1,r)),Poly())  # ~trunc|range(1,r)|range(1,r-1)
        rem = v.diff('t')-v*v
        ck('truncated-ode', all(m.count('z')>=r for m in rem) and v.sub({'t':0})==z)
        M = set(range(1,r))
        def ideal(U,V):
            return {a+b for a in U for b in V if a+b<r}  # ~ideal|a+b<r|a+b<=r
        S = ideal(M,M)
        ck('threshold-fourfold', bool(ideal(S,S)) == (r>=5))
        rr = M
        for j in range(1,r):
            ck('ordinary-index', min(rr)==j)
            rr = ideal(rr,M)
        ck('ordinary-terminal', not rr)


def maincheck():
    geom()
    planar()
    compare_cells()
    iterations()


def physical():
    path = Path(__file__)
    raw = path.read_bytes()
    s = raw.decode('ascii')
    ck('layout', b'\r' not in raw and raw.endswith(b'\n') and not raw.startswith(b'#!'))
    ck('width', max(map(len,s.splitlines())) <= 115)
    tree = ast.parse(s)
    ck('syntax-gate', not any(type(x).__name__ in ("Assert","Div") for x in ast.walk(tree)))
    ck('number-gate', all(isinstance(x.value,(str,int,bytes,type(None)))
                          for x in ast.walk(tree) if isinstance(x,ast.Constant)))
    flags = ['-B','-S']+(['-O'] if sys.flags.optimize else [])
    ids = []
    with tempfile.TemporaryDirectory() as folder:
        for line in s.splitlines():
            if '  # '+chr(126) not in line:
                continue
            body, desc = line.split('  # '+chr(126))
            tag, old, new = desc.split('|')
            ck('mutation-site', body.count(old)==1 and tag not in ids and old != new)
            ml = body.replace(old,new)+'  # changed'
            ck('site-unique', s.count(line+'\n')==1)
            candidate = s.replace(line+'\n', ml+'\n')
            ast.parse(candidate)
            out = Path(folder).joinpath('case_'+tag+'.py')
            out.write_bytes(candidate.encode('ascii'))
            result = subprocess.run([sys.executable]+flags+[str(out),'--math'], capture_output=True, timeout=45)
            reason = result.stdout.decode('ascii').strip()
            ck('physical-'+tag, result.returncode==23 and result.stderr==b'' and reason.startswith('REJECT '))
            ids.append(tag)
    ck('mutation-coverage', len(ids)>=35)
    print('FAMILY: polarized products, compatible conjugacy, Veronese, polynomial and exponential witnesses')
    print('FAMILY: planar Jordan pole, rank-one conjugacy, divergence, elimination and rehomogenization')
    print('FAMILY: affine fiber and rotation, symbolic pencil cube, mixed word, derived and ordinary powers')
    print('PHYSICAL KILLS '+str(len(ids))+': '+', '.join(ids))
    print('PASS: exact arithmetic; every mutated child returned mathematical rejection 23 with empty stderr')


if __name__ == '__main__':
    try:
        maincheck()
        if sys.argv[1:] != ['--math']:
            physical()
    except Reject as exc:
        print('REJECT '+str(exc))
        sys.exit(23)
