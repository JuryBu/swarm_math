# -*- coding: utf-8 -*-
"""GGV fixed branches. All calculations use integers or fractions."""
import ast
import hashlib
import itertools
import math
import sys
from fractions import Fraction as F
from pathlib import Path


def need(b, tag):
    if not b:
        raise ValueError(tag)


def prime(p):
    return p >= 2 and all(p % i for i in range(2, math.isqrt(p) + 1))


def bottom(q, p):
    h = [-1, 3]
    for k in range(2, q):
        c = sum(h[i] * h[k-i] for i in range(1, k))
        h.append((k-1) * c * pow(2*k-1, -1, p) % p)
    return h[:q]


def kernel(rows, size, p):
    # Last column is the constant; pivot selection excludes it.
    a = [[u % p for u in row] for row in rows]
    piv = []
    for col in range(size):
        r = len(piv)
        s = next((i for i in range(r, len(a)) if a[i][col]), None)
        if s is None:
            continue
        a[r], a[s] = a[s], a[r]
        v = pow(a[r][col], -1, p)
        a[r] = [t*v % p for t in a[r]]
        for i, row in enumerate(a):
            if i != r and row[col]:
                v = row[col]
                a[i] = [(x-v*y) % p for x,y in zip(row, a[r])]
        piv.append(col)
    if any(row[-1] for row in a[len(piv):]):
        # Only sound for generic coefficient rank = size (or via independent dimension upper bound).
        return len(piv), None
    free = [j for j in range(size) if j not in piv]
    basis = []
    for j in [size]+free:
        v = [0]*(size+1)
        v[j] = 1
        for i, k in enumerate(piv):
            v[k] = -a[i][j] % p
        basis.append(v)
    return len(piv), basis


def affine(q, w, p, g, h):
    n, d = w+1, q+w
    rows = []
    for k in range(q, 2*q):
        e = k-q
        row = []
        for j in range(n):
            hj = h[e-j] if 0 <= e-j < q else 0
            row.append(2*(1-k)*hj + (e == j))
        for j in range(n):
            hj = h[e-j] if 0 <= e-j < q else 0
            row.append(-6*hj - 3*(e == j))
        lo = max(0, k-q+1)
        row.append((1-k)*sum(h[i]*h[k-i] for i in range(lo, q)))
        rows.append(row)
    r = [0]*(2*n+1)
    r[w], r[n+w] = 1, -g
    rows.append(r)
    if w > 0:
        t = 6*(g-1)*pow((4-4*d)*g-6, -1, p) % p
        r = [0]*(2*n+1)
        r[w-1], r[n+w-1] = 1, -t
        rows.append(r)
    return rows


def tails(q, w, p, h, basis):
    n, d = w+1, q+w
    pairs = list(itertools.combinations_with_replacement(range(len(basis)), 2))
    rows = [[] for k in range(2*q, 2*d-1)]
    for a, b in pairs:
        v, u = basis[a], basis[b]
        for k, row in enumerate(rows, 2*q):
            # At k>=2q all fixed-fixed products vanish. High-low survive.
            pp = tp = tt = 0
            for j in range(max(0, k-q-d), min(w, k-q)+1):
                i = k-q-j
                aa = v[i-q] if i >= q else v[-1]*h[i]
                bb = u[i-q] if i >= q else u[-1]*h[i]
                pp += v[j]*bb + u[j]*aa
                tp += v[n+j]*bb + u[n+j]*aa
                if i >= q:
                    tt += v[n+j]*u[n+i-q] + u[n+j]*v[n+i-q]
                else:
                    # missing orientation in PP when the low index was first
                    pp += v[j]*bb + u[j]*aa
            # Symmetric polarization: pp,tt count twice on diagonal; tp already symmetric.
            val = (1-k)*pp - 6*tp + 3*tt
            if q <= k <= d:
                j = k-q
                val += (v[j]-3*v[n+j])*u[-1] + (u[j]-3*u[n+j])*v[-1]
            if a == b:
                val *= (p+1)//2
            row.append(val % p)
    return pairs, rows


class Packed:
    """Lane arithmetic for small-delta pseudo-Mersenne primes."""
    def __init__(self, p, cols):
        self.p = p
        self.b = p.bit_length()
        self.delta = (1 << self.b)-p
        need(self.delta in (1,3,5,7,9), 'pseudo Mersenne')
        self.stride = ((2*self.b+5+7)//8)*8
        self.unit = ((1 << (cols*self.stride))-1)//((1 << self.stride)-1)
        self.low = self.unit*((1 << self.b)-1)
        self.flag = self.unit*(1 << self.b)

    def pack(self, row):
        size = self.stride//8
        return int.from_bytes(b''.join(v.to_bytes(size, 'little') for v in row),'little')

    def reduce(self, z):
        b, mask, c = self.b, self.low, self.delta
        x = (z & mask) + c*((z >> b) & mask)
        x = (x & mask) + c*((x >> b) & mask)
        carry = ((x+c*self.unit) & self.flag) >> b
        return x - self.p*carry

    def rank(self, rows, cols):
        piv = {}
        for arr in rows:
            x = self.pack(arr)
            while x:
                first = (x.bit_length()-1)//self.stride
                shift = self.stride*first
                v = (x >> shift) & ((1 << self.b)-1)
                if first not in piv:
                    piv[first] = self.reduce(pow(v,-1,self.p)*x)
                    break
                x = self.reduce(x + (self.p-v)*piv[first])
            if len(piv) == cols:
                break
        return len(piv)


def certify(q, w, p, g):
    h = bottom(q,p)
    rows = affine(q,w,p,g,h)
    n = w+1
    r, basis = kernel(rows, 2*n, p)
    if basis is None:
        need(r == 2*n, 'bad rank inference')
        return 'L', r+1
    # Thus all independent row constraints lift; in this branch use only r independent rows
    # if specialization increased kernel dimension relative to the characteristic-zero system.
    if q <= w:
        return 'X', 0
    pairs, quad = tails(q,w,p,h,basis)
    f1 = len(basis)
    cols = len(pairs)
    rr = Packed(p,cols).rank(quad, cols)
    if rr == cols:
        return 'Q', rr
    triple = list(itertools.combinations_with_replacement(range(f1),3))
    idx = {v:i for i,v in enumerate(triple)}
    loc = [[idx[tuple(sorted((i,j,k)))] for i,j in pairs] for k in range(f1)]
    if len(quad)*f1 < len(triple):
        return 'X', rr
    def products():
        for row in quad:
            for ix in loc:
                val = [0]*len(triple)
                for j,c in zip(ix,row):
                    val[j] = c
                yield val
    rr = Packed(p,len(triple)).rank(products(),len(triple))
    return ('C' if rr == len(triple) else 'X'), rr


def branches(q,w):
    d=q+w
    for p in (127,251,1019,2039,8191,131071,524287,2147483647):
        if 2*q-1 >= p or (2*d-1) % p == 0 or 6*(d+1) % p == 0:
            continue
        x = pow(6*(d+1),(p+1)//4,p)
        if x*x % p != 6*(d+1) % p:
            continue
        gs = [(-3+v)*pow(2*d-1,-1,p) % p for v in (x, -x)]
        if w and any(((4-4*d)*g-6) % p == 0 for g in gs):
            continue
        return p, gs
    return None,None


def unsplit(q,w):
    n = w+1
    for p in (251,1019,2039,8191):
        if 2*q-1 >= p:
            continue
        h = bottom(q,p)
        rows = affine(q,w,p,0,h)[:q]
        r,b = kernel(rows,2*n,p)
        if r == 2*n and b is None:
            return p,r+1
    raise ValueError('unsplit fail')


def windows():
    events = []
    for q in range(34,95):
        cap = 24 if q < 37 else (26 if q < 41 else (28 if q < 44 else 30))
        low = min(cap,(q-3)//2)
        p,r = unsplit(q,low)
        events.append((q,low,p,0,'I',r))
        for w in range(low+1,cap+1):
            p,gs = branches(q,w)
            need(p is not None and prime(p), 'split prime')
            for g in gs:
                need(((2*(q+w)-1)*g*g + 6*g-3) % p == 0,'branch')
                typ,r = certify(q,w,p,g)
                need(typ != 'X', 'incomplete '+str((q,w)))
                events.append((q,w,p,g,typ,r))
    return events


def uv(q,w,p,g):
    h = bottom(q,p)
    rows = affine(q,w,p,g,h)
    _,b = kernel(rows,2*(w+1),p)
    need(b is not None and len(b) >= 3,'probe dimension')
    pairs, eq = tails(q,w,p,h,b)
    u = [1]+[i*i+2*i+8 for i in range(1,len(b))]
    xx = [sum(uu*z for uu,z in zip(u,col)) % p for col in zip(*b)]
    n = w+1
    pp,tt = h+xx[:n], [0]*q+xx[n:2*n]
    e = direct(pp,tt)
    need(not any(z % p for z in e[:2*q]), 'affine residual')
    need(not any(z % p for z in e[-2:]), 'top residual')
    vals = [sum(t*u[i]*u[j] for (i,j),t in zip(pairs,row)) % p for row in eq]
    need(vals == [z % p for z in e[2*q:-2]],'quadratic residual')
    return vals


def direct(P,T):
    def coef(x,i):
        return x[i] if 0 <= i < len(x) else 0
    def con(x,y,k):
        return sum(v*coef(y,k-i) for i,v in enumerate(x))
    size = 2*max(len(P),len(T))-1
    return [(1-k)*con(P,P,k)+coef(P,k)-3*(k==1)-6*con(T,P,k)+3*con(T,T,k)-3*coef(T,k) for k in range(size)]


def low(B,n):
    B = B+[0]*n
    H = [0]
    for k in range(1,n):
        c = sum(H[i]*H[k-i] for i in range(1,k))
        v = 6*sum(B[i]*H[k-i] for i in range(1,k))
        z = 3*sum(B[i]*B[k-i] for i in range(1,k))
        H.append(F((k-1)*c+3*(k==1)-3*B[k]+v-z, 2*k-1))
    return [-1]+H[1:]


def dy(i):
    return i > 0 and i & (i-1) == 0


def next2(i):
    return 1 << i.bit_length()


def core():
    v = [kernel([[0,1,3],[1,0,4]],2,127)]
    for B in ([0],[0,1,2,-3],[0,F(2,3),F(1,5)]):
        C = low(list(B),19)
        need(not any(direct(C,B)[:19]),'bottom independent equation')
        for i in range(1,19):
            b = B[i] if i < len(B) else 0
            x = F(C[i]-b)
            need(x.denominator % 2 == 1 and x.numerator % 2 == dy(i),'AS')
        v.append(tuple(C[:7]))
    for q,w in ((10,6),(12,7),(15,9)):
        p,gs = branches(q,w)
        for g in gs:
            v.append(uv(q,w,p,g))
    for p in (127,251,1019,2039):
        need(prime(p),'prime')
        a = Packed(p,23)
        xs = [(37*i*i+3) % p for i in range(23)]
        ys = [(71*i+27) % p for i in range(23)]
        for k in (1,p-1,p//2):
            z = a.reduce(a.pack(xs)+k*a.pack(ys))
            need(z == a.pack([(x+k*y) % p for x,y in zip(xs,ys)]),'packed arithmetic')
        v.append(a.rank([xs,ys,list(reversed(ys)),xs],23))
    return repr(v)


def isolations():
    checks = 0
    for w in range(1,24):
        for l in range(6):
            m = next2(w+l)
            for q in range(w+2*m+1,w+2*m+28):
                j0 = next2(q-1)
                for j in range(q,q+w+1):
                    for odd in (0,1):
                        if j % 2 != odd:
                            continue
                        t = 2*m if odd or dy(j+m) else m
                        k = j+t
                        need(q+w+l < k < 2*q and (odd or not dy(k)), 'legal row')
                        if odd:
                            need(t-w > max(1,l),'odd offsets')
                        keep = [i for i in range(q,j+1) if i%2 == odd and dy(k-i)]
                        need(keep == [j], 'unique offset')
                        checks += 1
                if j0 <= q+w:
                    k = j0+m
                    C = [int(i==0 or dy(i)) ^ int(0<i<=l and i%3 != 0) for i in range(q)]
                    coeff = sum(C[i]*C[k-i] for i in range(max(0,k-q+1),q))
                    need(not dy(k) and coeff % 4 == 0,'critical two bits')
                    checks += 1
    return checks


def probe():
    v = core()
    extras = []
    for q,w in ((12,6),(14,8),(16,8),(20,10),(21,8),(34,21)):
        p,gs = branches(q,w)
        extras.extend(certify(q,w,p,g) for g in gs)
    return v+repr(extras)


def negatives():
    # Replace an executable source line, compile and run the altered implementation.
    lines = Path(__file__).read_text(encoding='utf-8').splitlines()
    stop = lines.index('def negatives():')
    src = '\n'.join(lines[:stop])+'\n'
    mutations = (
        ('(k-1) * c * pow','(k+1) * c * pow'),
        ('2*k-1, -1, p','2*k+1, -1, p'),
        ('a[s], a[r]','a[s], a[s]'),
        ('(x-v*y) % p','(x+v*y) % p'),
        ('-a[i][j] % p','a[i][j] % p'),
        ('2*(1-k)*hj','2*(2-k)*hj'),
        ('-6*hj - 3*','-5*hj - 3*'),
        ('(1-k)*sum(h[i]','(2-k)*sum(h[i]'),
        ('1, -g','1, g'),
        ('6*(g-1)*pow','6*(g+1)*pow'),
        ('pp += v[j]*bb + u[j]*aa','pp += v[j]*bb - u[j]*aa'),
        ('tp += v[n+j]*bb','tp -= v[n+j]*bb'),
        ('tt += v[n+j]*u[n+i-q]','tt -= v[n+j]*u[n+i-q]'),
        ('- 6*tp + 3*tt','- 6*tp + 4*tt'),
        ('val *= (p+1)//2','val *= (p-1)//2'),
        ('x - self.p*carry','x + self.p*carry'),
        ('((z >> b) & mask)','((z >> (b+1)) & mask)'),
        ('sum(H[i]*H[k-i]','sum(2*H[i]*H[k-i]'),
        ('v = 6*sum(B[i]','v = 5*sum(B[i]'),
        ('z = 3*sum(B[i]','z = 2*sum(B[i]'),
        ('3*(k==1)-3*B[k]','2*(k==1)-3*B[k]'),
        ('return len(piv)','return len(piv)+1'),
        ('if rr == cols:', 'if rr <= cols:'),
    )
    baseline = probe()
    for old,new in mutations:
        need(old in src,'source mutation location')
        ns = {'__name__':'_mutation'}
        exec(compile(src.replace(old,new),'<changed-source>','exec'),ns)
        try:
            changed = ns['probe']()
        except (ValueError, IndexError, ZeroDivisionError, ArithmeticError):
            continue
        need(changed != baseline,'surviving mutant: '+old)
    return len(mutations)


def hygiene():
    buf = Path(__file__).read_bytes()
    need(not buf.startswith(b'\xef\xbb\xbf') and b'\r' not in buf, 'encoding')
    need(max(map(len,buf.splitlines())) <= 240, 'line width')
    src = buf.decode('utf-8')
    nodes = list(ast.walk(ast.parse(src,feature_version=9)))
    for node in nodes:
        need(type(node).__name__ not in ('Assert','Match'), 'AST')
        need(not isinstance(node,ast.Attribute) or node.attr != 'bit_count','API')
        need(not isinstance(node,ast.Constant) or not isinstance(node.value,float),'float')
        if isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow):
            need(not isinstance(node.right,ast.UnaryOp) or not isinstance(node.right.op,ast.USub),'neg pow')


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    hygiene()
    nr = negatives()
    print('mutations killed:',nr)
    print('dyadic isolation checks:',isolations())
    data = windows()
    print('rank event counts:',[(k,sum(v[4] == k for v in data)) for k in ('I','L','Q','C')])
    sig = hashlib.sha256(repr(data).encode('ascii')).hexdigest()
    need(sig == '458eb0e271f23d3ec1414d058dd95846142c0241383cef1dbdf06d6fddd5a64a','rank transcript')
    print('rank event SHA256:',sig)
    print('W:q = 24:34 26:37 28:41 30:44; finite q <= 94; 2-adic analytic tail thereafter')
    print('PASS jc2_2adic_linear')


if __name__ == '__main__':
    main()
