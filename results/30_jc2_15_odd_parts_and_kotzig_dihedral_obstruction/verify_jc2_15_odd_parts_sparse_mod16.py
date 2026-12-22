# -*- coding: utf-8 -*-
import ast
import hashlib
import itertools
import math
import sys
from pathlib import Path


class CheckError(ValueError):
    pass


def need(ok, msg):
    if not ok:
        raise CheckError(msg)


# BEGIN MATHEMATICAL CORE
def ord2(n):
    return (n & -n).bit_length() - 1


def lattice(m, e, s):
    N = 1 << e
    return ord2(5*m+s+2*m*(m+2*s)*N)


def deep_count(m, e, j):
    n = 1 << e
    mod = 1 << j
    a = m*(5+2*m*n)
    b = 1+4*m*n
    first = 1+((-a*pow(b, -1, mod)-1) % mod)
    return ((m-1)//2+mod-first)//mod


def bottom(k, mod):
    c = [-1]
    for n in range(1, k+1):
        w = sum(c[i]*c[n-i] for i in range(1, n))
        c.append((3*(n == 1)+(n-1)*w)*pow(2*n-1, -1, mod) % mod)
    return c


def linear(i, l, c, mod):
    a = []
    for u in range(l+1):
        n = i+u
        z = sum(c[u-s]*a[s] for s in range(u))
        a.append((6*c[u]+3*(u == 0)+2*(n-1)*z)*pow(2*n-1, -1, mod) % mod)
    return a


def quad(i, j, l, mod):
    c = bottom(l, mod)
    a, b = linear(i, l, c, mod), linear(j, l, c, mod)
    mult = 1+int(i != j)
    h = []
    for u in range(l+1):
        n = i+j+u
        z = sum(c[u-s]*h[s] for s in range(u))
        y = sum(a[s]*b[u-s] for s in range(u+1))
        top = (n-1)*y+3*(a[u]+b[u])-3*(u == 0)
        h.append((2*(n-1)*z+mult*top)*pow(2*n-1, -1, mod) % mod)
    return h


def rowdiff(z, j):
    return z[j]-2*z[j-1]


def direct(i, j, mod):
    if i == j:
        num = -6*(i+1)
        den = (2*i-1)*(4*i-1)
    else:
        num = -6*(4*i*j+i+j-2)
        den = (2*i-1)*(2*j-1)*(2*i+2*j-1)
    return num*pow(den, -1, mod) % mod


def price2(e, w, k, j, b, vh, critical):
    fac = sum(ord2(z) for z in range(k-j+1, k+1))
    if critical:
        return 2*(vh-2-w+fac)+j*(2*e-1)+b
    return 2*(vh-2-w+fac+j*(e+2)-b)


def sparse_terms(L, q, t):
    mod = 1 << (t+3)
    items = []
    for u in range(L//2+1):
        v = L-u
        w = math.comb(L, u)
        z = direct(q+2*u+1, q+2*v+1, mod)
        if u == v:
            scale, z = w//2, z//4
        else:
            scale, z = w, z//8
        items.append((u, v, scale, z))
    return items


def sparse_sum(L, q, t):
    return sum(w*z for u, v, w, z in sparse_terms(L, q, t)) % (1 << t)


def unit_clock(k):
    return 1 if (k//2) % 2 == 0 else 3


def upper_twice(q):
    e = ord2(q)
    j = (2*q).bit_length()-1
    four_s = max(0, j-1, 2*(j-3))
    return (2*q-1)*four_s+2*(e+2)  # four times upper


def seam_levels(r4):
    # Valuations multiplied by four, r itself supplied in quarter units.
    a4 = -(r4+2)//2
    b4 = a4+2
    first = 4-r4+b4
    other = 4+min(0, 4-r4)+b4
    lhs = min(0, 6-r4)+min(0, 4-r4)
    return a4, b4, first, other, lhs


def full_pole(e, k):
    prev = -k*(e+2)-(k-bin(k).count("1"))-1
    nxt = -(k+1)*(e+2)-(k+1-bin(k+1).count("1"))
    return prev-nxt


def finite_parts(e, cap):
    # When the interval contains 2**(cap+1) consecutive s, it cannot pass.
    bound = 2*(1 << (cap+1))
    return [m for m in range(3, bound+1, 2) if deep_count(m, e, cap+1) == 0]


def lower_four(e, k):
    vf = k-bin(k).count("1")
    return 4*(5+2*k*(e+2)+2*vf)


def finite_odd(P, Y):
    n = 2*(len(P)-1)
    U = [y-p for p, y in zip(P, Y)]
    left, right = [], []
    for k in range(1, n+1, 2):
        pairs = [(i, k-i) for i in range(0, len(P), 2) if 0 <= k-i < len(P)]
        u = U[k] if k < len(U) else 0
        p = P[k] if k < len(P) else 0
        left.append(3*(2*sum(U[i]*U[j] for i, j in pairs)-u-(k == 1)))
        right.append(2*(sum((j+2+i)*P[i]*P[j] for i, j in pairs)+p))
    return [a-b for a, b in zip(left, right)]


def fprod(A, B):
    out = set()
    for i, j in A:
        for k, l in B:
            out ^= {(i+k, j+l)}
    return out


def partial(A, axis):
    if axis == 0:
        return {(i-1, j) for i, j in A if i % 2}
    return {(i, j-1) for i, j in A if j % 2}


def cart(A, axis):
    return {(i//2, j//2) for i, j in A if (i % 2, j % 2) == ((1, 0) if axis == 0 else (0, 1))}


def geometry(f, g):
    fx, fy, gx, gy = partial(f, 0), partial(f, 1), partial(g, 0), partial(g, 1)
    jac = fprod(fx, gy) ^ fprod(fy, gx)
    px, py = fprod(f, gx), fprod(f, gy) ^ {(1, 0)}
    dc = partial(cart(px, 0), 1) ^ partial(cart(py, 1), 0)
    return jac, dc


def tail_pair(p, n):
    mod = p
    def mul(u, v):
        return ((u[0]*v[0]+3*pow(4, -1, mod)*u[1]*v[1]) % mod, (u[0]*v[1]+u[1]*v[0]) % mod)
    a = [(-1, 0)]
    for k in range(1, n+1):
        w = [mul(a[i], a[k-i]) for i in range(1, k)]
        y = mul((0, 1), a[k-1])
        h = [((k-1)*sum(z[j] for z in w)+6*y[j]+3*(k == 1)-3*(k == 2)*((3*pow(4, -1, mod)) if j == 0 else 0))
             *pow(2*k-1, -1, mod) % mod for j in (0, 1)]
        a.append(tuple(h))
    return a


def roots(q, p):
    d = 2*q-1
    return [v for v in range(p) if ((1-2*d)*v*v-6*v+3) % p == 0]


def evaluate(q, p, g, z):
    d = 2*q-1
    g1 = 3*(g-1)*pow((2-2*d)*g-3, -1, p) % p
    P, Y = [-1], [0]
    for i in range(1, d+1):
        v = (1-i)*sum(P[j]*P[i-j] for j in range(1, i))-3*(i == 1)
        v -= 6*sum(Y[j]*P[i-j] for j in range(1, i))
        if i < q:
            a, b = -v*pow(2*i-1, -1, p) % p, 0
        elif i < d-1:
            a = z[i-q]
            b = (-v-(2*i-1)*a)*pow(3, -1, p) % p
        else:
            h = g1 if i == d-1 else g
            b = -v*pow((2*i-1)*h+3, -1, p) % p
            a = h*b % p
        P.append(a)
        Y.append(b)
    return P, Y


def global_rows(P, Y, prime):
    d = len(P)-1
    rr = []
    for n in range(d+1, 2*d+1):
        t = range(n-d, d+1)
        rr.append(sum((1-n)*P[i]*P[n-i]-6*Y[i]*P[n-i]+3*Y[i]*Y[n-i] for i in t) % prime)
    return rr


def affine_cols(q, p, g):
    def ev(x):
        P, Y = evaluate(q, p, g, x)
        return global_rows(P, Y, p)
    n = q-2
    x = [0]*n
    zero = ev(x)
    cols = {(): zero}
    half = pow(2, -1, p)
    for i in range(n):
        x[i] = 1
        a = ev(x)
        x[i] = -1
        b = ev(x)
        x[i] = 0
        cols[(q+i,)] = [(u-v)*half % p for u, v in zip(a, b)]
        cols[(q+i, q+i)] = [((u+v)*half-w) % p for u, v, w in zip(a, b, zero)]
    for i, j in itertools.combinations(range(n), 2):
        x[i] = x[j] = 1
        a = ev(x)
        x[i] = x[j] = 0
        arr = (a, zero, cols[(q+i,)], cols[(q+j,)], cols[(q+i, q+i)], cols[(q+j, q+j)])
        cols[(q+i, q+j)] = [(u-v-l-h-f-s) % p for u, v, l, h, f, s in zip(*arr)]
    return cols


def pivots(cols, p):
    keys = sorted(cols, key=lambda k: (sum(k), -sum(i*i for i in k), k), reverse=True)
    piv, log = [], []
    for row in zip(*(cols[k] for k in keys)):
        v = list(row)
        for idx, old in piv:
            t = v[idx]
            if t:
                v = [(a-t*c) % p for a, c in zip(v, old)]
        j = next((i for i, a in enumerate(v) if a), None)
        if j is not None:
            w = v[j]
            piv.append((j, [a*pow(w, -1, p) % p for a in v]))
            log.append((keys[j], w))
    return log


def staircase(n, extra):
    shapes = [(1,), (2, 2), (2, 3), (3, 2), (2, 4, 2), (2, 4, 3), (2, 5, 2),
              (3, 3, 3), (3, 3, 4), (3, 4, 2), (4, 2, 4), (4, 3, 3)]
    end = [[] for _ in range(n)]
    for sh in shapes:
        x = [0]
        for delta in sh:
            x.append(x[-1]+delta)
        for i in range(n-x[-1]):
            end[i+x[-1]].append(sum(1 << (i+v) for v in x))
    for a, b in extra:
        end[b].append((1 << a)+(1 << b))
    cnt = [0]*(n+1)
    def walk(mask, start, size):
        cnt[size] += 1
        for j in range(start, n):
            h = mask | (1 << j)
            if all(h & f != f for f in end[j]):
                walk(h, j+1, size+1)
    walk(0, 0, 0)
    return cnt
# END MATHEMATICAL CORE


def verify_distribution():
    for m in range(3, 154, 2):
        for e in (2, 3, 5, 9):
            N = 2**e
            direct_v = []
            for s in range(1, (m+1)//2):
                k, q = s*N+1, m*N
                d = q+k-1+2*q*(q+2*k)
                v = len(bin(d))-len(bin(d).rstrip('0'))
                direct_v.append(v-e)
                need(lattice(m, e, s) == v-e, 'lattice')
            for j in range(1, 9):
                need(deep_count(m, e, j) == sum(v >= j for v in direct_v), 'counts')
    need(finite_parts(2, 2) == [5, 7, 13], 'shallow list')
    good = finite_parts(4, 4)
    need(good == [3, 5, 7, 9, 11, 13, 15, 17, 21, 23, 27, 29, 33, 39, 45], 'families')


def verify_response():
    # Independent direct solution over Z/M[e,f]/(e^2,f^2), using the original E.
    mod = 256
    def prod(v, w):
        return [v[0]*w[0], v[0]*w[1]+v[1]*w[0], v[0]*w[2]+v[2]*w[0], sum(v[j]*w[3-j] for j in range(4))]
    for i, j in ((4, 4), (6, 8), (3, 5), (4, 5), (12, 12), (9, 9), (8, 16)):
        low, add = [[-1, 0, 0, 0]], [[0, 0, 0, 0]]
        for n in range(1, i+j+3):
            y = [0, int(n == i), int(n == j), 0]
            add.append(y)
            z = [3*int(n == 1), -3*y[1], -3*y[2], 0]
            for k in range(1, n):
                aa, ab, bb = prod(low[k], low[n-k]), prod(add[k], low[n-k]), prod(add[k], add[n-k])
                for h in range(4):
                    z[h] += (n-1)*aa[h]+6*ab[h]-3*bb[h]
            low.append([v*pow(2*n-1, -1, mod) % mod for v in z])
        need([w[0] % mod for w in low] == [x % mod for x in bottom(i+j+2, mod)], 'bottom')
        need([w[1] for w in low[i:i+4]] == linear(i, 3, bottom(3, mod), mod), 'linear')
        t = 2 if i == j else 1
        need([w[3] for w in low[i+j:]] == [x*t % mod for x in quad(i, j, 2, mod)], 'quadratic')
        need(quad(i, j, 0, mod)[0] == direct(i, j, mod), 'direct')
    for i in range(0, 64, 2):
        for j in range(64, 128):
            h = quad(i, j, 2, 64)
            if (i+j) % 8 == 1:
                need(rowdiff(h, 1) % 64 == 0, 'mixed diff')
            if (i+j) % 8 == 0:
                need(rowdiff(h, 2) % 32 == 0, 'even diff')
            if (i+j) % 8 == 0 and i % 4 == 0 and j % 4 == 0:
                need(h[1] % 16 == 8, 'sparse off')
        if i % 4 == 0:
            h = quad(i, i, 2, 64)
            need(rowdiff(h, 2) % 16 == 0 and h[1] % 8 == 4, 'sparse diag')
    for i in range(64, 128, 2):
        for j in range(64, 128, 2):
            h = quad(i, j, 2, 64)
            need(h[2] % 8 == 0 and h[1] % (4 if i == j else 8) == 0, 'all even')


def verify_precision():
    for e in (2, 4, 7):
        for k in range(2, 23):
            for j in range(1, k+1):
                for b in (0, 1, 2):
                    f = math.factorial(k)//math.factorial(k-j)
                    for cr, X2, Z2 in ((False, -2*e-4, -2), (True, 1-2*e, 1)):
                        w, vh = k % 5, 3
                        wanted = 2*(vh-2-w)+2*ord2(f)-j*X2+b*Z2
                        need(price2(e, w, k, j, b, vh, cr) == wanted, 'price')
    a = [1, 1]
    for k in range(2, 69):
        inner = sum(math.comb(k, u)*a[u]*a[k-u] for u in range(1, k))
        a.append((-inner//2) % 4)
        need(a[-1] == unit_clock(k), 'sqrt clock')
    for m in (3, 5, 7, 9, 13):
        for e in (2, 3, 4):
            N, q = 1 << e, m << e
            for s in range(1, (m+1)//2):
                L = N*s
                t = min(e, 4)
                table = sparse_terms(L, q, t)
                ref = sum(math.comb(L, u)*quad(q+2*u+1, q+2*(L-u)+1, 0, 1 << (t+4))[0]
                          for u in range(L//2+1))//8
                need(sparse_sum(L, q, t) == ref % (1 << t) == 0, 'odd group')
                for u, v, w, z in table:
                    need(u+v == L and u <= v and z % 2 == 1, 'odd units')
                    if w % (1 << t):
                        j = ord2(w)
                        for h in (u, v):
                            need(h == 0 or ord2(h)+j+int(u == v) >= t, 'precision coverage')
    for e in (2, 4, 6):
        for k in range(1, 44):
            need(full_pole(e, k) == e+1+ord2(k+1), 'Gauss step')
    need(upper_twice(72) == 1154 and lower_four(3, 24) == 1156, 'q72')
    need(upper_twice(1536) == 49158 and lower_four(9, 512) == 49164, 'q1536')


def verify_seam():
    need(seam_levels(4) == (-3, -1, -1, 3, 0), 'odd seam valuations')
    need(seam_levels(8) == (-5, -3, -7, -3, -6), 'odd deep valuations')
    for d in range(4, 16):
        P = [-1]+[(j*13+2) % 9-5 for j in range(1, d+1)]
        Y = [0]+[0 if j < d//2 else (j*7+3) % 11-6 for j in range(1, d+1)]
        rr = []
        for n in range(1, 2*d+1, 2):
            p = P[n] if n <= d else 0
            y = Y[n] if n <= d else 0
            v = p-3*y-3*(n == 1)
            for i in range(max(0, n-d), min(n, d)+1):
                v += (1-n)*P[i]*P[n-i]-6*Y[i]*P[n-i]+3*Y[i]*Y[n-i]
            rr.append(v)
        need(finite_odd(P, Y) == rr, 'odd exact')
    for q in (4, 8, 16, 32, 64):
        need(bottom(2*q+2, 4)[-1] == 2, 'seam constant')
        need(linear(2*q, 2, bottom(2, 8), 8)[-1] == 0, 'seam A')
        need(quad(q, q+1, 1, 8)[-1] == 4, 'seam H')


def verify_walls():
    f = {(1, 0), (2, 1), (4, 0), (6, 2)}
    g = {(0, 1), (5, 0), (6, 1), (7, 2), (8, 3)}
    need(fprod({(0, 0), (1, 0)}, {(0, 0), (1, 0)}) == {(0, 0), (2, 0)}, 'square')
    need(geometry(f, g) == ({(0, 0)}, {(0, 0), (3, 0), (4, 1)}), 'Cartier')
    need(geometry({(1, 0), (0, 2)}, {(0, 1)}) == ({(0, 0)}, set()), 'shear')
    for x, y in ((0, 1), (1, 0), (1, 1)):
        need([sum(x**i*y**j for i, j in s) % 2 for s in (f, g)] == [0, 1], 'collision')
    for p in (101, 103, 127):
        z = tail_pair(p, 17)
        need(z[1] == (3, p-3) and z[2:] == [(0, 0)]*16, 'tail')


def verify_affine(small=False):
    q, p = (7 if small else 22), (107 if small else 103)
    rt = roots(q, p)
    if small:
        for p in (101, 103, 107, 109, 113):
            rt = roots(q, p)
            if len(rt) == 2:
                break
    for g in rt:
        cols = affine_cols(q, p, g)
        vec = [(17*i+13) % p for i in range(q-2)]
        P, Y = evaluate(q, p, g, vec)
        d = 2*q-1
        for n in range(1, 2*d+1):
            a = P[n] if n <= d else 0
            b = Y[n] if n <= d else 0
            v = a-3*b-3*(n == 1)
            for i in range(max(0, n-d), min(n, d)+1):
                j = n-i
                v += (1-n)*P[i]*P[j]+3*Y[i]*(Y[j]-2*P[j])
            if n <= d or n >= 2*d-1:
                need(v % p == 0, 'original low/top')
            else:
                lifted = sum(math.prod(vec[i-q] for i in k)*z[n-d-1] for k, z in cols.items())
                need(v % p == lifted % p, 'affine interpolation')
        piv = pivots(cols, p)
        need(len(piv) == 2*q-3 and [k for k, w in piv[-2:]] == [(d-4, d-2), (d-5, d-2)], 'pivot')
        if not small:
            last = {76: (30, 82), 96: (21, 2)}
            need(rt == [76, 96] and tuple(v for k, v in piv[-2:]) == last[g], 'split')
    need(len(rt) == 2, 'two roots')
    need(staircase(20, [])[:7] == [1, 20, 171, 770, 1785, 1778, 391], 'inherited')
    new = staircase(20, [(17, 19), (16, 19)])
    need(new[:7] == [1, 20, 169, 742, 1636, 1449, 217] and sum(new) == 4234, 'new bound')


MUT = {
    'distribution': [
        ('(n & -n).bit_length() - 1', '(n & -n).bit_length()'),
        ('5*m+s+2*m*(m+2*s)*N', '5*m+s+2*m*(m+s)*N'),
        ('N = 1 << e', 'N = 2 << e'),
        ('deep_count(m, e, cap+1) == 0', 'deep_count(m, e, cap) == 0'),
        ('range(3, bound+1, 2)', 'range(5, bound+1, 2)'),
        ('a = m*(5+2*m*n)', 'a = m*(5+m*n)'),
        ('b = 1+4*m*n', 'b = 1+2*m*n'),
        ('((m-1)//2+mod-first)//mod', '((m-1)//2+mod-first+1)//mod'),
    ],
    'response': [
        ('3*(n == 1)+(n-1)*w', '3*(n == 1)+n*w'),
        ('for i in range(1, n))\n        c.append', 'for i in range(1, n-1))\n        c.append'),
        ('c[u-s]*a[s]', 'c[u-s]*a[s]*2'),
        ('6*c[u]+3*(u == 0)', '6*c[u]+3*(u == 1)'),
        ('2*(n-1)*z)*pow(2*n-1, -1, mod) % mod)\n    return a', '2*n*z)*pow(2*n-1, -1, mod) % mod)\n    return a'),
        ('mult = 1+int(i != j)', 'mult = 1+int(i == j)'),
        ('c[u-s]*h[s]', 'c[u-s]*h[s]*2'),
        ('a[s]*b[u-s]', 'a[s]*b[u-s]*2'),
        ('(n-1)*y+3*(a[u]+b[u])', '(n-2)*y+3*(a[u]+b[u])'),
        ('-3*(u == 0)\n        h.append', '-3*(u == 1)\n        h.append'),
        ('z[j]-2*z[j-1]', 'z[j]-z[j-1]'),
        ('num = -6*(i+1)', 'num = -6*(i-1)'),
        ('den = (2*i-1)*(4*i-1)', 'den = (2*i+1)*(4*i-1)'),
        ('4*i*j+i+j-2', '4*i*j+i+j+2'),
        ('*(2*i+2*j-1)', '*(2*i+2*j+1)'),
    ],
    'precision': [
        ('-(k+1)*(e+2)', '-(k+1)*(e+1)'),
        ('return prev-nxt', 'return nxt-prev'),
        ('range(k-j+1, k+1)', 'range(k-j+2, k+1)'),
        ('j*(2*e-1)+b', 'j*(2*e+1)+b'),
        ('fac+j*(e+2)-b', 'fac+j*(e+1)-b'),
        ('range(L//2+1)', 'range(L//2)'),
        ('w = math.comb(L, u)', 'w = math.comb(L+1, u)'),
        ('w//2, z//4', 'w//2, z//8'),
        ('w, z//8', 'w, z//4'),
        ('for u, v, w, z in sparse_terms(L, q, t)', 'for u, v, w, z in sparse_terms(L, q, t) if u > 0'),
        ('(k//2) % 2 == 0', '(k//3) % 2 == 0'),
        ('(2*q).bit_length()-1', '(2*q).bit_length()-2'),
        ('2*(j-3)', '2*(j-2)'),
        ('four_s+2*(e+2)', 'four_s+2*(e+3)'),
        ('vf = k-bin(k).count("1")', 'vf = k-bin(k).count("0")'),
        ('4*(5+2*k*(e+2)+2*vf)', '4*(5+2*k*(e+2)+vf)'),
    ],
    'seam': [
        ('first = 4-r4+b4', 'first = 4-r4-b4'),
        ('lhs = min(0, 6-r4)', 'lhs = min(0, 4-r4)'),
        ('U = [y-p for p, y', 'U = [y+p for p, y'),
        ('2*sum(U[i]*U[j]', '3*sum(U[i]*U[j]'),
        ('-u-(k == 1)', '+u-(k == 1)'),
        ('(j+2+i)*P[i]*P[j]', '(j+1+i)*P[i]*P[j]'),
    ],
    'walls': [
        ('out ^= {(i+k, j+l)}', 'out |= {(i+k, j+l)}'),
        ('if i % 2}', 'if not i % 2}'),
        ('if j % 2}', 'if not j % 2}'),
        ('((1, 0) if axis == 0 else (0, 1))', '((0, 0) if axis == 0 else (0, 1))'),
        ('fprod(fx, gy) ^ fprod(fy, gx)', 'fprod(fx, gx) ^ fprod(fy, gy)'),
        ('partial(cart(py, 1), 0)', 'partial(cart(py, 1), 1)'),
        ('3*pow(4, -1, mod)*u[1]*v[1]', 'pow(4, -1, mod)*u[1]*v[1]'),
        ('6*y[j]+3*(k == 1)', '5*y[j]+3*(k == 1)'),
        ('-3*(k == 2)*((3*pow', '-2*(k == 2)*((3*pow'),
    ],
    'affine': [
        ('(1-2*d)*v*v-6*v+3', '(1-2*d)*v*v-5*v+3'),
        ('g1 = 3*(g-1)', 'g1 = 3*(g+1)'),
        ('(1-i)*sum(P[j]*P[i-j]', '(2-i)*sum(P[j]*P[i-j]'),
        ('v -= 6*sum(Y[j]*P[i-j]', 'v -= 5*sum(Y[j]*P[i-j]'),
        ('(-v-(2*i-1)*a)*pow', '(-v-(2*i+1)*a)*pow'),
        ('h = g1 if i == d-1 else g', 'h = g if i == d-1 else g1'),
        ('(1-n)*P[i]*P[n-i]-6*Y[i]*P[n-i]', '(1-n)*P[i]*P[n-i]-3*Y[i]*P[n-i]'),
        ('(u-v)*half % p', '(u+v)*half % p'),
        ('((u+v)*half-w) % p', '((u+v)*half+w) % p'),
        ('(u-v-l-h-f-s) % p', '(u-v+l-h-f-s) % p'),
        ('-sum(i*i for i in k)', 'sum(i*i for i in k)'),
        ('(a-t*c) % p', '(a+t*c) % p'),
        ('a*pow(w, -1, p) % p', 'a*w % p'),
        ('range(n-x[-1])', 'range(n-x[-1]-1)'),
        ('x.append(x[-1]+delta)', 'x.append(x[-1]+delta+1)'),
        ('(1 << a)+(1 << b)', '(1 << a)+(1 << (b-1))'),
    ],
}


def verify_mutations(src):
    lo = src.index('# BEGIN MATHEMATICAL CORE\n')+len('# BEGIN MATHEMATICAL CORE\n')
    hi = src.index('# END MATHEMATICAL CORE\n')
    core = src[lo:hi]
    tests = src[hi:src.index('\nMUT = {')]
    seen = set()
    for group, records in MUT.items():
        for old, new in records:
            need(core.count(old) == 1 and old != new, 'source anchor: '+repr(old))
            changed = core.replace(old, new)
            sig = hashlib.sha256(changed.encode('utf-8')).digest()
            need(sig not in seen, 'repeat')
            seen.add(sig)
            space = dict(globals())
            exec(compile(changed+tests, '<mutation>', 'exec'), space)
            try:
                if group == 'affine':
                    space['verify_affine'](True)
                else:
                    space['verify_'+group]()
            except CheckError:
                continue
            raise CheckError('survivor '+group+': '+old)
    return len(seen)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    src = raw.decode('utf-8')
    need(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and max(map(len, raw.splitlines())) <= 240, 'bytes')
    for node in ast.walk(ast.parse(src, feature_version=9)):
        need(type(node).__name__ not in ('Assert', 'Match'), 'AST')
        need(not isinstance(node, ast.Attribute) or node.attr != 'bit_count', 'API')
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), 'float')
        need(not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow) and isinstance(node.right, ast.UnaryOp)), 'power')
    verify_distribution()
    verify_response()
    verify_precision()
    verify_seam()
    verify_walls()
    verify_affine()
    kills = verify_mutations(src)
    need(kills >= 55, 'mutation count')
    print('jc2_15odd | odd endpoint: 15 odd parts for e>=4; m=3,9,13 all e>=2')
    print('Critical: m=13 all e>=2; dyadic r=1 excluded by odd projection')
    print('q22: two additional affine leading monomials; bound 4234/branch, NOT a unit certificate')
    print('Cartier and exact-tail controls PASS | unique production mutations %d/%d' % (kills, kills))


if __name__ == '__main__':
    main()
