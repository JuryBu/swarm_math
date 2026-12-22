"""Exact, integer-only checks for the stage window certificates."""
import sys
from fractions import Fraction
from math import factorial, gcd, isqrt, prod
from pathlib import Path

L = 7436429
RS = (1, 9699691, 38798761, 58198141)
BASE = (2, 3, 5)
PACK = tuple(sum(((a >> i) & 1) << (8*i) for i in range(4)) for a in range(16))


class CheckError(RuntimeError):
    pass


def need(ok, message):
    if not ok:
        raise CheckError(message)


def primes4(cap):
    return [p for p in range(5, cap+1, 4) if all(p % a for a in range(3, isqrt(p)+1, 2))]


def factors(x):
    u = x*x
    f = u+2
    g = u*u+2*u+4
    z = 2*x*(u+2)
    return f-2*x, f+2*x, g-z, g+z


def fiber(s):
    a, b, c = [pow(q, 12*s, L) for q in BASE]
    orbit = [1]
    z = a
    while z != 1:
        orbit.append(z)
        z = z*a % L
    need(b in orbit and c in orbit, "fiber hypothesis")
    shifts = {}
    for r in RS:
        for i, t in enumerate(orbit):
            key = ((r+29)//30)*pow(t, len(orbit)-1, L) % L
            shifts.setdefault(key, []).append(s*i)
    return len(orbit), orbit.index(b), orbit.index(c), shifts


def pol_table(p, s, order, b3, b5):
    gens = (pow(2, s*order, p), pow(3*pow(2, (-b3) % (p-1), p), s, p), pow(5*pow(2, (-b5) % (p-1), p), s, p))
    group = {1}
    for g in gens:
        rep = [1]
        z = g
        while z != 1:
            rep.append(z)
            z = z*g % p
        group = {a*t % p for a in group for t in rep}
    flags = bytearray(p)
    for x in range(1, p):
        for i, v in enumerate(factors(x)):
            if v % p == 0:
                for t in group:
                    flags[x*t % p] |= 1 << i
    return flags


def support(s, cap, step):
    order, b3, b5, shifts = fiber(s)
    tabs = []
    for p in primes4(cap):
        if p == 5:
            continue
        flags = pol_table(p, s, order, b3, b5)
        if any(flags):
            tw, th, fi = ([pow(b, e, p) for e in range(s*(order if b == 2 else 1))] for b in BASE)
            tabs.append((p, flags, tw, th, fi))
    pow2, pow3, pow5 = ([pow(b, 12*e, L) for e in range(s)] for b in BASE)
    peak, rows = [0]*4, 0
    for i in range(0, s, step):
        for j, w in enumerate(pow3):
            xy = pow2[i]*w % L
            for k, z in enumerate(pow5):
                for shift in shifts.get(xy*z % L, ()):
                    rows += 1
                    votes = 0
                    for p, flags, a, b, c in tabs:
                        votes += PACK[flags[a[i+shift]*b[j]*c[k] % p]]
                    for h in range(4):
                        peak[h] = max(peak[h], (votes >> (8*h)) & 255)
    return rows, tuple(peak)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def diff(a, b, k):
    return tuple(x-k*y for x, y in zip(a, b))


def reduce3(a, b, c):
    while True:
        aa = dot(a, a)
        k = (2*dot(b, a)+aa)//(2*aa)
        if k:
            b = diff(b, a, k)
        ab, bb = dot(a, b), dot(b, b)
        if 4*bb < 3*aa:
            a, b = b, a
            continue
        d = aa*bb-ab*ab
        k = (2*(aa*dot(c, b)-ab*dot(c, a))+d)//(2*d)
        if k:
            c = diff(c, b, k)
        k = (2*dot(c, a)+aa)//(2*aa)
        if k:
            c = diff(c, a, k)
        ac = dot(a, c)
        if 4*(aa*dot(c, c)-ac*ac) < 3*d:
            b, c = c, b
            continue
        return a, b, c


def kernel(p, m):
    P = p**m
    E = (p-1)*(P//p)
    bs = (2, 3, 7 if p == 5 else 5)
    raw = tuple(pow(b, E, P*P)-1 for b in bs)
    need(all(x % P == 0 for x in raw), "Fermat lift")
    t = tuple(x//P for x in raw)
    pivots = [i for i in range(3) if t[i] % p]
    need(pivots, "primitive fixed form")
    i = pivots[0]
    j, k = [v for v in range(3) if v != i]
    u = pow(t[i], E-1, P)
    return P, (t[i], t[j], t[k]), ((P, 0, 0), ((-t[j]*u) % P, 1, 0), ((-t[k]*u) % P, 0, 1))


def separated(P, form, rows, radius):
    a, b, c = rows
    need(all(dot(form, x) % P == 0 for x in rows), "not in the fixed kernel")
    det = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
    need(abs(det) == P, "wrong index")
    aa = dot(a, a)
    d = aa*dot(b, b)-dot(a, b)**2
    q = radius*radius
    return aa > q and d > q*aa and P*P > q*d


def cap_prime(p, radius):
    m = 1
    while p**m < radius**3:
        m += 1
    for e in range(m, m+20):
        P, t, h = kernel(p, e)
        if separated(P, t, reduce3(*h), radius):
            return e
    raise CheckError("no size certificate")


def compress(radius, board, maxsize):
    lengths = sorted(((p**cap_prime(p, radius)).bit_length() for p in board), reverse=True)
    total = sum(lengths[:maxsize])
    return total, (total+8)//2


def candidates(bits):
    end = 1 << bits
    step = pow(2, 12, L)
    tab = {1: 0}
    z = step
    while z != 1:
        tab[z] = len(tab)
        z = z*step % L
    order = len(tab)
    b3, b5 = (pow(pow(b, 12, L), 7919, L) for b in (3, 5))
    p5, h5 = 1, 1
    while p5 < end:
        p3, h3 = p5, h5
        while p3 < end:
            for r in RS:
                e = tab.get(((r+29)//30)*h3 % L)
                if e is not None:
                    w = p3 << e
                    while w < end:
                        yield w
                        w <<= order
            h3 = h3*b3 % L
            p3 *= 3
        h5 = h5*b5 % L
        p5 *= 5


def smoothmask(w, Q):
    ans = 0
    for i, v in enumerate(factors(w)):
        g = gcd(v, Q)
        while g > 1:
            v //= g
            g = gcd(v, g)
        if v == 1:
            ans |= 1 << i
    return ans


def census(bits):
    Q = 2*prod(primes4(1910))
    n, bad, sums = 0, [], 0
    for w in candidates(bits):
        n += 1
        sums += w % 1000003
        m = smoothmask(w, Q)
        if m:
            bad.append((w, m))
    return n, sums, tuple(sorted(bad))


def tiny():
    wins = []
    for j in range(42):
        value = 1+j
        lag = max(0, j-39)
        votes = sum(value % p == 0 and p > lag for p in range(2, value+1) if all(p % d for d in range(2, isqrt(p)+1)))
        if votes >= 4:
            wins.append(j)
    return tuple(wins), 4**4 > 43


def ceil(q):
    return -((-q.numerator)//q.denominator)

def subranges(K):
    for e in range(2,K.bit_length()):
        b=1<<e
        bins=min(256,b)
        for t in range(bins):
            lo=b+t*(b//bins)
            hi=min(K+1,lo+b//bins)
            if lo<hi:
                yield e,b,lo,hi

def weight(K, modulus):
    bound=isqrt(K)
    small=bytearray(b'\1')*(bound+1)
    small[:2]=b'\0\0'
    for p in range(2,isqrt(bound)+1):
        if small[p]:
            small[p*p::p]=b'\0'*(1+(bound-p*p)//p)
    bases=[p for p in range(3,bound+1,2) if small[p]]
    out=0
    count=0
    for e,b,lo,hi in subranges(K):
        first=lo|1
        n=(hi-first+1)//2
        tab=bytearray(b'\1')*n
        for p in bases:
            if p*p>=hi:
                break
            q=max(p*p,((first+p-1)//p)*p)
            if q%2==0:
                q+=p
            idx=(q-first)//2
            if idx<n:
                tab[idx::p]=b'\0'*(1+(n-idx-1)//p)
        z=tab[((1-first)%modulus)//2::modulus//2].count(1)
        count+=z
        # ln(p) ≥ ln(2) (e - 1 + lo / b)
        out+=ceil(Fraction(z*(hi-1)*b*10**6,693147*((e-1)*b+lo)))
    return count,out

def log_bounds_a777(x):
    z = Fraction(x-1, x+1)
    z2 = z*z
    a = z
    low = Fraction(0)
    for k in range(80):
        low += a*Fraction(2, 2*k+1)
        a *= z2
    return low, low + 2*a*Fraction(1,161)*Fraction((1-z2).denominator, (1-z2).numerator)

def verify_constants_a777():
    e_lower = sum((Fraction(1, factorial(k)) for k in range(20)), Fraction(0))
    e_upper = e_lower + Fraction(21, 20*factorial(20))
    if 16*e_upper >= Fraction(43492512, 10**6):
        return False
    if Fraction(15588458, 10**6)**2 <= 3**5:
        return False
    for x, upper in ((2,693148),(3,1098613),(5,1609438),(6,1791760)):
        if log_bounds_a777(x)[1] >= Fraction(upper, 10**6):
            return False
    return log_bounds_a777(2)[0] > Fraction(693147, 10**6)

def yu_constant_a777():
    terms = (Fraction(43492512,10**6)**8, Fraction(15588458,10**6), Fraction(1791760,10**6),
             Fraction(693148,10**6)**2, Fraction(1098613,10**6), Fraction(1609438,10**6))
    C = Fraction(1)
    for z in terms:
        C *= z
    return ceil(C)

def j_threshold_a777(C, T, extra):
    J = 10
    while 2**(J+1) <= 7+C*T*(J+extra):
        J += 1
    return J



def survivors(last):
    u, v, i, mod = 1, 0, 3, 30
    for p in range(7, last+1, 2):
        if all(p % k for k in range(3, isqrt(p)+1, 2)):
            f = p-i-3
            u, v = f*u, u+f*v
            mod *= p
            i += 1
    return u, v, mod


def adaptive(n, y):
    radicals = [1]*y
    sel = set()
    for p in range(2, y+1):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        start = (-n) % p
        for j in range(start, y, p):
            radicals[j] *= p
        if 2*p > y:
            sel.add(start)
    return prod(radicals), tuple(sorted(sel)), tuple(radicals[j] for j in sorted(sel))


def offsets(a, b, c):
    coef = (a,b,c)
    pos = 2**((a+6)%12)*3**(b%12)*5**(c%12)
    ds = []
    for d in range(1,30):
        n = d
        vals = []
        for prime,power in zip((2,3,5),coef):
            k = 0
            while n % prime == 0:
                n //= prime
                k += 1
            vals.append(k-power)
        for e in (2,3):
            if all(v % e == 0 for v in vals):
                ds.append((d,e))
    return pos, tuple(ds)


# END PRODUCTION


def adaptive_check():
    for y in range(3, 22):
        for n in range(1, 40):
            bound, cols, rad = adaptive(n, y)
            need(bound <= factorial(y)**2, "radical mass")
            want = {(-n) % p for p in range(y//2+1,y+1) if p > 1 and all(p % q for q in range(2,isqrt(p)+1))}
            need(set(cols) == want and len(cols) == len(rad), "selected columns")
            need(all((n+j) % d == 0 for j, d in zip(cols,rad)), "radical divides column")


def check_separated_guards(ns):
    ce = ns["CheckError"]
    sep = ns["separated"]
    P, t, h = ns["kernel"](13, 4)
    rows = ns["reduce3"](*h)
    bad_kern = tuple((r[1], r[0], r[2]) for r in rows)
    try:
        sep(P, t, bad_kern, 1)
    except ce:
        pass
    else:
        raise CheckError("bad kernel accepted")
    bad_det = ((2 * rows[0][0], 2 * rows[0][1], 2 * rows[0][2]), rows[1], rows[2])
    try:
        sep(P, t, bad_det, 1)
    except ce:
        pass
    else:
        raise CheckError("sublattice det=2P accepted")


MUTATIONS = (
    ('offsets', 'tuple(offsets(*v) for v in ((1,1,1),(7,7,7),(5,9,5),(11,3,11),(2,3,4)))',
     '648ca902ad1372e1a9791b24863e826b57794d058dc72d8a8daeb0c729744c77', (
         ('    pos = 2**((a+6)%12)*3**(b%12)*5**(c%12)',
          '    pos = 2**((a+3)%12)*3**(b%12)*5**(c%12)'),
         ('            vals.append(k-power)',
          '            vals.append(k+power)'),
     )),
    ('primes4', '(primes4(193), primes4(17))',
     '8adedd1a9c37c6d03949b29b9d5887c803af5697b75b78cebb3c0fe659c92ee8', (
         (
          (
           '\n'
           '    return [p for p in range(5, cap+1, 4) if all(p % a for a in range(3, isqrt(p)+1, 2))]\n'
          ),
          (
           '\n'
           '    return [p for p in range(5, cap, 4) if all(p % a for a in range(3, isqrt(p)+1, 2))]\n'
          ),
         ),
         (
          (
           '\n'
           '    return [p for p in range(5, cap+1, 4) if all(p % a for a in range(3, isqrt(p)+1, 2))]\n'
          ),
          (
           '\n'
           '    return [p for p in range(5, cap+1, 4) if all(p % a for a in range(3, isqrt(p), 2))]\n'
          ),
         ),
     )),
    ('factors', 'tuple(factors(x) for x in (1,2,4,9,12))',
     '0aee667ee0a33ee289b1810a5a10e1e2a92bad0424ee34064d69ad5e7014f1b4', (
         (
          (
           '\n'
           '    g = u*u+2*u+4\n'
          ),
          (
           '\n'
           '    g = u*u+u+4\n'
          ),
         ),
         (
          (
           '\n'
           '    z = 2*x*(u+2)\n'
          ),
          (
           '\n'
           '    z = x*(u+2)\n'
          ),
         ),
     )),
    ('fiber', '(fiber(120)[:3], sorted(fiber(120)[3].items())[:12])',
     '2734a9a6eb4d36d9389f8196c855ea4887e95d48bc279306b5f4c489d796d7b6', (
         (
          (
           '\n'
           '            key = ((r+29)//30)*pow(t, len(orbit)-1, L) % L\n'
          ),
          (
           '\n'
           '            key = ((r+28)//30)*pow(t, len(orbit)-1, L) % L\n'
          ),
         ),
         (
          (
           '\n'
           '            shifts.setdefault(key, []).append(s*i)\n'
          ),
          (
           '\n'
           '            shifts.setdefault(key, []).append(s*(i+1))\n'
          ),
         ),
     )),
    ('pol_table', 'tuple(bytes(pol_table(p,120,11,1,3)) for p in (13,17,37,97))',
     '1f40f225704e2b36f789ae8fb2ae5f85fb33697ea2616bb0075297a05abe2953', (
         (
          (
           '\n'
           '    for x in range(1, p):\n'
          ),
          (
           '\n'
           '    for x in range(1, p//2):\n'
          ),
         ),
         (
          (
           '\n'
           '                    flags[x*t % p] |= 1 << i\n'
          ),
          (
           '\n'
           '                    flags[(x*t+1) % p] |= 1 << i\n'
          ),
         ),
     )),
    ('support', '(support(120,193,120), support(120,73,60))',
     '7bea20723ec8f21d21a7b9c1d4c92c8ae9aed5d4d678eac9d414a8da779608da', (
         (
          (
           '\n'
           '                    rows += 1\n'
          ),
          (
           '\n'
           '                    rows += 2\n'
          ),
         ),
         (
          (
           '\n'
           '                        peak[h] = max(peak[h], (votes >> (8*h)) & 255)\n'
          ),
          (
           '\n'
           '                        peak[h] = max(peak[h], (votes >> (8*h)) & 1)\n'
          ),
         ),
     )),
    ('dot', 'dot((1,-3,7),(2,5,-11))',
     '24368442272dc5f3202b781776989fd947e98b86418d7ee95908d03091f54f57', (
         (
          (
           '\n'
           '    return sum(x*y for x, y in zip(a, b))\n'
          ),
          (
           '\n'
           '    return sum(x+y for x, y in zip(a, b))\n'
          ),
         ),
         (
          (
           '\n'
           '    return sum(x*y for x, y in zip(a, b))\n'
          ),
          (
           '\n'
           '    return sum(x*y for x, y in zip(a, b[::-1]))\n'
          ),
         ),
     )),
    ('diff', 'diff((3,7,11),(1,-5,4),3)',
     '26f884312ea00d23d275695c4e4348d6579dcd237564fb68e7c9b99ded126a9d', (
         (
          (
           '\n'
           '    return tuple(x-k*y for x, y in zip(a, b))\n'
          ),
          (
           '\n'
           '    return tuple(x+k*y for x, y in zip(a, b))\n'
          ),
         ),
         (
          (
           '\n'
           '    return tuple(x-k*y for x, y in zip(a, b))\n'
          ),
          (
           '\n'
           '    return tuple(x-k for x, y in zip(a, b))\n'
          ),
         ),
     )),
    ('reduce3', 'tuple(reduce3(*kernel(p,5)[2]) for p in (5,13,17))',
     '3799ac4551ec1c4125b89a2c3e5a6579235b7716fe226b014d268a087a0bb5fe', (
         (
          (
           '\n'
           '        if 4*bb < 3*aa:\n'
          ),
          (
           '\n'
           '        if 4*bb < aa:\n'
          ),
         ),
         (
          (
           '\n'
           '        if 4*(aa*dot(c, c)-ac*ac) < 3*d:\n'
          ),
          (
           '\n'
           '        if 4*(aa*dot(c, c)-ac*ac) < d:\n'
          ),
         ),
     )),
    ('kernel', 'tuple(kernel(p,4) for p in (5,13,17))',
     'de9f2b6ab98173c8e603c748efdc5ec52777c8553483e66ea21da00c5872e7f0', (
         (
          (
           '\n'
           '    bs = (2, 3, 7 if p == 5 else 5)\n'
          ),
          (
           '\n'
           '    bs = (2, 3, 7 if p == 5 else 11)\n'
          ),
         ),
         (
          (
           '\n'
           '    return P, (t[i], t[j], t[k]), ((P, 0, 0), ((-t[j]*u) % P, 1, 0), ((-t[k]*u) % P, 0, 1))\n'
          ),
          (
           '\n'
           '    return P, (t[i], t[j], t[k]), ((P, 0, 0), ((-t[j]*u) % P, 1, 0), ((t[k]*u) % P, 0, 1))\n'
          ),
         ),
     )),
    ('separated', 'tuple(separated(P,t,reduce3(*h),r) for P,t,h in (kernel(p,4) for p in (5,13,17,29)) for r in range(1,160))',
     'ed5995b1e01f7d904168b5d7d955190d9a6a24492a05ad64ed47e4ec4e56de10', (
         (
          (
           '\n'
           '    return aa > q and d > q*aa and P*P > q*d\n'
          ),
          (
           '\n'
           '    return aa > 4*q and d > q*aa and P*P > q*d\n'
          ),
         ),
         (
          (
           '\n'
           '    return aa > q and d > q*aa and P*P > q*d\n'
          ),
          (
           '\n'
           '    return aa > q and d > q*aa and P > q*d\n'
          ),
         ),
         (
          (
           '\n'
           '    need(all(dot(form, x) % P == 0 for x in rows), "not in the fixed kernel")\n'
          ),
          (
           '\n'
           '    need(True, "not in the fixed kernel")\n'
          ),
         ),
         (
          (
           '\n'
           '    need(abs(det) == P, "wrong index")\n'
          ),
          (
           '\n'
           '    need(abs(det) >= P, "wrong index")\n'
          ),
         ),
     )),
    ('cap_prime', 'tuple(cap_prime(p,r) for p in (5,13,17,29) for r in (3,15,113,2000))',
     '79e750cb0d5b24de0557a2dd0075e897258eb3b84ed07adf6bf1821bd332120e', (
         (
          (
           '\n'
           '            return e\n'
          ),
          (
           '\n'
           '            return e+1\n'
          ),
         ),
         (
          (
           '\n'
           '    while p**m < radius**3:\n'
          ),
          (
           '\n'
           '    while p**m < radius**4:\n'
          ),
         ),
     )),
    ('compress', 'compress(103,primes4(173),7)',
     '23eaf7830fbad9860ede4ef90a7bb053082244f31723dd950674da78772d042a', (
         (
          (
           '\n'
           '    total = sum(lengths[:maxsize])\n'
          ),
          (
           '\n'
           '    total = sum(lengths[:maxsize-1])\n'
          ),
         ),
         (
          (
           '\n'
           '    return total, (total+8)//2\n'
          ),
          (
           '\n'
           '    return total, (total+6)//2\n'
          ),
         ),
     )),
    ('candidates', 'tuple(sorted(candidates(32)))',
     '34f70b6d0cda8805f5d9dfcdc1ae52d1d48b5311e58c81f31114814998f810ef', (
         (
          (
           '\n'
           '                e = tab.get(((r+29)//30)*h3 % L)\n'
          ),
          (
           '\n'
           '                e = tab.get(((r+28)//30)*h3 % L)\n'
          ),
         ),
         (
          (
           '\n'
           '                    w = p3 << e\n'
          ),
          (
           '\n'
           '                    w = p3 << (e+1)\n'
          ),
         ),
     )),
    ('smoothmask', 'tuple(smoothmask(w,2*5*13*17*29) for w in range(1,80))',
     'd4d0a7f848cfaba0d023822e22d5b8d3195c435171fac72ceebe4e6deea2e1d1', (
         (
          (
           '\n'
           '        if v == 1:\n'
          ),
          (
           '\n'
           '        if v == 2:\n'
          ),
         ),
         (
          (
           '\n'
           '            ans |= 1 << i\n'
          ),
          (
           '\n'
           '            ans |= 1 << (3-i)\n'
          ),
         ),
     )),
    ('census', 'census(32)',
     'b3c2df1d7daffda4890da792645a9ca2ea9a921ca623f0e9a7d772d2d43a0a3a', (
         (
          (
           '\n'
           '        sums += w % 1000003\n'
          ),
          (
           '\n'
           '        sums += w % 100003\n'
          ),
         ),
         (
          (
           '\n'
           '        n += 1\n'
          ),
          (
           '\n'
           '        n += 2\n'
          ),
         ),
     )),
    ('tiny', 'tiny()',
     '429e4d968865ad681ca1e751a5f6cd2550792ec66e187582e2da0e58f0946cd6', (
         (
          (
           '\n'
           '        if votes >= 4:\n'
          ),
          (
           '\n'
           '        if votes >= 3:\n'
          ),
         ),
         (
          (
           '\n'
           '    return tuple(wins), 4**4 > 43\n'
          ),
          (
           '\n'
           '    return tuple(wins), 3**3 > 43\n'
          ),
         ),
     )),
    ('ceil', 'tuple(ceil(Fraction(x, 7)) for x in range(-15,16))',
     '4416dd9f4d5ee468bf63136b6aede804480ffb7951b040ef00d9fd5ee83b7272', (
         (
          (
           '\n'
           '    return -((-q.numerator)//q.denominator)\n'
          ),
          (
           '\n'
           '    return -((q.numerator)//q.denominator)\n'
          ),
         ),
         (
          (
           '\n'
           '    return -((-q.numerator)//q.denominator)\n'
          ),
          (
           '\n'
           '    return -((-q.numerator)//q.denominator+1)\n'
          ),
         ),
     )),
    ('subranges', 'tuple(subranges(1329))',
     'f5c075965b14c8f68975c0f7123a07dd6aa4a5fa46dece97fd4c5c3280ef39c0', (
         (
          (
           '\n'
           '        bins=min(256,b)\n'
          ),
          (
           '\n'
           '        bins=min(128,b)\n'
          ),
         ),
         (
          (
           '\n'
           '            hi=min(K+1,lo+b//bins)\n'
          ),
          (
           '\n'
           '            hi=min(K,lo+b//bins)\n'
          ),
         ),
     )),
    ('weight', '(weight(1910,4),weight(1910,12),weight(601,4))',
     '100d6b116355db9aaa7f88d9dd1d1749df9852c1187f461f19f00ded1355821b', (
         (
          (
           '\n'
           '        z=tab[((1-first)%modulus)//2::modulus//2].count(1)\n'
          ),
          (
           '\n'
           '        z=tab[((3-first)%modulus)//2::modulus//2].count(1)\n'
          ),
         ),
         (
          (
           '\n'
           '        out+=ceil(Fraction(z*(hi-1)*b*10**6,693147*((e-1)*b+lo)))\n'
          ),
          (
           '\n'
           '        out+=ceil(Fraction(z*hi*b*10**6,693147*((e-1)*b+lo)))\n'
          ),
         ),
     )),
    ('log_bounds_a777', '(log_bounds_a777(2),log_bounds_a777(6))',
     '1aba8170629bc64b397498a0e118534d28a43c4886d275c19a79752b5c1085da', (
         (
          (
           '\n'
           '    for k in range(80):\n'
          ),
          (
           '\n'
           '    for k in range(79):\n'
          ),
         ),
         (
          (
           '\n'
           '    return low, low + 2*a*Fraction(1,161)*Fraction((1-z2).denominator, (1-z2).numerator)\n'
          ),
          (
           '\n'
           '    return low, low + 2*a*Fraction(1,163)*Fraction((1-z2).denominator, (1-z2).numerator)\n'
          ),
         ),
     )),
    ('verify_constants_a777', 'verify_constants_a777()',
     '3cbc87c7681f34db4617feaa2c8801931bc5e42d8d0f560e756dd4cd92885f18', (
         (
          (
           '\n'
           '    if 16*e_upper >= Fraction(43492512, 10**6):\n'
          ),
          (
           '\n'
           '    if 16*e_upper >= Fraction(43492500, 10**6):\n'
          ),
         ),
         (
          (
           '\n'
           '    return log_bounds_a777(2)[0] > Fraction(693147, 10**6)\n'
          ),
          (
           '\n'
           '    return log_bounds_a777(2)[0] > Fraction(693148, 10**6)\n'
          ),
         ),
     )),
    ('yu_constant_a777', 'yu_constant_a777()',
     '2e702299e835c3ebf256a1a9350e01b46ec360445a9d503f154d6424a6d5c522', (
         (
          (
           '\n'
           '    terms = (Fraction(43492512,10**6)**8, Fraction(15588458,10**6), Fraction(1791760,10**6),\n'
          ),
          (
           '\n'
           '    terms = (Fraction(43492512,10**6)**7, Fraction(15588458,10**6), Fraction(1791760,10**6),\n'
          ),
         ),
         (
          (
           '\n'
           '             Fraction(693148,10**6)**2, Fraction(1098613,10**6), Fraction(1609438,10**6))\n'
          ),
          (
           '\n'
           '             Fraction(693148,10**6)**3, Fraction(1098613,10**6), Fraction(1609438,10**6))\n'
          ),
         ),
     )),
    ('j_threshold_a777', 'tuple(j_threshold_a777(C,T,e) for C in (10,23,995) for T in (10,80061049) for e in (3,5))',
     'eb842f8c251b873903cbd96688a69b95d642795e4d0d2ed9716fe99c69883143', (
         (
          (
           '\n'
           '    while 2**(J+1) <= 7+C*T*(J+extra):\n'
          ),
          (
           '\n'
           '    while 2**J <= 7+C*T*(J+extra):\n'
          ),
         ),
         (
          (
           '\n'
           '    while 2**(J+1) <= 7+C*T*(J+extra):\n'
          ),
          (
           '\n'
           '    while 2**(J+1) <= 7+C*T*(J+extra+10):\n'
          ),
         ),
     )),
    ('survivors', '(survivors(7),survivors(31))',
     'e72d373e58f02dfa52737f1c140f1f3a4e0222f8ed329f89b7a622d85241e0d9', (
         (
          (
           '\n'
           '            f = p-i-3\n'
          ),
          (
           '\n'
           '            f = p-i-2\n'
          ),
         ),
         (
          (
           '\n'
           '            u, v = f*u, u+f*v\n'
          ),
          (
           '\n'
           '            u, v = f*u, u+v\n'
          ),
         ),
     )),
    ('adaptive', 'tuple(adaptive(n,y) for n,y in ((1,7),(31,19),(42,13)))',
     '71f5c2444354c0d90fcb6a3dfc210fa8a2e152536ecdb8ad6ac1c4a97d89413e', (
         (
          (
           '\n'
           '        start = (-n) % p\n'
          ),
          (
           '\n'
           '        start = n % p\n'
          ),
         ),
         (
          (
           '\n'
           '        for j in range(start, y, p):\n'
          ),
          (
           '\n'
           '        for j in range(start, y, 2*p):\n'
          ),
         ),
     )),
)


def mutations():
    import ast, hashlib
    src = Path(__file__).read_bytes().decode("utf-8", errors="replace").split("# END PRODUCTION")[0]
    tree = ast.parse(src)
    prod_funcs = {n.name for n in tree.body if isinstance(n, ast.FunctionDef) and n.name != "need"}
    covered = {name for name, _, _, _ in MUTATIONS}
    need(prod_funcs == covered, "uncovered production funcs: " + str(sorted(prod_funcs - covered)))
    check_separated_guards(globals())
    killed = 0
    for name, expr, signature, pairs in MUTATIONS:
        baseline = repr(eval(expr, globals())).encode("utf-8")
        need(hashlib.sha256(baseline).hexdigest() == signature, "baseline: "+name)
        for old, new in pairs:
            need(src.count(old) == 1, "nonunique: "+name)
            env = {"__name__": "fixed_certificate"}
            exec(compile(src.replace(old, new), "<mutant>", "exec"), env)
            env["CheckError"] = CheckError
            try:
                if name == "separated":
                    check_separated_guards(env)
                got = repr(eval(expr, env)).encode("utf-8")
                need(hashlib.sha256(got).hexdigest() == signature, "wrong value")
            except CheckError:
                killed += 1
                continue
            raise CheckError("survived: "+name)
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    need(len(primes4(1910)) == 141, "small board")
    need(all(prod(factors(x)) == x**12+64 for x in range(64)), "identity")
    need(support(120,1910,1) == (115200,(44,44,20,20)), "per-cell upper bounds")
    print("A111 compatible cells 115200; support above 5 at most 44,44,20,20.")
    radius = (1<<72)+1
    answers = []
    for i in range(5):
        total, b = compress(radius, primes4(1910), 45)
        answers.append((total, b))
        radius = 2*b+1
    need(answers == [(10235,5121),(2355,1181),(1953,980),(1944,976),(1944,976)], "height cascade")
    print("A111 root log2 bounds: 5121,1181,980,976,976.")
    n, checksum, bad = census(977)
    need((n,checksum,bad) == (257896,128860106652,((1,15),)), "finite all-cell closure")
    need(tiny() == ((),True), "small exception")
    print("A111 w<2^977: 257896 roots; 257895 fixed-column successes; only n=1 exceptional.")
    C = yu_constant_a777()
    need(C == 303787474701063 and verify_constants_a777(), "Yu rational constants")
    for mod,extra,target in ((4,3,(9190903,80058655267055,100)),(12,5,(4594970,40026383387235,99))):
        num,T = weight(341718740, mod)
        J = j_threshold_a777(C,T,extra)
        need((num,T,J) == target and 2**J > C*T, "weighted sieve")
    print("A777 thresholds: 100,99; combined with D64/D72 gives 100.")
    need(survivors(29) == (293760,537072,6469693230), "board 29")
    need(survivors(31) == (5287680,9961056,200560490130), "board 31")
    adaptive_check()
    print("W4 board no-collision counts 830832,15248736; adaptive radical regressions OK.")
    ds = [offsets(*abc) for abc in ((1,1,1),(7,7,7),(5,9,5),(11,3,11))]
    need(ds == [(1920,()),(341718750,()),(125971200000,()),(42187500000,())], "binomial shifts")
    m = mutations()
    need(m == 54, "negative controls")
    print("54 unique production mutations rejected. Proof bounds are not a global solution.")


if __name__ == "__main__":
    main()
