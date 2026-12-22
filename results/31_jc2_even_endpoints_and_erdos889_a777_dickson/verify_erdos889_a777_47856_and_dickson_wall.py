"""Self-contained integer certificates for the W=40 height and W=4 profiles."""
import itertools
import math
import sys
from pathlib import Path

PS = (2, 3, 5, 7, 11, 13, 17, 19, 23)
M = 223092870
PH = ((1, 1, 1), (7, 7, 7), (5, 9, 5), (11, 3, 11))


class CheckError(Exception):
    pass


def geometry(phase):
    a, b, c = phase
    h = 2 ** a * 3 ** b * 5 ** c
    scale = 2 ** ((a + 6) // 12)
    d = 64 * h // scale ** 12
    return h, scale, d, d - 10


def factors(x):
    f = (x - 1) ** 2 + 1
    g = (x + 1) ** 2 + 1
    c = (x * x - x) ** 2 + (x - 2) ** 2
    d = (x * x + x) ** 2 + (x + 2) ** 2
    return f, g, c, d


def wheel(k):
    period = 4 * 3 * 5 * 7 * 11 * 13
    rep = [a for a in range(1, period, 4) if math.gcd(a, period) == 1]
    q, r = divmod(k, period)
    return q * len(rep) + sum(a <= r for a in rep) - 1 + sum(p <= k for p in (5, 13))


def yu3():
    # Rational upper bounds for (16e)^8, 3^(5/2), log6 log2 and h(2)h(3)h(5).
    num = 44 ** 8 * 9 * 7 * 9 * 7 * 7 * 11 * 81
    den = 4 * 5 * 10 * 10 * 10 * 50
    return (num + den - 1) // den


def threshold(K):
    N = wheel(K)
    den = 2 * (K.bit_length() - 1)
    T = (3 * K * N + den - 1) // den
    A = yu3() * T
    j = 1
    while True:
        U = 1 << (j - 1)
        if U > A and 10 * U >= 60 + A * (40 + 7 * (j - 1)):
            return N, T, A, j
        j += 1


def residues(ps):
    mod, states = 1, [(0, 0)]
    counts = []
    for p in ps:
        pats = [sum(1 << j for j in range((-r) % p, p + 3, p)) for r in range(p)]
        more = []
        for r, mask in states:
            for z in range(r, mod * p, mod):
                b = pats[z % p]
                if not (mask & b):
                    more.append((z, b | mask))
        states = more
        mod *= p
        counts.append(len(states))
    return counts, sorted(r for r, m in states)


def columns(r):
    out = []
    for j in range(26):
        ps = tuple(p for p in PS if (r + j) % p == 0)
        if sum(p > j - 3 for p in ps) == 1:
            out.append((j, math.prod(ps), len(ps), len(set(ps + (3,)))))
    return tuple(out)


def profile(rs):
    hist = {}
    bounds = [0, 0, 0]
    for r in rs:
        cs = columns(r)
        hist[len(cs)] = hist.get(len(cs), 0) + 1
        for j, rad, size, size3 in cs:
            bounds[0] = max(bounds[0], rad)
            bounds[1] = max(bounds[1], size)
            bounds[2] = max(bounds[2], size3)
    return sorted(hist.items()), tuple(bounds)


def high4(y):
    H = (69069 * y) ** 5
    K = 27 * H + 22
    A = (1 << 125) * y.bit_length() * K ** 2
    U = 4 * A * (A.bit_length() + 8)
    return H, K, A, U


def dickson(D):
    prod = math.prod(p for p in range(2, D + 1) if all(p % a for a in range(2, math.isqrt(p) + 1)))
    L = math.lcm(*range(1, D + 1)) * prod * M
    divs = [d for d in range(1, D + 1)]
    peaks = [sum(d % p == 0 and p > d - 4 for p in range(2, D + 1) if prod % p == 0 and all(p % a for a in range(2, math.isqrt(p) + 1))) for d in divs]
    return L, sum(peaks), tuple(d for d, k in zip(divs, peaks) if k == 1)


def witness(n):
    # Deliberately independent: exact divisor stripping for each column, no AP lane masks.
    primes = [p for p in range(2, 1010) if all(p % d for d in range(2, math.isqrt(p) + 1))]
    for j in range(512):
        x, known = n + j, 0
        for p in primes:
            if x % p == 0:
                known += int(p > max(0, j - 3))
                while x % p == 0:
                    x //= p
            if p >= max(0, j - 3) and known + int(x > 1) >= 3:
                return j
    return -1


L = M // 30
A = (1, 9699691, 38798761, 58198141)
H = 30 ** 7
B = (2, 3, 5)

def tabs(s,horizon):
    ps=[p for p in range(2,3002) if all(p%q for q in range(2,math.isqrt(p)+1)) and (p in PS or all(pow(b,12*s,p)==1 for b in B))]
    st=[]
    for p in ps:
        mask=[sum(1<<j for j in range(d,min(p+39,horizon),p) if j!=29) for d in range(p)]
        xy=[[pow(b,12*e,p) for e in range(s)] for b in B]
        st.append((p,mask,xy,H%p))
    return st


def hits(st,r,i,j,k):
    one=two=three=0
    for p,mask,xy,h in st:
        d=(-r)%p if p in PS else (29-h*xy[0][i]*xy[1][j]*xy[2][k])%p
        vote=mask[d]
        three |= two & vote
        two |= one & vote
        one |=vote
    return three


def short_rows():
    st=tabs(120,280)
    st2=tabs(240,616)
    orig=(1<<194)-1
    orb={1}
    for b in B:
        q=pow(b,1440,L)
        for t in tuple(orb):
            z=t*q%L
            while z not in orb:
                orb.add(z)
                z=z*q%L
    if len(orb) != 11:
        raise CheckError('orbit size')
    good={}
    for r in A:
        for z in orb:
            good.setdefault((r+29)//30*z%L,[]).append(r)
    w=[[pow(b,12*e,L) for e in range(120)] for b in B]
    cnt=un=unex=sub=subex=0
    for i,ai in enumerate(w[0]):
        for j,aj in enumerate(w[1]):
            b0=H//30*ai*aj%L
            for k,ak in enumerate(w[2]):
                for r in good.get(b0*ak%L,()):
                    cnt+=1
                    h=hits(st,r,i,j,k)
                    if not h&orig:
                        un+=1
                        unex+=not h
                        for a,b,c in itertools.product((0,120),repeat=3):
                            h2=hits(st2,r,i+a,j+b,k+c)
                            sub+=not h2&orig
                            subex+=not h2
    return cnt,un,unex,sub,subex


# END PRODUCTION


def sig(env, name):
    f = env[name]
    if name == 'short_rows':
        return f()
    if name == 'tabs':
        return tuple((p, mask, xy, h) for p, mask, xy, h in f(6, 51))
    if name == 'hits':
        st = env['tabs'](120, 280)
        return tuple(f(st, r, i, j, k) for r in A for i, j, k in ((2, 1, 7), (13, 7, 1), (0, 0, 54), (0, 0, 1)))
    if name == 'geometry':
        return tuple(f(c) for c in PH)
    if name == 'factors':
        return tuple(f(i) for i in (1, 2, 3, 11, 19))
    if name == 'wheel':
        return tuple(f(k) for k in (5, 13, 1909, 23999, 30031, 60061))
    if name == 'yu3':
        return f()
    if name == 'threshold':
        return tuple(f(k) for k in (5, 37, 1910, 341718740))
    if name == 'residues':
        cc, rs = f(PS[:5])
        return cc, rs
    if name == 'columns':
        return tuple(f(r) for r in (1, 9661, 13951, 2631181))
    if name == 'profile':
        return f((1, 9661, 12181, 13951, 2631181))
    if name == 'high4':
        return tuple(f(y) for y in (29, 31, 257))
    if name == 'dickson':
        return tuple(f(d) for d in (3, 7, 31))
    if name == 'witness':
        return tuple(f(n) for n in (1, 4, 5, 6, 12, 27, 29, 30, 31, 61, 79, 9661, 12181, 13951, M + 1))
    raise CheckError('unknown production function')


def require(truth, msg):
    if not truth:
        raise CheckError(msg)


def mutants():
    # Encoded uniquely so each original anchor occurs once in the whole file, never in a fixture.
    src = Path(__file__).read_bytes().decode('utf-8')
    core = src.split('# END PRODUCTION', 1)[0]
    for name, oldhex, newhex in MUT:
        old = bytes.fromhex(oldhex).decode('utf-8')
        new = bytes.fromhex(newhex).decode('utf-8')
        require(src.count(old) == 1 and core.count(old) == 1, (name, old))
        env = {}
        exec(compile(core.replace(old, new), '<mutant>', 'exec'), env)
        try:
            require(sig(env, name) == sig(globals(), name), 'production result changed')
        except CheckError:
            continue
        raise CheckError(('mutant survived', name, old, new))
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    gs = [geometry(p) for p in PH]
    require([g[3] for g in gs] == [1910, 341718740, 125971199990, 42187499990], 'geometry')
    for x in range(1, 66):
        fs = factors(x)
        require(math.prod(fs) == x ** 12 + 64 and (x < 8 or min(fs) >= x), 'identity or size')
        for a in range(4):
            for b in range(a):
                g = math.gcd(fs[a], fs[b])
                for p in (2, 3):
                    while g % p == 0:
                        g //= p
                require(g == 1, 'separation')
    caps = [threshold(g[3]) for g in gs]
    require([z[-1] for z in caps] == [71, 105, 122, 119], 'new caps')
    require(yu3() == 347758901108625 and wheel(1910) == 184, 'constants')
    short = short_rows()
    require(short == (115200, 6368, 6368, 50944, 50944), 'finite palette and horizons')
    cc, rs = residues(PS)
    require(cc == [2, 1, 1, 2, 9, 49, 412, 3868, 47856], 'CRT')
    props = profile(rs)
    require(props == ([(11, 17280), (12, 30576)], (69069, 5, 6)), 'saturation profile')
    for y in (29, 31, 43, 257):
        H, K, A, U = high4(y)
        require(K > 27 * H and U > 2 * A * A.bit_length() + 6 and 24 * U < (1 << (2 * A.bit_length())), 'growth')
    L, total, hit = dickson(31)
    require(total == len(hit) and all((L // d) % math.prod(PS) == 0 for d in range(1, 32)), 'admissibility')
    require(tuple(witness(n) for n in (1, 9661, 12181, 13951)) == (-1, -1, 2, -1), 'low spot')
    sample = (0, 11, 99999987, 100000000, 9999999999, 10000000000)
    for t in sample[1:]:
        for r in (1, 9661, 12181, 13951):
            require(witness(M * t + r) >= 0, 'large independent direct witness')
    print('W40 K/N/T/C/TailJ:', [(g[3], v[0], v[1], v[2], v[3]) for g, v in zip(gs, caps)])
    print('W40 palette/wide checks:', short)
    print('W40 standalone=', max(z[-1] for z in caps), 'combined=', max(caps[0][-1], caps[1][-1], 64, 72))
    print('W4 levels=', cc, 'saturation=', props, 'D31=', hit, 'finite-endpoint samples=20')
    print('production source mutants killed:', mutants())


MUT = [
    ('tabs', '72616e676528642c6d696e28702b33392c686f72697a6f6e292c7029', '72616e676528642c6d696e28702b34302c686f72697a6f6e292c7029'),
    ('tabs', '6966206a213d3239', '6966206a213d3238'),
    ('hits', '7468726565207c3d2074776f202620766f7465', '7468726565207c3d206f6e65202620766f7465'),
    ('hits', '74776f207c3d206f6e65202620766f7465', '74776f207c3d206f6e65207c20766f7465'),
    ('short_rows', '72616e676528313230295d20666f72206220696e2042', '72616e676528313139295d20666f72206220696e2042'),
    ('short_rows', '68323d68697473287374322c722c692b612c6a2b622c6b2b6329', '68323d68697473287374322c722c692b612c6a2b622c286b2b632b31292532343029'),
    ('geometry', '282861202b203629202f2f20313229', '282861202b203429202f2f20313229'),
    ('geometry', '64202d203130', '64202d2039'),
    ('geometry', '3634202a2068202f2f207363616c65', '3332202a2068202f2f207363616c65'),
    ('factors', '2878202d203129202a2a2032202b2031', '2878202d203129202a2a2032202d2031'),
    ('factors', '2878202a2078202b207829202a2a2032', '2878202a2078202d207829202a2a2032'),
    ('wheel', '73756d2861203c3d207220666f72206120696e2072657029', '73756d2861203c207220666f72206120696e2072657029'),
    ('wheel', '73756d2870203c3d206b20666f72207020696e2028352c2031332929', '73756d2870203c3d206b20666f72207020696e2028352c2929'),
    ('wheel', '72616e676528312c20706572696f642c203429', '72616e676528312c20706572696f642c203229'),
    ('yu3', '3434202a2a2038202a2039', '3433202a2a2038202a2039'),
    ('yu3', '3130202a203130202a203530', '3130202a203130202a203531'),
    ('threshold', '33202a204b202a204e202b2064656e', '32202a204b202a204e202b2064656e'),
    ('threshold', '55203d2031203c3c20286a202d203129', '55203d2031203c3c206a'),
    ('threshold', '3430202b2037202a20286a202d203129', '3430202b2033202a20286a202d203129'),
    ('residues', '282d7229202520702c2070202b20332c2070', '282d7229202520702c2070202b20342c2070'),
    ('residues', '6966206e6f7420286d61736b20262062293a', '696620286d61736b20262062293a'),
    ('residues', '6d6f72652e617070656e6428287a2c2062207c206d61736b2929', '6d6f72652e617070656e6428287a2c20622929'),
    ('columns', '666f72206a20696e2072616e6765283236293a', '666f72206a20696e2072616e6765283232293a'),
    ('columns', '73756d2870203e206a202d203320666f72207020696e20707329', '73756d2870203e3d206a202d203320666f72207020696e20707329'),
    ('columns', '6c656e28736574287073202b2028332c292929', '6c656e28736574287073202b2028322c292929'),
    ('profile', '686973742e676574286c656e286373292c203029202b2031', '686973742e676574286c656e286373292c203029202b2032'),
    ('profile', '6d617828626f756e64735b325d2c2073697a653329', '6d617828626f756e64735b325d2c2073697a6529'),
    ('high4', '283639303639202a207929202a2a2035', '283639303639202a207929202a2a2034'),
    ('high4', '2831203c3c2031323529202a20792e6269745f6c656e6774682829', '2831203c3c2031323429202a20792e6269745f6c656e6774682829'),
    ('high4', '34202a2041202a2028412e6269745f6c656e6774682829202b203829', '33202a2041202a2028412e6269745f6c656e6774682829202b203829'),
    ('dickson', '6d6174682e6c636d282a72616e676528312c2044202b20312929202a2070726f64202a204d', '6d6174682e6c636d282a72616e676528312c2044202b20312929202a204d'),
    ('dickson', '70203e2064202d2034', '70203e3d2064202d2034'),
    ('witness', '70203e206d617828302c206a202d203329', '70203e3d206d617828302c206a202d203329'),
    ('witness', '6b6e6f776e202b20696e742878203e203129203e3d2033', '6b6e6f776e202b20696e742878203e203129203e3d2032'),
    ('witness', '72657475726e206a0a2020202072657475726e202d31', '72657475726e206a202b20310a2020202072657475726e202d31'),
]


if __name__ == '__main__':
    main()
