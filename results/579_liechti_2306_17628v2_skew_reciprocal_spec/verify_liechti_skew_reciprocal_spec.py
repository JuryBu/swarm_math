import sys
from math import gcd
from functools import reduce



def div(p, q):
    a = list(p)
    for i in range(len(p) - len(q) + 1):
        t = a[i]
        for j in range(1, len(q)):
            a[i + j] -= t * q[j]
    k = len(p) - len(q) + 1
    return tuple(a[:k]) if not any(a[k:]) else ()


def cyclo(d):
    cs = {}
    for m in range(1, 2 * d * d + 1):
        if sum(gcd(i, m) == 1 for i in range(1, m + 1)) > d:
            continue
        p = (1,) + (0,) * (m - 1) + (-1,)
        for t, q in cs.items():
            if m % t == 0:
                p = div(p, q)
        cs[m] = p
    return tuple(cs.values())


def unit(p, cs):
    for q in cs:
        while len(p) >= len(q):
            v = div(p, q)
            if not v:
                break
            p = v
    return len(p) == 1


def disk(p, a, b):
    d = len(p) - 1
    v = [x * a ** (d-i) * b ** i for i, x in enumerate(p)]
    while len(v) > 1:
        h, t = v[0], v[-1]
        if abs(t) >= h:
            return False
        w = [h*x - t*y for x, y in zip(v[:-1], v[:0:-1])]
        f = reduce(gcd, w)
        v = [x // f for x in w]
    return True


def bound(d, e, a, b, k):
    x, y = a ** k, b ** k
    return d * (x*x + e**k * y*y) // (2*x*y)


def candidates(g, e, a, b):
    d = 2*g
    bounds = [bound(d, e, a, b, k) for k in range(1, 3*d+1)]
    cs = cyclo(d)
    counts = [0, 0, 0]
    winners = []

    def rec(p, s):
        k = len(p)
        lead = sum(p[i] * s[k-1-i] for i in range(1, k))
        lo = -((bounds[k-1]+lead) // k)
        hi = (bounds[k-1]-lead) // k
        for v in range(lo, hi+1):
            q = p + (v,)
            s1 = s + (-lead-k*v,)
            if k < g:
                rec(q, s1)
                continue
            for t in (-1, 1):
                if v != t * e**g * v:
                    continue
                f = q + tuple(t * e**j * p[j] for j in reversed(range(g)))
                counts[0] += 1
                u = list(s1)
                for j in range(g+1, len(bounds)+1):
                    z = -sum(f[i] * u[j-1-i] for i in range(1, min(j, d+1)))
                    if j <= d:
                        z -= j * f[j]
                    if abs(z) > bounds[j-1]:
                        break
                    u.append(z)
                else:
                    if disk(f, a, b):
                        counts[1] += 1
                        if not unit(f, cs):
                            counts[2] += 1
                            winners.append(f)

    rec((1,), ())
    return counts, winners

def check(ok, label):
    if not ok:
        raise ValueError(label)


def twist(p):
    return tuple(x * (-1)**i for i, x in enumerate(p))


def mul(p, q):
    a = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i+j] += x*y
    return tuple(a)


ROWS = (
    (1, 1, 171576, 8, 8, (1,-3,1)),
    (1,-1, 106040, 4, 4, (1,-1,-1)),
    (2, 1, 100875, 54, 26, (1,-1,3,-1,1)),
    (2,-1, 86002, 16, 8, (1,-1,-1,1,1)),
    (3, 1, 86617, 508, 80, (1,-2,2,-1,2,-2,1)),
    (3,-1, 76939, 28, 12, (1,0,0,-1,0,0,-1)),
    (4, 1, 76631, 4076, 226, (1,0,0,-1,1,-1,0,0,1)),
    (4,-1, 76939, 404, 28, (1,0,0,-1,0,0,-1)),
    (5, 1, 73775, 41920, 586, (1,0,1,-1,0,-1,0,-1,1,0,1)),
    (5,-1, 72157, 244, 40, (1,0,0,0,0,-1,0,0,0,0,-1)),
    (6, 1, 72618, 465486, 1422, (1,-1,1,0,-1,1,-1,1,-1,0,1,-1,1)),
    (6,-1, 71751, 6480, 80, (1,0,0,-1,0,0,-1,0,0,1,0,0,1)),
)


def certify(rows, verbose):
    for g,e,h,n,k,p in rows:
        c, w = candidates(g,e,h,65536)
        target = {p,twist(p)}
        if (g,e) == (4,-1):
            target = {mul(f,(1,0,b)) for f in target for b in (-1,1)}
        check(set(w) == target, 'extremal orbit')
        check(c == [n,k,len(target)], 'exhaustive tally')
        for f in target:
            check(not disk(f,h-1,65536) and disk(f,h,65536), 'isolator')
        if verbose:
            print(g,e,h,n,k,len(target),','.join(map(str,p)))
    for a,b in zip(ROWS[::2],ROWS[1::2]):
        check((a[2] < b[2]) == (a[0] == 4), 'winner table')


def probe():
    q = (1,1,1)
    p = (1,0,0,-1)
    check(div(p,q) == (1,-1) and not div((1,0,1),q), 'monic division')
    check(mul(q,(1,-1)) == p and twist(p) == (1,0,0,1), 'coefficient actions')
    check(len(cyclo(4)) == 9, 'totient sieve')
    check(unit((1,-2,1),cyclo(2)) and not unit((1,-3,1),cyclo(2)), 'cyclotomic test')
    check(not disk((1,-2),2,1) and disk((1,-2),5,2), 'disk boundary')
    check(disk((1,0,2),3,2) and not disk((1,0,2),4,3), 'complex circle')
    check([bound(8,-1,6,5,k) for k in (1,2,3,4)] == [1,8,4,10], 'annular trace')
    certify(ROWS[:6], False)


# Physical edits of mathematical expressions precede this marker.
MUTATIONS = (
    ('a[i + j] -= t * q[j]', 'a[i + j] += t * q[j]'),
    ('not any(a[k:])', 'not any(a[k-1:])'),
    ('gcd(i, m) == 1', 'gcd(i, m) == 2'),
    ('return len(p) == 1', 'return len(p) == 2'),
    ('while len(p) >= len(q):', 'while len(p) > len(q):'),
    ('a ** (d-i) * b ** i', 'b ** (d-i) * a ** i'),
    ('if abs(t) >= h:', 'if abs(t) + 1 >= h:'),
    ('h*x - t*y', 'h*x + t*y'),
    ('zip(v[:-1], v[:0:-1])', 'zip(v[:-1], v[:-1])'),
    ('x*x + e**k * y*y', 'x*x - e**k * y*y'),
    ('(2*x*y)', '(3*x*y)'),
    ('s[k-1-i]', 's[i-1]'),
    ('bounds[k-1]+lead', 'bounds[k-1]-lead'),
    ('bounds[k-1]-lead', 'bounds[k-1]+lead'),
    ('range(lo, hi+1)', 'range(lo+1, hi+1)'),
    ('-lead-k*v', 'lead-k*v'),
    ('for t in (-1, 1):', 'for t in (1,):'),
    ('v != t * e**g * v', 'v != t * e**(g+1) * v'),
    ('t * e**j * p[j]', 't * p[j]'),
    ('u[j-1-i]', 'u[i-1]'),
    ('z -= j * f[j]', 'z += j * f[j]'),
    ('if not unit(f, cs):', 'if unit(f, cs):'),
    ('x * (-1)**i', 'x * (-1)**(i+1)'),
    ('a[i+j] += x*y', 'a[i+j] -= x*y'),
    ('disk(f,h-1,65536)', 'disk(f,h+1,65536)'),
)


def mutate():
    from pathlib import Path
    import subprocess
    import tempfile
    source = Path(__file__).read_bytes()
    head, tail = source.split(b'# Physical edits',1)
    killed = 0
    with tempfile.TemporaryDirectory() as d:
        for i,(x,y) in enumerate(MUTATIONS,1):
            a,b = x.encode('ascii'),y.encode('ascii')
            check(head.count(a) == 1, 'mutation site ' + str(i))
            mod = head.replace(a,b) + b'# Physical edits' + tail
            file = Path(d).joinpath('edit_%02d.py' % i)
            file.write_bytes(mod)
            cmd = [sys.executable, '-B', '-S']
            if not __debug__:
                cmd.append('-O')
            proc = subprocess.run(cmd+[str(file),'--probe'],capture_output=True,timeout=45)
            check(proc.returncode == 7 and b'CHECK FAILED:' in proc.stderr, 'survivor ' + str(i))
            killed += 1
    print('Physical mathematical edits killed:',killed)


def main():
    for f in (sys.stdout,sys.stderr):
        f.reconfigure(encoding='utf-8',newline='\n')
    mode = sys.argv[1:]
    if mode == ['--probe']:
        probe()
    elif mode in ([],['--mutate']):
        probe()
        certify(ROWS,True)
        if mode:
            mutate()
    else:
        raise ValueError('unknown mode')


if __name__ == '__main__':
    try:
        main()
    except ValueError as err:
        print('CHECK FAILED:',err,file=sys.stderr)
        sys.exit(7)

