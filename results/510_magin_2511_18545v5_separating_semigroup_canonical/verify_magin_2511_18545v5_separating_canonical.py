import itertools
import sys
from fractions import Fraction as Q

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(p):
    if not p:
        raise ValueError("certificate mismatch")


def det(m):
    if not m:
        return 1
    return sum((-1)**i * a * det([r[:i] + r[i+1:] for r in m[1:]]) for i, a in enumerate(m[0]) if a)


def add(*ps):
    d = {}
    for p in ps:
        for ij, c in p.items():
            d[ij] = d.get(ij, 0) + c
    return {k: v for k, v in d.items() if v}


def mul(p, q):
    return add(*[{(i+k, j+l): a*b} for (i, j), a in p.items() for (k, l), b in q.items()])


def scale(p, a):
    return {ij: a*c for ij, c in p.items()}


def deriv(p, k):
    return {(i-(k == 0), j-(k == 1)): c*(i, j)[k] for (i, j), c in p.items() if (i, j)[k]}


def ev(p, u, v):
    return sum(c*u**i*v**j for (i, j), c in p.items())


def coeff(p, k, x, deg):
    return [sum(c*x**ij[k] for ij, c in p.items() if ij[1-k] == l) for l in range(deg, -1, -1)]


def resultant(f, c, k, x):
    a = coeff(f, k, x, 2)
    b = coeff(c, k, x, 3)
    m = [[0]*i + a + [0]*(2-i) for i in range(3)]
    m += [[0]*i + b + [0]*(1-i) for i in range(2)]
    return det(m)


def geometry():
    m = [[64, 38, -320], [38, 144, -360], [-320, -360, 576]]
    need(det(m) == -9808128)
    minors = [det([[m[i][j] for j in s] for i in s]) for s in itertools.combinations(range(3), 2)]
    need(minors == [7772, -65536, -46656])
    need([m[i][i] for i in range(3)] == [64, 144, 576])
    u = {(1, 0): 1}
    v = {(0, 1): 1}
    one = {(0, 0): 1}
    xs = [u, v, one]
    f = add(*(scale(mul(p, q), m[i][j]) for i, p in enumerate(xs) for j, q in enumerate(xs)))
    fu = deriv(f, 0)
    fv = deriv(f, 1)
    h = add(scale(u, 4), v, scale(one, -4))
    t1 = mul(mul(u, fu), add(h, scale(v, -2)))
    t2 = mul(mul(v, fv), add(h, scale(u, -8)))
    jc = scale(add(t1, scale(t2, -1)), 2)
    need(all(a % 16 == 0 for a in jc.values()))
    c = {ij: a//16 for ij, a in jc.items()}
    need(c[(3, 0)] == 64)
    need(c[(2, 1)] == 60)
    need(c[(1, 2)] == 125)
    need(c[(0, 3)] == -36)
    need(c[(2, 0)] == -384)
    need(c[(1, 1)] == -280)
    need(c[(0, 2)] == 234)
    need(c[(1, 0)] == 320)
    need(c[(0, 1)] == -360)
    for s in range(-6, 7):
        need(resultant(f, c, 0, s) == 684785664*s*(s-1)*(223*s*s+270*s+729))
        need(resultant(f, c, 1, s) == 304349184*s*(s-4)*(223*s*s-320*s+1024))
    need(320**2-4*223*1024 < 0)
    need([ev(f, i, j) for i, j in ((0, 0), (1, 4))] == [576, -272])
    for i in range(12):
        need(ev(f, i, 0) == 64*(i-1)*(i-9))
        need(ev(f, 0, i) == 144*(i-1)*(i-4))
        a = 64+76*i+144*i*i
        b = -640-720*i
        need(ev(f, 3, 3*i) == a*9+b*3+576)
        need(b*b-4*a*576 == 256*(729*i*i+2916*i+1024))
    du = Q(-ev(fv, 1, 0), ev(fu, 1, 0))
    dv = Q(-ev(fu, 0, 4), ev(fv, 0, 4))
    need(du == Q(-161, 128))
    need(dv == Q(7, 9))
    for x in (-1, 1):
        need((4*du+1)*x == Q(-129*x, 32))
    for y in (-2, 2):
        need((4+dv)*Q(1, y) == Q(43, 9*y))
    need([ev(h, i, j) for i, j in ((1, 0), (0, 4), (9, 0), (0, 1))] == [0, 0, 32, -3])


def perm(n, cycles):
    p = list(range(n))
    for c in cycles:
        for i, x in enumerate(c):
            p[x] = c[(i+1) % len(c)]
    return tuple(p)


def times(a, b):
    return tuple(a[x] for x in b)


def inv(a):
    return tuple(a.index(x) for x in range(len(a)))


def orbit(a, start):
    seq = [start]
    while a[seq[-1]] != start:
        x = a[seq[-1]]
        need(x not in seq)
        seq.append(x)
    return seq


def parts(n, lo=1):
    if not n:
        yield ()
    for t in range(lo, n+1):
        for tail in parts(n-t, t):
            yield (t,) + tail


def witness(lengths):
    n = sum(lengths)
    cycles = []
    start = 0
    for a in lengths:
        cycles.append(list(range(start, start+a)))
        start += a
    unit = tuple(range(n))
    pieces = []
    even = []
    for c in cycles:
        if len(c) % 2:
            pieces.append(([c[0]], [c]))
        else:
            even.append(c)
    need(len(even) % 2 == 0)
    for u, v in zip(even[::2], even[1::2]):
        pieces.append(([u[0], v[0], u[1], v[1]], [u, v]))
    a = b = unit
    root = None
    for base, cs in pieces:
        aa = bb = perm(n, [base])
        for c in cs:
            i = 1 if len(c) % 2 else 2
            while i < len(c):
                old, p, q = c[i-1:i+2]
                aa = times(aa, perm(n, [[bb[old], q, p]]))
                bb = times(bb, perm(n, [[old, q, p]]))
                i += 2
        if root is None:
            root = base[0]
            a, b = aa, bb
        else:
            t = perm(n, [[root, base[0]]])
            a = times(times(a, aa), t)
            b = times(t, times(b, bb))
    target = perm(n, cycles)
    need(times(a, b) == target)
    ca = orbit(inv(a), 0)
    cb = orbit(b, 0)
    need(len(ca) == len(cb) == n)
    conj = tuple(cb[ca.index(x)] for x in range(n))
    need(times(times(times(a, conj), inv(a)), inv(conj)) == target)


def main():
    geometry()
    counts = []
    for n in range(1, 19):
        pp = list(parts(n))
        need(len(set(pp)) == len(pp))
        good = [p for p in pp if (n-len(p)) % 2 == 0]
        for p in good:
            witness(p)
        counts.append(len(good))
    need(counts == [1, 1, 2, 3, 4, 6, 8, 12, 16, 22, 29, 40, 52, 69, 90, 118, 151, 195])
    print("PASS: smoothness, two exact resultants, four base jets, real radial cover.")
    print("PASS: transitive commutators for", sum(counts), "partition profiles through degree 18.")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        sys.exit(1)
