import ast
import hashlib
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

BITS = 7
MASK = (1 << BITS) - 1
V = tuple(1 << (BITS * i) for i in range(7))


def need(cond, name):
    if not cond:
        raise ValueError("certificate failed: " + name)


def clean(f):
    return {k: v for k, v in f.items() if v}


def lin(*pairs):
    h = {}
    for c, f in pairs:
        for k, v in f.items():
            h[k] = h.get(k, 0) + c * v
    return clean(h)


def prod(f, g):
    h = {}
    for i, a in f.items():
        for j, b in g.items():
            h[i+j] = h.get(i+j, 0) + a*b
    return clean(h)


def power(f, n):
    r = {0: 1}
    for _ in range(n):
        r = prod(r, f)
    return r


def term(c, *exps):
    return {sum(i*v for i, v in zip(exps, V)): c}


def digit(e, i):
    return (e >> (BITS*i)) & MASK


def dm(e, n):
    h = {}
    for i in range(n-1):
        a = digit(e, i)
        if a:
            h[e-V[i]+V[i+1]+V[i+2]] = a
    return h


def deriv(f, n):
    return lin(*[(v, dm(k, n)) for k, v in f.items()])


def shift(f):
    return {k << BITS: v for k, v in f.items()}


def residue(f, i, n=0):
    return {e-n*V[i]: v for e, v in f.items() if digit(e, i) == n}


def divmon(f, i, n):
    need(all(digit(e, i) >= n for e in f), "exact monomial division")
    return {e-n*V[i]: v for e, v in f.items()}


def fib(n):
    w = [1, 1]
    while len(w) <= n:
        w.append(w[-1]+w[-2])
    return w[::-1]


def grade(e, w):
    return sum(digit(e, i)*v for i, v in enumerate(w))


def spec(f, n, weight, degree, adeg, count, label):
    need(len(f) == count, label+" support")
    need({grade(e, fib(n)) for e in f} == {weight}, label+" weight")
    need({grade(e, [1]*(n+1)) for e in f} == {degree}, label+" ordinary")
    need(max(digit(e, 0) for e in f) == adeg, label+" axial")
    need(not deriv(f, n), label+" derivative")


def primitive(h):
    if not h:
        return h
    g = 0
    for v in h.values():
        g = math.gcd(g, v)
        if g == 1:
            break
    if g > 1:
        return {k: v//g for k, v in h.items()}
    return h


def pivot(h, basis):
    # Nonnegative keys are the polynomial; negative keys carry column labels.
    while h:
        j = max(h)
        if j < 0:
            return h
        f = basis.get(j)
        if f is None:
            basis[j] = primitive(h)
            return None
        a, b = f[j], h[j]
        g = math.gcd(a, b)
        h = primitive(lin((a//g, h), (-b//g, f)))
    return h


def exponents(weights, d, start=0, base=0):
    if start+1 == len(weights):
        q, r = divmod(d, weights[start])
        if not r:
            yield base+q*V[start]
        return
    w = weights[start]
    for j in range(d//w+1):
        yield from exponents(weights, d-j*w, start+1, base+j*V[start])


@lru_cache(None)
def base_ker(d):
    b, out = {}, []
    for u in exponents([1]*6, d):
        e = u << BITS
        h = dm(e, 6)
        h[-1-e] = 1
        r = pivot(h, b)
        if r is not None:
            f = {-1-k: v for k, v in r.items()}
            need(not deriv(f, 6), "base kernel witness")
            out.append(f)
    return out


def projection(d, lifts=False):
    b, out, free = {}, [], 0
    for u in exponents([1]*6, d+1):
        e = u << BITS
        h = dm(e, 6)
        if lifts:
            h[-1-e] = 1
        if pivot(h, b) is not None:
            free += 1
    for u in exponents([1]*6, d):
        e = u << BITS
        h = dm(e+1, 6)
        h[-2-e] = 1
        r = pivot(h, b)
        if r is not None:
            full = {-1-k: v for k, v in r.items()}
            f = residue(full, 0, 1)
            if lifts:
                need(not deriv(full, 6), "full lifted invariant")
            need(not deriv(f, 6), "projected invariant")
            out.append((f, full))
    return free, out


def module_table(end, verbose=False):
    seeds, rows = [], []
    for d in range(0, end+1):
        free, mm = projection(d, d in (7, 8, 15, 16))
        old = {}
        ncols = 0
        for s, f in seeds:
            for g in base_ker(d-s):
                pivot(prod(f, g), old)
                ncols += 1
        span = len(old)
        for f, full in mm:
            if pivot(f.copy(), old) is None:
                seeds.append((d, f))
                if verbose:
                    print("seed", d, grade(next(iter(f)), fib(6)), len(f), len(full))
                    print("terms", display(full))
        need(len(old) == len(mm), "projection contains products")
        rows.append((d, free, len(mm), span, ncols))
    return rows


def wcheck(n, w, cap=None, cond=False):
    b, null = {}, 0
    for e in exponents(fib(n), w):
        if cap is not None and digit(e, 0) > cap:
            continue
        if cond and digit(e, 0) == 3 and (digit(e, 4) < 6 or digit(e, 5) < 8):
            continue
        if pivot(dm(e, n), b) is not None:
            null += 1
    return null


def display(f):
    return [(tuple(digit(e, i) for i in range(7)), v) for e, v in sorted(f.items())]


def word(*factors):
    r = {0: 1}
    for f, i in factors:
        r = prod(r, power(f, i))
    return r


def pieces():
    a, z, y, x, p, q = [{v: 1} for v in V[:6]]
    j = lin((2, prod(p, z)), (-1, power(y, 2)))
    l = lin((2, prod(q, y)), (-1, power(x, 2)))
    f = lin((1, term(105, 1, 0, 0, 0, 2, 4)), (1, term(-105, 0, 1, 1, 1, 1, 3)),
            (1, term(35, 0, 1, 0, 3, 1, 2)), (1, term(35, 0, 0, 2, 3, 0, 2)),
            (1, term(-21, 0, 0, 1, 5, 0, 1)), (1, term(3, 0, 0, 0, 7, 0, 0)))
    b0 = lin((105, word((q, 2), (l, 5), (j, 1))), (9, power(l, 7)))
    h = divmon(lin((1, power(f, 2)), (1, b0)), 5, 4)
    bh = lin((840, word((q, 2), (j, 3), (l, 1))), (770, word((j, 2), (l, 3))))
    ch = lin((40000, word((q, 6), (j, 7))), (193200, word((q, 4), (j, 6), (l, 2))),
             (325164, word((q, 2), (j, 5), (l, 4))), (148225, word((j, 4), (l, 6))))
    t = divmon(lin((1, power(h, 2)), (1, prod(bh, h)), (1, ch)), 4, 2)
    return (p, q, j, l, f, h, t), (b0, bh, ch)


def poles(gens):
    p, q, j, l, f, h, t = gens
    x, y = {V[3]: 1}, {V[2]: 1}
    s = power(x, 2)
    sbar = lin((1, s), (-4, prod(q, y)))
    z = residue(f, 4)
    def square_at(v, yy):
        b = lin((35, word((q, 2), (yy, 2))), (-21, word((q, 1), (yy, 1), (v, 1))), (3, power(v, 2)))
        return word((v, 3), (b, 2))
    zp = square_at(s, y)
    zm = square_at(sbar, lin((-1, y)))
    need(power(z, 2) == zp, "quartic square identity")
    need(zp != zm, "quartic conjugates distinct")
    sx = lin((2, prod(q, y)), (-1, {V[1]: 1}))
    for coef in (lin((1, zp), (1, zm)), prod(zp, zm)):
        mapped = {}
        for e, val in coef.items():
            k = digit(e, 3)
            need(k % 2 == 0, "even x powers")
            a = prod({e-k*V[3]: val}, power(sx, k//2))
            mapped = lin((1, mapped), (1, a))
        need(all(digit(e, 2) % 2 == 0 for e in mapped), "quartic descent")
    need(not lin((1, power(z, 4)), (-1, prod(lin((1, zp), (1, zm)), power(z, 2))), (1, prod(zp, zm))),
         "quartic polynomial")
    need(residue(f, 5) == term(3, 0, 0, 0, 7), "quadratic residue")
    need(power(residue(f, 5), 2) == lin((-9, power(residue(l, 5), 7))), "quadratic polynomial")
    need(residue(residue(h, 5), 0, 1) == term(630, 0, 0, 0, 7, 2), "q transcendental witness")
    need(max(digit(e, 0) for e in residue(t, 4)) == 1, "p transcendental witness")
    need(residue(t, 4).get(V[0]+5*V[2]+11*V[3]+V[5]) == -52920, "p nonzero slope")
    # Numerator of translated W in the p^3 q^5 chart; multiply by 105.
    trans = lin((1, word((p, 1), (q, 1), (f, 1))), (105, power(l, 4)))
    need(not deriv(trans, 5), "translated pole invariant")
    for i in (4, 5):
        rr = residue(trans, i)
        need(rr and rr == lin((105, power(residue(l, i), 4))), "translated prime scalar")
    # Associated graded monomial tops, up to the integer normalization units.
    for m in range(0, 32):
        i, jbit, k = m % 2, (m//2) % 2, m//4
        e = (2*i+4*jbit+6*k)*V[4]+(4*i+4*jbit+8*k)*V[5]
        r = word((residue(f, 0, 1), i), (residue(h, 0, 2), jbit), (residue(t, 0, 4), k))
        need(set(r) == {e}, "binary top")
        need(digit(e, 5) == 4*((m+1)//2), "odd envelope")
    return True


def six():
    # Coefficients are numerator, denominator; common scale 115200.
    rows = [(1, 1, (1, 0, 0, 0, 0, 4, 8)), (-1, 1, (0, 1, 1, 0, 1, 3, 7)),
            (1, 3, (0, 1, 0, 1, 3, 2, 6)), (-1, 15, (0, 1, 0, 0, 5, 2, 5)),
            (1, 2, (0, 0, 2, 1, 2, 2, 6)), (-1, 8, (0, 0, 2, 0, 4, 2, 5)),
            (-1, 3, (0, 0, 1, 2, 4, 1, 5)), (59, 360, (0, 0, 1, 1, 6, 1, 4)),
            (-59, 2880, (0, 0, 1, 0, 8, 1, 3)), (1, 18, (0, 0, 0, 3, 6, 0, 4)),
            (-119, 2880, (0, 0, 0, 2, 8, 0, 3)), (33, 3200, (0, 0, 0, 1, 10, 0, 2)),
            (-11, 12800, (0, 0, 0, 0, 12, 0, 1))]
    need(all(115200 % den == 0 for _, den, _ in rows), "six scaling")
    u = lin(*[(1, term(num*(115200//den), *ex)) for num, den, ex in rows])
    spec(u, 6, 25, 13, 1, 13, "six")
    need(all(digit(e, 6) >= 1 for e in u), "six q content")
    need(residue(u, 6, 1) == term(-99, 0, 0, 0, 0, 12), "six q initial")
    rp = residue(u, 5)
    need(len(rp) == 4 and all(not (e % V[3]) for e in rp), "six p field")
    need(residue(u, 0, 1) == term(115200, 0, 0, 0, 0, 0, 4, 8), "six denominator")


@lru_cache(None)
def bi(n, d, w):
    weights = fib(n)
    basis, ker = {}, []
    def gen(i, left, wt, start):
        if wt < left or wt > left*weights[i]:
            return
        if i == n:
            if left == wt:
                yield start+left*V[i]
            return
        for j in range(left+1):
            yield from gen(i+1, left-j, wt-j*weights[i], start+j*V[i])
    for e in gen(0, d, w, 0):
        h = dm(e, n)
        h[-1-e] = 1
        r = pivot(h, basis)
        if r is not None:
            f = {-1-k: v for k, v in r.items()}
            need(not deriv(f, n), "bigraded kernel")
            ker.append(f)
    return ker


def decomps(n, f):
    e = next(iter(f))
    d, w = grade(e, [1]*(n+1)), grade(e, fib(n))
    b = {}
    for t in range(1, d//2+1):
        for u in range(t, w-d+t+1):
            for g in bi(n, t, u):
                for h in bi(n, d-t, w-u):
                    pivot(prod(g, h), b)
    count = len(b)
    novel = pivot(f.copy(), b) is None
    return d, w, len(bi(n, d, w)), count, int(novel)


def factoriz(n, f):
    d = grade(next(iter(f)), [1]*(n+1))
    w = grade(next(iter(f)), fib(n))
    b, labels = {}, []
    for t in range(1, d//2+1):
        for u in range(t, w-d+t+1):
            for i, g in enumerate(bi(n, t, u)):
                for j, h in enumerate(bi(n, d-t, w-u)):
                    v = prod(g, h)
                    labels.append((t, u, i, j))
                    v[-len(labels)] = 1
                    pivot(v, b)
    z = dict(f)
    z[-len(labels)-1] = 1
    r = pivot(z, b)
    need(r is not None and r.get(-len(labels)-1, 0), "product certificate exists")
    den = r.pop(-len(labels)-1)
    rhs, info = {}, []
    for k, val in sorted(r.items()):
        t, u, i, j = labels[-1-k]
        h = prod(bi(n, t, u)[i], bi(n, d-t, w-u)[j])
        rhs = lin((1, rhs), (-val, h))
        info.append((t, u, i, j, -val))
    need(rhs == lin((den, f)), "independent product expansion")
    return den, info


WITNESS = """
0024800:-19926 0104900:39852 0032810:79704 0112910:-159408 0040820:-70704 0120920:123408 0200A20:36000
0025601:166236 0105701:-332472 0033611:-658488 0113711:1303692 0041621:565632 0121721:-924696
0201821:-360000 1002821:92988 1010831:-185976 0026402:-390507 0106502:781014 0034412:1234802
0114512:-2358780 0042422:-126596 0122522:-481896 0202622:1008486 1003622:-743904 0050432:-909640
0130532:1407600 0210632:863028 1011632:1487808 0027203:180978 0107303:-361956 0035213:555520
0115313:-1371378 0043223:-4224472 0123323:9181080 0203423:-650916 1004423:1590462 0051233:3638560
0131333:-5013000 0211433:-4098168 1012433:-1898424 1020443:-2025000 1100543:-1080000 0036014:-482608
0116114:1085868 0044024:971536 0124124:-2101536 0204224:1070307 1005224:-338616 0052034:1653440
0132134:-3704400 0212234:-1677564 1013234:-4668768 0060044:-1764000 0220244:7173900 1021244:8100000
1101344:5400000 0205025:-404838 1006025:-276192 0213035:-116424 1014035:2334384 0221045:1852200
1110155:-16200000 2000066:8100000
"""


def novel_six():
    h = {}
    for pair in WITNESS.split():
        string, coef = pair.split(":")
        h.update(term(int(coef), *(int(x, 16) for x in string)))
    spec(h, 6, 38, 14, 2, 63, "quadratic")
    need(residue(h, 0, 2) == term(8100000, 0, 0, 0, 0, 0, 6, 6), "quadratic top")
    b = {}
    for t in range(1, 8):
        for v in range(t, 25+t):
            for f in bi(6, t, v):
                for g in bi(6, 14-t, 38-v):
                    pivot(prod(f, g), b)
    need(len(b) == 10, "quadratic old rank")
    k = bi(6, 14, 38)
    need(len(k) == 11 and len(k[-1]) == 63, "quadratic ambient")
    low = [f for f in k if max(digit(e, 0) for e in f) <= 1]
    need(len(low) == 10, "low axial dimension")
    for f in k:
        if max(digit(e, 0) for e in f) <= 1:
            need(pivot(dict(f), b) is not None, "all low included")
    need(pivot(h, b) is None, "quadratic indecomposable")


ROWS = [(0, 2, 0, 0, 0), (1, 5, 0, 0, 0), (2, 8, 0, 0, 0), (3, 14, 0, 0, 0), (4, 20, 0, 0, 0),
        (5, 30, 0, 0, 0), (6, 41, 0, 0, 0), (7, 57, 3, 0, 0), (8, 75, 7, 6, 6), (9, 100, 14, 14, 17),
        (10, 128, 23, 23, 29), (11, 165, 35, 35, 50), (12, 206, 50, 50, 74), (13, 258, 68, 68, 110),
        (14, 315, 93, 93, 153), (15, 385, 124, 122, 212), (16, 462, 164, 163, 286)]


def df_control():
    # Variables x,s,t,u,v; D-images are 0,x^3,s,t,x^2.
    shapes = [None, 3*V[0], V[1], V[2], 2*V[0]]
    def delta(f):
        terms = []
        for e, v in f.items():
            for i in range(1, 5):
                n = digit(e, i)
                if n:
                    terms.append((n*v, {e-V[i]+shapes[i]: 1}))
        return lin(*terms)
    beta = lin((1, term(1, 1, 0, 0, 0, 1)), (1, term(-1, 0, 1)))
    gamma = lin((1, term(2, 3, 0, 1)), (1, term(-1, 0, 2)))
    theta = lin((1, term(3, 6, 0, 0, 1)), (1, term(-3, 3, 1, 1)), (1, term(1, 0, 3)))
    need(all(not delta(f) for f in (beta, gamma, theta)), "DF invariance")
    need(prod(residue(beta, 0), residue(gamma, 0)) == residue(theta, 0), "DF linear residue")


def quick():
    df_control()
    l, bc = pieces()
    specs = [(1, 1, 0, 1), (1, 1, 0, 1), (6, 2, 0, 2), (4, 2, 0, 2), (14, 7, 1, 6),
             (24, 10, 2, 17), (46, 18, 4, 79)]
    for f, sp in zip(l, specs):
        spec(f, 5, *sp, "generator")
    need(residue(l[-1], 0, 4) == term(121550625, 0, 0, 0, 0, 6, 8), "F46 top")
    poles(l)
    six()
    p, q, j, v = l[:4]
    need(residue(v, 5) == term(-1, 0, 0, 0, 2), "lower q residue")
    need(residue(j, 4) == term(-1, 0, 0, 2), "lower p residue")
    for n in (3, 4, 5, 6):
        for f in l:
            if any(e % V[6-n] for e in f):
                continue
            g = {e >> ((6-n)*BITS): v for e, v in f.items()}
            need(deriv(shift(g), n) == shift(deriv(g, n-1)) == {}, "kernel shift")
    novel_six()
    return l


def complete(l, verbose):
    for n, expect in [(3, 45), (4, 72), (5, 75), (6, 75)]:
        need(wcheck(n, 16) == expect, "weight sixteen")
        for f in l:
            if any(e % V[6-n] for e in f):
                continue
            g = {e >> ((6-n)*BITS): v for e, v in f.items()}
            g = shift(g)
            d, w, size, products, novel = decomps(n, g)
            need(novel == int(not (n == 6 and w in (24, 46))), "ambient minimality")
            if n == 6 and w in (24, 46):
                need((size, products) == ((8, 8) if w == 24 else (39, 39)), "ambient rank")
                den, data = factoriz(n, g)
                need(len(data) == 3 and den != 0, "three product identity")
                if verbose:
                    print("products", den, data)
    for w, a, b in [(61, 3658, 3824), (62, 3855, 4040)]:
        need((wcheck(5, w, 2), wcheck(5, w, 3), wcheck(5, w, 3, True)) == (a, b, b), "degree three census")
    need(module_table(16, verbose) == ROWS, "denominator table")
    nulls = [1, 2, 5, 8, 14, 20, 30, 41, 60, 82, 114, 151, 200, 256, 331, 420, 533]
    for d, null in enumerate(nulls):
        bas, above, count = {}, [], 0
        for e in exponents([1]*7, d):
            count += 1
            if pivot(dm(e, 6), bas) is not None and digit(e, 0) >= 2:
                above.append((digit(e, 0), grade(e, fib(6))))
        need((count, len(bas)) == (math.comb(d+6, 6), count-null), "unrestricted ordinary rank")
        if d < 14:
            need(not above, "no prior quadratic")
        if d == 14:
            need(sorted(above) == [(2, 38), (2, 40), (2, 42), (2, 42), (2, 46)], "first quadratic layer")
    print("shift: N=3..6; full N=6 product ranks H=8/8, T=39/39; both decomposable")
    print("N=5 normalized residues q=2,p=4; translated q=p=1; normal tops pass")
    print("m=3 constrained/unconstrained: w61=3824/3824 w62=4040/4040")
    print("N=6 residues p=q=1; quadratic weight 38 degree 14: 10 -> 11")
    print("first quadratic layer: d14 weights 38,40,42,42,46; all five indecomposable")
    print("N=6 m=14,15,16 projection: 93/93, 124/122, 164/163 (full/previous)")
    print("N=6 unrestricted ordinary nullities d14..16: 331,420,533")


MUTATIONS = [
    ("term(105, 1, 0, 0, 0, 2, 4)", "term(104, 1, 0, 0, 0, 2, 4)"),
    ("term(-105, 0, 1, 1, 1, 1, 3)", "term(105, 0, 1, 1, 1, 1, 3)"),
    ("term(35, 0, 1, 0, 3, 1, 2)", "term(36, 0, 1, 0, 3, 1, 2)"),
    ("term(35, 0, 0, 2, 3, 0, 2)", "term(34, 0, 0, 2, 3, 0, 2)"),
    ("term(-21, 0, 0, 1, 5, 0, 1)", "term(-20, 0, 0, 1, 5, 0, 1)"),
    ("(9, power(l, 7))", "(8, power(l, 7))"),
    ("(105, word((q, 2), (l, 5)", "(104, word((q, 2), (l, 5)"),
    ("(40000, word", "(40001, word"),
    ("(193200, word", "(193201, word"),
    ("(325164, word", "(325163, word"),
    ("(148225, word", "(148224, word"),
    ("(840, word", "(841, word"),
    ("(770, word", "(769, word"),
    ("(2, prod(q, y)), (-1, power(x, 2))", "(2, prod(q, y)), (1, power(x, 2))"),
    ("(2, prod(p, z)), (-1, power(y, 2))", "(3, prod(p, z)), (-1, power(y, 2))"),
    ("range(n-1):", "range(max(0, n-2)):"),
    ("(-4, prod(q, y))", "(-3, prod(q, y))"),
    ("(35, word((q, 2), (yy, 2)))", "(34, word((q, 2), (yy, 2)))"),
    ("(105, power(l, 4)))\n    need(not deriv(trans", "(105, power(l, 3)))\n    need(not deriv(trans"),
    ("t, 0, 4), k", "t, 0, 3), k"),
    ("(-11, 12800", "(-12, 12800"),
    ("(33, 3200", "(34, 3200"),
    ("(-119, 2880", "(-118, 2880"),
    ("(59, 360", "(58, 360"),
    ("(-59, 2880", "(-60, 2880"),
    ("(-1, 15, (0, 1, 0", "(1, 15, (0, 1, 0"),
    ("(-1, 8, (0, 0, 2", "(-1, 4, (0, 0, 2"),
    ("0024800:-19926", "0024800:-19925"),
    ("2000066:8100000", "2000066:8100001"),
    ("1101344:5400000", "1101344:5400001"),
    ("if start+1 == len(weights):", "if start+2 == len(weights):"),
    ("q*V[start]", "(q+1)*V[start]"),
]


def syntax(src):
    tree = ast.parse(src, feature_version=(3, 9))
    need(not any(isinstance(z, (ast.Assert, ast.Div)) for z in ast.walk(tree)), "AST operations")
    allowed = (str, bytes, int, type(None))
    constants = (z.value for z in ast.walk(tree) if isinstance(z, ast.Constant))
    need(all(isinstance(v, allowed) for v in constants), "nonintegral constant")


def mutate():
    p = Path(__file__)
    raw = p.read_bytes()
    src = raw.decode("ascii")
    need(b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "format")
    cut = src.index("\nMUTATIONS =")
    head, tail = src[:cut], src[cut:]
    env = dict(os.environ)
    with tempfile.TemporaryDirectory() as temp:
        for i, (a, b) in enumerate(MUTATIONS):
            need(head.count(a) == 1, "unique mutation site "+str(i))
            path = Path(os.path.join(temp, "physical_%02d.py" % i))
            edited = head.replace(a, b)+tail
            syntax(edited)
            path.write_bytes(edited.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if not __debug__:
                cmd.append("-O")
            cmd += [str(path), "--rank-control" if i >= 30 else "--quick"]
            r = subprocess.run(cmd, capture_output=True, env=env)
            need(r.returncode != 0 and b"certificate failed:" in r.stderr, "mutant "+str(i))
    print("physical mutants killed: %d; survivors: 0" % len(MUTATIONS))


def main():
    args = sys.argv[1:]
    if args == ["--mutate"]:
        mutate()
    elif args == ["--rank-control"]:
        need(all(grade(e, fib(3)) == 16 for e in exponents(fib(3), 16)), "input weights")
        need(wcheck(3, 16) == 45, "rank control")
    else:
        l = quick()
        if args == ["--quick"]:
            return
        need(args in ([], ["--witnesses"]), "options")
        complete(l, bool(args))


if __name__ == "__main__":
    main()
