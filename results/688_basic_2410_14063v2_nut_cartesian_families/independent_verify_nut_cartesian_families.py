"""Exact independent spectral audit. All polynomial lists use increasing powers."""
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class AuditError(Exception):
    pass


def ck(cond, label):
    if not cond:
        raise AuditError(label)


def norm(a, p=0):
    a = [v % p if p else v for v in a]
    while a and not a[-1]:
        a.pop()
    return a


def mul(a, b):
    c = [0] * (len(a) + len(b))
    for i, v in enumerate(a):
        if v:
            for j, w in enumerate(b):
                c[i+j] += v*w
    return norm(c)


def prod(fs):
    a = [1]
    for f in fs:
        a = mul(a, f)
    return a


def qr(a, b, p=0):
    a = norm(a, p)
    ck(bool(b) and b[-1] == 1, "monic divisor")
    q = [0] * max(0, len(a)-len(b)+1)
    nz = [(j, v) for j, v in enumerate(b) if v]
    for k in range(len(q)-1, -1, -1):
        v = a[k+len(b)-1]
        q[k] = v
        if v:
            for j, w in nz:
                a[k+j] -= w*v
                if p:
                    a[k+j] %= p
    return norm(q, p), norm(a, p)


def det(a):
    a = [r[:] for r in a]
    sign, old, n = 1, 1, len(a)
    for k in range(n-1):
        i = next((h for h in range(k, n) if a[h][k]), n)
        if i == n:
            return 0
        if i != k:
            a[k], a[i] = a[i], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                val = pivot*a[i][j] - a[i][k]*a[k][j]
                ck(val % old == 0, "fraction-free determinant")
                a[i][j] = val // old
        old = pivot
    return sign*a[-1][-1]


def graph6(s):
    n = ord(s[0])-63
    bits = "".join(format(ord(c)-63, "06b") for c in s[1:])
    return {(i, j) for bit, (i, j) in zip(bits, ((i, j) for j in range(n) for i in range(j))) if bit == "1"}


def dense(n, edges):
    return [[int((min(i, j), max(i, j)) in edges) for j in range(n)] for i in range(n)]


def chi(a):
    n = len(a)
    m = [[int(i == j) for i in range(n)] for j in range(n)]
    cs = [1]
    for k in range(1, n+1):
        m = [[sum(x*y for x, y in zip(r, col)) for col in zip(*m)] for r in a]
        tr = sum(m[i][i] for i in range(n))
        ck(tr % k == 0, "integral trace quotient")
        c = -tr // k
        cs.append(c)
        for i in range(n):
            m[i][i] += c
    return cs[::-1]


Q4 = [4, -5, -6, 1, 1]
Q5 = [16, -1, -21, -6, 3, 1]
CUB = [-1, -2, 1, 1]
QUAD = [-1, 1, 1]
FS = {3: [[0, 1], [-3, 1], [-2, 1], [1, 1], [2, 1], CUB, Q4],
      5: [[0, 1], [-5, 1], [1, 1], QUAD, Q5]}


def at(q, x):
    y = 0
    for k in reversed(q):
        y = y*x + k
    return y


def graphs():
    # Direct transcription of TikZ undirected paths of the two panels (right = complement).
    rows = {3: ["167", "27", "38", "49", "59", "6a", "a", "b", "9b", "", "b", ""],
            5: ["6789", "6789", "5789", "4569", "568", "7", "", "", "", ""]}
    for h, row in rows.items():
        n = len(row)
        edges = {(i, int(x, 16)) for i, xs in enumerate(row) for x in xs}
        ck(all(i < j < n for i, j in edges), "TikZ indices")
        if h == 5:
            edges = set(itertools.combinations(range(n), 2)) - edges
        mat = dense(n, edges)
        # Check the unofficial graph6 TeX comments separately from the defining TikZ paths.
        code = "K}GOOSE@?A_F" if h == 3 else "I~z@GsVBw"
        aux = dense(n, graph6(code))
        if h == 3:
            ck(chi(aux)[9] == -8 and chi(mat)[9] == -6, "silent graph6 discrepancy")
        else:
            def extend(mapping):
                k = len(mapping)
                if k == n:
                    return mapping
                for j in range(n):
                    if j not in mapping and all(mat[k][i] == aux[j][v] for i, v in enumerate(mapping)):
                        sol = extend(mapping+[j])
                        if sol:
                            return sol
                return []

            witness = extend([])
            ck(len(witness) == n, "quintic graph6 relabeling")
            print("F5 TikZ->g6", witness)
        ck(all(sum(r) == h for r in mat), "regularity")
        ch = chi(mat)
        ck(ch == prod(FS[h]) and ch[0] == 0 and ch[1] != 0, "characteristic factors and nullity")
        # Signed minors of row zero: a column of the adjugate.
        v = [(-1)**i*det([r[:i]+r[i+1:] for r in mat[1:]]) for i in range(n)]
        diag = [det([r[:i]+r[i+1:] for j, r in enumerate(mat) if j != i]) for i in range(n)]
        ck(all(diag), "principal cofactors")
        print("F", h, "diagonal cofactors", diag)
        g = math.gcd(*v)
        ck(all(v) and g != 0, "full support")
        v = [x//g for x in v]
        ck(all(sum(x*y for x, y in zip(r, v)) == 0 for r in mat), "kernel")
        print("F", h, "edges", len(edges), "chi", ch, "kernel", v)
        if h == 5:
            ck(at(ch, -4) != 0, "principal t=1")
            print("chi5(-4)", at(ch, -4))


def disc(q):
    a, b = q[::-1], [j*q[j] for j in range(1, len(q))][::-1]
    n, m = len(a)-1, len(b)-1
    syl = [[0]*i + a + [0]*(m-1-i) for i in range(m)] + [[0]*i + b + [0]*(n-1-i) for i in range(n)]
    return (-1)**(n*(n-1)//2)*det(syl)


def galois():
    ck([disc(Q4), disc(Q5)] == [22545, 2812912], "discriminants")
    data = [(Q4, 7, [[4, 2, 1, 1, 1]]), (Q4, 2, [[0, 1], [1, 0, 1, 1]]),
            (Q5, 3, [[1, 2, 0, 0, 0, 1]]), (Q5, 5, [[2, 0, 1], [3, 2, 3, 1]])]
    for q, p, fs in data:
        ck(norm(prod(fs), p) == norm(q, p), "factor equality")
        ck(len(set(map(tuple, fs))) == len(fs) and disc(q) % p != 0, "unramified")
        tries = 0
        for f in fs:
            for j in range(1, (len(f)-1)//2+1):
                for a in itertools.product(range(p), repeat=j):
                    tries += 1
                    ck(bool(qr(f, list(a)+[1], p)[1]), "reducible modular factor")
        print("Galois", len(q)-1, "disc", disc(q), "p", p, "degrees", [len(f)-1 for f in fs], "trials", tries)


def divisors(n):
    return [i for i in range(1, n+1) if n % i == 0]


@lru_cache(None)
def cyc(n):
    a = [-1] + [0]*(n-1) + [1]
    for h in divisors(n)[:-1]:
        a, r = qr(a, cyc(h))
        ck(not r, "integral cyclotomy")
    return a


def phi(d):
    return sum(math.gcd(k, d) == 1 for k in range(1, d+1))


def rem_d(a, d):
    return qr(a, cyc(d))[1]


def f_eval(q, a, mod):
    b = []
    for k in reversed(q):
        b = mul(b, a) or [0]
        b[0] += k
        b = qr(b, mod)[1]
    return b


def pair(k):
    return [(k, 1), (-k, 1)]


def negative(a):
    return [(k, -w) for k, w in a]


A = [(0, 2)] + pair(3) + pair(1)
D = A + pair(5) + pair(5)
B = pair(3) + negative(pair(1))
M = negative(B)
SYMS = [A, D, B, M]


def poly_terms(terms, d):
    a = [0]*d
    for k, w in terms:
        a[k % d] += w
    return a


def sieve():
    # Sparse Laurent dictionary for cubing C1 mod 2. Unlike the order tests, no wrapping is allowed.
    y = {1, -1}

    def pmul(a, b):
        return {k for k, v in Counter(i+j for i in a for j in b).items() if v % 2}

    cube = pmul(pmul(y, y), y)
    for f in SYMS:
        ck(cube == {k for k in set(j for j, w in f) if sum(w for j, w in f if j == k) % 2}, "parity symbol")
    orders = [d for d in range(1, 325, 2) if phi(d) <= 18]
    ck(orders == [1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 27], "totient window")
    print("orders", orders)
    for q, mask, want in [([0, 1], 0x55, [1]), ([1, 1], 0x5d, [3, 5]),
                          (QUAD, 0x13f9, []), (CUB, 0x58a8d, [9])]:
        a = set()
        for k in reversed(q):
            a = pmul(a, cube)
            if k % 2:
                a ^= {0}
        got = sum(1 << (k-min(a)) for k in a)
        ck(got == mask, "cleared mask")
        coeff = [(got >> i) & 1 for i in range(got.bit_length())]
        survivors = [d for d in orders if not qr(coeff, norm(cyc(d), 2), 2)[1]]
        ck(survivors == want, "reduced cyclotomic division")
        print("mask", hex(got), survivors)
    for d in [1, 3, 5, 9]:
        p = cyc(d)
        y = rem_d(poly_terms(pair(1), d), d)
        got = [rem_d(poly_terms(a, d), d) for a in SYMS]
        values = {1: [[6], [10], [], []], 3: [[3], [1], [3], [-3]],
                  5: [[1], [5], [-1, -2], [1, 2]], 9: [[1, 1], [5, -1, -2], [-1, -1], [1, 1]]}
        ck(got == [f_eval(q, y, p) for q in values[d]], "exact lifts")
        if d == 9:
            rr = [f_eval(CUB, a, p) for a in got]
            exp = [[-2, 6, 4], [104, -12, -36], [2, -2, -2], [-2, 6, 4]]
            ck(all(rr) and rr == [f_eval(q, y, p) for q in exp], "cubic residuals")
        if d == 5:
            ck(all(len(a) > 1 for a in got[2:]), "irrational lifts")
        print("lift", d, got)

def folded_value(q, a, d):
    # Horner evaluation in the group ring; the input a is sparse but no assumed spectral factors are omitted.
    b = {}
    for k in reversed(q):
        c = Counter()
        for i, v in b.items():
            for j, w in a:
                c[(i+j) % d] += v*w
        c[0] += k
        b = {i: v for i, v in c.items() if v}
    return rem_d(poly_terms(b.items(), d), d)


def small():
    cnt, orders, rows, collisions = 0, 0, 0, Counter()
    for t in range(1, 101):
        for c in [3, 5]:
            m = 2*t + c
            n = 2*m
            s = list(range(1, t)) + [(n+2)//4, (n+6)//4] + list(range(m-t+1, m))
            steps = s + [n-k for k in s]
            ck(len(set(steps)) == 4*t and all(0 < k < m for k in s), "signed generator row")
            miss = [j for j in range(1, m) if j not in s]
            hs = [0, 1] if c == 3 else [0, 1, 2, 5]
            ck(miss == [t+h for h in hs], "complete omitted distances")
            null = Counter()
            matches = Counter()
            for d in divisors(m):
                for e in [1, -1]:
                    # Direct negative Fourier value of the explicit row at z=e*u**2.
                    coeff = [0]*d
                    for k in steps:
                        coeff[(2*k) % d] -= e**k
                    if d > 1:
                        common = Counter(coeff).most_common(1)[0][0]
                        coeff = [v-common for v in coeff]
                    raw = rem_d(coeff, d)
                    signed = [(k, v) for k, v in enumerate(coeff) if v]
                    principal = d == 1 and e == 1
                    if principal:
                        ck(raw == [-4*t], "principal branch")
                    else:
                        f = (A if c == 3 else D) if e == 1 else (B if (t+(c == 5)) % 2 == 0 else M)
                        ck(raw == rem_d(poly_terms(f, d), d), "raw/symbol")
                    mult = phi(d)
                    cnt += mult
                    orders += 1
                    if not raw:
                        null["circulant"] += mult
                        ck(d == 1 and e == -1, "alternating nullvector")
                    for h in ([3, 5] if c == 3 else [3]):
                        for f in FS[h]:
                            hit = not folded_value(f, signed, d)
                            if hit and not raw:
                                ck(f == [0, 1], "simple small zero")
                            elif hit:
                                ck(raw == [3] and h == 3 and d == 3, "unexpected cancelling pair")
                                matches[h] += mult
            ck(null["circulant"] == 1, "simple circulant zero")
            for h in ([3, 5] if c == 3 else [3]):
                expected = h == 3 and ((c == 3 and t % 3 == 0) or (c == 5 and t % 6 == 5))
                ck(bool(matches[h]) == expected, "classification")
                rows += 1
                collisions[c, h] += bool(matches[h])
    print("products", rows, "characters", cnt, "order/branch pairs", orders,
          "failures", sorted(collisions.items()))


def mutate():
    # Replace one physical source line per variant; do not count interpreter/syntax failures as kills.
    specs = [
        ('"167", "27"', '"167", "28"'), ('"4569", "568"', '"4568", "568"'),
        ('edges = set(itertools.combinations(range(n), 2)) - edges', 'edges = edges'),
        ('Q4 = [4, -5,', 'Q4 = [4, -4,'), ('Q5 = [16, -1,', 'Q5 = [15, -1,'),
        ('CUB = [-1, -2,', 'CUB = [-1, -1,'), ('QUAD = [-1, 1,', 'QUAD = [1, 1,'),
        ('v = [(-1)**i*det', 'v = [det'), ('22545, 2812912', '22544, 2812912'),
        ('[[4, 2, 1, 1, 1]]', '[[4, 3, 1, 1, 1]]'), ('[1, 0, 1, 1]]', '[1, 1, 1, 1]]'),
        ('[[1, 2, 0, 0, 0, 1]]', '[[1, 1, 0, 0, 0, 1]]'), ('[3, 2, 3, 1]])', '[3, 3, 3, 1]])'),
        ('pair(3) + pair(1)', 'pair(3) + pair(2)'), ('D = A + pair(5) + pair(5)', 'D = A + pair(5)'),
        ('B = pair(3) + negative', 'B = pair(5) + negative'), ('M = negative(B)', 'M = B'),
        ('0x55, [1]', '0x54, [1]'), ('0x5d, [3, 5]', '0x5e, [3, 5]'),
        ('0x13f9, []', '0x13f8, []'), ('0x58a8d, [9]', '0x58a8c, [9]'),
        ('if phi(d) <= 18', 'if phi(d) < 18'), ('[104, -12, -36]', '[104, -11, -36]'),
        ('[[1], [5], [-1, -2]', '[[1], [4], [-1, -2]'), ('range(m-t+1, m)', 'range(m-t, m)'),
        ('[(n+2)//4, (n+6)//4]', '[(n+2)//4, (n+2)//4]'), ('else [0, 1, 2, 5]', 'else [0, 1, 2, 4]'),
        ('coeff[(2*k) % d] -= e**k', 'coeff[k % d] -= e**k'), ('(t+(c == 5)) % 2', '(t+(c == 3)) % 2'),
        ('c == 5 and t % 6 == 5', 'c == 5 and t % 6 == 2'), ('c == 3 and t % 3 == 0', 'c == 3 and t % 3 == 1'),
    ]
    src = pathlib.Path(__file__).read_text(encoding="ascii")
    core, tail = src.split("\ndef mutate():", 1)
    with tempfile.TemporaryDirectory() as path:
        file = pathlib.Path(path, "variant.py")
        for i, (old, new) in enumerate(specs, 1):
            ck(core.count(old) == 1 and "\n" not in old+new, "unique mutation site: " + old)
            file.write_bytes((core.replace(old, new) + "\ndef mutate():" + tail).encode("ascii"))
            run = subprocess.run([sys.executable, "-B", "-S", str(file)], capture_output=True)
            ck(run.returncode == 1 and run.stderr.startswith(b"AUDIT FAIL: "), "surviving/invalid: " + old)
            print("killed", i, run.stderr.decode("ascii").strip())
    print("physical mathematical mutants killed", len(specs))


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        ck(not sys.argv[1:], "unknown option")
        graphs()
        galois()
        sieve()
        small()
        print("PASS")


if __name__ == "__main__":
    try:
        main()
    except AuditError as exc:
        print("AUDIT FAIL:", exc, file=sys.stderr)
        sys.exit(1)
