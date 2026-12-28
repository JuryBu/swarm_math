"""Exact G2 braid-coordinate, cyclotomic and quantum-plane checks, standard library only."""
import hashlib
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

ORDERS = (7, 8, 9, 10, 12, 14, 15, 16, 18)
DEG = (1, 3, 1, 3, 1, 3)
WTS = ((1, 0), (3, 1), (2, 1), (3, 2), (1, 1), (0, 1))
PHIS = {7: (1, 1, 1, 1, 1, 1, 1), 8: (1, 0, 0, 0, 1), 9: (1, 0, 0, 1, 0, 0, 1),
        10: (1, -1, 1, -1, 1), 12: (1, 0, -1, 0, 1), 14: (1, -1, 1, -1, 1, -1, 1),
        15: (1, -1, 0, 1, -1, 1, 0, -1, 1), 16: (1, 0, 0, 0, 0, 0, 0, 0, 1), 18: (1, 0, 0, -1, 0, 0, 1)}


def need(ok, name):
    if not ok:
        raise ValueError(name)


def sc(x, a):
    return {i: v*a for i, v in x.items() if v*a}


def plus(*xs):
    z = {}
    for x in xs:
        for w, v in x.items():
            z[w] = z.get(w, 0) + v
    return {w: v for w, v in z.items() if v}


def mul(x, y):
    return plus(*({a+b: c*d} for a, c in x.items() for b, d in y.items()))


def prod(xs):
    z = {"": 1}
    for x in xs:
        z = mul(z, x)
    return z


def rev(x):
    return {w[::-1]: v for w, v in x.items()}


def rootwords(q):
    fact = (q**0, q**0, q + q**-1, (q+q**-1)*(q*q+1+q**-2))
    x, y = {"x": q**0}, {"y": q**0}
    v = {"yx": q**-3, "xy": -q**0}
    u = {"x"*(3-r)+"y"+"x"*r: (-1)**r*q**(r-3)*fact[r]**-1*fact[3-r]**-1 for r in range(4)}
    c = {"xxy": q**-4*fact[2]**-1, "xyx": -q**-2, "yxx": fact[2]**-1}
    terms = []
    for r in range(1, 4):
        for h in range(r):
            a = (-1)**(r+1)*q**(r-3-3*h)*fact[r]**-1*fact[3-r]**-1
            terms.append(sc(prod([v]*(3-r+h) + [x] + [v]*(r-1-h)), a))
    return x, u, c, rev(plus(*terms)), rev(v), y


def generic(q, high):
    p = q**4 + q*q + 1
    if not high:
        return [("001000", q**-4), ("100010", (q*q+1)*q**-5), ("200001", q**-5)]
    return [("000100", q**-6), ("001010", p*q**-8), ("010001", -(q**4+q*q-1)*q**-9),
            ("100020", p*q**-9), ("101001", -(q**4-1)*p*q**-11), ("200011", p*q**-12),
            ("300002", q**-12)]


def reduce_serre(poly, q):
    work = dict(poly)
    out = {}
    while work:
        w, v = work.popitem()
        j = w.find("yyx")
        if j < 0:
            out[w] = out.get(w, 0) + v
            continue
        for t, c in (("yxy", q**3+q**-3), ("xyy", -1)):
            n = w[:j] + t + w[j+3:]
            work[n] = work.get(n, 0) + c*v
    return {k: v for k, v in out.items() if v}


def generic_check(q):
    a = rootwords(q)
    delta = lambda d: q**d-q**(-d)
    for high in (False, True):
        idx = 3 if high else 2
        # All expansions below use ascending (prefix-length) order.
        lhs = sc(rev(a[idx]), delta(DEG[idx]))
        rhs = {}
        for p, f in generic(q, high):
            xs = [sc(z, delta(d)) for n, z, d in zip(p, a, DEG) for _ in range(int(n))]
            rhs = plus(rhs, sc(prod(xs), f))
        need(not reduce_serre(plus(lhs, sc(rhs, -1)), q), "generic-Serre")


class Cy:
    k = 0
    phi = ()

    def __init__(self, coeff):
        if isinstance(coeff, Cy):
            self.a = coeff.a
            return
        if isinstance(coeff, (int, Fr)):
            coeff = [coeff]
        v = list(coeff)
        while len(v) >= len(self.phi):
            a = v.pop()
            if a:
                s = len(v) + 1 - len(self.phi)
                for i, b in enumerate(self.phi[:-1]):
                    v[s+i] -= a*b
        self.a = tuple(a.numerator if isinstance(a, Fr) and a.denominator == 1 else a for a in
                       v + [0]*(len(self.phi)-1-len(v)))

    def __add__(self, x):
        return Cy([a+b for a, b in zip(self.a, Cy(x).a)])

    __radd__ = __add__

    def __neg__(self):
        return Cy([-a for a in self.a])

    def __sub__(self, x):
        return self + (-Cy(x))

    def __rsub__(self, x):
        return Cy(x) + (-self)

    def __mul__(self, x):
        if isinstance(x, (int, Fr)):
            return Cy([a*x for a in self.a])
        out = [0]*(2*len(self.a)-1)
        for i, a in enumerate(self.a):
            if a:
                for j, b in enumerate(x.a):
                    out[i+j] += a*b
        return Cy(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            return self.inv()**(-n)
        a, b = Cy(1), self
        while n:
            if n % 2:
                a = a*b
            n //= 2
            if n:
                b = b*b
        return a

    def inv(self):
        roots = [h for h in range(1, self.k) if math.gcd(h, self.k) == 1]
        q = Cy([0, 1])
        res = Cy(1)
        for h in roots[1:]:
            b = Cy(0)
            z = q**h
            for a in reversed(self.a):
                b = b*z+a
            res = res*b
        norm = self*res
        need(not any(norm.a[1:]) and norm.a[0], "nonzero-norm")
        return res*Fr(1, norm.a[0])

    def __eq__(self, x):
        return self.a == Cy(x).a

    def __bool__(self):
        return any(self.a)


def scaled(k, q, d):
    n = k//math.gcd(k, 2*d)
    e = -d*(n*(n-1)//2)
    return (-1 if k % 4 == 0 else 1)*(-1)**(n+1)*q**(e % k)*(q**d-q**((-d) % k))**n


def transition(k, q, j):
    ell = k//math.gcd(k, 2)
    g = math.gcd(ell, 3)
    ds = 3 if j == 3 else 1
    m = k//math.gcd(k, 2*ds)
    eps = -1 if k % 4 == 2 else 1
    high = (j == 3) == (g == 1)
    hh = {d: scaled(k, q, d) for d in (1, 3)}
    den = hh[ds].inv()
    co = []
    for p, n in generic(Fr(eps), high):
        if n == 0:
            continue
        p = p if g == 1 else p[::-1]
        ns = tuple(map(int, p))
        c = den*n
        for l, a in enumerate(ns):
            c = c*(hh[DEG[l]]**a)
        want = [m*t for t in WTS[6-j]]
        got = [sum(t*w[i]*(k//math.gcd(k, 2*d)) for t, w, d in zip(ns, WTS, DEG)) for i in range(2)]
        need(want == got, "homogeneous-support")
        co.append((p, c))
    return co


def plane_test(k, q, j, co):
    # Two opposite quantum planes; x^i y^j are formal PBW basis vectors.
    a = rootwords(q)
    phase = [q**i for i in range(k)]
    for s in (-3, 3):
        def image(z):
            return sum((v*phase[(s*sum(w[:i].count("y") for i, t in enumerate(w) if t == "x")) % k]
                        for w, v in z.items()), Cy(0))
        def term(v, t, n):
            return v**n*phase[(s*t[0]*t[1]*(n*(n-1)//2)) % k]
        t = 6-j
        n = k//math.gcd(k, 2*DEG[t])
        left = term(image(rev(a[t])), WTS[t], n)
        right = Cy(0)
        for p, c in co:
            ydegree = 0
            for z, wt, d, m in zip(a, WTS, DEG, p):
                r = int(m)*(k//math.gcd(k, 2*d))
                c = c*term(image(z), wt, r)*phase[(s*ydegree*wt[0]*r) % k]
                ydegree += wt[1]*r
            right = right + c
        need(left == right, ("quantum-plane", k, j, s, left.a, right.a))


def full_torus(k, q, j, co):
    # Compute all residuals in the cyclotomic field; reduce the coefficient matrix only to certify rank.
    p = 15121
    z = next(s for s in range(2, p) if pow(s, k, p) == 1 and all(pow(s, h, p) != 1 for h in range(1, k)))
    def residue(a):
        return sum((Fr(c).numerator*pow(Fr(c).denominator, -1, p)*pow(z, h, p))
                   for h, c in enumerate(a.a)) % p
    vec = rootwords(q)
    ell = k//math.gcd(k, 2)
    flip = ell % 3 == 0
    high = (j == 3) != flip
    supp = [s[::-1] if flip else s for s, n in generic(Fr(1), high)]
    piv = {}
    t = 6-j
    vco = dict(co)
    phases = [q**i for i in range(k)]
    for labels in ("xyxy", "yxyx"):
        L = len(labels)
        zero = (0,)*L
        def form(a, b):
            return sum(a[h]*b[l]*(2 if labels[h] == labels[l] == "x" else
                                  6 if labels[h] == labels[l] else -3) for h in range(L) for l in range(h))
        def mult(x, y):
            out = {}
            for a, c in x.items():
                for b, d in y.items():
                    n = tuple(u+v for u, v in zip(a, b))
                    out[n] = out.get(n, 0)+c*d*phases[form(a, b) % k]
            return {a: c for a, c in out.items() if c}
        unit = {zero: 1}
        variables = {u: {tuple(int(h == l) for l in range(L)): 1 for h, t0 in enumerate(labels)
                          if t0 == u} for u in "xy"}
        def img(wp):
            out = {}
            for word, val in wp.items():
                w = unit
                for ch in word:
                    w = mult(w, variables[ch])
                for n, d in w.items():
                    out[n] = out.get(n, 0)+val*d
            return {a: c for a, c in out.items() if c}
        def power(x, r):
            w = unit
            for _ in range(r):
                w = mult(w, x)
            return w
        vals = [power(img(w), k//math.gcd(k, 2*d)) for w, d in zip(vec, DEG)]
        lhs = power(img(rev(vec[t])), k//math.gcd(k, 2*DEG[t]))
        cols = []
        for n in supp:
            w = unit
            for a, d in zip(vals, n):
                w = mult(w, power(a, int(d)))
            cols.append(w)
        keys = sorted(set(lhs).union(*(set(w) for w in cols)))
        for n in keys:
            r = [w.get(n, 0) for w in cols]
            need(sum(a*vco.get(s, 0) for a, s in zip(r, supp)) == lhs.get(n, 0), "torus-residual")
            r = [residue(Cy(a)) for a in r]
            for h in range(len(r)):
                if r[h] and h in piv:
                    v = r[h]
                    r = [(u-v*b) % p for u, b in zip(r, piv[h])]
                elif r[h]:
                    piv[h] = [b*pow(r[h], -1, p) % p for b in r]
                    break
        if len(piv) == len(supp):
            break
    need(len(piv) == len(supp), "torus-full-rank")


def desc(c):
    nums = [str(a) for a in c.a]
    while len(nums) > 1 and nums[-1] == "0":
        nums.pop()
    return "[" + ",".join(nums) + "]"


def run():
    for t in range(2, 134):
        generic_check(Fr(t))
    lines = []
    for k in ORDERS:
        Cy.k, Cy.phi = k, PHIS[k]
        q = Cy([0, 1])
        need(q**k == 1 and all(q**i != 1 for i in range(1, k)), "primitive")
        for j in (3, 4):
            co = transition(k, q, j)
            need(all(Fr(a).denominator == 1 for _, c in co for a in c.a), "integral-coefficients")
            plane_test(k, q, j, co)
            full_torus(k, q, j, co)
            lines.append("k=%d b%d " % (k, j) + " ".join(p+":"+desc(c) for p, c in co))
    buf = "\n".join(lines) + "\n"
    print(buf, end="")
    return hashlib.sha256(buf.encode("ascii")).hexdigest()

CHANGES = (
    ('"yx": q**-3', '"yx": q**-2'),
    ('"xy": -q**0', '"xy": q**0'),
    ('(-1)**r*q**(r-3)', '(-1)**r*q**(3-r)'),
    ('"xxy": q**-4', '"xxy": q**-3'),
    ('"xyx": -q**-2', '"xyx": q**-2'),
    ('"yxx": fact', '"yxx": -fact'),
    ('q**(r-3-3*h)', 'q**(r-3+3*h)'),
    ('range(r):', 'range(r-1):'),
    ('rev(plus(*terms))', 'plus(*terms)'),
    ('rev(v), y', 'v, y'),
    ('p = q**4 + q*q + 1', 'p = q**4 - q*q + 1'),
    ('("001000", q**-4)', '("001000", q**-3)'),
    ('(q*q+1)*q**-5', '(q*q-1)*q**-5'),
    ('("200001", q**-5)', '("200001", -q**-5)'),
    ('("000100", q**-6)', '("000100", q**-5)'),
    ('("001010", p*q**-8)', '("001010", -p*q**-8)'),
    ('-(q**4+q*q-1)*q**-9', '-(q**4-q*q-1)*q**-9'),
    ('("100020", p*q**-9)', '("100020", p*q**-8)'),
    ('-(q**4-1)*p*q**-11', '-(q**4+1)*p*q**-11'),
    ('("200011", p*q**-12)', '("200011", p*q**-11)'),
    ('("300002", q**-12)', '("300002", -q**-12)'),
    ('("yxy", q**3+q**-3)', '("yxy", q**3-q**-3)'),
    ('("xyy", -1)', '("xyy", 1)'),
    ('delta = lambda d: q**d-q**(-d)', 'delta = lambda d: q**d+q**(-d)'),
    ('e = -d*(n*(n-1)//2)', 'e = d*(n*(n-1)//2)'),
    ('-1 if k % 4 == 0 else 1', '1 if k % 4 == 0 else 1'),
    ('(-1)**(n+1)*q**(e % k)', '(-1)**n*q**(e % k)'),
    ('(q**d-q**((-d) % k))**n', '(q**d+q**((-d) % k))**n'),
    ('g = math.gcd(ell, 3)', 'g = math.gcd(ell, 1)'),
    ('k % 4 == 2 else 1', 'k % 4 == 0 else 1'),
    ('p if g == 1 else p[::-1]', 'p if g == 1 else p'),
    ('hh[DEG[l]]**a', 'hh[DEG[l]]**(2*a)'),
)


def mutation():
    import pathlib
    path = pathlib.Path(__file__)
    orig = path.read_bytes().decode("ascii")
    prog, tail = orig.split("CHANGES = (", 1)
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"]*sys.flags.optimize)
    with tempfile.TemporaryDirectory() as d:
        for j, (old, new) in enumerate(CHANGES):
            matches = [i for i, line in enumerate(prog.splitlines()) if old in line]
            if len(matches) > 1 and old == 'range(r):':
                matches = [i for i in matches if "for h in" in prog.splitlines()[i]]
            need(len(matches) == 1, ("ambiguous edit", j, old, matches))
            ls = prog.splitlines(keepends=True)
            i = matches[0]
            ls[i] = ls[i].replace(old, new)
            fn = os.path.join(d, "mutant_%02d.py" % j)
            data = "".join(ls) + "CHANGES = (" + tail
            with open(fn, "wb") as out:
                out.write(data.encode("ascii"))
            cp = subprocess.run([sys.executable] + flags + [fn, "--child"], capture_output=True)
            need(cp.returncode == 19 and cp.stdout.startswith(b"rejected:") and not cp.stderr, ("survivor", j))
    print("physical mathematical mutations rejected: %d/%d" % (len(CHANGES), len(CHANGES)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutation()
    elif sys.argv[1:] == ["--child"]:
        try:
            need(run() == "8a4a3a14ab7021fd27f36d2a12a0bad761221fa0cbad19c2a072bd47b5d23a15", "table digest")
        except (ValueError, ZeroDivisionError) as failure:
            print("rejected:", str(failure))
            sys.exit(19)
    else:
        digest = run()
        need(digest == "8a4a3a14ab7021fd27f36d2a12a0bad761221fa0cbad19c2a072bd47b5d23a15", "table digest")
        print("sha256", digest)
