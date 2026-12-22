import ast
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path


class CheckError(Exception):
    pass


# BEGIN CORE
def plus(a, b, k, p):
    out = dict(a)
    for x, val in b.items():
        y = (out.get(x, 0) + k*val) % p
        if y:
            out[x] = y
        else:
            out.pop(x, None)
    return out


def times(a, b, p):
    out = {}
    for x, v in a.items():
        for y, w in b.items():
            z = x + y
            out[z] = (out.get(z, 0) + v*w) % p
    return {z: v for z, v in out.items() if v}


def forms(q, p, g):
    d = 2*q+1
    # Check both the chosen true-top ratio and all denominators.
    if ((1-2*d)*g*g-6*g+3) % p:
        raise CheckError("bad top")
    if not ((2-2*d)*g-3) % p or p <= 2*d-1:
        raise CheckError("nonunit denominator")
    lam = 3*(g-1)*pow(((2-2*d)*g-3) % p, p-2, p) % p
    P = [{0: p-1}]
    T = [{}]
    for n in range(1, d+1):
        h = {0: 3} if n == 1 else {}
        for i in range(1, n):
            h = plus(h, times(P[i], P[n-i], p), n-1, p)
            h = plus(h, times(T[i], P[n-i], p), 6, p)
            h = plus(h, times(T[i], T[n-i], p), -3, p)
        if n < q:
            u = {}
        elif n < d-1:
            u = {1 << (8*(n-q)): 1}
        else:
            w = (lam if n == d-1 else g)*(2*n-1)+3
            if w % p == 0:
                raise CheckError("top divisor")
            u = plus({}, h, pow(w, p-2, p), p)
        T.append(u)
        h = plus(h, u, -3, p)
        P.append(plus({}, h, pow(2*n-1, p-2, p), p))
    rows = {}
    for n in range(d+1, 2*d+1):
        h = {}
        for i in range(max(0, n-d), min(d, n)+1):
            j = n-i
            h = plus(h, times(P[i], P[j], p), 1-n, p)
            h = plus(h, times(T[i], P[j], p), -6, p)
            h = plus(h, times(T[i], T[j], p), 3, p)
        if n >= 2*d-1 and h:
            raise CheckError("eliminated tail nonzero")
        if h:
            rows[n] = h
    return P, T, rows


def mons(q, W):
    out = [0]
    for i in range(q):
        step = 1 << (8*i)
        ext = []
        for m in out:
            wt = sum((q+j)*((m >> (8*j)) & 255) for j in range(i))
            ext.extend(m+k*step for k in range(1, (W-wt)//(q+i)+1))
        out.extend(ext)
    return sorted(out)


def lanes(x, p, ones, mask):
    # Each unsigned 32-bit lane of x is at most p*p+p, p < 128.
    quot = ((x*(65536//p)) >> 16) & mask
    rem = x-p*quot
    ge = ((rem+(256-p)*ones) >> 8) & ones
    return rem-p*ge


def rankcut(q, p, rows, W):
    ms = mons(q, W)
    if p >= 128:
        raise CheckError("lane limit")
    idx = {m: j for j, m in enumerate(ms)}
    ones = ((1 << (32*len(ms)))-1)//((1 << 32)-1)
    pivots = {}
    for n, row in rows.items():
        if n > W:
            continue
        for m in mons(q, W-n):
            a = sum(v << (32*idx[k+m]) for k, v in row.items())
            while a:
                k = (a.bit_length()-1)//32
                z = a >> (32*k)
                if k not in pivots:
                    pivots[k] = lanes(pow(z, p-2, p)*a, p, ones, 255*ones)
                    break
                a = lanes(a+(p-z)*pivots[k], p, ones, 255*ones)
    return len(pivots), len(ms)


def response(T, end):
    P = [F(-1)]
    for n in range(1, end+1):
        z = 3*int(n == 1)-3*T[n]
        for i in range(1, n):
            z += (n-1)*P[i]*P[n-i]+6*T[i]*P[n-i]-3*T[i]*T[n-i]
        P.append(F(z, 2*n-1))
    return P


def conjugate(q):
    N = 128*q**4+224*q**3+56*q*q-36*q-5
    D = 4*(q+1)*(4*q-1)*(64*q**4+48*q**3-36*q*q-27*q-3)
    return F(N, D)


def hdiag1(q):
    a = -36*(8*q**4+8*q**3+10*q*q-17*q+3)
    b = (2*q-1)**2*(2*q+1)*(4*q-1)*(4*q+1)
    return F(a, b)
# END CORE

# q, prime, both roots, weighted homogeneous layer W and monomial count.
CASES = [
    (2, 37, 25, 36, 16, 30),
    (3, 37, 30, 35, 20, 51),
    (4, 53, 11, 51, 26, 94),
    (5, 71, 37, 54, 32, 158),
    (6, 59, 28, 52, 38, 249),
    (7, 67, 52, 61, 44, 373),
    (8, 73, 16, 17, 50, 537),
    (9, 83, 53, 59, 58, 885),
    (10, 97, 15, 44, 66, 1398),
]


def check(ok, msg):
    if not ok:
        raise CheckError(msg)


def test_core(api):
    add, mul, build, mon, rank, tri, conj, h1, reduce = (api[k] for k in
        ("plus", "times", "forms", "mons", "rankcut", "response", "conjugate", "hdiag1", "lanes"))
    check(add({0: 2, 1: 3}, {1: 2, 2: 4}, 2, 7) == {0: 2, 2: 1}, "add")
    check(mul({0: 2, 1: 1}, {1: 1, 2: 2}, 5) == {1: 2, 3: 2}, "mul")
    for p in (7, 37, 97, 127):
        arr = [0, 1, p-1, p, p+1, p*p-1, p*p, p*p+p-1, p*p+p]
        o = sum(1 << (32*i) for i in range(len(arr)))
        dat = sum(v << (32*i) for i, v in enumerate(arr))
        check(reduce(dat, p, o, 255*o) == sum((v % p) << (32*i) for i, v in enumerate(arr)), "lane reduction")
    for q in range(2, 5):
        for W in range(2, 22):
            ref = {0}
            for j in range(q):
                ref = {m+(k << (8*j)) for m in ref for k in range(W//(q+j)+1)
                       if sum((q+i)*(m >> (8*i) & 255) for i in range(q))+k*(q+j) <= W}
            check(mon(q, W) == sorted(ref), "weighted monomials")
    sample = {3: {0: 1, 1: 2}, 4: {0: 2, 1: 4}, 5: {0: 3, 256: 3}}
    check(rank(2, 7, sample, 5) == (3, 5), "dependent rank")
    for q, p, l, h, W, N in CASES[:2]:
        d = 2*q+1
        for g in (l, h):
            P, T, rows = build(q, p, g)
            for seed in (1, 4, 12):
                ys = [seed*(1+i)+i*i for i in range(q)]
                def ev(a):
                    ans = 0
                    for m, v in a.items():
                        for i, y in enumerate(ys):
                            v *= pow(y, (m >> (8*i)) & 255, p)
                        ans += v
                    return ans % p
                pp, tt = list(map(ev, P)), list(map(ev, T))
                check(tt[q:d-1] == [x % p for x in ys], "inputs")
                for n in range(1, 2*d+1):
                    v = (pp[n]-3*tt[n] if n <= d else 0)-3*int(n == 1)
                    for i in range(max(0, n-d), min(n, d)+1):
                        v += (1-n)*pp[i]*pp[n-i]-6*tt[i]*pp[n-i]+3*tt[i]*tt[n-i]
                    check(v % p == ev(rows.get(n, {})), "uneliminated original")
            check(rank(q, p, rows, W) == (N, N), "small full rank")
    for m in range(2, 19):
        q = 3*m*m-1
        ss = []
        for x in (-6*m, 6*m):
            g = F(x-3, 4*q+1)
            L = F(3*(g-1), -4*q*g-3)
            ss.append(F((L+F(3, 4*q-1))*(3*g+4*q-2), (g+F(3, 4*q+1))*(L+4*q)))
        check(ss[1]-ss[0] == 12*m*conj(q), "conjugate difference")
    for q in range(2, 11):
        n = 2*q+1
        samples = []
        for u in (0, 1, -1):
            t = [0]*(n+1)
            t[q] = u
            p = tri(t, n)
            for j in range(1, n+1):
                v = p[j]-3*t[j]-3*int(j == 1)
                for i in range(j+1):
                    v += (1-j)*p[i]*p[j-i]-6*t[i]*p[j-i]+3*t[i]*t[j-i]
                check(not v, "original rational")
            samples.append(p[n])
        check(F(samples[1]+samples[2]-2*samples[0], 2) == h1(q), "quadratic shift")
    for q in (4, 6, 8, 12):
        n = 2*q+2
        for b in (0, 8, -24):
            ys = {}
            for u, w in ((0, 0), (1, 0), (-1, 0), (0, 1), (1, 1)):
                t = [0]*(n+1)
                t[1], t[q], t[q+2] = b, u, w
                ys[u, w] = tri(t, n)
            bot = ys[0, 0]
            for j in range(1, n+1):
                check(bool(bot[j].numerator % 2) == (j & (j-1) == 0), "bottom units")
                if j > 1 and j % 2:
                    check(bot[j].numerator % 4 == 0, "odd base")
            for j in range(q+1, 2*q):
                a = ys[1, 0][j]-bot[j]
                dlt = j-q
                check(F(a, 2).denominator % 2 and F(a, 2).numerator % 2 == (j % 2)*int((dlt & (dlt-1)) == 0), "linear shifts")
            h2 = F(ys[1, 0][n]+ys[-1, 0][n]-2*bot[n], 2)
            check(h2.numerator % 8 == 0 and h2.denominator % 2, "even square shift")
            mix = ys[1, 1][n]-ys[1, 0][n]-ys[0, 1][n]+bot[n]
            check(mix == F(-12*q*(2*q+5), (2*q-1)*(2*q+3)*(4*q+3)), "mixed zero shift")


MUT = {
    "lanes": (("65536//p", "65536//(p+1)"), ("(256-p)*ones", "(255-p)*ones")),
    "plus": (
        ("y = (out.get(x, 0) + k*val) % p", "y = (out.get(x, 0) - k*val) % p"),
        ("out = dict(a)", "out = {}"),
    ),
    "times": (
        ("z = x + y", "z = max(x, y)"),
        ("out.get(z, 0) + v*w", "out.get(z, 0) + v+w"),
    ),
    "forms": (
        ("h = {0: 3} if n == 1 else {}", "h = {0: 2} if n == 1 else {}"),
        ("times(T[i], P[n-i], p), 6, p", "times(T[i], P[n-i], p), 5, p"),
    ),
    "mons": (
        ("step = 1 << (8*i)", "step = 1 << (7*i)"),
        ("(W-wt)//(q+i)+1", "(W-wt)//(q+i)"),
    ),
    "rankcut": (
        ("if n > W:", "if n >= W:"),
        ("for m in mons(q, W-n):", "for m in mons(q, 0):"),
    ),
    "response": (
        ("z = 3*int(n == 1)-3*T[n]", "z = 3*int(n == 1)-2*T[n]"),
        ("P.append(F(z, 2*n-1))", "P.append(F(z, 2*n+1))"),
    ),
    "conjugate": (
        ("128*q**4+224*q**3", "128*q**4-224*q**3"),
        ("4*(q+1)*(4*q-1)", "4*(q+1)*(4*q+1)"),
    ),
    "hdiag1": (
        ("10*q*q-17*q+3", "10*q*q-17*q-3"),
        ("(2*q-1)**2*(2*q+1)", "(2*q+1)**2*(2*q+1)"),
    ),
}

def test_audit(src):
    a, b = src.index("# BEGIN CORE")+len("# BEGIN CORE"), src.index("# END CORE")
    core = src[a:b]
    tree = ast.parse(src, feature_version=9)
    for n in ast.walk(tree):
        check(not isinstance(n, (ast.Assert, ast.Div, ast.Match if hasattr(ast, "Match") else ast.Assert)), "forbidden syntax")
        check(not (isinstance(n, ast.Constant) and isinstance(n.value, float)), "float")
        check(not (isinstance(n, ast.Attribute) and n.attr == "bit_count"), "3.10+")
        check(not (isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) and isinstance(n.right, ast.UnaryOp)), "negative exponent")
    funcs = ast.parse(core).body
    check({fn.name for fn in funcs} == set(MUT), "mutation coverage")
    for fn in funcs:
        body = ast.get_source_segment(core, fn)
        for old, new in MUT[fn.name]:
            check(core.count(old) == 1 and body.count(old) == 1, "anchor "+old)
            env = {"CheckError": CheckError, "F": F}
            exec(compile(core.replace(old, new), "<mutation>", "exec"), env)
            try:
                test_core(env)
            except CheckError:
                continue
            raise CheckError("surviving mutant "+old)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    check(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n"), "source encoding")
    check(max(map(len, raw.splitlines())) <= 240, "source width")
    test_core(globals())
    test_audit(raw.decode("utf-8"))
    for q, p, l, h, W, N in CASES:
        d = 2*q+1
        check(all(p % k for k in range(2, p)), "not prime")
        roots = [g for g in range(p) if ((1-2*d)*g*g-6*g+3) % p == 0]
        check(roots == [l, h] and W//q < 255, "prime splitting or encoding")
        for g in roots:
            P, T, rows = forms(q, p, g)
            check(all(sum((q+j)*((m >> (8*j)) & 255) for j in range(q)) <= n for n, row in rows.items() for m in row), "homogeneous layer")
            check(rankcut(q, p, rows, W) == (N, N), "rank certificate")
    print(json.dumps({"q": [r[0] for r in CASES], "branches": 2*len(CASES), "mutations": sum(map(len, MUT.values())), "status": "verified"}, sort_keys=True))


if __name__ == "__main__":
    main()
