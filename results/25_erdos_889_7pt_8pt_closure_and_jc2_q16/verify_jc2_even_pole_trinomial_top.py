import ast
import hashlib
import sys
from fractions import Fraction as F
from pathlib import Path


class Semantic(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Semantic(label)


def vi(n):
    n = abs(n)
    if n == 0:
        raise ValueError("finite valuation required")
    return (n & -n).bit_length() - 1


def val(x):
    if not x:
        return 10 ** 8
    x = F(x)
    return vi(x.numerator) - vi(x.denominator)


def get(a, k):
    return a[k] if 0 <= k < len(a) else 0


def conv(a, b, k):
    return sum(a[j] * b[k-j] for j in range(max(0, k-len(b)+1), min(k+1, len(a))))


def residual(p, t, k, scale=1):
    return ((1-k)*conv(p, p, k) + scale*get(p, k) - 3*(k == 1)*scale*scale
            - 6*conv(t, p, k) + 3*conv(t, t, k) - 3*scale*get(t, k))


def bottom(t, n):
    p = [F(-1)]
    for k in range(1, n+1):
        p.append(-F(residual(p, t, k), 2*k-1))
    return p


def top_hq(i, j):
    if i == j:
        return F(-6*(i+1), (2*i-1)*(4*i-1))
    return F(-6*(4*i*j+i+j-2), (2*i-1)*(2*j-1)*(2*i+2*j-1))


def overflow_coeff(low, d, j, h, k):
    def row(y, z):
        t = list(low)+[0]*(d+1-len(low))
        t[j] += y
        t[h] += z
        return residual(bottom(t, d), t, k)
    if j == h:
        return (row(1, 0)+row(-1, 0))/2-row(0, 0)
    return row(1, 1)-row(1, 0)-row(0, 1)+row(0, 0)


def weights(q, d):
    levels = [vi(i+1) for i in range(q, d+1)]
    limit = max(levels) + 1
    f = [0] * len(levels)
    step = limit
    for h in range(len(f)-1, 0, -1):
        f[h-1] = f[h] + step
        step += levels[h-1] + 1
    return f, 2*f[0]+limit


def leading_steps(q):
    v0 = 0
    if q % 8 != 2:
        raise ValueError("q=2 mod 8 only")
    v1, v2 = -1, -2
    v3 = v1+v2+val(top_hq(q+1, q+2))-val(top_hq(q, q+3))
    v4 = 2*v2+val(top_hq(q+2, q+2))-val(top_hq(q, q+4))
    price = 5-2*v4
    return (v0, v1, v2, v3, v4), price


def fork(r):
    b = -r/2-F(1, 4)
    c = -r-b
    return b, c


def fork_joint(q, b):
    d = 2*q
    w2 = F(2*(d+1), 3)
    def rows(a, c):
        t = [0]*(d+1)
        t[q], t[q+1], t[d] = b, c, a
        return bottom(t, d+1)[d:d+2]
    (l, j), (p, g), (m, n) = rows(0, 0), rows(1, 0), rows(0, 1)
    p, g, m, n = p-l, g-j, m-l, n-j
    x, y = p-m*g/n, l-m*j/n
    norm = (1-x)*(1-x)-w2*x*x
    a0, a1 = y*(1-x+w2*x)/norm, y/norm
    c0, c1 = -(g*a0+j)/n, -g*a1/n
    return (a0, a1), (c0, c1), (p*a0+m*c0+l, p*a1+m*c1), (g*a0+n*c0+j, g*a1+n*c1)


def top_exact(s, c, n):
    h = 1+2*s
    d = 6*s*s-1
    m = 3*h*(h-1)
    a = [1, 1, c]
    u = [F(1, h)]
    for i in range(1, n+1):
        sq = sum(u[k]*u[i-k] for k in range(1, i))
        mix = sum(get(a, k)*u[i-k] for k in range(1, i+1))
        rhs = (1-2*d+i)*sq-6*mix+3*conv(a, a, i)
        u.append(F(h, 2*(m-i))*rhs)
    return u


def resonance(s):
    h = 1+2*s
    d = 6*s*s-1
    m = 3*h*(h-1)
    u1 = F(3*(h-1), m-1)
    beta = F(h, 2*(m-2))*((3-2*d)*u1*u1-6*u1+3)
    aa = F(3*(h-1), m-2)
    return beta, aa, -beta/(aa-1)


def tri_slice(s, c):
    beta, aa, _ = resonance(s)
    x = beta+aa*c
    mu = min(val(x), val(c))
    if mu >= 0 or val(x-c) != mu:
        return None
    h = 1+2*s
    depth = 2*mu-1-vi(3*h*(h-1)-4)
    return mu, depth, depth


def oddclock(t, n):
    # t[0]=0; odd t is x mod 2.
    ans = []
    for m in range(1, n+1, 2):
        b = F((m == 1)-get(t, m), 2)
        shift = int(m >= 3 and ((m-1) & (m-2)) == 0)
        if (b.numerator+shift*b.denominator) % 2:
            ans.append(m)
    return ans


def half_gap(q, d):
    j = 1 << (q-1).bit_length()
    if d < j or d >= 2*q or q < 7:
        raise ValueError("domain")
    if d == j:
        return "boundary"
    if j//2+1 < q:
        last = j//2+1
    else:
        last = j//4+1
    return "excluded" if j+last > d else "blind"


# Descending rows are solved, not assigned. p index in this routine runs backwards.
def upper_mod(s, ell, prime):
    d = 6*s*s-1
    h = 1+2*s
    m = 3*h*(h-1)
    u = [pow(h, -1, prime)]
    for i in range(1, d-ell):
        sq = sum(x*y for x, y in zip(u[1:], u[:0:-1])) % prime
        rhs = (1-2*d+i)*sq-6*u[-1]+6*(i == 1)+3*(i == 2)
        u.append((h*rhs*pow(2*(m-i), -1, prime)) % prime)
    return [0]*(ell+1)+u[::-1]


def affine_row(high, d, ell, k, prime):
    def t(j):
        return int(j == d or j == d-1)
    v = get(high, k)
    row = [(2*k-1)*v+3*t(k)]
    for j in range(1, ell+1):
        row.append(2*(1-k)*get(high, k-j)-6*t(k-j))
    for j in range(1, ell+1):
        row.append(-6*get(high, k-j)+6*t(k-j))
    e0 = (1-k)*conv(high, high, k)-6*(get(high, k-d)+get(high, k-d+1))
    return [a % prime for a in row+[-e0]]


def minor(rows, prime, width):
    # Searched rows of a rectangular matrix; return actual independent row IDs and det.
    basis = {}
    chosen, pivots = [], []
    det = 1
    for nr, row in enumerate(rows):
        a = row[:]
        for j in sorted(basis):
            x = a[j]
            if x:
                b = basis[j]
                a = [(y-x*z) % prime for y, z in zip(a, b)]
        j = next((k for k in range(width) if a[k]), width)
        if j == width:
            continue
        det = det*a[j] % prime
        if sum(k > j for k in pivots) % 2:
            det = -det % prime
        chosen.append(nr)
        pivots.append(j)
        inv = pow(a[j], -1, prime)
        basis[j] = [v*inv % prime for v in a]
        if len(chosen) == width:
            return chosen, det
    return chosen, 0


def certificate(s, ell, prime):
    d = 6*s*s-1
    high = upper_mod(s, ell, prime)
    rows = (affine_row(high, d, ell, k, prime) for k in range(d+ell, 2*ell, -1))
    ij, det = minor(rows, prime, 2*ell+2)
    return tuple(d+ell-i for i in ij), det


def sample_suite(stop=33, limit=18):
    p = 1000003
    payload = []
    for s in range(2, stop):
        d = 6*s*s-1
        ell = min(limit, (d-2)//3)
        for sign in (1, -1):
            rr, det = certificate(sign*s, ell, p)
            need(len(rr) == 2*ell+2 and det != 0, "rank family")
            payload.append("%d:%d:%s:%d" % (sign*s, ell, ",".join(map(str, rr)), det))
    return len(payload), hashlib.sha256(("\n".join(payload)+"\n").encode("ascii")).hexdigest()


def check_base():
    t = [0, -5, F(7, 3)]
    z = bottom(t, 12)
    for k in range(len(z)):
        direct = (1-k)*sum(z[i]*z[k-i] for i in range(k+1))+z[k]-3*(k == 1)
        direct += sum((-6*get(t, i)*z[k-i]+3*get(t, i)*get(t, k-i)) for i in range(k+1))-3*get(t, k)
        need(direct == residual(z, t, k) == 0, "bottom exact")
    need(val(F(-24, 7)) == 3 and val(F(3, 32)) == -5 and val(0) > 1000, "valuation")


def check_ceiling():
    for q in range(4, 29):
        d = 2*q-1
        f, ceiling = weights(q, d)
        taus = [vi(i+1) for i in range(q, d+1)]
        need(f[-1] == 0 and ceiling == 2*max(f)+1+max(taus), "ceiling normalization")
        for h in range(len(f)):
            if 0 < h < len(f)-1:
                need(f[h-1]+f[h+1]-2*f[h] == taus[h]+1, "local gap")
            for u in range(h+1):
                for w in range(u, min(2*h-u+1, len(f))):
                    if (u, w) != (h, h):
                        need(f[u]+f[w] > 2*f[h]+taus[h], "convex separation")
    low = [0, F(-3, 5), 2, 7]
    for j, h in ((4, 4), (4, 5), (4, 7), (5, 5), (6, 7)):
        for k in range(8, 2*7+1):
            coef = overflow_coeff(low, 7, j, h, k)
            need(val(coef) >= 1 and (j+h <= k or coef == 0), "integral low block")
            if j == h and k == 2*j:
                need(coef == F(6*(j+1), 2*j-1), "direct coefficient independent of low block")
    for i, j in [(4, 4), (5, 5), (4, 5), (6, 8)]:
        n = i+j
        def run(b, c):
            t = [0]*(n+1)
            t[i] += b
            t[j] += c
            return bottom(t, n)[-1]
        if i == j:
            observed = (run(1, 0)+run(-1, 0)-2*run(0, 0))/2
        else:
            observed = run(1, 1)-run(1, 0)-run(0, 1)+run(0, 0)
        need(observed == top_hq(i, j), "quadratic diagonal")


def check_endpoint():
    q, d = 10, 19
    b = F(1, 2**20)
    def coupled(a, c):
        t = [0]*(d+1)
        t[q], t[q+1], t[d] = b, c, a
        p = bottom(t, d)
        return [residual(p, t, n) for n in (2*q, 2*q+1)]
    w, a1, c1 = coupled(0, 0), coupled(1, 0), coupled(0, 1)
    x, y = a1[0]-w[0], c1[0]-w[0]
    z, u = a1[1]-w[1], c1[1]-w[1]
    den = x*u-y*z
    need(den != 0, "joint pivots")
    a, c = (w[1]*y-w[0]*u)/den, (w[0]*z-w[1]*x)/den
    need(coupled(a, c) == [0, 0] and 2*val(b) == 1+val(a) and val(c) == val(b)-1, "joint overflow")
    for q in (10, 18, 26, 34):
        steps, price = leading_steps(q)
        need(steps == (0, -1, -2, -3, -5) and price == 15, "extra prices")
    for r in (F(3), F(11, 2), F(17, 3)):
        b, c = fork(r)
        need(1+2*b == F(1, 2)-r and 1+b+c == 1-r and c-b == F(1, 2), "even top balance")
    for q in (4, 6):
        w2 = F(2*(2*q+1), 3)
        for b in (F(1, 256), F(3, 512)):
            a, c, p, over = fork_joint(q, b)
            need(over == (0, 0) and a == (p[0]+w2*p[1], p[0]+p[1]), "joint even original")
            r = -min(val(a[0]), val(a[1])+F(1, 2))
            cv = min(val(c[0]), val(c[1])+F(1, 2))
            need(fork(r) == (val(b), cv) and r > 1, "ramified true row prices")
    # True equations at 2q+1: extract shifted linear and shifted-square coefficients.
    q = 4
    d = 2*q
    def shifted(a, b, c):
        t = [0]*(d+1)
        t[q], t[q+1], t[d] = b, c, a
        return bottom(t, d+1)[-1]
    lin = (shifted(1, 0, 0)-shifted(-1, 0, 0))/2
    sq = (shifted(0, 1, 0)+shifted(0, -1, 0))/2-shifted(0, 0, 0)
    mix = shifted(0, 1, 1)-shifted(0, 1, 0)-shifted(0, 0, 1)+shifted(0, 0, 0)
    need(val(lin) == 1 and val(sq) >= 2 and mix == top_hq(q, q+1), "even top overflow")


def check_tri():
    yes = 0
    misses = 0
    for s in (-5, -4, -3, -2, 2, 3, 4, 5):
        d = 6*s*s-1
        beta, aa, cc = resonance(s)
        need(val(cc) == -2, "exception radius")
        for c in [F(1, 2**k) for k in range(1, 10)]+[cc, cc+F(16), 3*cc]:
            u = top_exact(s, c, 5)
            ta = [1, 1, c]
            for i in range(6):
                e = (1-2*d+i)*conv(u, u, i)-6*conv(ta, u, i)+3*conv(ta, ta, i)
                need(e == 0, "original top row")
            need(u[2] == beta+aa*c and beta+aa*cc == cc, "resonance center")
            forecast = tri_slice(s, c)
            if forecast is None:
                need(val(c) == -2 and val(u[2]-c) > val(c), "only resonance")
                misses += 1
            else:
                need(tuple(map(val, u[3:6])) == forecast and val(u[3]*u[5]/(u[4]*u[4])) > 0, "cross ratio")
                yes += 1
    need(yes > 60 and misses >= 16, "nonvacuous partitions")


def check_odd():
    samples = [[0, 1], [0, 5, 3, 2, 7], [0, -1, 2, 4, 3, 2], [0, 7, F(5, 3), F(10, 7), 2, 6]]
    for t in samples:
        z = bottom(t, 39)
        need(oddclock(t, 39) == [i for i in range(1, 40, 2) if val(z[i]) == 1], "general odd positions")
    for j in (8, 16, 32, 64):
        for q in range(max(7, j//2+1), j+1):
            for d in range(j+1, 2*q):
                direct = any(i < q and j+i > d for i in oddclock([0, 1], q-1))
                need((half_gap(q, d) == "excluded") == direct, "precise blind boundary")


def det_square(mat, prime):
    a = [row[:] for row in mat]
    d = 1
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            d = -d
        x = a[j][j]
        d = d*x % prime
        for i in range(j+1, len(a)):
            y = a[i][j]*pow(x, -1, prime) % prime
            a[i] = [(v-y*w) % prime for v, w in zip(a[i], a[j])]
    return d


def check_linear():
    p = 1000003
    for s in (2, -2, 3, -3):
        ell = 3
        d = 6*s*s-1
        q = upper_mod(s, ell, p)
        hi = [0]*(d-1)+[1, 1]
        for k in range(d+ell+1, 2*d+1):
            need(residual(q, hi, k, 0) % p == 0, "upstream original solved")
        unknown = [7, 11, -5, 13, 2, 9, -4]
        pp, tt = q[:], hi[:]
        pp[0] = -unknown[0]
        pp[1:ell+1] = unknown[1:ell+1]
        tt[1:ell+1] = unknown[ell+1:]
        for k in range(2*ell+1, d+ell+1):
            row = affine_row(q, d, ell, k, p)
            lhs = sum(i*j for i, j in zip(unknown, row))-row[-1]
            need((lhs-residual(pp, tt, k, unknown[0])) % p == 0, "affine coefficient identity")
        rows, det = certificate(s, ell, p)
        mat = [affine_row(q, d, ell, k, p) for k in rows]
        need(len(rows) == 2*ell+2 and det != 0 and det == det_square(mat, p), "joint rank")
    mat = [[0, 4, 2], [0, 2, 1], [0, 0, 9], [5, 1, 2]]
    idx, det = minor(mat, p, 3)
    need(idx == [0, 2, 3] and det == det_square([mat[k] for k in idx], p), "pivot ordering")
    idx, det = minor(mat[:3], p, 3)
    need(idx == [0, 2] and det == 0, "rank deficiency")


def check_family():
    expected = "84622d30cbace1cf738354229eae15a996720340bd8f8ef5a375a45ed79c8034"
    need(sample_suite(5, 18) == (6, expected), "certificate enumeration")


def mutations():
    # Build needles across source literals: the target is present exactly once in the module.
    return [
        ("base", "(1-k)*conv(p, ", "p, k)", "(2-k)*conv(p, p, k)"),
        ("base", "- 6*conv(t, ", "p, k)", "- 5*conv(t, p, k)"),
        ("base", "-F(residual(p, t, k), ", "2*k-1)", "-F(residual(p, t, k), 2*k+1)"),
        ("ceiling", "F(-6*(i+1), ", "(2*i-1)*(4*i-1))", "F(-6*i, (2*i-1)*(4*i-1))"),
        ("ceiling", "4*i*j+i+j", "-2), (2*i-1)", "4*i*j+i+j-1), (2*i-1)"),
        ("ceiling", "residual(bottom(t, d)", ", t, k)", "residual(bottom(t, d+1), t, k)"),
        ("ceiling", "return (row(1, 0)+row(-1, 0))", "/2-row(0, 0)", "return (row(1, 0)+row(-1, 0))/2+row(0, 0)"),
        ("ceiling", "max(levels) ", "+ 1", "max(levels) + 2"),
        ("ceiling", "step += levels[h-1]", " + 1", "step += levels[h] + 1"),
        ("ceiling", "return f, 2*", "f[0]+limit", "return f, limit+2*f[0]-1"),
        ("endpoint", "v3 = v1+", "v2+val", "v3 = 2*v1+val"),
        ("endpoint", "v4 = 2*v2+", "val", "v4 = v1+v2+val"),
        ("endpoint", "price = 5-", "2*v4", "price = 3-2*v4"),
        ("endpoint", "-r/2-F(1, ", "4)", "-r/2-F(1, 2)"),
        ("endpoint", "c = -r", "-b", "c = -r+b"),
        ("endpoint", "y*(1-x+", "w2*x)/norm", "y*(1-x-w2*x)/norm"),
        ("endpoint", "c0, c1 = -(g*a0+", "j)/n, -g*a1/n", "c0, c1 = -(g*a0+j)/n, g*a1/n"),
        ("tri", "mix+3*conv(", "a, a, i)", "mix+2*conv(a, a, i)"),
        ("tri", "(1-2*d+i)*sq", "-6*mix", "(1-2*d-i)*sq-6*mix"),
        ("tri", "F(h, 2*(m-i))", "*rhs", "F(h, 2*(m+i))*rhs"),
        ("tri", "aa = F(3*(h-1)", ", m-2)", "aa = F(3*(h-1), m-1)"),
        ("tri", "-beta/", "(aa-1)", "-beta/(aa+1)"),
        ("tri", "mu = min(val(x), ", "val(c))", "mu = max(val(x), val(c))"),
        ("tri", "val(x-c) !=", " mu", "val(x-c) < mu"),
        ("tri", "2*mu-1-vi(3*h*", "(h-1)-4)", "2*mu-1+vi(3*h*(h-1)-4)"),
        ("odd", "F((m == 1)-", "get(t, m), 2)", "F((m == 1)-get(t, m), 4)"),
        ("odd", "int(m >= 3 and ", "((m-1)", "int(m >= 5 and ((m-1)"),
        ("odd", "last = j//2", "+1", "last = j//2"),
        ("odd", 'if j+last > d ', 'else "blind"', 'if j+last >= d else "blind"'),
        ("linear", "range(1, d-", "ell):", "range(1, d-ell-1):"),
        ("linear", "zip(u[1:], u", "[:0:-1])", "zip(u[1:], u[1:])"),
        ("linear", "rhs = (1-2*d+i)*sq-6*", "u[-1]+6*(i == 1)", "rhs = (1-2*d+i)*sq-6*u[-1]+3*(i == 1)"),
        ("linear", "row = [(2*k-1)", "*v+3*t(k)]", "row = [(2*k+1)*v+3*t(k)]"),
        ("linear", "k-j)-6*", "t(k-j))", "k-j)-3*t(k-j))"),
        ("linear", "-6*get(high, k-j)", "+6*t(k-j)", "-6*get(high, k-j)+3*t(k-j)"),
        ("linear", "+get(high, k-d", "+1))", "+get(high, k-d-1))"),
        ("linear", "det = det*a[j]", " % prime", "det = (det+a[j]) % prime"),
        ("linear", "sum(k > j for k ", "in pivots)", "sum(k < j for k in pivots)"),
        ("linear", "y-x*z) % prime ", "for y, z in zip(a, b)", "y+x*z) % prime for y, z in zip(a, b)"),
        ("linear", "tuple(d+ell-i ", "for i in ij)", "tuple(d+ell-i-1 for i in ij)"),
        ("family", "for s in range(2, ", "stop):", "for s in range(3, stop):"),
        ("family", "min(limit, (d-2)", "//3)", "min(limit, (d-2)//4)"),
        ("family", "for sign in (1, ", "-1):", "for sign in (-1, 1):"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    src = raw.decode("utf-8")
    need(b"\r" not in raw and not raw.startswith(bytes([239, 187, 191])), "LF/BOM")
    need(max(map(len, raw.splitlines())) <= 240, "width")
    tree = ast.parse(src, feature_version=(3, 9)) if sys.version_info >= (3, 11) else ast.parse(src)
    for node in ast.walk(tree):
        need(type(node).__name__ not in {"Assert", "Match"}, "syntax")
        need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float")
        need(not (isinstance(node, ast.Attribute) and node.attr == "bit_count"), "api")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            need(not isinstance(node.right, ast.UnaryOp), "negative power")
    for group in ("base", "ceiling", "endpoint", "tri", "odd", "linear", "family"):
        globals()["check_"+group]()
    for group, left, right, new in mutations():
        old = left+right
        need(src.count(old) == 1, "unique: "+old)
        module = {"__name__": "mutant"}
        exec(compile(src.replace(old, new, 1), "<semantic-variant>", "exec"), module)
        try:
            module["check_"+group]()
        except module["Semantic"]:
            continue
        raise Semantic("surviving mutation: "+old)
    count, digest = sample_suite()
    need((count, digest) == (62, "8ed6ac8010687cada312f9ff9fbd900f1a3892711011be2a371bdb41c37169be"), "complete corpus")
    print("jc2_epole: affine overflow, convex ceiling, even fork, and five endpoint prices verified")
    print("Odd clock and exact blind interval; trinomial resonance and shifted cross ratio verified")
    print("Binomial: 62 rank certificates, s=2..32, both signs, low degree <= min(18,(d-2)//3)")
    print("Certificate transcript SHA-256:", digest)
    print("Semantic source mutations rejected: %d/%d" % (len(mutations()), len(mutations())))


if __name__ == "__main__":
    main()
