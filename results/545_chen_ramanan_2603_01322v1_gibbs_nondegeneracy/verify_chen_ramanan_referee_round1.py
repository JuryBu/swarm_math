"""Independent rational audit. Run: python3 -B -S verify_blind_referee_chen_ramanan.py"""
import ast
import functools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")

class MathError(Exception):
    pass

def ck(ok, label):
    if not ok:
        raise MathError(label)

Z = (F(0), F(0))
SCALE = 1 << 76

def add(x, y):
    return (x[0] + y[0], x[1] + y[1])

def mul(k, x):
    a, b = k * x[0], k * x[1]
    return (min(a, b), max(a, b))

def diff(x, y):
    return add(x, mul(-1, y))

def near(x, y):
    z = diff(x, y)
    return z[0] <= 0 <= z[1] and z[1] - z[0] < F(1, 10**13)

def base_log(x):
    # 1 <= x <= 2. Positive atanh series; bound tail by its first denominator and geometric ratio.
    y = F(x - 1, x + 1)
    r = y * y
    z = y
    acc = F(0)
    for i in range(22):
        acc += F(2 * z, 2 * i + 1)
        z *= r
    tail = F(2 * z, 45 * (1 - r))
    return (F((SCALE * acc).__floor__(), SCALE), F((SCALE * (acc + tail)).__ceil__(), SCALE))

L2 = base_log(F(2))

@functools.lru_cache(None)
def ln(x):
    x = F(x)
    ck(x > 0, "log domain")
    n = 0
    while x < 1:
        x *= 2
        n -= 1
    while x > 2:
        x *= F(1, 2)
        n += 1
    return add(base_log(x), mul(n, L2))

def entropy(ps):
    ck(sum(ps) == 1 and min(ps) >= 0, "law")
    out = Z
    for x in ps:
        if x:
            out = add(out, mul(-x, ln(x)))
    return out

def kl(ps, qs):
    out = Z
    for p, q in zip(ps, qs):
        if p:
            ck(q > 0, "domination")
            out = add(out, mul(p, ln(F(p, q))))
    return out

def h2(s):
    return entropy((1 - s, s))

def cells(s, t):
    return (1 - s - t, t, t, s - t)  # alter: 1 - s - t => 1 + s - t

def marg(q, n):
    return tuple(sum(q[i*n:(i+1)*n]) for i in range(n))

def outer(p):
    return tuple(x * y for x in p for y in p)

def direct(k, q, nu):
    p = marg(q, len(nu))
    return add(kl(p, nu), mul(F(k, 2), kl(q, outer(p))))  # alter: F(k, 2) => F(k, 3)

def gap(k, s, t):
    v = mul(k - 1, h2(s))  # alter: k - 1 => k + 1
    v = add(v, mul(F(-k, 2), entropy(cells(s, t))))  # alter: F(-k, 2) => F(-k, 3)
    return add(v, mul(s, L2))  # alter: mul(s, L2) => mul(-s, L2)

def energy(q, h):
    a, b, c = h
    return a * q[0] + b * (q[1] + q[2]) + c * q[3]  # alter: q[1] + q[2] => q[1] - q[2]

def cubic(s, t):
    return 10 * s - 210 * t  # alter: 210 => 200

def quintic(s, t):
    return 4 + 3 * s - 21 * t  # alter: 21 => 20

def affine(x):
    return F(x - 1, 6)  # alter: x - 1 => x + 1

def af_threshold(c, k):
    return F(c - k, 6)  # alter: c - k => c - 1

def ray(h):
    a, b, c = h
    return F(c - a, a + c - 2 * b)  # alter: 2 * b => b

def outside(s, w):
    return (1 + w) * s  # alter: 1 + w => 1 - w

def triple(w):
    a = 1 + w
    return (F(w, a), F(w, a), F(1 - w, a))  # alter: 1 - w => 1 + w

def cc(w):
    return mul(1 + w, entropy(triple(w)))  # alter: mul(1 + w => mul(1 - w

def slope_ratio(w):
    return F(1 - w * w, w * w)  # alter: 1 - w => 1 + w

def coef(k, w):
    return k - 1 - F(k * (1 + w), 2)  # alter: k - 1 => k

def slope(k, w):
    return diff(L2, mul(F(k, 2), cc(w)))  # alter: F(k, 2) => F(k, 4)

def integer_margin():
    return 2**7 * 20**10 - 22**11  # alter: 20**10 => 20**9

def lift(q):
    ans = []
    block, cond = (0, 0, 1), (F(1, 2), F(1, 2), F(1))
    for i in range(3):
        for j in range(3):
            ans.append(q[2*block[i]+block[j]] * cond[i] * cond[j])  # alter: cond[i] * cond[j] => cond[i]
    return tuple(ans)

def collapse(q):
    a = q[0] + q[1] + q[3] + q[4]  # alter: q[3] + q[4] => q[3] - q[4]
    return (a, q[2] + q[5], q[6] + q[7], q[8])

def clone_matrix(q, d):
    # Original two-state joint law. Label 0 can split into labels 0 or 2.
    parent = (0, 1, 0)
    keep = (1 - d, F(1), d)
    return tuple(q[2*i+j] * a * b for i, a in zip(parent, keep) for j, b in zip(parent, keep))

def clone_t(s):
    return s * (1 - s)  # alter: 1 - s => 1 + s

def clone_energy(s):
    return -200 * s + 210 * s * s  # alter: -200 => -210

def corr(error, cost1, cost2):
    return F(-error, cost1 - cost2)  # alter: -error => error

def deriv(k, t, b, g):
    return -t + (F(k, 2) - 1)*b - F(k, 2)*g  # alter: -t + => t +

def orig_deriv(k, vzero, ezero):
    return (k - 1)*vzero - F(k, 2)*ezero  # alter: k - 1 => k + 1

def mix_gap(q0, u):
    k = 3
    q = clone_matrix(q0, u)
    p0, p = marg(q0, 2), marg(q, 3)
    pu = p0[0]
    dh = diff(entropy(p), entropy(p0))
    dj = diff(entropy(q), entropy(q0))
    ck(near(dh, mul(pu, h2(u))), "recoverable vertex labels")
    ck(near(dj, mul(2*pu, h2(u))), "independent endpoint splits")
    nu = (F(1, 2), F(1, 3), F(1, 6))
    old = (q0[0], q0[1], 0, q0[2], q0[3], 0, 0, 0, 0)
    linear = mul(pu * u, ln(F(nu[0], nu[2])))  # alter: nu[0], nu[2] => nu[2], nu[0]
    ck(near(diff(direct(k, q, nu), direct(k, old, nu)), diff(linear, dh)), "nonuniform split prior")

def prob_bound(n):
    return F(2, 3)**n  # alter: F(2, 3) => F(1, 3)

def shifted(c, delta):
    return c + delta  # alter: c + delta => c - delta

def witness(k, h, eps):
    return k * energy(cells(eps, F(0)), h)  # alter: eps, F(0) => eps, eps

def e6ratio():
    return F(8, 5)**4 * F(1, 5)  # alter: **4 => **3

def printed_D(s):
    # Exponential of the *printed* derivative on D3, not the correct rate derivative.
    return F((1-s)**4, 2**3 * s * (5-6*s)**3)  # alter: 2**3 => 2**2

def true_D(s):
    return F(32*(1-s)**4, s*(5-6*s)**3)  # alter: 32* => 16*

def second_D(s):
    return F(9*s-5, s*(1-s)*(5-6*s))  # alter: 9*s-5 => 9*s+5

def appendix():
    # Correct R' and R'' on t=s/5. Verify log-derivative algebra after clearing denominators.
    for j in range(1, 81):
        s = F(j, 100)
        w = F(1, 5)
        aa, ab, ba, bb = cells(s, s*w)
        # 2R'=8log((1-s)/s)+5log(ab^(2w)*bb^(1-w)/aa^(1+w))+2log2.
        g = add(mul(8, ln(F(1-s, s))), mul(2, L2))
        g = add(g, add(mul(2, ln(ab)), add(mul(4, ln(bb)), mul(-6, ln(aa)))))
        ck(near(mul(2, ln(true_D(s))), g), "true D3 first derivative")
        ck(second_D(s) == F(-4, 1-s) - F(1, s) + F(18, 5-6*s), "D3 curvature")
    l, r = F(731, 1000), F(732, 1000)
    dl = ln(true_D(l))
    ck(dl[0] > F(-1, 100) and dl[1] < 0 and ln(true_D(r))[0] > 0, "unique minimum bracket")
    z = gap(5, l, F(l, 5))
    ck(z[0] > F(2, 1000) and add(z, mul(r-l, dl))[0] > F(199, 100000), "D3 tangent certificate")

N2 = (F(2, 3), F(1, 3))
N3 = (F(1, 3),)*3
H3, H5 = (0, -100, 10), (4, -5, 7)
P = (F(1), F(0), F(0), F(0))

def smoke():
    ck(L2[0] > F(69314718, 10**8) and L2[1] < F(69314719, 10**8), "log anchor")
    ck(near(ln(F(3, 2)), diff(ln(3), ln(2))), "range reduction")
    ck(near(ln(1), Z), "log one")
    s, t = F(2, 5), F(1, 10)
    q = cells(s, t)
    ck(q == (F(1, 2), t, t, F(3, 10)), "nonnegative normalized edge cells")
    for k in (2, 3, 5):
        v = direct(k, q, N2)
        ck(near(diff(v, ln(F(3, 2))), gap(k, s, t)), "two independent rate formulas")
    ck(energy(q, H3) == cubic(s, t) == -17, "cubic orientation")
    ck(energy(q, H5) == quintic(s, t) == F(31, 10), "quintic orientation")
    ck(3 * energy(outer(N2), H3) == -130 and (3*min(H3), 3*max(H3)) == (-300, 30), "energy scale")
    ck(5 * energy(outer(N2), H5) == F(5, 3), "quintic typical")
    ck(tuple(affine(x) for x in H5) == (F(1, 2), -1, 1), "Example 4.6 entries")
    ck(af_threshold(20, 5) == F(5, 2), "threshold affine")
    ck(ray(H3) == F(1, 21) and ray(H5) == F(1, 7), "threshold rays")
    w = F(1, 21)
    ck(outside(s, w) == 1 - cells(s, s*w)[0], "off-AA mass")
    ck(triple(w) == (F(1, 22), F(1, 22), F(10, 11)), "conditional triple")
    ck(near(entropy(cells(s, s*w)), add(h2(outside(s, w)), mul(s, cc(w)))), "entropy grouping")
    ck(slope_ratio(w) == 440 and 1 - 2*w*w > 0, "C derivative monotone sign")
    ck(coef(3, w) == F(3, 7), "singular coefficient")
    exact = ln(F(2**7 * 20**10, 22**11))
    ck(near(mul(7, slope(3, w)), exact) and exact[0] > 0, "sharp slope lower bound")
    ck(integer_margin() == 1310720000000000 - 584318301411328 > 0, "integer separation")
    for qc in (P, q, cells(F(1), 0), cells(F(1, 2), F(1, 2)), cells(s, F(0))):
        f = lift(qc)
        ck(collapse(f) == qc and sum(f) == 1, "quotient lift")
        ck(near(direct(3, f, N3), direct(3, qc, N2)), "allowing zero reference blocks")
    mix_gap(q, F(1, 17))
    u = F(1, 19)
    c = collapse(clone_matrix(outer((F(1, 2),)*2), 2*u))
    ck(c == cells(u, clone_t(u)) and energy(c, H3) == clone_energy(u), "independent clone")
    err, v1, v2 = F(7, 83), F(2), F(-3)
    z = corr(err, v1, v2)
    ck(z*(v1-v2) + err == 0 and -z + z == 0, "two-orbit energy correction")
    t, b, g = F(1, 9), F(2, 9), F(1, 9)
    for k in (2, 3, 5):
        ck(deriv(k, t, b, g) == orig_deriv(k, t + b, 2*t + b + g), "boundary derivative")
    ck(prob_bound(7) == F(128, 2187), "exact no-B probability")
    d = F(1, 30)
    for k, h, c in ((3, H3, 0), (5, H5, 20)):
        ck(shifted(c, d) > c, "literal outward threshold")
        ck(witness(k, h, d) == c + k*(h[2]-h[0])*d, "strict wedge witness")
        ck(witness(k, h, d) > shifted(c, d) and witness(k, h, d) - c > d*d, "open wedge margin")
    ck(true_D(F(4, 5)) == 8 and second_D(F(5, 9)) == 0, "corrected appendix derivatives")
    s = F(4, 5)
    ck(cells(s, F(4, 25)) == outer((1-s, s)), "E.6 independence")
    ck(near(mul(5, gap(5, s, F(4, 25))), ln(e6ratio())) and e6ratio() == F(4096, 3125), "E.6 tie fails")
    ck(printed_D(s) == F(1, 32) and F(2*s, 1-s) == 8, "neither D3 derivative vanishes")

def realistic_correction():
    # Start from a nonuniform correlated pair on occupied spins 0,1 and clone 0 into missing spin 2.
    q0 = cells(F(2, 5), F(1, 10))
    h = (3, -1, 2, -1, 5, 4, 2, 4, -2)
    old = (q0[0], q0[1], 0, q0[2], q0[3], 0, 0, 0, 0)
    dot = lambda x: sum(a*b for a, b in zip(x, h))
    for j in (6, 9, 12):
        d = F(1, 10**j)
        q = list(clone_matrix(q0, d))
        shift = corr(dot(q)-dot(old), h[0], h[4])
        q[0] += shift
        q[4] -= shift
        ck(min(q) >= 0 and sum(q) == 1 and dot(q) == dot(old), "feasible signed correction")
        ck(all(q[i*3+j] == q[j*3+i] for i in range(3) for j in range(3)), "symmetric correction")
        ck(diff(direct(3, q, N3), direct(3, old, N3))[1] < 0, "corrected cloning beats cost")

def support_tests():
    # Exhaust nonempty symmetric three-label supports on a uniform 1/9 positive test direction.
    orbits = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
    for mask in range(1, 63):
        edges = set()
        for i, (x, y) in enumerate(orbits):
            if (mask >> i) & 1:
                edges.update(((x, y), (y, x)))
        present = {x for x, y in edges}
        t = F(len(present)*(3-len(present)), 9)
        b = F((3-len(present))**2, 9)
        g = F(len(present)**2-len(edges), 9)
        ck(deriv(2, t, b, g) == orig_deriv(2, F(3-len(present), 3), F(9-len(edges), 9)) < 0,
           "degree two all support types")
    # Exhaust fine symmetric integer orbit masses totaling 4; zeros and both kinds of strictness.
    counts = [0, 0]
    def visit(left, acc):
        if len(acc) < 5:
            for mass in range(left + 1):
                visit(left-mass, acc+(mass,))
            return
        q = [F(0)]*9
        for (i, j), mass in zip(orbits, acc+(left,)):
            q[3*i+j] = q[3*j+i] = F(mass, 4*(1 + (i != j)))
        Q = collapse(q)
        delta = diff(direct(3, q, N3), direct(3, Q, N2))
        same = tuple(q) == lift(Q)
        ck(near(delta, Z) if same else delta[0] > 0, "unique lift, including zero fibres")
        counts[int(same)] += 1
    visit(4, ())
    ck(sum(counts) == 126 and min(counts) > 0, "support sample coverage")
    return counts

def grid():
    # Full triangular lattice of denominator 210; plus nonlattice boundary samples.
    count = 0
    for i in range(211):
        for j in range(min(i//21, 210-i)+1):
            s, t = F(i, 210), F(j, 210)
            ck(cubic(s, t) >= 0, "halfspace lattice")
            d = gap(3, s, t)
            ck(d[0] > 0 if s else near(d, Z), "cubic global lattice")
            count += 1
    for j in range(22):
        w = F(j, 441)
        for s in (F(1, 10**12), F(1, 2), F(1, 1+w)):
            d = gap(3, s, w*s)
            ck(d[0] > 0, "thin and saturated boundary")
            ck(diff(h2(outside(s, w)), mul(1+w, h2(s)))[0] <= 0, "binary concavity sanity")
    return count

def continuous5():
    # For s <= 1/2: H2(s) >= 2s log 2; C(w) increasing on [0,1/7].
    w = F(1, 7)
    ck(coef(5, w) == F(8, 7), "quintic entropy coefficient")
    ck(add(mul(2*coef(5, w), L2), slope(5, w))[0] > 0, "quintic small-s bound")
    # For 1/2 <= s <= 4/5: t <= s/7 < s(1-s), so J decreases in t.
    # At t=s/7: 4H2(s) - (5/2)[H2(8s/7)+s*C(1/7)] + s ln 2.
    # Both binary entropies are decreasing here. Directed evaluation on complete closed intervals.
    floor = F(1)
    for i in range(50, 80):
        l, r = F(i, 100), F(i+1, 100)
        ck(1-r >= w and l >= F(1, 2) and (1+w)*r < 1, "quintic monotone region")
        lhs = add(mul(4, h2(r)), mul(l, L2))
        sub = add(h2((1+w)*l), mul(r, cc(w)))
        lower = diff(lhs, mul(F(5, 2), sub))[0]
        ck(lower > 0, "quintic closed interval positive")
        floor = min(floor, lower)
    # For s >= 4/5: J >= D(p||nu), increasing to the right of 1/3.
    s = F(4, 5)
    ck(diff(kl((1-s, s), N2), ln(F(3, 2)))[0] > 0 and F(2*s, 1-s) > 1, "quintic large-s bound")
    ck(floor > F(70, 1000), "explicit uniform midrange lower bound")
    return floor

def mutants(path, src):
    count = 0
    with tempfile.TemporaryDirectory(prefix="chen-blind-") as tmp:
        lines = src.splitlines(True)
        for i, line in enumerate(lines):
            code, sep, marker = line.partition("  # alter: ")
            if not sep or " => " not in marker or not code.strip():
                continue
            old, new = marker.strip().split(" => ")
            ck(code.count(old) == 1, "mutation target unique: " + old)
            changed = code.replace(old, new) + sep + marker
            out = pathlib.Path(tmp, "physical_%03d.py" % i)
            out.write_bytes(("".join(lines[:i])+changed+"".join(lines[i+1:])).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            child = subprocess.run([sys.executable]+flags+[str(out), "case"], capture_output=True)
            ck(child.returncode == 77 and child.stdout.startswith(b"MATH_FAIL:") and not child.stderr,
               "escaped, crashed or infrastructure kill on line %d: %r" % (i+1, child.stderr[:160]))
            count += 1
    ck(count >= 30, "physical mutation coverage")
    return count

def main():
    if sys.argv[1:] == ["case"]:
        smoke()
        return
    path = pathlib.Path(__file__)
    raw = path.read_bytes()
    src = raw.decode("ascii")
    ck(b"\r" not in raw and raw.endswith(b"\n") and max(map(len, raw.splitlines())) <= 115, "source format")
    tree = ast.parse(src)
    ck(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "forbidden syntax")
    ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "real literal")
    smoke()
    appendix()
    realistic_correction()
    a = support_tests()
    n = grid()
    lb = continuous5()
    m = mutants(path, src)
    print("PASS cubic continuum: endpoint margin 7L=log(2^7*20^10/22^11); lattice=%d; boundary=66" % n)
    print("PASS k5 continuum: small-s tangent, 30 closed middle boxes, KL tail; middle lower > %d/1000"
          % (1000*lb).__floor__())
    print("PASS quotient strict/equal=%d/%d; degree-two proper supports=62; cloning and correction" % tuple(a))
    print("PASS literal outward wedge; original no-B witness fails; appendix E.6 tie ratio=4096/3125")
    print("PASS corrected D3 minimum in (731/1000,732/1000); tangent lower > 199/100000; w* > 1/5")
    print("PASS %d independently executed physical single-line mathematical mutants killed" % m)

if __name__ == "__main__":
    try:
        main()
    except MathError as err:
        print("MATH_FAIL:", err)
        sys.exit(77)
