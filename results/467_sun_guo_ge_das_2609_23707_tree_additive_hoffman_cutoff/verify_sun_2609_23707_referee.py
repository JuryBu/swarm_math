"""Independent exact-arithmetic spot audit. Coefficient arrays are ascending."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(b, tag):
    if not b:
        raise ValueError(tag)


def poly_sum(a, b, s=1):
    x = [0] * max(len(a), len(b))
    for i, v in enumerate(a):
        x[i] += v
    for i, v in enumerate(b):
        x[i] += s * v
    return x


def prod(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def spinepoly(sizes):
    # Matchings on the first i decorated sites, either using or omitting the joining edge.
    prev2, prev, old = [0], [1], [1]
    for s in sizes:
        w, minor = branches(s)
        free = poly_sum([0] + w, minor, -1)
        nxt = poly_sum(prod(free, prev), prod(prod(w, old), prev2), -1)
        prev2, prev, old = prev, nxt, w
    return prev


def branches(s):
    if s == 0:
        return [1], [0]
    if s == 1:
        return [0, 1], [1]
    if s == 2:
        return [-1, 0, 1], [0, 1]
    raise ValueError("branch length")


def at(a, x):
    y = 0
    for c in reversed(a):
        y = y * x + c
    return y


def matrices(sizes):
    n = len(sizes) + sum(sizes)
    m = [[0] * n for _ in range(n)]
    edges = [(i, i+1) for i in range(len(sizes)-1)]
    t = len(sizes)
    for i, s in enumerate(sizes):
        last = i
        for _ in range(s):
            edges.append((last, t))
            last, t = t, t+1
    for i, j in edges:
        m[i][j] = m[j][i] = 1
    return m


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def chrpoly(m):
    # Faddeev-LeVerrier with exact divisibility, sparse left matrix.
    n = len(m)
    sparse = [[(j, v) for j, v in enumerate(row) if v] for row in m]
    a, co = identity(n), [1]
    for i in range(1, n+1):
        a = [[sum(v*a[j][k] for j, v in row) for k in range(n)] for row in sparse]
        tr = sum(a[j][j] for j in range(n))
        check(tr % i == 0, "trace divisibility")
        c = (-tr) // i
        co.append(c)
        for j in range(n):
            a[j][j] += c
    return co[::-1]


def companion(f):
    n = len(f)-1
    c = [[0]*n for _ in range(n)]
    for j in range(n-1):
        c[j+1][j] = 1
    for i in range(n):
        c[i][-1] = -f[i]
    return c


def compound(m, k):
    n = len(m)
    subs = list(itertools.combinations(range(n), k))
    where = {x:i for i, x in enumerate(subs)}
    w = [[0]*len(subs) for _ in subs]
    for s, src in enumerate(subs):
        for j, old in enumerate(src):
            for t in range(n):
                v = m[t][old]
                if not v or (t in src and t != old):
                    continue
                dst = list(src)
                dst[j] = t
                inv = sum(u > v1 for i, u in enumerate(dst) for v1 in dst[i+1:])
                w[where[tuple(sorted(dst))]][s] += (-1)**inv * v
    return w


def minimal(x):
    return x**4 - 4*x*x - 1


def eta_box(bits):
    a, b = Q(2), Q(3)
    for _ in range(bits):
        m = (a+b)*Q(1, 2)
        if minimal(m) < 0:
            a = m
        else:
            b = m
    return a, b


def reduce_eta(a):
    a = a[:] + [0]*4
    for i in range(len(a)-1, 3, -1):
        a[i-2] += 4*a[i]
        a[i-4] += a[i]
    return a[:4]


def sign_eta(co):
    p = reduce_eta(co)
    if not any(p):
        return 0
    bits = 8
    while True:
        a, b = eta_box(bits)
        lo = sum(v*(a if v > 0 else b)**i for i, v in enumerate(p))
        hi = sum(v*(b if v > 0 else a)**i for i, v in enumerate(p))
        if lo > 0:
            return 1
        if hi < 0:
            return -1
        bits *= 2


def shifted(f, offset, algebraic):
    # Translate one derivative coefficient at a time: [Y^j] f(Y+offset+eta).
    signs = []
    for j in range(len(f)):
        p = [0]*(len(f)-j)
        for i in range(j, len(f)):
            u = f[i] * math.comb(i, j)
            for t in range(i-j+1):
                p[t] += u*math.comb(i-j, t)*offset**(i-j-t)
        signs.append(sign_eta(p) if algebraic else (p[0] > 0) - (p[0] < 0))
    return signs


def greater(sizes, x):
    # Leading minors of the spine Schur complement; all eliminated arm blocks positive at x>1.
    u, v = x.numerator, x.denominator
    check(u > v, "inertia domain")
    vv = v*v
    data = [(1, u), (u, u*u-vv), (u*u-vv, u*(u*u-2*vv))]
    prev2, prev, old, last, changes = 0, 1, 1, 1, 0
    for s in sizes:
        w, diag = data[s]
        new = diag*prev - vv*w*old*prev2
        if new:
            sg = 1 if new > 0 else -1
            changes += int(sg != last)
            last = sg
        prev2, prev, old = prev, new, w
    return changes


def modes(sizes, k, bits=32):
    a0, b0 = Q(3, 2), Q(3)
    check(greater(sizes, a0) >= k and greater(sizes, b0) == 0, "bracket")
    out = []
    for index in range(1, k+1):
        a, b = a0, b0
        for _ in range(bits):
            m = (a+b)*Q(1, 2)
            if greater(sizes, m) >= index:
                a = m
            else:
                b = m
        out.append((a, b))
    return out


def spans(n, row, pos=0):
    if row == "P":
        p, marks = n-2, [(1, 1), (pos, 1)]
    elif row == "N":
        p, marks = n-3, [(1, 1), (pos, 1), (n-5, 1)]
    elif row in ("Q23", "Q22"):
        p, marks = n-2, [(2, 1), (n-(6 if row == "Q23" else 5), 1)]
    elif row == "Qfork":
        p, marks = n-3, [(1, 1), (n-6, 2)]
    elif row == "T22":
        p, marks = n-2, [(2, 2)]
    elif row == "T1":
        p, marks = n-1, [(pos, 1)]
    else:
        raise ValueError(row)
    out = [0]*p
    for i, s in marks:
        out[i] = s
    check(len(out)+sum(out) == n, "size")
    return out


def arctan_bounds(u):
    a = sum(Q((-1)**j, (2*j+1)*u**(2*j+1)) for j in range(16))
    return a, a+Q(1, 33*u**33)


def constants(k, fork):
    # Machin's formula, alternating enclosures. sqrt(5) = eta^2 - 2.
    l, h = eta_box(64)
    r = ((l-Q(1, l))*Q(1, 2), (h-Q(1, h))*Q(1, 2))
    c = (Q(1, 2*h*(h*h-2)), Q(1, 2*l*(l*l-2)))
    al, ah = arctan_bounds(5)
    bl, bh = arctan_bounds(239)
    pi = (16*al-4*bh, 16*ah-4*bl)
    weight = sum((j-Q(fork, 2))**2 for j in range(1, k))
    return r, c, (weight*pi[0]**2, weight*pi[1]**2)


def balance(n, exp, vals):
    r, c, b = vals
    return (n*n*c[0]*r[0]**exp*Q(1, b[1]), n*n*c[1]*r[1]**exp*Q(1, b[0]))


def nearest(n, vals):
    # C n^2 r^(2h+1) < B < C n^2 r^(2h-1); here endpoints rigorously separated.
    for h in range(1, 200):
        if balance(n, 2*h+1, vals)[1] < 1 < balance(n, 2*h-1, vals)[0]:
            return h
    raise ValueError("round ambiguous")


def arm_formula(t, L, fork):
    if fork:
        return t*(1+t**(2*L-2))*Q(1, 1+t**(2*L))
    return t*(1-t**(2*L))*Q(1, 1-t**(2*L+2))


def capped(z, L, fork):
    if fork:
        v = Q(1, z-2*Q(1, z))
        steps = L-2
    else:
        v, steps = 0, L
    for _ in range(steps):
        v = Q(1, z-v)
    return v


def fork_band(L):
    # Symmetric tridiagonal with a doubled first squared off-diagonal.
    p, q = [1], [0, 1]
    for j in range(2, L+1):
        p, q = q, poly_sum([0]+q, p, -(2 if j == 2 else 1))
    return q


def probes():
    check(prod([2, -3], [1, 4]) == [2, 5, -12], "convolution")
    check(poly_sum([4], [2, 5], -1) == [2, -5], "adding")
    for sizes in ([0, 2, 0, 0], [0, 1, 0, 1, 0], [0, 1, 1, 0]):
        m = matrices(sizes)
        f = spinepoly(sizes)
        check(chrpoly(m) == f == chrpoly(companion(f)), "dense characteristic")
        check(len(f)-1 == len(m) and f[-3] == -(len(m)-1), "edge trace")
        for x in (Q(5, 4), Q(3, 2), Q(7, 4), Q(2), Q(9, 4)):
            # All eigenvalues real. Descartes at f(Y+x) counts strict positive roots exactly.
            co = [sum(f[i]*math.comb(i, j)*x**(i-j) for i in range(j, len(f))) for j in range(len(f))]
            signs = [v > 0 for v in co if v]
            check(greater(sizes, x) == sum(a != b for a, b in zip(signs, signs[1:])), "count vs shifted f")
    check(greater([0, 0, 0, 0, 0], Q(2)) == 0, "strict threshold")
    check(greater([0, 1, 0, 1, 0], Q(2)) == 0, "eigenvalue at endpoint")
    check(at([2, 3], 5) == 17, "evaluation")
    f = [0, 0, -4, 0, 1]
    m, roots = companion(f), [-2, 0, 0, 2]
    for k in (2, 3, 4):
        w = compound(m, k)
        target = [1]
        for ss in itertools.combinations(roots, k):
            target = prod(target, [-sum(ss), 1])
        check(chrpoly(w) == target, "defective companion")
    check(compound([[1, 0, 2], [0, 3, 0], [4, 0, 5]], 2) == [[4, 0, -2], [0, 6, 0], [-4, 0, 8]],
          "signed action")
    check(minimal(2) == -1 and minimal(3) == 44, "quartic")
    a, b = eta_box(20)
    check(minimal(a) < 0 < minimal(b) and b-a == Q(1, 2**20), "eta bracket")
    check(sign_eta([-1, 0, -4, 0, 1]) == 0 and sign_eta([-2057, 1000]) == 1, "field reduction")
    check(sign_eta([2059, -1000]) == 1 and sign_eta([2, -1]) == -1, "ordered field")
    check(shifted([2, -3, 1], 2, False) == [0, 1, 1], "equality")
    check(shifted([6, -5, 1], 0, True) == [-1, -1, 1], "straddling eta")
    check(shifted([6, -5, 1], 2, True) == [1, 1, 1], "translated eta")
    check(fork_band(4) == [2, 0, -4, 0, 1], "fork band")
    for t in (Q(2, 3), Q(3, 4), Q(4, 5)):
        z = t+Q(1, t)
        for L in (3, 6, 11):
            for fork in (0, 1):
                v = arm_formula(t, L, fork)
                check(v == capped(z, L, fork) and (v > t) == bool(fork), "response")
    for fork, h in ((0, 15), (1, 17)):
        n = 397 if not fork else 321
        r, c, b = vals = constants(2, fork)
        check(Q(786, 1000) < r[0] < r[1] < Q(787, 1000), "decay")
        check(Q(108, 1000) < c[0] < c[1] < Q(109, 1000), "amplitude")
        check(Q(9869, 1000) < b[0]*(4 if fork else 1) < b[1]*(4 if fork else 1) < Q(987, 100), "pi")
        check(nearest(n, vals) == h, "nearest")
    unit = ((Q(1, 2), Q(1, 2)), (1, 1), (1, 1))
    check(balance(2, 2, unit) == (1, 1), "squared-length balance")
    lo, hi = modes([0]*8, 1, 12)[0]
    check(Q(1879, 1000) < lo < hi < Q(1880, 1000), "root isolation")


def signature(boxes, k):
    el, eh = eta_box(48)
    lo = sum(x for x, _ in boxes[:k])
    hi = sum(y for _, y in boxes[:k])
    check(lo > 2*k, "lower bound sample")
    if hi < 2*k-2+el:
        return "I"
    if lo > 2*k-2+eh:
        return "O"
    raise ValueError("upper sign not resolved")


def pct_bounds(a, b):
    return a.numerator*100//a.denominator, -((-b.numerator*100)//b.denominator)


def subset_charpoly(sizes):
    # Special to leaves: choose the used pendant edges, then multiply independent path factors.
    marks = [j for j, w in enumerate(sizes) if w]
    paths = [[1], [0, 1]]
    while len(paths) <= len(sizes):
        paths.append(poly_sum([0]+paths[-1], paths[-2], -1))
    f = [0]
    for t in range(len(marks)+1):
        for deleted in itertools.combinations(marks, t):
            term = [0]*(len(marks)-t)+[(-1)**t]
            stops = (-1,)+deleted+(len(sizes),)
            for a, b in zip(stops, stops[1:]):
                term = prod(term, paths[b-a-1])
            f = poly_sum(f, term)
    return f


def suite():
    probes()
    # K4 disjoint union K3 has indexed top pair (3,2), certainly above 2+eta.
    big = [[int(i != j and (i < 4) == (j < 4)) for j in range(7)] for i in range(7)]
    fw = chrpoly(compound(big, 2))
    check(min(shifted(fw, 2, True)) < 0, "actual graph fails shifted certificate")
    nm = 0
    for sizes in ([0, 1, 0, 1, 0], [0, 2, 0, 0]):
        f = spinepoly(sizes)
        for k in (2, 3, 4):
            wa, wc = compound(matrices(sizes), k), compound(companion(f), k)
            ca, cc = chrpoly(wa), chrpoly(wc)
            check(ca == cc and len(ca)-1 == math.comb(len(f)-1, k), "exterior spectrum")
            # These toy trees have spectral radius <=2 and at most one copy of +2.
            check(min(shifted(ca, 2*k-2, True)) == 1, "algebraic certificate")
            nm += 1
    print("dense adjacency vs companion compounds:", nm, "across k=2,3,4")
    # Independent path/fork determinants for the unweighted arm adjacency.
    for L in range(3, 10):
        check(spinepoly([0, 1]+[0]*(L-2)) == [0]+fork_band(L), "isolated fork determinant")
        for i in range(1, 4):
            z = Q(2*i+9, 7)
            half, plain = at(fork_band(L), z), at(spinepoly([0]*L), z)
            check(half != plain, "wrong far-end determinant survived")
    total = 0
    for n in (180, 241):
        for row, pos in ([("Q23", 0), ("Q22", 0), ("Qfork", 0), ("T22", 0)] +
                         [("T1", c) for c in sorted({2, 3, 4, (n-2)//2, n-6, n-5, n-4})]):
            boxes = modes(spans(n, row, pos), 4, 28)
            for k in (2, 3, 4):
                check(signature(boxes, k) == "I", "unconditional row")
                total += 1
    print("unconditional upper and lower decisions:", total, "at n=180,241")
    samples = [(0, 2, 397), (0, 3, 339), (0, 4, 446), (1, 2, 321), (1, 3, 305), (1, 4, 218)]
    counts = 0
    for fork, k, n in samples + [(0, 2, 180), (1, 2, 180), (0, 3, 240), (1, 4, 240)]:
        row = "N" if fork else "P"
        r, c, b = vals = constants(k, fork)
        h = nearest(n, vals)
        signs = []
        for d in (h-1, h, h+1):
            sizes = spans(n, row, d)
            f = spinepoly(sizes)
            check(f == subset_charpoly(sizes) and len(f) == n+1 and f[-3] == 1-n, "full matching identity")
            if fork:
                check(sizes[::-1] == spans(n, row, n-4-d), "mirror")
            boxes = modes(sizes, k, 33)
            sig = signature(boxes, k)
            signs.append(sig)
            counts += 1
            if d == h:
                el, eh = eta_box(50)
                rl = (boxes[0][0]-eh)*Q(1, c[1]*r[1]**(2*d))
                rh = (boxes[0][1]-el)*Q(1, c[0]*r[0]**(2*d))
                dl = sum(2-hi for _, hi in boxes[1:])*n*n*Q(1, b[1])
                dh = sum(2-lo for lo, _ in boxes[1:])*n*n*Q(1, b[0])
                check(Q(9, 10) < rl < rh < Q(11, 10), "scaled outlier")
                check(Q(8, 10) < dl < dh < Q(13, 10), "scaled band")
                opposite = constants(k, 1-fork)[2]
                wrong = dl*b[1]*Q(1, opposite[0])
                check(wrong < Q(8, 10) or wrong > Q(13, 10), "wrong band coefficient")
                rp, dp = pct_bounds(rl, rh), pct_bounds(dl, dh)
        check(signs[0] == "O" and signs[-1] == "I", "offset signs")
        print("row=%s k=%d n=%d h=%d signs=%s rhoPct=%s bandPct=%s" %
              (row, k, n, h, "".join(signs), rp, dp))
    print("near-threshold upper and lower decisions with full polynomial identity:", counts)
    for row, k, n, j, side in (("P", 2, 397, 15, -1), ("N", 3, 305, 12, 1)):
        vals = constants(k, int(row == "N"))
        l, u = balance(n, 2*j+1, vals)
        check(Q(9999, 10000) < l < u < Q(10001, 10000), "near-half size")
        check((u < 1 if side < 0 else l > 1), "near-half side")
        print("x near %d+1/2: row=%s n=%d sign=%+d, ratio within 1/10000" % (j, row, n, side))
    for row in ("P", "N"):
        for n in (180, 241):
            sites = (4, n-5) if row == "P" else (4, n-8, (n-4)//2)
            for p in sites:
                boxes = modes(spans(n, row, p), 4, 30)
                d = p if row == "P" else min(p, n-4-p)
                for k in (2, 3, 4):
                    check(signature(boxes, k) == ("O" if d == 4 else "I"), "range endpoints")
    print("endpoint or mid-spine decisions: 30; strict signs; no global N(k) inferred")


# === physical changes ===
MUT = [
    ("x[i] += s * v", "x[i] -= s * v"),
    ("c[i + j] += x * y", "c[i + j] -= x * y"),
    ("free = poly_sum([0] + w, minor, -1)", "free = poly_sum([0] + w, minor, 1)"),
    ("prod(prod(w, old), prev2), -1)", "prod(prod(w, old), prev2), 1)"),
    ("return [-1, 0, 1], [0, 1]", "return [-2, 0, 1], [0, 1]"),
    ("y = y * x + c", "y = y * x - c"),
    ("m[i][j] = m[j][i] = 1", "m[i][j] = m[j][i] = 2"),
    ("c = (-tr) // i", "c = tr // i"),
    ("a[j][j] += c", "a[j][j] -= c"),
    ("c[j+1][j] = 1", "c[j+1][j] = -1"),
    ("c[i][-1] = -f[i]", "c[i][-1] = f[i]"),
    ("(-1)**inv * v", "v"),
    (" += (-1)**inv * v", " -= (-1)**inv * v"),
    ("x**4 - 4*x*x - 1", "x**4 - 4*x*x + 1"),
    ("if minimal(m) < 0:", "if minimal(m) > 0:"),
    ("a[i-2] += 4*a[i]", "a[i-2] += 3*a[i]"),
    ("a[i-4] += a[i]", "a[i-4] -= a[i]"),
    ("if not any(p):\n        return 0", "if not any(p):\n        return 1"),
    ("u = f[i] * math.comb(i, j)", "u = f[i]"),
    ("(u, u*u-vv)", "(u, u*u+vv)"),
    ("u*(u*u-2*vv)", "u*(u*u-3*vv)"),
    ("new = diag*prev - vv*w*old*prev2", "new = diag*prev + vv*w*old*prev2"),
    ("int(sg != last)", "int(sg == last)"),
    ("if greater(sizes, m) >= index:", "if greater(sizes, m) > index:"),
    ("(l-Q(1, l))*Q(1, 2)", "(l+Q(1, l))*Q(1, 2)"),
    ("Q(1, 2*h*(h*h-2))", "Q(1, 3*h*(h*h-2))"),
    ("16*al-4*bh", "15*al-4*bh"),
    ("j-Q(fork, 2)", "j-Q(fork, 3)"),
    ("r[0]**exp", "r[0]**(exp-2)"),
    ("vals)[1] < 1 < balance", "vals)[1] < 2 < balance"),
    ("t**(2*L-2)", "t**(2*L-1)"),
    ("1-t**(2*L+2)", "1-t**(2*L+1)"),
    ("v = Q(1, z-2*Q(1, z))", "v = Q(1, z-Q(1, z))"),
    ("steps = L-2", "steps = L-1"),
    ("-(2 if j == 2 else 1)", "-(1 if j == 2 else 2)"),
]


def kill():
    path = Path(__file__)
    src = path.read_text("ascii")
    a, b = src.split("# === physical changes ===", 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(MUT):
            check(a.count(old) == 1 and old != new, "invalid mutation " + str(i+1))
            target = Path(tmp, "variant_%02d.py" % (i+1))
            target.write_bytes((a.replace(old, new)+"# === physical changes ==="+b).encode("ascii"))
            p = subprocess.run([sys.executable]+flags+[str(target), "--probe"], capture_output=True, timeout=25)
            check(p.returncode == 1 and b"ValueError:" in p.stderr and not p.stdout, "survived " + str(i+1))
    print("physical single-edit mutants killed:", len(MUT))


def main():
    args = sys.argv[1:]
    if args == ["--probe"]:
        probes()
        return
    check(args in ([], ["--mutations"]), "arguments")
    raw = Path(__file__).read_bytes()
    st = raw.decode("ascii")
    check(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "file format")
    check(max(map(len, st.splitlines())) <= 115, "line length")
    tree = list(ast.walk(ast.parse(st)))
    check(not any(isinstance(x, (ast.Div, ast.Assert)) for x in tree), "syntax gate")
    check(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in tree), "float gate")
    suite()
    if args:
        kill()


if __name__ == "__main__":
    main()
