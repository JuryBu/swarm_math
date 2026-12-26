"""Exact certificates for finite rank gaps in the real elliptope."""
import ast
import hashlib
import itertools
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(b, msg):
    if not b:
        raise Failure(msg)


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def tr(a):
    return [list(x) for x in zip(*a)]


def dot(x, y):
    return sum((a*b for a, b in zip(x, y) if a and b), F(0))


def mm(a, b):
    v = tr(b)
    return [[dot(x, y) for y in v] for x in a]


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def sub(a, b):
    return [[x-y for x, y in zip(v, w)] for v, w in zip(a, b)]


def scale(a, t):
    return [[t*x for x in v] for v in a]


def diag(a):
    return [[s if i == j else F(0) for j in range(len(a))]
            for i, s in enumerate(a)]


def ldl(a):
    """Unpivoted symmetric LDL, with zero-row tests and exact reconstruction."""
    n = len(a)
    need(all(len(row) == n for row in a) and a == tr(a), "not symmetric")
    w = [row[:] for row in a]
    l, p = eye(n), []
    for k in range(n):
        t = w[k][k]
        need(t >= 0, "negative pivot")
        p.append(t)
        if not t:
            need(not any(w[i][k] for i in range(k+1, n)), "bad zero pivot")
            continue
        for i in range(k+1, n):
            l[i][k] = F(w[i][k], t)
        for i in range(k+1, n):
            for j in range(k+1, i+1):
                w[i][j] -= l[i][k]*w[j][k]
                w[j][i] = w[i][j]
    need(mm(mm(l, diag(p)), tr(l)) == a, "LDL reconstruction")
    return p


def solve(a, b):
    n = len(a)
    w = [v[:] + u[:] for v, u in zip(a, b)]
    for k in range(n):
        i = next((i for i in range(k, n) if w[i][k]), None)
        need(i is not None, "singular")
        w[k], w[i] = w[i], w[k]
        t = w[k][k]
        w[k] = [F(x, t) for x in w[k]]
        for i in range(n):
            if i != k:
                h = w[i][k]
                w[i] = [x-h*y for x, y in zip(w[i], w[k])]
    return [v[n:] for v in w]


def weighted_frame(r):
    d = 2*r+1
    u = eye(d)
    w = [F(1, 2*d)]*d
    for i in range(d):
        for k in range(1, r+1):
            j = (i+k) % d
            for s in (-1, 1):
                v = [F(0)]*d
                v[i], v[j] = F(3, 5), s*F(4, 5)
                u.append(v)
                w.append(F(1, 2*d*(d-1)))
    return u, w


def observation(v, pairs):
    return [v[i]*v[j]*(1 if i == j else 2) for i, j in pairs]


def test_frame(r):
    d = 2*r+1
    u, w = weighted_frame(r)
    m = len(u)
    need(m == d*d and sum(w) == 1, "frame size or mass")
    need(all(dot(v, v) == 1 for v in u), "unit frame")
    wu = [[x*t for x in v] for v, t in zip(u, w)]
    need(mm(tr(u), wu) == scale(eye(d), F(1, d)), "isotropy")
    beta = F(24, 25)
    kappa = F(beta*beta, 32*d*(d-1))
    need(F(kappa*d, 8) == F(9, 5000*r), "rate constant")
    # Sign-paired measurements, independent of the unknown PSD optimum.
    edge_map = {}
    for v in u[d:]:
        pair = tuple(i for i in range(d) if v[i])
        edge_map.setdefault(pair, []).append(v)
    need(len(edge_map) == d*(d-1)//2, "pair coverage")
    for (i, j), (v, h) in edge_map.items():
        need(v[i]**2 == h[i]**2 and v[j]**2 == h[j]**2
             and 2*v[i]*v[j] == -beta and 2*h[i]*h[j] == beta,
             "sign polarization")
    # Independent exact matrix inequality for a truncated set of good indices.
    if r <= 3:
        for g in (list(range(d)), list(range(0, d, 2))):
            pairs = list(itertools.combinations_with_replacement(g, 2))
            b = []
            weights = []
            for v, p in zip(u, w):
                if any(v[i] for i in range(d) if i not in g):
                    continue
                b.append(observation(v, pairs))
                weights.append(F(p, 9 if sum(bool(x) for x in v) == 1 else 16))
            wb = [[p*x for x in v] for p, v in zip(weights, b)]
            fro = diag([kappa*(1 if i == j else 2) for i, j in pairs])
            ldl(sub(mm(tr(b), wb), fro))
    if r <= 2:
        a = scale(mm(wu, tr(wu)), d)
        s = sub(diag(w), a)
        need(inner(a, mm(u, tr(u))) == 1, "primal value")
        need(not any(any(v) for v in mm(s, u)), "primal dual equality")
        need(sum(bool(x) for x in ldl(a)) == d, "cost PSD rank")
        need(sum(bool(x) for x in ldl(s)) == m-d, "slack PSD rank")
        # A negative eigenvalue cannot be missed just because a pivot is zero.
        try:
            ldl([[F(0), F(1)], [F(1), F(0)]])
        except Failure:
            pass
        else:
            raise Failure("zero pivot control")


def minimal(r):
    d = r+1
    u = eye(d)
    for i, j in itertools.combinations(range(d), 2):
        v = [F(0)]*d
        v[i], v[j] = F(3, 5), F(4, 5)
        u.append(v)
    m = len(u)
    need(m == (r+1)*(r+2)//2, "Pataki size")
    k = max(F(625, 144), 1+F(25*r, 9))
    c = F(9, 5000)
    e = F(c*m, r)
    need(e < F(1, 100) and F(441, 100)*k*e < 1, "finite rank constant")
    pairs = list(itertools.combinations_with_replacement(range(d), 2))
    b = [observation(v, pairs) for v in u]
    g = diag([F(1 if i == j else 2) for i, j in pairs])
    ldl(sub(scale(mm(tr(b), b), k), g))   # actual inverse estimate
    p = mm(u, solve(mm(tr(u), u), tr(u)))
    need(p == tr(p) and mm(p, p) == p and mm(p, u) == u, "projector")
    need(inner(p, mm(u, tr(u))) == m, "projector optimum")


def local(r):
    n = 2*r
    a = F(2, 2*r-1)
    m = [[F(i == j)-a for j in range(r)] for i in range(r)]
    v = eye(r)+eye(r)
    s = [[m[i % r][j % r]*(1 if (i < r) == (j < r) else -1)
          for j in range(n)] for i in range(n)]
    c = sub(scale(eye(n), 2), s)
    lam = [F(2)]*n
    vc = mm(v, tr(v))
    need(mm(c, v) == mm(diag(lam), v), "KKT first order")
    need(s == sub(diag(lam), c), "KKT slack")
    need(all(x >= 0 for x in ldl(c)), "PSD maximization cost")
    basis = [(i, k) for i in range(n) for k in range(r) if k != i % r]
    h = [[2*s[i][j] if k == ell else F(0) for j, ell in basis]
         for i, k in basis]
    piv = ldl(h)
    need(len(piv) == 2*r*(r-1) and sum(bool(x) for x in piv) == r*(r-1),
         "full tangent Hessian rank")
    block = [v[1:] for v in m[1:]]
    bp = ldl(block)
    need(bp == [F(1-(j+1)*a, 1-j*a) for j in range(r-1)], "positive minors")
    z = [[F(1 if i < r else -1)] for i in range(n)]
    val = inner(c, mm(z, tr(z)))
    v0 = inner(c, vc)
    opt_lam = 2+2*(a*r-1)
    opt_slack = sub(scale(eye(n), opt_lam), c)
    ldl(opt_slack)
    need(not any(any(y) for y in mm(opt_slack, z)), "rank-one dual")
    need(val == n*opt_lam and v0 == 4*r, "local and global scores")
    need(F(val-v0, val) == F(1, 2*r), "bad local relative gap")
    need(a*(r-1) < 1 < a*r, "neighborhood and global signs")


def paired_cost(r):
    d = 2*r
    pairs = list(itertools.combinations(range(d), 2))
    n = d+2*len(pairs)
    need(n == 4*r*r, "paired witness size")
    u, b, h = eye(d), [], []
    for i, j in pairs:
        for sign in (-1, 1):
            k = len(u)
            v = [F(0)]*d
            v[i], v[j] = F(3, 5), sign*F(4, 5)
            u.append(v)
            row = [F(0)]*n
            row[i], row[j], row[k] = F(3), sign*F(4), F(5)
            b.append(row)
            row = row[:]
            row[k] = -row[k]
            h.append(row)
    need(all(dot(v, v) == 1 for v in u), "pair unit")
    need(not any(any(v) for v in mm(h, u)), "pair PSD slack factor")
    bu = mm(b, u)
    need(inner(bu, bu) == 200*len(pairs), "pair exact full value")
    if r <= 2:
        a, s = mm(tr(b), b), mm(tr(h), h)
        dual = sub(a, scale(s, -1))
        need(dual == diag([dual[i][i] for i in range(n)]), "pair dual diagonal")
        need(sum(dual[i][i] for i in range(n)) == 200*len(pairs), "pair dual value")
        ldl(a)
        ldl(s)
    beta = F(24, 25)
    need(F(beta**2, 16) == F(36, 625), "scalar curvature")
    need(F(beta**2*(d-r), 16*(d-1)) >= F(18, 625), "Welch margin")
    for t in (F(0), F(1, 3), F(-1, 2), F(1)):
        v = (beta*t)**2
        need(0 <= v <= 1 and (1-F(v, 2))**2-(1-v) == F(v*v, 4),
             "first squared concavity comparison")
        need((1-F(v, 8))**2-(1-F(v, 4)) == F(v*v, 64),
             "second squared concavity comparison")


def simplex_kkt(r):
    d = r+1
    pairs = list(itertools.combinations(range(d), 2))
    n = d+len(pairs)
    a, b, h = F(r), F(2), F(r)+F(1, r)
    tstar = -F(1, r)
    t0 = F(h*h-a*a-b*b, 2*a*b)
    need(tstar < t0 < 0 and 1+r*t0 > F(1, 2), "target Gram spectrum")
    g = [[F(1) if i == j else tstar for j in range(r)] for i in range(r)]
    wide_g = [[F(1) if i == j else t0 for j in range(d)] for i in range(d)]
    need(all(x > 0 for x in ldl(g)+ldl(wide_g)), "coordinate metrics")
    v = eye(r)+[[-F(1)]*r]
    u = eye(d)
    z, ds = [], [F(0)]*n
    for k, (i, j) in enumerate(pairs, d):
        row = [F(0)]*n
        row[i], row[j], row[k] = a, b, -h
        z.append(row)
        for ix in (i, j, k):
            ds[ix] += abs(row[ix])*(a+b+h)
        v.append([F(a*x+b*y, r) for x, y in zip(v[i], v[j])])
        u.append([F(a*x+b*y, h) for x, y in zip(u[i], u[j])])
    need(not any(any(x) for x in mm(z, u)), "wide KKT")
    vx = mm(mm(v, g), tr(v))
    ux = mm(mm(u, wide_g), tr(u))
    need(all(vx[i][i] == ux[i][i] == 1 for i in range(n)), "simplex rows")
    k = mm(tr(z), z)
    cost = sub(diag(ds), k)
    ldl(cost)
    need(inner(cost, ux) == sum(ds), "simplex unrestricted score")
    need(inner(k, vx) == F(len(pairs), r*r), "simplex strict loss")
    kv = mm(k, v)
    lam = [dot(x, y) for x, y in zip(kv, mm(v, g))]
    slack = sub(k, diag(lam))
    need(not any(any(x) for x in mm(slack, v)), "simplex local multipliers")
    basis = []
    for i, norm in enumerate(mm(v, g)):
        j = next(k for k, x in enumerate(norm) if x)
        for ell in range(r):
            if ell != j:
                w = [F(0)]*r
                w[ell], w[j] = F(1), -F(norm[ell], norm[j])
                need(dot(norm, w) == 0, "simplex tangent")
                basis.append((i, w))
    bg = mm([w for i, w in basis], g)
    mat = [[2*slack[i][j]*dot(bg[t], z) for j, z in basis]
           for t, (i, w) in enumerate(basis)]
    piv = ldl(mat)
    need(sum(bool(x) for x in piv) == n*(r-1)-r*(r-1)//2,
         "simplex quotient inertia")
    kap = F(1, 36)
    need(F(24*24, 12**4) == kap, "single-response curvature")
    need(F(9*15, 5000) <= kap < F(9*16, 5000), "small-r endpoint")


def one_response(r):
    d = r+1
    pairs = list(itertools.combinations(range(d), 2))
    n = d+len(pairs)
    c = F(9, 5000)
    need(F(1, 36*r*r) >= F(c, r) and n == (r+1)*(r+2)//2,
         "one-response exact order")
    if r > 4:
        return
    e, u, ds = [], eye(d), [F(0)]*n
    for k, (i, j) in enumerate(pairs, d):
        row = [F(0)]*n
        row[i], row[j], row[k] = F(3), F(4), -F(5)
        e.append(row)
        for ix in (i, j, k):
            ds[ix] += 12*abs(row[ix])
        w = [F(0)]*d
        w[i], w[j] = F(3, 5), F(4, 5)
        u.append(w)
    s = mm(tr(e), e)
    a = sub(diag(ds), s)
    ldl(a)
    ldl(s)
    need(mm(a, u) == mm(diag(ds), u) and sum(ds) == 144*len(pairs),
         "one-response primal dual")
    need(inner(a, mm(u, tr(u))) == sum(ds), "one-response equality")


def odd_controls():
    for n in (3, 5, 7):
        c = [[F(i == j)-F(1, n) for j in range(n)] for i in range(n)]
        x = [[F(1) if i == j else -F(1, n-1) for j in range(n)]
             for i in range(n)]
        ldl(c)
        ldl(x)
        best = max(dot(z, [dot(v, z) for v in c])
                   for z in itertools.product((-1, 1), repeat=n))
        need(inner(c, x) == n and F(n-best, n) == F(1, n*n),
             "odd centering gap")


def run():
    for r in range(1, 6):
        test_frame(r)
        paired_cost(r)
    for r in range(1, 8):
        minimal(r)
    for r in (2, 3, 4, 5):
        local(r)
        if r <= 4:
            simplex_kkt(r)
    for r in range(1, 16):
        one_response(r)
    odd_controls()
    print("frame=1..5; conditioned projector=1..7; exact minimal order=T(r+1) for r<=15")
    print("simplex same-instance KKT/LDL=2..4; local quotient nullity=rotations")
    print("local KKT/LDL=2..5; local gaps=1/4,1/6,1/8,1/10; odd=1/9,1/25,1/49")
    print("rate=9/5000 (frame); rate=18/625 (pair, n=4r^2); all exact checks passed")


def mutations():
    return [
        ("d = 2*r+1\n    u = eye(d)", "d = 2*r+2\n    u = eye(d)"),
        ("j = (i+k) % d", "j = (i+1) % d"),
        ("v[i], v[j] = F(3, 5), s*F(4, 5)", "v[i], v[j] = F(4, 5), s*F(4, 5)"),
        ("w.append(F(1, 2*d*(d-1)))", "w.append(F(1, d*(d-1)))"),
        ("beta = F(24, 25)\n    kappa", "beta = F(23, 25)\n    kappa"),
        ("32*d*(d-1)", "31*d*(d-1)"),
        ("a = scale(mm(wu, tr(wu)), d)", "a = scale(mm(wu, tr(wu)), d+1)"),
        ("s = sub(diag(w), a)", "s = sub(a, diag(w))"),
        ("v[i], v[j] = F(3, 5), F(4, 5)", "v[i], v[j] = F(3, 5), F(3, 5)"),
        ("c = F(9, 5000)\n    e = ", "c = F(1, 50)\n    e = "),
        ("1+F(25*r, 9)", "1+F(r, 100)"),
        ("a = F(2, 2*r-1)", "a = F(2, 2*r-3)"),
        ("if (i < r) == (j < r) else -1", "if (i < r) == (j < r) else 1"),
        ("lam = [F(2)]*n", "lam = [F(1)]*n"),
        ("if k != i % r", "if k == i % r"),
        ("2*s[i][j] if k == ell", "-2*s[i][j] if k == ell"),
        ("opt_lam = 2+2*(a*r-1)", "opt_lam = 2+(a*r-1)"),
        ("F(1 if i < r else -1)", "F(1 if i < r else 1)"),
        ("row[i], row[j], row[k] = F(3), sign*F(4), F(5)", "row[i], row[j], row[k] = F(3), sign*F(4), F(6)"),
        ("row[k] = -row[k]", "row[k] = row[k]"),
        ("F(beta**2, 16) == F(36, 625)", "F(beta**2, 15) == F(36, 625)"),
        ("row[i], row[j], row[k] = a, b, -h", "row[i], row[j], row[k] = a, b, h"),
        ("slack = sub(k, diag(lam))", "slack = sub(diag(lam), k)"),
        ("-F(norm[ell], norm[j])", "F(norm[ell], norm[j])"),
        ("F(24*24, 12**4)", "F(24*24, 11**4)"),
        ("ds[ix] += 12*abs(row[ix])", "ds[ix] += 11*abs(row[ix])"),
        ("F(1, 36*r*r) >= F(c, r)", "F(1, 40*r*r) >= F(c, r)"),
        ("F(i == j)-F(1, n)", "F(i == j)-F(1, n+1)"),
        ("w[i][j] -= l[i][k]*w[j][k]", "w[i][j] += l[i][k]*w[j][k]"),
    ]


def mutate():
    f = Path(__file__).resolve()
    raw = f.read_bytes()
    src = raw.decode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"),
         "file format")
    nodes = list(ast.walk(ast.parse(src)))
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in nodes), "AST")
    need(not any(isinstance(n, ast.Constant) and type(n.value) is float
                 for n in nodes), "float literal")
    # Mutate the executable math only, never the mutation catalog itself.
    body, rest = src.split("def mutations():", 1)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "candidate.py")
        def invoke(opt):
            return subprocess.run([sys.executable, "-B", "-S"]+opt+[str(path)],
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        path.write_bytes(raw)
        baseline = [invoke(opt) for opt in ([], ["-O"])]
        need(all(t.returncode == 0 and not t.stderr for t in baseline), "baseline")
        need(baseline[0].stdout == baseline[1].stdout, "mode parity")
        for i, (old, new) in enumerate(mutations(), 1):
            need(body.count(old) == 1, "mutation anchor "+str(i))
            candidate = body.replace(old, new, 1)+"def mutations():"+rest
            ast.parse(candidate)
            path.write_bytes(candidate.encode("ascii"))
            for opt in ([], ["-O"]):
                proc = invoke(opt)
                need(proc.returncode == 1 and proc.stderr.startswith(b"FAIL: "),
                     "surviving or nonsemantic mutant "+str(i))
        print("source mutations rejected in both modes:", len(mutations()))
        print("baseline bytes:", len(baseline[0].stdout), "sha256:",
              hashlib.sha256(baseline[0].stdout).hexdigest())


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            need(not sys.argv[1:], "unknown option")
            run()
    except Failure as ex:
        print("FAIL:", ex, file=sys.stderr)
        sys.exit(1)
