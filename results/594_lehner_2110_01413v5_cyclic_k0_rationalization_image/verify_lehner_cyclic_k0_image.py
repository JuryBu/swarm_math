"""Exact lattice and character calculations for two doubles of finite groups."""
import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Check(Exception):
    pass


def need(value, name):
    if not value:
        raise Check(name)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(a):
    return [list(x) for x in zip(*a)]


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def snake_smith(mat):
    """Return U, U^-1, V, V^-1, diagonal with U A V = diagonal."""
    a = [r[:] for r in mat]
    nr, nc = len(a), len(a[0])
    u, w, v, z = eye(nr), eye(nr), eye(nc), eye(nc)

    def sw(b, i, j):
        b[i], b[j] = b[j], b[i]

    def sc(b, i, j):
        for rr in b:
            rr[i], rr[j] = rr[j], rr[i]

    def add(b, i, j, c):
        b[i] = [x + c * y for x, y in zip(b[i], b[j])]

    def cad(b, i, j, c):
        for rr in b:
            rr[i] += c * rr[j]

    for k in range(min(nr, nc)):
        while True:
            nz = [(abs(a[i][j]), i, j) for i in range(k, nr) for j in range(k, nc) if a[i][j]]
            if not nz:
                break
            _, i, j = min(nz)
            sw(a, k, i)
            sw(u, k, i)
            sc(w, k, i)
            sc(a, k, j)
            sc(v, k, j)
            sw(z, k, j)
            if a[k][k] < 0:
                a[k] = [-x for x in a[k]]
                u[k] = [-x for x in u[k]]
                for row in w:
                    row[k] = -row[k]
            for i in range(k + 1, nr):
                q = a[i][k] // a[k][k]
                add(a, i, k, -q)
                add(u, i, k, -q)
                cad(w, k, i, q)
            for j in range(k + 1, nc):
                q = a[k][j] // a[k][k]
                cad(a, j, k, -q)
                cad(v, j, k, -q)
                add(z, k, j, q)
            if any(a[i][k] for i in range(k + 1, nr)) or any(a[k][j] for j in range(k + 1, nc)):
                continue
            bad = next((i for i in range(k + 1, nr) if any(x % a[k][k] for x in a[i][k + 1:])), None)
            if bad is None:
                break
            add(a, k, bad, 1)
            add(u, k, bad, 1)
            cad(w, bad, k, -1)
    d = [a[i][i] for i in range(min(nr, nc)) if a[i][i]]
    need(all(a[i][j] == (d[i] if i == j and i < len(d) else 0) for i in range(nr) for j in range(nc)),
         "off diagonal")
    need(all(y % x == 0 and x > 0 for x, y in zip(d, d[1:])), "invariant factors")
    need(mm(mm(u, mat), v) == a and mm(u, w) == eye(nr) and mm(v, z) == eye(nc), "basis certificate")
    return u, w, v, z, d


def orbs(xs, gens):
    left = set(xs)
    out = []
    while left:
        x = min(left)
        orbit = {x}
        stack = [x]
        while stack:
            y = stack.pop()
            for g in gens:
                t = g(y)
                if t not in orbit:
                    orbit.add(t)
                    stack.append(t)
        need(orbit <= left, "group action")
        out.append(tuple(sorted(orbit)))
        left -= orbit
    return out


r, s, n = 13, 103, 3
m = r * s
aa, bb = 3, 46


def crt(a, b):
    return (b + s * ((a - b) * pow(s, -1, r) % r)) % m


def order(a, q):
    return next(i for i in range(1, q) if pow(a, i, q) == 1)


def primitive(q):
    return next(a for a in range(2, q) if order(a, q) == q - 1)


def group_check():
    c = crt(aa, bb)
    mult = lambda x, y: ((x[0] + pow(c, x[1], m) * y[0]) % m, (x[1] + y[1]) % n)
    need(all(math.gcd(pow(c, j, m) - 1, m) == 1 for j in range(1, n)), "fixed-free")
    need(pow(c, n, m) == 1 and order(aa, r) == order(bb, s) == n, "action periods")
    S = [(a, j) for a in range(m) for j in range(n)]
    need(len(S) == 4017 and len(set(S)) == len(S), "normal forms")
    for x in S:
        u, j = x
        inv = ((-pow(c, (-j) % n, m) * u) % m, (-j) % n)
        need(mult(x, inv) == mult(inv, x) == (0, 0), "inverse")
        if j:
            need(mult(mult(x, x), x) == (0, 0), "complement order")
        for y in [(1, 0), (0, 1)]:
            for z in [(1, 0), (0, 1)]:
                need(mult(mult(x, y), z) == mult(x, mult(y, z)), "action composition")
    need(mult(mult((0, 1), (1, 0)), (0, 2)) == (c, 0), "conjugation relation")
    need((order(r, s), order(s, r)) == (17, 2), "decomposition groups")
    need((order(3, r), order(3, s)) == (3, 34), "complement-prime decomposition")
    return c


def indexed(parts):
    return {x: i for i, o in enumerate(parts) for x in o}


def chars(p, c):
    """Galois orbits. Positive K labels are C-orbits; nonpositive linear labels use -1-j."""
    if p == 0:
        gs = [crt(primitive(r), 1), crt(1, primitive(s))]
    elif p == r:
        gs = [crt(primitive(r), 1), crt(1, p)]
    elif p == s:
        gs = [crt(1, primitive(s)), crt(p, 1)]
    else:
        gs = [p]
    fs = [lambda x, t=t: t * x % m for t in gs]
    H = orbs(range(m), fs)
    raw = orbs(range(1, m), [lambda x: c * x % m])
    key = {x: o[0] for o in raw for x in o}
    roots = {o[0]: o for o in raw}
    L = orbs(range(n), [lambda j: j * (2 if p in (0, 3) else p) % n])
    L = [tuple(-1 - j for j in o) for o in L]
    K = L + orbs(roots, [lambda x, t=t: key[x * t % m] for t in gs])
    need(sum(len(o) for o in H) == m, "cyclic mass")
    need(sum(len(o) * (1 if o[0] < 0 else n * n) for o in K) == m * n, "absolute degree mass")
    return H, K, roots


def transfers(H, K, roots):
    """Induction and restriction on actual simple modules (all Schur indices one here)."""
    kidx, hidx = indexed(K), indexed(H)
    sources = {x: i for i, o in roots.items() for x in o}
    I = [[0 for _ in H] for _ in K]
    R = [[0 for _ in K] for _ in H]
    for j, part in enumerate(H):
        weights = {}
        for x in part:
            inds = [-1 - a for a in range(n)] if x == 0 else [sources[x]]
            for v in inds:
                weights[v] = weights.get(v, 0) + 1
        for v, b in weights.items():
            I[kidx[v]][j] = b
        need(all(weights.get(x, 0) == I[i][j] for i, row in enumerate(K) for x in row), "Ind descent")
    for j, part in enumerate(K):
        weights = {}
        for x in part:
            for v in ((0,) if x < 0 else roots[x]):
                weights[v] = weights.get(v, 0) + 1
        for v, b in weights.items():
            R[hidx[v]][j] = b
        need(all(weights.get(x, 0) == R[i][j] for i, row in enumerate(H) for x in row), "Res descent")
    need(all(I[j][i] * len(K[j]) == R[i][j] * len(H[i]) for i in range(len(H))
             for j in range(len(K))), "absolute inner products")
    return I, R


def descent(glob, local):
    indx = indexed(glob)
    return [[int(indx[o[0]] == j) for j in range(len(glob))] for o in local]


def reduced(a, reg):
    return [[x - reg[i] * y for x, y in zip(a[i][1:], a[0][1:])] for i in range(1, len(a))]


def local(p, c, hg, kg):
    h, k, roots = chars(p, c)
    ind, res = transfers(h, k, roots)
    h0, k0 = descent(hg, h), descent(kg, k)
    if p == 3:
        v = [[(1 if o == (-1,) else -1 if o[0] < 0 else 0) for o in k]]
        need(sum(x for x, o in zip(v[0], k) if o[0] < 0) == 0, "regular complement vanishes")
        regular = len([o for o in k if o[0] > 0]) + 1
        need(len(k) - regular == 1, "modular complement")
        return [], mm(v, k0), [], [], (len(h), len(h), len(k), regular)
    q = s if p == r else r
    idx = orbs(range(q), [lambda x: x * p % q])
    idx0 = indexed(idx)
    slope = bb if p == r else aa
    blocks = orbs(range(len(idx)), [lambda i: idx0[idx[i][0] * slope % q]])
    # Evaluate the ramified coordinate at nonidentity: the nontrivial full orbit sums to -1.
    proj = [[0 for _ in h] for _ in idx]
    for j, o in enumerate(h):
        proj[idx0[o[0] % q]][j] = 1 if o[0] % p == 0 else -1
    hdown = mm(proj, h0)
    preg = mm(proj, res)
    need(all(all(preg[i] == preg[o[0]] for i in o) for o in blocks), "invariant singular restriction")
    v = [preg[o[0]] for o in blocks]
    need(snake_smith(v)[4] == [1] * len(v), "entire invariant lattice")
    inc = [[int(i in o) for o in blocks] for i in range(len(idx))]
    norm = [[n // len(o) if i in o else 0 for i in range(len(idx))] for o in blocks]
    need(mm(v, ind) == mm(norm, proj) and mm(inc, v) == mm(proj, res), "local naturality")
    regular = sum(1 for o in k if o[0] < 0 or o[0] % p == 0)
    need(len(k) - regular == len(blocks) and len(h) - len(idx) == len(idx), "Carter counts")
    return hdown, mm(v, k0), norm, inc, (len(h), len(idx), len(k), regular)


def diagjoin(blocks):
    w = sum(len(b[0]) for b in blocks)
    out, off = [], 0
    for b in blocks:
        nw = len(b[0])
        out.extend([[0] * off + row + [0] * (w - off - nw) for row in b])
        off += nw
    return out


def odd():
    c = group_check()
    h, k, roots = chars(0, c)
    ind, res = transfers(h, k, roots)
    reg = [1 if o[0] < 0 else n for o in k]
    need(sum(a * len(o) * (1 if o[0] < 0 else n) for a, o in zip(reg, k)) == n * m, "regular module")
    ir, rr = reduced(ind, reg), reduced(res, [1] * len(h))
    need(snake_smith(ir)[4] == [3, 3, 3], "global induction")
    loc = [local(p, c, h, k) for p in (r, s, n)]
    A = [v[1:] for l in loc for v in l[0]]
    B = [v[1:] for l in loc for v in l[1]]
    f = diagjoin([l[2] for l in loc[:2]])
    f += [[0] * len(A)]
    g = [rw + [0] for rw in diagjoin([l[3] for l in loc[:2]])]
    need(mm(f, A) == mm(B, ir) and mm(g, B) == mm(A, rr), "integral naturality")
    u, ui, _, _, ad = snake_smith(A)
    v, vi, _, _, bd = snake_smith(B)
    na, nb = len(ad), len(bd)
    need(ad == [1] * 3 and bd == [1] * 4, "global columns primitive as lattices")
    qh = u[na:]
    qk = v[nb:]
    fn = [rw[na:] for rw in mm(mm(qk, f), ui)]
    gn = [rw[nb:] for rw in mm(mm(qh, g), vi)]
    need(mm(fn, qh) == mm(qk, f) and mm(gn, qk) == mm(qh, g), "negative maps descend")
    _, _, scv, _, fd = snake_smith(f)
    _, _, _, neginv, nd = snake_smith(fn)
    ker_sc = [rw[len(fd):] for rw in scv]
    coords = mm(mm(neginv, qh), ker_sc)
    need(all(not any(rw) for rw in coords[:len(nd)]), "images lie in kernel")
    result = snake_smith(coords[len(nd):])[4]
    need((len(A) - na, len(B) - nb) == (11, 3), "Carter free ranks")
    need(result == [1] * 7 + [3], "singular-to-negative kernel Smith")
    need(len(fd) == 6 and len(nd) == 3, "map ranks")
    tables = [l[4] for l in loc]
    need(tables == [(14, 7, 8, 5), (14, 7, 8, 5), (20, 20, 11, 10)], "local splitting counts")
    print("primes 13,103,3 (QpH,FpH,QpK,FpK):", tables)
    print("Carter H=Z^11, K=Z^3; kernel map Smith:", result)
    if "--matrices" in sys.argv:
        for name, a in [("IQ", ir), ("RQ", rr), ("H:Q->SC", A), ("K:Q->SC", B),
                        ("ISC", f), ("RSC", g), ("INeg", fn), ("RNeg", gn), ("kernel", coords[len(nd):])]:
            print(name, a)


def crossed_product(c):
    # The field block for conductor d has semilinear lift sigma; its cocycle is identically 1.
    for d in (r, s, m):
        autos = [pow(c, j, d) for j in range(n)]
        need(len(set(autos)) == n, "Galois group of block")
        action = [[a * b % d for b in autos] for a in autos]
        need(action == [[autos[(i + j) % n] for j in range(n)] for i in range(n)], "skew field action")
        twist = [[pow(c, i + j, d) * pow(autos[(i + j) % n], -1, d) % d for j in range(n)]
                 for i in range(n)]
        need(all(t == 1 for row in twist for t in row), "genuine semilinear lift")
        degree = sum(math.gcd(i, d) == 1 for i in range(d))
        need(n * n * (degree // n) == n * degree, "split block dimension")


def two():
    # Q16 embeds as r=a^2, s=ab. Coordinates are rotation exponent and coset.
    S = list(itertools.product(range(16), range(2)))
    H = list(itertools.product(range(8), range(2)))
    mul = lambda x, y: ((x[0] + pow(7, x[1], 16) * y[0]) % 16, (x[1] + y[1]) % 2)
    prod = lambda x, y: ((x[0] + (-1) ** x[1] * y[0] + 4 * x[1] * y[1]) % 8, (x[1] + y[1]) % 2)
    embed = lambda x: ((2 * x[0] + x[1]) % 16, x[1])
    need(len(S) == 32 and len(set(map(embed, H))) == 16, "quaternion subgroup order")
    need(all(embed(prod(x, y)) == mul(embed(x), embed(y)) for x in H for y in H), "quaternion embedding")
    # The faithful block is (-1,-1) over Q(sqrt(2)); Q_2 base degree two kills invariant 1/2.
    ramified = all((a * a + b * b + c * c) % 8 != 0 for a, b, c in itertools.product(range(8), repeat=3)
                   if (a | b | c) % 2)
    need(ramified, "Hamilton dyadic norm obstruction")
    local_num = (int(ramified) * 2) % 2
    local_m = 2 // math.gcd(2, local_num)
    global_m = math.lcm(local_m, 2)
    need((local_m, global_m) == (1, 2), "Hamilton local-global indices")
    qchars = [(-1,), (-2,), (-3,), (-4,), (2,), (1, 3)]
    sd = [(-1,), (-2,), (-3,), (-4,)]
    orb = orbs(set(range(1, 16)) - {8}, [lambda x: x * 7 % 16])
    keys = {x: min(o) for o in orb for x in o}
    sd += orbs(keys.values(), [lambda x: keys[3 * x % 16], lambda x: keys[15 * x % 16]])
    hidx = indexed(qchars)
    abs_res = []
    for o in sd:
        count = [0] * len(qchars)
        for x in o:
            if x < 0:
                j = -1 - x
                lin = -1 - ((j // 2) ^ (j % 2))
                count[hidx[lin]] += 1
            elif x % 8 == 4:
                count[hidx[-3]] += 1
                count[hidx[-4]] += 1
            else:
                t = min(x % 8, (-x) % 8)
                count[hidx[t]] += 1
        abs_res.append(count)
    need(all(sum(row[:4]) + 2 * sum(row[4:]) == len(o) * (1 if o[0] < 0 else 2)
             for row, o in zip(abs_res, sd)), "quaternion restriction dimensions")
    # Counts summed over complex labels in each rational orbit: divide by orbit size to restrict,
    # by the target orbit size to induce. Restore Schur indices BEFORE reducing modulo regular.
    Ig, Il = [], []
    for j, o in enumerate(sd):
        qrow, lrow = [], []
        for i, h in enumerate(qchars):
            mult = global_m if i == 5 else 1
            b = abs_res[j][i]
            need(b % len(o) == 0 and b % len(h) == 0, "quaternion orbit multiplicities")
            qrow.append(b * mult // len(o))
            lrow.append(b // len(o))
        Ig.append(qrow)
        Il.append(lrow)
    reg = [1 if o[0] < 0 else 2 for o in sd]
    QI, LI = reduced(Ig, reg), reduced(Il, reg)
    dup = eye(5)
    dup[4][4] = global_m // local_m
    need(mm(LI, dup) == QI, "quaternion naturality")
    need(snake_smith(dup)[4] == [1, 1, 1, 1, 2], "quaternion Carter")
    _, _, basis, _, fac = snake_smith(LI)
    torsion_images = [x % 2 for x in basis[-1][len(fac):]]
    need(all(x == 0 for x in torsion_images), "no odd faithful coefficient in singular kernel")
    need(len(sd) == 7 and len(qchars) == 6, "dyadic and rational simple counts")
    print("Q16 -> QD32: Carter Z/2 -> 0; singular kernel projects to zero; image Z/2.")
    if "--matrices" in sys.argv:
        print("quaternion rational and local reduced inductions:", QI, LI)


def mutations():
    # Replace one expression on one executable source line, not the checks or their expected values.
    cases = [
        ("aa, bb = 3, 46", "aa, bb = 1, 46"),
        ("(a - b) * pow(s, -1, r)", "(a + b) * pow(s, -1, r)"),
        ("(x[1] + y[1]) % n", "(x[1] - y[1]) % n"),
        ("(-j) % n, m", "j % n, m"),
        ("return c", "return 1"),
        ("crt(primitive(r), 1), crt(1, primitive(s))", "crt(1, 1), crt(1, primitive(s))"),
        ("crt(primitive(r), 1), crt(1, p)", "crt(primitive(r), 1), crt(1, 1)"),
        ("crt(1, primitive(s)), crt(p, 1)", "crt(1, primitive(s)), crt(1, 1)"),
        ("gs = [p]", "gs = [1]"),
        ("2 if p in (0, 3) else p", "1 if p in (0, 3) else p"),
        ("weights.get(v, 0) + 1", "weights.get(v, 0) + 2"),
        ("if x == 0 else [sources[x]]", "if x == 0 else [sources[x], sources[x]]"),
        ("R[hidx[v]][j] = b", "R[hidx[v]][j] = 2 * b"),
        ("int(indx[o[0]] == j)", "int(indx[o[0]] != j)"),
        ("x - reg[i] * y", "x + reg[i] * y"),
        ("1 if o == (-1,) else -1", "1 if o == (-1,) else 1"),
        ("slope = bb if p == r else aa", "slope = 1 if p == r else aa"),
        ("1 if o[0] % p == 0 else -1", "1 if o[0] % p == 0 else 1"),
        ("n // len(o) if i in o else 0", "1 if i in o else 0"),
        ("[int(i in o) for o in blocks]", "[int(i not in o) for o in blocks]"),
        ("regular = sum(1 for o in k", "regular = 1 + sum(1 for o in k"),
        ("reg = [1 if o[0] < 0 else n", "reg = [1 if o[0] < 0 else 1"),
        ("+ 4 * x[1] * y[1]", "+ 2 * x[1] * y[1]"),
        ("2 * x[0] + x[1]", "2 * x[0] + 2 * x[1]"),
        ("int(ramified) * 2", "int(ramified) * 1"),
        ("math.lcm(local_m, 2)", "math.lcm(local_m, 1)"),
        ("b * mult // len(o)", "b // len(o)"),
        ("if i == 5 else 1", "if i == 4 else 1"),
        ("count[hidx[-3]] += 1", "count[hidx[-3]] += 2"),
        ("qrow.append(b * mult", "qrow.append(2 * b * mult"),
    ]
    src = Path(__file__).read_bytes().decode("ascii")
    body, tail = src.split("def mutations():", 1)
    flags = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(cases):
            lines = body.splitlines(True)
            which = [j for j, line in enumerate(lines) if old in line]
            need(which and old != new, "mutation anchor")
            j = which[0]
            lines[j] = lines[j].replace(old, new, 1)
            f = Path(td, "mutant.py")
            f.write_bytes(("".join(lines) + "def mutations():" + tail).encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(f), "--child", flag_id()], capture_output=True)
            if run.returncode != 41 or run.stderr or not run.stdout.startswith(b"MATHEMATICAL REJECTION:"):
                raise RuntimeError("mutant %d: %r %r" % (i + 1, run.stdout, run.stderr))
    print("Distinct physical single-line mathematical mutations rejected:", len(cases))


def flag_id():
    return "%d:%d:%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


if __name__ == "__main__":
    if "--child" in sys.argv and flag_id() != sys.argv[-1]:
        sys.exit(43)
    try:
        # Buffer summaries in mutant processes until mathematical checks finish.
        if "--child" in sys.argv:
            import contextlib
            import io
            with contextlib.redirect_stdout(io.StringIO()):
                crossed_product(crt(aa, bb))
                odd()
                two()
        else:
            crossed_product(crt(aa, bb))
            odd()
            two()
            if "--mutate" in sys.argv:
                mutations()
    except Check as ex:
        print("MATHEMATICAL REJECTION:", ex)
        sys.exit(41)
