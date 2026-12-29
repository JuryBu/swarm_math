"""Exact integer referee checks. Default: summaries. --matrices: full presentations."""
import ast
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile


def need(ok, label):
    if not ok:
        raise ValueError(label)


def exact(a, b):
    q, r = divmod(a, b)
    need(r == 0, "nonintegral")
    return q


def ds(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def prime(p):
    return p > 1 and all(p % d for d in range(2, math.isqrt(p) + 1))


def phi(n):
    return sum(math.gcd(i, n) == 1 for i in range(1, n + 1))


def order(u, p):
    return next(i for i in ds(p - 1) if pow(u, i, p) == 1)


def pair(n):
    pp = [p for p in range(3, 751) if p % n == 1 and prime(p)]
    def good(a, p):
        k = p - 1
        while math.gcd(k, n) > 1:
            k //= math.gcd(k, n)
        return pow(a, k, p) == 1
    _, r, s = min((r * s, r, s) for r, s in itertools.combinations(pp, 2) if good(r, s) and good(s, r))
    return r, s


def zeros(r, c):
    return [[0] * c for _ in range(r)]


def tr(a):
    return [list(x) for x in zip(*a)]


def mm(a, b):
    return [[sum(x * y for x, y in zip(u, v)) for v in tr(b)] for u in a]


def join(a, b):
    return [x + y for x, y in zip(a, b)]


def smith(mat, rows=None, cols=None, rinv=None):
    # Carry the same LEFT operations on rows and RIGHT operations on cols.
    a = [r[:] for r in mat]
    h, w = len(a), len(a[0])
    d = []
    def swapr(i, j):
        for m in (a, rows):
            if m is not None:
                m[i], m[j] = m[j], m[i]
        if rinv is not None:
            for t in rinv:
                t[i], t[j] = t[j], t[i]
    def swapc(i, j):
        for m in (a, cols):
            if m is not None:
                for r in m:
                    r[i], r[j] = r[j], r[i]
    def ar(i, j, k):
        for m in (a, rows):
            if m is not None:
                m[i] = [x + k * y for x, y in zip(m[i], m[j])]
        if rinv is not None:
            for t in rinv:
                if i == j:
                    need(k == -2, "invertible sign")
                    t[i] = -t[i]
                else:
                    t[j] -= k * t[i]
    def ac(i, j, k):
        for m in (a, cols):
            if m is not None:
                for r in m:
                    r[i] += k * r[j]
    for b in range(min(h, w)):
        pos = next(((i, j) for i in range(b, h) for j in range(b, w) if a[i][j]), None)
        if pos is None:
            break
        swapr(b, pos[0])
        swapc(b, pos[1])
        while True:
            x = a[b][b]
            i = next((i for i in range(b + 1, h) if a[i][b]), None)
            if i is not None:
                ar(i, b, -(a[i][b] // x))
                if a[i][b]:
                    swapr(i, b)
                continue
            j = next((j for j in range(b + 1, w) if a[b][j]), None)
            if j is not None:
                ac(j, b, -(a[b][j] // x))
                if a[b][j]:
                    swapc(j, b)
                continue
            bad = next((i for i in range(b + 1, h) if any(z % x for z in a[i][b + 1:])), None)
            if bad is None:
                break
            ar(b, bad, 1)
        if a[b][b] < 0:
            ar(b, b, -2)
        d.append(a[b][b])
    need(all(a[i][j] == (d[i] if i == j < len(d) else 0) for i in range(h) for j in range(w)), "diagonal")
    need(all(y % x == 0 for x, y in zip(d, d[1:])), "invariants")
    return d


def shape(a):
    d = smith(a)
    return [len(a) - len(d), [x for x in d if x != 1]]


def kernelimage(ir, si, jh, jk, verbose):
    need(mm(si, jh) == mm(jk, ir), "induction square")
    # L = projection to R(K) of ker[IS|jK]. Compute L/im IR in its OWN integral basis.
    sh, rk = len(si[0]), len(jk[0])
    pr = [[0] * sh + [int(i == j) for j in range(rk)] for i in range(rk)]
    both = join(si, jk)
    rank = len(smith(both, cols=pr))
    lat = [row[rank:] for row in pr]
    coords = [row[:] for row in ir]
    dd = smith(lat, rows=coords)
    need(not any(any(t) for t in coords[len(dd):]), "rational span")
    quotient = [[exact(x, d) for x in row] for d, row in zip(dd, coords)]
    answer = dict(NH=shape(jh), NK=shape(jk), CR=shape(ir), CS=shape(si), CN=shape(both), image=shape(quotient))
    # Explicit I_N in invariant-factor coordinates (retain torsion and free coordinates only).
    ident = [[int(i == j) for j in range(sh)] for i in range(sh)]
    dh = smith(jh, rinv=ident)
    trans = mm(si, ident)
    dk = smith(jk, rows=trans)
    hd = dh + [0] * (sh - len(dh))
    kd = dk + [0] * (len(jk) - len(dk))
    imap = [[trans[i][j] % d if d else trans[i][j] for j, e in enumerate(hd) if e != 1]
            for i, d in enumerate(kd) if d != 1]
    keep = [d for d in kd if d != 1]
    relations = [[d * int(i == j) for j, d in enumerate(keep)] for i in range(len(keep))]
    need((shape(join(imap, relations)) if keep else [0, []]) == answer["CN"], "induced quotient")
    if verbose:
        print(json.dumps(dict(IN=imap, NH_orders=[v for v in hd if v != 1], NK_orders=keep)))
        print(json.dumps(dict(IR=ir, IS=si, jH=jh, jK=jk, coker_IN=both, defect=quotient), separators=(",", ":")))
    return answer


def orb(m, gens):
    unseen = set(range(m))
    out = []
    while unseen:
        lead = min(unseen)
        block = {lead}
        todo = [lead]
        while todo:
            y = todo.pop()
            for g in gens:
                t = y * g % m
                if t not in block:
                    block.add(t)
                    todo.append(t)
        unseen -= block
        out.append(tuple(sorted(block)))
    return out


def semigroup(n, r, s, u, v):
    def prod(x, y):
        i, j, k = x
        a, b, c = y
        return ((i + pow(u, k, r) * a) % r, (j + pow(v, k, s) * b) % s, (k + c) % n)
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    need(prod(z, x) == (u, 0, 1) and prod(z, y) == (0, v, 1), "specified action")
    test = [x, y, z, (0, 0, 0), (r - 1, s - 1, n - 1)]
    for a, b, c in itertools.product(test, repeat=3):
        need(prod(prod(a, b), c) == prod(a, prod(b, c)), "group law")
    for k in range(1, n):
        need(pow(u, k, r) != 1 and pow(v, k, s) != 1, "Frobenius")
    return prod


def frob(n, r, s, verbose=False):
    need(r != s and prime(r) and prime(s) and (r - 1) % n == (s - 1) % n == 0, "prime pair")
    u, v = [next(a for a in range(2, p) if order(a, p) == n) for p in (r, s)]
    need(math.gcd(n, order(r, s) * order(s, r)) == 1, "cross order")
    semigroup(n, r, s, u, v)
    comp = ds(n)[1:]
    ir = zeros(len(comp) + 3, 3)
    for j in range(3):
        ir[len(comp) + j][j] = n
    loc, hr, kr, locranks = [], [], [], []
    for p, q, act, first in [(r, s, v, True), (s, r, u, False)]:
        small = orb(q, [p])
        big = orb(q, [p, act])
        locranks.append([p, len(small), len(big)])
        href, kref = len(hr), len(kr)
        def base(z):
            f = [-1 if z else 0, 0 if z else 1, 0 if z else -1]
            return f if first else [f[1], f[0], f[2]]
        for o in small:
            hr.append(base(o == (0,)))
        for b, block in enumerate(big):
            z = block == (0,)
            kr.append([phi(f) if z else 0 for f in comp] + base(z))
            for j, o in enumerate(small):
                if o[0] in block:
                    coeff = exact(n * len(o), len(block))
                    loc.append((kref + b, href + j, coeff))
        # Independently restrict global character weight sets, eliminating the p-part regular character.
        for groups, rows, offset, cap in [(small, hr, href, False), (big, kr, kref, True)]:
            for ii, cell in enumerate(groups):
                b = cell[0]
                def wt(z, support):
                    i, j = (z, b) if first else (b, z)
                    return int((bool(i), bool(j)) == support)
                weights = [(True, False), (False, True), (True, True)]
                pred = [wt(0, sup) - wt(1, sup) for sup in weights]
                qa = [sum(math.gcd(a, f) == 1 for a in range(f)) * int(b == 0) for f in comp]
                need(rows[offset + ii] == (qa if cap else []) + pred, "global weights")
        need(sum(map(len, small)) == q and sum(map(len, big)) == q, "orbit cover")
    for p in filter(prime, ds(n)):
        m, a = n, 0
        while m % p == 0:
            m //= p
            a += 1
        locranks.append([p, 0, a * len(orb(m, [p]))])
        for o in orb(m, [p]):
            e = exact(m, math.gcd(m, o[0]))
            for i in range(a):
                def term(f):
                    if f == e * p ** a:
                        return -1
                    return int(f == e * p ** i)
                kr.append([term(f) for f in comp] + [0, 0, 0])
                # Independent elimination: subtract the coefficient at the missing primitive p-weight.
                den = m // math.gcd(m, o[-1])
                target = [int(f == den * p ** i) - int(f == den * (n // m)) for f in comp]
                need(kr[-1] == target + [0, 0, 0], "cyclotomic restriction")
    si = zeros(len(kr), len(hr))
    for i, j, c in loc:
        si[i][j] = c
    if verbose:
        print(json.dumps(dict(n=n, primes_H_K=locranks)))
    res = kernelimage(ir, si, hr, kr, verbose)
    need(res["image"] == [0, [n]], "cyclic image")
    need(res["CR"] == [len(comp), [n, n, n]], "global torsion")
    # Exhaust all torsion classes in a second check, using disjoint column supports of IS.
    div = [math.gcd(*row) for row in si]
    winners = []
    for key in itertools.product(range(n), repeat=3):
        vals = [sum(t * k for t, k in zip(row[-3:], key)) for row in kr]
        if all((v % d == 0 if d else v == 0) for d, v in zip(div, vals)):
            winners.append(key)
    need(winners == [(0, 0, k) for k in range(n)], "torsion generator")
    return (len(hr), len(kr), order(r, s), order(s, r), res)


def quad(big, local):
    m = 16 if big else 8
    el = list(itertools.product(range(m), range(2)))
    def mul(x, y):
        a, i = x
        b, j = y
        if big:
            return ((a + 7 ** i * b) % m, (i + j) % 2)
        return ((a + (-1) ** i * b + 4 * i * j) % m, (i + j) % 2)
    linear = [[(-1) ** (t * a + w * i) for a, i in el] for t, w in itertools.product(range(2), repeat=2)]
    cs = linear[:]
    for d in ds(m):
        if d < 4:
            continue
        # Sum the primitive weights on the rotation subgroup (2-power Ramanujan sums).
        f = [0 if i else (phi(d) if a % d == 0 else -phi(d) if a % (d // 2) == 0 else 0) for a, i in el]
        index = 2 if not big and not local and d == 8 else 1
        cs.append([index * z for z in f])
    # Independent real Schur-index obstruction for Q16: FS sign of the orbit read at squares.
    if not big and not local:
        for j, c in enumerate(cs[4:]):
            square_sum = sum(c[el.index(mul(x, x))] for x in el)
            required = 1 if square_sum > 0 else 2
            need(c[0] == required * phi(4 << j), "real Schur index")
    norm = [exact(sum(z * z for z in c), len(el)) for c in cs]
    need(all(sum(x * y for x, y in zip(c, t)) == 0 for j, c in enumerate(cs) for t in cs[:j]), "orthogonal")
    need(sum(exact(c[0] ** 2, z) for c, z in zip(cs, norm)) == len(el), "Wedderburn dimension")
    return el, mul, cs, norm


def qdmap(local):
    h, hp, hcs, hn = quad(False, local)
    k, kp, kcs, kn = quad(True, local)
    def emb(x):
        a, i = x
        return ((2 * a + i) % 16, i)
    need(all(emb(hp(x, y)) == kp(emb(x), emb(y)) for x in h for y in h), "embedding")
    need(len({emb(x) for x in h}) == len(h), "injectivity")
    need(all(kp(kp(x, y), z) == kp(x, kp(y, z)) for x, y, z in itertools.product(k, repeat=3)), "QD law")
    rest = [k.index(emb(x)) for x in h]
    out = []
    for c in hcs[1:]:
        column = [exact(sum(x * t[i] for x, i in zip(c, rest)), len(h) * z) for t, z in zip(kcs, kn)]
        need(column[0] == 0 and sum(x * t[0] for x, t in zip(column, kcs)) == 2 * c[0], "character induction")
        out.append(column[1:])
    return tr(out)


def benchmark(verbose=False):
    ir, si = qdmap(False), qdmap(True)
    def red(big):
        _, _, qq, _ = quad(big, False)
        _, _, qp, _ = quad(big, True)
        return [[exact(c[0], t[0]) if i == j else 0 for j, c in enumerate(qq[1:])] for i, t in enumerate(qp[1:])]
    res = kernelimage(ir, si, red(False), red(True), verbose)
    need(res["image"] == [0, [2]] and res["NH"] == [0, [2]] and res["NK"] == [0, []], "benchmark")
    return res



def small():
    need(ds(12) == [1, 2, 3, 4, 6, 12] and phi(6) == 2 and not prime(1), "arithmetic")
    need(order(13, 103) == 17 and order(103, 13) == 2, "cross benchmark")
    need(pair(2) == (3, 13), "first pair")
    need(orb(7, [2]) == [(0,), (1, 2, 4), (3, 5, 6)], "Frobenius partition")
    need(smith([[6, 0], [0, 10]]) == [2, 30], "Smith nondividing pivot")
    three = frob(3, 13, 103)
    six = frob(6, 31, 349)
    need(three[:4] == (14, 7, 17, 2) and six[:4] == (20, 9, 29, 5), "local ranks")
    benchmark()


def show(verbose):
    for n in (2, 3, 4, 5, 6, 7, 9, 12):
        r, s = pair(n)
        hs, ks, o, t, ans = frob(n, r, s, verbose)
        print("n=%d r=%d s=%d ord=%d,%d S=%d,%d %s" % (n, r, s, o, t, hs, ks, json.dumps(ans, sort_keys=True)))
    print("QD32/Q16", json.dumps(benchmark(verbose), sort_keys=True))


def sourcecheck(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source encoding")
    need(raw[:2] != b"#!", "shebang")
    need(max(map(len, raw.splitlines())) <= 115, "line width")
    tree = ast.parse(raw)
    need(not any(isinstance(t, (ast.Div, ast.Assert)) for t in ast.walk(tree)), "syntax limits")
    need(not any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), "float")
    bad_attrs = ("write_text", "bit_" + "count")
    need(not any(isinstance(t, ast.Attribute) and t.attr in bad_attrs for t in ast.walk(tree)),
         "attribute limits")


def mutations():
    # One physical math-changing line per independent temporary script; exact locations, no monkeypatching.
    specs = [
        ("return [d for d in range(1, n + 1) if n % d == 0]", "n % d == 0", "n % d != 0"),
        ("return p > 1 and all", "p > 1", "p >= 1"),
        ("return sum(math.gcd(i, n)", "== 1", "!= 1"),
        ("return next(i for i in ds(p - 1)", "== 1", "!= 1"),
        ("return pow(a, k, p) == 1", "== 1", "== 0"),
        ("t = y * g % m", "y * g % m", "(y + g) % m"),
        ("return ((i + pow(u, k, r)", "pow(u, k, r)", "1"),
        ("return ((i + pow(u, k, r)", "pow(v, k, s)", "1"),
        ("return ((i + pow(u, k, r)", "k + c", "k - c"),
        ("ir[len(comp) + j][j] = n", "= n", "= 1"),
        ("small = orb(q, [p])", "[p]", "[1]"),
        ("big = orb(q, [p, act])", "[p, act]", "[p]"),
        ("f = [-1 if z else 0", "[-1", "[1"),
        ("f = [-1 if z else 0", "0 if z else 1", "0 if z else 2"),
        ("f = [-1 if z else 0", "0 if z else -1", "0 if z else 0"),
        ("return f if first else", "[f[1], f[0], f[2]]", "f"),
        ("kr.append([phi(f) if z else 0", "phi(f)", "0"),
        ("coeff = exact(n * len(o), len(block))", "n * len(o)", "len(o)"),
        ("e = exact(m, math.gcd(m, o[0]))", "math.gcd(m, o[0])", "1"),
        ("if f == e * p ** a:", "** a", "** (a+1)"),
        ("return int(f == e * p ** i)", "** i", "** (i+1)"),
        ("kr.append([term(f) for f in comp]", "[0, 0, 0]", "[1, 0, 0]"),
        ("si[i][j] = c", "= c", "= 2 * c"),
        ("return ((a + 7 ** i * b)", "7 ** i", "5 ** i"),
        ("return ((a + (-1) ** i * b", "4 * i * j", "2 * i * j"),
        ("linear = [[(-1) **", "w * i", "0"),
        ("f = [0 if i else (phi(d)", "-phi(d)", "phi(d)"),
        ("index = 2 if not big and not local", "d == 8", "d == 4"),
        ("return ((2 * a + i) % 16, i)", "2 * a + i", "2 * a"),
        ("column = [exact(sum(x * t[i]", "len(h) * z", "len(k) * z"),
        ("return [[exact(c[0], t[0])", "exact(c[0], t[0])", "1"),
        ("pr = [[0] * sh +", "int(i == j)", "0"),
    ]
    with open(__file__, "rb") as f:
        raw = f.read()
    sourcecheck(raw)
    original = raw.decode("ascii").splitlines(True)
    variants = set()
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "mutated.py")
        for start, before, after in specs:
            where = [i for i, s in enumerate(original) if s.lstrip().startswith(start)]
            need(len(where) == 1, "ambiguous mutation: " + start)
            i = where[0]
            lines = original[:]
            lines[i] = lines[i].replace(before, after, 1)
            need(lines[i] != original[i], "no mutation")
            variant = "".join(lines)
            need(variant not in variants, "duplicate mutation")
            variants.add(variant)
            with open(path, "wb") as f:
                f.write(variant.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [path, "--probe"]
            p = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=40)
            need(p.returncode == 2 and p.stdout.startswith(b"REJECT ") and not p.stderr, "survivor: " + start)
    print("physical mathematical mutations rejected: %d/%d" % (len(variants), len(specs)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        args = sys.argv[1:]
        if args == ["--probe"]:
            small()
        elif args == ["--mutate"]:
            small()
            mutations()
        else:
            need(args in ([], ["--matrices"]), "usage")
            with open(__file__, "rb") as f:
                sourcecheck(f.read())
            small()
            show(bool(args))
        return 0
    except (ValueError, StopIteration, ZeroDivisionError, IndexError) as e:
        print("REJECT", str(e))
        return 2


if __name__ == "__main__":
    sys.exit(main())
