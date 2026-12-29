"""Independent exact rational referee tests. No external inputs or packages."""
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def ck(truth, label):
    if not truth:
        raise Failure(label)


def axpy(v, w, a):
    for i, b in w.items():
        n = v.get(i, 0) + a * b
        if n:
            v[i] = n
        elif i in v:
            del v[i]


def reduce_col(v, basis, ancestry=None):
    v = v.copy()
    while v:
        i = max(v)
        if i not in basis:
            break
        w, c = basis[i]
        a = -v[i]
        axpy(v, w, a)
        if ancestry is not None:
            axpy(ancestry, c, a)
    return v


def insert(v, basis, ancestry=None):
    w = reduce_col(v, basis, ancestry)
    if not w:
        return False
    p = max(w)
    n = w[p]
    if n != 1:
        inv = Q(1, n)
        w = {i: x * inv for i, x in w.items()}
        if ancestry is not None:
            for i in ancestry:
                ancestry[i] *= inv
    basis[p] = (w, ancestry)
    return True


def rank(cols):
    t = {}
    for c in cols:
        insert(c, t)
    return len(t)


def kernel(cols):
    t, rel = {}, []
    for i, col in enumerate(cols):
        a = {i: 1}
        if not insert(col, t, a):
            rel.append(a)
    ck(len(rel) + len(t) == len(cols), "rank-nullity")
    for a in rel:
        w = {}
        for i, x in a.items():
            axpy(w, cols[i], x)
        ck(not w, "kernel vector")
    return rel


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


class Ring:
    def __init__(self, name, caps, extra, weights):
        self.name = name
        self.e = len(caps)
        pure = [tuple(c * (i == j) for j in range(self.e)) for i, c in enumerate(caps)]
        self.ideal = pure + extra
        self.mons = [m for m in itertools.product(*(range(c) for c in caps))
                     if not any(divides(a, m) for a in extra)]
        idx = {m: i for i, m in enumerate(self.mons)}
        self.d = len(idx)
        self.vars = [idx[tuple(int(i == j) for j in range(self.e))] for i in range(self.e)]
        self.mul = [[idx.get(tuple(x + y for x, y in zip(a, b)), -1) for b in self.mons] for a in self.mons]
        self.w = [sum(i * j for i, j in zip(w, weights)) for w in self.mons]

    def times(self, col, m):
        out = {}
        for i, a in col.items():
            block, pos = divmod(i, self.d)
            k = self.mul[m][pos]
            if k >= 0:
                out[block * self.d + k] = a
        return out


def koszul(r):
    prev, ranks, sizes = [()], [0], [r.d]
    for i in range(1, r.e + 1):
        now = list(itertools.combinations(range(r.e), i))
        cols = []
        for mon in now:
            v = {}
            for j, vj in enumerate(mon):
                row = prev.index(mon[:j] + mon[j + 1:])
                v[row * r.d + r.vars[vj]] = (-1) ** j
            cols.extend(r.times(v, m) for m in range(r.d))
        if i > 1:
            for c in cols:
                w = {}
                for p, a in c.items():
                    axpy(w, old[p], a)
                ck(not w, "Koszul d squared")
        ranks.append(rank(cols))
        sizes.append(len(now) * r.d)
        prev, old = now, cols
    ranks.append(0)
    return [s - ranks[i] - ranks[i + 1] for i, s in enumerate(sizes)]


def module_h(r, ker):
    # Coordinates of multiplication on an actual kernel (embedded in a free module).
    basis = {}
    for i, k in enumerate(ker):
        ck(insert(k, basis, {i: 1}), "independent kernel basis")
    acts = []
    for var in r.vars:
        images = []
        for k in ker:
            coords = {}
            rem = reduce_col(r.times(k, var), basis, coords)
            ck(not rem, "kernel closed under multiplication")
            images.append({i: -val for i, val in coords.items()})
        acts.append(images)
    dims, ranks, prev = [len(ker)], [0], [()]
    for s in range(1, r.e + 1):
        ds = []
        faces = list(itertools.combinations(range(r.e), s))
        for f in faces:
            for i in range(len(ker)):
                col = {}
                for j, v in enumerate(f):
                    block = prev.index(f[:j] + f[j + 1:])
                    for k, x in acts[v][i].items():
                        col[block * len(ker) + k] = (-1) ** j * x
                ds.append(col)
        dims.append(len(ds))
        ranks.append(rank(ds))
        prev = faces
    ranks.append(0)
    return [dims[i] - ranks[i] - ranks[i + 1] for i in range(r.e + 1)]


def resolution(r, stop):
    # Actual matrices over Q on finite monomial bases. Work modulo m ker to pick generators.
    hs = {}
    cols = [{0: 1}] + [{} for _ in range(r.d - 1)]
    bets, face, lengths, lastw = [1], [1], [1], [0]
    for _ in range(stop):
        ker = kernel(cols)
        if _ + 1 >= r.e + 2:
            hs[_ + 1] = module_h(r, ker)
        rad = {}
        for a in ker:
            for m in r.vars:
                insert(r.times(a, m), rad)
        mdim = len(rad)
        gens = [a for a in ker if insert(a, rad)]
        ck(len(gens) == len(ker) - mdim, "minimal covering rank")
        ws = []
        for a in gens:
            ck(all(i % r.d != 0 for i in a), "minimal entries")
            deg = {lastw[i // r.d] + r.w[i % r.d] for i in a}
            ck(len(deg) == 1, "weight homogeneity")
            ws.append(deg.pop())
        zero = sum(all(lastw[i // r.d] + r.w[i % r.d] == 0 for i in a) for a in ker)
        cols = [r.times(g, m) for g in gens for m in range(r.d)]
        ck(rank(cols) == len(ker), "exact covering")
        bets.append(len(gens))
        face.append(ws.count(0))
        lengths.append(zero)
        lastw = ws
    return bets, face, lengths, hs


def berglund(r):
    # Theorem 1, arXiv:math/0412282. Augmented simplicial chains include the empty face.
    gs = r.ideal
    u = 1 << len(gs)
    inc = [[i for i in range(len(gs)) if mask >> i & 1] for mask in range(u)]
    joins = [tuple(max((gs[i][j] for i in ids), default=0) for j in range(r.e)) for ids in inc]
    adj = [sum(1 << j for j, h in enumerate(gs) if any(x * y for x, y in zip(g, h))) for g in gs]
    cs = []
    for mask in range(u):
        unseen, parts = mask, []
        while unseen:
            part = unseen & -unseen
            while True:
                new = part
                for i in inc[part]:
                    new |= adj[i] & mask
                if new == part:
                    break
                part = new
            parts.append(part)
            unseen ^= part
        cs.append(parts)
    den = [1] + [0] * (2 * len(gs))
    for s in range(1, u):
        if any(divides(gs[i], joins[c]) for c in cs[s] for i in inc[u - 1 - s]):
            continue
        faces = [[] for _ in range(len(gs) + 1)]
        t = s
        while True:
            if joins[t] != joins[s] or any(len(cs[c & t]) > 1 for c in cs[s]):
                faces[len(inc[t])].append(t)
            if not t:
                break
            t = (t - 1) & s
        ranks = [0]
        for n in range(1, len(faces)):
            ds = []
            for t in faces[n]:
                v = {t ^ (1 << i): (-1) ** j for j, i in enumerate(inc[t])}
                ck(set(v).issubset(faces[n - 1]), "simplicial closure")
                ds.append(v)
            ranks.append(rank(ds))
        ranks.append(0)
        c = len(cs[s])
        for k, fs in enumerate(faces):
            hom = len(fs) - ranks[k] - ranks[k + 1]
            if hom:
                den[c + 1 + k] += (-1) ** c * hom
    while len(den) > 1 and den[-1] == 0:
        den.pop()
    return den


def expand(e, den, upto):
    b = []
    for n in range(upto + 1):
        val = math.comb(e, n) if n <= e else 0
        val -= sum(den[j] * b[n - j] for j in range(1, min(n, len(den) - 1) + 1))
        b.append(val)
    return b


def pol(a, x):
    return sum(v * x ** j for j, v in enumerate(a))


def quantify(e, h, b, den, golod, rad):
    D = [1, 0] + [-v for v in h[1:]]
    while len(D) > 1 and D[-1] == 0:
        D.pop()
    ck((D == den) == golod, "Golod identity")
    E = []
    for n in range(len(b)):
        raw = sum(D[i] * b[n - i] for i in range(min(n + 1, len(D))))
        E.append((math.comb(e, n) if n <= e else 0) - raw)
    ck(all(v >= 0 for v in E), "diagonal bounds")
    if golod:
        ck(not any(E), "all defects zero")
        return 0, 0, 0
    q = next(i for i, v in enumerate(E) if v)
    ep = E[q]
    ck(ep > 0, "first defect")
    s0 = e + 2
    gaps = []
    for s in range(s0, len(b) - q):
        rhs = sum(b[q - i] * E[s + i] for i in range(q + 1))
        gaps.append(rhs - ep * b[s])
    ck(min(gaps) >= 0, "window inequality")
    # rad is a rational strictly above the Serre root but below the true radius.
    # Certify positivity of den throughout [0,rad]: its Bernstein coefficients on that interval.
    n = len(den) - 1
    bern = [sum(den[k] * rad ** k * Q(math.comb(i, k), math.comb(n, k)) for k in range(i + 1))
            for i in range(n + 1)]
    ck(pol(D, rad) < 0 and min(bern) > 0, "strict radius barrier")
    # Positive-coefficient P has a positive real singularity at its radius if finite.
    # Use rad+1 in place of rho+1 to obtain a rational uniform overestimate.
    C = (1 + sum(h[j] * (rad + 1) ** (j + 1) for j in range(1, e + 1))) ** q
    lo, hi = Q(0), rad
    for _ in range(64):
        x = (lo + hi) * Q(1, 2)
        if pol(D, x) < 0:
            hi = x
        else:
            lo = x
    x = hi
    ck(pol(D, x) < 0 and ep * x ** q > -C * pol(b[:q + 1], x) * pol(D, x), "positive convergence margin")
    start = pol(b[:s0], x)
    A = pol(b[:q + 1], x)
    for N in range(s0 + q, len(b)):
        BN = pol(b[:N + 1], x)
        ck(BN <= C * pol(b[:N - q + 1], x), "uniform prefix ratio")
        lhs = ep * x ** q * (pol(b[:N - q + 1], x) - start)
        middle = A * sum(E[i] * x ** i for i in range(s0, N + 1))
        ck(lhs <= middle <= A * (start - pol(D, x) * BN), "partial-sum chain")
        ck((ep * x ** q + C * A * pol(D, x)) * BN <= C * (A + ep * x ** q) * start, "uniform bound")
    return q, ep, min(gaps)


def cases():
    return [
        (Ring("field", (), [], ()), 4, True, None),
        (Ring("hyp", (3,), [], (0,)), 6, True, None),
        (Ring("square0", (2, 2), [(1, 1)], (0, 0)), 6, True, None),
        (Ring("ci22", (2, 2), [], (0, 0)), 6, False, Q(3, 4)),
        (Ring("ci33", (3, 3), [], (0, 0)), 6, False, Q(3, 4)),
        (Ring("CK22", (2,) * 4, [(1, 0, 1, 0), (1, 0, 0, 1), (0, 1, 1, 0), (0, 1, 0, 1)],
              (0, 0, 1, 1)), 6, False, Q(29, 100)),
        (Ring("CK23", (3,) * 3, [(1, 1, 0), (1, 0, 2)], (1, 0, 0)), 5, False, Q(3, 8)),
        (Ring("CK24", (3,) * 3, [(2, 1, 0), (0, 1, 2)], (0, 1, 0)), 5, False, Q(3, 8)),
    ]


def check():
    for r, stop, gold, rad in cases():
        h = koszul(r)
        den = berglund(r)
        b, face, lengths, hs = resolution(r, stop)
        coeff = expand(r.e, den, 36)
        ck(b == coeff[:stop + 1], "independent Betti ranks")
        for s, hm in hs.items():
            U = [sum(h[j] * coeff[s + i - j - 1] for j in range(max(1, i), r.e + 1))
                 for i in range(r.e + 1)]
            ck(hm[0] == coeff[s] and all(i <= j for i, j in zip(hm, U)), "syzygy Koszul diagonal")
            ck(not gold or hm == U, "saturation into a Golod syzygy")
            for n in range(13):
                lhs = sum(math.comb(r.e, j) * coeff[s + n - j] for j in range(min(r.e, n) + 1))
                rhs = sum(hm[j] * coeff[n - j] for j in range(min(r.e, n) + 1))
                ck(lhs <= rhs, "syzygy hyperhomology bound")
                dp = coeff[s + n] - sum(h[j] * coeff[s + n - j - 1] for j in range(1, min(r.e, n - 1) + 1))
                dn = sum(h[j] * coeff[s + n - j - 1] for j in range(1, r.e + 1)) - coeff[s + n]
                ck(dp + dn == (U[n] if n <= r.e else 0), "U equals shifted formal expression")
        if r.name == "field":
            ck(h == [1] and b == [1, 0, 0, 0, 0], "field boundary")
        if r.name == "hyp":
            ck(b == [1] * 7 and lengths == [1, 2, 1, 2, 1, 2, 1], "hypersurface periodic")
        if r.name == "square0":
            ck(b == [2 ** j for j in range(7)] and h == [1, 3, 2], "square zero")
        if r.name.startswith("ci") or r.name.startswith("CK"):
            dim = 4 if r.name in ("ci22", "CK22") else 9
            ck(face == list(range(1, stop + 2)), "CI face ranks")
            expected = [1]
            for j in range(stop):
                expected.append(dim * (j + 1) - expected[j])
            ck(lengths == expected, "CI face lengths")
        if r.name == "CK22":
            ck(all(coeff[n] == 4 * coeff[n - 1] - 2 * coeff[n - 2] for n in range(2, len(coeff))),
               "fiber product inverse series")
        witness = quantify(r.e, h, coeff, den, gold, rad)
        expected_w = {"ci22": (3, 1, 45), "ci33": (3, 1, 45), "CK22": (3, 2, 33920),
                      "CK23": (3, 1, 1081), "CK24": (3, 1, 1081)}
        ck(witness == expected_w.get(r.name, (0, 0, 0)), "exact defect-window benchmark")
        print(r.name, "h", h, "Dactual", den, "matrix", b, "face", face, "length", lengths, "window", witness)


def mutate():
    # Each selector is restricted to executable source above this function.
    rules = [
        ("sizes.append(len(now) * r.d)", "sizes.append(len(now) * (r.d + 1))"),
        ("axpy(w, cols[i], x)", "axpy(w, cols[i], abs(x))"),
        ("if k >= 0:", "if k >= 2:"),
        ("out[block * self.d + k] = a", "out[block * self.d + k] = abs(a)"),
        ("v[row * r.d + r.vars[vj]] = (-1) ** j", "v[row * r.d + r.vars[vj]] = 1"),
        ("s - ranks[i] - ranks[i + 1]", "s - ranks[i] + ranks[i + 1]"),
        ("ranks.append(rank(cols))", "ranks.append(rank(cols) + 1)"),
        ("insert(r.times(a, m), rad)", "insert(r.times(a, 0), rad)"),
        ("mdim = len(rad)", "mdim = len(rad) + 1"),
        ("bets.append(len(gens))", "bets.append(len(gens) + 1)"),
        ("face.append(ws.count(0))", "face.append(ws.count(1))"),
        ("lengths.append(zero)", "lengths.append(len(ker))"),
        ("dims[i] - ranks[i] - ranks[i + 1]", "dims[i] - ranks[i] + ranks[i + 1]"),
        ("if any(divides(gs[i], joins[c])", "if all(divides(gs[i], joins[c])"),
        ("or any(len(cs[c & t]) > 1", "or any(len(cs[c & t]) > 2"),
        ("(-1) ** c * hom", "(-1) ** (c + 1) * hom"),
        ("den[c + 1 + k]", "den[c + k]"),
        ("hom = len(fs) - ranks[k] - ranks[k + 1]", "hom = len(fs) - ranks[k] + ranks[k + 1]"),
        ("val -= sum(den[j] * b[n - j]", "val += sum(den[j] * b[n - j]"),
        ("[-v for v in h[1:]]", "[-v for v in h[:-1]]"),
        ("ep = E[q]", "ep = E[q] + 1"),
        ("s0 = e + 2", "s0 = e + 3"),
        ("b[q - i] * E[s + i]", "b[i] * E[s + i]"),
        ("gaps.append(rhs - ep * b[s])", "gaps.append(rhs - ep * b[s - 1])"),
        ("U = [sum(h[j] * coeff[s + i - j - 1]", "U = [sum(h[j] * coeff[s + i - j]"),
        ("lhs = sum(math.comb(r.e, j) * coeff", "lhs = sum((1 + math.comb(r.e, j)) * coeff"),
        ("dp = coeff[s + n] - sum", "dp = coeff[s + n] + sum"),
        ("dn = sum(h[j] * coeff[s + n - j - 1]", "dn = sum(h[j] * coeff[s + n - j]"),
        ("expected.append(dim * (j + 1) - expected[j])", "expected.append(dim * (j + 1) + expected[j])"),
        ("4 * coeff[n - 1] - 2 * coeff[n - 2]", "4 * coeff[n - 1] + 2 * coeff[n - 2]"),
        ("Q(29, 100)", "Q(31, 100)"),
        ("(0, 1, 0)), 5, False, Q(3, 8)", "(0, 0, 1)), 5, False, Q(3, 8)"),
    ]
    source = Path(__file__).read_bytes()
    head, sep, tail = source.partition(b"\ndef mutate():")
    ck(bool(sep), "mutation boundary")
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as td:
        for n, (before, after) in enumerate(rules, 1):
            key = before.encode("ascii")
            ck(head.count(key) == 1 and before != after, "mutation selector " + str(n))
            data = head.replace(key, after.encode("ascii"), 1) + sep + tail
            ck(sum(a != b for a, b in zip(source.splitlines(), data.splitlines())) == 1, "physical edit")
            f = Path(td, "mut%02d.py" % n)
            f.write_bytes(data)
            z = subprocess.run([sys.executable] + flags + [str(f), "--child", str(sys.flags.optimize)],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            ck(z.returncode == 13 and z.stderr == b"" and b"FAIL math:" in z.stdout,
               "mutation survived/crashed %02d: %d %r" % (n, z.returncode, z.stderr[:100]))
            tag = z.stdout.splitlines()[-1].decode("ascii")
            print("%02d %s %s" % (n, hashlib.sha256(data).hexdigest()[:12], tag))
    print("Physical mathematical mutants: %d/%d; exit=13, empty stderr; child modes matched." % (n, n))


if __name__ == "__main__":
    child = len(sys.argv) == 3 and sys.argv[1] == "--child"
    if child:
        if not (sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize == int(sys.argv[2])):
            sys.exit(21)
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif child or len(sys.argv) == 1:
            check()
        else:
            sys.exit(22)
    except Failure as exc:
        print("FAIL math:", exc)
        sys.exit(13)
